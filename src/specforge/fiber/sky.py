"""Sky model of fiber spectra.

* :func:`master_sky`: a super-sampled cubic B-spline fit to all sky fibers
  (Kelson 2003, in 1D). The normal equations are banded and a sum over the
  fibers. Thus the fit without one fiber (:meth:`SkyModel.leave_one_out`)
  subtracts the equations of that fiber and solves again; it is exact.
* :func:`model_variances`: variances for the weights of the fit that do not
  follow the noise of the single pixels.
* :func:`sky_lines_only`: the sky-line part of a sky spectrum.
* :func:`fit_sky_lines`: the wavelength shift and the sky-line throughput of
  one fiber relative to the sky model.
* :func:`shrink`: empirical Bayes shrinkage of per-fiber measurements.
* :func:`sky_slope`: the tilt of the wavelength scale along the arm, from the
  segments of :func:`sky_zero_point`.
* :func:`sky_zero_point`: the velocity offset of the sky model against a
  synthetic sky from catalog lines.
* :func:`nebular_mask`: pixels near nebular emission lines (H II regions),
  which have their own velocities and must not calibrate the instrument.
"""

from __future__ import annotations

import numpy as np
from numba import njit
from scipy import ndimage
from scipy.interpolate import BSpline
from scipy.optimize import minimize_scalar

from ..core.wavecal import C_KMS, load_linelist
from .extract import band_cholesky_solve

# Vacuum wavelengths (Angstrom) of nebular emission lines: H I (Balmer, Paschen), He I, [N II], [O III], [S II],
# [S III], [Ar III], [O II].
NEBULAR_VAC = np.array([4862.68, 4960.29, 5008.24, 5756.24, 5877.25, 6549.85, 6564.61, 6585.28, 6679.99, 6718.29,
                        6732.67, 7067.14, 7137.77, 7321.94, 7332.21, 8467.25, 8504.83, 8547.73, 8600.75, 8667.40,
                        8752.88, 8865.22, 9017.39, 9071.10])


def nebular_mask(wave, halfwidth_kms=150.0):
    """Return True for pixels within ``halfwidth_kms`` of a nebular emission line (:data:`NEBULAR_VAC`)."""
    wave = np.asarray(wave, float)
    m = np.zeros(wave.shape, bool)
    for lam in NEBULAR_VAC:
        m |= np.abs(wave - lam) < lam * halfwidth_kms / C_KMS
    return m


@njit(cache=True)
def _normal_equations(t, x, f, w, ncoef):
    """Banded normal equations of a cubic B-spline least-squares fit (``A[k, j] = N_{j, j+k}``)."""
    A = np.zeros((4, ncoef))
    b = np.zeros(ncoef)
    N = np.zeros(4)
    left = np.zeros(4)
    right = np.zeros(4)
    for p in range(len(x)):
        if w[p] <= 0:
            continue
        # Knot span i with t[i] <= x < t[i+1], restricted to the valid spans.
        lo, hi = 3, ncoef
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if t[mid] <= x[p]:
                lo = mid
            else:
                hi = mid
        i = lo
        # Nonzero basis functions B_{i-3..i} (Cox-de Boor).
        N[0] = 1.0
        for j in range(1, 4):
            left[j] = x[p] - t[i + 1 - j]
            right[j] = t[i + j] - x[p]
            saved = 0.0
            for r in range(j):
                tmp = N[r] / (right[r + 1] + left[j - r])
                N[r] = saved + right[r + 1] * tmp
                saved = left[j - r] * tmp
            N[j] = saved
        for a in range(4):
            ca = i - 3 + a
            b[ca] += w[p] * N[a] * f[p]
            for c in range(a, 4):
                A[c - a, ca] += w[p] * N[a] * N[c]
    return A, b


def _second(model, wave, step):
    """Second derivative of ``model`` at ``wave``: the second difference over ``step`` (one pixel).

    The second derivative of a spline with knots finer than a pixel is noisy.
    The second difference over one pixel is the second derivative of the
    model smoothed over that scale. It has no net flux.
    """
    wave = np.asarray(wave, float)
    return (model(wave + step) + model(wave - step) - 2.0 * model(wave)) / step**2


class _SupportedSpline:
    """Evaluate a spline only within the wavelength range of its input data."""

    def __init__(self, spline, lower, upper, step):
        self.spline, self.lower, self.upper, self.step = spline, lower, upper, step

    def __call__(self, wave):
        wave = np.asarray(wave)
        return np.where((wave >= self.lower) & (wave <= self.upper), self.spline(wave), np.nan)

    def derivative(self, nu=1):
        """Derivative of order ``nu``, with the same wavelength support."""
        return _SupportedSpline(self.spline.derivative(nu), self.lower, self.upper, self.step)

    def second(self, wave):
        """Second derivative for the line-width term (:func:`_second` with the pixel step of the model)."""
        return _second(self, wave, self.step)


class SkyModel:
    """Master sky: a cubic B-spline in wavelength, fitted to the sky fibers.

    Call it with wavelengths to evaluate it. ``used`` gives the fibers in the
    fit (indices into the input lists).
    """

    def __init__(self, t, parts, used, bounds, step):
        self.t, self.parts, self.used = t, parts, used  # parts: per used fiber (A_k, b_k)
        self.bounds = bounds  # wavelength limits of the pixels in each part
        self.step = step  # one pixel in wavelength: the scale of the second difference
        A = sum(p[0] for p in parts)
        b = sum(p[1] for p in parts)
        self.spline = self._solve(A, b)

    def _solve(self, A, b):
        A = A.copy()
        A[0] += 1e-10 * np.max(A[0])  # ridge for knot intervals without data
        c, _ = band_cholesky_solve(A, b, 3)
        return BSpline(self.t, c, 3, extrapolate=False)

    def __call__(self, wave):
        return self.spline(wave)

    def derivative(self):
        """Derivative of the sky model with respect to wavelength."""
        return self.spline.derivative()

    def second(self, wave):
        """Second derivative for the line-width term (:func:`_second` with the pixel step of the model)."""
        return _second(self.spline, wave, self.step)

    def leave_one_out(self, i):
        """Fit without fiber ``self.used[i]``; return NaN outside the remaining wavelength coverage.

        The fit keeps the knots and pixel rejection. Its knot range can
        extend beyond the remaining data, where the ridge gives a value
        without observational support. Those values cannot test a fiber.
        """
        A = sum(p[0] for j, p in enumerate(self.parts) if j != i)
        b = sum(p[1] for j, p in enumerate(self.parts) if j != i)
        bounds = [v for j, v in enumerate(self.bounds) if j != i]
        return _SupportedSpline(self._solve(A, b), min(v[0] for v in bounds), max(v[1] for v in bounds), self.step)


KNOT_FIBERS = 12  # a knot interval of the sky model has the pixels of at least this number of fibers


def model_variances(waves, variances, smooth=201):
    """Return variances of the pixels of several fibers that do not follow the noise of the single pixels.

    The variance of an extracted pixel comes from its own counts: a pixel
    that is high by chance has a larger variance. Inverse-variance weights
    from these variances pull a mean down, by about 0.2 sigma of one pixel
    for faint sky fibers. The function replaces the variance of a pixel by
    the median variance of all fibers at its wavelength, times the running
    median (``smooth`` pixels) of the ratio of the fiber's variance to that
    median. The noise level of each fiber stays; the noise of each pixel does
    not enter. ``waves`` must increase. One fiber alone keeps its variances.
    """
    grid = waves[int(np.argmax([len(w) for w in waves]))]
    stack = np.array([np.interp(grid, w, v, left=np.nan, right=np.nan) for w, v in zip(waves, variances)])
    covered = np.isfinite(stack).any(axis=0)
    common = np.full(len(grid), np.nan)
    common[covered] = np.nanmedian(stack[:, covered], axis=0)
    out = []
    for w, v in zip(waves, variances):
        c = np.interp(w, grid, common)
        ok = np.isfinite(c) & (c > 0)
        if not ok.any():
            out.append(v)
            continue
        ratio = np.where(ok, v / np.where(ok, c, 1.0), np.nan)
        ratio = np.where(ok, ratio, np.nanmedian(ratio))
        out.append(np.where(ok, c * ndimage.median_filter(ratio, size=smooth, mode="nearest"), v))
    return out


def master_sky(waves, fluxes, errs, knot_spacing=None, nsigma=4.0, fiber_clip=3.0) -> SkyModel:
    """Return a super-sampled B-spline sky spectrum from several sky fibers (Kelson 2003, in 1D).

    ``waves``, ``fluxes`` and ``errs`` are lists of 1D arrays, one per sky fiber
    (wavelengths that increase; fluxes corrected for the fiber throughput). The function rejects a fiber
    if its median level differs from the median of all fibers by more than
    ``fiber_clip`` robust sigma plus 10% of that median (for example a star in
    the "sky" fiber). The fibers have different wavelength zero points, so
    together they sample the sky at sub-pixel offsets. The default knot
    spacing is half a pixel with 24 or more fibers, and 12 pixels divided by
    the number of fibers (at most one pixel) with fewer: a knot interval then
    has the pixels of 12 fibers or more. A cubic spline with one knot per
    pixel cannot follow an unresolved line (a sigma of 1.5 pixels) to better
    than 1 to 2% of its peak; the difference is a residual with alternating
    signs that all fibers share. The knots are at
    quantiles of the data, so each interval has data. Pixels more than
    ``nsigma`` from the fit are rejected iteratively. The weights of the fit
    and the rejection use :func:`model_variances`, not the error of each
    pixel: weights that follow the noise of the pixels give a sky that is too
    low.
    """
    lev = np.array([np.nanmedian(f) for f in fluxes])
    med = np.median(lev)
    mad = 1.4826 * np.median(np.abs(lev - med)) + 1e-6 * abs(med) + 1e-9
    use = np.nonzero(np.abs(lev - med) < fiber_clip * mad + 0.1 * abs(med))[0]
    data = []
    for i in use:
        w, f, e = (np.asarray(a, float) for a in (waves[i], fluxes[i], errs[i]))
        ok = np.isfinite(w) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        data.append((w[ok], f[ok], e[ok] ** 2))
    variances = model_variances([d[0] for d in data], [d[2] for d in data])
    data = [(w, f, 1.0 / v) for (w, f, _), v in zip(data, variances)]
    wall = np.sort(np.concatenate([d[0] for d in data]))
    pixel = float(np.nanmedian(np.abs(np.diff(waves[use[0]]))))
    if knot_spacing is None:
        knot_spacing = pixel * np.clip(KNOT_FIBERS / len(use), 0.5, 1.0)
    nk = max(int((wall[-1] - wall[0]) / knot_spacing), 4)
    inner = np.unique(np.quantile(wall, np.linspace(0, 1, nk + 1)[1:-1]))
    t = np.r_[[wall[0]] * 4, inner, [wall[-1] * (1 + 1e-12)] * 4]
    ncoef = len(t) - 4
    good = [np.ones(len(d[0]), bool) for d in data]
    model = None
    for _ in range(4):
        parts = [_normal_equations(t, w, f, wt * g, ncoef) for (w, f, wt), g in zip(data, good)]
        bounds = [(w[g].min(), w[g].max()) if g.any() else (np.inf, -np.inf)
                  for (w, _, _), g in zip(data, good)]
        model = SkyModel(t, parts, use, bounds, pixel)
        new = [np.abs((f - model(w)) * np.sqrt(wt)) < nsigma for w, f, wt in data]
        if all(np.array_equal(a, b) for a, b in zip(new, good)) or sum(n.sum() for n in new) < 0.8 * len(wall):
            break
        good = new
    return model


def _minus_continuum(t, x, v, wt):
    """Return ``v`` minus its weighted least-squares cubic B-spline fit with knots ``t``."""
    A, b = _normal_equations(t, x, v, wt, len(t) - 4)
    A[0] += 1e-10 * np.max(A[0])
    c, _ = band_cholesky_solve(A, b, 3)
    return v - BSpline(t, c, 3)(x)


def fit_sky_lines(wave, flux, err, sky, mask=None, nsigma=3.0, cont_knots=30, clip=5.0, niter=4):
    """Return the wavelength shift, the line width and the sky-line throughput of one fiber relative to a sky model.

    The model is the sky model with a shift ``d`` and a change of its line
    width, times the throughput ``a``, plus a continuum:
    ``flux = a * (S + d*S' + b*S'') + continuum``, a linear fit of ``a``,
    ``a*d`` and ``a*b``. ``b`` is half the difference of the squared line
    widths (sigma) of the fiber and the model, in Angstrom^2 (``S''`` is the
    second difference of the model over one pixel, :func:`_second`): the line
    spread function changes along the slit by a few percent. Without this
    term, the throughput of a fiber with wide lines comes out too low (its
    line peaks are lower). ``S''`` has no net flux, so ``a`` is the ratio of
    the line fluxes. The continuum (for
    example a star) is a cubic B-spline with a knot every ``cont_knots``
    pixels, much wider than a line. The linear fit uses all pixels; pixels
    more than ``clip`` robust sigma from the fit (for example stellar
    absorption lines) are rejected. Correct the fiber with ``wave + d`` and
    ``flux / a``, and use ``S + b*S''`` as its sky. The errors are scaled by
    the chi^2 of the sky-line pixels when it is above 1 (line-shape mismatch).
    Pixels where ``mask`` is True (for example nebular lines) are not used.

    Returns a dict (``shift``, ``shift_err``, ``scale``, ``scale_err``,
    ``width``, ``width_err``, ``chi2`` of the line pixels, ``npix`` line
    pixels), or None if the fiber has fewer than 8 sky-line pixels (the model
    above its running minimum by ``nsigma`` times the noise).
    """
    ok = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if ok.sum() < 3 * cont_knots:
        return None
    w, f, e = wave[ok], flux[ok], err[ok]
    S, dS = sky(w), sky.derivative()(w)
    d2S = sky.second(w)
    good = np.isfinite(S) & np.isfinite(dS) & np.isfinite(d2S)
    keep = good & (np.ones(len(w), bool) if mask is None else ~np.asarray(mask)[ok])
    w, f, e, S, dS, d2S = w[good], f[good], e[good], S[good], dS[good], d2S[good]
    keep = keep[good]
    base = ndimage.minimum_filter1d(S, 2 * cont_knots, mode="nearest")
    line = ndimage.binary_dilation(S - base > nsigma * np.median(e), iterations=2) & keep
    if line.sum() < 8:
        return None
    x = np.arange(len(w), dtype=float)
    nk = max(len(w) // cont_knots, 1)
    t = np.r_[[x[0]] * 4, np.linspace(x[0], x[-1], nk + 1)[1:-1], [x[-1] + 1e-9] * 4]
    m = keep.copy()
    for _ in range(niter):
        # Remove the weighted continuum fit from data and model (Frisch-Waugh-Lovell: the 3x3 fit that follows
        # gives the same a, a*d, a*b and covariance as the joint fit with the continuum).
        wt = m / e**2
        fp, Sp, dSp, d2Sp = (_minus_continuum(t, x, v, wt) for v in (f, S, dS, d2S))
        X = np.vstack([Sp, dSp, d2Sp]).T / e[:, None]
        y = fp / e
        N = X[m].T @ X[m]
        c = np.linalg.solve(N, X[m].T @ y[m])
        r = y - X @ c
        new = keep & (np.abs(r) < clip * max(1.4826 * np.median(np.abs(r[m])), 1.0))
        if np.array_equal(new, m):
            break
        m = new
    a, ad, ab = c
    if a <= 0:
        return None
    cov = np.linalg.inv(N)
    chi2 = float(np.mean(r[m & line] ** 2))
    sc = np.sqrt(max(chi2, 1.0))

    def ratio_err(j, v):  # error of v / a for the coefficient j
        return sc * np.sqrt(max(cov[j, j] / a**2 + v**2 * cov[0, 0] / a**4 - 2 * v * cov[0, j] / a**3, 0.0))

    return dict(shift=float(ad / a), shift_err=float(ratio_err(1, ad)), scale=float(a),
                scale_err=float(sc * np.sqrt(cov[0, 0])), width=float(ab / a), width_err=float(ratio_err(2, ab)),
                chi2=chi2, npix=int((m & line).sum()))


def random_effects(values, errors):
    """Return the mean and the intrinsic variance ``tau^2`` of values with different errors (Paule-Mandel).

    ``tau^2`` is the solution of ``sum w (v - m)^2 = n - 1`` with the weights
    ``w = 1 / (tau^2 + err^2)`` and the weighted mean ``m``; it is 0 if the
    scatter is below the errors. A value with a large error has a small
    weight, so it cannot increase ``tau^2`` much (unlike the variance minus
    the mean squared error).
    """
    v, e2 = np.asarray(values, float), np.asarray(errors, float) ** 2

    def q(t2):
        w = 1.0 / (t2 + e2)
        m = float(np.sum(w * v) / np.sum(w))
        return float(np.sum(w * (v - m) ** 2)) - (len(v) - 1), m

    q0, m0 = q(0.0)
    if q0 <= 0:
        return m0, 0.0
    lo, hi = 0.0, float(np.var(v)) + float(np.max(e2)) + 1e-30
    while q(hi)[0] > 0:
        hi *= 4.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if q(mid)[0] > 0 else (lo, mid)
    return q(hi)[1], hi


def shrink(values, errors, reference, nsigma=4.0, tau_min=None):
    """Empirical Bayes shrinkage of per-fiber measurements toward the mean of the reference fibers.

    The mean ``m`` and the intrinsic scatter ``tau`` come from the reference
    fibers (:func:`random_effects`). A reference value more than ``nsigma``
    times ``sqrt(tau^2 + err^2)`` from a robust first estimate (median and MAD)
    is a failed measurement and does not enter them: one failed fiber would
    increase ``tau`` and stop the shrinkage of all fibers. Each value moves to
    the posterior mean ``m + (v - m) tau^2 / (tau^2 + err^2)``; a value with a
    large error stays near ``m``. Missing values and values more than
    ``nsigma`` times ``sqrt(tau^2 + err^2)`` from ``m`` (failed measurements)
    get ``m``. ``tau_min`` (one value per fiber) is a lower limit of the
    intrinsic scatter of each fiber, for fibers whose true values scatter
    more than those of most reference fibers. Returns the shrunk values,
    their posterior errors, ``m`` and ``tau``.
    """
    v, e = np.asarray(values, float), np.asarray(errors, float)
    ref = reference & np.isfinite(v) & np.isfinite(e)
    if ref.sum() < 3:
        return np.zeros_like(v), np.full_like(v, np.nan), 0.0, 0.0
    vr, er = v[ref], e[ref]
    m = float(np.median(vr))
    tau2 = max((1.4826 * float(np.median(np.abs(vr - m)))) ** 2 - float(np.median(er**2)), 0.0)
    keep = np.abs(vr - m) < nsigma * np.sqrt(tau2 + er**2)
    if keep.sum() >= 3:
        vr, er = vr[keep], er[keep]
    m, tau2 = random_effects(vr, er)
    t2 = tau2 if tau_min is None else np.maximum(tau2, np.nan_to_num(np.asarray(tau_min, float)) ** 2)
    with np.errstate(invalid="ignore"):
        good = np.isfinite(v) & np.isfinite(e) & (np.abs(v - m) < nsigma * np.sqrt(t2 + e**2))
    g = np.where(good, t2 / (t2 + np.where(good, e, 1.0) ** 2), 0.0)
    out = m + g * (np.where(good, v, m) - m)
    post = np.sqrt(g) * np.where(good, e, 0.0)
    return out, post, m, float(np.sqrt(tau2))


def _synthetic_sky_chi2(wave, flux, wt, lines, member, v, sigma, B):
    """chi^2 of the best linear fit of ``flux`` by line groups (shifted by ``v``) and the continuum basis ``B``.

    ``member`` (lines x groups) holds the catalog intensity of each line in its group.
    """
    G = np.exp(-0.5 * ((wave[:, None] - lines[None, :] * (1 + v / C_KMS)) / sigma) ** 2) @ member
    X = np.hstack([G, B]) * np.sqrt(wt)[:, None]
    y = flux * np.sqrt(wt)
    N = X.T @ X
    N[np.diag_indices_from(N)] *= 1 + 1e-10
    c = np.linalg.solve(N, X.T @ y)
    return float(np.sum((y - X @ c) ** 2))


def _fit_velocity(wave, flux, wt, lines, member, sigma0, vmax=10.0):
    """Minimize the chi^2 of a synthetic sky over the velocity and the LSF width (alternating 1D searches).

    Returns the velocity and its formal error (from the curvature of chi^2,
    scaled by the reduced chi^2 when it is above 1); NaN if the velocity is at
    the search limit.
    """
    x = np.arange(len(wave), dtype=float)
    nk = max(len(wave) // 60, 1)
    t = np.r_[[x[0]] * 4, np.linspace(x[0], x[-1], nk + 1)[1:-1], [x[-1] + 1e-9] * 4]
    B = BSpline.design_matrix(x, t, 3).toarray()

    def chi2(v, sig):
        return _synthetic_sky_chi2(wave, flux, wt, lines, member, v, sig, B)

    v, sig = 0.0, sigma0
    for _ in range(2):
        sig = minimize_scalar(lambda q: chi2(v, q), bounds=(0.5 * sigma0, 2.0 * sigma0), method="bounded",
                              options=dict(xatol=1e-3 * sigma0)).x
        v = minimize_scalar(lambda q: chi2(q, sig), bounds=(-vmax, vmax), method="bounded",
                            options=dict(xatol=0.005)).x
    if abs(v) > 0.95 * vmax:
        return np.nan, np.nan
    h = 0.05
    c0, c1, c2 = chi2(v - h, sig), chi2(v, sig), chi2(v + h, sig)
    curv = (c0 - 2 * c1 + c2) / h**2
    dof = max(len(wave) - member.shape[1] - B.shape[1] - 2, 1)
    err = np.sqrt(2.0 / curv * max(c1 / dof, 1.0)) if curv > 0 else np.nan
    return float(v), float(err)


def sky_lines_only(sky):
    """Subtract the running minimum (60 pixels), with a floor of 0; missing pixels stay NaN.

    Interpolate missing values for the minimum filter. A zero there would
    make the neighboring continuum look like an emission line.
    """
    sky = np.asarray(sky)
    good = np.isfinite(sky)
    if not good.any():
        return np.full_like(sky, np.nan, dtype=float)
    x = np.arange(len(sky))
    filled = sky if good.all() else np.interp(x, x[good], sky[good])
    return np.where(good, np.clip(sky - ndimage.minimum_filter1d(filled, 60, mode="nearest"), 0, None), np.nan)


def sky_zero_point(sky, wave, var, resolution, sys_kms, nseg=4, min_snr=10.0, max_err=1.0):
    """Return the velocity offset (km/s) of a sky model against a synthetic sky from catalog lines.

    ``wave`` is the wavelength grid of one fiber and ``var`` the variance of
    the sky model on it. The catalog lines (``sky_vacuum.csv``, outside the
    nebular windows) closer than 1.5 FWHM form a group with fixed relative
    intensities (the catalog values). Each group has a free amplitude. The fit
    has one velocity, one Gaussian LSF width and a smooth continuum. The
    function cuts the range into ``nseg`` segments. A segment gives a velocity
    if it has a group brighter than ``min_snr`` times its noise, its error is
    below ``max_err`` km/s, and the fit is not at the search limit. Each
    segment error includes the systematic term ``sys_kms`` (catalog
    wavelengths of blended lines, line shape; an instrument value). Returns
    the inverse-variance mean and its error, and the per-segment (center,
    velocity, error). With 3 or more segments, the error comes from their
    scatter; else it is the formal error.
    """
    ok = np.isfinite(wave) & np.isfinite(var) & (var > 0)
    wave, var = wave[ok], var[ok]
    flux = sky(wave)
    good = np.isfinite(flux)
    wave, var, flux = wave[good], var[good], flux[good]
    cat = load_linelist("sky_vacuum.csv", (wave[0] - 2, wave[-1] + 2))
    cat = cat[~nebular_mask(cat["wave"])]
    fwhm = np.median(wave) / resolution
    out = []
    for seg in np.array_split(np.arange(len(wave)), nseg):
        w, f, vr = wave[seg], flux[seg], var[seg]
        c = cat[(cat["wave"] > w[0] + fwhm) & (cat["wave"] < w[-1] - fwhm)]
        if len(c) == 0:
            continue
        group = np.r_[0, np.cumsum(np.diff(c["wave"]) > 1.5 * fwhm)]
        member = np.zeros((len(c), group[-1] + 1))
        member[np.arange(len(c)), group] = c["intensity"]
        if np.max(sky_lines_only(f) / np.sqrt(vr)) < min_snr:
            continue
        v, err = _fit_velocity(w, f, 1.0 / vr, c["wave"], member, fwhm / 2.3548)
        if np.isfinite(err) and err < max_err:
            out.append((float(np.mean(w)), v, float(np.hypot(err, sys_kms))))
    if not out:
        return np.nan, np.nan, []
    a = np.array(out)
    wt = 1.0 / a[:, 2] ** 2
    v = float(np.sum(wt * a[:, 1]) / np.sum(wt))
    err = float(np.std(a[:, 1], ddof=1) / np.sqrt(len(a))) if len(a) >= 3 else float(1.0 / np.sqrt(np.sum(wt)))
    return v, err, out


def sky_slope(segments, min_segments=3):
    """Fit a straight line to the segment velocities of :func:`sky_zero_point`: ``(slope, error, center)``.

    ``segments`` holds ``(center, velocity, error)`` of each segment. The
    slope is in km/s per 1000 A, and its error comes from the errors of the
    segments. ``center`` is the weighted mean wavelength of the segments
    (Angstrom): there the line has the weighted mean velocity, which is the
    zero point of :func:`sky_zero_point`. A slope is a tilt of the wavelength
    scale against the sky lines. Returns NaN values with fewer than
    ``min_segments`` segments.
    """
    a = np.asarray(segments, float).reshape(-1, 3)
    a = a[np.isfinite(a).all(axis=1) & (a[:, 2] > 0)]
    if len(a) < min_segments:
        return np.nan, np.nan, np.nan
    wt = 1.0 / a[:, 2] ** 2
    x0 = float(np.sum(wt * a[:, 0]) / np.sum(wt))
    v0 = float(np.sum(wt * a[:, 1]) / np.sum(wt))
    sxx = float(np.sum(wt * (a[:, 0] - x0) ** 2))
    if not sxx > 0:
        return np.nan, np.nan, np.nan
    return float(1000.0 * np.sum(wt * (a[:, 0] - x0) * (a[:, 1] - v0)) / sxx), float(1000.0 / np.sqrt(sxx)), x0
