"""Crosstalk-aware extraction of fiber spectra, the background between the fibers, and the halo of the fibers.

The extraction fits all fiber amplitudes of a row at the same time, after the
subtraction of a smooth background. Thus light that spills from one fiber
into its neighbors (crosstalk) goes to the correct fiber. The normal matrix of
one row is banded (each fiber overlaps at most ``bw`` neighbors on each side),
so a banded Cholesky solver gives the amplitudes and their variances.

The halo of a fiber reaches farther than its profile. :func:`halo_weight`
gives the halo profile of the instrument; :func:`neighbor_light` gives the
halo light in the extracted spectra, and :func:`halo_image` gives it per
detector pixel.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
from numba import njit, prange
from numpy.lib.stride_tricks import sliding_window_view
from scipy.fft import irfft, next_fast_len, rfft
from scipy.ndimage import median_filter

from ..core.background import scattered_light
from .trace import FiberTraceSet


@njit(cache=True)
def band_cholesky_solve(A, b, bw):
    """Solve the symmetric positive-definite banded system A x = b; also return diag(A^-1).

    Storage: ``A[k, j] = A_{j, j+k}`` for ``k <= bw``. The diagonal of the
    inverse comes from the Takahashi recursion.
    """
    n = A.shape[1]
    L = np.zeros((bw + 1, n))  # L[k, j] = L_{j+k, j}
    for j in range(n):
        s = A[0, j]
        for k in range(1, bw + 1):
            if j - k >= 0:
                s -= L[k, j - k] ** 2
        if s <= 0:
            s = 1e-12
        L[0, j] = np.sqrt(s)
        for k in range(1, bw + 1):
            if j + k < n:
                t = A[k, j]
                for m in range(1, bw + 1 - k + 1):
                    if j - m >= 0 and m + k <= bw:
                        t -= L[m + k, j - m] * L[m, j - m]
                L[k, j] = t / L[0, j]
    # Forward and backward substitution.
    y = np.zeros(n)
    for j in range(n):
        t = b[j]
        for k in range(1, bw + 1):
            if j - k >= 0:
                t -= L[k, j - k] * y[j - k]
        y[j] = t / L[0, j]
    x = np.zeros(n)
    for j in range(n - 1, -1, -1):
        t = y[j]
        for k in range(1, bw + 1):
            if j + k < n:
                t -= L[k, j] * x[j + k]
        x[j] = t / L[0, j]
    # Selected inverse (Takahashi): S_ij for |i - j| <= bw.
    S = np.zeros((bw + 1, n))  # S[k, j] = Sigma_{j, j+k}
    for j in range(n - 1, -1, -1):
        ljj = L[0, j]
        for k in range(bw, 0, -1):
            if j + k >= n:
                continue
            t = 0.0
            for m in range(1, bw + 1):
                if j + m < n:
                    i2, j2 = j + m, j + k
                    a, c = (i2, j2) if i2 <= j2 else (j2, i2)
                    if c - a <= bw:
                        t += L[m, j] * S[c - a, a]
            S[k, j] = -t / ljj
        t = 0.0
        for m in range(1, bw + 1):
            if j + m < n:
                t += L[m, j] * S[m, j]
        S[0, j] = 1.0 / (ljj * ljj) - t / ljj
    return x, S[0]


@njit(cache=True)
def _template_value(u, u0, du, tmpl):
    """Linear interpolation of the profile template at ``u`` (0 outside the grid)."""
    t = (u - u0) / du
    k = int(np.floor(t))
    if k < 0 or k >= len(tmpl) - 1:
        return 0.0
    f = t - k
    return tmpl[k] * (1 - f) + tmpl[k + 1] * f


@njit(parallel=True, cache=True)
def _extract_rows(img, var, mask, bkg, centers, sigmas, halfw, read_noise, niter, bw, u0, du, tmpl, err_floor,
                  peak_floor):
    """Fit all fiber amplitudes of each row jointly, with pixel-integrated profiles (numba kernel).

    The profile of fiber j is ``tmpl((x - c_j) / s_j) / s_j``; ``tmpl`` is sampled
    on a uniform grid from ``u0`` with step ``du`` and has unit integral. An
    empty template selects a Gaussian. Each fit iterates ``niter`` times. The
    weights come from the model variance: the model plus the subtracted
    background ``bkg`` (photon noise) plus the read noise. Pixels more than 6
    sigma from the model are rejected. ``err_floor`` adds a fractional model
    error to the rejection threshold (profile-shape errors on bright frames).
    ``peak_floor`` adds a model error that is a fraction of the peak of the
    brightest fiber at the pixel: the profile of starlight differs from that of
    the lamp flat in the wings by up to this fraction of the peak.

    The third output is the leak factor of each fiber and row: the flux that
    the fit gives for a flat pedestal of ``1 / sum P^2`` per pixel (a faint
    halo), with the weights of the fit. It is 1 for uniform weights. With the
    model weights, a bright fiber gets more of a pedestal, because its central
    pixels have less weight.

    The fourth output is the derivative of the variance of a fiber row to its
    flux, ``var^2 sum(w^2 P^3)``: 1 for pure photon noise, up to 1.2 when the
    read noise dominates. The variance of a row comes from its fitted flux,
    so it follows the noise of the row. With the derivative, a later step can
    give the variance at the expected flux instead.
    """
    ny, nx = img.shape
    nf = centers.shape[0]
    flux = np.full((nf, ny), np.nan)
    fvar = np.full((nf, ny), np.nan)
    leak = np.full((nf, ny), np.nan)
    dvar = np.full((nf, ny), np.nan)
    for y in prange(ny):
        lo = np.empty(nf, np.int64)
        hi = np.empty(nf, np.int64)
        for j in range(nf):
            lo[j] = max(int(np.floor(centers[j, y] - halfw * sigmas[j, y])), 0)
            hi[j] = min(int(np.ceil(centers[j, y] + halfw * sigmas[j, y])) + 1, nx)
        x0, x1 = lo.min(), hi.max()
        npx = x1 - x0
        if npx <= 0:
            continue
        # Profile values P[j, q] for the pixels of fiber j (stored over its window).
        width = 0
        for j in range(nf):
            width = max(width, hi[j] - lo[j])
        P = np.zeros((nf, width))
        for j in range(nf):
            c, sg = centers[j, y], sigmas[j, y]
            for q in range(hi[j] - lo[j]):
                xp = lo[j] + q
                if len(tmpl) == 0:
                    s2 = sg * np.sqrt(2.0)
                    P[j, q] = 0.5 * (math.erf((xp + 0.5 - c) / s2) - math.erf((xp - 0.5 - c) / s2))
                else:  # mean of 5 sub-pixel samples
                    acc = 0.0
                    for t in range(5):
                        acc += _template_value((xp - 0.4 + 0.2 * t - c) / sg, u0, du, tmpl)
                    P[j, q] = acc / (5.0 * sg)
        w = np.zeros(npx)
        d = np.zeros(npx)
        for p in range(npx):
            d[p] = img[y, x0 + p]
            w[p] = 0.0 if mask[y, x0 + p] != 0 else 1.0 / max(var[y, x0 + p], 1e-6)
        sol = np.zeros(nf)
        dg = np.zeros(nf)
        w3 = np.zeros(nf)  # sum of w^2 P^3 with the weights of the last fit
        for it in range(niter):
            A = np.zeros((bw + 1, nf))
            b = np.zeros(nf)
            for j in range(nf):
                for q in range(hi[j] - lo[j]):
                    p = lo[j] + q - x0
                    if w[p] == 0:
                        continue
                    b[j] += w[p] * P[j, q] * d[p]
                    A[0, j] += w[p] * P[j, q] ** 2
                    for k in range(1, bw + 1):
                        jj = j + k
                        if jj < nf and lo[jj] <= lo[j] + q < hi[jj]:
                            A[k, j] += w[p] * P[j, q] * P[jj, lo[j] + q - lo[jj]]
            for j in range(nf):
                A[0, j] += 1e-9 * (A[0, j] + 1e-12)
            sol, dg = band_cholesky_solve(A, b, bw)
            lk = np.full(nf, np.nan)  # leak factor with the weights of this fit
            for j in range(nf):
                sw1, sw2, s2, sw3 = 0.0, 0.0, 0.0, 0.0
                for q in range(hi[j] - lo[j]):
                    pq = P[j, q]
                    wq = w[lo[j] + q - x0]
                    sw1 += wq * pq
                    sw2 += wq * pq * pq
                    s2 += pq * pq
                    sw3 += wq * wq * pq * pq * pq
                if sw2 > 0:
                    lk[j] = s2 * sw1 / sw2
                w3[j] = sw3
            # Model, variance and outliers.
            model = np.zeros(npx)
            peak = np.zeros(npx)  # peak of the brightest fiber that reaches the pixel
            for j in range(nf):
                pmax = 0.0
                for q in range(hi[j] - lo[j]):
                    model[lo[j] + q - x0] += sol[j] * P[j, q]
                    pmax = max(pmax, P[j, q])
                for q in range(hi[j] - lo[j]):
                    peak[lo[j] + q - x0] = max(peak[lo[j] + q - x0], sol[j] * pmax)
            for p in range(npx):
                if mask[y, x0 + p] != 0:
                    continue
                v = max(model[p] + bkg[y, x0 + p], 0.0) + read_noise * read_noise
                vt = v + (err_floor * model[p]) ** 2 + (peak_floor * peak[p]) ** 2
                w[p] = 0.0 if abs(d[p] - model[p]) > 6.0 * np.sqrt(vt) else 1.0 / v
        for j in range(nf):
            if A[0, j] > 1e-6:
                flux[j, y] = sol[j]
                fvar[j, y] = dg[j]
                leak[j, y] = lk[j]
                dvar[j, y] = dg[j] * dg[j] * w3[j]
    return flux, fvar, leak, dvar


def extract_fibers(img, var, mask, traces: FiberTraceSet, read_noise, background=None, template=None,
                   halfw=4.0, niter=3, bw=2, err_floor=0.05, peak_floor=0.02, leak=False, dvar=False):
    """Extract all fibers jointly (crosstalk-aware); returns flux and variance, shape ``(nfiber, ny)``.

    With ``leak``, the function also returns the leak factor of each fiber and
    row (see ``_extract_rows``): the response of the fit to a faint halo. The
    halo correction (:func:`neighbor_light`) needs it. With ``dvar``, the
    function also returns the derivative of the variance to the flux, after
    the leak factor if both are requested.

    ``background`` (for example from :func:`fiber_background`) is subtracted
    first; its photon noise enters the weights and the variances. ``template``
    is ``(u_grid, profile)`` from :func:`~specforge.fiber.trace.profile_template`;
    None selects a Gaussian profile. ``halfw`` is the half-width of the fit
    window of each fiber, in sigma. ``bw`` is the number of neighbors on each
    side that can overlap a fiber. ``err_floor`` is the model error (fraction
    of the model) in the outlier threshold. One profile for all fibers fits
    the fibers near the detector edges to a few percent only. At the S/N of a
    lamp flat, a smaller value rejects good pixels. ``peak_floor`` is a second
    model error, a fraction of the peak of the brightest fiber at the pixel:
    the profile of starlight differs from that of the lamp flat by up to 2% of
    the peak in the wings. Without it, the rejection removes good wing pixels
    of bright stars and biases their flux. The variance model is that of one
    exposure: photon noise plus read noise.
    """
    if niter < 1:
        raise ValueError("extract_fibers requires at least one fit iteration")
    y = np.arange(traces.ny)
    cen = np.ascontiguousarray(traces.centers(y))
    sig = np.ascontiguousarray(np.clip(traces.sigmas(y), 0.5, None))
    bkg = np.zeros(img.shape) if background is None else np.ascontiguousarray(background, dtype=np.float64)
    data = img.astype(np.float64) - bkg
    if template is None:
        u0, du, tm = 0.0, 1.0, np.zeros(0)
    else:
        u0, du, tm = float(template[0][0]), float(template[0][1] - template[0][0]), np.asarray(template[1], float)
    flux, fvar, lk, dv = _extract_rows(data, var.astype(np.float64), mask, bkg, cen, sig, halfw, float(read_noise),
                                       niter, bw, u0, du, tm, err_floor, peak_floor)
    return (flux, fvar) + ((lk,) if leak else ()) + ((dv,) if dvar else ())


def fiber_background(img, traces: FiberTraceSet, nsig=3.5, step=16, smooth_rows=48.0, gap_median=5):
    """Return a smooth 2D background (scattered light) from the gaps between the fibers.

    A fiber covers +-``nsig`` sigma around its center; the gaps between the
    fibers give the background (:func:`specforge.core.background.scattered_light`).
    The strips at the detector edges are not used: a fiber that is only partly
    on the detector is not traced, and its light would enter the background.
    A running median over ``gap_median`` adjacent gaps removes the wings of very
    bright fibers (bright stars, lamp fibers) from the gap values; the scattered
    light changes over many fibers.
    """
    return scattered_light(img, _FiberEdges(traces, nsig), margin=0.5, step=step, smooth_rows=smooth_rows,
                           gap_median=gap_median)


class _FiberEdges:
    """Edges at +-``nsig`` sigma of every fiber, in the form that ``scattered_light`` uses."""

    def __init__(self, traces: FiberTraceSet, nsig):
        self.traces, self.nsig, self.norder = traces, nsig, traces.nfiber

    def left(self, i, y):
        """Left edge of fiber ``i`` at the rows ``y``: center minus ``nsig`` sigma."""
        return self.traces.center(i, y) - self.nsig * self.traces.sigma(i, y)

    def right(self, i, y):
        """Right edge of fiber ``i`` at the rows ``y``: center plus ``nsig`` sigma."""
        return self.traces.center(i, y) + self.nsig * self.traces.sigma(i, y)


HALO_TAPER = 2.0  # beyond the last tabulated distance, the halo weight falls linearly to 0 over this many pitches


def _pitch(c):
    """Median distance of adjacent traces; ``c`` has the shape (nfiber, ny)."""
    return float(np.median(np.diff(np.sort(c[:, c.shape[1] // 2]))))


def halo_weight(d, profile):
    """Return the halo weight at the distance ``d`` (in fiber pitches) for a tabulated ``profile``.

    ``profile`` is ``(distances, weights)``: the light that a fiber receives
    from a neighbor at these distances, relative to the light at the first
    distance (one pitch). The function interpolates the logarithm of the
    weights linearly. Below the first distance, the weight is the first
    weight. Beyond the last distance, the weight falls linearly to 0 over
    ``HALO_TAPER`` pitches, so the halo image has no step.
    """
    dk, lwk = np.asarray(profile[0], float), np.log(np.asarray(profile[1], float))
    d = np.asarray(d, float)
    taper = np.clip((dk[-1] + HALO_TAPER - d) / HALO_TAPER, 0.0, 1.0)
    return np.exp(np.interp(d, dk, lwk)) * taper


NEAR_REACH = 6  # pitches: the row terms of the near halo end here


def near_weight(d, term):
    """Weight of a fiber at the distance ``d`` (pitches) in a row term of the near halo.

    ``term`` 1: the fiber at one pitch (1 to that distance, 0 from 2 pitches).
    ``term`` 2: the fiber at 2 pitches (0 at 1 and at 3 pitches). ``term`` 3:
    the fibers at 3 to 5 pitches (0 at 2 and at 6 pitches). Between these
    distances the weights change linearly.
    """
    d = np.asarray(d, float)
    if term == 1:
        return np.clip(2.0 - d, 0.0, 1.0)
    if term == 2:
        return np.clip(1.0 - np.abs(d - 2.0), 0.0, 1.0)
    return np.clip(np.minimum(d - 2.0, 6.0 - d), 0.0, 1.0)


def halo_row_terms(ny, rows):
    """Return the row terms of the near halo at each of ``ny`` detector rows; shape ``(4, ny)``.

    ``rows`` has four curves ``(positions, values)``: the change of the halo
    coefficient along the rows for the light of the fiber one pitch below
    (at the lower position across the slit), of the fiber one pitch above,
    of a fiber at 2 pitches and of a fiber at 3 to 5 pitches. The positions
    are fractions of the rows (0 to 1, in the direction of the wavelength);
    the values are relative to the halo coefficient ``c1``. The function
    interpolates the values linearly; beyond the first and the last position
    a value is constant.
    """
    at = (np.arange(ny) + 0.5) / ny
    return np.array([np.interp(at, np.asarray(pos, float), np.asarray(val, float)) for pos, val in rows])


HALO_ALONG_POWER = 1.65  # the kernel of the halo along the dispersion is (1 + (dy / scale)^2)^-HALO_ALONG_POWER
HALO_ALONG_REACH = 8.0  # the kernel ends at this number of scales
# Distances (pitches) with a kernel of their own: a neighbor takes the kernel of the nearest one (in the logarithm).
HALO_ALONG_CLASSES = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 11.0, 15.0, 20.0, 27.0, 36.0)


def along_kernel(scale):
    """Return the kernel of the halo along the dispersion for a fiber at ``scale`` pixels across the slit (sum 1).

    The halo of a fiber image is the same in all directions on the detector,
    and it falls with the distance ``r`` from the fiber about as ``r^-3.3``.
    At the distance ``scale`` across the slit, the halo light of one row of
    the fiber then spreads over the rows as
    ``(1 + (dy / scale)^2)^-1.65``.
    """
    half = max(int(np.ceil(HALO_ALONG_REACH * scale)), 1)
    k = (1.0 + (np.arange(-half, half + 1) / scale) ** 2) ** -HALO_ALONG_POWER
    return k / k.sum()


class _RowSmoother:
    """Smooth the spectra of all fibers along the rows with :func:`along_kernel` (one Fourier transform for all scales).

    Rows without a value do not enter: the result is the weighted mean of the
    rows with a value under the kernel. A fiber without a value gives 0.
    """

    def __init__(self, flux, max_scale):
        good = np.isfinite(flux)
        self.ny = flux.shape[1]
        self.n = next_fast_len(self.ny + 2 * int(np.ceil(HALO_ALONG_REACH * max_scale)) + 2, real=True)
        self.f = rfft(np.where(good, flux, 0.0), self.n, axis=1)
        self.m = None if good.all() else rfft(good.astype(float), self.n, axis=1)

    def __call__(self, scale):
        k = along_kernel(scale)
        half = len(k) // 2
        kf = rfft(k, self.n)
        out = irfft(self.f * kf, self.n, axis=1)[:, half:half + self.ny]
        if self.m is not None:
            den = irfft(self.m * kf, self.n, axis=1)[:, half:half + self.ny]
        else:  # the kernel leaves the detector at the ends of the rows
            den = np.convolve(np.ones(self.ny), k, mode="full")[None, half:half + self.ny]
        return np.where(den > 0.05, out / np.maximum(den, 0.05), 0.0)


def neighbor_light(flux, traces: FiberTraceSet, profile, rows=None, along=0.0, parts=False):
    """Return the light of the neighbors of each fiber, weighted by their distance; shape ``(nfiber, ny)``.

    A fiber image has a faint halo. In the extracted spectra, fiber ``k`` then
    contains the flux ``c1 * sum_j w(d_kj) flux_j(y)`` of its neighbors ``j``
    (distance ``d_kj`` in fiber pitches). The weight ``w`` comes from the
    measured halo ``profile`` of the instrument (:func:`halo_weight`). The
    function returns the sum. The coefficient ``c1`` comes from the sky
    fibers (``fiber.pipeline``).

    The halo of the nearest fibers is not the same along the dispersion, and
    not the same on the two sides of a fiber. With ``rows``
    (:func:`halo_row_terms`), the weight of a neighbor within
    ``NEAR_REACH`` pitches at the row ``y`` is ``w(d)`` plus the row term of
    its side and distance.

    With ``along`` 0, the halo light at a row is the light of the neighbors
    at that row. The halo is as wide along the dispersion as across the slit:
    with ``along`` above 0, the spectrum of a neighbor at the distance ``D``
    (pixels across the slit) is first smoothed along the rows with
    :func:`along_kernel` of the scale ``along * D`` (``along`` 1: the same
    halo in all directions). Without this, the lines of a bright star appear
    inverted in the fibers next to it. The distances of ``HALO_ALONG_CLASSES``
    have a kernel each.

    With ``parts`` the function returns the two parts of the sum,
    ``(near, far)``: the light of the fibers within 5 pitches (the part of a
    fiber between 5 and ``NEAR_REACH`` pitches falls linearly to 0) and the
    light of the other fibers. The near halo has a fixed strength, and the
    far halo has the coefficient of the night (``fiber.pipeline``).
    """
    nf, ny = flux.shape
    if nf < 2:
        return (np.zeros((nf, ny)), np.zeros((nf, ny))) if parts else np.zeros((nf, ny))
    c = traces.centers(np.arange(ny))
    order = np.argsort(c[:, ny // 2])
    pitch = _pitch(c)
    reach = int(np.ceil(profile[0][-1] + HALO_TAPER))  # adjacent traces are at least about one pitch apart
    terms = None if rows is None else halo_row_terms(ny, rows)

    def weight(k, j, below):
        d = np.abs(c[j] - c[k]) / pitch
        w = halo_weight(d, profile)
        if terms is not None and d[ny // 2] < NEAR_REACH:
            w = w + (terms[0 if below else 1] * near_weight(d, 1) + terms[2] * near_weight(d, 2)
                     + terms[3] * near_weight(d, 3))
        return w

    out = np.zeros((nf, ny))
    near = np.zeros((nf, ny)) if parts else None
    pairs = [(k, order[b], b < a) for a, k in enumerate(order)
             for b in range(max(a - reach, 0), min(a + reach + 1, nf)) if b != a]
    mid = c[:, ny // 2]

    def add(k, j, below, f):
        light = weight(k, j, below) * f[j]
        out[k] += light
        if parts:
            share = min(max(NEAR_REACH - abs(mid[j] - mid[k]) / pitch, 0.0), 1.0)
            if share > 0:
                near[k] += share * light

    if not along > 0:
        f = np.nan_to_num(flux)
        for k, j, below in pairs:
            add(k, j, below, f)
        return (near, out - near) if parts else out
    if not pairs or not np.any(np.nan_to_num(flux)):
        return (near, out - near) if parts else out
    classes = np.log(np.array(HALO_ALONG_CLASSES))
    which = np.array([np.argmin(np.abs(classes - np.log(max(abs(mid[j] - mid[k]) / pitch, 0.5)))) for k, j, _ in pairs])
    smoother = _RowSmoother(flux, along * pitch * HALO_ALONG_CLASSES[int(which.max())])
    for m in np.unique(which):
        f = smoother(along * pitch * HALO_ALONG_CLASSES[m])
        for i in np.nonzero(which == m)[0]:
            add(*pairs[i], f)
    return (near, out - near) if parts else out


@njit(parallel=True, cache=True)
def _halo_rows(counts, centers, inner, table, step, nx, side):
    """Sum the halo of all fibers per pixel (numba kernel).

    ``table`` holds the halo weight at the distances ``0, step, 2 step, ...``
    (pixels); the kernel interpolates it linearly. A fiber adds no halo within
    ``inner`` pixels of its center (its own profile). With ``side`` +1 a
    fiber adds halo only at the pixels above its center, with -1 only below,
    with 0 on both sides.
    """
    nf, ny = counts.shape
    reach = (len(table) - 2) * step
    out = np.zeros((ny, nx))
    for y in prange(ny):
        for j in range(nf):
            f = counts[j, y]
            if not f > 0:
                continue
            c = centers[j, y]
            for x in range(max(int(c - reach), 0), min(int(c + reach) + 2, nx)):
                if side * (x - c) < 0:
                    continue
                dx = abs(x - c)
                if dx > inner[j, y] and dx <= reach:
                    u = dx / step
                    i = int(u)
                    out[y, x] += f * (table[i] + (u - i) * (table[i + 1] - table[i]))
    return out


def halo_image(counts, traces: FiberTraceSet, c1, nx, profile, template, halfw=4.0, rows=None):
    """Return the halo light of all fibers on the detector (e- per pixel), shape ``(ny, nx)``.

    Fiber ``j`` puts ``c1 * g * w(d) * counts_j(y)`` into each pixel at the
    distance ``d`` (in fiber pitches) beyond its own extraction window
    (``halfw`` sigma). ``w`` is the weight of :func:`halo_weight`. ``g`` is the
    sum of the squared profile of one fiber (``template``: ``(u, profile)``
    of :func:`~specforge.fiber.trace.profile_template`). Then the extraction of a fiber at
    the distance ``d`` gives ``c1 * w(d) * counts_j``, as in
    :func:`neighbor_light`. ``counts`` are the extracted counts (before the
    flat field), shape ``(nfiber, ny)``. With ``rows``, the weight has the
    row terms of :func:`neighbor_light`.
    """
    nf, ny = counts.shape
    y = np.arange(ny)
    c, s = traces.centers(y), traces.sigmas(y)
    sig = float(np.median(s))
    u, p = np.asarray(template[0], float), np.asarray(template[1], float)
    g = float(np.sum(p**2) * (u[1] - u[0]) / sig)
    pitch, step = _pitch(c), 0.05
    args = (np.nan_to_num(counts), np.ascontiguousarray(c), np.ascontiguousarray(halfw * s))
    dx = np.arange(0.0, (profile[0][-1] + HALO_TAPER) * pitch + 2 * step, step)
    halo = _halo_rows(*args, halo_weight(dx / pitch, profile), step, int(nx), 0)
    if rows is not None:
        terms = halo_row_terms(ny, rows)
        d = np.arange(0.0, NEAR_REACH * pitch + 2 * step, step) / pitch
        # A pixel above the center of a fiber gets its light from below: the first term.
        for term, table, side in ((0, near_weight(d, 1), 1), (1, near_weight(d, 1), -1), (2, near_weight(d, 2), 0),
                                  (3, near_weight(d, 3), 0)):
            if np.any(terms[term] != 0):
                halo += terms[term][:, None] * _halo_rows(*args, table, step, int(nx), side)
    return c1 * g * halo


def _running_nanmedian(a, width):
    """Running median along the last axis over ``width`` (odd) samples; NaN values do not enter."""
    h = width // 2
    pad = np.pad(np.asarray(a, float), [(0, 0)] * (np.ndim(a) - 1) + [(h, h)], constant_values=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # windows with only NaN values
        return np.nanmedian(sliding_window_view(pad, width, axis=-1), axis=-1)


def cosmic_ray_rows(flux, err, nsigma=6.0, contrast=0.5, width=5, wide=41, model_err=0.01):
    """Return a mask of the extracted rows that a cosmic ray hit (``flux`` and ``err``: fibers x rows).

    The joint extraction rejects pixels that do not agree with the profile of
    their row. A cosmic ray that covers the whole profile of one row agrees
    with the profile, so it stays in the extracted spectrum: as a spike of 1
    or 2 rows, narrower than the line spread function. A row is hit if

    * its flux is more than ``nsigma`` errors above the running median of
      ``width`` rows, and
    * this excess is more than ``contrast`` times the excess above the running
      median of ``wide`` rows (the continuum).

    The error includes a model error of ``model_err`` times the running
    median: bright spectra have structure at the scale of one row beyond their
    errors. For faint spectra this term is negligible. The second condition keeps the peaks of
    lines: for a line with a FWHM of 3 or more rows, the median of 5 rows at
    the peak is at least 60% of the peak, so the excess is less than 40% of
    the line. The rows next to a hit with an excess of more than 3 errors are
    hit too (the charge of a cosmic ray spreads). Only positive spikes count.
    """
    f = np.asarray(flux, float)
    e = np.asarray(err, float)
    near = _running_nanmedian(f, width)
    fill = np.where(np.isfinite(f), f, near)
    cont = median_filter(np.where(np.isfinite(fill), fill, 0.0), size=(1, wide), mode="nearest")
    with np.errstate(invalid="ignore"):
        excess = f - near
        sigma = np.sqrt(e**2 + (model_err * np.clip(near, 0, None)) ** 2)
        hit = (excess > nsigma * sigma) & (excess > contrast * (f - cont)) & (e > 0)
        side = (excess > 3 * e) & (e > 0)
    grow = np.zeros_like(hit)
    grow[:, 1:] |= hit[:, :-1]
    grow[:, :-1] |= hit[:, 1:]
    return hit | (grow & side)
