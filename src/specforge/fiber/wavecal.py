"""Wavelength calibration of single-order fiber spectra from an arc lamp.

``fiber_wavelengths`` starts the solution of each fiber from a seed (the
wavelengths of a checked night), refines it with
:func:`~specforge.core.wavecal.identify_and_fit` and propagates it along the
slit, fiber by fiber. ``joint_fit`` fits the lines of all fibers with one
model.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from numpy.polynomial import chebyshev as C

from ..core.wavecal import C_KMS, find_lines, identify_and_fit


def _xshift(a, b, maxlag=40):
    """Shift (rows) of spectrum ``a`` relative to ``b`` from their cross-correlation (arcsinh-scaled)."""
    a = np.arcsinh(np.nan_to_num(a) / max(np.nanpercentile(a, 90), 1))
    b = np.arcsinh(np.nan_to_num(b) / max(np.nanpercentile(b, 90), 1))
    cc = np.fft.irfft(np.fft.rfft(a) * np.conj(np.fft.rfft(b)), n=len(a))
    lags = np.r_[np.arange(0, maxlag + 1), np.arange(-maxlag, 0)]
    vals = np.r_[cc[:maxlag + 1], cc[-maxlag:]]
    j = int(np.argmax(vals))
    jm, jp = (j - 1) % len(vals), (j + 1) % len(vals)
    den = vals[jm] - 2 * vals[j] + vals[jp]
    return lags[j] + (0.5 * (vals[jm] - vals[jp]) / den if den != 0 else 0.0)


def cv_degree(lines, ny, degrees=range(3, 9), nfold=5, nboot=200):
    """Choose the polynomial degree of 1D wavelength solutions by cross-validation.

    ``lines`` is a list of ``(pix, wave)`` arrays, one per fiber. In each fiber
    the lines, sorted by pixel, go into ``nfold`` interleaved groups. A
    Chebyshev fit to the other groups predicts each group. The robust rms
    (pixels) of the residuals of all fibers is the CV error of a degree. The
    function applies the one-standard-error rule. It returns the lowest degree
    whose CV error is above the best by less than the standard error of the
    difference (paired bootstrap over the lines). It also returns the CV error
    of each degree. All degrees use the same fibers. Each training fold must
    have at least as many lines as the largest model has coefficients.
    Degrees that no fiber can support leave the comparison.
    """
    lines = list(lines)
    train_counts = [len(pix) - (len(pix) + nfold - 1) // nfold for pix, _ in lines]
    degrees = [d for d in degrees if any(n > d for n in train_counts)]
    if not degrees:
        raise ValueError("too few arc lines for wavelength degree selection")
    res = {d: [] for d in degrees}
    grid = np.linspace(-1, 1, ny)
    for (pix, wave), ntrain in zip(lines, train_counts):
        if ntrain <= max(degrees):
            continue
        pix, wave = np.asarray(pix, float), np.asarray(wave, float)
        yh = 2.0 * pix / (ny - 1) - 1.0
        disp = np.abs(np.gradient(C.chebval(grid, C.chebfit(yh, wave, 3))))
        d_line = disp[np.clip(np.round(pix).astype(int), 0, ny - 1)]
        fold = np.argsort(np.argsort(pix)) % nfold
        for d in degrees:
            r = np.zeros(len(yh))
            for q in range(nfold):
                tr = fold != q
                r[~tr] = (wave[~tr] - C.chebval(yh[~tr], C.chebfit(yh[tr], wave[tr], d))) / d_line[~tr]
            res[d].append(r)
    absres = {d: np.abs(np.concatenate(res[d])) for d in degrees}
    return _one_se(absres, sorted(degrees), nboot)


def _one_se(absres, order, nboot):
    """The one-standard-error rule: the first model in ``order`` (simplest first) whose CV error is above the best
    by less than the standard error of the difference (paired bootstrap over the lines). ``absres[key]`` holds the
    absolute CV residuals of a model. Returns the chosen key and the CV error (robust rms) of each model."""
    rms = {d: float(1.4826 * np.median(a)) for d, a in absres.items()}
    best = min(rms, key=rms.get)
    n = len(absres[best])
    idx = np.random.default_rng(0).integers(0, n, (nboot, n))
    boot_best = 1.4826 * np.median(absres[best][idx], axis=1)
    for d in order:
        se = np.std(1.4826 * np.median(absres[d][idx], axis=1) - boot_best)
        if rms[d] - rms[best] <= se:
            return d, rms
    return best, rms


def _score(sol):
    """Quality of a solution: lines per unit rms. A misidentification gives fewer lines and a larger rms."""
    return -np.inf if sol is None else sol.nlines / sol.rms_pix


def _sweep(arc_flux, solve, sols, deg, lit, max_sweeps=4):
    """Refit each fiber from the solutions of its neighbors along the slit, until no fiber changes.

    A sweep goes along the slit in both directions. Each fiber gets the
    solution of the previous fiber, shifted by the cross-correlation of the two
    arc spectra, as the seed of a new fit. The new fit replaces the old one if
    its score (:func:`_score`) is better by more than 2%. A fit is skipped if
    the seed agrees with the current solution to 0.25 pixel everywhere.
    Returns the number of replaced fits.
    """
    ny = arc_flux.shape[1]
    rows = np.arange(ny, dtype=float)
    order = np.nonzero(lit)[0]
    replaced = 0
    for _ in range(max_sweeps):
        n = 0
        for seq in (order, order[::-1]):
            prev = None
            for k in seq:
                if prev is not None:
                    sh, sp = _xshift(arc_flux[k], arc_flux[prev]), sols[prev]
                    cur = sols.get(k)
                    if cur is None or np.max(np.abs(sp.wavelength(rows - sh) - cur.wavelength(rows))
                                             / np.abs(cur.dispersion(rows))) > 0.25:
                        s = solve(k, lambda y, sp=sp, sh=sh: sp.wavelength(np.asarray(y, float) - sh), deg)
                        if _score(s) > 1.02 * _score(cur):
                            sols[k] = s
                            n += 1
                            replaced += cur is not None
                if k in sols:
                    prev = k
        if n == 0:
            break
    return replaced


def common_offsets(sols, min_frac=0.2):
    """Return the catalog wavelengths and the median residual (pixels) of each line over all fibers.

    Only lines found in at least ``min_frac`` of the fibers (minimum 10) are
    returned. At the resolving power of a fiber spectrograph many arc lines
    are blends. Their measured centers have an offset from the catalog
    wavelength that is the same in all fibers.
    """
    w = np.concatenate([s.lines["wave"] for s in sols.values()])
    r = np.concatenate([s.lines["resid_pix"] for s in sols.values()])
    u, inv = np.unique(w, return_inverse=True)
    o = np.argsort(inv, kind="stable")
    med = np.array([np.median(g) for g in np.split(r[o], np.cumsum(np.bincount(inv))[:-1])])
    ok = np.bincount(inv) >= max(10, min_frac * len(sols))
    return u[ok], med[ok]


SEED_DEGREE = 5  # polynomial degree of the fit from the seed and of the first sweep


def _joint_design(yh, sh, dy, ds):
    """Products of Chebyshev polynomials in the row and the slit position, without the constant term (the zero
    points of the fibers include it)."""
    return (C.chebvander(yh, dy)[:, :, None] * C.chebvander(sh, ds)[:, None, :]).reshape(len(yh), -1)[:, 1:]


def _solve_with_zero_points(G, lam, idx, nz, use):
    """Least squares ``lam = G c + z[idx]`` with one free zero point per fiber, on the lines ``use``.

    The zero points are eliminated first: the fit uses the deviations from the mean of each fiber. Returns ``c`` and
    ``z`` (NaN for a fiber without lines).
    """
    n = np.bincount(idx[use], minlength=nz).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        gm = np.array([np.bincount(idx[use], weights=g, minlength=nz) for g in G[use].T]).T / n[:, None]
        lm = np.bincount(idx[use], weights=lam[use], minlength=nz) / n
    c, *_ = np.linalg.lstsq(G[use] - gm[idx[use]], lam[use] - lm[idx[use]], rcond=None)
    return c, lm - gm @ c


def joint_fit(sols, slit, ny, deg_y=None, degrees_y=range(3, 9), degrees_s=range(0, 5), nfold=5, nboot=200,
              exclude=None):
    """Fit the arc lines of all fibers with one model, ``lambda(y, k) = P(y, s_k) + z_k``.

    ``sols`` maps each fiber ``k`` to its own solution (its identified lines
    are used). ``P`` is a 2D Chebyshev polynomial in the row ``y`` and the
    slit position ``s_k`` (``slit[k]``, any unit), and ``z_k`` is the zero point
    of fiber ``k``. The optics change smoothly along the slit, so all fibers
    share the shape of the solution. Each fiber alone has few lines near the
    ends of the detector, and its own polynomial is badly constrained there.
    The zero point of each fiber stays free (the fibers are not exactly on one
    line in the slit).

    ``exclude`` gives catalog lines that must leave the joint fit, including
    lines in a retained fiber solution whose individual refit failed. A
    fiber needs at least three remaining lines, also after outlier rejection.
    The shared model determines its shape; its lines determine its zero point.

    Lines more than 3 robust sigma from the fit are rejected (iterated). The
    degrees in ``y`` (``deg_y``, or the CV choice from ``degrees_y``) and along
    the slit (``degrees_s``) come from a cross-validation with ``nfold``
    interleaved groups of the lines of each fiber, and the one-standard-error
    rule (fewest coefficients first). Returns ``(wave, qc, info)``: the
    wavelength of every row of every fiber in ``sols`` (``(len(slit), ny)``,
    NaN for the other fibers), ``qc[k] = (nlines, rms_pix, rms_kms)`` from the
    residuals of fiber ``k``, and the degrees with their CV table.
    """
    excluded_count = 0
    if exclude is not None:
        clean = {}
        for k, s in sols.items():
            lines = s.lines[~np.isin(s.lines["wave"], exclude)]
            excluded_count += s.nlines - len(lines)
            if len(lines) >= 3:
                clean[k] = replace(s, lines=lines, nlines=len(lines))
        sols = clean
    sols = {k: s for k, s in sols.items() if s.nlines >= 3}
    if not sols:
        raise RuntimeError("no fibers with enough clean arc lines for the joint wavelength fit")
    ks = sorted(sols)
    nz = len(ks)
    idx = np.concatenate([np.full(sols[k].nlines, i) for i, k in enumerate(ks)])
    pix = np.concatenate([sols[k].lines["pix"] for k in ks])
    lam = np.concatenate([sols[k].lines["wave"] for k in ks])
    disp = np.concatenate([np.abs(sols[k].dispersion(sols[k].lines["pix"])) for k in ks])
    slit = np.asarray(slit, float)
    s_lo, s_hi = float(np.min(slit[ks])), float(np.max(slit[ks]))
    sh_f = 2.0 * (slit - s_lo) / max(s_hi - s_lo, 1e-9) - 1.0
    yh, sh = 2.0 * pix / (ny - 1) - 1.0, sh_f[np.asarray(ks)[idx]]
    degrees_y = [deg_y] if deg_y is not None else list(degrees_y)
    degrees_s = [d for d in degrees_s if d < nz] or [0]

    def fit(dy, ds):
        G = _joint_design(yh, sh, dy, ds)
        good = np.ones(len(lam), bool)
        for _ in range(10):
            c, z = _solve_with_zero_points(G, lam, idx, nz, good)
            r = (lam - G @ c - z[idx]) / disp
            new = np.abs(r) < 3.0 * 1.4826 * np.nanmedian(np.abs(r[good]))
            counts = np.bincount(idx[new], minlength=nz)
            new &= counts[idx] >= 3
            if not new.any():
                raise RuntimeError("no fibers with three arc lines after joint-fit rejection")
            if (new == good).all():
                break
            good = new
        else:
            c, z = _solve_with_zero_points(G, lam, idx, nz, good)
            r = (lam - G @ c - z[idx]) / disp
        return c, z, r, good

    *_, good = fit(max(degrees_y), min(2, max(degrees_s)))
    fold = np.zeros(len(lam), int)
    for i in range(nz):
        m = np.nonzero(idx == i)[0]
        fold[m[np.argsort(pix[m])]] = np.arange(len(m)) % nfold
    absres = {}
    for dy in degrees_y:
        for ds in degrees_s:
            G = _joint_design(yh, sh, dy, ds)
            r = np.full(len(lam), np.nan)
            for q in range(nfold):
                c, z = _solve_with_zero_points(G, lam, idx, nz, good & (fold != q))
                t = fold == q
                r[t] = (lam[t] - G[t] @ c - z[idx[t]]) / disp[t]
            absres[(dy, ds)] = np.abs(r[good])
    ok = np.all([np.isfinite(a) for a in absres.values()], axis=0)  # lines of fibers with lines in every fold
    absres = {d: a[ok] for d, a in absres.items()}
    (dy, ds), cv = _one_se(absres, sorted(absres, key=lambda d: ((d[0] + 1) * (d[1] + 1), d)), nboot)
    c, z, r, good = fit(dy, ds)
    rows = np.arange(ny, dtype=float)
    t = C.chebvander(2.0 * rows / (ny - 1) - 1.0, dy)
    wave = np.full((len(slit), ny), np.nan)
    qc = {}
    for i, k in enumerate(ks):
        m = good & (idx == i)
        if not np.isfinite(z[i]) or m.sum() < 3:
            continue
        ts = C.chebvander(sh_f[k:k + 1], ds)[0]
        wave[k] = (t[:, :, None] * ts[None, None, :]).reshape(ny, -1)[:, 1:] @ c + z[i]
        qc[k] = (int(m.sum()), float(np.std(r[m])), float(np.std(r[m] * disp[m] / lam[m] * C_KMS)))
    info = dict(deg_y=int(dy), deg_s=int(ds), rms_pix=float(np.std(r[good])), rejected=int((~good).sum()),
                cv_rms={f"{a},{b}": round(v, 4) for (a, b), v in cv.items()})
    if excluded_count:
        info["excluded_from_retained_fits"] = int(excluded_count)
    if len(qc) < nz:
        info["fibers_lost_in_rejection"] = nz - len(qc)
    return wave, qc, info


SEED_MAX_SHIFT = 25.0  # pixels: largest shift of an arc against its seed solution
SEED_MIN_LINES = 15  # lines that must match the line list at the shift
SEED_CONTRAST = 1.5  # the best shift needs this many times the matches of any other shift


def seed_shift(pix, seed_wave, cat, max_shift=SEED_MAX_SHIFT, step=0.25, tol_px=0.7):
    """Return the shift (pixels) at which detected lines match a line list through a seed solution.

    ``pix`` are the detected line positions, ``seed_wave`` the wavelength of
    each row from an earlier calibration of the same fiber, and ``cat`` the
    sorted line list. The function tries the shifts from ``-max_shift`` to
    ``max_shift``: a line at ``pix`` has the wavelength
    ``seed_wave(pix + shift)``, and it matches if a line of the list is
    within ``tol_px`` pixels. Returns ``(shift, matches, second)``;
    ``second`` is the largest number of matches at a shift that differs from
    the best by more than 2 pixels (the ambiguity).
    """
    rows = np.arange(len(seed_wave), dtype=float)
    shifts = np.arange(-max_shift, max_shift + step, step)
    lam = np.interp(pix[None, :] + shifts[:, None], rows, seed_wave)
    disp = np.interp(pix, rows, np.abs(np.gradient(seed_wave)))
    j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
    r = np.minimum(np.abs(lam - cat[j - 1]), np.abs(cat[j] - lam)) / disp[None, :]
    n = (r < tol_px).sum(axis=1)
    plateau = np.nonzero(n == n.max())[0]
    i = int(plateau[len(plateau) // 2])
    other = np.abs(shifts - shifts[i]) > 2.0
    return float(shifts[i]), int(n[i]), int(n[other].max()) if other.any() else 0


def fiber_wavelengths(arc_flux, arc_var, linelist, seed, max_offset=0.1, slit=None, verbose=False):
    """Return the vacuum wavelength of every pixel of every fiber, shape ``(nfiber, ny)``, and QC.

    1. Seed: ``seed`` holds the wavelengths of an earlier calibration, shape
       ``(nfiber, ny)`` (NaN rows: no seed). For each lit fiber with a seed,
       :func:`seed_shift` gives the shift of its lines against the seed, and
       the fit with :func:`~specforge.core.wavecal.identify_and_fit` follows
       (degree ``SEED_DEGREE``). The shift must be unique. Without a seeded
       solution in any fiber the function stops with a ``RuntimeError``: a
       solution without a seed can lock onto wavelengths that are wrong by a
       few pixels when the arc has few lines.
    2. Propagation (:func:`_sweep`): each fiber starts from the solution of its
       neighbor. The sweeps continue until no fiber changes. Thus a fiber
       with a partial solution (for example, no correct lines at one end of
       the detector) gets the solution of its neighbors.
    3. Degree: :func:`cv_degree` chooses the polynomial degree from the lines
       of all fibers. All fibers are then fitted again with that degree,
       followed by one more sweep.
    4. Blends: a catalog line whose median residual over all fibers
       (:func:`common_offsets`) is larger than ``max_offset`` pixels is
       removed from the fit. The fits and the degree choice are then repeated.
       The removed lines still count as neighbors in the blend guard. A fit
       needs 26 lines before the removal and 2 lines per coefficient after it.
       A fiber whose new fit fails keeps its previous solution.

    Returns ``(wave, qc, boot)``; ``qc[k] = (nlines, rms_pix, rms_kms)`` and
    ``boot`` has the seed values (the fiber with the best seeded fit, the
    number of seeded fibers and their median shift), the chosen degree and
    its CV table.
    """
    nf, ny = arc_flux.shape
    lit = np.array([np.isfinite(arc_flux[k]).mean() > 0.9 and np.nanmedian(arc_flux[k]) > 0 for k in range(nf)])
    spectra = [(np.nan_to_num(arc_flux[k]), np.nan_to_num(arc_var[k], nan=1e12)) for k in range(nf)]
    detections, excluded = {}, None

    def detect(k):
        if k not in detections:
            detections[k] = find_lines(*spectra[k], nsigma=5.0)
        return detections[k]

    def solve(k, model, d):
        try:
            s = identify_and_fit(detect(k), model, ny, linelist, d, exclude=excluded,
                                 min_lines=20 if excluded is None else 2 * (d + 1))
        except RuntimeError:
            return None
        # Before the blend removal, a fit needs 26 lines: a guard against chance identifications. After it, each
        # seed is an established solution, and the removal leaves fewer lines: 2 lines per coefficient are enough.
        nmin = 26 if excluded is None else 2 * (d + 1)
        return s if (s.nlines >= nmin and s.rms_pix < 0.8) else None

    def refit(sols, d):
        """Fit each fiber again, seeded by its solution; a fiber whose new fit fails keeps its solution."""
        new = {k: solve(k, lambda y, s=s: s.wavelength(np.asarray(y, float)), d) for k, s in sols.items()}
        return {k: s if new[k] is None else new[k] for k, s in sols.items()}

    cat = np.sort(linelist["wave"])
    rows = np.arange(ny, dtype=float)
    sols, shifts = {}, {}
    for k in np.nonzero(lit)[0]:
        if not np.isfinite(seed[k]).all():
            continue
        L = find_lines(*spectra[k], nsigma=10, max_lines=150)
        if len(L) < SEED_MIN_LINES:
            continue
        shift, n, second = seed_shift(np.asarray(L["pix"], float), seed[k], cat)
        if n < SEED_MIN_LINES or n < SEED_CONTRAST * second:
            continue
        sol = solve(k, lambda y, k=k, shift=shift: np.interp(np.asarray(y, float) + shift, rows, seed[k]), SEED_DEGREE)
        if sol is not None:
            sols[int(k)], shifts[int(k)] = sol, shift
    if not sols:
        raise RuntimeError(f"the arc lines of none of the {int(lit.sum())} lit fibers match their seed solution "
                           "(fiber.wavecal.seed_shift): the arc seed does not fit this setup")
    boot = dict(seed=True, fiber=max(sols, key=lambda k: _score(sols[k])), seeded_fibers=len(sols),
                seed_shift_px=float(np.median(list(shifts.values()))))
    nchanged = _sweep(arc_flux, solve, sols, SEED_DEGREE, lit)
    deg, cv = cv_degree([(s.lines["pix"], s.lines["wave"]) for s in sols.values()], ny)
    if deg != SEED_DEGREE:
        sols = refit(sols, deg)
        nchanged += _sweep(arc_flux, solve, sols, deg, lit)
    excluded = np.array([])
    for _ in range(3):
        u, med = common_offsets(sols)
        new = u[np.abs(med) > max_offset]
        if len(new) == 0:
            break
        excluded = np.union1d(excluded, new)
        sols = refit(sols, deg)
        nchanged += _sweep(arc_flux, solve, sols, deg, lit)
    d2, cv = cv_degree([(s.lines["pix"], s.lines["wave"]) for s in sols.values()], ny)
    if d2 != deg:
        deg = d2
        sols = refit(sols, deg)
        nchanged += _sweep(arc_flux, solve, sols, deg, lit)
    boot = dict(boot, cv_rms={int(d): round(v, 4) for d, v in cv.items()}, degree=int(deg),
                sweep_changes=int(nchanged), excluded=[float(x) for x in excluded])
    wave, qc, joint = joint_fit(sols, np.arange(nf, dtype=float) if slit is None else np.asarray(slit, float), ny,
                                exclude=excluded)
    boot = dict(boot, joint=joint)
    if verbose:
        r = np.array([v[1] for v in qc.values()])
        print(f"    wavelengths: {len(sols)}/{lit.sum()} lit fibers, degree {deg}, {nchanged} fits replaced in sweeps, "
              f"{len(excluded)} blended lines excluded, seed in {boot['seeded_fibers']} fibers (shift "
              f"{boot['seed_shift_px']:+.2f} px); joint fit degrees {joint['deg_y']} (rows) x {joint['deg_s']} "
              f"(slit), rms median {np.median(r):.3f} px")
    return wave, qc, boot
