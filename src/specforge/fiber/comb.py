"""Wavelength calibration with a Fabry-Perot comb in all fibers and an arc lamp in the calibration fibers.

Some fiber spectrographs (4MOST) send the arc lamp only into the
simultaneous-calibration fibers at the ends of the slit. All other fibers get
a Fabry-Perot comb: many regular lines of unknown wavelength. The solution
has three steps (:func:`comb_wavelengths`):

1. The arc lamp gives the wavelengths of the calibration fibers
   (:func:`~specforge.fiber.wavecal.fiber_wavelengths`).
2. The comb in the same fibers then gives the wavelength of each comb line
   (:func:`comb_linelist`). The lines are equidistant in wavenumber, except
   for a slow change of the effective gap of the etalon. A polynomial of the
   line number fits the measured wavenumbers of all calibration fibers.
3. The comb lines are the line list of all fibers. A comb is periodic, so a
   seed that is wrong by one line spacing gives a good fit with wrong
   wavelengths. The identification therefore starts in the calibration
   fibers and moves along the slit, fiber by fiber
   (:func:`propagate_comb`): the solution changes by much less than one line
   spacing between adjacent fibers. One pass starts at each end of the slit.
   The two passes must agree, and each must arrive at the arc solution of
   the calibration fibers at the other end. At the end of a slitlet the
   solution can change by more than one line spacing (the high-resolution
   slit of 4MOST). There the offset comes from all comb lines of the fiber
   (:func:`line_offset`): the comb spacing changes along the detector, so
   only one offset fits all lines.

A joint fit of the lines of all fibers gives the final wavelengths
(:func:`~specforge.fiber.wavecal.joint_fit`).

The widths of the comb lines also give the line spread function of each
fiber (:func:`lsf_fwhm`): the etalon lines have a width of their own, which
the calibration fibers give, because they have the comb and the arc lamp.
"""

from __future__ import annotations

import warnings

import numpy as np

from ..core.wavecal import find_lines, identify_and_fit
from .wavecal import _xshift, cv_degree, fiber_wavelengths, joint_fit

COMB_NSIGMA = 10.0  # detection threshold of the comb lines
COMB_KNOTS = (20, 40, 80, 160, 320)  # knot spacings (comb lines) of the spline of the wavenumber against the number
# Fractions of the smallest comb spacing (pixels). The solution of a fiber can differ from its seed by STEP: the
# slitlets of a low-resolution slit have offsets of 1 to 2 pixels along the dispersion, and the nearest comb
# line is the correct one for an offset below half a spacing. The two passes along the slit, and each pass and
# the arc solutions at its far end, must agree to CLOSURE.
STEP_FRACTION = 0.45
CLOSURE_FRACTION = 0.25
# A solution with a numbering error of one line differs from the correct one by the local comb spacing, which
# changes along the detector. An offset of a slitlet is nearly constant. The difference of a solution and its
# seed can change along the rows by this fraction of the range of the comb spacing.
VARIATION_FRACTION = 0.3
# Offsets larger than STEP (the tilted slitlets of the high-resolution slit: up to 34 pixels at their ends, more
# than one comb spacing in the blue arm). The offset of a fiber against its neighbor is constant in wavelength,
# so all its comb lines match the line list at this offset. At an offset that is wrong by one comb line, only the
# lines match where the comb spacing has one value, because the spacing changes along the detector. The search
# covers WIDE_SPACINGS of the largest comb spacing. A line matches within MATCH_PX pixels. The offset is accepted
# if MATCH_FRACTION of the lines match and no other offset matches more than AMBIGUITY of that number of lines.
WIDE_SPACINGS = 2.5
MATCH_PX = 0.5
MATCH_FRACTION = 0.6
AMBIGUITY = 0.7


def _lines(flux, var, nsigma=COMB_NSIGMA):
    """Detected emission lines of one spectrum, sorted by pixel."""
    L = find_lines(np.nan_to_num(flux), np.nan_to_num(var, nan=1e12), nsigma=nsigma)
    return L[np.argsort(L["pix"])]


LSF_MAX_ERR = 0.05  # largest error of the center of a line whose width is used (pixels): bright lines only
LSF_MIN_LINES = 15  # fewest such lines for the width of a fiber
VOIGT = (0.5346, 0.2166)  # FWHM of a Voigt profile: a f_L + sqrt(b f_L^2 + f_G^2) (Olivero and Longbothum 1977)


def line_fwhm(lines):
    """Return the median FWHM (pixels) of the Gaussian fits of the bright lines of one spectrum; NaN with too few."""
    width = lines["sigma"][lines["err"] < LSF_MAX_ERR]
    return 2.3548 * float(np.median(width)) if len(width) >= LSF_MIN_LINES else np.nan


def etalon_fwhm(comb, arc):
    """Return the FWHM (pixels) of the etalon lines from the comb and arc line widths of the calibration fibers.

    A line of a Fabry-Perot etalon is close to a Lorentzian. The spectrograph
    folds it with its line spread function, which the lines of the arc lamp
    show (FWHM ``arc``; taken as a Gaussian). The measured FWHM ``comb`` of
    the comb lines follows the width of a Voigt profile (``VOIGT``). The
    function solves that relation for the FWHM of the Lorentzian; 0 where
    the comb lines are not wider than the arc lines.
    """
    a, b = VOIGT
    comb, arc = np.asarray(comb, float), np.asarray(arc, float)
    with np.errstate(invalid="ignore"):
        root = np.sqrt(np.maximum(a**2 * comb**2 - (a**2 - b) * (comb**2 - arc**2), 0.0))
        return np.where(comb > arc, (a * comb - root) / (a**2 - b), 0.0 * comb)


def lsf_fwhm(comb, etalon):
    """Return the FWHM (pixels) of the line spread function from the FWHM of the comb lines of each fiber.

    ``etalon`` is the FWHM of the etalon lines (:func:`etalon_fwhm`, one
    value for the arm). The result is the Gaussian part of the Voigt
    profile; NaN where ``comb`` has no value or is too small for a result.
    The widths are those of Gaussian fits, which do not see the wings of the
    etalon lines: for a fiber whose line spread function differs by 10% from
    that of the calibration fibers, the result is wrong by 3 to 4% toward
    their value (a simulation with Voigt profiles). The isolated sky lines
    of 4MOST agree with it within 1 to 6% (``docs/validation_4most.md``).
    """
    a, b = VOIGT
    comb = np.asarray(comb, float)
    with np.errstate(invalid="ignore"):
        rest = (comb - a * etalon) ** 2 - b * etalon**2
        return np.where((comb > a * etalon) & (rest > 0), np.sqrt(np.maximum(rest, 0.0)), np.nan)


def arc_span(flux, var, wave, linelist, min_lines=10):
    """Return the wavelength range that the arc lines of one calibration fiber cover, or None.

    A detected line counts if a line of ``linelist`` is within half a pixel
    of it, with the wavelengths ``wave`` of the fiber. Outside this range the
    arc solution is an extrapolation.
    """
    L = _lines(flux, var)
    if len(L) < min_lines or not np.isfinite(wave).all():
        return None
    rows = np.arange(len(wave), dtype=float)
    lam = np.interp(L["pix"], rows, wave)
    disp = np.abs(np.interp(L["pix"], rows, np.gradient(wave)))
    cat = np.sort(linelist["wave"])
    j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
    near = np.where(np.abs(lam - cat[j - 1]) < np.abs(lam - cat[j]), cat[j - 1], cat[j])
    match = np.abs(lam - near) < 0.5 * disp
    return (float(lam[match].min()), float(lam[match].max())) if match.sum() >= min_lines else None


def line_offset(wave, disp, cat, max_offset, min_separation):
    """Return the wavelength offset at which the lines of a fiber match a line list: ``(offset, fraction, second)``.

    ``wave`` holds the wavelengths of the detected lines of the fiber from the
    solution of another fiber, ``disp`` the dispersion there (Angstrom per
    pixel) and ``cat`` the sorted line list. The function tries all offsets up
    to ``max_offset`` (Angstrom) in steps of 0.1 pixel. ``fraction`` is the
    fraction of the lines within ``MATCH_PX`` pixels of a line of the list at
    the best offset. ``second`` is the largest fraction at an offset that
    differs from the best by more than ``min_separation`` (Angstrom): a
    measure of the ambiguity. The returned offset includes the median
    residual of the matched lines.
    """
    step = 0.1 * float(np.median(disp))
    grid = np.arange(-max_offset, max_offset + step, step)
    lam = wave[None, :] + grid[:, None]
    j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
    r = np.where(lam - cat[j - 1] < cat[j] - lam, lam - cat[j - 1], lam - cat[j]) / disp[None, :]
    match = np.abs(r) < MATCH_PX
    fraction = match.mean(axis=1)
    best = float(fraction.max())
    plateau = np.nonzero(fraction >= best - 1e-12)[0]
    i = int(plateau[len(plateau) // 2])
    other = np.abs(grid - grid[i]) > min_separation
    second = float(fraction[other].max()) if other.any() else 0.0
    offset = float(grid[i] - np.median((r[i] * disp)[match[i]])) if match[i].any() else float(grid[i])
    return offset, best, second


def comb_points(comb_flux, comb_var, wave, spans=None):
    """Return the comb lines of calibration fibers with their arc wavelengths: ``(wavenumber, to_pix, fiber)``.

    ``comb_flux`` and ``comb_var`` are the comb spectra of the calibration
    fibers and ``wave`` their arc wavelengths (vacuum Angstrom), all with the
    shape ``(nfiber, ny)``. ``spans`` gives, per fiber, the wavelength range
    that its arc lines cover (:func:`arc_span`; None: no limit, or no fiber
    if an entry is None). Only comb lines in this range are returned: beyond
    it the arc solution is an extrapolation, and its error would become the
    wavelength of the comb lines. ``to_pix`` converts a wavenumber error of a
    line to pixels (wavelength squared over dispersion).
    """
    rows = np.arange(wave.shape[1], dtype=float)
    sig, to_pix, fib = [], [], []
    for k in range(len(wave)):
        if not np.isfinite(wave[k]).all() or (spans is not None and spans[k] is None):
            continue
        pix = _lines(comb_flux[k], comb_var[k])["pix"]
        if len(pix) < 20:
            continue
        lam = np.interp(pix, rows, wave[k])
        disp = np.abs(np.interp(pix, rows, np.gradient(wave[k])))
        inside = np.ones(len(lam), bool) if spans is None else (lam >= spans[k][0]) & (lam <= spans[k][1])
        sig.append(1.0 / lam[inside]), to_pix.append((lam**2 / disp)[inside]), fib.append(np.full(inside.sum(), k))
    if not sig:
        return np.zeros(0), np.zeros(0), np.zeros(0, int)
    return np.concatenate(sig), np.concatenate(to_pix), np.concatenate(fib)


def fit_comb(sig, to_pix, knot_spacings=COMB_KNOTS):
    """Number the comb lines and fit their wavenumber against the number; returns ``(wavenumber(n), info)``.

    ``sig`` holds the measured wavenumbers of comb lines, from any number of
    fibers and arms that see the same etalon, and ``to_pix`` their conversion
    to pixels. A comb line has the wavenumber ``n / (2 d)`` with the integer
    ``n`` and the effective gap ``d`` of the etalon, which changes slowly
    with wavelength (the coatings).

    1. Measurements closer than 0.4 line spacings are one line. Each line gets
       the median of its measurements.
    2. The lines are numbered in order: a step to the next line is the
       nearest integer of the wavenumber difference over the local spacing
       (the running median of the steps), so missing lines are counted.
    3. A cubic spline of the number fits the wavenumbers, with weights in
       pixels and a rejection of lines beyond 4 robust sigma. The knot
       spacing comes from a cross-validation over every fifth line: the
       widest spacing within 5% of the best error.

    The returned function gives the wavenumber for any number: the spline
    within the fitted numbers and a constant step (its end slope) beyond
    them. ``info`` has the range of the numbers, the rms of the lines against
    the fit (pixels) and the knot spacing.
    """
    from scipy.interpolate import LSQUnivariateSpline

    order = np.argsort(sig)
    s, f = np.asarray(sig, float)[order], np.asarray(to_pix, float)[order]
    if len(s) < 40:
        raise RuntimeError(f"only {len(s)} comb lines in the range of the arc lines")
    gaps = np.diff(s)
    spacing = float(np.median(gaps[gaps > 0.25 * np.percentile(gaps, 99)]))
    start = np.r_[0, np.nonzero(gaps > 0.4 * spacing)[0] + 1, len(s)]
    line = np.array([np.median(s[a:b]) for a, b in zip(start[:-1], start[1:])])
    weight = np.array([np.median(f[a:b]) * np.sqrt(b - a) for a, b in zip(start[:-1], start[1:])])
    factor = np.array([np.median(f[a:b]) for a, b in zip(start[:-1], start[1:])])
    step = np.diff(line)
    local = np.array([np.median(w[(w > 0.6 * spacing) & (w < 1.5 * spacing)]) if np.any((w > 0.6 * spacing)
                      & (w < 1.5 * spacing)) else spacing
                      for w in (step[max(i - 10, 0):i + 11] for i in range(len(step)))])
    num = np.r_[0.0, np.cumsum(np.rint(step / local))]
    n_lo, n_hi = float(num[0]), float(num[-1])

    def fit(knot, use):
        knots = np.arange(n_lo + knot, n_hi - 0.5 * knot, knot)
        good = use.copy()
        spline = None
        for _ in range(6):
            spline = LSQUnivariateSpline(num[good], line[good], knots, w=weight[good], k=3)
            r = (line - spline(num)) * factor
            new = use & (np.abs(r) < 4.0 * 1.4826 * np.median(np.abs(r[good])) + 1e-4)
            if (new == good).all():
                break
            good = new
        return spline, r, good

    cv = {}
    for knot in knot_spacings:
        if n_hi - n_lo < 3 * knot:
            continue
        try:
            r = np.full(len(num), np.nan)
            for q in range(5):
                test = np.arange(len(num)) % 5 == q
                spline, _, _ = fit(knot, ~test)
                r[test] = (line[test] - spline(num[test])) * factor[test]
            cv[knot] = float(1.4826 * np.median(np.abs(r)))
        except ValueError:  # too few lines between two knots
            continue
    if not cv:
        raise RuntimeError("the comb lines do not constrain a spline of their wavenumbers")
    best = min(cv.values())
    knot = max(k for k, v in cv.items() if v <= 1.05 * best)
    spline, r, good = fit(knot, np.ones(len(num), bool))
    slope = spline.derivative()

    def wavenumber(n):
        n = np.asarray(n, float)
        inner = np.clip(n, n_lo, n_hi)
        return spline(inner) + (n - inner) * slope(inner)

    info = dict(n_fitted=int(good.sum()), rejected=int((~good).sum()), rms_pix=float(np.std(r[good])),
                knot_spacing=int(knot), cv_rms={int(k): round(v, 4) for k, v in cv.items()},
                gap_mm=float(0.5 / spacing * 1e-7), n_range=(n_lo, n_hi),
                fit_range_A=[float(1.0 / line[-1]), float(1.0 / line[0])])
    return wavenumber, info


def comb_linelist(comb_flux, comb_var, wave, wave_range=None, spans=None, extra_points=None):
    """Return the comb line list and QC from calibration fibers with known wavelengths.

    :func:`comb_points` gives the comb lines of the fibers with their arc
    wavelengths and :func:`fit_comb` the wavenumber of every comb line.
    ``extra_points`` is ``(wavenumber, to_pix)`` of comb lines from other arms
    that see the same etalon (their :func:`comb_points`). The arc lines of an
    arm do not reach the ends of its range. With the points of the other arms,
    the comb lines there get their wavelengths from the arm that has arc lines
    at that wavelength. Without them, the comb continues with a constant
    spacing in wavenumber beyond the fitted range, which is wrong by several
    pixels 100 A beyond the last arc line.

    Returns ``(linelist, info)``. The list has the fields ``wave``,
    ``intensity`` and ``source`` of :func:`~specforge.core.wavecal.load_linelist`,
    for all lines in ``wave_range`` (default: the range of the fibers).
    ``info["fit_range_A"]`` is the range with fitted wavelengths, and
    ``info["extrapolated_lines"]`` the number of lines of the list beyond it.
    """
    sig, to_pix, fib = comb_points(comb_flux, comb_var, wave, spans)
    n_own = len(sig)
    if extra_points is not None and len(extra_points[0]):
        sig, to_pix = np.r_[sig, extra_points[0]], np.r_[to_pix, extra_points[1]]
    wavenumber, info = fit_comb(sig, to_pix)
    n_lo, n_hi = info["n_range"]
    lo, hi = (float(np.nanmin(wave)), float(np.nanmax(wave))) if wave_range is None else wave_range
    step_lo = float(wavenumber(n_lo) - wavenumber(n_lo - 1))
    step_hi = float(wavenumber(n_hi + 1) - wavenumber(n_hi))
    if min(step_lo, step_hi) <= 0:
        raise RuntimeError("the comb fit has no positive line spacing at the ends of its range")
    below = int(np.ceil(max(float(wavenumber(n_lo)) - 1.0 / hi, 0.0) / step_lo))
    above = int(np.ceil(max(1.0 / lo - float(wavenumber(n_hi)), 0.0) / step_hi))
    n_all = np.arange(n_lo - below, n_hi + above + 1)
    w_all = 1.0 / wavenumber(n_all)
    keep = (w_all > lo) & (w_all < hi)
    n_all, w_all = n_all[keep][::-1], w_all[keep][::-1]  # increasing wavelength
    steps = np.diff(w_all)
    if np.any(steps <= 0) or np.any(np.abs(steps[1:] / steps[:-1] - 1.0) > 0.05):
        raise RuntimeError("the comb line list is not regular: the spacing of adjacent lines changes by more "
                           "than 5%")
    out = np.zeros(len(w_all), dtype=[("wave", "f8"), ("intensity", "f8"), ("source", "U8")])
    out["wave"], out["intensity"], out["source"] = w_all, 1.0, "COMB"
    info = dict(info, n_lines=int(len(w_all)), n_fibers=int(len(np.unique(fib))), n_points=int(n_own),
                n_points_other_arms=int(len(sig) - n_own), spacing_A_min=float(steps.min()),
                spacing_A_max=float(steps.max()),
                extrapolated_lines=int(((n_all < n_lo) | (n_all > n_hi)).sum()))
    info.pop("n_range")
    return out, info


def propagate_comb(spectra, linelist, seeds, deg, min_lines=30, max_rms=0.5, seed_spans=None):
    """Identify the comb lines of all fibers; returns ``(solutions, info)``.

    ``spectra`` is ``(flux, var)``, each ``(nfiber, ny)`` in slit order.
    ``seeds`` maps calibration fibers to their wavelength arrays (``(ny,)``,
    from the arc lamp). ``seed_spans`` maps them to the wavelength range that
    their arc lines cover (:func:`arc_span`): a comparison with a seed uses
    only this range, because the arc solution is an extrapolation beyond it.
    A pass along the slit starts in the seeded fibers of
    one end: each further fiber takes the solution of the last solved fiber
    as its seed, moved by the shift of the two comb spectra (their
    cross-correlation within 0.45 of the smallest line spacing: the offset
    of a slitlet can be larger than the first tolerance of the line
    identification). A fiber is not solved if its fit has fewer than
    ``min_lines`` lines, an rms above ``max_rms`` pixels, or differs from its
    seed by more than ``STEP_FRACTION`` of the smallest line spacing. The
    difference must also be nearly constant along the rows
    (``VARIATION_FRACTION``): a numbering error of one line changes with the
    comb spacing, an offset of the fibers does not. All
    comparisons use the rows between the first and the last comb line of
    both solutions: a polynomial is not constrained beyond its lines.

    The slitlets of a slit can have offsets along the dispersion that are
    larger than this step limit, and larger than one comb spacing (the
    high-resolution spectrograph of 4MOST: up to 34 pixels). The
    cross-correlation within the step limit then finds a wrong comb line.
    Before each fit, :func:`line_offset` therefore measures the offset of the
    fiber in wavelength against the last solved fiber over
    ``WIDE_SPACINGS`` comb spacings. If this offset is unambiguous and larger
    than the step limit, the seed is the last solution plus this offset, and
    the step limit and the variation limit apply to the difference of the fit
    and this seed. In all other cases the step is the one described above.
    The second pass starts at the other end. The function stops with a
    ``RuntimeError`` if the passes differ by more than ``CLOSURE_FRACTION``
    of the smallest line spacing in any fiber, or if a pass does not arrive
    at the arc solution of the far calibration fibers: the comb numbering
    would be ambiguous. ``solutions`` maps each solved fiber to its
    :class:`~specforge.core.wavecal.WaveSolution` (the forward pass, and the
    backward pass for the fibers that only this pass solved).
    """
    flux, var = spectra
    nf, ny = flux.shape
    rows = np.arange(ny, dtype=float)
    detections = {}

    def difference(a, model, lo, hi):
        """Difference (pixels) of the solution ``a`` and ``model(y)`` at nine rows from ``lo`` to ``hi``."""
        y = np.linspace(lo, hi, 9)
        return (a.wavelength(y) - model(y)) / np.abs(a.dispersion(y))

    def difference_px(a, model, lo, hi):
        return float(np.max(np.abs(difference(a, model, lo, hi))))

    def span(*sols):
        return max(s.lines["pix"].min() for s in sols), min(s.lines["pix"].max() for s in sols)

    def seed_rows(k, sol):
        """The rows of fiber ``k`` with comb lines of ``sol`` and arc lines of its seed."""
        lo, hi = span(sol)
        if seed_spans is not None and seed_spans.get(k) is not None:
            inside = rows[(seeds[k] >= seed_spans[k][0]) & (seeds[k] <= seed_spans[k][1])]
            if len(inside):
                lo, hi = max(lo, inside.min()), min(hi, inside.max())
        return lo, hi

    def solve(k, model):
        if k not in detections:
            detections[k] = find_lines(np.nan_to_num(flux[k]), np.nan_to_num(var[k], nan=1e12), nsigma=COMB_NSIGMA)
        if len(detections[k]) < min_lines:
            return None
        try:
            s = identify_and_fit(detections[k], model, ny, linelist, deg, min_lines=min_lines)
        except RuntimeError:
            return None
        return s if s.nlines >= min_lines and s.rms_pix < max_rms else None

    def wide_offset(k, sp):
        """The offset of fiber ``k`` against the solution ``sp`` of another fiber from its comb lines, or None.

        Returns the offset (Angstrom) and the smallest dispersion at the lines (the offset in pixels is largest
        there). None: fewer than ``min_lines`` lines, or an ambiguous offset.
        """
        if k not in detections:
            detections[k] = find_lines(np.nan_to_num(flux[k]), np.nan_to_num(var[k], nan=1e12), nsigma=COMB_NSIGMA)
        pix = detections[k]["pix"]
        lo, hi = span(sp)
        pix = pix[(pix >= lo) & (pix <= hi)]
        if len(pix) < min_lines:
            return None
        disp = np.abs(sp.dispersion(pix))
        off, fraction, second = line_offset(sp.wavelength(pix), disp, cat_all, WIDE_SPACINGS * spacing_max_A,
                                            0.25 * spacing_min_A)
        if fraction < MATCH_FRACTION or second > AMBIGUITY * fraction:
            return None
        return off, float(disp.min())

    def run(order, start):
        sols = {}
        for k in start:
            s = solve(k, lambda y, w=seeds[k]: np.interp(np.asarray(y, float), rows, w))
            if s is None:
                continue
            d = difference(s, lambda y, w=seeds[k]: np.interp(y, rows, w), *seed_rows(k, s))
            if np.max(np.abs(d)) <= CLOSURE_FRACTION * spacing_px and np.ptp(d) <= variation_px:
                sols[k] = s
        if not sols:
            raise RuntimeError("the comb fit failed in all calibration fibers at one end of the slit")
        prev = [k for k in order if k in sols][-1]
        maxlag = max(int(STEP_FRACTION * spacing_px), 2)
        for k in order[list(order).index(prev) + 1:]:
            sp = sols[prev]
            if k not in detections and np.isfinite(flux[k]).mean() < 0.5:
                continue
            off = wide_offset(k, sp)
            beyond = off is not None and abs(off[0]) > STEP_FRACTION * spacing_px * off[1]
            s, reason = None, None
            # The step within the limit (cross-correlation), then the step with the offset of the comb lines. A
            # fiber whose offset is beyond the limit has only the second.
            for use in ((True,) if beyond else (False, True) if off is not None else (False,)):
                if use:
                    def seed(y, sp=sp, shift=off[0]):
                        return sp.wavelength(np.asarray(y, float)) + shift
                else:
                    def seed(y, sp=sp, sh=_xshift(flux[k], flux[prev], maxlag=maxlag)):
                        return sp.wavelength(np.asarray(y, float) - sh)
                s = solve(k, seed)
                if s is None:
                    reason = reason or "no_fit"
                    continue
                # The difference to the last solution, without the offset of the comb lines if it is the seed.
                d = difference(s, lambda y, shift=off[0] if use else 0.0: sp.wavelength(y) + shift, *span(s, sp))
                if np.max(np.abs(d)) > STEP_FRACTION * spacing_px:
                    s, reason = None, reason or "step"
                elif np.ptp(d) > variation_px:
                    s, reason = None, reason or "variation"
                else:
                    if use:
                        wide.append(off[0] / off[1])
                    break
            if s is None:
                rejected[reason] += 1
                continue
            sols[k], prev = s, k
        return sols

    seeded = sorted(seeds)
    # Comb spacing in pixels along the detector, with the dispersion of the first calibration fiber.
    w0 = seeds[seeded[0]]
    o = np.argsort(w0)
    cat_all = np.sort(linelist["wave"])
    cat = cat_all[(cat_all > w0[o][0]) & (cat_all < w0[o][-1])]
    spacings = np.diff(cat) / np.interp(0.5 * (cat[1:] + cat[:-1]), w0[o], np.abs(np.gradient(w0))[o])
    spacing_px = float(spacings.min())
    spacing_min_A, spacing_max_A = float(np.diff(cat).min()), float(np.diff(cat).max())
    wide = []  # offsets (pixels) of the fibers that were solved with the offset of their comb lines as the seed
    # A numbering error changes by the range of the comb spacing along the rows. Where this range is small (a
    # short wavelength range), the limit is a tenth of the spacing: slitlets can be tilted by a few pixels.
    variation_px = max(VARIATION_FRACTION * float(spacings.max() - spacings.min()), 0.1 * spacing_px)
    rejected = dict(no_fit=0, step=0, variation=0)
    mid = 0.5 * (nf - 1)
    low, high = [k for k in seeded if k < mid], [k for k in seeded if k > mid]
    if not low or not high:
        raise RuntimeError("the comb calibration needs arc solutions of calibration fibers at both ends of the slit")
    forward = run(list(range(nf)), low)
    backward = run(list(range(nf - 1, -1, -1)), high)
    both = sorted(set(forward) & set(backward))
    diff = np.array([difference_px(forward[k], lambda y, k=k: backward[k].wavelength(y), *span(forward[k], backward[k]))
                     for k in both])
    closure = {}
    for name, sols, far in (("forward", forward, high), ("backward", backward, low)):
        d = [difference_px(sols[k], lambda y, k=k: np.interp(y, rows, seeds[k]), *seed_rows(k, sols[k]))
             for k in far if k in sols]
        if not d:
            last = max(sols) if name == "forward" else min(sols)
            raise RuntimeError(f"the {name} comb pass did not reach the calibration fibers at the far end of the slit: "
                               f"{len(sols)} of {nf} fibers solved, the last at slit index {last}; "
                               f"{len(linelist)} comb lines, smallest spacing {spacing_px:.1f} px; fibers rejected "
                               f"in both passes: {rejected} (limits: step {STEP_FRACTION * spacing_px:.1f} px, "
                               f"variation {variation_px:.1f} px)")
        closure[name] = float(np.max(d))
    info = dict(n_forward=len(forward), n_backward=len(backward), n_both=len(both),
                pass_difference_px_max=float(diff.max()) if len(diff) else np.nan,
                pass_difference_px_median=float(np.median(diff)) if len(diff) else np.nan,
                closure_px=closure, comb_spacing_px_min=spacing_px, comb_spacing_px_max=float(spacings.max()),
                rejected=rejected, n_wide_offset=len(wide),
                wide_offset_px_max=float(np.max(np.abs(wide))) if wide else 0.0,
                line_fwhm=np.array([line_fwhm(detections[k]) if k in detections else np.nan for k in range(nf)]))
    limit = CLOSURE_FRACTION * spacing_px
    if not len(diff) or diff.max() > limit or max(closure.values()) > limit:
        raise RuntimeError(f"ambiguous comb numbering: the passes along the slit differ by "
                           f"{info['pass_difference_px_max']:.2f} px and arrive within {closure} px of the arc "
                           f"solutions (limit {limit:.2f} px)")
    return {**backward, **forward}, info


def calibration_fiber_stage(simarc, simcomb, simcal, linelist, seed, slit=None, verbose=False):
    """Solve the calibration fibers with the arc lamp and collect their comb lines; returns a dict.

    This is the part of :func:`comb_wavelengths` that needs no comb in the
    science fibers. ``simarc`` and ``simcomb`` are ``(flux, var)`` pairs with
    the shape ``(nfiber, ny)``, in slit order: the arc lamp and the comb in
    the calibration fibers only. ``simcal`` marks the calibration fibers.
    ``linelist`` is the line list of the arc lamp at the resolving power of
    the arm. ``seed`` holds seed wavelengths of the fibers, shape ``(nfiber,
    ny)`` (:func:`~specforge.fiber.wavecal.fiber_wavelengths`). ``slit`` is
    the slit position of each fiber (default: its index).

    The result has the indices of the solved calibration fibers (``sim``),
    their wavelengths (``wave``), the range of their arc lines (``spans``),
    the QC of the arc fit (``qc``, ``boot``) and their comb lines with arc
    wavelengths (``points``: wavenumber and conversion to pixels;
    :func:`comb_points`). The points of the arms that see the same etalon
    are fitted together (``extra_points`` of :func:`comb_wavelengths`).
    ``arc_fwhm`` has the FWHM of the arc lines of each solved fiber
    (pixels), for the line spread function (:func:`lsf_fwhm`).
    """
    nf = simarc[0].shape[0]
    slit = np.arange(nf, dtype=float) if slit is None else np.asarray(slit, float)
    sim = np.nonzero(simcal)[0]
    lit = np.array([np.isfinite(simarc[0][k]).mean() > 0.9 and np.nanpercentile(simarc[0][k], 99) > 0 for k in sim])
    sim = sim[lit]
    if len(sim) < 2:
        raise RuntimeError("fewer than two calibration fibers with arc light")
    sim_wave, sim_qc, boot = fiber_wavelengths(simarc[0][sim], simarc[1][sim], linelist, seed[sim], slit=slit[sim],
                                               verbose=verbose)
    solved = np.isfinite(sim_wave).all(axis=1)
    sim, sim_wave = sim[solved], sim_wave[solved]
    spans = [arc_span(simarc[0][k], simarc[1][k], w, linelist) for k, w in zip(sim, sim_wave)]
    sig, to_pix, _ = comb_points(simcomb[0][sim], simcomb[1][sim], sim_wave, spans)
    return dict(sim=sim, wave=sim_wave, spans=spans, qc=sim_qc, boot=boot, points=(sig, to_pix),
                comb=(simcomb[0][sim], simcomb[1][sim]),
                arc_fwhm=np.array([line_fwhm(_lines(simarc[0][k], simarc[1][k])) for k in sim]))


def comb_wavelengths(comb, stage, wave_range, slit=None, verbose=False, extra_points=None):
    """Return the vacuum wavelength of every pixel of every fiber from a comb, and QC.

    ``comb`` is the ``(flux, var)`` pair of the comb in all fibers, each with
    the shape ``(nfiber, ny)``, in slit order. ``stage`` is the result of
    :func:`calibration_fiber_stage`: the arc solution of the calibration
    fibers. ``wave_range`` limits the comb line list (Angstrom). ``slit`` is
    the slit position of each fiber (default: its index). The steps are in
    the module docstring. ``extra_points`` holds the comb lines of other arms
    that see the same etalon (the ``points`` of their stages, concatenated):
    then the comb line list has arc wavelengths over the range of all these
    arms (:func:`comb_linelist`).

    Returns ``(wave, qc, info)`` as :func:`~specforge.fiber.wavecal.fiber_wavelengths`:
    ``qc[k] = (nlines, rms_pix, rms_kms)`` for each solved fiber.
    ``info["lines"]`` has the wavelengths of the comb lines (an array; for
    :func:`comb_drift`), and ``info["fwhm"]`` the FWHM of the line spread
    function of each fiber (pixels; :func:`lsf_fwhm`).
    """
    nf, ny = comb[0].shape
    slit = np.arange(nf, dtype=float) if slit is None else np.asarray(slit, float)
    sim, sim_wave, spans, boot = stage["sim"], stage["wave"], stage["spans"], stage["boot"]
    comb_list, comb_info = comb_linelist(stage["comb"][0], stage["comb"][1], sim_wave, wave_range=wave_range,
                                         spans=spans, extra_points=extra_points)
    seeds = {int(k): w for k, w in zip(sim, sim_wave)}
    seed_spans = dict(zip((int(k) for k in sim), spans))
    # Degree of the fiber solutions: the comb lines of the calibration fibers, with their arc wavelengths as seeds.
    rows = np.arange(ny, dtype=float)
    cat = comb_list["wave"]
    pairs = []
    for k, w in seeds.items():
        L = _lines(comb[0][k], comb[1][k])
        lam = np.interp(L["pix"], rows, w)
        j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
        near = np.where(np.abs(lam - cat[j - 1]) < np.abs(lam - cat[j]), cat[j - 1], cat[j])
        ok = np.abs(lam - near) < 0.25 * np.min(np.diff(cat))
        if seed_spans[k] is not None:  # the arc wavelengths identify the comb lines only in the range of the arc lines
            ok &= (lam >= seed_spans[k][0]) & (lam <= seed_spans[k][1])
        pairs.append((L["pix"][ok], near[ok]))
    deg, cv = cv_degree(pairs, ny, degrees=range(4, 11))
    sols, prop = propagate_comb(comb, comb_list, seeds, deg, seed_spans=seed_spans)
    wave, qc, joint = joint_fit(sols, slit, ny, deg_y=deg)
    # The line spread function: the comb lines of each fiber without the width of the etalon lines, which the
    # calibration fibers give (comb and arc lamp in the same fibers, in the same comb frame).
    comb_fwhm = prop.pop("line_fwhm")
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        etalon = float(np.nanmedian(etalon_fwhm(comb_fwhm[sim], stage["arc_fwhm"])))
        lsf = lsf_fwhm(comb_fwhm, etalon) if np.isfinite(etalon) else np.full(nf, np.nan)
        widths = dict(arc_fwhm_px=float(np.nanmedian(stage["arc_fwhm"])),
                      comb_fwhm_px=float(np.nanmedian(comb_fwhm[sim])), etalon_fwhm_px=etalon,
                      lsf_fwhm_px_median=float(np.nanmedian(lsf)))
    info = dict(method="comb", arc=dict(boot, n_fibers=int(len(sim)),
                                        rms_px_median=float(np.median([v[1] for v in stage["qc"].values()])),
                                        spans_A=[None if sp is None else [round(sp[0], 1), round(sp[1], 1)]
                                                 for sp in spans]),
                comb=comb_info, degree=int(deg), cv_rms={int(d): round(v, 4) for d, v in cv.items()},
                propagation=prop, joint=joint, widths=widths, lines=np.array(comb_list["wave"]), fwhm=lsf)
    if verbose:
        r = np.array([v[1] for v in qc.values()])
        v = np.array([v[2] for v in qc.values()])
        lo, hi = comb_info["fit_range_A"]
        print(f"    comb: {comb_info['n_lines']} lines, arc wavelengths from {lo:.0f} to {hi:.0f} A "
              f"({comb_info['n_points']} points of this arm, {comb_info['n_points_other_arms']} of other arms; rms "
              f"{comb_info['rms_pix']:.3f} px); {len(qc)}/{nf} fibers solved, degree {deg}, passes agree to "
              f"{prop['pass_difference_px_max']:.3f} px, rms median {np.median(r):.3f} px ({np.median(v):.2f} km/s)")
    return wave, qc, info


def comb_line_offsets(flux, err, wave, lines, min_lines=30):
    """Return the comb lines of one spectrum: their wavelengths in the line list and their velocity offsets (km/s).

    ``wave`` is the wavelength solution of the fiber and ``lines`` the
    wavelengths of the comb lines from the calibration. A detected line
    belongs to the nearest comb line if it is within a quarter of the line
    spacing. Its offset is ``c (lambda_measured - lambda_line) /
    lambda_line``: positive if the line is at a longer wavelength than in
    the calibration. Returns two empty arrays with fewer than ``min_lines``
    matched lines.
    """
    none = np.zeros(0), np.zeros(0)
    ok = np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(wave)
    if ok.sum() < 100:
        return none
    L = _lines(np.where(ok, flux, 0.0), np.where(ok, err**2, 1e12))
    if len(L) < min_lines:
        return none
    lam = np.interp(L["pix"], np.arange(len(wave)), np.where(np.isfinite(wave), wave, np.nanmedian(wave)))
    cat = np.sort(np.asarray(lines, float))
    j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
    near = np.where(np.abs(lam - cat[j - 1]) < np.abs(lam - cat[j]), cat[j - 1], cat[j])
    spacing = np.minimum(cat[j] - cat[j - 1], np.interp(lam, cat[1:], np.diff(cat)))
    match = np.abs(lam - near) < 0.25 * spacing
    if match.sum() < min_lines:
        return none
    return near[match], (lam[match] - near[match]) / near[match] * 299792.458


def comb_drift(flux, err, wave, lines, min_lines=30):
    """Return the velocity offset (km/s) of the comb in one spectrum against the comb line list, and its error.

    The offset is the median of the offsets of the comb lines
    (:func:`comb_line_offsets`), and the error is its robust standard error.
    A positive offset means that the lines are at longer wavelengths than in
    the calibration, as for the sky-line zero point. Returns ``(nan, nan,
    0)`` with fewer than ``min_lines`` matched lines. The third value is the
    number of lines.
    """
    _, v = comb_line_offsets(flux, err, wave, lines, min_lines)
    if not len(v):
        return np.nan, np.nan, 0
    med = float(np.median(v))
    sigma = 1.4826 * float(np.median(np.abs(v - med)))
    return med, 1.2533 * sigma / np.sqrt(len(v)), int(len(v))


def comb_slope(lam, v, nsigma=4.0, min_lines=30):
    """Return the slope of a straight line through the offsets of comb lines, and its error (km/s per 1000 A).

    ``lam`` and ``v`` are the result of :func:`comb_line_offsets`. A slope is
    a change of the scale of the spectrum since the calibration (a stretch
    along the dispersion). Lines more than ``nsigma`` robust sigma from the
    line are rejected (iterated). Returns ``(nan, nan)`` with fewer than
    ``min_lines`` lines.
    """
    x, v = np.asarray(lam, float) / 1000.0, np.asarray(v, float)
    keep = np.isfinite(x) & np.isfinite(v)
    slope = err = np.nan
    for _ in range(5):
        if keep.sum() < min_lines:
            return np.nan, np.nan
        x0 = x[keep].mean()
        sxx = np.sum((x[keep] - x0) ** 2)
        if not sxx > 0:
            return np.nan, np.nan
        slope = float(np.sum((x[keep] - x0) * v[keep]) / sxx)
        r = v - v[keep].mean() - slope * (x - x0)
        err = float(np.sqrt(np.sum(r[keep] ** 2) / max(keep.sum() - 2, 1) / sxx))
        sigma = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        new = keep & (np.abs(r) < nsigma * max(sigma, 1e-6))
        if new.sum() == keep.sum():
            break
        keep = new
    return slope, err
