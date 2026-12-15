"""Relative flux calibration of 4MOST exposures against Gaia XP spectra, tested star by star.

Usage::

    specforge flux-calibrate REDUCED_DIR [REDUCED_DIR ...] --gaia GAIA_DIR --out OUT_DIR
        [--spectrographs LRA LRB HR] [--min-snr 5] [--residuals]

``GAIA_DIR`` comes from ``specforge gaia-reference --xp``
(:mod:`specforge.ops.gaiaref`). The step needs GaiaXPy (``pip install
"specforge[fluxcal]"``). The unattended cycle runs it for each night
(:func:`specforge.ops.nightly.flux_step`); the L1 containers get its
sensitivity functions.

Method, for each exposure of one spectrograph (its three arm products):

1. **Calibrators**: targets with a Gaia source within 1 arcsec that has a
   continuous XP spectrum, no second source within 3 arcsec, no variability
   or non-single-star flag, ``ruwe`` below 1.4, ``QUALITY`` 0 in the three
   arms and a median S/N per pixel of at least ``--min-snr`` in the green
   arm.
2. **Comparison**: the XP spectrum of a star, sampled every 40 A, and the
   observed spectrum (electrons per second and Angstrom) averaged over one
   Gaia pixel at each sample (``specforge.ops.gaiaxp.comparison_response``).
   A sample needs complete pixels of one arm. The logarithm of the ratio
   "observed over XP" of star ``k`` in sample ``j`` is ``g_k + s_j``: one
   gray value per star (aperture losses) and one sensitivity per sample and
   arm. Weighted medians over the stars and over the samples give both (5
   iterations). The weight of a sample of a star is the inverse of its
   variance: the noise of the two spectra, the scatter between bright stars
   (3%), and the error of the subtracted sky, which is the sky over the star
   in that sample times the relative error of the sky model (the value of
   the product header, ``SF SKY_CONT_ERR``, and 3% for the sky throughput of
   the fiber). A faint star under a bright sky thus has a small weight: its
   sky error is not a property of the instrument.
3. **Test**: the sensitivity for star ``k`` comes from the other stars only.
   The residual of star ``k`` against it, after one gray value for the whole
   range of the three arms, is the error of its relative flux calibration.
   The step gives its standard deviation over the samples from 4000 to
   9000 A, the part that the noise of the two spectra explains, and the
   difference between the two ends of the range (a color term).
4. **Arm ends** (HRS only, ``EDGE_SPECTROGRAPHS``): a sample of step 2
   needs the whole Gaia pixel inside the arm, so the samples stop half a
   Gaia pixel (30 to 110 A) before the ends of an arm. For the ends,
   ``EDGE_WINDOWS`` (80 A wide, with centers 40 to 160 A from the end that
   90% of the stars reach) give values there. The mean observed flux
   density over a window, over the XP flux density at the center of the
   window, minus the gray value of the star from step 2, gives the
   sensitivity at that center (weighted median over the stars, as in step
   2). To first order in the slopes of the spectrum and of the sensitivity,
   this is the same quantity as step 2. The values of step 2 do not change.
   A narrower window is biased by the stellar absorption lines inside it,
   which the XP spectrum does not resolve (Ca II H and K: -20%, Mg b: -4%
   for 20 A windows), and no window starts below 4000 A (Ca II H and K:
   up to 7% for 80 A). The LRS arm ends lie at the dichroic crossovers,
   where the sensitivity changes too fast for a window of 80 A.

Output in ``OUT_DIR``: ``fluxcal_stars.csv`` (one row per star and
exposure), ``fluxcal_summary.json`` (the distributions per spectrograph, for
all stars and for the stars brighter than G = 15.5, whose XP spectra have
small errors), and ``sensitivity_<spectrograph>_<frame>.npz`` (the samples,
the sensitivity of each arm and the number of stars). ``--residuals`` also
writes ``fluxcal_residuals.npz``: for each row of the star table that has a
test value, its residual at each sample of the three arms (after the gray
value; NaN: no value), the variance and the sky over the star, with the
wavelength and the arm of each sample. The star table then has the
coordinates of the fiber and the sky throughput that each arm applied
(``scale_blue``, ``scale_green``, ``scale_red``). These are the inputs of an
error budget of the flux calibration.

The sensitivity files of HRS also have ``edge_wavelength`` and
``edge_log_sensitivity`` (arm x window, NaN: no value), the values of step
4. :func:`arm_curve` joins them with the samples of step 2 for one arm.
"""

import csv
import json
import re
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits

from ..core.spectrum import EchelleSpectrum, pixel_width
from .archive import night_of_mjd
from ..fiber.fluxcal import ComparisonResponse
from .gaiaxp import comparison_response, detect_release, read_references, sample_references, xp_files

PRODUCT = re.compile(r"^(?P<spec>[A-Z]+)_GREEN_(?P<frame>\w+)_fibers\.fits$")
ARMS = ("BLUE", "GREEN", "RED")
SPECTROGRAPHS = ("LRA", "LRB", "HR")
SAMPLING = np.arange(3800.0, 9400.0 + 1e-6, 40.0)
TEST_RANGE = (4000.0, 9000.0)
MIN_STARS = 8  # per sample, for a sensitivity
STAR_SCATTER = 0.03  # scatter of the logarithm of the ratio between bright stars (their excess over the noise)
SKY_THROUGHPUT_ERR = 0.03  # relative error of the sky throughput of a fiber (fiber.pipeline.PARTNER_SCALE_TAU)
# Windows at the ends of an arm: (distance from the end, width) in Angstrom, centers 40 to 160 A from the end.
# A width of 80 A averages over the stellar absorption lines (narrower windows: biased by up to 20%) and keeps the
# error from the curvature of the sensitivity small (wider windows: biased by up to 2%).
EDGE_WINDOWS = ((0.0, 80.0), (40.0, 80.0), (80.0, 80.0), (120.0, 80.0))
EDGE_SPECTROGRAPHS = ("HR",)  # the LRS arm ends are at the dichroic crossovers, where the sensitivity is steep
EDGE_BLUE_LIMIT = 4000.0  # no window below (Angstrom): Ca II H and K bias a window of 80 A there by up to 7%
EDGE_QUANTILE = 0.9  # the end of an arm is the one that this fraction of the stars reaches
EDGE_MARGIN = 5.0  # a window value is used only this far beyond the samples of full Gaia pixels (Angstrom)


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) >= 5 else np.nan


def spread(values):
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], float)
    if not len(v):
        return dict(n=0)
    lo, med, hi = np.percentile(v, [16, 50, 84])
    return dict(n=int(len(v)), median=round(float(med), 4), p16=round(float(lo), 4), p84=round(float(hi), 4),
                fraction_below_0_05=round(float(np.mean(v < 0.05)), 3))


def calibrators(gaia_dir, relaxed=False):
    """Return ``{target name: Gaia row}`` of the usable calibrators.

    With ``relaxed=True``, keep stars flagged as variable or non-single by Gaia
    (used only as a fallback for sparse exposures with fewer than
    ``MIN_STARS + 1`` strict calibrators; ``ruwe < 1.4`` and ``neighbor == 0``
    remain required).
    """
    out = {}
    with open(Path(gaia_dir) / "targets_gaia.csv", newline="") as handle:
        for r in csv.DictReader(handle):
            def number(key):
                return float(r[key]) if r[key] not in ("", "null") else np.nan

            base = (str(r["has_xp_continuous"]).lower() in ("true", "1", "t")
                    and int(r["neighbor"]) == 0 and number("ruwe") < 1.4)
            strict = (str(r["phot_variable_flag"]).strip().upper() != "VARIABLE"
                      and int(float(r["non_single_star"] or 0)) == 0)
            if base and (relaxed or strict):
                out[r["name"]] = dict(source_id=int(r["source_id"]), g=number("phot_g_mean_mag"),
                                      bp_rp=number("phot_bp_mean_mag") - number("phot_rp_mean_mag"))
    return out


def log_ratio(response, wave, flux, err, exptime, reference, reference_var, sky=None):
    """Logarithm of observed over XP flux density at the samples, and its variance; NaN without support.

    With ``sky`` (the subtracted sky model of the fiber), the third value is
    the sky over the star at each sample.
    """
    width = pixel_width(wave)
    valid = np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(width) & (width > 0)
    density = np.where(valid, flux / np.where(valid, width, 1.0) / exptime, 0.0)
    sigma = np.where(valid, err / np.where(valid, width, 1.0) / exptime, 0.0)
    matrix, supported = response.matrix(wave, valid)
    observed = matrix @ density
    variance = (matrix**2) @ sigma**2
    ok = supported & (observed > 0) & (reference > 0) & np.isfinite(reference_var)
    with np.errstate(invalid="ignore", divide="ignore"):
        value = np.where(ok, np.log(np.where(ok, observed / reference, 1.0)), np.nan)
        var = np.where(ok, variance / observed**2 + reference_var / reference**2, np.nan)
    if sky is None:
        return value, var
    sky_density = np.where(valid & np.isfinite(sky), sky / np.where(valid, width, 1.0) / exptime, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(ok, (matrix @ sky_density) / np.where(ok, observed, 1.0), np.nan)
    return value, var, ratio


def weighted_median(values, weights, axis):
    """Weighted median along ``axis``; NaN values and zero weights do not count. NaN where nothing counts."""
    v = np.moveaxis(np.asarray(values, float), axis, -1)
    w = np.moveaxis(np.asarray(weights, float), axis, -1)
    w = np.where(np.isfinite(v) & np.isfinite(w) & (w > 0), w, 0.0)
    order = np.argsort(np.where(w > 0, v, np.inf), axis=-1)
    v, w = np.take_along_axis(v, order, -1), np.take_along_axis(w, order, -1)
    cum = np.cumsum(w, axis=-1)
    total = cum[..., -1:]
    first = np.argmax(cum >= 0.5 * total, axis=-1)  # the first value with half of the weight at or below it
    out = np.take_along_axis(v, first[..., None], -1)[..., 0]
    return np.where(total[..., 0] > 0, out, np.nan)


def solve(L, W=None):
    """Gray value per star and sensitivity per channel from ``L[star, channel]`` (NaN: no value).

    ``W`` has the weight of each value; None gives all values the same
    weight.
    """
    L = np.asarray(L, float)
    W = np.ones(L.shape) if W is None else np.asarray(W, float)
    g = np.zeros(len(L))
    for _ in range(5):
        s = weighted_median(L - g[:, None], W, 0)
        g = weighted_median(L - s[None, :], W, 1)
        g = np.where(np.isfinite(g), g, 0.0)
        g -= np.median(g)
    s = weighted_median(L - g[:, None], W, 0)
    s[(np.isfinite(L) & (W > 0)).sum(axis=0) < MIN_STARS] = np.nan
    return g, s


def sample_weights(variance, sky_ratio, sky_err):
    """Weight of each sample of each star for the sensitivity: the inverse of its variance.

    ``variance`` is the noise of the logarithm of the ratio, ``sky_ratio``
    the sky over the star and ``sky_err`` the relative error of the sky
    model (one value per channel). The variance gets the scatter between
    bright stars (``STAR_SCATTER``) and the error of the subtracted sky.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        total = variance + STAR_SCATTER**2 + (np.asarray(sky_err)[None, :] * sky_ratio) ** 2
        return np.where(np.isfinite(total) & (total > 0), 1.0 / total, 0.0)


def arm_ends(spectrum, index):
    """The ends ``(lo, hi)`` of an arm that 90% of the fibers ``index`` reach (whole Angstrom), or None."""
    starts, stops = [], []
    for k in index:
        w = np.asarray(spectrum.wave[k], float)
        f = np.isfinite(w)
        if f.any():
            starts.append(w[f].min())
            stops.append(w[f].max())
    if not starts:
        return None
    return float(np.ceil(np.quantile(starts, EDGE_QUANTILE))), float(np.floor(np.quantile(stops, 1 - EDGE_QUANTILE)))


def edge_windows(lo, hi, windows=EDGE_WINDOWS, blue_limit=EDGE_BLUE_LIMIT):
    """The ``EDGE_WINDOWS`` at the ends ``lo`` and ``hi`` of an arm: rows (center, lower, upper), sorted by center.

    A window lies in the half of the arm at its end, and above ``blue_limit``.
    """
    middle = (lo + hi) / 2
    win = [(lo + d + w / 2, lo + d, lo + d + w) for d, w in windows if lo + d + w <= middle]
    win += [(hi - d - w / 2, hi - d - w, hi - d) for d, w in windows if hi - d - w >= middle]
    return np.array(sorted(c for c in win if c[1] >= blue_limit), float).reshape(-1, 3)


def window_response(windows):
    """The comparison of :func:`log_ratio` for windows of :func:`edge_windows`: the mean over each window."""
    return ComparisonResponse(windows[:, 0], windows[None, :, 1], windows[None, :, 2], np.ones((1, len(windows))))


def edge_sensitivity(spectra, index, source_ids, gray, sky_err, edge_references, ends=None):
    """Sensitivity in windows at the ends of the three arms (module docstring, step 4).

    ``index``, ``source_ids`` and ``gray`` are the fiber, the Gaia source and
    the gray value of each star, ``sky_err`` the relative error of the sky
    model of each arm, and ``edge_references(wavelengths, source_ids)``
    returns the XP references at the given wavelengths
    (:func:`specforge.ops.gaiaxp.load_references`). ``ends`` replaces the
    ends ``(lo, hi)`` of each arm (tests). Returns the centers and the
    values, arrays (3, window); NaN: no value.
    """
    windows = []
    for i, sp in enumerate(spectra):
        e = ends[i] if ends is not None else arm_ends(sp, index)
        windows.append(edge_windows(*e) if e is not None else np.empty((0, 3)))
    size = max([len(w) for w in windows] + [0])
    centers, values = np.full((3, size), np.nan), np.full((3, size), np.nan)
    every = np.unique(np.concatenate([w[:, 0] for w in windows]))
    if not len(every) or not len(index):
        return centers, values
    refs = edge_references(every, {int(x) for x in source_ids})
    gray = np.asarray(gray, float)
    for i, (sp, win) in enumerate(zip(spectra, windows)):
        if not len(win):
            continue
        response, at = window_response(win), np.searchsorted(every, win[:, 0])
        L, W = np.full((len(index), len(win)), np.nan), np.zeros((len(index), len(win)))
        for r, (k, sid) in enumerate(zip(index, source_ids)):
            if int(sid) not in refs or not np.isfinite(sp.wave[k]).all() or np.any(np.diff(sp.wave[k]) <= 0):
                continue
            ref, cov = refs[int(sid)]
            v, var, ratio = log_ratio(response, sp.wave[k], sp.flux[k], sp.err[k], float(sp.header["EXPTIME"]),
                                      np.asarray(ref)[at], np.diag(cov)[at], sky=sp.sky[k])
            L[r] = v
            W[r] = sample_weights(var[None], ratio[None], np.full(len(win), sky_err[i]))[0]
        value = weighted_median(L - gray[:, None], W, 0)
        value[(np.isfinite(L) & (W > 0)).sum(axis=0) < MIN_STARS] = np.nan
        centers[i, :len(win)], values[i, :len(win)] = win[:, 0], value
    return centers, values


def arm_curve(sensitivity, color):
    """Wavelengths and logarithm of the sensitivity of one arm, sorted: the samples and, beyond them, the windows.

    ``sensitivity`` is the content of a ``sensitivity_*.npz`` file. A file
    without ``edge_wavelength`` (written before step 4) gives the samples
    only.
    """
    arms = [str(a) for a in np.asarray(sensitivity["arms"])]
    if color not in arms:
        return np.empty(0), np.empty(0)
    i = arms.index(color)
    wave = np.asarray(sensitivity["wavelength"], float)
    log_s = np.asarray(sensitivity["log_sensitivity"], float)[i]
    ok = np.isfinite(log_s)
    w, v = wave[ok], log_s[ok]
    if len(w) and "edge_wavelength" in sensitivity:
        ew = np.asarray(sensitivity["edge_wavelength"], float)[i]
        ev = np.asarray(sensitivity["edge_log_sensitivity"], float)[i]
        use = np.isfinite(ew) & np.isfinite(ev) & ((ew < w.min() - EDGE_MARGIN) | (ew > w.max() + EDGE_MARGIN))
        w, v = np.r_[w, ew[use]], np.r_[v, ev[use]]
        order = np.argsort(w)
        w, v = w[order], v[order]
    return w, v


def exposure(paths, stars, references, response, min_snr, curves=None, edge_references=None, edges=None):
    """Return the star rows and the sensitivity ``(3, nsample)`` of one exposure (the three arm products).

    ``curves`` is a list that gets ``(residual, variance, sky over star)`` of
    each row with a test value, in the order of the rows. With
    ``edge_references`` (see :func:`edge_sensitivity`), the dict ``edges``
    gets ``edge_wavelength`` and ``edge_log_sensitivity`` of the windows at
    the ends of the arms.
    """
    spectra = [EchelleSpectrum.read(p) for p in paths]
    green = spectra[1]
    t = green.order_table
    names = np.char.strip(np.asarray(t["name"]).astype(str))
    kind = np.char.strip(np.asarray(t["type"]).astype(str))
    good = kind == "OBJECT"
    for sp in spectra:
        if "quality" in sp.order_table:
            good &= np.asarray(sp.order_table["quality"]) == 0
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        snr = np.nanmedian(green.flux / green.err, axis=1)
    rows, blocks, variances, ratios, fibers = [], [], [], [], []
    empty = np.full(len(SAMPLING), np.nan)
    for k in np.nonzero(good & (snr >= min_snr))[0]:
        star = stars.get(names[k])
        if star is None or star["source_id"] not in references:
            continue
        ref, cov = references[star["source_id"]]
        ref_var = np.diag(cov)
        values, var, ratio = [], [], []
        for sp in spectra:
            if not np.isfinite(sp.wave[k]).all() or np.any(np.diff(sp.wave[k]) <= 0):
                values.append(empty), var.append(empty), ratio.append(empty)
                continue
            v, e, q = log_ratio(response, sp.wave[k], sp.flux[k], sp.err[k], float(sp.header["EXPTIME"]), ref,
                                ref_var, sky=sp.sky[k])
            values.append(v), var.append(e), ratio.append(q)
        blocks.append(np.concatenate(values)), variances.append(np.concatenate(var))
        ratios.append(np.concatenate(ratio))
        scales = {f"scale_{arm.lower()}": round(float(sp.order_table["sky_scale_applied"][k]), 4)
                  if "sky_scale_applied" in sp.order_table else np.nan for arm, sp in zip(ARMS, spectra)}
        rows.append(dict(name=names[k], slit=int(green.orders[k]), snr=round(float(snr[k]), 2),
                         ra=float(t["ra"][k]), dec=float(t["dec"][k]), **scales, **star))
        fibers.append(k)
    if len(rows) < MIN_STARS + 1:
        return [], None
    L, V = np.array(blocks), np.array(variances)
    arm_sky_err = [np.hypot(float(sp.header.get("HIERARCH SF SKY_CONT_ERR", 0.0) or 0.0), SKY_THROUGHPUT_ERR)
                   for sp in spectra]
    sky_err = np.repeat(arm_sky_err, len(SAMPLING))
    W = sample_weights(V, np.array(ratios), sky_err)
    g, s = solve(L, W)
    if edge_references is not None and edges is not None:
        centers, values = edge_sensitivity(spectra, fibers, [r["source_id"] for r in rows], g, arm_sky_err,
                                           edge_references)
        edges.update(edge_wavelength=centers, edge_log_sensitivity=values)
    channel_wave = np.tile(SAMPLING, 3)
    test = (channel_wave >= TEST_RANGE[0]) & (channel_wave <= TEST_RANGE[1])
    for i, row in enumerate(rows):
        others = np.ones(len(rows), bool)
        others[i] = False
        _, s_other = solve(L[others], W[others])
        r = L[i] - s_other
        use = test & np.isfinite(r) & np.isfinite(V[i])
        if use.sum() < 20:
            row.update(n_samples=int(use.sum()))
            continue
        gray = np.median(r[use])
        r = r - gray
        x = (channel_wave[use] - np.mean(TEST_RANGE)) / (TEST_RANGE[1] - TEST_RANGE[0])
        slope = np.polyfit(x, r[use], 1)[0]
        rms, noise = float(np.std(r[use])), float(np.sqrt(np.mean(V[i][use])))
        row.update(n_samples=int(use.sum()), gray=round(float(gray), 4), rms=round(rms, 4), noise=round(noise, 4),
                   robust_rms=round(robust_sigma(r[use]), 4),
                   excess=round(float(np.sqrt(max(rms**2 - noise**2, 0.0))), 4), color=round(float(slope), 4),
                   arms=int(sum(np.isfinite(r[j * len(SAMPLING):(j + 1) * len(SAMPLING)]).any() for j in range(3))))
        if curves is not None:
            curves.append((np.where(use, r, np.nan), np.where(use, V[i], np.nan), np.where(use, ratios[i], np.nan)))
    return rows, s.reshape(3, len(SAMPLING))


def run(directories, gaia_dir, out_dir, spectrographs=SPECTROGRAPHS, min_snr=5.0, residuals=False):
    """Calibrate and test the exposures of ``directories`` (module docstring); returns the summary.

    ``gaia_dir`` has the Gaia reference of the targets, and ``out_dir`` gets
    the sensitivity files, the star table and the summary. ``residuals``
    also writes the residual curve of each star.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stars = calibrators(gaia_dir)
    relaxed_stars = calibrators(gaia_dir, relaxed=True)
    xp_paths = xp_files(gaia_dir)
    release = detect_release(xp_paths)
    response = comparison_response(SAMPLING, release=release)
    xp_rows, release = read_references(xp_paths, release, {s["source_id"] for s in relaxed_stars.values()})
    references = sample_references(xp_rows, SAMPLING, release)
    print(f"{len(stars)} calibrators in the catalog ({len(relaxed_stars)} relaxed), "
          f"{len(references)} Gaia {release.upper()} XP spectra", flush=True)

    def edge_references(wavelengths, source_ids):
        return sample_references({s: xp_rows[s] for s in source_ids if s in xp_rows}, wavelengths, release)
    all_rows = []
    curves = [] if residuals else None
    for d in directories:
        for path in sorted(Path(d).glob("*_GREEN_*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if not m or "_stack_" in path.name or m["spec"] not in spectrographs:
                continue
            paths = [path.with_name(path.name.replace("_GREEN_", f"_{arm}_")) for arm in ARMS]
            if not all(p.exists() for p in paths):
                print(f"{path.name}: an arm has no product", flush=True)
                continue
            edges = {}
            at_ends = edge_references if m["spec"] in EDGE_SPECTROGRAPHS else None
            rows, sensitivity = exposure(paths, stars, references, response, min_snr, curves, at_ends, edges)
            used_relaxed = False
            if sensitivity is None and len(relaxed_stars) > len(stars):
                edges = {}
                rows, sensitivity = exposure(paths, relaxed_stars, references, response, min_snr, curves,
                                             at_ends, edges)
                used_relaxed = sensitivity is not None
            if sensitivity is None:
                print(f"{m['spec']} {m['frame']}: fewer than {MIN_STARS + 1} calibrators", flush=True)
                continue
            np.savez(out / f"sensitivity_{m['spec']}_{m['frame']}.npz", wavelength=SAMPLING, arms=np.array(ARMS),
                     log_sensitivity=sensitivity, stars=len(rows), **edges)
            header = fits.getheader(path)
            for r in rows:
                r.update(night=night_of_mjd(header["MJD-MID"]), frame=m["frame"], spectrograph=m["spec"],
                         exptime=float(header.get("EXPTIME", np.nan)), field_ra=float(header.get("RA", np.nan)),
                         field_dec=float(header.get("DEC", np.nan)), mjd=float(header.get("MJD-MID", np.nan)))
            all_rows += rows
            rms = [r["rms"] for r in rows if "rms" in r]
            note = " (relaxed NSS/variability filter)" if used_relaxed else ""
            print(f"{m['spec']} {m['frame']}: {len(rows)} calibrators, median rms {np.median(rms):.3f}{note}",
                  flush=True)
    fields = ["night", "frame", "spectrograph", "name", "slit", "source_id", "g", "bp_rp", "snr", "n_samples",
              "arms", "gray", "rms", "robust_rms", "noise", "excess", "color", "ra", "dec", "scale_blue",
              "scale_green", "scale_red", "exptime", "field_ra", "field_dec", "mjd"]
    with open(out / "fluxcal_stars.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(all_rows)
    if curves is not None:
        tested = [r for r in all_rows if "rms" in r]  # the rows of the curves, in the same order
        np.savez(out / "fluxcal_residuals.npz", wave=np.tile(SAMPLING, 3), arm=np.repeat(np.arange(3), len(SAMPLING)),
                 residual=np.array([c[0] for c in curves], np.float32).reshape(len(tested), -1),
                 variance=np.array([c[1] for c in curves], np.float32).reshape(len(tested), -1),
                 sky_ratio=np.array([c[2] for c in curves], np.float32).reshape(len(tested), -1),
                 **{k: np.array([r[k] for r in tested]) for k in fields if k not in ("n_samples", "arms")})
    summary = {}
    for spec in spectrographs:
        rows = [r for r in all_rows if r["spectrograph"] == spec and "rms" in r and r.get("arms") == 3]
        entry = dict(exposures=len({(r["night"], r["frame"]) for r in rows}), stars=len({r["name"] for r in rows}))
        for label, pick in (("all", rows), ("g_below_15.5", [r for r in rows if r["g"] < 15.5]),
                            ("g_below_15.5_snr_above_20", [r for r in rows if r["g"] < 15.5 and r["snr"] >= 20])):
            entry[label] = {k: spread([r[k] for r in pick]) for k in ("rms", "robust_rms", "noise", "excess")}
            entry[label]["color"] = dict(n=len(pick), robust_sigma=round(robust_sigma([r["color"] for r in pick]), 4)
                                         if len(pick) >= 5 else None)
        summary[spec] = entry
        print(spec, json.dumps(entry), flush=True)
    (out / "fluxcal_summary.json").write_text(json.dumps(summary, indent=1))
    return summary
