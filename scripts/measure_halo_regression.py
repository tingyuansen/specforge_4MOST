"""Measure the halo of the fibers from the sky fibers of many exposures (a regression on the neighbor light).

A fiber image has a faint halo across the slit, so a fiber receives a small
fraction of the light of its neighbors. In a field with hundreds of targets,
each sky fiber has neighbors of many brightnesses at many distances. The
continuum of sky fiber ``k`` above the sky model is then

    excess_k = sum_d c_d * (light of the fibers at d pitches from k) + offset of the exposure

with one coefficient ``c_d`` for each distance ``d`` (1, 2, ... pitches). The
script extracts the science frames of one arm without a halo correction
(``fiber.pipeline.extract_exposure``), takes the sky model of each exposure
from its sky fibers, and solves the linear system for the ``c_d`` of all
exposures together, with non-negative coefficients. Sky fibers with a source
of their own (a large excess that the neighbors do not explain) are rejected
in three iterations. The errors come from a bootstrap over the sky fibers.

``c_1`` is the halo coefficient of the arm, and ``c_d / c_1`` its halo
profile (``FiberArm.halo_profile``): the script prints the best sequence
that does not increase with the distance. The values depend on the
extraction and the scattered-light model: measure them again after a change
of these steps.

The residuals of the fit give the error of the correction. Their variance is
``s0^2 + (r * halo)^2``: ``s0`` is the scatter of the sky fibers without a
halo (differences of the sky and of the throughput) and ``r`` is the relative
error of the halo that the model predicts (``FiberArm.crosstalk_rel_err``).
The script fits both to the residuals in bins of the predicted halo.

Usage::

    python scripts/measure_halo_regression.py RAW_DIR CALIB_DIR ARM [--also RAW_DIR CALIB_DIR ...]
        [--max-frames 12] [--min-exptime 300] [--pitches 30] [--extraction first]

``--also`` adds the frames of another night (with its calibration) to the
same fit. ``--pitches`` is the largest distance of the fit. A fit to 12
pitches missed the halo at 13 to 20 pitches: the light that stayed in the
sky fibers after the correction followed the light of the fibers at these
distances in all arms.

``--extraction second`` (the default) extracts the frames as the pipeline
does (``fiber.pipeline.extract_with_halo``): a first extraction, and a
second one without the halo image of the first in the scattered-light fit.
Its coefficients are the values for ``FiberArm.halo_profile``, the halo
that the pipeline takes from each fiber. ``--extraction first`` uses the
frames as they are, for ``FiberArm.halo_image_profile``. In the first
extraction the gaps between the slitlets carry the far halo of bright
fibers into the scattered-light model, which takes a part of it away from
the sky fibers: the far coefficients are too small there (12 pitches
against 26). A third extraction without the halo of the second moves still
more of the smooth light into the halo (25% more beyond 10 pitches), and the
sky fibers do not scatter less: two extractions are the convention. The
profile ends at the last distance with a signal (:func:`reach`).
"""

import argparse
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

from specforge.core.obslog import scan
from specforge.fiber.pipeline import FiberCalibration, extract_frames, extract_with_halo
from specforge.fiber.sky import master_sky, nebular_mask, sky_lines_only
from specforge.instruments import SCIENCE, detect_instrument, get_instrument

DISTANCES = np.arange(1, 31)  # pitches


def exposure_points(ex, cal, distances=DISTANCES):
    """Return ``(excess, light)`` of the sky fibers of one exposure: shapes ``(nsky,)`` and ``(nsky, len(distances))``.

    ``excess`` is the median continuum of a sky fiber above the sky model
    (counts per row). ``light[k, d]`` is the sum of the median counts of the
    fibers at ``distances[d]`` pitches from sky fiber ``k``.
    """
    sky_idx = ex.sky_fibers()
    if len(sky_idx) < 10:
        return np.zeros(0), np.zeros((0, len(distances)))
    raw = ex.flux * cal.response
    model = master_sky([ex.wave[k] for k in sky_idx], [ex.flux[k] for k in sky_idx], [ex.err[k] for k in sky_idx])
    with np.errstate(invalid="ignore"):
        level = np.nan_to_num(np.nanmedian(raw, axis=1))
    centers = cal.traces.centers(np.array([cal.traces.ny // 2]))[:, 0]
    pitch = float(np.median(np.diff(np.sort(centers))))
    excess, light = [], []
    for k in sky_idx:
        S = model(ex.wave[k]) * cal.response[k]
        e = ex.err[k] * cal.response[k]
        cont = (np.isfinite(raw[k]) & np.isfinite(S) & np.isfinite(e) & (sky_lines_only(S) < 2 * np.nanmedian(e))
                & ~nebular_mask(ex.wave[k]))
        if cont.sum() < 500:
            continue
        d = np.rint(np.abs(centers - centers[k]) / pitch).astype(int)
        excess.append(np.median((raw[k] - S)[cont]))
        light.append([level[d == dist].sum() for dist in distances])
    return np.array(excess), np.array(light)


def solve(excess, light, group):
    """Non-negative ``c_d`` and one offset per exposure; return ``(coefficients, kept points)``."""
    groups = np.unique(group)
    offsets = (group[:, None] == groups[None, :]).astype(float)
    keep = np.ones(len(excess), bool)
    for _ in range(3):
        # nnls needs non-negative unknowns: the offsets enter with both signs.
        A = np.hstack([light[keep], offsets[keep], -offsets[keep]])
        x, _ = nnls(A, excess[keep])
        c = x[:light.shape[1]]
        off = x[light.shape[1]:light.shape[1] + len(groups)] - x[light.shape[1] + len(groups):]
        resid = excess - light @ c - offsets @ off
        sigma = 1.4826 * np.median(np.abs(resid[keep] - np.median(resid[keep])))
        new = np.abs(resid) < 4 * max(sigma, 1e-6)
        if (new == keep).all():
            break
        keep = new
    return c, keep


def decreasing(values, errors):
    """Weighted least-squares fit of a sequence that does not increase (pool adjacent violators)."""
    w = 1.0 / np.maximum(np.asarray(errors, float), 1e-12) ** 2
    blocks = [[v, wt, 1] for v, wt in zip(np.asarray(values, float), w)]  # mean, weight, length
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] < blocks[i + 1][0]:  # an increase: pool the two blocks
            (v0, w0, n0), (v1, w1, n1) = blocks[i], blocks[i + 1]
            blocks[i:i + 2] = [[(v0 * w0 + v1 * w1) / (w0 + w1), w0 + w1, n0 + n1]]
            i = max(i - 1, 0)
        else:
            i += 1
    return np.concatenate([np.full(n, v) for v, _, n in blocks])


def relative_error(resid, halo, nbin=6):
    """Fit ``var(resid) = s0^2 + (r * halo)^2`` in bins of the predicted halo; return ``(s0, r)``."""
    order = np.argsort(halo)
    x2, v = [], []
    for part in np.array_split(order, nbin):
        if len(part) < 10:
            continue
        x2.append(np.mean(halo[part] ** 2))
        v.append((1.4826 * np.median(np.abs(resid[part] - np.median(resid[part])))) ** 2)
    if len(x2) < 3:
        return np.nan, np.nan
    (r2, s02), _ = nnls(np.vstack([x2, np.ones(len(x2))]).T, np.array(v))
    return float(np.sqrt(s02)), float(np.sqrt(r2))


def reach(values, errors):
    """Number of leading distances with a halo: beyond it, the summed coefficients are below twice their error."""
    values, errors = np.asarray(values, float), np.asarray(errors, float)
    for n in range(len(values), 1, -1):
        if values[n - 1:].sum() > 2.0 * np.sqrt(np.sum(errors[n - 1:] ** 2)) and values[n - 1] > 0:
            return n
    return 1


def measure(setups, arm, distances, second=True):
    """The sky fibers of all frames: ``(excess, light, group)``.

    ``setups`` is a list of ``(instrument, calibration, frames)``. With
    ``second`` the frames are extracted as in the pipeline
    (:func:`~specforge.fiber.pipeline.extract_with_halo`): a first
    extraction, and a second one without the halo image of the first in the
    scattered-light fit. Else only the first extraction.
    """
    excess, light, group = [], [], []
    for inst, cal, frames in setups:
        if not frames:
            continue
        if second:
            exs, _, _, applied = extract_with_halo(frames, cal, inst)
            if not applied > 0:  # no halo in the first extraction: these are spectra of a first extraction
                print(f"{arm}: no halo coefficient in the first extraction of {len(frames)} frames; not used",
                      flush=True)
                continue
        else:
            exs = extract_frames(frames, cal, inst)
        for frame, ex in zip(frames, exs):
            y, X = exposure_points(ex, cal, distances)
            excess.append(y), light.append(X), group.append(np.full(len(y), len(group)))
            print(f"{arm} {frame.name}: {len(y)} sky fibers; brightest neighbor light at one pitch "
                  f"{X[:, 0].max() if len(y) else 0:.0f} e-", flush=True)
    if not excess:
        raise SystemExit(f"{arm}: no frame for the halo fit")
    return np.concatenate(excess), np.vstack(light), np.concatenate(group)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_dir")
    parser.add_argument("calib_dir")
    parser.add_argument("arm")
    parser.add_argument("--also", nargs=2, action="append", default=[], metavar=("RAW_DIR", "CALIB_DIR"))
    parser.add_argument("--max-frames", type=int, default=12)
    parser.add_argument("--min-exptime", type=float, default=300.0)
    parser.add_argument("--pitches", type=int, default=int(DISTANCES[-1]), help="largest distance of the fit")
    parser.add_argument("--extraction", choices=("first", "second"), default="second",
                        help="second: as the pipeline, for FiberArm.halo_profile; first: for halo_image_profile")
    a = parser.parse_args()
    distances = np.arange(1, a.pitches + 1)
    warnings.simplefilter("ignore", RuntimeWarning)
    setups = []
    for raw_dir, calib_dir in [(a.raw_dir, a.calib_dir)] + [tuple(pair) for pair in a.also]:
        inst = get_instrument(detect_instrument(raw_dir))
        cal = FiberCalibration.load(Path(calib_dir) / f"calib_{a.arm}.fits")
        frames = [f for f in scan(raw_dir, inst)
                  if f.arm == a.arm and f.kind == SCIENCE and f.exptime >= a.min_exptime]
        setups.append((inst, cal, frames[::max(len(frames) // a.max_frames, 1)][:a.max_frames]))
    excess, light, group = measure(setups, a.arm, distances, a.extraction == "second")
    c, keep = solve(excess, light, group)
    rng = np.random.default_rng(0)
    idx = np.nonzero(keep)[0]
    boot = [solve(excess[pick], light[pick], group[pick])[0]
            for pick in (rng.choice(idx, len(idx)) for _ in range(200))]
    err = np.std(boot, axis=0)
    print(f"{a.arm} {a.extraction} extraction: {len(np.unique(group))} frames, {keep.sum()} of {len(keep)} sky-fiber "
          "points kept")
    for d, v, e in zip(distances, c, err):
        print(f"{a.arm} d={d:2d}: c = {v:.2e} +- {e:.1e}")
    if not c[0] > 0:
        print(f"{a.arm}: no halo signal at one pitch")
        return
    # The halo falls with the distance: the best decreasing sequence through the coefficients and their errors, to
    # the last distance with a signal.
    n = reach(c, err)
    profile = np.clip(decreasing(c[:n], np.maximum(err[:n], 0.1 * np.median(err))) / c[0], 1e-4, None)
    profile /= profile[0]
    print(f"{a.arm} c1 = {c[0]:.2e} +- {err[0]:.1e}; reach {n} pitches; HALO_PROFILE = "
          f"({tuple(float(d) for d in distances[:n])}, {tuple(float(f'{v:.3g}') for v in profile)})")
    # The error of the correction, from the kept points: residuals against the predicted halo.
    halo = light[keep] @ c
    groups = np.unique(group[keep])
    offsets = np.array([np.median((excess[keep] - halo)[group[keep] == g]) for g in groups])
    resid = excess[keep] - halo - offsets[np.searchsorted(groups, group[keep])]
    s0, rel = relative_error(resid, halo)
    print(f"{a.arm} residuals: scatter without halo {s0:.2f} e-, relative error of the halo {rel:.2f}; "
          f"predicted halo median {np.median(halo):.2f}, 90th percentile {np.percentile(halo, 90):.2f}, "
          f"largest {halo.max():.1f} e- per row; far part (3 pitches and more) of the halo: "
          f"{np.median((light[keep][:, 2:] @ c[2:]) / np.maximum(halo, 1e-9)):.2f} (median fraction)")


if __name__ == "__main__":
    main()
