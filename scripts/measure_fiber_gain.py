"""Measure the gain and read noise of a fiber spectrograph from pairs of lamp flats (photon transfer).

A photon-transfer measurement on all pixels does not work on fiber flats:
the fiber profiles are steep, and a sub-pixel shift between two flats adds
variance at the profile edges. This script uses only the pixels
within 0.2 sigma of a fiber center, where the profile is flat. Along each
fiber, a running median (51 rows) of the ratio of the two flats removes the
change of the lamp. The variance of the difference in bins of the mean level
gives the gain of each bin. The gain changes with the level (charge sharing at
high levels lowers the variance), so the script also gives the extrapolation
to zero level, the value for faint spectra. The read noise comes from the
difference of the overscan regions of two frames. Each amplifier gets its
own gain and read noise.

Usage::

    python scripts/measure_fiber_gain.py RAW_DIR ARM [ARM ...]

``RAW_DIR`` holds the raw frames of one night (4MOST). Each ARM
needs at least two lamp flats in the calibration block selected by the
pipeline. The flats must match the science detector configuration.
"""

import itertools
import sys
from dataclasses import replace

import numpy as np
from scipy.ndimage import median_filter

from specforge.core.detector import combine, preprocess
from specforge.core.obslog import scan
from specforge.fiber.pipeline import calibration_frames
from specforge.fiber.trace import refine_profiles, trace_fibers
from specforge.instruments import detect_instrument, get_instrument


def fiber_center_pixels(raws, det, min_sep):
    """Rows and columns of the pixels within 0.2 sigma of a fiber center (traced on the mean flat)."""
    master = combine([preprocess(r, det) for r in raws], scale=True)
    ts = refine_profiles(master.data, trace_fibers(master.data, min_sep=min_sep), max_halfwidth=min_sep)
    rows = np.arange(100, ts.ny - 100)
    out = []
    for k in range(ts.nfiber):
        c, s = ts.center(k, rows), ts.sigma(k, rows)
        x = np.clip(np.round(c).astype(int), 0, master.data.shape[1] - 1)
        ok = (np.abs(x - c) < 0.2 * s) & (x > 0) & (x < master.data.shape[1] - 1)
        out.append((rows, x, ok))
    return out


def zero_level_gain(m, v, rn_du):
    """Gain in bins of the mean level ``m`` from the squared differences ``v``, and its value at zero level."""
    edges = np.percentile(m, np.linspace(5, 95, 10))
    lev, gain = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (m > lo) & (m < hi)
        lev.append(np.median(m[sel]))
        gain.append(np.median(m[sel]) / (np.median(v[sel]) / 0.4549 - rn_du**2))  # 0.4549: median of chi^2_1
    lev, gain = np.array(lev), np.array(gain)
    return lev, gain, float(np.polyval(np.polyfit(lev, gain, 1), 0.0))


def measure_amplifiers(arm, raws, det, min_sep):
    """Gain and read noise of each amplifier of a detector; prints one line each.

    The frames are processed with a gain of 1, so the mosaic is in DU after
    the bias subtraction. An image of the amplifier numbers, processed in the
    same way, gives the amplifier of each pixel of the mosaic.
    """
    unit = replace(det, gain=1.0, amplifiers=tuple(replace(a, gain=1.0) for a in det.amplifiers))
    images = [preprocess(r, unit).data.astype(float) for r in raws]
    index = np.zeros_like(raws[0], dtype=np.float32)
    for k, a in enumerate(det.amplifiers):
        index[a.data_rows[0]:a.data_rows[1], a.data_cols[0]:a.data_cols[1]] = k + 1
    amp_of = np.rint(preprocess(index, replace(unit, saturation=np.inf)).data).astype(int) - 1
    pixels = fiber_center_pixels(raws, det, min_sep)
    means, var, amps = [], [], []
    for ia, ib in itertools.combinations(images, 2):
        for rows, x, ok in pixels:
            va, vb = ia[rows, x], ib[rows, x]
            ok = ok & (va > 200) & (vb > 200)
            if ok.sum() < 200:
                continue
            idx = np.nonzero(ok)[0]
            s = median_filter(np.interp(np.arange(len(va)), idx, va[idx] / vb[idx]), 51, mode="nearest")
            means.append((0.5 * (va + s * vb))[ok])
            var.append(((va - s * vb) ** 2 / (1 + s**2))[ok])
            amps.append(amp_of[rows, x][ok])
    m, v, k_amp = np.concatenate(means), np.concatenate(var), np.concatenate(amps)
    for k, a in enumerate(det.amplifiers):
        (r0, r1), (o0, o1) = a.data_rows, a.overscan_cols
        rn = []
        for ra, rb in itertools.combinations(raws, 2):
            d = (ra[r0:r1, o0:o1] - rb[r0:r1, o0:o1]).ravel()
            d = d - np.median(d)
            d = d[np.abs(d) < 5 * 1.4826 * np.median(np.abs(d)) + 1]  # cosmic rays; integer counts
            rn.append(np.std(d) / np.sqrt(2))
        rn_du = float(np.median(rn))
        sel = k_amp == k
        if sel.sum() < 10000:
            print(f"{arm} amplifier {k + 1}: too few pixels at fiber centers ({sel.sum()})")
            continue
        lev, gain, g0 = zero_level_gain(m[sel], v[sel], rn_du)
        bins = dict(zip(np.round(lev).astype(int).tolist(), np.round(gain, 3).tolist()))
        print(f"{arm} amplifier {k + 1} (raw rows {r0}-{r1}, columns {a.data_cols[0]}-{a.data_cols[1]}): "
              f"gain at zero level {g0:.3f} e-/DU; per level bin {bins}; read noise {rn_du:.2f} DU = "
              f"{rn_du * g0:.2f} e-; {sel.sum()} pixels", flush=True)


def main(raw_dir, arms):
    inst = get_instrument(detect_instrument(raw_dir))
    frames = scan(raw_dir, inst)
    for arm in arms:
        flats, _ = calibration_frames(frames, inst, arm)
        if len(flats) < 2:
            raise ValueError(f"{arm}: need at least two compatible flats in the selected calibration block")
        description = inst.arm(inst.read_header(flats[0].path))
        det = description.detector
        raws = [inst.read_raw(f.path)[0].astype(float) for f in flats]
        measure_amplifiers(arm, raws, det, description.trace_min_sep)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
