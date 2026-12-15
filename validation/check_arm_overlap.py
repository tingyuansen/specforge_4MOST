"""Compare the wavelength scales of two arms on the comb lines that both arms see (the arm overlaps).

The Fabry-Perot comb of the ``WAVE,DAY`` frame is one physical set of lines.
In the wavelength range that two arms share (blue and green near 5240 to
5550 A, green and red near 6900 to 7230 A in the low-resolution
spectrographs), both arms see the same comb lines in the same fibers. The
arc lines of an arm do not reach the end of its range, so the wavelengths
there depend on the continuation of the comb. This script measures the
difference of the wavelengths that the two arms give to the same comb line:
a check of the arm ends that does not use the arc lines of the same arm.

Usage::

    python validation/check_arm_overlap.py RAW_DIR CALIB_DIR SPECTROGRAPH [--fibers 40]

``CALIB_DIR`` holds ``calib_<arm>.fits`` of the three arms (missing files are
made from ``RAW_DIR`` and written there, with the comb lines of the three
arms shared as in the pipeline). The script prints, for each pair of
arms and in bins of wavelength, the median difference (second arm minus first
arm) in Angstrom, in pixels of the first arm and in km/s, and its scatter
over the fibers.
"""

import argparse
import warnings
from pathlib import Path

import numpy as np

from specforge.core.detector import preprocess
from specforge.core.obslog import scan
from specforge.core.wavecal import find_lines
from specforge.fiber.extract import extract_fibers, fiber_background
from specforge.fiber.pipeline import (FiberCalibration, calibration_frames, finish_fiber_calibration,
                                      group_comb_points, prepare_fiber_calibration)
from specforge.instruments import get_instrument

C_KMS = 299792.458


def comb_lines(inst, frames, arm, calib_dir, drafts):
    """Return ``{slit position: (wavelengths, dispersion)}`` of the comb lines of every fiber of one arm."""
    path = Path(calib_dir) / f"calib_{arm}.fits"
    if path.exists():
        cal = FiberCalibration.load(path)
    else:
        if arm not in drafts:
            drafts[arm] = prepare_fiber_calibration(frames, inst, arm, verbose=False)
        extra = group_comb_points(frames, inst, arm, drafts, calib_dir, verbose=True)
        cal = finish_fiber_calibration(drafts[arm], extra, verbose=False)
        cal.save(path)
    _, comb_frame = calibration_frames(frames, inst, arm)
    raw, header = inst.read_raw(comb_frame.path)
    det = inst.arm(header).detector
    im = preprocess(raw, det)
    flux, var = extract_fibers(im.data, im.var, im.mask, cal.traces, det.read_noise,
                               background=fiber_background(im.data, cal.traces), template=cal.template)
    rows = np.arange(cal.traces.ny, dtype=float)
    out = {}
    for k, p in enumerate(cal.fps):
        if p <= 0 or not np.isfinite(cal.wave[k]).all():
            continue
        L = find_lines(np.nan_to_num(flux[k]), np.nan_to_num(var[k], nan=1e12), nsigma=10.0)
        dispersion = np.abs(np.interp(L["pix"], rows, np.gradient(cal.wave[k])))
        out[int(p)] = (np.interp(L["pix"], rows, cal.wave[k]), dispersion)
    fit_range = cal.meta.get("boot", {}).get("comb", {}).get("fit_range_A")
    return out, fit_range


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_dir")
    parser.add_argument("calib_dir")
    parser.add_argument("spectrograph", choices=("LRA", "LRB", "HR"))
    parser.add_argument("--fibers", type=int, default=40)
    a = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)
    Path(a.calib_dir).mkdir(parents=True, exist_ok=True)
    inst = get_instrument("qmost")
    frames = [f for f in scan(a.raw_dir, inst) if f.kind != "science"]
    lines, drafts = {}, {}
    for color in ("BLUE", "GREEN", "RED"):
        lines[color], fit_range = comb_lines(inst, frames, f"{a.spectrograph}_{color}", a.calib_dir, drafts)
        print(f"{a.spectrograph}_{color}: {len(lines[color])} fibers; arc-anchored comb range {fit_range}", flush=True)
    for first, second in (("BLUE", "GREEN"), ("GREEN", "RED")):
        common = sorted(set(lines[first]) & set(lines[second]))
        pick = common[::max(len(common) // a.fibers, 1)]
        wave, diff, disp = [], [], []
        for p in pick:
            (w1, d1), (w2, _) = lines[first][p], lines[second][p]
            if not len(w1) or not len(w2):
                continue
            lo, hi = max(w1.min(), w2.min()), min(w1.max(), w2.max())
            sel = (w1 > lo) & (w1 < hi)
            if sel.sum() < 3:
                continue
            w2 = np.sort(w2)
            j = np.clip(np.searchsorted(w2, w1[sel]), 1, len(w2) - 1)
            near = np.where(np.abs(w1[sel] - w2[j - 1]) < np.abs(w1[sel] - w2[j]), w2[j - 1], w2[j])
            spacing = np.median(np.diff(w2[(w2 > lo) & (w2 < hi)])) if ((w2 > lo) & (w2 < hi)).sum() > 2 else np.inf
            ok = np.abs(near - w1[sel]) < 0.4 * spacing
            wave += list(w1[sel][ok])
            diff += list((near - w1[sel])[ok])
            disp += list(d1[sel][ok])
        wave, diff, disp = np.array(wave), np.array(diff), np.array(disp)
        if not len(wave):
            print(f"{first}-{second}: no common comb lines")
            continue
        print(f"{a.spectrograph} {second} minus {first}: {len(wave)} line pairs in {len(pick)} fibers, "
              f"{wave.min():.0f} to {wave.max():.0f} A")
        edges = np.linspace(wave.min(), wave.max(), 9)
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (wave >= lo) & (wave <= hi)
            if m.sum() < 5:
                continue
            med = np.median(diff[m])
            scatter = 1.4826 * np.median(np.abs(diff[m] - med))
            print(f"  {lo:7.0f}-{hi:5.0f} A: {med:+.3f} A = {med / np.median(disp[m]):+.2f} px = "
                  f"{med / np.median(wave[m]) * C_KMS:+.1f} km/s; scatter {scatter:.3f} A; {m.sum()} pairs")


if __name__ == "__main__":
    main()
