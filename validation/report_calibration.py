"""Print the calibration table of ``docs/validation_4most.md`` from the calibration files of a reduction.

Usage::

    python validation/report_calibration.py NIGHT_DIR [NIGHT_DIR ...]

Each ``NIGHT_DIR`` is a directory of reduced products with ``calib/calib_<arm>.fits``
(``fiber.pipeline.FiberCalibration``). The output is one Markdown row for each
arm of each night: copy it into the validation report, so that no value is
typed by hand.

Columns:

* fibers with a wavelength solution, of the traced fibers, and the slit
  positions without a trace;
* the calibration fibers with an arc solution, of those with a seed, and the
  median rms of their arc lines (pixels);
* the number of comb lines and the rms of the comb points against the fit of
  their wavelengths (pixels; all arms of a spectrograph share the fit);
* the median rms of the comb lines of one fiber (pixels and km/s);
* the largest difference of the two passes along the slit, and the closure of
  each pass on the arc solutions of its far end (pixels);
* the fibers whose first comb line needed an offset of more than half a comb
  spacing (HRS slitlets).
"""

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from specforge.instruments.qmost import SLIT_POSITIONS

C_KMS = 299792.458


def row(path):
    """The values of one calibration file as a list of table cells."""
    with fits.open(path) as h:
        meta = json.loads(h[0].header.get("META", "{}"))
        arm = h[0].header["ARM"]
        wave = np.array(h["WAVE"].data, float)
        fps = np.array(h["FIBERS"].data["FPS"])
    solved = np.isfinite(wave).all(axis=1)
    missing = sorted(set(SLIT_POSITIONS.tolist()) - set(int(p) for p in fps))
    mid = wave[solved][:, wave.shape[1] // 2 - 50:wave.shape[1] // 2 + 50]
    kms_per_px = float(np.median(np.abs(np.gradient(mid, axis=1)) / mid) * C_KMS)
    boot = meta.get("boot", {})
    arc, comb, prop = boot.get("arc", {}), boot.get("comb", {}), boot.get("propagation", {})
    rms = meta.get("wave_rms_px_median", np.nan)
    closure = prop.get("closure_px", {})
    return [arm, f"{int(solved.sum())} of {len(fps)}", ", ".join(str(p) for p in missing) or "none",
            f"{arc.get('n_fibers', 0)} of {arc.get('seeded_fibers', 0)}", f"{arc.get('rms_px_median', np.nan):.3f}",
            comb.get("n_lines", "-"), f"{comb.get('rms_pix', np.nan):.3f}", f"{rms:.3f}", f"{rms * kms_per_px:.2f}",
            f"{prop.get('pass_difference_px_max', np.nan):.3f}",
            " / ".join(f"{closure.get(k, np.nan):.2f}" for k in ("forward", "backward")),
            prop.get("n_wide_offset", 0)]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directories", nargs="+")
    a = parser.parse_args()
    header = ["Night", "Arm", "Fibers with wavelengths", "Slit positions without a trace",
              "Calibration fibers with an arc solution", "Their arc rms (px)", "Comb lines", "Comb fit rms (px)",
              "Comb rms of one fiber (px)", "(km/s)", "Passes differ by (px)", "Closure, two passes (px)",
              "Fibers with a wide offset"]
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for d in a.directories:
        for path in sorted((Path(d) / "calib").glob("calib_*.fits")):
            print("| " + " | ".join(str(x) for x in [Path(d).name] + row(path)) + " |")


if __name__ == "__main__":
    main()
