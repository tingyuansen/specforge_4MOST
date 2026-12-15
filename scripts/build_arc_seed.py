"""Build the seed of the arc solution of the calibration fibers from the calibration files of a checked night.

Usage::

    python scripts/build_arc_seed.py CALIB_FILE [CALIB_FILE ...] [--out src/specforge/instruments/qmost]

Each ``CALIB_FILE`` is a ``calib_<arm>.fits`` of a reduction
(``fiber.pipeline.FiberCalibration``). Use a night on which the arm has a
wavelength solution for all its fibers and passes the checks of the comb
calibration (the two passes along the slit agree, and each arrives at the arc
solutions of its far end).

The script takes the wavelengths of the calibration fibers (the first and
the last slitlet), fits a Chebyshev series of degree 10 to the wavelength
against the row of each fiber, and writes ``arc_seed_<arm>.npz`` with the
slit positions, the coefficients, the number of rows and the name of the
source file. It refuses a fiber whose series differs from its wavelengths by
more than 0.01 pixel.

``fiber.wavecal.fiber_wavelengths`` starts the arc solution of each
calibration fiber from this seed: it measures the shift of the arc lines
against the seed and fits again. The seed does not set a wavelength; it
selects the lines.
"""

import argparse
from pathlib import Path

import numpy as np

from specforge.fiber.pipeline import FiberCalibration
from specforge.instruments.qmost import SLIT_POSITIONS, SLITLETS

DEGREE = 10


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("calib_files", nargs="+")
    parser.add_argument("--out",
                        default=str(Path(__file__).resolve().parent.parent / "src/specforge/instruments/qmost"))
    a = parser.parse_args()
    simcal = set(SLIT_POSITIONS[(SLITLETS == SLITLETS[0]) | (SLITLETS == SLITLETS[-1])].tolist())
    for path in a.calib_files:
        cal = FiberCalibration.load(path)
        ny = cal.wave.shape[1]
        x = 2.0 * np.arange(ny) / (ny - 1) - 1.0
        positions, coefficients, worst = [], [], 0.0
        for k, p in enumerate(cal.fps):
            if int(p) not in simcal or not np.isfinite(cal.wave[k]).all():
                continue
            c = np.polynomial.chebyshev.chebfit(x, cal.wave[k], DEGREE)
            resid = np.abs(np.polynomial.chebyshev.chebval(x, c) - cal.wave[k]) / np.abs(np.gradient(cal.wave[k]))
            if resid.max() > 0.01:
                raise SystemExit(f"{path}: slit position {int(p)}: the series differs by {resid.max():.3f} pixel")
            worst = max(worst, float(resid.max()))
            positions.append(int(p)), coefficients.append(c)
        if len(positions) < 4:
            raise SystemExit(f"{path}: fewer than 4 calibration fibers with a wavelength solution")
        out = Path(a.out) / f"arc_seed_{cal.arm}.npz"
        np.savez(out, positions=np.array(positions), coefficients=np.array(coefficients), ny=ny, arm=cal.arm,
                 source=str(Path(path).resolve().parent.parent.name + "/" + Path(path).name))
        print(f"{cal.arm}: {len(positions)} calibration fibers (slit positions {positions}), "
              f"largest difference {worst:.4f} pixel -> {out}")


if __name__ == "__main__":
    main()
