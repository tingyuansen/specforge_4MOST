"""Reduce a few science frames of one arm together and print the values of each step: a fast check of a change.

Usage::

    python validation/check_block.py RAW_DIR CALIB_DIR ARM [--frames 4] [--partners DIR] [--out DIR]

``RAW_DIR`` holds the raw frames of one night. ``CALIB_DIR`` is the
directory ``calib`` of a reduction of that night (``calib_<ARM>.fits``).
The script reduces the first ``--frames`` science frames of the arm with
``fiber.pipeline.reduce_exposures``, as one calibration block. With
``--partners`` (the products of a reduction of that night) the arm reads
the values of its partner arms as in a full reduction: their sky
throughputs, the flux scale and the fiber shifts. Without it the arm
stands alone. The script prints, for each frame, the source and the
value of the zero point, the tilt and the curve of the wavelength scale,
the parts of the sky shape, and the sky that stays in the sky fibers (the
sum of the spectrum over the sum of the subtracted sky; the median over the
sky fibers). With ``--out`` it writes the products.

The unit tests run the functions of the reduction on small arrays. They do
not run the block reduction on real frames: an error in the part after the
sky subtraction (zero point, tilt, curve, sky shape, flux scale, product)
shows only there. This check needs about 10 minutes for four frames. Use
an LRS green or red arm (they have every correction) before you reduce a
night after a change of ``reduce_exposures``. It is not a test of the
values: ``check_regression.py`` compares a reduced night with its
reference.

The script is a file with a main guard: the extraction processes import it.
"""

import argparse
import time
from pathlib import Path

import numpy as np

from specforge.fiber import pipeline as fp


def frame_values(spectrum, qc):
    """Return the printed values of one product: a dict."""
    sky_fibers = np.char.strip(np.asarray(spectrum.order_table["type"]).astype(str)) == "SKY"
    flux, sky = spectrum.flux[sky_fibers], spectrum.sky[sky_fibers]
    ok = np.isfinite(flux) & np.isfinite(sky)
    with np.errstate(invalid="ignore", divide="ignore"):
        left = np.where(ok, flux, 0.0).sum(axis=1) / np.where(ok, sky, 0.0).sum(axis=1)
    shape = spectrum.order_table.get("sky_scale_shape")
    return dict(zero_point=qc.get("drift_source"), zero_point_kms=qc.get("drift_applied_kms"),
                shift_partner=qc.get("sky_shift_partner"),
                shift_rms=round(float(np.nanstd(spectrum.order_table["sky_shift_applied"])), 5),
                tilt=qc.get("tilt_source"), tilt_applied=qc.get("tilt_applied"), curve_nodes=qc.get("curve_nodes"),
                shape_parts=None if shape is None else int(np.shape(shape)[1]),
                shape_edge=[qc[k] for k in sorted(qc, key=lambda k: (len(k), k)) if k.startswith("shape_edge")],
                sky_fibers=int(sky_fibers.sum()),
                sky_left=round(float(np.nanmedian(left)), 4) if sky_fibers.any() else None,
                valid=round(float(np.isfinite(spectrum.flux).mean()), 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_dir")
    parser.add_argument("calib_dir")
    parser.add_argument("arm")
    parser.add_argument("--frames", type=int, default=4)
    parser.add_argument("--partners")
    parser.add_argument("--out")
    a = parser.parse_args()
    inst = fp.get_instrument("qmost")
    science = [f for f in fp.scan(a.raw_dir, inst) if f.arm == a.arm and f.kind == fp.SCIENCE][:a.frames]
    cal = fp.FiberCalibration.load(Path(a.calib_dir) / f"calib_{a.arm}.fits")
    arm = inst.arms[a.arm]
    partners = references = shifts = None
    if a.partners:
        partners = fp.partner_throughputs(a.partners, arm, science, cal.fps) if arm.sky_throughput_from else None
        references = fp.reference_throughputs(a.partners, arm, science, cal.fps)
        shifts = fp.partner_shifts(a.partners, arm, science, cal.fps) if arm.sky_shift_from else None
    start = time.time()
    reduced = fp.reduce_exposures(science, cal, inst, partners, references, shifts)
    print(f"{a.arm}: {len(reduced)} frames in {time.time() - start:.0f} s", flush=True)
    for frame, (spectrum, qc) in zip(science, reduced):
        print(frame.name, frame_values(spectrum, qc), flush=True)
        if a.out:
            Path(a.out).mkdir(parents=True, exist_ok=True)
            spectrum.write(Path(a.out) / f"{a.arm}_{frame.name}_fibers.fits")
    print("ok")


if __name__ == "__main__":
    main()
