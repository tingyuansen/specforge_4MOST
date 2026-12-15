"""Compare the counts of bright stars in a product with a box sum on the raw frame.

Usage::

    python validation/check_box_extraction.py RAW_FILE CALIB_DIR PRODUCT [PRODUCT ...] [--stars 12]

``RAW_FILE`` is the raw frame of one exposure of one spectrograph,
``CALIB_DIR`` the calibration files of the reduction (``calib_<arm>.fits``:
only the positions of the fiber traces are used) and each ``PRODUCT`` one arm
of that exposure (``<arm>_<frame>_fibers.fits``).

The script is a simple reduction that shares no step with the extraction of
the pipeline. It subtracts the bias and applies the gain
(``core.detector.preprocess``), and sums the pixels within 3.5 pixels of the
trace of a fiber in each detector row, with no profile, no weights and no
correction. It takes the stars with the highest counts whose two neighbors
on each side have less than 30% of their counts: a neighbor at one fiber
pitch (5 sigma of the profile) has 0.8% of its light in the box of the
star, so the sum is then the light of the star within 0.5%. The counts of the product are its flux plus its sky model,
times the fiber flat that divided them (``BLAZE``).

Output per arm: the median over the stars of the ratio "product over box
sum" (the median over the central 60% of the rows of each star) and its
range. A ratio of 1 means that the extraction of the pipeline keeps the
counts of the raw frame. Use it as evidence when the counts of the stars
differ from a prediction: the difference is then not a loss in the
extraction.
"""

import argparse
import re
import warnings
from pathlib import Path

import numpy as np

from specforge.core.detector import preprocess
from specforge.core.spectrum import EchelleSpectrum
from specforge.fiber.pipeline import FiberCalibration
from specforge.instruments import get_instrument

PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(?P<color>BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
HALF_WIDTH = 3.5  # pixels on each side of the trace
NEIGHBOR_LIMIT = 0.3  # largest counts of a neighbor, as a fraction of the star


def box_sum(image, centers, half_width=HALF_WIDTH):
    """Sum ``image`` (rows x columns) within ``half_width`` pixels of ``centers`` (one per row), with pixel fractions.

    A pixel that the box covers in part enters with the covered fraction.
    Returns NaN for a row whose box leaves the image.
    """
    ny, nx = image.shape
    out = np.full(ny, np.nan)
    lo, hi = centers - half_width, centers + half_width
    for y in range(ny):
        if not (np.isfinite(lo[y]) and lo[y] >= 0 and hi[y] <= nx - 1):
            continue
        first, last = int(np.floor(lo[y] + 0.5)), int(np.floor(hi[y] + 0.5))
        weights = np.ones(last - first + 1)
        weights[0] = first + 0.5 - lo[y]
        weights[-1] = hi[y] - (last - 0.5)
        out[y] = float(np.sum(image[y, first:last + 1] * weights))
    return out


def isolated_bright(counts, kind, n, limit=NEIGHBOR_LIMIT):
    """Indices of the ``n`` target fibers with the highest counts whose two neighbors on each side are faint."""
    order = [k for k in np.argsort(-np.nan_to_num(counts)) if kind[k] == "OBJECT" and np.isfinite(counts[k])]
    picked = []
    for k in order:
        near = [j for j in (k - 2, k - 1, k + 1, k + 2) if 0 <= j < len(counts)]
        if len(near) == 4 and all(np.nan_to_num(counts[j]) < limit * counts[k] for j in near):
            picked.append(int(k))
        if len(picked) == n:
            break
    return picked


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_file")
    parser.add_argument("calib_dir")
    parser.add_argument("products", nargs="+")
    parser.add_argument("--stars", type=int, default=12)
    a = parser.parse_args()
    inst = get_instrument("qmost")
    for path in a.products:
        m = PRODUCT.match(Path(path).name)
        if not m:
            raise SystemExit(f"{path}: not a product name")
        arm = inst.arms[m["arm"]]
        cal = FiberCalibration.load(Path(a.calib_dir) / f"calib_{m['arm']}.fits")
        sp = EchelleSpectrum.read(path)
        raw, _ = inst.read_raw(f"{a.raw_file}[{m['color']}_DATA]")
        image = preprocess(raw, arm.detector).data
        shift = float(sp.header.get("HIERARCH SF TRACE_SHIFT_PX", sp.header.get("SF TRACE_SHIFT_PX", 0.0)))
        traces = cal.traces.shifted(shift)
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            product_counts = (sp.flux + sp.sky) * sp.blaze
            level = np.nanmedian(product_counts, axis=1)
        kind = np.asarray(sp.order_table["type"]).astype(str)
        rows = np.arange(traces.ny)
        inner = slice(int(0.2 * traces.ny), int(0.8 * traces.ny))
        ratios = []
        for k in isolated_bright(level, kind, a.stars):
            box = box_sum(image, traces.center(k, rows))
            with np.errstate(invalid="ignore", divide="ignore"):
                r = product_counts[k][inner] / box[inner]
            ratios.append(float(np.nanmedian(r)))
        if not ratios:
            print(f"{m['arm']}: no isolated bright star")
            continue
        print(f"{m['arm']}: {len(ratios)} stars with {np.nanmedian(level[isolated_bright(level, kind, a.stars)]):.0f} "
              f"e- per pixel (median); product over box sum: median {np.median(ratios):.4f}, "
              f"range {min(ratios):.4f} to {max(ratios):.4f}")


if __name__ == "__main__":
    main()
