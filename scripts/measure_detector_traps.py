"""Bad rows of the 4MOST detectors (dead runs and charge traps), from lamp flats or science frames.

Usage::

    python scripts/measure_detector_traps.py RAW_NIGHT_DIR [RAW_NIGHT_DIR ...] [--kind traceflat|science]
        [--frames 5] [--out FILE]

The detectors are read out along the spatial axis (the columns of the
processed image). A charge trap takes electrons from the pixels of its row
that pass it on the way to the amplifier: the row has a deficit of a few
to 60 electrons over a run of columns. The lamp flat does not remove it (it is
not a loss in proportion to the light), and in the spectra it is a narrow
absorption line at one row in all fibers on that part of the slit (0.1 to
0.3 times the continuum of a faint star in the LRS-A blue arm at row
4192).

For each arm the script takes ``--frames`` frames of each night (lamp flats,
or science frames of at least 600 s with ``--kind science``), makes
``z = (image - median of the rows -3 to +3 without the row) / sigma``,
takes the mean over all frames and a running mean of ``RUN`` columns. A
candidate is a run of at least ``MIN_COLUMNS`` columns below ``-NSIGMA``
times the noise of the running mean. The output gives, for each arm, the
row, the columns ``[start, stop)`` (with ``RUN // 2`` columns more at each
end), the mean ``z`` of the run and of the rows on both sides.

Not every candidate is a bad row. The fringes of the red arms make rows of
alternating sign over all columns, the first row of the upper amplifiers
(row 3072) is low in the flats, and in the science frames the lines of the
stars and of the atmosphere follow curves over the columns: the flat field
and the sky model remove these. A bad row has the same columns in all
frames, and the rows next to it have no deficit. The lamp flats show the
dead runs (the flat falls to about 0; z is clipped at -5); the charge
traps take a few to 60 electrons per pixel and show in the science frames
only. The bad rows go into ``TRAPS`` of ``specforge.instruments.qmost``;
the pipeline masks these pixels.
"""

import argparse
import glob
import json
import os

import numpy as np
from scipy.ndimage import uniform_filter1d

from specforge.core.detector import preprocess
from specforge.instruments import get_instrument

RUN = 51  # columns of the running mean
MIN_COLUMNS = 100  # shortest run of a trap
NSIGMA = 5.0  # threshold in units of the noise of the running mean


def mean_z(paths, inst):
    """Return the mean ``z`` image of the frames of one arm (rows against the median of their neighbors)."""
    total = None
    for path in paths:
        arm = inst.arm(inst.read_header(path))
        im = preprocess(inst.read_raw(path)[0], arm.detector)
        d = im.data.astype(float)
        ref = np.median(np.stack([np.roll(d, k, axis=0) for k in (-3, -2, -1, 1, 2, 3)]), axis=0)
        z = np.clip((d - ref) / np.sqrt(np.maximum(im.var, 1.0)), -5, 5)
        z[:4], z[-4:] = 0, 0
        total = z if total is None else total + z
    return total / len(paths)


def traps(z):
    """Return the runs ``(row, start, stop)`` of one mean ``z`` image."""
    run = uniform_filter1d(z, RUN, axis=1, mode="nearest")
    noise = 1.4826 * np.median(np.abs(run - np.median(run)))
    out = []
    for y in np.nonzero(run.min(axis=1) < -NSIGMA * noise)[0]:
        low = np.concatenate([[0], (run[y] < -NSIGMA * noise).astype(int), [0]])
        edges = np.flatnonzero(np.diff(low))
        out.extend((int(y), int(a), int(b)) for a, b in zip(edges[::2], edges[1::2]) if b - a >= MIN_COLUMNS)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("nights", nargs="+", help="directories of raw files, one per night")
    parser.add_argument("--kind", default="traceflat", choices=("traceflat", "science"))
    parser.add_argument("--frames", type=int, default=5, help="frames per arm and night")
    parser.add_argument("--out", default=None)
    args = parser.parse_args()
    inst = get_instrument("qmost")
    frames = {}
    for night in args.nights:
        per_night = {}
        for f in sorted(glob.glob(os.path.join(night, "QMOST.*.fits"))):
            for path in inst.frame_paths(f):
                header = inst.read_header(path)
                if inst.classify(header) == args.kind and (args.kind != "science"
                                                           or float(header.get("EXPTIME", 0)) >= 600):
                    per_night.setdefault(inst.arm(header).name, []).append(path)
        for arm, paths in per_night.items():
            frames.setdefault(arm, []).extend(paths[: args.frames])
    result = {}
    for arm, paths in sorted(frames.items()):
        z = mean_z(paths, inst)
        runs = [(y, max(a - RUN // 2, 0), b + RUN // 2) for y, a, b in traps(z)]
        result[arm] = [dict(row=y, cols=[a, b], mean_z=round(float(z[y, a:b].mean()), 3),
                            neighbors=[round(float(z[y - 1, a:b].mean()), 3), round(float(z[y + 1, a:b].mean()), 3)])
                       for y, a, b in runs]
        print(arm, len(paths), "frames", json.dumps(result[arm]), flush=True)
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
