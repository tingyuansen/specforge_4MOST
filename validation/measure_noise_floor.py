"""Noise floor of bright spectra: the noise beyond the photon noise, from two exposures of the same star.

Usage::

    python validation/measure_noise_floor.py REDUCED_NIGHT_DIR [REDUCED_NIGHT_DIR ...] [--out FILE]

A pair is one target in the same fiber in two consecutive exposures of one field (the
same pointing on the same night) with a median S/N above ``SNR_MIN`` in
both. A running median of the flux ratio (``SMOOTH`` rows) removes changes
of throughput and seeing. The reduced chi^2 of a pair is the median of
chi^2 over its pixels divided by 0.4549 (the median for one degree of
freedom): residuals of lines and cosmic rays do not count. The floor ``f``
is the fraction of the flux per pixel for which the median over the pairs
of this chi^2 is 1,
with the variance ``err^2 - (f0 flux)^2 + f^2 flux^2`` of each spectrum
(``f0`` is the floor in the errors of the product, ``SF NOISE_FLOOR``).
The products are sky-subtracted: changes of the sky lines between the
exposures do not enter, as far as the sky model removes them.

Output: for each arm, the floor of each night and of all nights, the number
of pairs and an error from a bootstrap over the pairs. The floors go into
``NOISE_FLOOR`` of ``specforge.instruments.qmost``.
"""

import argparse
import glob
import json
import os
import warnings

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

SNR_MIN = 60.0  # median S/N of a fiber in both exposures of a pair
SMOOTH = 201  # rows of the running median of the flux ratio
CHI2_MEDIAN = 0.4549  # median of chi^2 with one degree of freedom
EDGE = 100  # rows at each end of the arm that the test does not use
FLOOR_MAX = 0.01  # a larger floor is not a noise floor
BOOTSTRAP = 50


def read(path):
    """Return the header values and the target spectra of one product (flux, error, quality)."""
    with fits.open(path) as hdul:
        header, table = hdul[0].header, hdul["ORDERS"].data
        kind = np.char.strip(np.asarray(table["TYPE"]).astype(str))
        quality = np.asarray(table["QUALITY"], int)
        flux, err = (np.asarray(hdul[name].data, float) for name in ("FLUX", "ERR"))
        name = np.char.strip(np.asarray(table["NAME"]).astype(str))
    floor = float(header.get("HIERARCH SF NOISE_FLOOR", 0.0))
    point = (round(float(header.get("RA", np.nan)), 2), round(float(header.get("DEC", np.nan)), 2))
    return dict(mjd=float(header.get("MJD-OBS", np.nan)), point=point, floor=floor, name=name,
                fibers=np.nonzero((kind == "OBJECT") & (quality == 0))[0], flux=flux, err=err)


def pair_terms(a, b):
    """Return ``(fa, fb, va, vb)`` of each bright fiber of two exposures, without the floor of the products.

    A fiber enters only if it has the same target in both exposures.
    """
    out = []
    for k in np.intersect1d(a["fibers"], b["fibers"]):
        if not a["name"][k] or a["name"][k] != b["name"][k]:
            continue
        fa, fb, ea, eb = a["flux"][k], b["flux"][k], a["err"][k], b["err"][k]
        ok = np.isfinite(fa) & np.isfinite(fb) & np.isfinite(ea) & np.isfinite(eb) & (ea > 0) & (eb > 0)
        if ok.sum() < 3 * SMOOTH or min(np.median(fa[ok] / ea[ok]), np.median(fb[ok] / eb[ok])) < SNR_MIN:
            continue
        ratio = np.where(ok, fa / np.where(ok, fb, 1.0), np.nan)
        scale = median_filter(np.nan_to_num(ratio, nan=np.nanmedian(ratio)), SMOOTH, mode="nearest")[ok]
        va = np.clip(ea[ok] ** 2 - (a["floor"] * fa[ok]) ** 2, 0, None)
        vb = np.clip(eb[ok] ** 2 - (b["floor"] * fb[ok]) ** 2, 0, None) * scale**2
        out.append((fa[ok], fb[ok] * scale, va, vb))
    return out


def chi2_values(pairs, f):
    """Return the reduced chi^2 of each pair with the floor ``f``."""
    vals = []
    for fa, fb, va, vb in pairs:
        c = ((fa - fb) / np.sqrt(va + vb + f**2 * (fa**2 + fb**2)))[EDGE:-EDGE]
        vals.append(np.median(c**2) / CHI2_MEDIAN)  # robust: lines, cosmic rays and bad pixels do not count
    return np.array(vals)


def floor_of(pairs):
    """Return the floor for which the median reduced chi^2 of the pairs is 1 (NaN if it is above FLOOR_MAX)."""
    if np.median(chi2_values(pairs, 0.0)) <= 1.0:
        return 0.0
    lo, hi = 0.0, FLOOR_MAX
    if np.median(chi2_values(pairs, hi)) > 1.0:
        return np.nan
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if np.median(chi2_values(pairs, mid)) > 1.0 else (lo, mid)
    return 0.5 * (lo + hi)


def arm_pairs(night_dir, arm):
    """Return the pairs of one arm of one night (single exposures; a stack shares the noise of its exposures)."""
    frames = [read(p) for p in sorted(glob.glob(os.path.join(night_dir, f"{arm}_2*T??????_fibers.fits")))]
    frames.sort(key=lambda f: f["mjd"])
    pairs = []
    by_point = {}
    for f in frames:
        by_point.setdefault(f["point"], []).append(f)
    for group in by_point.values():
        for a, b in zip(group[:-1], group[1:]):
            pairs.extend(pair_terms(a, b))
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("nights", nargs="+", help="directories of reduced products, one per night")
    parser.add_argument("--arms", nargs="*", default=["HR_BLUE", "HR_GREEN", "HR_RED", "LRA_BLUE", "LRA_GREEN",
                                                       "LRA_RED", "LRB_BLUE", "LRB_GREEN", "LRB_RED"])
    parser.add_argument("--out", default=None, help="JSON file of the result")
    args = parser.parse_args()
    rng = np.random.default_rng(1)
    result = {}
    warnings.simplefilter("ignore", RuntimeWarning)
    for arm in args.arms:
        every, per_night = [], {}
        for night in args.nights:
            pairs = arm_pairs(night, arm)
            name = os.path.basename(os.path.normpath(night))
            per_night[name] = dict(pairs=len(pairs), floor=floor_of(pairs) if len(pairs) >= 3 else None)
            every.extend(pairs)
        entry = dict(nights=per_night, pairs=len(every))
        if len(every) >= 3:
            entry["floor"] = floor_of(every)
            boot = [floor_of([every[i] for i in rng.integers(0, len(every), len(every))]) for _ in range(BOOTSTRAP)]
            entry["floor_err"] = float(np.nanstd(boot))
            entry["chi2_at_floor"] = float(np.median(chi2_values(every, entry["floor"])))
        result[arm] = entry
        print(arm, json.dumps(entry), flush=True)
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
