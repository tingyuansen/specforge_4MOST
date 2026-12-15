"""Compare the wavelengths that the spectrographs give to the same comb lines.

Usage::

    python validation/check_comb_scales.py REDUCED_DIR [REDUCED_DIR ...] [--windows 8]

``REDUCED_DIR`` holds the products of one night; its ``calib`` directory has
the calibration of each arm (``calib_<arm>.fits`` with the comb line list
``COMBLINES``).

The three spectrographs see the same Fabry-Perot etalon, so a comb line has
one wavelength. Each spectrograph gives the line a wavelength of its own:
from the arc lamp in its calibration fibers
(:func:`specforge.fiber.comb.comb_linelist`). The difference of two line
lists is the difference of the two wavelength scales, and it needs no sky
line, no star and no reduced spectrum. A constant difference is a zero
point (the zero point of an exposure removes it). A difference that changes
with the wavelength is a tilt of one scale against the other.

For each pair of arms that have comb lines in common, the script matches
each line of the first list with the nearest line of the second list
(within a quarter of the line spacing) and prints, in ``--windows`` parts
of the common range: the central wavelength and the median difference in
km/s (first minus second). Then the slope of a straight line through the
differences (km/s per 1000 A) and the rms about it. Compare the slope with
the difference of the sky-line slopes of the two arms
(``validation/check_sky_line_regions.py``).
"""

import argparse
from pathlib import Path

import numpy as np
from astropy.io import fits

C_KMS = 299792.458
SPECTROGRAPHS = ("LRA", "LRB", "HR")
COLORS = ("BLUE", "GREEN", "RED")
MIN_LINES = 20


def match_lines(a, b):
    """Return the lines of ``a`` that have a line of ``b`` within a quarter of the spacing, and their differences.

    ``a`` and ``b`` are sorted wavelengths. The result is ``(wavelength, km/s)``
    with the difference "a minus b".
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return np.zeros(0), np.zeros(0)
    j = np.clip(np.searchsorted(b, a), 1, len(b) - 1)
    near = np.where(np.abs(a - b[j - 1]) < np.abs(a - b[j]), b[j - 1], b[j])
    spacing = np.interp(a, b[1:], np.diff(b))
    ok = (a > b[0]) & (a < b[-1]) & (np.abs(a - near) < 0.25 * spacing)
    return a[ok], (a[ok] - near[ok]) / a[ok] * C_KMS


def compare(a, b, windows=8):
    """Return ``dict(n, centers, medians, slope, rms)`` of the difference of two comb line lists, or ``dict(n)``.

    ``slope`` is in km/s per 1000 A; ``rms`` is the scatter of the lines
    about the straight line (km/s), after the rejection of lines beyond 4
    robust sigma.
    """
    lam, v = match_lines(a, b)
    if len(lam) < MIN_LINES:
        return dict(n=int(len(lam)))
    parts = np.array_split(np.arange(len(lam)), windows)
    keep = np.ones(len(lam), bool)
    for _ in range(5):
        coef = np.polyfit(lam[keep] / 1000.0, v[keep], 1)
        r = v - np.polyval(coef, lam / 1000.0)
        sigma = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        new = np.abs(r) < 4.0 * max(sigma, 1e-6)
        if new.sum() == keep.sum():
            break
        keep = new
    return dict(n=int(len(lam)), centers=[float(lam[p].mean()) for p in parts],
                medians=[float(np.median(v[p])) for p in parts], slope=float(coef[0]),
                rms=float(np.std(r[keep])))


def comb_lines(reduced, arm):
    """The comb line list of one arm from the calibration file of a night, or None."""
    path = Path(reduced) / "calib" / f"calib_{arm}.fits"
    if not path.exists():
        return None
    with fits.open(path) as h:
        return np.sort(np.asarray(h["COMBLINES"].data, float)) if "COMBLINES" in h else None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reduced", nargs="+")
    parser.add_argument("--windows", type=int, default=8)
    a = parser.parse_args()
    for reduced in a.reduced:
        lists = {f"{s}_{c}": comb_lines(reduced, f"{s}_{c}") for s in SPECTROGRAPHS for c in COLORS}
        lists = {k: v for k, v in lists.items() if v is not None}
        print(f"\n{reduced}: comb lines of two spectrographs, first minus second (km/s)")
        print("| Arms | Lines | Centers of the windows (A) | Medians | Slope (km/s per 1000 A) | Rms |")
        print("|---|---|---|---|---|---|")
        names = sorted(lists)
        for i, first in enumerate(names):
            for second in names[i + 1:]:
                if first.split("_")[0] == second.split("_")[0]:
                    continue  # one spectrograph: one comb fit for its three arms
                r = compare(lists[first], lists[second], a.windows)
                if "slope" not in r:
                    continue
                print(f"| {first}, {second} | {r['n']} | " + ", ".join(f"{c:.0f}" for c in r["centers"]) + " | "
                      + ", ".join(f"{m:+.2f}" for m in r["medians"]) + f" | {r['slope']:+.2f} | {r['rms']:.2f} |")


if __name__ == "__main__":
    main()
