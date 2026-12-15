"""Measure the offset of the sky emission lines against the catalog in parts of an arm.

Usage::

    python validation/check_sky_line_regions.py REDUCED_DIR ARM [--windows 7230-7430 7700-8110 ...]
        [--parts 4] [--every 3] [--fibers 4]

``REDUCED_DIR`` holds the products of one night and ``ARM`` is one arm
(``LRB_RED``).

The zero point of an exposure makes the mean offset of its sky lines zero.
It is one number for the arm. This script tests the wavelength scale inside
the arm: it measures the offset of the sky lines in each wavelength window
separately. An offset that changes along the arm is an error of the
wavelength scale (a tilt), and it is the same for the light of the stars.
The test needs no stellar template.

For every ``--every``-th exposure and every ``--fibers``-th sky fiber, the
spectrum before the sky subtraction (flux plus sky model) is correlated in
each window with the catalog lines (``sky_vacuum.csv``) as Gaussians of the
resolving power of the arm, for shifts of -12 to +12 km/s. A parabola
through the peak gives the offset. Without ``--windows`` the range of the
arm is cut into ``--parts`` equal windows.

Output: per window, the median offset over the fibers and exposures (km/s;
positive: the lines of the product are redder than the catalog), its error,
the scatter, the number of spectra and the median peak of the correlation.
Then the slope of a straight line through the window medians (km/s per
1000 A), and the same per half of the slit and per third of the night: a
tilt that is the same in these parts can be corrected with one value.
"""

import argparse
import warnings
from pathlib import Path

import numpy as np

from specforge.core.spectrum import EchelleSpectrum
from specforge.core.wavecal import C_KMS, load_linelist
from specforge.instruments import get_instrument

SHIFTS = np.arange(-12.0, 12.01, 0.25)  # km/s
MIN_PIXELS = 60
MIN_PEAK = 0.5


def line_model(wave, centers, intensities, sigma):
    """Sum of Gaussians of width ``sigma`` (Angstrom) at ``centers`` on ``wave``."""
    model = np.zeros(len(wave))
    for c, a in zip(centers, intensities):
        near = np.abs(wave - c) < 5 * sigma
        model[near] += a * np.exp(-0.5 * ((wave[near] - c) / sigma) ** 2)
    return model


def window_offset(wave, spectrum, cat_wave, cat_intensity, resolution, shifts=SHIFTS):
    """Return ``(offset in km/s, peak)`` of the lines of ``spectrum`` against the catalog, or ``(nan, nan)``.

    The offset is the shift of the catalog that gives the largest
    correlation with the spectrum (median subtracted), from a parabola
    through the five values around the peak. No value if the peak is at an
    end of ``shifts``.
    """
    ok = np.isfinite(wave) & np.isfinite(spectrum)
    if ok.sum() < MIN_PIXELS or not len(cat_wave):
        return np.nan, np.nan
    w, s = wave[ok], spectrum[ok] - np.median(spectrum[ok])
    sigma = float(np.mean(w)) / resolution / 2.3548
    cc = np.full(len(shifts), np.nan)
    norm = np.sqrt(np.sum(s**2))
    for i, v in enumerate(shifts):
        model = line_model(w, cat_wave * (1 + v / C_KMS), cat_intensity, sigma)
        model -= model.mean()
        den = np.sqrt(np.sum(model**2)) * norm
        if den > 0:
            cc[i] = np.sum(model * s) / den
    if not np.isfinite(cc).any():
        return np.nan, np.nan
    j = int(np.nanargmax(cc))
    if j < 2 or j > len(cc) - 3 or not np.isfinite(cc[j - 2:j + 3]).all():
        return np.nan, np.nan
    a, b, _ = np.polyfit(shifts[j - 2:j + 3], cc[j - 2:j + 3], 2)
    return (float(-b / (2 * a)), float(cc[j])) if a < 0 else (np.nan, np.nan)


def robust(values):
    """``dict(n, median, error, scatter)`` of the finite values, or ``dict(n)`` for fewer than 5."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return dict(n=int(len(v)))
    scatter = 1.4826 * np.median(np.abs(v - np.median(v)))
    return dict(n=int(len(v)), median=float(np.median(v)), error=float(scatter / np.sqrt(len(v))),
                scatter=float(scatter))


def slope(centers, medians):
    """Slope (km/s per 1000 A) of a straight line through the window medians; NaN with fewer than 2 windows."""
    c, m = np.asarray(centers, float), np.asarray(medians, float)
    ok = np.isfinite(c) & np.isfinite(m)
    return float(np.polyfit(c[ok] / 1000.0, m[ok], 1)[0]) if ok.sum() >= 2 else np.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reduced")
    parser.add_argument("arm")
    parser.add_argument("--windows", nargs="*", default=[])
    parser.add_argument("--parts", type=int, default=4)
    parser.add_argument("--every", type=int, default=3)
    parser.add_argument("--fibers", type=int, default=4)
    a = parser.parse_args()
    arm = get_instrument("qmost").arms[a.arm]
    paths = sorted(p for p in Path(a.reduced).glob(f"{a.arm}_*_fibers.fits") if "_stack_" not in p.name)[::a.every]
    if not paths:
        raise SystemExit(f"no product of {a.arm} in {a.reduced}")
    windows = [tuple(float(x) for x in w.split("-")) for w in a.windows]
    rows = []  # window index, offset, peak, slit position (0 to 1), exposure index
    for e, path in enumerate(paths):
        sp = EchelleSpectrum.read(path)
        kind = np.asarray(sp.order_table["type"]).astype(str)
        if not windows:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                lo, hi = float(np.nanpercentile(sp.wave, 1)), float(np.nanpercentile(sp.wave, 99))
            edges = np.linspace(lo, hi, a.parts + 1)
            windows = list(zip(edges[:-1], edges[1:]))
        catalogs = [load_linelist("sky_vacuum.csv", (lo - 5, hi + 5)) for lo, hi in windows]
        sky_rows = np.nonzero(kind == "SKY")[0][::a.fibers]
        for k in sky_rows:
            spectrum = sp.flux[k] + sp.sky[k]
            for i, ((lo, hi), cat) in enumerate(zip(windows, catalogs)):
                sel = (sp.wave[k] > lo) & (sp.wave[k] < hi)
                v, peak = window_offset(sp.wave[k][sel], spectrum[sel], np.asarray(cat["wave"], float),
                                        np.asarray(cat["intensity"], float), arm.resolution)
                if np.isfinite(v) and peak >= MIN_PEAK:
                    rows.append((i, v, peak, k / max(len(kind) - 1, 1), e / max(len(paths) - 1, 1)))
        print(f"{path.name}: {len(sky_rows)} sky fibers", flush=True)
    r = np.array(rows, float).reshape(-1, 5)
    centers = [0.5 * (lo + hi) for lo, hi in windows]
    print(f"\n{a.arm}: sky lines against the catalog (km/s; positive: the lines of the product are redder)")
    print("| Window (A) | Median | Its error | Scatter | Spectra | Median peak |")
    print("|---|---|---|---|---|---|")
    medians = []
    for i, (lo, hi) in enumerate(windows):
        pick = r[:, 0] == i
        o = robust(r[pick, 1])
        medians.append(o.get("median", np.nan))
        if "median" in o:
            print(f"| {lo:.0f} to {hi:.0f} | {o['median']:+.2f} | {o['error']:.2f} | {o['scatter']:.2f} | {o['n']} | "
                  f"{np.median(r[pick, 2]):.2f} |")
        else:
            print(f"| {lo:.0f} to {hi:.0f} | - | - | - | {o['n']} | - |")
    print(f"\nSlope of the window medians: {slope(centers, medians):+.2f} km/s per 1000 A")
    for label, column, parts in (("half of the slit", 3, ((0.0, 0.5), (0.5, 1.01))),
                                 ("third of the night", 4, ((0.0, 0.34), (0.34, 0.67), (0.67, 1.01)))):
        values = []
        for lo, hi in parts:
            pick = (r[:, column] >= lo) & (r[:, column] < hi)
            part = [robust(r[pick & (r[:, 0] == i), 1]).get("median", np.nan) for i in range(len(windows))]
            values.append(slope(centers, part))
        print(f"Slope per {label}: " + ", ".join(f"{v:+.2f}" for v in values))


if __name__ == "__main__":
    main()
