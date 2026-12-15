"""Check the line spread function of the calibration against the isolated sky lines of the sky fibers.

Usage::

    python validation/check_line_widths.py REDUCED_DIR [REDUCED_DIR ...] [--arms ARM ...] [--out widths.json]

Each ``REDUCED_DIR`` holds the products of one night and ``calib/calib_<arm>.fits``.
The calibration gives the FWHM of the line spread function of each fiber
from the widths of its comb lines (column ``LSF_FWHM_PIX``;
``specforge.fiber.comb.lsf_fwhm``): the comb lines without the width of the
etalon lines, which the arc lamp in the calibration fibers gives. The lamp
light does not come through the telescope. This script measures the same
width on the light of the sky:

* It takes the sky lines of the catalog (``sky_vacuum.csv``) that are
  isolated: no other line with more than ``NEIGHBOR`` of their intensity
  within ``WINDOW`` pixels, and a width of their own below ``OWN_WIDTH``
  of the width of the arm. The width of a line in the atlas, without the
  resolution of the atlas (``ATLAS_POWER``), is its own width: an OH
  doublet that the atlas does not resolve is wider than a single line.
* In each sky fiber of each exposure it fits a Gaussian to each of these
  lines in the spectrum before the sky subtraction (``FLUX + SKY``). A fit
  counts if the error of its center is below ``MAX_ERR`` pixels.
* The value of a fiber is the median over its lines and exposures.

Output, per arm: the resolving power of the calibration (median and the
16th and 84th percentiles over the fibers, at the center of the arm), the
FWHM of the arc lines and of the etalon lines, the number of sky lines and
of fibers with a value, the median ratio "sky lines over calibration" with
its scatter over the fibers, and the correlation of the two along the slit.
An arm without isolated sky lines (the blue arms) has the calibration
values only.
"""

import argparse
import json
import re
from importlib import resources
from pathlib import Path

import numpy as np
from astropy.io import fits

from specforge.core.wavecal import _fit_gauss

PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
WINDOW = 8.0  # pixels: no other sky line this close
NEIGHBOR = 0.03  # largest intensity of another line in the window, relative to the line
ATLAS_POWER = 43000.0  # resolving power of the sky atlas (Hanuschik 2003)
OWN_WIDTH = 0.3  # largest own FWHM of a line, relative to 2.5 pixels of the arm: it adds less than 5% to the FWHM
MIN_INTENSITY = 0.2  # of the median intensity of the ten brightest lines of the arm
MAX_ERR = 0.05  # pixels: largest error of the center of a fit
HALF = 6  # pixels on each side of the line for the fit


def isolated_lines(wave_range, dispersion):
    """Return the vacuum wavelengths of the isolated sky lines in ``wave_range`` (``dispersion`` in A per pixel)."""
    text = (resources.files("specforge") / "data" / "linelists" / "sky_vacuum.csv").read_text()
    rows = [ln.split(",") for ln in text.splitlines() if ln and not ln.startswith("#")]
    col = {name: j for j, name in enumerate(rows[0])}
    data = np.array([(float(r[col["wave_vac"]]), float(r[col["intensity"]]), float(r[col["fwhm_uves"]]))
                     for r in rows[1:]])
    inside = data[(data[:, 0] > wave_range[0]) & (data[:, 0] < wave_range[1])]
    if len(inside) < 3:
        return np.zeros(0)
    bright = np.median(np.sort(inside[:, 1])[-10:])
    out = []
    for lam, intensity, width in inside:
        near = (np.abs(data[:, 0] - lam) < WINDOW * dispersion) & (data[:, 0] != lam)
        own = np.sqrt(max(width**2 - (lam / ATLAS_POWER) ** 2, 0.0))
        if (intensity >= MIN_INTENSITY * bright and own < OWN_WIDTH * 2.5 * dispersion
                and not np.any(data[near, 1] > NEIGHBOR * intensity)):
            out.append(lam)
    return np.unique(out)


def line_fwhm(wave, total, err, lam):
    """Return the FWHM (pixels) of the Gaussian fit of one line of one spectrum, or NaN."""
    if not (wave[HALF + 2] < lam < wave[-HALF - 3]):
        return np.nan
    c = int(np.argmin(np.abs(wave - lam)))
    seg = total[c - 2:c + 3]
    if not np.isfinite(seg).all():
        return np.nan
    c = c - 2 + int(np.argmax(seg))
    lo, hi = c - HALF, c + HALF + 1
    if lo < 0 or hi > len(wave) or not np.isfinite(total[lo:hi]).all() or not np.all(err[lo:hi] > 0):
        return np.nan
    y = np.arange(lo, hi, dtype=float)
    _, sigma, _, _, mu_err, ok = _fit_gauss(y, total[lo:hi].astype(float), 1.0 / err[lo:hi].astype(float) ** 2,
                                            float(c), 1.2)
    return 2.3548 * sigma if ok and mu_err < MAX_ERR else np.nan


def calibration(path):
    """Return the values of one calibration file: slit positions, FWHM (pixels), dispersion, center and widths."""
    with fits.open(path) as h:
        table = h["FIBERS"].data
        wave = np.array(h["WAVE"].data, float)
        meta = json.loads(h[0].header.get("META", "{}"))
        fwhm = np.array(table["LSF_FWHM_PIX"], float) if "LSF_FWHM_PIX" in table.names else None
        fps = np.array(table["FPS"])
    mid = wave.shape[1] // 2
    with np.errstate(invalid="ignore"):
        dispersion = np.abs(np.nanmedian(np.diff(wave[:, mid - 100:mid + 100], axis=1), axis=1))
        center = np.nanmedian(wave[:, mid])
    return dict(fps=fps, fwhm=fwhm, dispersion=dispersion, center=float(center),
                range=(float(np.nanmin(wave)), float(np.nanmax(wave))), widths=meta.get("boot", {}).get("widths", {}))


def sky_widths(paths, lines):
    """Return ``{slit position: median FWHM in pixels}`` of the lines in the sky fibers of the products ``paths``."""
    found = {}
    for path in paths:
        with fits.open(path) as h:
            table = h["ORDERS"].data
            kind = np.char.strip(np.asarray(table["TYPE"]).astype(str))
            wave, flux, sky, err = (np.asarray(h[name].data, float) for name in ("WAVE", "FLUX", "SKY", "ERR"))
            for k in np.nonzero(kind == "SKY")[0]:
                if not np.isfinite(wave[k]).all():
                    continue
                values = [line_fwhm(wave[k], flux[k] + sky[k], err[k], lam) for lam in lines]
                found.setdefault(int(table["ORDER"][k]), []).extend(v for v in values if np.isfinite(v))
    return {p: float(np.median(v)) for p, v in found.items() if len(v) >= 3}


def arm_report(directory, arm):
    """Return the values of one arm of one night (a dict), or None without the calibration column."""
    cal = calibration(Path(directory) / "calib" / f"calib_{arm}.fits")
    if cal["fwhm"] is None:
        return None
    ok = np.isfinite(cal["fwhm"]) & np.isfinite(cal["dispersion"]) & (cal["fps"] > 0)
    power = cal["center"] / (cal["fwhm"][ok] * cal["dispersion"][ok])
    lo, med, hi = np.percentile(power, [16, 50, 84])
    out = dict(fibers=int(ok.sum()), fwhm_px=round(float(np.median(cal["fwhm"][ok])), 3),
               fwhm_A=round(float(np.median(cal["fwhm"][ok] * cal["dispersion"][ok])), 4),
               resolving_power=dict(median=round(float(med)), p16=round(float(lo)), p84=round(float(hi))),
               **{k: round(float(v), 3) for k, v in cal["widths"].items()})
    lines = isolated_lines(cal["range"], float(np.median(cal["dispersion"][ok])))
    paths = sorted(p for p in Path(directory).glob(f"{arm}_*_fibers.fits") if "_stack_" not in p.name)
    sky = sky_widths(paths, lines) if len(lines) else {}
    index = {int(p): i for i, p in enumerate(cal["fps"])}
    both = np.array([(cal["fwhm"][index[p]], v) for p, v in sky.items() if p in index and ok[index[p]]])
    out.update(sky_lines=[round(float(x), 2) for x in lines], sky_fibers=int(len(both)))
    if len(both) >= 20:
        ratio = both[:, 1] / both[:, 0]
        out.update(sky_fwhm_px=round(float(np.median(both[:, 1])), 3), ratio=round(float(np.median(ratio)), 3),
                   ratio_scatter=round(float(1.4826 * np.median(np.abs(ratio - np.median(ratio)))), 3),
                   correlation=round(float(np.corrcoef(both[:, 0], both[:, 1])[0, 1]), 2))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directories", nargs="+")
    parser.add_argument("--arms", nargs="*")
    parser.add_argument("--out")
    a = parser.parse_args()
    report = {}
    header = ["Night", "Arm", "Fibers", "FWHM (px)", "FWHM (A)", "R median (16%, 84%)", "Arc lines (px)",
              "Etalon lines (px)", "Sky lines", "Sky fibers", "Sky FWHM (px)", "Sky / calibration (scatter)",
              "Correlation"]
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for d in a.directories:
        arms = a.arms or sorted(p.name[len("calib_"):-len(".fits")] for p in (Path(d) / "calib").glob("calib_*.fits"))
        for arm in arms:
            r = arm_report(d, arm)
            if r is None:
                continue
            report.setdefault(Path(d).name, {})[arm] = r
            p = r["resolving_power"]
            sky = (f"{r['sky_fwhm_px']:.3f} | {r['ratio']:.3f} ({r['ratio_scatter']:.3f}) | {r['correlation']:+.2f}"
                   if "ratio" in r else "- | - | -")
            print(f"| {Path(d).name} | {arm} | {r['fibers']} | {r['fwhm_px']:.3f} | {r['fwhm_A']:.3f} | "
                  f"{p['median']} ({p['p16']}, {p['p84']}) | {r.get('arc_fwhm_px', np.nan):.3f} | "
                  f"{r.get('etalon_fwhm_px', np.nan):.3f} | {len(r['sky_lines'])} | {r['sky_fibers']} | {sky} |",
                  flush=True)
    if a.out:
        Path(a.out).write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
