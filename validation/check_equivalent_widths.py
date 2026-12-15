"""Equivalent widths of stellar lines: two exposures of one star, and the same stars in GALAH DR4.

Usage::

    python validation/check_equivalent_widths.py repeat REDUCED_DIR [REDUCED_DIR ...]
        --velocities RV.csv [RV.csv ...] --out OUT.json [--min-snr 10] [--arms ARM ...]
    python validation/check_equivalent_widths.py galah REDUCED_DIR [REDUCED_DIR ...]
        --velocities RV.csv [RV.csv ...] --gaia TARGETS_GAIA.csv --cache DIR --out OUT.json [--min-snr 10]

``REDUCED_DIR`` holds the fiber products of one night (its name is the
night). ``RV.csv`` is a table of ``validation/measure_velocities.py
measure``: the velocity of a star is the median of its values there (all
arms and exposures), and it moves the windows of the lines to the spectrum.
A star without a velocity is not measured.

**Equivalent width.** A line has a window and two side bands (rest frame,
vacuum). The continuum is the straight line through the two side bands: the
point of a band is the mean wavelength and the mean of the counts of its
valid pixels. The equivalent width is the sum of ``1 - counts / continuum``
times the pixel width over the window, with the fraction of each pixel at
the window edges, divided by ``1 + v / c``. The error comes from the errors
of the pixels of the product, in the window and in the two side bands, as
independent values. A line with a masked pixel in its window is not
measured, and a side band needs ``MIN_BAND`` valid pixels and ``MIN_VALID``
of its pixels. The side bands are not free of lines: the value is the
equivalent width against this local level, which is the same in every
measurement of the line. The level is a mean and not a median: the error of
a median of pixels with lines is not the error of a median of noise (with
the median, the differences of two exposures were 1.5 to 1.8 times their
errors for the wide features of the blue arm, where the bands are full of
lines).

**Lines.** ``FEATURES`` are wide features: the windows of the Lick indices
(Trager et al. 1998; Worthey & Ottaviani 1997), H alpha (Cohen et al. 1998)
and the Ca II triplet (Armandroff & Zinn 1988). ``NARROW`` are single lines
for the high-resolution spectrograph; the lines of ``GALAH_LINES`` are in
the wavelength ranges that HERMES shares with it. The definitions are in
air, as in the literature; the tool converts them. ``ARM_LINES`` gives the
lines of each arm. The counts of a product are not flux calibrated: they
have the response of the arm. A straight line through the side bands
removes its slope, not the curve where a dichroic cuts the light. A wide
feature in that range of an arm is thus not in the list (Fe5270 and Fe5335
at the red end of the low-resolution blue arms and at the blue end of the
green arms: their median values were not the same in the two low-resolution
spectrographs).

**repeat.** Two exposures of one star in one night and arm (neighbors in
time) give the difference of the two equivalent widths. A line of a star is
not constant in every star, and the noise is the only error that the test
needs: the output has, for each arm and line, the number of pairs, the
robust sigma of the differences over their errors with its statistical
error (1 for a correct error), the scatter of one measurement (the robust
sigma of the differences divided by the square root of 2), the median
equivalent width and the median error of one measurement, and the same in
bins of the S/N and for the pairs in two different fibers (``other_fiber``:
a star in two fields). An error that both exposures share does not show;
the pairs in two fibers share less (not the fiber, its flat and its
neighbors on the detector).

**galah.** The stars of the high-resolution spectrograph that GALAH DR4
(Buder et al. 2025) also has, by the Gaia DR3 source of ``TARGETS_GAIA.csv``
(``specforge gaia-reference``). The catalog comes from the TAP
service of Data Central and the normalized spectra from its Simple Spectral
Access service; both go to ``--cache`` (``galah_match.csv``, ``spectra/``)
and are read from there when present, so a second run needs no network. The
GALAH spectra are in air and in the barycentric frame; the tool converts
them to vacuum and uses the GALAH velocity of the star for its windows. A
Gaussian lowers their resolving power (``GALAH_RESOLUTION``) to the nominal
value of the arm, so a line and its neighbors have the same parts in the
windows of both spectra. The service gives no errors: the error of a pixel
is the square root of its normalized flux divided by the S/N per pixel of
the catalog. The same function measures both spectra. The values of the
exposures of a star are combined with inverse-variance weights. Output for
each line: the number of stars, the median difference with its error, the
median ratio, the robust sigma of the differences and of the differences
over their errors.

Limits. The resolving powers are nominal values. The atmospheric lines are
not removed here, and GALAH removes them. The GALAH errors are an estimate.
A star whose lines change (a binary, an active star) adds to the scatter.
A wide feature with side bands on one side is not a test: with the windows
of ``Halpha`` (the blue band 37 A from the line, the red band next to it)
the value was 5.6% above GALAH, and 0.3% with the bands of ``Halpha_S`` on
both sides. The counts have the response of the arm, and the GALAH spectra
are normalized.
"""

import argparse
import csv
import json
import math
import re
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

from specforge.core.spectrum import EchelleSpectrum, pixel_width
from specforge.core.wavecal import C_KMS, air_to_vac
from specforge.instruments import get_instrument

PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
MIN_BAND = 5  # valid pixels of a side band
MIN_VALID = 0.5  # fraction of valid pixels of a side band
MEDIAN_ERROR = 1.2533  # error of a median over the error of a mean (Gaussian values)
SNR_BINS = ((10.0, 20.0), (20.0, 40.0), (40.0, np.inf))

# Windows in air (Angstrom): the line, the blue band, the red band.
FEATURES = {
    "Hdelta_A": (4083.500, 4122.250, 4041.600, 4079.750, 4128.500, 4161.000),
    "Ca4227": (4222.250, 4234.750, 4211.000, 4219.750, 4241.000, 4251.000),
    "G4300": (4281.375, 4316.375, 4266.375, 4282.625, 4318.875, 4335.125),
    "Hgamma_A": (4319.750, 4363.500, 4283.500, 4319.750, 4367.250, 4419.750),
    "Hbeta": (4847.875, 4876.625, 4827.875, 4847.875, 4876.625, 4891.625),
    "Mgb": (5160.125, 5192.625, 5142.625, 5161.375, 5191.375, 5206.375),
    "Fe5270": (5245.650, 5285.650, 5233.150, 5248.150, 5285.650, 5318.150),
    "Fe5335": (5312.125, 5352.125, 5304.625, 5315.875, 5353.375, 5363.375),
    "NaD": (5876.875, 5909.375, 5860.625, 5875.625, 5922.125, 5948.125),
    "Halpha": (6554.000, 6575.000, 6515.000, 6540.000, 6575.000, 6585.000),
    "CaT8498": (8490.000, 8506.000, 8474.000, 8489.000, 8521.000, 8531.000),
    "CaT8542": (8532.000, 8552.000, 8521.000, 8531.000, 8555.000, 8595.000),
    "CaT8662": (8653.000, 8671.000, 8626.000, 8650.000, 8695.000, 8725.000),
}
# Single lines for the high-resolution spectrograph: the center in air, and the offsets from it of the window
# and of the two side bands (Angstrom). The side bands are the nearest ranges without a line in the median
# spectrum of 150 bright stars of 4500 to 6300 K (2026-11-26). Fe5662 has a second line at +0.4 A in its window.
# Halpha_S is H alpha with its wings and side bands at the same distance on both sides.
NARROW = {
    "Fe5662": (5662.516, (-0.65, 0.65, -2.70, -2.30, 0.70, 1.10)),
    "NaI5688": (5688.205, (-0.45, 0.50, -1.15, -0.50, 0.55, 1.00)),
    "MgI5711": (5711.088, (-0.40, 0.40, -1.00, -0.45, 1.95, 2.60)),
    "CaI6162": (6162.173, (-0.50, 0.55, -2.60, -1.90, 2.00, 2.80)),
    "Halpha_S": (6562.790, (-8.00, 8.00, -14.00, -9.00, 9.00, 14.00)),
    "NiI6643": (6643.629, (-0.40, 0.40, -1.30, -0.50, 0.50, 1.20)),
    "FeI6677": (6677.985, (-0.45, 0.45, -1.30, -0.55, 1.10, 1.90)),
    "CaI6717": (6717.681, (-0.45, 0.45, -1.20, -0.55, 0.55, 1.50)),
}
# Lines of the comparison with GALAH: the HERMES band of the service ("G": 5649 to 5873 A, "R": 6478 to 6737 A).
GALAH_LINES = {"Fe5662": "G", "NaI5688": "G", "MgI5711": "G",
               "Halpha_S": "R", "NiI6643": "R", "FeI6677": "R", "CaI6717": "R"}
# The lines of each arm: the low-resolution arms (keys of the arm color) and the high-resolution arms.
ARM_LINES = {
    "BLUE": ("Hdelta_A", "Ca4227", "G4300", "Hgamma_A", "Hbeta", "Mgb"),
    "GREEN": ("NaD", "Halpha"),
    "RED": ("CaT8498", "CaT8542", "CaT8662"),
    "HR_BLUE": ("Hdelta_A", "Ca4227", "G4300"),
    "HR_GREEN": ("Fe5270", "Fe5335", "Fe5662", "NaI5688", "MgI5711"),
    "HR_RED": ("CaI6162", "Halpha", "Halpha_S", "NiI6643", "FeI6677", "CaI6717"),
}
GALAH_ARM = {"G": "HR_GREEN", "R": "HR_RED"}
GALAH_SNR = {"G": "snr_px_ccd2", "R": "snr_px_ccd3"}
GALAH_RESOLUTION = 28000.0  # nominal resolving power of HERMES
GALAH_TAP = "https://datacentral.org.au/vo/tap/sync"
GALAH_SSA = "https://datacentral.org.au/vo/slink/links"
GALAH_COLUMNS = ("sobject_id", "gaiadr3_source_id", "ra", "dec", "flag_sp", "flag_red", "snr_px_ccd2", "snr_px_ccd3",
                 "teff", "logg", "fe_h", "vsini", "rv_comp_1", "phot_g_mean_mag")
FIELD_RADIUS = 1.4  # degrees: the half size of the catalog box around a field center
DOWNLOADS = 4  # spectra that are downloaded at the same time


def lines_vacuum(arm=None):
    """Return ``{name: windows}`` in vacuum for the arm ``arm`` (for example ``HR_RED``); None: all lines.

    ``windows`` is ``(line_lo, line_hi, blue_lo, blue_hi, red_lo, red_hi)``.
    """
    out = {name: tuple(float(x) for x in air_to_vac(np.array(w))) for name, w in FEATURES.items()}
    out.update({name: tuple(float(x) for x in air_to_vac(center + np.array(offsets)))
                for name, (center, offsets) in NARROW.items()})
    if arm is None:
        return out
    return {name: out[name] for name in ARM_LINES[arm if arm.startswith("HR_") else arm.split("_")[1]]}


def equivalent_width(wave, flux, err, windows, shift=1.0, width=None):
    """Return the equivalent width of a line and its error (Angstrom, rest frame); NaN if it has no value.

    ``wave``, ``flux`` and ``err`` are one spectrum (masked pixels NaN; the
    wavelengths increase). ``windows`` is ``(line_lo, line_hi, blue_lo,
    blue_hi, red_lo, red_hi)`` in the rest frame, and ``shift`` is ``1 + v /
    c`` of the star in the frame of the spectrum. ``width`` gives the pixel
    widths (default: from ``wave``). The module docstring has the method.
    """
    wave, flux, err = (np.asarray(a, float) for a in (wave, flux, err))
    d = pixel_width(wave) if width is None else np.asarray(width, float)
    known = np.isfinite(wave) & np.isfinite(d) & (d > 0)
    if known.sum() < 2 * MIN_BAND:
        return np.nan, np.nan
    w, d, f, e = wave[known], d[known], flux[known], err[known]
    lo, hi, blue_lo, blue_hi, red_lo, red_hi = (shift * x for x in windows)
    if not (w[0] - 0.5 * d[0] <= min(lo, blue_lo) and max(hi, red_hi) <= w[-1] + 0.5 * d[-1]):
        return np.nan, np.nan
    valid = np.isfinite(f) & np.isfinite(e) & (e > 0)
    points = []
    for a, b in ((blue_lo, blue_hi), (red_lo, red_hi)):
        i, j = np.searchsorted(w, [a, b])
        ok = valid[i:j]
        if ok.sum() < MIN_BAND or ok.sum() < MIN_VALID * (j - i):
            return np.nan, np.nan
        points.append((float(np.mean(w[i:j][ok])), float(np.mean(f[i:j][ok])),
                       float(np.sqrt(np.sum(e[i:j][ok] ** 2)) / ok.sum())))
    (wb, cb, eb), (wr, cr, er) = points
    i, j = np.searchsorted(w + 0.5 * d, lo), np.searchsorted(w - 0.5 * d, hi)
    if j - i < 2 or not valid[i:j].all():
        return np.nan, np.nan
    w, d, f, e = w[i:j], d[i:j], f[i:j], e[i:j]
    part = np.clip((np.minimum(hi, w + 0.5 * d) - np.maximum(lo, w - 0.5 * d)) / d, 0.0, 1.0) * d
    t = (w - wb) / (wr - wb)
    cont = cb + (cr - cb) * t
    if not np.all(cont > 0):
        return np.nan, np.nan
    value = np.sum(part * (1.0 - f / cont))
    slope = part * f / cont**2  # derivative of the sum with respect to the continuum at each pixel
    var = np.sum((part / cont) ** 2 * e**2) + (np.sum(slope * (1 - t)) * eb) ** 2 + (np.sum(slope * t) * er) ** 2
    return float(value / shift), float(np.sqrt(var) / shift)


def robust_sigma(x):
    """1.4826 times the median absolute deviation of the finite values; None for fewer than 5 values."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) >= 5 else None


def robust_sigma_error(x, nboot=400, seed=0):
    """Statistical error of :func:`robust_sigma` from a bootstrap of the values; None for fewer than 10 values."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 10:
        return None
    draws = np.random.default_rng(seed).choice(x, size=(nboot, len(x)))
    return float(np.std(1.4826 * np.median(np.abs(draws - np.median(draws, axis=1)[:, None]), axis=1)))


def star_velocities(rv_csvs, min_peak=0.3):
    """Return ``{name: velocity}`` (km/s, barycentric): the median of the values of each star in the tables."""
    values = {}
    for path in rv_csvs:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                if float(r["peak"]) > min_peak and math.isfinite(float(r["rv"])):
                    values.setdefault(r["name"].strip(), []).append(float(r["rv"]))
    return {name: float(np.median(v)) for name, v in values.items()}


def products(directories, arms=None):
    """Yield ``(night, arm, frame, path)`` of the single-exposure products of the directories."""
    for d in directories:
        for path in sorted(Path(d).glob("*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if m and "_stack_" not in path.name and not (arms and m["arm"] not in arms):
                yield Path(d).name, m["arm"], m["frame"], path


def measure_product(path, velocities, lines, min_snr, names=None):
    """Measure the lines in the target fibers of one product; return a list of rows (dicts).

    A row has ``name``, ``slit``, ``mjd``, ``snr`` (median per pixel),
    ``line``, ``ew`` and ``err`` (Angstrom). ``velocities`` maps a target
    name to its barycentric velocity. ``names`` limits the targets.
    """
    sp = EchelleSpectrum.read(path)
    t = sp.order_table
    good = np.asarray(t["type"]).astype(str) == "OBJECT"
    if "quality" in t:
        good &= np.asarray(t["quality"]) == 0
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        snr = np.nanmedian(sp.flux / sp.err, axis=1)
    bary = np.asarray(t["barycorr"], float)
    mjd = float(sp.header.get("MJD-MID", np.nan))
    rows = []
    for k in np.nonzero(good & (snr >= min_snr))[0]:
        name = str(t["name"][k]).strip()
        if name not in velocities or (names is not None and name not in names) or not np.isfinite(bary[k]):
            continue
        shift = (1.0 + velocities[name] / C_KMS) / (1.0 + bary[k] / C_KMS)
        width = pixel_width(sp.wave[k])
        for line, windows in lines.items():
            ew, err = equivalent_width(sp.wave[k], sp.flux[k], sp.err[k], windows, shift, width)
            if np.isfinite(ew) and np.isfinite(err) and err > 0:
                rows.append(dict(name=name, slit=int(sp.orders[k]), mjd=mjd, snr=float(snr[k]), line=line, ew=ew,
                                 err=err))
    return rows


def pair_statistics(pairs):
    """Statistics of pairs ``(snr, ew_1, err_1, ew_2, err_2, same_fiber)``: a dict.

    It has the same values for each bin of ``SNR_BINS`` (``by_snr``) and for
    the pairs in two different fibers (``other_fiber``).
    """
    p = np.asarray(pairs, float).reshape(-1, 6)

    def stats(sel):
        q = p[sel]
        diff = q[:, 1] - q[:, 3]
        z = diff / np.hypot(q[:, 2], q[:, 4])
        sigma, scatter = robust_sigma(z), robust_sigma(diff)
        return dict(pairs=int(len(q)), normalized_sigma=sigma, normalized_sigma_err=robust_sigma_error(z),
                    scatter=None if scatter is None else scatter / np.sqrt(2.0),
                    median_ew=float(np.median(q[:, [1, 3]])) if len(q) else None,
                    median_err=float(np.median(q[:, [2, 4]])) if len(q) else None)

    out = stats(np.ones(len(p), bool))
    out["by_snr"] = {f"{lo:g}-{hi:g}": stats((p[:, 0] >= lo) & (p[:, 0] < hi)) for lo, hi in SNR_BINS}
    out["other_fiber"] = stats(p[:, 5] == 0)
    return out


def repeat(directories, rv_csvs, out, min_snr=10.0, arms=None):
    """Measure the lines in all products and write the statistics of the pairs of exposures (JSON)."""
    velocities = star_velocities(rv_csvs)
    by_star = {}
    for night, arm, frame, path in products(directories, arms):
        rows = measure_product(path, velocities, lines_vacuum(arm), min_snr)
        for r in rows:
            by_star.setdefault((arm, r["line"], night, r["name"]), []).append(r)
        print(f"{path.name}: {len(rows)} equivalent widths", flush=True)
    pairs = {}
    for (arm, line, _, _), group in by_star.items():
        group.sort(key=lambda r: r["mjd"])
        for a, b in zip(group[:-1], group[1:]):
            pairs.setdefault((arm, line), []).append((min(a["snr"], b["snr"]), a["ew"], a["err"], b["ew"], b["err"],
                                                      a["slit"] == b["slit"]))
    report = {}
    for (arm, line), values in sorted(pairs.items()):
        report.setdefault(arm, {})[line] = pair_statistics(values)
    Path(out).write_text(json.dumps(report, indent=1))
    print(repeat_table(report))
    return report


def repeat_table(report):
    """The table of :func:`repeat` (Markdown): one row per arm and line, equivalent widths in mA."""
    def cell(value, scale=1.0, digits=2):
        return "-" if value is None else f"{scale * value:.{digits}f}"

    lines = ["| Arm | Line | Pairs | Normalized sigma | Scatter (mA) | Error (mA) | Median (mA) | "
             + " | ".join(f"S/N {lo:g} to {hi:g}" for lo, hi in SNR_BINS) + " | Other fiber |",
             "|---|---|---|---|---|---|---|---|" + "---|" * len(SNR_BINS)]
    for arm, entry in report.items():
        for line, s in entry.items():
            bins = [f"{cell(b['normalized_sigma'])} ({b['pairs']})" for b in list(s["by_snr"].values())
                    + [s["other_fiber"]]]
            lines.append(f"| {arm} | {line} | {s['pairs']} | {cell(s['normalized_sigma'])} ± "
                         f"{cell(s['normalized_sigma_err'])} | {cell(s['scatter'], 1e3, 0)} | "
                         f"{cell(s['median_err'], 1e3, 0)} | {cell(s['median_ew'], 1e3, 0)} | "
                         + " | ".join(bins) + " |")
    return "\n".join(lines)


def galah_match(fields, sources, path):
    """Return the GALAH DR4 rows (dicts) of the Gaia DR3 sources ``sources``; cached in ``path`` (CSV).

    ``fields`` holds ``(ra, dec)`` of the field centers (degrees). The
    service has no cone search: the query is a box of ``FIELD_RADIUS``
    around each center.
    """
    path = Path(path)
    if not path.exists():
        rows = {}
        for ra, dec in sorted(fields):
            half = FIELD_RADIUS / max(math.cos(math.radians(dec)), 0.05)
            lo, hi = ra - half, ra + half
            box = f"ra BETWEEN {lo:.4f} AND {hi:.4f}"
            if lo < 0 or hi > 360:
                box = f"(ra > {lo % 360:.4f} OR ra < {hi % 360:.4f})"
            query = (f"SELECT {', '.join(GALAH_COLUMNS)} FROM galah_dr4.mainstartable WHERE {box} AND "
                     f"dec BETWEEN {dec - FIELD_RADIUS:.4f} AND {dec + FIELD_RADIUS:.4f}")
            data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)).encode()
            with urllib.request.urlopen(GALAH_TAP, data=data, timeout=600) as r:
                found = list(csv.DictReader(r.read().decode().splitlines()))
            rows.update({r["sobject_id"]: r for r in found if r["gaiadr3_source_id"] in sources})
            print(f"GALAH field {ra:.2f} {dec:.2f}: {len(found)} stars", flush=True)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, GALAH_COLUMNS)
            writer.writeheader()
            writer.writerows(rows[k] for k in sorted(rows))
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def galah_spectrum(sobject_id, band, directory):
    """Return the path of the normalized GALAH DR4 spectrum of one star and band; None if the service has none.

    The file comes from the Simple Spectral Access service of Data Central
    (one HDU: the normalized flux on a linear wavelength scale) and is kept
    in ``directory``.
    """
    path = Path(directory) / f"{sobject_id}_{band}.fits"
    if not path.exists():
        query = urllib.parse.urlencode(dict(ID=sobject_id, DR="galah_dr4", IDX=0, FILT=band,
                                            DPSUBTYPE="normalised", RESPONSEFORMAT="fits"))
        try:
            with urllib.request.urlopen(f"{GALAH_SSA}?{query}", timeout=120) as r:
                data = r.read()
        except OSError as e:
            print(f"GALAH {sobject_id} {band}: {e}", flush=True)
            return None
        if not data.startswith(b"SIMPLE"):
            return None
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix(".part")
        part.write_bytes(data)
        part.rename(path)
    return path


def read_galah(path, snr):
    """Return ``(wave, flux, err)`` of a GALAH spectrum of the service: vacuum wavelengths, barycentric frame.

    The file has the normalized flux in air. ``snr`` is the S/N per pixel of
    the catalog: the error of a pixel is ``sqrt(flux) / snr``.
    """
    with fits.open(path) as hdus:
        header, flux = hdus[0].header, np.asarray(hdus[0].data, float)
    step = float(header.get("PC1_1", 1.0)) * float(header.get("CDELT1", 1.0))
    air = float(header["CRVAL1"]) + (np.arange(len(flux)) + 1.0 - float(header["CRPIX1"])) * step
    return air_to_vac(air), flux, np.sqrt(np.clip(flux, 0.05, None)) / snr


def lower_resolution(wave, flux, r_in, r_out):
    """Convolve ``flux`` with the Gaussian that lowers the resolving power from ``r_in`` to ``r_out``.

    The wavelength step of ``wave`` is constant. A resolving power ``r_out``
    above ``r_in`` gives the input.
    """
    if r_out >= r_in:
        return flux
    fwhm = float(np.median(wave)) * np.sqrt(1.0 / r_out**2 - 1.0 / r_in**2)
    return gaussian_filter1d(flux, fwhm / 2.3548 / float(np.median(np.diff(wave))), mode="nearest")


def weighted_mean(values, errors):
    """Inverse-variance mean of the values and its error."""
    w = 1.0 / np.asarray(errors, float) ** 2
    return float(np.sum(w * np.asarray(values, float)) / np.sum(w)), float(1.0 / np.sqrt(np.sum(w)))


def difference_statistics(rows):
    """Statistics of rows ``(ew, err, ew_reference, err_reference)``: the tool against the reference."""
    p = np.asarray(rows, float).reshape(-1, 4)
    if len(p) < 5:
        return dict(stars=int(len(p)))
    diff = p[:, 0] - p[:, 2]
    z = diff / np.hypot(p[:, 1], p[:, 3])
    scatter = robust_sigma(diff)
    strong = p[:, 2] > 5.0 * p[:, 3]  # the ratio needs a line that the reference detects
    return dict(stars=int(len(p)), median_ew=float(np.median(p[:, 0])), median_reference=float(np.median(p[:, 2])),
                median_difference=float(np.median(diff)),
                median_difference_err=float(MEDIAN_ERROR * scatter / np.sqrt(len(p))),
                median_ratio=float(np.median(p[strong, 0] / p[strong, 2])) if strong.sum() >= 5 else None,
                scatter=scatter, normalized_sigma=robust_sigma(z), normalized_sigma_err=robust_sigma_error(z),
                median_err=float(np.median(p[:, 1])), median_reference_err=float(np.median(p[:, 3])))


def galah(directories, rv_csvs, gaia, cache, out, min_snr=10.0, min_galah_snr=20.0):
    """Compare the equivalent widths of the stars in common with GALAH DR4 and write the statistics (JSON)."""
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    velocities = star_velocities(rv_csvs)
    with open(gaia, newline="") as handle:
        source = {r["name"].strip(): r["source_id"] for r in csv.DictReader(handle)
                  if r["source_id"] not in ("", "null")}
    fields, targets = set(), set()
    for path in rv_csvs:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                if r["arm"] in GALAH_ARM.values():
                    fields.add((round(float(r["field_ra"]), 2), round(float(r["field_dec"]), 2)))
                    targets.add(r["name"].strip())
    wanted = {source[n]: n for n in targets if n in source}
    match = galah_match(fields, set(wanted), cache / "galah_match.csv")
    star = {wanted[r["gaiadr3_source_id"]]: r for r in match if r["gaiadr3_source_id"] in wanted}
    print(f"{len(targets)} targets of the high-resolution arms, {len(wanted)} with a Gaia source, "
          f"{len(star)} in GALAH DR4", flush=True)
    lines = {name: w for name, w in lines_vacuum().items() if name in GALAH_LINES}
    arms = get_instrument("qmost").arms
    ours = {}
    for _, arm, _, path in products(directories, set(GALAH_ARM.values())):
        mine = {name: w for name, w in lines.items() if GALAH_ARM[GALAH_LINES[name]] == arm}
        rows = measure_product(path, velocities, mine, min_snr, names=star)
        for r in rows:
            ours.setdefault((r["name"], r["line"]), []).append(r)
        print(f"{path.name}: {len(rows)} equivalent widths", flush=True)
    spectra = []
    for name in sorted({n for n, _ in ours}):
        for band in sorted(set(GALAH_LINES.values())):
            snr = float(star[name][GALAH_SNR[band]] or "nan")
            mine = [line for line in lines if GALAH_LINES[line] == band and (name, line) in ours]
            if mine and snr >= min_galah_snr:
                spectra.append((name, band, snr, mine))
    with ThreadPoolExecutor(DOWNLOADS) as pool:
        paths = list(pool.map(lambda w: galah_spectrum(star[w[0]]["sobject_id"], w[1], cache / "spectra"), spectra))
    theirs, used = {}, set()
    for (name, band, snr, mine), path in zip(spectra, paths):
        row = star[name]
        if path is not None:
            wave, flux, err = read_galah(path, snr)
            flux = lower_resolution(wave, flux, GALAH_RESOLUTION, arms[GALAH_ARM[band]].resolution)
            rv = float(row["rv_comp_1"] or "nan")
            shift = 1.0 + (rv if np.isfinite(rv) else velocities[name]) / C_KMS
            for line in mine:
                ew, e = equivalent_width(wave, flux, err, lines[line], shift)
                if np.isfinite(ew) and np.isfinite(e) and e > 0:
                    theirs[(name, line)] = (ew, e)
                    used.add(name)
    report = dict(_stars=dict(targets=len(targets), gaia=len(wanted), galah=len(star), measured=len(used)))
    table = []
    for line in lines:
        rows = []
        for (name, ln), group in ours.items():
            if ln == line and (name, line) in theirs:
                ew, err = weighted_mean([r["ew"] for r in group], [r["err"] for r in group])
                rows.append((ew, err, *theirs[(name, line)]))
                table.append(dict(name=name, sobject_id=star[name]["sobject_id"], line=line, ew=ew, err=err,
                                  ew_galah=rows[-1][2], err_galah=rows[-1][3], exposures=len(group),
                                  snr=max(r["snr"] for r in group), teff=star[name]["teff"],
                                  flag_sp=star[name]["flag_sp"]))
        report[line] = difference_statistics(rows)
    Path(out).write_text(json.dumps(report, indent=1))
    with open(Path(out).with_suffix(".csv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, ("name", "sobject_id", "line", "ew", "err", "ew_galah", "err_galah",
                                         "exposures", "snr", "teff", "flag_sp"))
        writer.writeheader()
        writer.writerows(table)
    print(galah_table(report))
    return report


def galah_table(report):
    """The table of :func:`galah` (Markdown): one row per line, equivalent widths in mA."""
    def cell(value, scale=1.0, digits=2):
        return "-" if value is None else f"{scale * value:.{digits}f}"

    lines = ["| Line | Stars | Median, this package (mA) | Median, GALAH (mA) | Median difference (mA) | "
             "Median ratio | Scatter of the difference (mA) | Normalized sigma |", "|---|---|---|---|---|---|---|---|"]
    for line, s in report.items():
        if line.startswith("_") or s["stars"] < 5:
            continue
        lines.append(f"| {line} | {s['stars']} | {cell(s['median_ew'], 1e3, 0)} | "
                     f"{cell(s['median_reference'], 1e3, 0)} | {cell(s['median_difference'], 1e3, 1)} ± "
                     f"{cell(s['median_difference_err'], 1e3, 1)} | {cell(s['median_ratio'], 1.0, 3)} | "
                     f"{cell(s['scatter'], 1e3, 0)} | {cell(s['normalized_sigma'])} ± "
                     f"{cell(s['normalized_sigma_err'])} |")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    for name in ("repeat", "galah"):
        p = sub.add_parser(name)
        p.add_argument("directories", nargs="+")
        p.add_argument("--velocities", nargs="+", required=True, help="tables of measure_velocities.py measure")
        p.add_argument("--out", required=True)
        p.add_argument("--min-snr", type=float, default=10.0, help="median S/N per pixel of a spectrum")
    sub.choices["repeat"].add_argument("--arms", nargs="*", default=None)
    sub.choices["galah"].add_argument("--gaia", required=True, help="table of specforge gaia-reference")
    sub.choices["galah"].add_argument("--cache", required=True, help="directory of the GALAH catalog and spectra")
    sub.choices["galah"].add_argument("--min-galah-snr", type=float, default=20.0, help="S/N per pixel of GALAH")
    a = parser.parse_args()
    if a.cmd == "repeat":
        repeat(a.directories, a.velocities, a.out, a.min_snr, a.arms)
    else:
        galah(a.directories, a.velocities, a.gaia, a.cache, a.out, a.min_snr, a.min_galah_snr)


if __name__ == "__main__":
    main()
