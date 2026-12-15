"""Independent photometry: which part of the flux residual against Gaia XP belongs to the XP spectrum?

Usage::

    python validation/check_photometry.py fetch STARS.csv [STARS.csv ...] --out DIR
    python validation/check_photometry.py test RESIDUALS.npz [RESIDUALS.npz ...] --gaia GAIA_DIR [GAIA_DIR ...]
        --photometry DIR --out photometry.json

``STARS.csv`` and ``RESIDUALS.npz`` are the star table and the residual
curves of ``specforge flux-calibrate --residuals``. ``fetch`` reads the
SkyMapper DR4 magnitudes g, r and i of the stars around each field center
from the public archive of SkyMapper (one file per field in ``DIR``; a file
that is there is not read again) and the transmission curves of the three
bands from the SVO filter service. ``test`` needs GaiaXPy and the continuous
XP tables of ``specforge gaia-reference --xp`` (``GAIA_DIR``).

The flux test compares a calibrated spectrum with the XP spectrum of its
star. Two observations of a star share the XP spectrum, so a repeat test
cannot say whose error the residual is. Photometry of a third instrument
can. For each star and each pair of bands:

* ``D`` is the synthetic color of the calibrated spectrum minus the
  synthetic color of the XP spectrum (from the mean residual curve of the
  star);
* ``E`` is the SkyMapper color minus the synthetic color of the XP spectrum,
  after a zero point and a color term (the synthetic pass bands are not
  exactly those of the camera).

The errors of the three instruments are independent. Then the covariance of
``E`` and ``D`` is the variance of the XP error, and the slope of ``E``
against ``D`` is the part of the variance of ``D`` that belongs to the XP
spectrum (``xp_share``). The rest belongs to the calibrated spectrum.

The output has, for the groups of ``GROUPS`` (Gaia G and the distance from
the field center) and each pair of bands: the number of stars, the robust
scatter of ``D`` and of ``E`` in magnitudes, their correlation and
``xp_share`` with its bootstrap error.

**Synthetic photometry in the Gaia bands.** ``test`` also gives the
relative flux calibration of each observation (one star in one exposure)
as a color: the synthetic BP - RP of the calibrated spectrum minus the
synthetic BP - RP of the XP spectrum of the star (``gaia_bands``). The two
pass bands are those of Gaia DR3, cut to the range of the flux test (4000
to 9000 A), so the two colors use the same wavelengths. A gray loss
of light in the fiber does not change this value. For each group: the
number of observations, the robust scatter and the rms of the color
difference (mag; values beyond 5 robust sigma are not in the rms and are
counted), the part within 0.05 mag, and the median noise of one value from
the errors of the two spectra. ``gaia_bands_by_spectrograph`` has the same
for each spectrograph.
"""

import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

from specforge.ops.fluxcal import SAMPLING, TEST_RANGE, robust_sigma

TAP = "https://api.skymapper.nci.org.au/public/tap/sync"
FILTERS = "http://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=SkyMapper/SkyMapper.{band}"
GAIA_FILTERS = "http://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=GAIA/GAIA3.G{band}"
BANDS = ("g", "r", "i")
GAIA_BANDS = ("bp", "rp")
LIMIT_MAG = 0.05  # the target of the relative flux calibration, as a color
PAIRS = (("g", "r"), ("r", "i"), ("g", "i"))
COLUMNS = ("raj2000", "dej2000", "g_psf", "e_g_psf", "r_psf", "e_r_psf", "i_psf", "e_i_psf")
CELL_RADIUS = 1.9  # degrees: the field of 4MOST and the distance between merged centers
MATCH_ARCSEC = 1.5
MAX_COLOR_ERROR = 0.03  # mag, of a SkyMapper color
MIN_COVERAGE = 0.9  # part of a pass band with a residual value
GAIA_MIN_COVERAGE = 0.6  # the same for the wide Gaia bands: the samples in the atmospheric bands have no value
MIN_STARS = 30
GROUPS = (("G < 15.5", 0.0, 15.5, 0.0, 9.0), ("G 15.5 to 16.5", 15.5, 16.5, 0.0, 9.0),
          ("G < 15.5, inside 1.0 degree", 0.0, 15.5, 0.0, 1.0), ("G < 15.5, beyond 1.0 degree", 0.0, 15.5, 1.0, 9.0))


def field_cells(tables):
    """Return the field centers ``(ra, dec)`` of the star tables, one for the centers within 0.5 degree."""
    centers = set()
    for path in tables:
        with open(path, newline="") as handle:
            centers |= {(round(float(r["field_ra"]), 1), round(float(r["field_dec"]), 1))
                        for r in csv.DictReader(handle)}
    cells = []
    for ra, dec in sorted(centers):
        if not any(abs(dec - d) < 0.5 and abs(ra - a) * np.cos(np.radians(dec)) < 0.5 for a, d in cells):
            cells.append((ra, dec))
    return cells


def fetch(cells, out, tries=4):
    """Write the photometry around each center and the pass bands to ``out``; return the number of new files."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    new = 0
    for band, address in [(b, FILTERS) for b in BANDS] + [(b, GAIA_FILTERS) for b in GAIA_BANDS]:
        path = out / f"filter_{band}.dat"
        if not path.exists():
            path.write_bytes(urllib.request.urlopen(address.format(band=band), timeout=120).read())
            new += 1
    for ra, dec in cells:
        path = out / f"cell_{ra:.1f}_{dec:+.1f}.csv"
        if path.exists():
            continue
        query = (f"SELECT {', '.join(COLUMNS)} FROM dr4.master WHERE 1=CONTAINS(POINT('ICRS', raj2000, dej2000), "
                 f"CIRCLE('ICRS', {ra:.4f}, {dec:.4f}, {CELL_RADIUS})) AND r_psf < 17.0 AND flags = 0")
        url = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
        for attempt in range(tries):
            try:
                text = urllib.request.urlopen(url, timeout=600).read().decode()
            except OSError as error:
                text = str(error)
            if text.startswith(COLUMNS[0]):
                part = path.with_suffix(".part")
                part.write_text(text)
                part.replace(path)
                new += 1
                break
            time.sleep(10)
        else:
            raise RuntimeError(f"No photometry for the field at {ra:.1f} {dec:+.1f}: {text[:100]}")
    return new


def read_photometry(directory):
    """Return the rows ``COLUMNS`` of all fields of ``directory``, in the order of the declination."""
    rows = []
    for path in sorted(Path(directory).glob("cell_*.csv")):
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                try:
                    rows.append([float(r[k]) if r[k] else np.nan for k in COLUMNS])
                except ValueError:
                    continue
    table = np.array(rows, float).reshape(-1, len(COLUMNS))
    return table[np.argsort(table[:, 1])]


def pass_bands(directory, names=BANDS, cut=None):
    """Return ``{band: transmission on SAMPLING}`` from the files ``filter_<band>.dat`` of ``directory``.

    ``cut`` is a wavelength range: the transmission is 0 outside it.
    """
    bands = {}
    for band in names:
        wave, value = np.loadtxt(Path(directory) / f"filter_{band}.dat", unpack=True)
        bands[band] = np.interp(SAMPLING, wave, value, left=0.0, right=0.0)
        if cut is not None:
            bands[band][(SAMPLING < cut[0]) | (SAMPLING > cut[1])] = 0.0
    return bands


def star_curves(files):
    """Return ``{source: dict}`` with the mean residual curve on ``SAMPLING`` and the values of each star."""
    parts = [np.load(p, allow_pickle=False) for p in files]

    def column(key):
        return np.concatenate([p[key] for p in parts]).astype(float)

    residual, variance, wave = column("residual"), column("variance"), parts[0]["wave"].astype(float)
    source = np.concatenate([p["source_id"] for p in parts]).astype(np.int64)
    g, ra, dec, field_ra, field_dec = (column(k) for k in ("g", "ra", "dec", "field_ra", "field_dec"))
    color = column("bp_rp")
    radius = np.hypot(((ra - field_ra + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec)), dec - field_dec)
    index = np.round((wave - SAMPLING[0]) / (SAMPLING[1] - SAMPLING[0])).astype(int)
    stars = {}
    for s in np.unique(source):
        m = source == s
        good = np.isfinite(residual[m]) & (variance[m] > 0)
        weight = np.where(good, 1.0 / np.where(good, variance[m], 1.0), 0.0)
        top, bottom = np.zeros(len(SAMPLING)), np.zeros(len(SAMPLING))
        np.add.at(top, index, np.sum(weight * np.nan_to_num(residual[m]), axis=0))
        np.add.at(bottom, index, np.sum(weight, axis=0))
        with np.errstate(invalid="ignore", divide="ignore"):
            curve = np.where(bottom > 0, top / bottom, np.nan)
        stars[int(s)] = dict(curve=curve, g=float(np.median(g[m])), color=float(np.median(color[m])),
                             ra=float(np.median(ra[m])), dec=float(np.median(dec[m])),
                             radius=float(np.median(radius[m])))
    return stars


def synthetic(reference, curve, band, min_coverage=MIN_COVERAGE):
    """Return ``(magnitude of the reference, magnitude of the spectrum minus that of the reference)``.

    ``reference`` is a flux per wavelength on ``SAMPLING``, ``curve`` the
    logarithm of the calibrated spectrum over the reference, and ``band`` a
    transmission; the magnitudes count photons and have no zero point. The
    difference uses the samples with a residual value and is NaN when they
    cover less than ``min_coverage`` of the band.
    """
    weight = band * SAMPLING
    inside = band > 0
    if not np.all(reference[inside] > 0):
        return np.nan, np.nan
    magnitude = -2.5 * np.log10(np.sum(weight * reference) / np.sum(weight / SAMPLING**2))
    ok = np.isfinite(curve) & inside
    if np.sum(weight[ok]) < min_coverage * np.sum(weight):
        return magnitude, np.nan
    light = weight[ok] * reference[ok]
    return magnitude, -2.5 * np.log10(np.sum(light * np.exp(curve[ok])) / np.sum(light))


def match(ra, dec, table):
    """Return the row of ``table`` (``read_photometry``) within ``MATCH_ARCSEC`` of a position, or None."""
    lo, hi = np.searchsorted(table[:, 1], [dec - MATCH_ARCSEC / 3600.0, dec + MATCH_ARCSEC / 3600.0])
    if hi <= lo:
        return None
    near = table[lo:hi]
    sep = np.hypot((near[:, 0] - ra) * np.cos(np.radians(dec)), near[:, 1] - dec) * 3600.0
    return near[int(np.argmin(sep))] if sep.min() <= MATCH_ARCSEC else None


def detrend(values, color, keep):
    """Remove a zero point and a color term of second order from ``values`` (fit to the rows ``keep``)."""
    ok = keep & np.isfinite(values) & np.isfinite(color)
    if ok.sum() < 10:
        return np.full(len(values), np.nan)
    for _ in range(4):
        coef = np.polyfit(color[ok], values[ok], 2)
        rest = values - np.polyval(coef, color)
        ok = keep & np.isfinite(rest) & (np.abs(rest - np.median(rest[ok])) < 4 * robust_sigma(rest[ok]))
    return rest


def variance_share(d, e, boots=300, seed=1):
    """Return the scatter of ``d`` and ``e``, their correlation, and the slope of ``e`` against ``d`` with its error.

    The slope is the part of the variance of ``d`` that the two differences
    share. Values beyond 5 robust sigma do not enter.
    """
    d, e = np.asarray(d, float), np.asarray(e, float)
    ok = np.isfinite(d) & np.isfinite(e)
    if ok.sum() >= MIN_STARS:
        ok &= np.all([np.abs(x - np.median(x[ok])) < 5 * robust_sigma(x[ok]) for x in (d, e)], axis=0)
    if ok.sum() < MIN_STARS:
        return dict(n=int(ok.sum()))
    d, e = d[ok], e[ok]

    def slope(rows):
        cov = np.cov(d[rows], e[rows])
        return cov[0, 1] / cov[0, 0]

    rng = np.random.default_rng(seed)
    errors = np.std([slope(rng.integers(0, len(d), len(d))) for _ in range(boots)])
    return dict(n=len(d), scatter_spectrum=round(robust_sigma(d), 4), scatter_photometry=round(robust_sigma(e), 4),
                correlation=round(float(np.corrcoef(d, e)[0, 1]), 3), xp_share=round(float(slope(slice(None))), 3),
                xp_share_error=round(float(errors), 3))


def table(stars, references, bands, photometry):
    """Return one dict per star with a reference and photometry.

    A dict has ``g``, ``color``, ``radius`` and, for each band, the
    magnitude of the reference ``xp_<band>``, the difference ``d_<band>`` of
    ``synthetic``, and the measured magnitude ``m_<band>`` with its error
    ``e_<band>``.
    """
    rows = []
    for source, star in stars.items():
        near = match(star["ra"], star["dec"], photometry) if source in references else None
        if near is None:
            continue
        row = {k: star[k] for k in ("g", "color", "radius")}
        for j, band in enumerate(BANDS):
            reference = np.asarray(references[source][0], float)
            row[f"xp_{band}"], row[f"d_{band}"] = synthetic(reference, star["curve"], bands[band])
            row[f"m_{band}"], row[f"e_{band}"] = near[2 + 2 * j], near[3 + 2 * j]
        rows.append(row)
    return rows


def observation_colors(files, references, bands):
    """Return ``(rows, spectrographs)``: one row per observation and the name of its spectrograph.

    A row has Gaia G, the field radius, the color difference and its noise
    (mag).

    An observation is one star in one exposure of one spectrograph. Its
    residual curve on ``SAMPLING`` is the mean of the samples of its arms
    with inverse-variance weights. The color difference is the synthetic
    BP - RP of the calibrated spectrum minus that of the reference
    (:func:`synthetic` in the two bands of ``bands``). The noise comes from
    the variances of the samples as independent values. An observation
    without a reference, or with less than ``GAIA_MIN_COVERAGE`` of a band,
    is not in the result.
    """
    rows, names = [], []
    for path in files:
        z = np.load(path, allow_pickle=False)
        spectrograph = z["spectrograph"].astype(str) if "spectrograph" in z.files else np.full(len(z["g"]), "")
        wave = z["wave"].astype(float)
        index = np.round((wave - SAMPLING[0]) / (SAMPLING[1] - SAMPLING[0])).astype(int)
        residual, variance = z["residual"].astype(float), z["variance"].astype(float)
        source, g = z["source_id"].astype(np.int64), z["g"].astype(float)
        ra, dec, field_ra, field_dec = (z[k].astype(float) for k in ("ra", "dec", "field_ra", "field_dec"))
        radius = np.hypot(((ra - field_ra + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec)), dec - field_dec)
        for k in range(len(source)):
            if int(source[k]) not in references:
                continue
            good = np.isfinite(residual[k]) & (variance[k] > 0)
            weight = np.where(good, 1.0 / np.where(good, variance[k], 1.0), 0.0)
            top, bottom = np.zeros(len(SAMPLING)), np.zeros(len(SAMPLING))
            np.add.at(top, index, weight * np.nan_to_num(residual[k]))
            np.add.at(bottom, index, weight)
            with np.errstate(invalid="ignore", divide="ignore"):
                curve, var = np.where(bottom > 0, top / bottom, np.nan), np.where(bottom > 0, 1.0 / bottom, np.nan)
            reference = np.asarray(references[int(source[k])][0], float)
            d, noise2 = [], 0.0
            for band in GAIA_BANDS:
                d.append(synthetic(reference, curve, bands[band], GAIA_MIN_COVERAGE)[1])
                light = bands[band] * SAMPLING * reference * np.isfinite(curve)
                if light.sum() > 0:
                    share = light / light.sum()
                    noise2 += (2.5 / np.log(10)) ** 2 * float(np.nansum(share**2 * np.nan_to_num(var)))
            if np.isfinite(d[0]) and np.isfinite(d[1]):
                rows.append((g[k], radius[k], d[0] - d[1], np.sqrt(noise2)))
                names.append(str(spectrograph[k]))
    return np.array(rows, float).reshape(-1, 4), np.array(names)


def color_summary(rows):
    """Return ``{group: dict}`` for the rows of :func:`observation_colors`, in the groups of ``GROUPS``.

    The zero point of a group is its median (the sensitivity of an exposure
    is fitted to its stars, so the median has no meaning).
    """
    out = {}
    for label, g_lo, g_hi, r_lo, r_hi in GROUPS:
        m = (rows[:, 0] >= g_lo) & (rows[:, 0] < g_hi) & (rows[:, 1] >= r_lo) & (rows[:, 1] < r_hi)
        d = rows[m, 2] - (np.median(rows[m, 2]) if m.any() else 0.0)
        if len(d) < MIN_STARS:
            out[label] = dict(n=int(len(d)))
            continue
        sigma = robust_sigma(d)
        inside = np.abs(d) < 5 * sigma
        out[label] = dict(n=int(len(d)), robust_sigma=round(sigma, 4), rms=round(float(np.std(d[inside])), 4),
                          beyond_5_sigma=int((~inside).sum()),
                          within_limit=round(float(np.mean(np.abs(d) < LIMIT_MAG)), 4),
                          noise=round(float(np.median(rows[m, 3])), 4))
    return out


def merge_references(tables):
    """Return one ``{source: reference}`` from the tables of several Gaia directories.

    Two nights can have the same star: the first table with a source gives
    its reference.
    """
    merged = {}
    for one in tables:
        for source, value in one.items():
            merged.setdefault(source, value)
    return merged


def summarize(rows):
    """Return ``{group: {pair: variance_share}}`` for the rows of ``table``."""
    col = {k: np.array([r[k] for r in rows], float) for k in rows[0]} if rows else {}
    out = {}
    for label, g_lo, g_hi, r_lo, r_hi in GROUPS if rows else ():
        group = (col["g"] >= g_lo) & (col["g"] < g_hi) & (col["radius"] >= r_lo) & (col["radius"] < r_hi)
        out[label] = dict(stars=int(group.sum()))
        for a, b in PAIRS:
            d = col[f"d_{a}"] - col[f"d_{b}"]
            e = (col[f"m_{a}"] - col[f"m_{b}"]) - (col[f"xp_{a}"] - col[f"xp_{b}"])
            keep = group & np.isfinite(d) & np.isfinite(e) & (np.hypot(col[f"e_{a}"], col[f"e_{b}"]) < MAX_COLOR_ERROR)
            enough = keep.sum() >= MIN_STARS
            out[label][f"{a}-{b}"] = (variance_share(np.where(keep, d, np.nan), detrend(e, col["color"], keep))
                                      if enough else dict(n=int(keep.sum())))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("fetch")
    p.add_argument("stars", nargs="+")
    p.add_argument("--out", required=True)
    p = sub.add_parser("test")
    p.add_argument("residuals", nargs="+")
    p.add_argument("--gaia", nargs="+", required=True)
    p.add_argument("--photometry", required=True)
    p.add_argument("--out", required=True)
    args = parser.parse_args()
    if args.command == "fetch":
        cells = field_cells(args.stars)
        print(f"{len(cells)} field centers; {fetch(cells, args.out)} new files in {args.out}")
        return
    from specforge.ops.gaiaxp import load_references, xp_files

    stars = star_curves(args.residuals)
    references = merge_references([load_references(xp_files(d), SAMPLING, source_ids=set(stars)) for d in args.gaia])
    rows = table(stars, references, pass_bands(args.photometry), read_photometry(args.photometry))
    colors, names = observation_colors(args.residuals, references,
                                       pass_bands(args.photometry, GAIA_BANDS, TEST_RANGE))
    result = dict(stars=len(stars), matched=len(rows), groups=summarize(rows), observations=len(colors),
                  gaia_bands=color_summary(colors),
                  gaia_bands_by_spectrograph={name: color_summary(colors[names == name])
                                              for name in sorted(set(names.tolist())) if name})
    Path(args.out).write_text(json.dumps(result, indent=1) + "\n")
    print(f"{len(colors)} observations with an XP spectrum: synthetic BP - RP of the spectrum minus that of XP")
    for label, v in result["gaia_bands"].items():
        if "rms" in v:
            print(f"{label}: {v['n']} observations; robust scatter {v['robust_sigma']:.4f} mag; rms {v['rms']:.4f} mag "
                  f"({v['beyond_5_sigma']} beyond 5 sigma); within {LIMIT_MAG} mag: {100 * v['within_limit']:.1f}%; "
                  f"noise {v['noise']:.4f} mag")
    print(f"{len(stars)} stars, {len(rows)} with an XP spectrum and SkyMapper photometry")
    for label, entry in result["groups"].items():
        for a, b in PAIRS:
            v = entry[f"{a}-{b}"]
            if "xp_share" in v:
                print(f"{label}: {a}-{b}: {v['n']} stars; spectrum minus XP {v['scatter_spectrum']:.4f} mag; "
                      f"photometry minus XP {v['scatter_photometry']:.4f} mag; XP part of the variance "
                      f"{v['xp_share']:+.2f} +- {v['xp_share_error']:.2f}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
