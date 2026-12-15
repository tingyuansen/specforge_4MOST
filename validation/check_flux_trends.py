"""Trends of the flux calibration test against Gaia XP: exposures, arms, airmass, seeing, Moon and field position.

Usage::

    python validation/check_flux_trends.py STARS.csv [STARS.csv ...] --reduced DIR [DIR ...] --out flux_trends.json
        [--residuals RESIDUALS.npz ...] [--limit 15.5]

``STARS.csv`` is the star table ``fluxcal_stars.csv`` of
``specforge flux-calibrate``: one row per star and exposure with the rms of its residual
against its Gaia XP spectrum (``rms``), the difference between the two ends
of the range (``color``) and its gray value (``gray``). ``DIR`` is the
directory of the reduced products of a night (its name is the night): the
header of the green product of each exposure gives the airmass, the seeing
of the site monitor (the means of the start and end values) and the image
size of the guide star. The position of the Moon comes from the time of the
exposure.

The test uses the stars brighter than ``--limit`` (Gaia G) with a value in
the three arms: their XP spectra have small errors. For each spectrograph
the output has:

* ``exposures``: the median rms of each exposure with at least 5 such
  stars, the distribution of these medians, and the list of the exposures
  with their conditions;
* ``arms`` (with ``--residuals``, the residual curves of the same step):
  for each arm the rms of a star over the samples of the arm, the scatter
  over the stars of the mean of the arm (the steps between the arms) and
  the noise of the two spectra;
* ``moon``: the rms for the Moon below the horizon and above it, in groups
  of its distance from the field;
* ``trends``: the medians of the rms and of the color term of the
  exposures against the airmass, the seeing, the image size of the guide
  star and the distance of the Moon (Moon up); and the rms, the color term
  and the gray value of the stars against the distance of the fiber from
  the field center and its slit position. Each trend has the medians in
  four parts of the values and the change of a straight line over the range
  of the values with its error (``trend`` of ``measure_velocities.py``).

The stars of an exposure share its conditions, so a trend with a condition
has one value per exposure. The sensitivity of an exposure takes the mean
color of its stars: a trend with a condition shows in the rms. A trend
inside the field shows in the color term and the gray value of the stars.
"""

import argparse
import csv
import importlib.util
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.utils import iers


def tool(name):
    """Load another tool of this directory as a module."""
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mv, etc = tool("measure_velocities"), tool("measure_snr_etc")
ARMS = ("BLUE", "GREEN", "RED")
MIN_STARS = 5  # bright stars of an exposure, for its median
MOON_GROUPS = (("down", -90.0, 0.0, 0.0, 180.0), ("up, more than 65 degrees", 0.0, 90.0, 65.0, 180.0),
               ("up, 45 to 65 degrees", 0.0, 90.0, 45.0, 65.0), ("up, less than 45 degrees", 0.0, 90.0, 0.0, 45.0))
NUMBERS = ("slit", "g", "snr", "gray", "rms", "noise", "color", "ra", "dec", "field_ra", "field_dec", "mjd")


def read_stars(paths, limit):
    """The rows of the star tables with a test value in three arms and ``g`` below ``limit``, with numbers."""
    rows = []
    for path in paths:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                if r["rms"] in ("", "nan") or int(float(r["arms"] or 0)) != 3 or float(r["g"]) >= limit:
                    continue
                r.update({key: float(r[key]) for key in NUMBERS})
                east = (r["ra"] - r["field_ra"] + 180.0) % 360.0 - 180.0
                r["radius"] = float(np.hypot(east * np.cos(np.radians(r["dec"])), r["dec"] - r["field_dec"]))
                rows.append(r)
    return rows


def conditions(rows, reduced):
    """Return ``{(night, spectrograph, frame): dict}`` with the conditions of each exposure of ``rows``.

    ``reduced`` has the product directories of the nights. An exposure
    without its green product has the Moon only.
    """
    nights = {Path(d).name: Path(d) for d in reduced}
    out = {}
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the Moon within a degree needs no current Earth rotation table
        for r in rows:
            key = (r["night"], r["spectrograph"], r["frame"])
            if key in out:
                continue
            phase, altitude, distance = etc.moon_state(r["mjd"], r["field_ra"], r["field_dec"])
            entry = dict(airmass=np.nan, seeing=np.nan, guide_fwhm=np.nan, moon_sun_angle=round(phase, 1),
                         moon_altitude=round(altitude, 1), moon_distance=round(distance, 1))
            path = nights.get(r["night"], Path(".")) / f"{r['spectrograph']}_GREEN_{r['frame']}_fibers.fits"
            if path.exists():
                h = fits.getheader(path)
                guide = h.get("HIERARCH ESO TEL GUID FWHM", h.get("ESO TEL GUID FWHM"))
                entry.update(airmass=round(etc.mean_header(h, "TEL AIRM"), 4),
                             seeing=round(etc.mean_header(h, "TEL AMBI FWHM"), 3),
                             guide_fwhm=np.nan if guide is None else float(guide))
            else:
                print(f"no product {path}: no airmass and seeing for this exposure", flush=True)
            out[key] = entry
    return out


def group(values):
    """Number, median and fraction below 5% of the rms values of a group of stars."""
    v = np.asarray(values, float)
    if not len(v):
        return dict(spectra=0)
    return dict(spectra=int(len(v)), rms_median=round(float(np.median(v)), 4),
                fraction_below_0_05=round(float(np.mean(v < 0.05)), 3))


def exposure_summary(rows, cond):
    """The medians of the rms and the color term of each exposure with ``MIN_STARS`` stars, and their distribution."""
    by = {}
    for r in rows:
        by.setdefault((r["night"], r["spectrograph"], r["frame"]), []).append((r["rms"], r["color"]))
    table = [dict(night=k[0], frame=k[2], stars=len(v), rms_median=round(float(np.median([x[0] for x in v])), 4),
                  color_median=round(float(np.median([x[1] for x in v])), 4),
                  **{key: value if np.isfinite(value) else None for key, value in cond[k].items()})
             for k, v in sorted(by.items()) if len(v) >= MIN_STARS]
    medians = np.array([t["rms_median"] for t in table])
    out = dict(n=int(len(medians)), table=table)
    if len(medians):
        out.update(median=round(float(np.median(medians)), 4), min=round(float(medians.min()), 4),
                   max=round(float(medians.max()), 4), p16=round(float(np.percentile(medians, 16)), 4),
                   p84=round(float(np.percentile(medians, 84)), 4),
                   fraction_below_0_05=round(float(np.mean(medians < 0.05)), 3))
    return out


def arm_parts(residual, variance, arm):
    """The parts of the residual curves ``(star, sample)`` in each arm: medians over the stars.

    ``arm`` has the arm number of each sample. A curve has the gray value of
    the whole range removed; only curves with 5 samples in each arm count.
    Returns ``{arm: dict}`` with ``rms`` (the rms of a star over the samples
    of the arm), ``inside`` (the same about the mean of the arm),
    ``step_scatter`` (the robust scatter over the stars of the mean of the
    arm) and ``noise`` (from the variances).
    """
    complete = np.all([np.isfinite(residual[:, arm == j]).sum(axis=1) >= 5 for j in range(len(ARMS))], axis=0)
    if complete.sum() < 5:
        return dict(spectra=int(complete.sum()))
    out = dict(spectra=int(complete.sum()))
    for j, name in enumerate(ARMS):
        r, v = residual[complete][:, arm == j], variance[complete][:, arm == j]
        out[name] = dict(rms=round(float(np.median(np.sqrt(np.nanmean(r**2, axis=1)))), 4),
                         inside=round(float(np.median(np.nanstd(r, axis=1))), 4),
                         step_scatter=round(mv.robust_sigma(np.nanmean(r, axis=1)), 4),
                         noise=round(float(np.median(np.sqrt(np.nanmean(v, axis=1)))), 4))
    return out


def spectrograph_trends(rows, cond, table):
    """The Moon groups and the trends of the rows of one spectrograph.

    ``cond`` comes from :func:`conditions` and ``table`` is the list of the
    exposures of :func:`exposure_summary`.
    """
    c = [cond[(r["night"], r["spectrograph"], r["frame"])] for r in rows]
    rms, color, gray = (np.array([r[key] for r in rows]) for key in ("rms", "color", "gray"))
    altitude, distance = (np.array([x[key] for x in c]) for key in ("moon_altitude", "moon_distance"))
    moon = {}
    for label, alt_lo, alt_hi, lo, hi in MOON_GROUPS:
        pick = (altitude > alt_lo) & (altitude <= alt_hi) & (distance >= lo) & (distance < hi)
        exposures = {(r["night"], r["frame"]) for r, p in zip(rows, pick) if p}
        moon[label] = dict(exposures=len(exposures), **group(rms[pick]))
    trends = {}
    for key in ("airmass", "seeing", "guide_fwhm", "moon_distance"):  # one value per exposure
        x = np.array([np.nan if t[key] is None or (key == "moon_distance" and t["moon_altitude"] <= 0) else t[key]
                      for t in table], float)
        trends[key] = {q: mv.trend(x, [t[f"{q}_median"] for t in table]) for q in ("rms", "color")}
    for key, x in (("radius_deg", [r["radius"] for r in rows]), ("slit", [r["slit"] for r in rows])):
        trends[key] = dict(rms=mv.trend(x, rms), color=mv.trend(x, color), gray=mv.trend(x, gray))
    return moon, trends


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stars", nargs="+")
    parser.add_argument("--reduced", nargs="+", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--residuals", nargs="*", default=[])
    parser.add_argument("--limit", type=float, default=15.5)
    a = parser.parse_args()
    rows = read_stars(a.stars, a.limit)
    cond = conditions(rows, a.reduced)
    curves = [np.load(path) for path in a.residuals]
    report = {}
    for spec in sorted({r["spectrograph"] for r in rows}):
        sel = [r for r in rows if r["spectrograph"] == spec]
        exposures = exposure_summary(sel, cond)
        moon, trends = spectrograph_trends(sel, cond, exposures["table"])
        entry = dict(spectra=len(sel), limit=a.limit, exposures=exposures, moon=moon, trends=trends)
        if curves:
            pick = [(z["spectrograph"] == spec) & (z["g"] < a.limit) for z in curves]
            entry["arms"] = arm_parts(np.concatenate([z["residual"][p] for z, p in zip(curves, pick)]),
                                      np.concatenate([z["variance"][p] for z, p in zip(curves, pick)]),
                                      curves[0]["arm"])
        report[spec] = entry
        short = {k: v for k, v in entry.items() if k != "exposures"}
        print(spec, json.dumps(dict(short, exposures={k: v for k, v in entry["exposures"].items() if k != "table"})),
              flush=True)
    Path(a.out).write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
