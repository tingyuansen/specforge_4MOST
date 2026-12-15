"""Compare the S/N of the reduced spectra with the 4MOST exposure time calculator, star by star.

Usage::

    python validation/measure_snr_etc.py measure REDUCED_DIR [REDUCED_DIR ...] --gaia targets_gaia.csv --out snr.csv
    python validation/measure_snr_etc.py predict snr.csv --out snr_etc.json [--stars snr_etc.csv]
        [--seeing guide|focal]
    python validation/measure_snr_etc.py summary snr_etc.csv --out snr_etc.json

The two steps can run in two Python environments: ``measure`` needs this
package, ``predict`` needs the exposure time calculator ``qmostetc`` (a
public package of the 4MOST consortium) and Astropy.

``measure`` reads every single-exposure product. For each target fiber with
``QUALITY`` 0 and a Gaia source (``targets_gaia.csv`` of
``specforge gaia-reference``; no second source within 3 arcsec), it
takes the median over the central 30% of the arm of the S/N per pixel, of
the flux, of its error and of the sky model. One row per star, arm and
exposure goes to the CSV file, with the conditions of the exposure from the
header: exposure time, airmass and seeing (the means of the start and end
values of ``TEL AIRM`` and ``TEL AMBI FWHM``), and the FWHM of the guide
star.

``predict`` computes, for each exposure, the calculator's S/N per pixel of
a point source at the same wavelengths: ``QMostObservatory`` with the
airmass, the seeing and the Moon of the exposure. The calculator describes
the Moon by its angle from the Sun (its phase). The script computes it for
the time of the exposure; with the Moon below the horizon it uses 0 (new
Moon). The spectrum of a star is a Pickles template scaled to its Gaia G
magnitude (Vega to AB: +0.11 mag): the two templates nearest in BP - RP,
interpolated in color. The S/N of another magnitude follows from the
counts of the star, the sky, the dark current and the read noise of the
calculator's result table.

Output: the ratio "measured over calculator" of the S/N of each star, and
its parts: the ratio of the counts of the star (the throughput, with the
light that the fiber loses) and the ratio of the sky counts. The summary
gives, per arm, the median and the 16th and 84th percentiles over the
stars, the same in bins of the measured S/N, and the medians of the
exposures (with at least 10 stars): their median, range and the fraction
within 0.8 to 1.2. It also gives the ratio of the counts in bins of the
color of the star and in bins of the
seeing, with the image size of the guide star of the telescope: the
calculator takes the seeing of the site monitor, which is not the image
size at the fibers. The ratios of the S/N and of the counts are also given
in bins of the Gaia G magnitude (all stars of a bin: a limit of the measured
S/N would select the faint stars with high counts), and for the Moon: below
the horizon, and above it in bins of its angle from the Sun, with the ratio
of the sky counts and the median distance of the Moon from the field.
``summary`` writes the summary again from the star table of ``predict``.

``predict --seeing guide`` gives the calculator the image size of the guide
star in place of the seeing of the site monitor: its FWHM, moved to the
zenith with ``airmass^-0.6``. The calculator adds the image quality of the
telescope to its seeing input, so this input counts the telescope twice:
the prediction is then a lower limit of the calculator for the image at the
fibers. The two inputs bracket the answer to "does the S/N agree with the
calculator at the conditions of the exposure".

``predict --seeing focal`` is the comparison at the image size that the
telescope gave at its focal plane. The fiber table of the calculator has a
Moffat profile of the seeing, convolved with a Gaussian for the optics and
the dome (FWHM 0.38 and 0.2 arcsec; the header of the table). The seeing
input is then the value for which this model has the FWHM of the guide
star (:func:`focal_seeing`): the calculator counts the telescope once.
With a site seeing of 0.6 arcsec the model of the calculator has an image
of 0.8 arcsec, and the guide star has 1.1 arcsec. This difference is a
property of the telescope and not of the reduction.
"""

import argparse
import csv
import json
import re
import warnings
from pathlib import Path

import numpy as np

PRODUCT = re.compile(r"^(?P<arm>(?P<spec>[A-Z]+)_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
FIELDS = ("night", "frame", "spectrograph", "arm", "slit", "name", "g", "bp_rp", "wave", "snr", "flux", "err", "sky",
          "exptime", "airmass", "seeing", "guide_fwhm", "mjd", "field_ra", "field_dec")
WINDOW = (0.35, 0.65)  # the part of the wavelength range of an arm that gives the S/N
G_VEGA_TO_AB = 0.11
# Pickles templates of the calculator and their Gaia BP - RP colors (dwarfs).
TEMPLATES = (("Pickles_A0V", 0.00), ("Pickles_G0V", 0.78), ("Pickles_K2V", 1.13), ("Pickles_K7V", 1.70),
             ("Pickles_M2V", 2.10))
SNR_BINS = ((3, 10), (10, 30), (30, 100), (100, np.inf))
SEEING_BINS = ((0.0, 0.6), (0.6, 0.8), (0.8, 1.1), (1.1, np.inf))  # arcsec, seeing of the site monitor
COLOR_BINS = ((-1.0, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 1.6), (1.6, np.inf))  # Gaia BP - RP
G_BINS = ((0.0, 13.0), (13.0, 14.5), (14.5, 16.0), (16.0, 17.5), (17.5, np.inf))  # Gaia G
MOON_BINS = ((0.0, 120.0), (120.0, 135.0), (135.0, 180.0))  # angle of the Moon from the Sun (degrees; 180: full Moon)
MOON_KEYS = ("moon_sun_angle", "moon_altitude", "moon_distance")
VISTA = dict(lon=-70.3976, lat=-24.6157, height=2530.0)


def mean_header(header, key):
    """Mean of the ``START`` and ``END`` values of an ESO header keyword, or NaN."""
    values = [header.get(f"HIERARCH ESO {key} {end}", header.get(f"ESO {key} {end}")) for end in ("START", "END")]
    values = [float(v) for v in values if v is not None]
    return float(np.mean(values)) if values else np.nan


def measure(directories, gaia, out):
    from specforge.core.spectrum import EchelleSpectrum

    with open(gaia, newline="") as handle:
        stars = {r["name"]: r for r in csv.DictReader(handle)
                 if not int(r.get("neighbor", 0)) and r["phot_g_mean_mag"] not in ("", "null")
                 and r["phot_bp_mean_mag"] not in ("", "null") and r["phot_rp_mean_mag"] not in ("", "null")}
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for d in directories:
            for path in sorted(Path(d).glob("*_fibers.fits")):
                m = PRODUCT.match(path.name)
                if not m or "_stack_" in path.name:
                    continue
                sp = EchelleSpectrum.read(path)
                t, h = sp.order_table, sp.header
                good = np.asarray(t["type"]).astype(str) == "OBJECT"
                if "quality" in t:
                    good &= np.asarray(t["quality"]) == 0
                guide = h.get("HIERARCH ESO TEL GUID FWHM", h.get("ESO TEL GUID FWHM"))
                common = dict(night=Path(d).name, frame=m["frame"], spectrograph=m["spec"], arm=m["arm"],
                              exptime=float(h.get("EXPTIME", np.nan)), airmass=round(mean_header(h, "TEL AIRM"), 4),
                              seeing=round(mean_header(h, "TEL AMBI FWHM"), 3),
                              guide_fwhm="" if guide is None else float(guide),
                              mjd=float(h.get("MJD-MID", np.nan)), field_ra=float(h.get("RA", np.nan)),
                              field_dec=float(h.get("DEC", np.nan)))
                n = 0
                for k in np.nonzero(good)[0]:
                    star = stars.get(str(t["name"][k]).strip())
                    if star is None:
                        continue
                    wave = sp.wave[k]
                    ok = np.isfinite(wave)
                    if ok.sum() < 1000:
                        continue
                    lo, hi = wave[ok].min(), wave[ok].max()
                    sel = ok & (wave > lo + WINDOW[0] * (hi - lo)) & (wave < lo + WINDOW[1] * (hi - lo))
                    sel &= np.isfinite(sp.flux[k]) & np.isfinite(sp.err[k]) & (sp.err[k] > 0)
                    if sel.sum() < 300:
                        continue
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)
                        row = dict(common, slit=int(sp.orders[k]), name=star["name"],
                                   g=round(float(star["phot_g_mean_mag"]), 3),
                                   bp_rp=round(float(star["phot_bp_mean_mag"]) - float(star["phot_rp_mean_mag"]), 3),
                                   wave=round(float(np.median(wave[sel])), 1),
                                   snr=round(float(np.median(sp.flux[k][sel] / sp.err[k][sel])), 3),
                                   flux=round(float(np.median(sp.flux[k][sel])), 3),
                                   err=round(float(np.median(sp.err[k][sel])), 3),
                                   sky=round(float(np.nanmedian(sp.sky[k][sel])), 3))
                    writer.writerow(row)
                    n += 1
                handle.flush()
                print(f"{path.name}: {n} stars", flush=True)


def moon_state(mjd, ra, dec):
    """Return the angle of the Moon from the Sun, its altitude at VISTA and its angle from the field (degrees)."""
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body
    from astropy.time import Time

    time = Time(mjd, format="mjd")
    site = EarthLocation(lon=VISTA["lon"] * u.deg, lat=VISTA["lat"] * u.deg, height=VISTA["height"] * u.m)
    moon, sun = get_body("moon", time, site), get_body("sun", time, site)
    altitude = moon.transform_to(AltAz(obstime=time, location=site)).alt.deg
    field = SkyCoord(ra * u.deg, dec * u.deg)
    return float(moon.separation(sun).deg), float(altitude), float(moon.separation(field).deg)


def interpolate_color(color, values):
    """Interpolate the arrays ``values`` (one per template of ``TEMPLATES``) to the color of a star."""
    colors = np.array([c for _, c in TEMPLATES])
    j = int(np.clip(np.searchsorted(colors, color), 1, len(colors) - 1))
    f = float(np.clip((color - colors[j - 1]) / (colors[j] - colors[j - 1]), 0.0, 1.0))
    return (1 - f) * values[j - 1] + f * values[j]


def spread(values):
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], float)
    if not len(v):
        return dict(n=0)
    return dict(n=int(len(v)), median=round(float(np.median(v)), 3), p16=round(float(np.percentile(v, 16)), 3),
                p84=round(float(np.percentile(v, 84)), 3))


def summarize(rows, min_stars=10, every=None):
    """Summary of the rows of one arm: ratios of all stars, in bins of S/N, and of the exposure medians.

    ``every`` has the rows of the arm without the limit of the S/N, for the
    bins of the magnitude (default: ``rows``).
    """
    ratio = np.array([r["ratio"] for r in rows])
    snr = np.array([r["snr"] for r in rows])
    out = dict(stars=spread(ratio), target_counts=spread([r["target_ratio"] for r in rows]),
               sky_counts=spread([r["sky_ratio"] for r in rows]))
    for lo, hi in SNR_BINS:
        out[f"snr_{lo:g}_{hi:g}"] = spread(ratio[(snr >= lo) & (snr < hi)])
    # The counts of the stars against the calculator in bins of the seeing (stars with S/N above 10), with the
    # image size of the guide star: the calculator takes the seeing of the site monitor.
    seeing = np.array([r.get("seeing", np.nan) for r in rows], float)
    counts = np.array([r["target_ratio"] for r in rows], float)
    guide = np.array([r.get("guide_fwhm", np.nan) for r in rows], float)
    for lo, hi in SEEING_BINS:
        pick = (seeing >= lo) & (seeing < hi) & (snr >= SNR_BINS[1][0])
        entry = spread(counts[pick])
        if entry["n"]:
            g = guide[pick][np.isfinite(guide[pick])]
            entry["guide_fwhm"] = round(float(np.median(g)), 2) if len(g) else None
        out[f"seeing_{lo:g}_{hi:g}"] = entry
    color = np.array([r.get("bp_rp", np.nan) for r in rows], float)
    for lo, hi in COLOR_BINS:  # a wrong template or a color term of the throughput would show here
        out[f"color_{lo:g}_{hi:g}"] = spread(counts[(color >= lo) & (color < hi) & (snr >= SNR_BINS[1][0])])
    every = rows if every is None else every
    mag = np.array([r.get("g", np.nan) for r in every], float)
    for lo, hi in G_BINS:
        pick = [r for r, m in zip(every, (mag >= lo) & (mag < hi)) if m]
        out[f"mag_{lo:g}_{hi:g}"] = dict(snr=spread([r["ratio"] for r in pick]),
                                         counts=spread([r["target_ratio"] for r in pick]))
    # The Moon: the calculator has its phase when it is above the horizon, and not its distance from the field.
    phase, altitude, distance = (np.array([r.get(key, np.nan) for r in rows], float) for key in MOON_KEYS)
    sky = np.array([r["sky_ratio"] for r in rows], float)
    groups = [("moon_down", altitude <= 0)]
    groups += [(f"moon_{lo:g}_{hi:g}", (altitude > 0) & (phase >= lo) & (phase < hi)) for lo, hi in MOON_BINS]
    for key, pick in groups:
        out[key] = dict(snr=spread(ratio[pick]), counts=spread(counts[pick & (snr >= SNR_BINS[1][0])]),
                        sky=spread(sky[pick]),
                        moon_distance=round(float(np.median(distance[pick])), 1) if pick.any() else None)
    by = {}
    for r in rows:
        if r["snr"] >= SNR_BINS[0][0]:
            by.setdefault((r["night"], r["frame"]), []).append(r["ratio"])
    medians = np.array([np.median(v) for v in by.values() if len(v) >= min_stars])
    if len(medians):
        out["exposures"] = dict(n=int(len(medians)), median=round(float(np.median(medians)), 3),
                                min=round(float(medians.min()), 3), max=round(float(medians.max()), 3),
                                p16=round(float(np.percentile(medians, 16)), 3),
                                p84=round(float(np.percentile(medians, 84)), 3),
                                fraction_in_0_8_1_2=round(float(np.mean((medians >= 0.8) & (medians <= 1.2))), 3))
    return out


def arm_summaries(rows, min_snr=3.0):
    """Return ``{arm: summary}`` of the star rows that have the values of the calculator."""
    every = [r for r in rows if np.isfinite(r["ratio"])]
    used = [r for r in every if r["snr"] >= min_snr]
    return {arm: summarize([r for r in used if r["arm"] == arm], every=[r for r in every if r["arm"] == arm])
            for arm in sorted({r["arm"] for r in used})}


def summary(stars_csv, out):
    """Write the summary again from the star table of ``predict`` (it does not need the calculator).

    The conditions of the exposures stay as they are in an existing ``out``.
    A star table without the columns of the Moon takes them from there.
    """
    with open(stars_csv, newline="") as handle:
        rows = list(csv.DictReader(handle))
    conditions = json.loads(Path(out).read_text()).get("_conditions", {}) if Path(out).exists() else {}
    for r in rows:
        for key in ("snr", "seeing", "guide_fwhm", "g", "bp_rp", "ratio", "target_ratio", "sky_ratio") + MOON_KEYS:
            try:
                r[key] = float(r[key])
            except (KeyError, ValueError):
                r[key] = np.nan
        exposure = conditions.get(f"{r['night']}/{r['spectrograph']}_{r['frame']}", {})
        for key in MOON_KEYS:
            if not np.isfinite(r[key]):
                r[key] = float(exposure.get(key, np.nan))
    report = arm_summaries(rows)
    report["_conditions"] = conditions
    Path(out).write_text(json.dumps(report, indent=1))
    for arm, entry in report.items():
        if not arm.startswith("_"):
            print(arm, json.dumps(entry))


def zenith_seeing(guide_fwhm, airmass):
    """The image size of the guide star (arcsec) at the zenith: ``guide_fwhm * airmass^-0.6``; NaN if not valid."""
    if not (np.isfinite(guide_fwhm) and np.isfinite(airmass) and guide_fwhm > 0 and airmass >= 1):
        return np.nan
    return float(guide_fwhm * airmass**-0.6)


ETC_KERNEL = (0.38, 0.2)  # arcsec: FWHM of the optics and of the dome in the fiber table of qmostetc 2.6.1
MOFFAT_BETA = 2.5  # of the seeing profile: the value that gives the smallest seeing input for an image size


def delivered_fwhm(seeing, kernel, beta=MOFFAT_BETA, n=801, step=0.01):
    """FWHM (arcsec) of a Moffat profile with the FWHM ``seeing``, convolved with a Gaussian of the FWHM ``kernel``."""
    x = (np.arange(n) - n // 2) * step
    r = np.hypot(*np.meshgrid(x, x))
    alpha = seeing / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    moffat = (1.0 + (r / alpha) ** 2) ** (-beta)
    gauss = np.exp(-4.0 * np.log(2.0) * (r / kernel) ** 2)
    image = np.real(np.fft.ifft2(np.fft.fft2(np.fft.ifftshift(moffat)) * np.fft.fft2(np.fft.ifftshift(gauss))))
    profile = np.fft.fftshift(image)[n // 2, n // 2:]
    i = int(np.nonzero(profile < profile[0] / 2)[0][0])
    return float(2.0 * np.interp(profile[0] / 2, [profile[i], profile[i - 1]], [x[n // 2 + i], x[n // 2 + i - 1]]))


def focal_seeing(guide_fwhm, airmass, kernel=ETC_KERNEL, table=None):
    """The seeing input (at the zenith) for which the image of the calculator has the FWHM of the guide star.

    The image of the calculator is a Moffat profile of the seeing at the
    airmass, convolved with Gaussians of the FWHM values ``kernel`` (optics
    and dome). ``table`` is ``(seeing values, image sizes)`` of
    :func:`delivered_fwhm`; None computes it. NaN if the guide star is
    smaller than the image of the calculator without seeing.
    """
    if not (np.isfinite(guide_fwhm) and np.isfinite(airmass) and guide_fwhm > 0 and airmass >= 1):
        return np.nan
    if table is None:
        table = focal_table(kernel)
    if not table[1][0] < guide_fwhm <= table[1][-1]:
        return np.nan
    return float(np.interp(guide_fwhm, table[1], table[0]) * airmass**-0.6)


def focal_table(kernel=ETC_KERNEL):
    """Seeing values (arcsec) and the image sizes of :func:`delivered_fwhm` for them."""
    seeing = np.arange(0.05, 3.001, 0.05)
    width = float(np.hypot(*kernel))
    return seeing, np.array([delivered_fwhm(s, width) for s in seeing])


def predict(snr_csv, out, stars_out=None, min_snr=3.0, seeing="monitor"):
    import astropy.units as u
    from qmostetc import QMostObservatory, SEDTemplate

    table = None
    if seeing == "focal":  # the optics and the dome of the fiber table of the installed calculator
        from astropy.io import fits
        from qmostetc.stddata import datadir

        header = fits.getheader(datadir / "sersic_source_flux_loss_lut.fits", 1)
        table = focal_table((float(header.get("OPTICS_FWHM", ETC_KERNEL[0])),
                             float(header.get("DOME_FWHM", ETC_KERNEL[1]))))

    with open(snr_csv, newline="") as handle:
        rows = list(csv.DictReader(handle))
    for r in rows:
        for key in ("g", "bp_rp", "wave", "snr", "flux", "err", "sky", "exptime", "airmass", "seeing", "mjd",
                    "field_ra", "field_dec"):
            r[key] = float(r[key])
        if seeing == "guide":  # the image size of the guide star as the seeing input (see the module docstring)
            r["seeing_monitor"] = r["seeing"]
            r["seeing"] = zenith_seeing(float(r["guide_fwhm"] or "nan"), r["airmass"])
        elif seeing == "focal":  # the seeing for which the calculator has the image size of the guide star
            r["seeing_monitor"] = r["seeing"]
            r["seeing"] = focal_seeing(float(r["guide_fwhm"] or "nan"), r["airmass"], table=table)
    groups = {}
    for r in rows:
        if np.isfinite(r["airmass"]) and np.isfinite(r["seeing"]) and r["seeing"] > 0:
            groups.setdefault((r["night"], r["frame"], r["spectrograph"]), []).append(r)
    observatories = {}
    templates = [SEDTemplate(name)(15.0 * u.ABmag, "GAIA_GAIA2r.G") for name, _ in TEMPLATES]
    done, conditions = [], {}
    for (night, frame, spec), group in sorted(groups.items()):
        first = group[0]
        phase, altitude, distance = moon_state(first["mjd"], first["field_ra"], first["field_dec"])
        name = "hrs" if spec == "HR" else "lrs"
        if name not in observatories:
            observatories[name] = QMostObservatory(name)
        moon = (phase if altitude > 0 else 0.0) * u.deg
        for r in group:
            r.update(moon_sun_angle=round(phase, 1), moon_altitude=round(altitude, 1), moon_distance=round(distance, 1))
        obs = observatories[name](first["airmass"], first["seeing"] * u.arcsec, moon)
        tables = []
        for flux in templates:
            obs.set_target(flux, "point")
            tables.append(obs.expose(first["exptime"] * u.s))
        conditions[f"{night}/{spec}_{frame}"] = dict(
            exptime=first["exptime"], airmass=first["airmass"], seeing=first["seeing"], moon_sun_angle=round(phase, 1),
            moon_altitude=round(altitude, 1), moon_distance=round(distance, 1))
        for arm in sorted({r["arm"] for r in group}):
            color = arm.split("_")[1].lower()
            parts = []
            for table in tables:
                t = table[table["arm"] == color]
                parts.append(dict(wave=np.asarray(t["wavelength"].to_value(u.AA), float),
                                  target=np.asarray(t["target"].value, float), sky=np.asarray(t["sky"].value, float),
                                  dark=np.asarray(t["dark"].value, float), ron=np.asarray(t["ron"].value, float)))
            for r in (x for x in group if x["arm"] == arm):
                at = [int(np.argmin(np.abs(p["wave"] - r["wave"]))) for p in parts]
                window = [slice(max(i - 100, 0), i + 100) for i in at]
                target15 = interpolate_color(r["bp_rp"], [np.median(p["target"][w]) for p, w in zip(parts, window)])
                p, w = parts[0], window[0]
                sky, dark, ron = (float(np.median(p[key][w])) for key in ("sky", "dark", "ron"))
                target = target15 * 10 ** (-0.4 * (r["g"] + G_VEGA_TO_AB - 15.0))
                etc_snr = target / np.sqrt(target + sky + dark + ron**2)
                r.update(etc_snr=float(etc_snr), etc_target=float(target), etc_sky=sky,
                         ratio=r["snr"] / etc_snr if etc_snr > 0 else np.nan,
                         target_ratio=r["flux"] / target if target > 0 else np.nan,
                         sky_ratio=r["sky"] / sky if sky > 0 else np.nan)
                done.append(r)
        print(f"{night} {spec} {frame}: {len(group)} rows; Moon {phase:.0f} deg from the Sun, altitude "
              f"{altitude:.0f} deg, {distance:.0f} deg from the field", flush=True)
    report = arm_summaries(done, min_snr)
    report["_conditions"] = conditions
    Path(out).write_text(json.dumps(report, indent=1))
    if stars_out:
        fields = list(FIELDS) + ["etc_snr", "etc_target", "etc_sky", "ratio", "target_ratio", "sky_ratio", *MOON_KEYS]
        with open(stars_out, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(done)
    for arm, entry in report.items():
        if not arm.startswith("_"):
            print(arm, json.dumps(entry))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    m.add_argument("directories", nargs="+")
    m.add_argument("--gaia", required=True)
    m.add_argument("--out", required=True)
    p = sub.add_parser("predict")
    p.add_argument("snr_csv")
    p.add_argument("--out", required=True)
    p.add_argument("--stars", default=None)
    p.add_argument("--seeing", choices=("monitor", "guide", "focal"), default="monitor",
                   help="seeing input of the calculator: the site monitor, the guide star at the zenith, or the "
                        "seeing for which the calculator has the image size of the guide star")
    t = sub.add_parser("summary")
    t.add_argument("stars_csv")
    t.add_argument("--out", required=True)
    a = parser.parse_args()
    if a.cmd == "measure":
        measure(a.directories, a.gaia, a.out)
    elif a.cmd == "summary":
        summary(a.stars_csv, a.out)
    else:
        predict(a.snr_csv, a.out, a.stars, seeing=a.seeing)


if __name__ == "__main__":
    main()
