"""Compare the sky throughputs of the fibers between the arms of a spectrograph, and with the colors of stars.

Usage::

    python validation/check_sky_throughput.py REDUCED_DIR [REDUCED_DIR ...] [--fluxcal fluxcal_stars.csv ...]
        [--radius ARM ...] [--wavelength ARM ...]

The sky lines of a fiber measure its throughput for the light of the sky
against its lamp flat (column ``sky_scale`` of the fiber table, with its
error; ``fiber.pipeline.measure_sky_lines``). The script reads the fiber
tables of the products of each exposure (``<arm>_<frame>_fibers.fits``) and
gives, for each spectrograph:

* the scatter of the throughput over the fibers of the green arm, and the
  scatter of the ratio of two arms for the same fiber, with its formal
  error (fibers with an error below 0.05 in both arms): the throughput is a
  property of the fiber if the ratio scatters much less than the
  throughput;
* with ``--fluxcal`` (the star tables of
  ``specforge flux-calibrate`` for the same products): the color
  term of bright stars (G below 16) against the throughput of their fibers
  in the green and red arms. A blue arm without the throughput of its
  fibers gives a slope of about -1.15: the blue spectrum of a star then has
  another flux scale than its green and red spectra. With the throughputs
  of the partner arms (``FiberArm.sky_throughput_from``) the slope is zero.
* with ``--radius`` (arm names): the throughput against the distance of
  the fiber from the field center, in the parts of ``RADII`` (degrees):
  the measured value, the applied value and the profile of the pipeline
  (``sky_scale_profile``) for the sky fibers and for the target fibers, and
  the sky that stays in the sky fibers after the subtraction (the sum of
  the spectrum over the sum of the subtracted sky; a ratio of medians is
  biased for a faint sky, because the median of Poisson noise is below
  its mean). The lamp flat
  does not light the field as the sky does: the throughput rises steeply
  at the field edge, and a wrong applied value there leaves sky in the
  spectrum.
* with ``--wavelength`` (arm names): the sky that stays in the sky fibers
  in ``PARTS`` parts of the arm (the sum of the spectrum over the sum of
  the subtracted sky in each part), in the groups of ``EDGE_GROUPS``
  (degrees from the field center): the median over the fibers, in percent
  of the sky. One throughput per fiber leaves a slope along the arm in the
  fibers at the field edge; the shape of the sky of the pipeline
  (``fiber.pipeline.throughput_shape``) removes it. The pipeline measures
  this shape on the same fibers: the table shows that the step works, and
  it is not an independent test.
"""

import argparse
import collections
import csv
import re
from pathlib import Path

import numpy as np
from astropy.io import fits

PRODUCT = re.compile(r"^(?P<spec>[A-Z]+)_GREEN_(?P<frame>\w+)_fibers\.fits$")
MAX_ERR = 0.05
RADII = (0.0, 0.5, 0.8, 0.95, 1.05, 1.10, 1.15, 1.20, 1.5)  # degrees from the field center
EDGE_GROUPS = ((0.0, 0.9), (0.95, 1.05), (1.05, 1.15), (1.15, 1.5))  # degrees, for the table against wavelength
PARTS = 8  # parts of an arm in wavelength
MIN_PIXELS = 200  # valid pixels of a fiber in a part
MIN_FIBERS = 8  # fibers of a group for a median


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) > 4 else np.nan


def fiber_table(path):
    """``{slit position: (type, throughput, error)}`` of one product."""
    with fits.open(path) as h:
        t = h["ORDERS"].data
        return {int(o): (str(k).strip(), float(v), float(e))
                for o, k, v, e in zip(t["order"], t["type"], t["sky_scale"], t["sky_scale_err"])}


def arm_ratio(a, b):
    """Statistics of the throughput ratio of two arms for the fibers of one exposure, or None.

    ``a`` and ``b`` are the dictionaries of :func:`fiber_table`. Returns the
    number of fibers, the robust scatter of ``log(a / b)``, its median formal
    error, the scatter of ``log(b)`` and the correlation of the two arms.
    """
    rows = [(a[s][1], a[s][2], b[s][1], b[s][2]) for s in a
            if s in b and a[s][0] in ("OBJECT", "SKY") and all(np.isfinite(a[s][1:])) and all(np.isfinite(b[s][1:]))
            and 0 < a[s][2] < MAX_ERR and 0 < b[s][2] < MAX_ERR and a[s][1] > 0 and b[s][1] > 0]
    if len(rows) < 30:
        return None
    va, ea, vb, eb = np.array(rows).T
    return (len(rows), robust_sigma(np.log(va / vb)), float(np.median(np.hypot(ea / va, eb / vb))),
            robust_sigma(np.log(vb)), float(np.corrcoef(np.log(va), np.log(vb))[0, 1]))


def star_colors(stars, tables):
    """Color terms of bright stars and the throughput of their fibers: ``(color, log throughput)`` arrays.

    ``stars`` are rows of the star tables; ``tables`` maps (night, frame,
    spectrograph, color) to a fiber table. The color term is relative to the
    median of its exposure. The throughput is the inverse-variance mean of
    the green and red arms (both with an error below ``MAX_ERR``).
    """
    groups = collections.defaultdict(list)
    for r in stars:
        if r["rms"] not in ("", None) and r["arms"] == "3" and float(r["g"]) < 16.0 and float(r["noise"]) < 0.03:
            groups[(r["night"], r["frame"], r["spectrograph"])].append(r)
    color, throughput = [], []
    for key, group in groups.items():
        green, red = tables.get(key + ("GREEN",)), tables.get(key + ("RED",))
        if len(group) < 25 or green is None or red is None:
            continue
        c0 = np.median([float(r["color"]) for r in group])
        for r in group:
            g, d = green.get(int(r["slit"])), red.get(int(r["slit"]))
            if g is None or d is None or not (0 < g[2] < MAX_ERR and 0 < d[2] < MAX_ERR and g[1] > 0 and d[1] > 0):
                continue
            wg, wd = 1 / g[2] ** 2, 1 / d[2] ** 2
            color.append(float(r["color"]) - c0)
            throughput.append((wg * np.log(g[1]) + wd * np.log(d[1])) / (wg + wd))
    return np.array(color), np.array(throughput)


def radial_rows(paths):
    """Return one row per sky or target fiber of the products ``paths`` for the table against the field radius.

    The columns are the distance from the field center (degrees), 1 for a
    sky fiber, the measured throughput, the applied throughput, the profile
    of the pipeline at the fiber (NaN without the column) and the sky that
    stays after the subtraction, as a fraction of the sky.
    """
    rows = []
    for path in paths:
        with fits.open(path) as h:
            hd, t = h[0].header, h["ORDERS"].data
            kind = np.char.strip(np.asarray(t["TYPE"]).astype(str))
            d_ra = (np.asarray(t["RA"], float) - float(hd["RA"]) + 180.0) % 360.0 - 180.0
            d_dec = np.asarray(t["DEC"], float) - float(hd["DEC"])
            radius = np.hypot(d_ra * np.cos(np.radians(float(hd["DEC"]))), d_dec)
            flux, sky = np.asarray(h["FLUX"].data, float), np.asarray(h["SKY"].data, float)
            ok = np.isfinite(flux) & np.isfinite(sky)
            with np.errstate(invalid="ignore", divide="ignore"):
                left = np.where(ok, flux, 0.0).sum(axis=1) / np.where(ok, sky, 0.0).sum(axis=1)
            profile = t["SKY_SCALE_PROFILE"] if "SKY_SCALE_PROFILE" in t.names else np.full(len(kind), np.nan)
            for k in np.nonzero(np.isin(kind, ("SKY", "OBJECT")) & np.isfinite(radius))[0]:
                rows.append((radius[k], kind[k] == "SKY", t["SKY_SCALE"][k], t["SKY_SCALE_APPLIED"][k], profile[k],
                             left[k]))
    return np.array(rows, float).reshape(-1, 6)


def radial_table(rows):
    """Return the medians of :func:`radial_rows` in the parts of ``RADII``: a list of dicts."""
    def median(x):
        x = x[np.isfinite(x)]
        return float(np.median(x)) if len(x) else np.nan

    out = []
    for lo, hi in zip(RADII[:-1], RADII[1:]):
        part = rows[(rows[:, 0] >= lo) & (rows[:, 0] < hi)]
        sky, obj = part[part[:, 1] == 1], part[part[:, 1] == 0]
        out.append(dict(radius=(lo, hi), sky_fibers=len(sky), sky_measured=median(sky[:, 2]),
                        sky_applied=median(sky[:, 3]), profile=median(part[:, 4]), sky_left=median(sky[:, 5]),
                        target_fibers=len(obj), target_measured=median(obj[:, 2]), target_applied=median(obj[:, 3])))
    return out


def wavelength_rows(paths):
    """Return ``(edges, rows)``: the part limits (Angstrom) and one row per sky fiber of the products ``paths``.

    A row has the distance from the field center (degrees) and, for each
    of the ``PARTS`` parts of the wavelength range of the products, the sum
    of the spectrum over the sum of the subtracted sky (NaN with fewer than
    ``MIN_PIXELS`` valid pixels).
    """
    data, lo, hi = [], np.inf, -np.inf
    for path in paths:
        with fits.open(path) as h:
            hd, t = h[0].header, h["ORDERS"].data
            sky_fiber = np.char.strip(np.asarray(t["TYPE"]).astype(str)) == "SKY"
            d_ra = (np.asarray(t["RA"], float) - float(hd["RA"]) + 180.0) % 360.0 - 180.0
            d_dec = np.asarray(t["DEC"], float) - float(hd["DEC"])
            radius = np.hypot(d_ra * np.cos(np.radians(float(hd["DEC"]))), d_dec)
            use = np.nonzero(sky_fiber & np.isfinite(radius))[0]
            wave, flux, sky = (np.asarray(h[name].data, float)[use] for name in ("WAVE", "FLUX", "SKY"))
        data.append((radius[use], wave, flux, sky))
        if np.isfinite(wave).any():
            lo, hi = min(lo, float(np.nanmin(wave))), max(hi, float(np.nanmax(wave)))
    edges = np.linspace(lo, hi, PARTS + 1) if np.isfinite(lo) else np.zeros(PARTS + 1)
    rows = []
    for radius, wave, flux, sky in data:
        for k in range(len(radius)):
            ok = np.isfinite(wave[k]) & np.isfinite(flux[k]) & np.isfinite(sky[k])
            part = np.clip(np.searchsorted(edges, wave[k], side="right") - 1, 0, PARTS - 1)
            values = [flux[k][m].sum() / sky[k][m].sum() if m.sum() >= MIN_PIXELS and sky[k][m].sum() > 0 else np.nan
                      for m in (ok & (part == j) for j in range(PARTS))]
            rows.append([radius[k]] + values)
    return edges, np.array(rows, float).reshape(-1, PARTS + 1)


def wavelength_table(rows):
    """Return the medians of :func:`wavelength_rows` (percent of the sky): a list of dicts, one per part.

    A dict has ``left``, one value for each group of ``EDGE_GROUPS`` (None
    with fewer than ``MIN_FIBERS`` fibers), and ``fibers``, their numbers.
    """
    out = []
    for j in range(rows.shape[1] - 1):
        left, fibers = [], []
        for lo, hi in EDGE_GROUPS:
            x = rows[(rows[:, 0] >= lo) & (rows[:, 0] < hi), 1 + j]
            x = x[np.isfinite(x)]
            fibers.append(len(x))
            left.append(round(100.0 * float(np.median(x)), 2) if len(x) >= MIN_FIBERS else None)
        out.append(dict(left=left, fibers=fibers))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directories", nargs="+")
    parser.add_argument("--fluxcal", nargs="*", default=[])
    parser.add_argument("--radius", nargs="*", default=[], metavar="ARM")
    parser.add_argument("--wavelength", nargs="*", default=[], metavar="ARM")
    a = parser.parse_args()
    for arm in a.wavelength:
        paths = [p for d in a.directories for p in sorted(Path(d).glob(f"{arm}_*_fibers.fits"))
                 if "_stack_" not in p.name]
        edges, rows = wavelength_rows(paths)
        print(f"{arm}: {len(paths)} exposures, {len(rows)} sky fibers; sky that stays (percent of the sky)")
        print("| Wavelength (A) | " + " | ".join(f"{lo:.2f} to {hi:.2f} degrees" for lo, hi in EDGE_GROUPS) + " |")
        print("|---|" + "---|" * len(EDGE_GROUPS))
        for (lo, hi), part in zip(zip(edges[:-1], edges[1:]), wavelength_table(rows)):
            cells = " | ".join("" if v is None else f"{v:+.1f} ({n})" for v, n in zip(part["left"], part["fibers"]))
            print(f"| {lo:.0f} to {hi:.0f} | {cells} |", flush=True)
    for arm in a.radius:
        paths = [p for d in a.directories for p in sorted(Path(d).glob(f"{arm}_*_fibers.fits"))
                 if "_stack_" not in p.name]
        rows = radial_rows(paths)
        print(f"{arm}: {len(paths)} exposures, {len(rows)} fibers; largest radius {rows[:, 0].max():.3f} degrees")
        print("| Radius (degrees) | Sky fibers | Measured | Applied | Profile | Sky left (fraction of the sky) | "
              "Target fibers | Measured | Applied |")
        print("|---|---|---|---|---|---|---|---|---|")
        for r in radial_table(rows):
            print(f"| {r['radius'][0]:.2f} to {r['radius'][1]:.2f} | {r['sky_fibers']} | {r['sky_measured']:.3f} | "
                  f"{r['sky_applied']:.3f} | {r['profile']:.3f} | {r['sky_left']:+.4f} | {r['target_fibers']} | "
                  f"{r['target_measured']:.3f} | {r['target_applied']:.3f} |", flush=True)
    tables, ratios = {}, collections.defaultdict(list)
    for d in a.directories:
        for path in sorted(Path(d).glob("*_GREEN_*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if not m or "_stack_" in path.name:
                continue
            arms = {}
            for color in ("BLUE", "GREEN", "RED"):
                other = path.with_name(path.name.replace("_GREEN_", f"_{color}_"))
                if other.exists():
                    arms[color] = tables[(Path(d).name, m["frame"], m["spec"], color)] = fiber_table(other)
            for color in ("BLUE", "RED"):
                if color in arms:
                    r = arm_ratio(arms[color], arms["GREEN"])
                    if r is not None:
                        ratios[(m["spec"], color)].append(r)
    for (spec, color), rows in sorted(ratios.items()):
        r = np.array(rows)
        print(f"{spec}: {color.lower()} against green, {len(r)} exposures with {int(np.median(r[:, 0]))} fibers each: "
              f"scatter of the green throughput over the fibers {np.median(r[:, 3]):.4f}; scatter of the ratio of the "
              f"arms {np.median(r[:, 1]):.4f} (formal {np.median(r[:, 2]):.4f}); correlation {np.median(r[:, 4]):+.2f}")
    stars = []
    for name in a.fluxcal:
        with open(name, newline="") as handle:
            stars += list(csv.DictReader(handle))
    if stars:
        color, throughput = star_colors(stars, tables)
        keep = np.abs(color) < 0.6
        color, throughput = color[keep], throughput[keep]
        slope = np.polyfit(throughput, color, 1)[0]
        print(f"{len(color)} bright spectra with green and red throughputs: color term {robust_sigma(color):.4f} "
              f"(robust rms); throughput of their fibers {robust_sigma(throughput):.4f}; correlation "
              f"{np.corrcoef(color, throughput)[0, 1]:+.2f}, slope {slope:+.2f}; color term after the slope "
              f"{robust_sigma(color - slope * throughput):.4f}")


if __name__ == "__main__":
    main()
