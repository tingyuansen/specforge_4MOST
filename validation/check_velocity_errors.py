"""Test the errors of the velocities without the assumption of a constant star.

Usage::

    python validation/check_velocity_errors.py measure REDUCED_DIR [REDUCED_DIR ...] --tables RV_DIR
        --library LIBRARY.npz --arm ARM --out halves.csv [--cool 240] [--chunk I/N]
    python validation/check_velocity_errors.py summary halves.csv [halves.csv ...] --out velocity_errors.json
        [--gaia targets_gaia.csv]

The repeat test of ``measure_velocities.py`` (two exposures of a star) takes
the velocity of the star as constant. A pulsating star (RR Lyrae, delta
Scuti, SX Phoenicis) changes its velocity by several km/s in 20 minutes, and
most targets with a hot template are in the instability strip. For such a
star the repeat test measures the star and not the error.

``measure`` cuts the pixels of a spectrum into blocks of ``BLOCK_PIXELS``
pixels. The blocks with an even number are half A, the others half B. Each
half gives a velocity with the forward fit of ``measure_velocities.py``, the
template of the star from the tables ``RV_DIR`` (``rv_*.csv``) and its
velocity as the start. It takes all stars with a hot template and two or
more exposures in a night, and ``--cool`` stars with a cool template and a
S/N above 10 (picked at random with a fixed seed), as the control. The error
of a half of a hot star is that of ``measure_velocities.noise_error``.

``summary`` takes two consecutive exposures of a star and forms the double
difference ``D = (vA - vB) of the first - (vA - vB) of the second``. A change
of the velocity of the star between the exposures is the same in the two
halves and cancels. The offset between the halves from the template (each
half has its own lines) is the same in the two exposures and cancels. ``D``
over its error is 1 if the errors of the fit are right. The output has, per
arm and group (cool templates; hot templates; hot templates by the
variability flag of Gaia DR3): the number of pairs, the robust sigma of ``D``
over its error with its statistical error (a bootstrap), and the repeat
test of the whole spectra for the same pairs.
"""

import argparse
import csv
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
from specforge.core.qc import continuum_normalize
from specforge.core.spectrum import EchelleSpectrum
from specforge.instruments import get_instrument

_spec = importlib.util.spec_from_file_location("measure_velocities", Path(__file__).with_name("measure_velocities.py"))
mv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mv)

BLOCK_PIXELS = 150  # pixels of one block; the halves are the blocks with even and with odd numbers
MIN_PAIRS = 8  # fewer pairs give no value
FIELDS = ("night", "frame", "arm", "slit", "name", "teff", "snr", "rv", "rv_err", "comb_err", "rv_a", "err_a", "rv_b",
          "err_b")
PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")


def halves(w, block=BLOCK_PIXELS):
    """True for the pixels of half A: the blocks of ``block`` pixels with an even number."""
    return (np.arange(len(w)) // block) % 2 == 0


def half_velocities(w, flux, err, tw, tf, v0, hot):
    """Velocities of the two halves of one spectrum: ``((vA, eA), (vB, eB))``, NaN for a half without a velocity.

    ``w``, ``flux`` and ``err`` are the pixels of the spectrum, ``tw`` and
    ``tf`` its template and ``v0`` the velocity of the whole spectrum
    (without the barycentric correction). ``hot`` gives the fit of a hot
    template: no hydrogen lines, a continuum knot per
    ``HOT_KNOT_SPACING``, half the detection threshold for a half, and the
    error from copies with added noise.
    """
    none = ((np.nan, np.nan), (np.nan, np.nan))
    f = continuum_normalize(flux)
    ok = np.isfinite(w) & np.isfinite(f) & np.isfinite(err) & (err > 0)
    if ok.sum() < 1000:
        return none
    raw, raw_err, w = flux[ok][150:-150], err[ok][150:-150], w[ok][150:-150]
    pixels = mv.telluric_free_pixels(w)
    extra = {}
    if hot:
        pixels &= mv.hydrogen_free_pixels(w, v0)
        extra = dict(knot_spacing=mv.HOT_KNOT_SPACING, min_detection=mv.DETECTION / 2)
    a = halves(w)
    out = []
    for half in (a, ~a):
        v, e, _ = mv.forward_velocity(w, raw, raw_err, pixels & half, tw, tf, v0, **extra)
        if hot and np.isfinite(v):
            copies = mv.noise_error(w, raw, raw_err, pixels & half, tw, tf, v, knot_spacing=mv.HOT_KNOT_SPACING)
            e = max(e, copies) if np.isfinite(copies) else np.nan
            v = v if np.isfinite(e) else np.nan
        out.append((v, e))
    return tuple(out)


def read_tables(directory, night, arm):
    """Rows of the velocity tables of one night and arm, by star: ``{name: [row, ...]}`` (peak above 0.3)."""
    rows = {}
    for path in sorted(Path(directory).glob(f"rv_{night}_{arm}*.csv")):
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                try:
                    good = float(r["peak"]) > 0.3 and np.isfinite(float(r["rv"])) and np.isfinite(float(r["rv_err"]))
                except ValueError:
                    continue
                if good:
                    rows.setdefault(r["name"], []).append(r)
    return rows


def select(rows, cool, rng):
    """The stars of the test: all with a hot template and two or more exposures, and ``cool`` with a cool template."""
    twice = {name: group for name, group in rows.items() if len({r["frame"] for r in group}) >= 2}
    hot = sorted(n for n, g in twice.items() if max(float(r["teff"]) for r in g) > mv.HOT_TEMPLATE)
    rest = sorted(n for n, g in twice.items() if n not in hot and min(float(r["snr"]) for r in g) > 10)
    return hot + list(rng.permutation(rest)[:cool])


def measure(directories, tables, library, arm_name, out, cool=240, chunk=(0, 1)):
    """Write the velocities of the halves of the selected stars of one arm to the CSV file ``out``."""
    arm = get_instrument("qmost").arms[arm_name]
    templates = by_label = None
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for d in directories:
            night = Path(d).name
            rows = read_tables(tables, night, arm_name)
            names = set(select(rows, max(cool // max(len(directories), 1), 1), np.random.default_rng(1)))
            wanted = {}
            for name in names:
                for r in rows[name]:
                    wanted.setdefault(r["frame"], []).append(r)
            for frame in sorted(wanted)[chunk[0]::chunk[1]]:
                sp = EchelleSpectrum.read(Path(d) / f"{arm_name}_{frame}_fibers.fits")
                if templates is None:
                    pixel = float(np.nanmedian(np.abs(np.diff(sp.wave, axis=1))))
                    spectra, labels = mv.library_templates(library, arm, "model", pixel)
                    by_label = {(round(v[0]), round(v[1], 2), round(v[2], 2)): k for k, v in labels.items()}
                    templates = {k: (tw, tf) for k, tw, tf in spectra}
                orders = {int(o): k for k, o in enumerate(sp.orders)}
                bary = np.asarray(sp.order_table["barycorr"], float)
                for r in wanted[frame]:
                    key = by_label.get((round(float(r["teff"])), round(float(r["logg"]), 2), round(float(r["feh"]), 2)))
                    k = orders.get(int(r["slit"]))
                    if key is None or k is None:
                        continue
                    v0 = (float(r["rv"]) - bary[k]) / (1 + bary[k] / mv.C_KMS)
                    hot = float(r["teff"]) > mv.HOT_TEMPLATE
                    (va, ea), (vb, eb) = half_velocities(sp.wave[k], sp.flux[k], sp.err[k], *templates[key], v0, hot)
                    writer.writerow(dict(night=night, frame=frame, arm=arm_name, slit=r["slit"], name=r["name"],
                                         teff=r["teff"], snr=r["snr"], rv=r["rv"], rv_err=r["rv_err"],
                                         comb_err=r.get("comb_err", ""), rv_a=round(va, 4), err_a=round(ea, 4),
                                         rv_b=round(vb, 4), err_b=round(eb, 4)))
                handle.flush()
                print(f"{arm_name} {night} {frame}: {len(wanted[frame])} spectra", flush=True)


def group_value(values, min_pairs=MIN_PAIRS):
    """Robust sigma of normalized differences with its error and the fraction beyond 3: a dictionary."""
    z = np.asarray(values, float)
    z = z[np.isfinite(z)]
    sigma = mv.robust_sigma(z) if len(z) >= min_pairs else None
    error = mv.robust_sigma_error(z) if len(z) >= min_pairs else None
    return dict(pairs=int(len(z)), sigma=None if sigma is None else round(sigma, 3),
                sigma_err=None if error is None else round(error, 3),
                beyond_3=round(float(np.mean(np.abs(z) > 3)), 3) if len(z) else None)


def double_differences(rows):
    """Pairs of consecutive exposures of a star: ``[(hot, name, D over its error, repeat difference over its error)]``.

    ``rows`` are the rows of one arm from ``measure``. The second value is
    NaN if a half has no velocity. The repeat difference uses the velocity
    of the whole spectrum with its error and the comb drift error.
    """
    stars = {}
    for r in rows:
        stars.setdefault((r["night"], r["name"]), []).append(r)
    out = []
    for (_, name), group in stars.items():
        group.sort(key=lambda r: r["frame"])
        for x, y in zip(group[:-1], group[1:]):
            def number(r, key):
                return float(r[key]) if r.get(key) not in (None, "") else np.nan

            parts = [number(r, k) for r in (x, y) for k in ("rv_a", "err_a", "rv_b", "err_b")]
            d = (parts[0] - parts[2]) - (parts[4] - parts[6])
            e = np.sqrt(parts[1] ** 2 + parts[3] ** 2 + parts[5] ** 2 + parts[7] ** 2)
            comb = [np.nan_to_num(number(r, "comb_err")) for r in (x, y)]
            repeat = (number(x, "rv") - number(y, "rv")) / np.sqrt(
                number(x, "rv_err") ** 2 + number(y, "rv_err") ** 2 + comb[0] ** 2 + comb[1] ** 2)
            hot = max(float(x["teff"]), float(y["teff"])) > mv.HOT_TEMPLATE
            out.append((hot, name, d / e if e > 0 else np.nan, repeat))
    return out


def summary(tables, out, gaia=None):
    """Write the summary of the tables of ``measure`` to the JSON file ``out`` and return it."""
    rows = []
    for path in tables:
        with open(path, newline="") as handle:
            rows += list(csv.DictReader(handle))
    variable = None
    if gaia:
        with open(gaia, newline="") as handle:
            variable = {r["name"]: r.get("phot_variable_flag") == "VARIABLE" for r in csv.DictReader(handle)}
    report = {}
    for arm in sorted({r["arm"] for r in rows}):
        pairs = double_differences([r for r in rows if r["arm"] == arm])
        groups = {"cool templates": [p for p in pairs if not p[0]], "hot templates": [p for p in pairs if p[0]]}
        if variable is not None:
            hot = groups["hot templates"]
            groups["hot templates, Gaia variable"] = [p for p in hot if variable.get(p[1]) is True]
            groups["hot templates, not variable"] = [p for p in hot if variable.get(p[1]) is False]
        report[arm] = {name: dict(double_difference=group_value([p[2] for p in group]),
                                  repeat=group_value([p[3] for p in group if np.isfinite(p[2])]),
                                  repeat_all=group_value([p[3] for p in group]))
                       for name, group in groups.items()}
    report["_method"] = dict(block_pixels=BLOCK_PIXELS, min_pairs=MIN_PAIRS)
    Path(out).write_text(json.dumps(report, indent=1))
    for arm, entry in report.items():
        print(arm, json.dumps(entry))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    m = sub.add_parser("measure")
    m.add_argument("reduced", nargs="+")
    m.add_argument("--tables", required=True, help="directory with the tables rv_*.csv of measure_velocities.py")
    m.add_argument("--library", required=True, help="library of synthetic spectra of the velocity tables")
    m.add_argument("--arm", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--cool", type=int, default=240, help="stars with a cool template (the control)")
    m.add_argument("--chunk", default="0/1")
    s = sub.add_parser("summary")
    s.add_argument("tables", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--gaia", default=None, help="targets_gaia.csv of specforge gaia-reference (variability flag)")
    a = parser.parse_args()
    if a.command == "measure":
        measure(a.reduced, a.tables, a.library, a.arm, a.out, a.cool, tuple(int(x) for x in a.chunk.split("/")))
    else:
        summary(a.tables, a.out, a.gaia)


if __name__ == "__main__":
    main()
