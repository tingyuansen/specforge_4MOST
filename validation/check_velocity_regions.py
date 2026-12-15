"""Find the part of an arm and the template that give a velocity offset against Gaia.

Usage::

    python validation/check_velocity_regions.py REDUCED_DIR ARM --gaia GAIA/targets_gaia.csv [--cache phoenix]
        [--regions 6900-7550 7750-8100 8400-8750 8750-9500] [--templates 4500/2.5/0 5000/2.5/-0.5 ...]
        [--min-snr 30] [--stars 70] [--color 1.1]

``REDUCED_DIR`` holds the products of one night, ``ARM`` is one arm
(``LRA_RED``), and the Gaia table comes from
``specforge gaia-reference``.

A zero point error of the wavelengths gives the same velocity offset for all
stars and in all parts of an arm. An offset that depends on the star or on
the wavelength has another cause. For the targets of the arm that have a
Gaia velocity with an error below 1 km/s, no second Gaia source within 3
arcsec and a median S/N of at least ``--min-snr`` (at most ``--stars`` per
exposure), the script measures the velocity as
``validation/measure_velocities.py`` does, and with these changes:

* one template in place of the set (``--templates``: effective temperature,
  logarithm of the gravity and [Fe/H] of a PHOENIX spectrum);
* the set of templates with the continuum of the data: the template at the
  pixel size of the arm, divided by the same running percentile as the
  spectrum;
* the pixels of one wavelength region only (``--regions``), and the arm
  without the first region that has "!" before it (``!8400-8750``).

Output: for each case, the median of "velocity minus Gaia" with its error,
the number of stars and the median peak of the correlation, for the cool
stars (Gaia BP - RP of ``--color`` or more) and for the other stars.
"""

import argparse
import csv
import importlib.util
import warnings
from pathlib import Path

import numpy as np
from specforge.core.spectrum import EchelleSpectrum
from specforge.instruments import get_instrument

_spec = importlib.util.spec_from_file_location("measure_velocities", Path(__file__).with_name("measure_velocities.py"))
mv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mv)

REGIONS = ("6900-7550", "7750-8100", "8400-8750", "8750-9500", "!8400-8750")
TEMPLATES = ("4500/2.5/0", "4800/2.5/0", "5000/2.5/0", "5000/3.5/0", "5500/4.5/0", "4500/2.5/-0.5", "4800/2.5/-0.5",
             "5000/2.5/-0.5", "4800/2.5/-1.0")


def parse_region(text):
    """``"8400-8750"`` gives ``(8400.0, 8750.0, True)``; ``"!8400-8750"`` the arm without that range."""
    inside = not text.startswith("!")
    lo, hi = (float(x) for x in text.lstrip("!").split("-"))
    if not hi > lo:
        raise ValueError(f"empty region: {text}")
    return lo, hi, inside


def parse_template(text):
    """``"4800/2.5/-0.5"`` gives ``(4800, 2.5, -0.5)``."""
    teff, logg, feh = text.split("/")
    return int(teff), float(logg), float(feh)


def offset(values):
    """``dict(n, median, error, scatter)`` of velocity differences (km/s); differences above 15 km/s do not count."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v) & (np.abs(v) < 15)]
    if len(v) < 5:
        return dict(n=int(len(v)))
    scatter = 1.4826 * np.median(np.abs(v - np.median(v)))
    return dict(n=int(len(v)), median=round(float(np.median(v)), 2), error=round(float(scatter / np.sqrt(len(v))), 2),
                scatter=round(float(scatter), 2))


def gaia_velocities(path):
    """``{target name: (Gaia velocity, BP - RP)}`` of the single sources with a velocity error below 1 km/s."""
    out = {}
    with open(path, newline="") as handle:
        for r in csv.DictReader(handle):
            try:
                if float(r["radial_velocity_error"]) < 1.0 and int(r["neighbor"]) == 0:
                    out[r["name"]] = (float(r["radial_velocity"]),
                                      float(r["phot_bp_mean_mag"]) - float(r["phot_rp_mean_mag"]))
            except (ValueError, KeyError):
                pass
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reduced")
    parser.add_argument("arm")
    parser.add_argument("--gaia", required=True)
    parser.add_argument("--cache", default="phoenix")
    parser.add_argument("--regions", nargs="*", default=list(REGIONS))
    parser.add_argument("--templates", nargs="*", default=list(TEMPLATES))
    parser.add_argument("--min-snr", type=float, default=30.0)
    parser.add_argument("--stars", type=int, default=70)
    parser.add_argument("--color", type=float, default=1.1)
    a = parser.parse_args()
    arm = get_instrument("qmost").arms[a.arm]
    lo, hi = arm.wave_range
    gaia = gaia_velocities(a.gaia)
    base = [(t, *mv.phoenix_template(t, g, 0.0, (lo - 20, hi + 20), arm.resolution, a.cache)) for t, g in mv.TEMPLATES]
    cases = {"templates of measure_velocities.py": (base, None)}
    for text in a.templates:
        t, g, z = parse_template(text)
        one = mv.phoenix_template(t, g, z, (lo - 20, hi + 20), arm.resolution, a.cache)
        cases[f"template {text}"] = ([(t, *one)], None)
    paths = sorted(p for p in Path(a.reduced).glob(f"{a.arm}_*_fibers.fits") if "_stack_" not in p.name)
    if not paths:
        raise SystemExit(f"no product of {a.arm} in {a.reduced}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        pixel = float(np.nanmedian(np.abs(np.diff(EchelleSpectrum.read(paths[0]).wave, axis=1))))
    cases["templates with the continuum of the data"] = (
        [(t, *mv.data_continuum_template(t, g, 0.0, arm, a.cache, pixel)) for t, g in mv.TEMPLATES], None)
    for text in a.regions:
        label = f"without {text[1:]} A" if text.startswith("!") else f"{text} A only"
        cases[label] = (base, parse_region(text))
    results = {label: [] for label in cases}
    for path in paths:
        sp = EchelleSpectrum.read(path)
        t = sp.order_table
        names = np.char.strip(np.asarray(t["name"]).astype(str))
        good = (np.asarray(t["type"]).astype(str) == "OBJECT") & (np.asarray(t["quality"]) == 0)
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            snr = np.nanmedian(sp.flux / sp.err, axis=1)
        bary = np.asarray(t["barycorr"], float)
        picked = [k for k in np.nonzero(good & (snr >= a.min_snr))[0] if names[k] in gaia]
        picked = picked[::max(1, len(picked) // a.stars)]
        for k in picked:
            rv, color = gaia[names[k]]
            for label, (templates, region) in cases.items():
                v, _, peak, _, _ = mv.fiber_velocity(sp.wave[k], sp.flux[k], sp.err[k], templates, wave_range=region,
                                                     min_pixels=300)
                results[label].append((v + bary[k] + v * bary[k] / mv.C_KMS - rv, color, peak))
        print(f"{path.name}: {len(picked)} stars", flush=True)
    print(f"\n{a.arm}: velocity minus Gaia (km/s); median ± error (stars; scatter; median peak)")
    print(f"| Case | Cool stars (BP - RP of {a.color:g} or more) | Other stars |")
    print("|---|---|---|")
    for label, rows in results.items():
        r = np.array(rows, float).reshape(-1, 3)
        cells = []
        for pick in (r[:, 1] >= a.color, r[:, 1] < a.color):
            o = offset(r[pick, 0])
            cells.append(f"{o['median']:+.2f} ± {o['error']:.2f} ({o['n']}; {o['scatter']:.2f}; "
                         f"{np.nanmedian(r[pick, 2]):.2f})" if "median" in o else f"- ({o['n']})")
        print(f"| {label} | {cells[0]} | {cells[1]} |")


if __name__ == "__main__":
    main()
