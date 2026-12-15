"""Build a library of synthetic stellar spectra for the velocity templates, with Payne Zero.

Usage::

    python scripts/build_template_library.py --out LIBRARY.npz [--range 3650 9650] [--r-grid 300000]
        [--grid 4750/2.5/-0.5 ...] [--part I/N] [--air]
    python scripts/build_template_library.py --merge PART.npz [PART.npz ...] --out LIBRARY.npz

The script needs Payne Zero (https://github.com/tingyuansen/payne-zero; Ting
& Kim), a public code for one-dimensional LTE atmospheres and spectral
synthesis. It is not a dependency of this package: install it in an
environment of its own. A GPU makes the synthesis fast (about 30 s for one
spectrum of this range on one V100).

Each spectrum is the flux over the continuum of the model
(``normalized_flux`` of ``synthesize_from_labels``), on a grid with
``--r-grid`` samples per unit of ln(lambda), for one set of labels: effective
temperature, logarithm of the gravity and [M/H] (``--grid``; default
``GRID``). The alpha enhancement and the microturbulence follow from the
labels (:func:`alpha_enhancement`, :func:`microturbulence`).

A PHOENIX template (``phoenix_template`` of ``validation/measure_velocities.py``) has no
continuum of the model, and one gravity and one metallicity per temperature.
This library has giants and dwarfs, four metallicities, and stars up to
10 000 K with the true wings of their Balmer lines.
``validation/measure_velocities.py measure --library`` uses it.

Output (``numpy.savez``): ``wave`` (vacuum Angstrom, increasing), ``flux``
(templates x samples, 32 bit), ``teff``, ``logg``, ``feh``, ``alpha``,
``vmic`` and ``meta`` (a JSON string: the code, its version and the grid
density). ``--air`` says that the synthesis gives air wavelengths: the
script then converts them (Ciddor 1996, as ``specforge.core.spectrum``).
``--part I/N`` computes every N-th spectrum of the grid, starting at the
I-th: several jobs can share the work, and ``--merge`` joins their files.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

# Effective temperature, logarithm of the gravity, [M/H]: giants, subgiants, dwarfs and hot stars.
GIANTS = ((4000, 1.0), (4250, 1.5), (4500, 2.0), (4750, 2.5), (5000, 2.8), (5250, 3.2))
DWARFS = ((4500, 4.6), (5000, 4.6), (5500, 4.5), (5750, 4.4), (6000, 4.4), (6250, 4.3), (6500, 4.2))
SUBGIANTS = ((5500, 3.8), (6000, 4.0))
HOT = ((7000, 4.1), (7500, 4.1), (8000, 4.1), (9000, 4.0), (10000, 4.0))
HORIZONTAL_BRANCH = ((7500, 3.0), (8500, 3.3), (9500, 3.5))
GRID = tuple([(t, g, z) for t, g in GIANTS for z in (0.0, -0.5, -1.0, -2.0)]
             + [(t, g, z) for t, g in DWARFS for z in (0.0, -0.5, -1.0)]
             + [(t, g, z) for t, g in SUBGIANTS for z in (-0.5, -1.5)]
             + [(t, g, 0.0) for t, g in HOT] + [(t, g, -1.5) for t, g in HORIZONTAL_BRANCH])


def alpha_enhancement(feh):
    """[alpha/M] of a star of the Galaxy with this [M/H]: 0 at the solar value, 0.4 at -1 and below."""
    return float(np.clip(-0.4 * feh, 0.0, 0.4))


def microturbulence(teff, logg):
    """Microturbulence (km/s): 1.0 for dwarfs, up to 2.0 for giants of low gravity and for hot stars."""
    if teff >= 7000:
        return 2.0
    return float(np.clip(2.0 - 0.3 * (logg - 1.0), 1.0, 2.0))


def air_to_vacuum(wave_air):
    """Vacuum wavelengths (Angstrom) of air wavelengths: two iterations with the refractive index of Ciddor (1996)."""
    wave_air = np.asarray(wave_air, float)
    vac = wave_air.copy()
    for _ in range(2):
        s2 = (1e4 / vac) ** 2
        n = 1.0 + 0.05792105 / (238.0185 - s2) + 0.00167917 / (57.362 - s2)
        vac = wave_air * n
    return vac


def parse_labels(text):
    """``"4750/2.5/-0.5"`` gives ``(4750.0, 2.5, -0.5)``."""
    teff, logg, feh = (float(x) for x in text.split("/"))
    return teff, logg, feh


def _array(result, name):
    """The array ``name`` of a synthesis result: an attribute of the result or of its spectrum (tensor or array)."""
    for holder in (result, getattr(result, "spectrum", None)):
        value = getattr(holder, name, None) if holder is not None else None
        if value is None and isinstance(holder, dict):
            value = holder.get(name)
        if value is not None:
            return np.asarray(value.detach().cpu().numpy() if hasattr(value, "detach") else value, float)
    raise AttributeError(f"the synthesis result has no array '{name}'")


def synthesize(labels, wave_range, r_grid, device="auto"):
    """Return ``(wavelength in Angstrom, flux over continuum)`` of one set of labels from Payne Zero."""
    from payne_zero_synthesis import synthesize_from_labels

    teff, logg, feh = labels
    result = synthesize_from_labels(
        effective_temperature=teff, log_surface_gravity=logg, metallicity=feh,
        alpha_enhancement=alpha_enhancement(feh), microturbulence_km_s=microturbulence(teff, logg),
        wavelength_start_nm=wave_range[0] / 10.0, wavelength_end_nm=wave_range[1] / 10.0, r_grid=r_grid,
        device=device)
    return 10.0 * _array(result, "wavelength_nm"), _array(result, "normalized_flux")


def merge(parts, out):
    """Join the files of several ``--part`` jobs into one library, sorted by temperature, gravity and [M/H]."""
    data = [np.load(p, allow_pickle=False) for p in parts]
    wave = data[0]["wave"]
    for d in data[1:]:
        if len(d["wave"]) != len(wave) or not np.allclose(d["wave"], wave, rtol=1e-9):
            raise SystemExit("the parts do not have the same wavelength grid")
    keys = ("teff", "logg", "feh", "alpha", "vmic")
    columns = {k: np.concatenate([d[k] for d in data]) for k in keys}
    flux = np.concatenate([d["flux"] for d in data])
    order = np.lexsort((columns["feh"], columns["logg"], columns["teff"]))
    np.savez(out, wave=wave, flux=flux[order], meta=str(data[0]["meta"]), **{k: v[order] for k, v in columns.items()})
    print(f"{out}: {len(order)} templates, {len(wave)} samples")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", required=True)
    parser.add_argument("--range", nargs=2, type=float, default=(3650.0, 9650.0), metavar=("START", "END"))
    parser.add_argument("--r-grid", type=float, default=300000.0)
    parser.add_argument("--grid", nargs="*", default=None, help="TEFF/LOGG/FEH of each spectrum (default: GRID)")
    parser.add_argument("--part", default="0/1")
    parser.add_argument("--air", action="store_true", help="the synthesis gives air wavelengths")
    parser.add_argument("--device", default="auto")
    parser.add_argument("--merge", nargs="*", default=None)
    a = parser.parse_args()
    if a.merge:
        merge(a.merge, a.out)
        return
    grid = GRID if not a.grid else tuple(parse_labels(t) for t in a.grid)
    first, count = (int(x) for x in a.part.split("/"))
    grid = grid[first::count]
    wave, rows = None, []
    for labels in grid:
        t = time.time()
        w, f = synthesize(labels, a.range, a.r_grid, a.device)
        if a.air:
            w = air_to_vacuum(w)
        if wave is None:
            wave = w
        elif len(w) != len(wave):
            raise SystemExit("the synthesis changed its wavelength grid")
        rows.append(f.astype(np.float32))
        print(f"{labels[0]:.0f} K, log g {labels[1]:.1f}, [M/H] {labels[2]:+.1f}: {len(w)} samples, minimum "
              f"{f.min():.3f}, {time.time() - t:.0f} s", flush=True)
    try:
        from importlib.metadata import version
        code_version = version("payne-zero")
    except Exception:  # not installed as a package
        code_version = "unknown"
    teff, logg, feh = (np.array(c, float) for c in zip(*grid))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez(a.out, wave=wave, flux=np.array(rows), teff=teff, logg=logg, feh=feh,
             alpha=np.array([alpha_enhancement(z) for z in feh]),
             vmic=np.array([microturbulence(t, g) for t, g in zip(teff, logg)]),
             meta=json.dumps(dict(code="Payne Zero", version=code_version, r_grid=a.r_grid,
                                  wavelengths="vacuum", converted_from_air=bool(a.air))))
    print(f"{a.out}: {len(rows)} templates")


if __name__ == "__main__":
    main()
