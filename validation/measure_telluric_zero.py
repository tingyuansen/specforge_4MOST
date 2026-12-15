"""Wavelength zero point of bright stars from the atmospheric absorption bands in their spectra.

Usage::

    python validation/measure_telluric_zero.py REDUCED_DIR [REDUCED_DIR ...] --out telluric.json
        [--arms ARM ...] [--min-snr 30]

The zero point of a product comes from the comb of the calibration fibers
and the emission lines of the sky. Both fill a fiber in another way than a
star. The atmospheric O2 bands (A at 7600 A, B at 6870 A) and the H2O band
at 8950 A are in the light of the star itself, and their laboratory
wavelengths are accurate (HITRAN). They test the zero point for starlight,
with no stellar template and no reference catalog.

For each target fiber with ``QUALITY`` 0 and a median S/N per pixel of at
least ``--min-snr``, the script fits each band that the arm covers
completely (``fit_transmission`` of ``telluric.py``): the velocity,
the resolving power, the column of the absorber and a quadratic continuum,
with a resolved model of the band from the HITRAN line list
(:func:`resolved_template`). The fit of the resolving power and of the
column matters: a band is not symmetric, and a model with the wrong line
width or depth moves the velocity (a cross-correlation with a fixed model
gave -2 km/s in the B band). The wavelengths of a product are in the frame
of the observatory, so the expected value is zero; a positive value means
that the wavelengths are too red. A value is used if its error is below
3 km/s.

Output, per arm and band: the number of spectra, the median and its error,
the robust scatter, the median formal error, the median fitted resolving
power, and the medians of the exposures with at least 5 spectra (median,
robust scatter, range). Stellar lines in a band move the value of one star;
the stars have different velocities, so the median over many stars is the
zero point.

Limits: the model has Gaussian lines of one width and the strengths of one
temperature and pressure, and the line-spread function of the fit is a
Gaussian. Compare the bands of one arm before you use a value.
"""

import argparse
import importlib.util
import json
import re
import warnings
from pathlib import Path

import numpy as np

from specforge.core.spectrum import EchelleSpectrum
from specforge.instruments import get_instrument

_spec = importlib.util.spec_from_file_location("telluric", Path(__file__).with_name("telluric.py"))
telluric = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(telluric)
TELLURIC_BANDS, telluric_model = telluric.TELLURIC_BANDS, telluric.telluric_model
fit_transmission = telluric.fit_transmission

PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
VMAX = 8.0
MAX_ERR = 3.0
C_KMS = 299792.458
INTRINSIC_FWHM = 0.07  # Angstrom: width of a resolved line of the model (pressure broadening)
PEAK_TAU = 20.0  # optical depth of the strongest line of a band in the model; the fit scales the column


def resolved_template(band, margin=40.0, step_kms=0.5):
    """Return ``(wavelengths, transmission)`` of a band before the instrument: uniform steps in log wavelength."""
    lo, hi = TELLURIC_BANDS[band]
    n = int(np.log((hi + margin) / (lo - margin)) / (step_kms / C_KMS)) + 2
    wave = (lo - margin) * np.exp(np.arange(n) * step_kms / C_KMS)
    return wave, telluric_model(wave, INTRINSIC_FWHM, depth=1.0 - np.exp(-PEAK_TAU), band=band)


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) >= 5 else None


def covered(band, wave):
    """True if the finite wavelengths of a spectrum cover the band with a margin of 10 A."""
    lo, hi = TELLURIC_BANDS[band]
    w = wave[np.isfinite(wave)]
    return len(w) > 0 and w.min() < lo - 10 and w.max() > hi + 10


def summarize(rows, min_spectra=5):
    """Statistics of ``rows`` = (exposure, velocity, error, resolving power): all spectra and the exposure medians."""
    v = np.array([r[1] for r in rows], float)
    e = np.array([r[2] for r in rows], float)
    if not len(v):
        return dict(spectra=0)
    sigma = robust_sigma(v)
    out = dict(spectra=int(len(v)), median_kms=round(float(np.median(v)), 3),
               median_error_kms=None if sigma is None else round(sigma / np.sqrt(len(v)), 3),
               robust_scatter_kms=None if sigma is None else round(sigma, 3),
               median_formal_error_kms=round(float(np.median(e)), 3))
    if len(rows[0]) > 3:
        out["median_resolving_power"] = round(float(np.median([r[3] for r in rows])))
    by = {}
    for row in rows:
        by.setdefault(row[0], []).append(row[1])
    medians = np.array([np.median(x) for x in by.values() if len(x) >= min_spectra])
    if len(medians):
        s = robust_sigma(medians)
        out["exposures"] = dict(n=int(len(medians)), median_kms=round(float(np.median(medians)), 3),
                                robust_scatter_kms=None if s is None else round(s, 3),
                                min_kms=round(float(medians.min()), 3), max_kms=round(float(medians.max()), 3))
    return out


def measure(directories, arms, min_snr):
    inst = get_instrument("qmost")
    rows, templates = {}, {}
    for d in directories:
        for path in sorted(Path(d).glob("*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if not m or "_stack_" in path.name or (arms and m["arm"] not in arms):
                continue
            arm = inst.arms[m["arm"]]
            lo, hi = arm.wave_range
            bands = [b for b, (b0, b1) in TELLURIC_BANDS.items() if lo < b0 - 10 and hi > b1 + 10]
            if not bands:
                continue
            sp = EchelleSpectrum.read(path)
            t = sp.order_table
            good = np.asarray(t["type"]).astype(str) == "OBJECT"
            if "quality" in t:
                good &= np.asarray(t["quality"]) == 0
            with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                snr = np.nanmedian(sp.flux / sp.err, axis=1)
            n = 0
            for k in np.nonzero(good & (snr >= min_snr))[0]:
                for band in bands:
                    if not covered(band, sp.wave[k]):
                        continue
                    if band not in templates:
                        templates[band] = resolved_template(band)
                    fit = fit_transmission(sp.wave[k], sp.flux[k], sp.err[k], *templates[band], arm.resolution,
                                           TELLURIC_BANDS[band], vmax=VMAX)
                    if fit is not None and fit.error < MAX_ERR:
                        exposure = f"{Path(d).name}/{m['frame']}"
                        rows.setdefault((arm.name, band), []).append((exposure, fit.velocity, fit.error,
                                                                      fit.resolution))
                        n += 1
            print(f"{path.name}: {n} values", flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directories", nargs="+")
    parser.add_argument("--out", required=True)
    parser.add_argument("--arms", nargs="*", default=None)
    parser.add_argument("--min-snr", type=float, default=30.0)
    a = parser.parse_args()
    rows = measure(a.directories, a.arms, a.min_snr)
    report = {f"{arm} {band}": summarize(r) for (arm, band), r in sorted(rows.items())}
    Path(a.out).write_text(json.dumps(report, indent=1))
    for key, entry in report.items():
        print(key, json.dumps(entry))


if __name__ == "__main__":
    main()
