"""Radial velocities of the stars in reduced 4MOST products, their repeatability and their zero point against Gaia.

Usage::

    python validation/measure_velocities.py measure REDUCED_DIR [REDUCED_DIR ...] --out rv.csv [--min-snr 5]
        [--arms ARM ...] [--chunk I/N] [--templates TEFF/LOGG ...] [--continuum data] [--library LIBRARY.npz]
    python validation/measure_velocities.py summarize rv.csv [rv2.csv ...] --out rv_summary.json [--gaia gaia.csv]

``measure`` reads every single-exposure product (``<arm>_<frame>_fibers.fits``).
For each target fiber with ``QUALITY`` 0 and a median S/N per pixel of at
least ``--min-snr``, it cross-correlates the continuum-normalized spectrum
with PHOENIX templates at the resolving power of the arm
(:func:`specforge.core.qc.ccf_shift`). The template with the highest
correlation peak gives the velocity. The atmospheric bands have zero weight, and the other
pixels have inverse-variance weights. The error of a velocity is the error of
this weighted correlation for lines of the depth of the template
(:func:`velocity_error`), divided by the line strength of the star: the
depth of its lines relative to the template (column ``strength``). The
summaries add the error of the zero point of the exposure (column
``zero_err``, from the product header); for the difference of two exposures
of one night they add only the part of that error that is independent
between the exposures (``comb_err``: ``SF DRIFT_PAIR_ERR_KMS``, in older
products the error of the comb drift), because the two exposures share the
offset between lamp and sky. The velocity is barycentric (the
correction of each fiber). One row per fiber, arm and exposure goes to the
CSV file. The templates are downloaded once into ``--cache`` (9 MB each).
``--templates`` gives another set of templates (``8600/4.0``: effective
temperature and logarithm of the gravity). With ``--continuum data`` a
template has the continuum of the data: the template at the pixel size of
the arm, divided by the same running percentile as the spectrum
(:func:`data_continuum_template`). The default continuum of a template is a
running maximum over 6 A, which removes the wings of wide lines (the Balmer
lines of hot stars) from the template but not from the spectrum.
``--library`` takes the templates from a library of synthetic spectra
(``scripts/build_template_library.py``; :func:`library_templates`) in place
of the PHOENIX spectra: giants and dwarfs of several metallicities, at the
resolving power of the arm. With ``--continuum model`` such a template keeps
the continuum of its model. The columns ``teff``, ``logg`` and ``feh`` of
the output have the labels of the template of each velocity.

``--method forward`` (with ``--library`` and ``--continuum model``) replaces
the last step of the correlation: the spectrum is not normalized, and the
model is "template times a smooth continuum" (:func:`forward_velocity`).
The correlation gives the start velocity and the five templates with the
highest peaks; the template with the smallest chi^2 gives the velocity, and
the curvature of chi^2 gives its error (column ``chi2``: the reduced chi^2
of the fit). A star hotter than 7000 K has few lines besides its hydrogen
lines, and a target with such a template is often a white dwarf or a
quasar. If the template with the highest peak is that hot, the fit does not
use the hydrogen lines, and it gives a velocity only if the other lines of
the template are detected (:func:`fiber_velocity`). Its error comes from
copies of the spectrum with added noise (:func:`noise_error`): with few
lines, chi^2 has several minima, and its curvature gives an error that is
too small. The summaries give such stars as a group of their own.

``summarize`` gives, per arm and for the arms combined:

* **Repeatability**: for a star in two consecutive exposures of one night, the
  robust scatter of the velocity difference divided by sqrt(2), in bins of
  S/N, and the robust standard deviation of the difference divided by its
  combined error (the error model in velocity; target 0.8 to 1.25). The
  key ``error_by_template`` has this value for the pairs of each group of
  templates (the hotter template of the pair; for the arms together, the
  hottest template of its arms). Each value has its statistical error from
  a bootstrap of the pairs (``normalized_sigma_err``): 80 pairs give a
  robust sigma with an error of 0.13. This test takes the velocity of a
  star as constant between the two exposures. A pulsating star (RR Lyrae,
  delta Scuti) changes its velocity by several km/s in 20 minutes. With the
  table ``targets_gaia.csv``, the key ``error_by_variability`` has the
  value of each group of templates for the targets that Gaia DR3 marks as
  variable (``phot_variable_flag``) and for the other targets with a Gaia
  source. The flag does not find all variable stars.
* **Zero point against Gaia** (with ``--gaia``): the median difference to the
  Gaia DR3 radial velocities with an error below 1 km/s, after the correction
  of Katz et al. (2023) for ``grvs_mag`` >= 11. ``--gaia`` is the table
  ``targets_gaia.csv`` of ``specforge gaia-reference`` (the Gaia
  source of each target at the epoch of the observation; targets with a
  second source within 3 arcsec are not used). With another file name, the
  script downloads the Gaia stars of each field (a cone of 1.4 degrees) into
  that file and matches them within 1 arcsec at the Gaia epoch. The key
  ``gaia_trends`` has the difference against the Gaia G magnitude, the color
  BP - RP, the slit position of the fiber and its distance from the field
  center (:func:`trend`): the median in four parts of the stars, and the
  change of a straight line over the range of the stars with its error.

* **Calibrated error model** (key ``error_model`` of each arm): the errors
  of the correlation describe the noise of the pixels. Two exposures of a
  star differ by more: the light of a star does not fill its fiber in the
  same way in each exposure, and the sky residuals of a faint star change.
  The model of the error of one velocity is
  ``sqrt((scale * fit error)^2 + floor^2)``, plus the error of the comb
  drift of its exposure. ``scale`` and ``floor`` make the robust sigma of
  the normalized differences equal to 1 in the three thirds of the pairs by
  formal error. The test: the values from the other nights give the
  normalized differences of each night (``normalized_sigma_cv``; target 0.8
  to 1.25). The values from all nights are the adopted model.
* **Method** (key ``_method``): the templates (the PHOENIX set or a library)
  and the method (correlation or forward fit) of the velocities, from the
  columns of the CSV files.
* **Arm differences** (key ``_arm_differences``): the velocity difference of
  two arms of one spectrograph for the same star in the same exposure (both
  with S/N of at least 10). The median of an exposure compares the zero points
  of the two arms; this test does not use the comb or the sky lines. The
  scatter of the stars of an exposure about that median, less their formal
  errors, is the scatter of the zero points of the single fibers.

A velocity is used in the summaries if its correlation peak is above 0.3 and
its error is finite.
"""

import argparse
import csv
import http.client
import importlib.util
import io
import json
import re
import urllib.error
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, maximum_filter1d

from specforge.core.qc import ccf_shift, continuum_normalize
from specforge.core.spectrum import EchelleSpectrum
from specforge.instruments import get_instrument

_spec = importlib.util.spec_from_file_location("telluric", Path(__file__).with_name("telluric.py"))
telluric = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(telluric)
telluric_free_pixels = telluric.telluric_free_pixels

C_KMS = 299792.458
PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
TEMPLATES = ((4000, 1.5), (4500, 2.5), (5000, 3.5), (5500, 4.5), (6000, 4.5), (6500, 4.0), (7600, 4.0))  # Teff, log g
# Groups of the template temperature for the comparison with Gaia: a zero point error is the same in all groups,
# an offset in one group is a difference between the stars and their template.
TEMPLATE_GROUPS = (("4000 to 5000 K", 3900, 5250), ("5500 to 6000 K", 5250, 6250), ("6500 and 7600 K", 6250, 1e9))
# Groups for the error model: the hottest template stands for all hotter stars, whose few and wide lines the
# correlation with a normalized template does not describe (the error of the fit is then too small).
ERROR_GROUPS = (("4000 to 6500 K", 3900, 6750), ("7000 K and hotter", 6750, 1e9))
VARIABILITY_GROUPS = (("Gaia variable", 1.0), ("not variable", 0.0))  # ``phot_variable_flag`` of Gaia DR3
FIELDS = ("night", "frame", "arm", "slit", "name", "ra", "dec", "mjd", "snr", "rv", "rv_err", "peak", "teff",
          "strength", "zero_err", "comb_err", "field_ra", "field_dec", "logg", "feh", "chi2")
FORWARD_TEMPLATES = 5  # templates with the highest correlation peaks that the forward fit compares
HOT_TEMPLATE = 6750.0  # K: a template above it is "hot" (the second group of ERROR_GROUPS)
# Hydrogen lines (vacuum Angstrom): H alpha to H12, and the Paschen lines from 8390 to 9550 A.
BALMER_LINES = (6564.61, 4862.68, 4341.68, 4102.89, 3971.20, 3890.15, 3836.47, 3799.00, 3771.70, 3751.22)
PASCHEN_LINES = (9548.59, 9231.55, 9017.38, 8865.22, 8752.88, 8667.40, 8600.75, 8547.73, 8504.82, 8469.58, 8440.28,
                 8415.63, 8394.70)
HYDROGEN_HALF_WIDTH = (30.0, 15.0)  # Angstrom on each side of a Balmer and of a Paschen line
DETECTION = 25.0  # smallest gain in chi^2 of the template over the continuum alone for a hot template
HOT_KNOT_SPACING = 60.0  # Angstrom: the continuum of the fit of a hot template follows the wings of its hydrogen lines
HOT_COPIES = 24  # copies of the spectrum of a hot star with added noise: their scatter is the error of its velocity
HOT_COPY_FAILURES = 0.25  # largest fraction of copies without a velocity; with more, the star has no velocity
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


PHOENIX_URL = "https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"


def _fetch(url, path, tries=10, timeout=300):
    """Download ``url`` to ``path``; a connection that ends early continues from its last byte.

    An incomplete download leaves no file at ``path``. ``tries`` is the number
    of attempts without any new byte.
    """
    tmp = path.with_name(path.name + ".part")
    have, size, failures = 0, None, 0
    with open(tmp, "wb") as f:
        while size is None or have < size:
            before = have
            try:
                request = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
                with urllib.request.urlopen(request, timeout=timeout) as r:
                    if have and r.status != 206:  # the server sent the whole file again
                        f.seek(0)
                        f.truncate()
                        have = 0
                    length = r.headers.get("Content-Length")
                    if size is None and length is not None:
                        size = have + int(length)
                    while True:
                        block = r.read(1 << 16)
                        if not block:
                            break
                        f.write(block)
                        have += len(block)
                if size is None:  # no length given: the answer is the file
                    break
            except urllib.error.HTTPError:  # the server has no such file: another attempt gives the same answer
                f.close()
                tmp.unlink(missing_ok=True)
                raise
            except (OSError, http.client.HTTPException):
                pass
            failures = 0 if have > before else failures + 1
            if failures >= tries:
                tmp.unlink(missing_ok=True)
                raise OSError(f"{url}: download stopped at {have} of {size} bytes")
    tmp.replace(path)


def phoenix_template(teff, logg=4.5, feh=0.0, wave_range=(4100.0, 6900.0), resolution=45000.0, cache_dir="phoenix",
                     oversample=400000.0):
    """Return a continuum-normalized PHOENIX-ACES spectrum (Husser et al. 2013) as ``(wave, flux)``.

    The wavelengths are vacuum Angstrom on a uniform grid in log wavelength
    (``oversample`` points per unit of ln lambda). The spectrum is convolved
    with a Gaussian line-spread function of resolving power ``resolution``.
    The continuum is a running maximum over about 6 A, smoothed. The source
    files are downloaded once into ``cache_dir`` (about 9 MB per spectrum).
    """
    d = Path(cache_dir)
    d.mkdir(parents=True, exist_ok=True)
    z = f"{feh:+.1f}" if feh != 0 else "-0.0"
    names = {"wave": "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits",
             "flux": f"PHOENIX-ACES-AGSS-COND-2011/Z{z}/lte{int(teff):05d}-{logg:.2f}{z}"
                     ".PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"}
    paths = {}
    for k, name in names.items():
        paths[k] = d / Path(name).name
        if not paths[k].exists():
            _fetch(PHOENIX_URL + name, paths[k])
    lo, hi = wave_range
    w = fits.getdata(paths["wave"])
    f = fits.getdata(paths["flux"]).astype(float)
    s = (w > lo - 20) & (w < hi + 20)
    w, f = w[s], f[s]
    lw = np.arange(np.log(w[0]), np.log(w[-1]), 1.0 / oversample)
    ff = gaussian_filter1d(np.interp(lw, np.log(w), f), oversample / resolution / 2.3548)
    win = int(oversample * np.log(1 + 6 / 5000.0))
    cont = gaussian_filter1d(maximum_filter1d(ff, win), win / 3)
    keep = (lw > np.log(lo)) & (lw < np.log(hi))
    return np.exp(lw[keep]), np.clip(ff / cont, 0, 1.05)[keep]


def data_continuum_template(teff, logg, feh, arm, cache, pixel, oversample=400000.0):
    """PHOENIX template whose continuum is the running percentile of the data, at the pixel size ``pixel`` (A)."""
    lo, hi = arm.wave_range
    phoenix_template(teff, logg, feh, (lo - 20, hi + 20), arm.resolution, cache)  # downloads the file if needed
    z = f"{feh:+.1f}" if feh != 0 else "-0.0"
    w = fits.getdata(Path(cache) / "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")
    f = fits.getdata(Path(cache) / f"lte{int(teff):05d}-{logg:.2f}{z}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits")
    s = (w > lo - 40) & (w < hi + 40)
    w, f = w[s], f[s].astype(float)
    lw = np.arange(np.log(w[0]), np.log(w[-1]), 1.0 / oversample)
    ff = gaussian_filter1d(np.interp(lw, np.log(w), f), oversample / arm.resolution / 2.3548)
    grid = np.arange(w[0], w[-1], pixel)
    coarse = np.interp(np.log(grid), lw, ff)
    continuum = coarse / continuum_normalize(coarse)
    keep = (lw > np.log(lo - 20)) & (lw < np.log(hi + 20))
    return np.exp(lw[keep]), (ff / np.interp(np.exp(lw), grid, continuum))[keep]


def library_templates(path, arm, continuum="template", pixel=None, oversample=400000.0):
    """Return the templates of one arm from a library of synthetic spectra, and their labels.

    ``path`` is a file of ``scripts/build_template_library.py``: spectra over
    the continuum of their model, on vacuum wavelengths. Each spectrum gets
    the resolving power of the arm (a Gaussian line-spread function).
    ``continuum`` is "template" (a running maximum over 6 A, as
    :func:`phoenix_template`), "data" (the running
    percentile of the data at the pixel size ``pixel``, as
    :func:`data_continuum_template`) or "model" (the continuum of the model:
    no change). Returns ``(templates, labels)``: a list of ``(index, wave,
    flux)`` and a dictionary from the index to ``(Teff, log g, [M/H])``.
    """
    with np.load(path, allow_pickle=False) as z:
        wave, flux = np.asarray(z["wave"], float), np.asarray(z["flux"], float)
        labels = {i: (float(t), float(g), float(m)) for i, (t, g, m) in enumerate(zip(z["teff"], z["logg"], z["feh"]))}
    lo, hi = arm.wave_range
    s = (wave > lo - 40) & (wave < hi + 40)
    if s.sum() < 1000:
        raise ValueError(f"the library {path} does not cover {arm.name}")
    lw = np.arange(np.log(wave[s][0]), np.log(wave[s][-1]), 1.0 / oversample)
    keep = (lw > np.log(lo - 20)) & (lw < np.log(hi + 20))
    out = []
    for i in range(len(flux)):
        ff = gaussian_filter1d(np.interp(lw, np.log(wave[s]), flux[i][s]), oversample / arm.resolution / 2.3548)
        if continuum == "data":
            grid = np.arange(wave[s][0], wave[s][-1], pixel)
            coarse = np.interp(np.log(grid), lw, ff)
            ff = ff / np.interp(np.exp(lw), grid, coarse / continuum_normalize(coarse))
        elif continuum == "template":
            window = int(oversample * np.log(1 + 6 / 5000.0))
            ff = ff / gaussian_filter1d(maximum_filter1d(ff, window), window / 3)
        out.append((i, np.exp(lw[keep]), np.clip(ff, 0, 1.05)[keep]))
    return out, labels


def hydrogen_free_pixels(w, v=0.0):
    """The pixels outside the hydrogen lines of a star with the velocity ``v`` (km/s): True for a pixel of the fit.

    ``w`` is in vacuum Angstrom. A Balmer line covers ``HYDROGEN_HALF_WIDTH[0]`` on each side of its center and a
    Paschen line ``HYDROGEN_HALF_WIDTH[1]``. The lines of a hot star are 60 A wide and more. A template with
    another gravity does not describe their wings, and a line at the end of an arm is not symmetric there: the
    velocity then follows the error of the wings and not the noise.
    """
    w = np.asarray(w, float)
    free = np.isfinite(w)
    for lines, half in zip((BALMER_LINES, PASCHEN_LINES), HYDROGEN_HALF_WIDTH):
        for center in lines:
            free &= np.abs(w - center * (1 + v / C_KMS)) > half
    return free


def forward_velocity(w, flux, err, clean, tw, tf, v0, half_range=40.0, knot_spacing=250.0, min_detection=0.0):
    """Velocity from a fit of "template times a smooth continuum" to a spectrum: ``(v, error, reduced chi^2)``.

    ``w``, ``flux`` and ``err`` are the pixels of the spectrum (not
    normalized) and ``clean`` marks the pixels of the fit. ``tw`` and ``tf``
    are a template over the continuum of its model, at the resolving power
    of the spectrum. The continuum is a cubic spline with one knot per
    ``knot_spacing`` Angstrom: wider than the wings of a Balmer line, so the
    lines and not the continuum give the velocity. For each trial velocity
    the coefficients of the spline come from linear least squares. chi^2 is
    scanned within ``half_range`` of the start velocity ``v0`` (steps of 4
    km/s), then in steps of 1 km/s around its minimum after the rejection of
    pixels beyond 5 robust sigma; a parabola gives the velocity. The error
    is that of a change of chi^2 by 1: the noise of the pixels. It is not
    scaled with the reduced chi^2. A template that does not match the star
    raises chi^2 (2 at S/N 10 to 20, 3 to 13 above 20), but it does so in
    the same way in every exposure of the star: with the scaled error, the
    differences of two exposures were 0.55 to 0.89 of their errors, and
    without it 0.84 to 1.23 (six LRS arms). NaN if the minimum is at an end
    of the first scan or leaves its range. With ``min_detection`` above 0,
    also NaN if the template does not lower chi^2 by this value against the
    continuum alone: the spectrum has no detected line of the template.
    """
    from scipy.interpolate import BSpline

    none = np.nan, np.nan, np.nan
    good = clean & np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(w)
    if good.sum() < 500 or not np.isfinite(v0):
        return none
    pieces = max(int(round((w[-1] - w[0]) / knot_spacing)), 1)
    knots = np.r_[[w[0]] * 4, np.linspace(w[0], w[-1], pieces + 1)[1:-1], [w[-1] + 1e-6] * 4]
    B = BSpline.design_matrix(np.clip(w, w[0], w[-1]), knots, 3).toarray()
    weight = np.where(good, 1.0 / np.where(good, err, 1.0) ** 2, 0.0)
    y = np.where(good, flux, 0.0)

    def residuals(v, weight):
        A = B * np.interp(w / (1 + v / C_KMS), tw, tf)[:, None]
        root = np.sqrt(weight)
        c = np.linalg.lstsq(A * root[:, None], y * root, rcond=None)[0]
        return (y - A @ c) * root

    def scan(center, half, step, weight):
        vs = center + np.arange(-half, half + 0.5 * step, step)
        return vs, np.array([np.sum(residuals(v, weight) ** 2) for v in vs])

    vs, c2 = scan(v0, half_range, 4.0, weight)
    j = int(np.argmin(c2))
    if j in (0, len(vs) - 1):
        return none
    z = residuals(vs[j], weight)
    sigma = 1.4826 * np.median(np.abs(z[good]))
    weight = np.where(np.abs(z) < 5.0 * max(sigma, 1.0), weight, 0.0)
    center = vs[j]
    for _ in range(3):  # the fine scan moves with its minimum
        vs, c2 = scan(center, 8.0, 1.0, weight)
        j = int(np.argmin(c2))
        if 2 <= j <= len(vs) - 3:
            break
        center = vs[j]
    else:
        return none
    if abs(vs[j] - v0) > half_range:
        return none
    a, b, c = np.polyfit(vs[j - 2:j + 3] - vs[j], c2[j - 2:j + 3], 2)
    if not a > 0:
        return none
    dof = max(int((weight > 0).sum()) - B.shape[1] - 1, 1)
    chi2_min = float(c - b**2 / (4 * a))
    if min_detection > 0:
        root = np.sqrt(weight)
        coef = np.linalg.lstsq(B * root[:, None], y * root, rcond=None)[0]
        if np.sum(((y - B @ coef) * root) ** 2) - chi2_min < min_detection:
            return none
    return float(vs[j] - b / (2 * a)), float(np.sqrt(1.0 / a)), chi2_min / dof


def noise_error(w, flux, err, clean, tw, tf, v, copies=HOT_COPIES, seed=0, **fit):
    """Error (km/s) of a velocity of :func:`forward_velocity` from copies of the spectrum with added noise.

    The error of :func:`forward_velocity` is the curvature of chi^2 at its
    minimum. This is the error if chi^2 has one minimum. A hot star has few
    lines outside its hydrogen lines, and chi^2 has several minima within a
    few km/s: the noise moves the fit from one to the next, and the
    curvature does not show this. In the HRS blue and red arms the
    velocities of copies with added noise scattered by 1.8 times the error
    of the curvature (median), and by 5 times for some stars; in the green
    arm and for cool stars the two agree.

    The function adds Gaussian noise with the errors ``err`` of the
    spectrum to its flux, ``copies`` times with a fixed ``seed``, and fits
    each copy from the velocity ``v`` (``fit``: the arguments of
    :func:`forward_velocity`, without a detection threshold). The added
    noise has the size of the noise of the spectrum, so the standard
    deviation of the velocities of the copies is the error of ``v``. NaN if
    more than ``HOT_COPY_FAILURES`` of the copies have no velocity: the fit
    does not hold the minimum.
    """
    rng = np.random.default_rng(seed)
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    sigma = np.where(good, err, 0.0)
    fit = dict(fit, min_detection=0.0)
    values = np.array([forward_velocity(w, np.where(good, flux + rng.normal(0.0, 1.0, len(flux)) * sigma, flux),
                                        err * np.sqrt(2.0), clean, tw, tf, v, **fit)[0] for _ in range(copies)])
    found = np.isfinite(values)
    if found.sum() < 3 or 1.0 - found.mean() > HOT_COPY_FAILURES:
        return np.nan
    return float(np.std(values[found], ddof=1))


def fiber_velocity(w, flux, err, templates, vmax=600.0, wave_range=None, min_pixels=500, forward=False, hot=()):
    """Return ``(rv, error, peak, teff, line strength)`` of one spectrum, without the barycentric correction.

    ``wave_range`` limits the pixels of the correlation to ``(lo, hi)`` in
    Angstrom, or with ``(lo, hi, False)`` to the pixels outside it
    (``validation/check_velocity_regions.py``); None uses the whole arm. With
    ``forward`` the velocity and its error come from
    :func:`forward_velocity` (templates over the continuum of their model),
    and a sixth value is the reduced chi^2 of that fit. ``hot`` holds the
    keys (the first value) of the templates hotter than ``HOT_TEMPLATE``. If
    the template with the highest correlation peak is one of them, the
    forward fit does not use the hydrogen lines
    (:func:`hydrogen_free_pixels`), its continuum has one knot per
    ``HOT_KNOT_SPACING`` (it follows the wings of these lines outside the
    mask), and it gives a velocity only if the other lines of the template
    are detected (``DETECTION``). A white dwarf of type DA or a quasar then
    has no velocity. The error of such a velocity is the larger one of the
    error of the fit and the scatter of copies with added noise
    (:func:`noise_error`); a star whose copies lose the minimum has no
    velocity.
    """
    f = continuum_normalize(flux)
    ok = np.isfinite(w) & np.isfinite(f) & np.isfinite(err) & (err > 0)
    if ok.sum() < 1000:
        return (np.nan, np.nan, np.nan, 0, np.nan) + ((np.nan,) if forward else ())
    raw, raw_err = flux[ok][150:-150], err[ok][150:-150]
    with np.errstate(invalid="ignore", divide="ignore"):
        en = (err * f / flux)[ok][150:-150]
    w, f = w[ok][150:-150], np.clip(f[ok][150:-150], 0, 1.2)
    clean = telluric_free_pixels(w)
    if wave_range is not None:
        inside = (w >= wave_range[0]) & (w <= wave_range[1])
        clean &= inside if (len(wave_range) < 3 or wave_range[2]) else ~inside
    if clean.sum() < min_pixels:
        return (np.nan, np.nan, np.nan, 0, np.nan) + ((np.nan,) if forward else ())
    en = np.where(clean & np.isfinite(en) & (en > 0), en, np.inf)
    # Inverse-variance weights: the noise changes along an arm by a large factor. A pixel gets at most 10 times
    # the median weight (a few pixels must not set the velocity).
    weights = 1.0 / en**2
    positive = weights[weights > 0]
    weights = np.minimum(weights, 10.0 * np.median(positive)) / np.median(positive)
    best = (np.nan, -np.inf, None)
    trials = []
    for teff, tw, tf in templates:
        v0, peak, _, _ = ccf_shift(w, f, tw, tf, vmax=vmax, dv=2.0, weights=weights)
        if np.isfinite(v0):
            trials.append((peak, v0, teff, tw, tf))
            if peak > best[1]:
                best = (v0, peak, (teff, tw, tf))
    if best[2] is None:
        return (np.nan, np.nan, np.nan, 0, np.nan) + ((np.nan,) if forward else ())
    if forward:
        # The templates with the highest peaks, each with the start velocity of the best one: the smallest chi^2.
        fits = []
        is_hot = best[2][0] in hot
        fit_pixels = clean & hydrogen_free_pixels(w, best[0]) if is_hot else clean
        for peak, _, teff, tw, tf in sorted(trials, key=lambda t: -t[0])[:FORWARD_TEMPLATES]:
            v, error, chi2 = forward_velocity(w, raw, raw_err, fit_pixels, tw, tf, best[0],
                                              **(dict(knot_spacing=HOT_KNOT_SPACING, min_detection=DETECTION)
                                                 if is_hot else {}))
            if np.isfinite(v):
                fits.append((chi2, v, error, peak, teff, tw, tf))
        if not fits:
            return np.nan, np.nan, np.nan, 0, np.nan, np.nan
        chi2, v, error, peak, teff, tw, tf = min(fits, key=lambda t: t[0])
        if is_hot:
            copies = noise_error(w, raw, raw_err, fit_pixels, tw, tf, v, knot_spacing=HOT_KNOT_SPACING)
            if not np.isfinite(copies):
                return np.nan, np.nan, np.nan, 0, np.nan, np.nan
            error = max(error, copies)
        sel = (tw > w.min() / (1 + (v + 40) / C_KMS)) & (tw < w.max() / (1 + (v - 40) / C_KMS))
        return v, error, float(peak), teff, line_strength(w, f, weights, tw[sel], tf[sel], v), chi2
    v0, peak, (teff, tw, tf) = best
    sel = (tw > w.min() / (1 + (v0 + 40) / C_KMS)) & (tw < w.max() / (1 + (v0 - 40) / C_KMS))
    v1, peak1, _, _ = ccf_shift(w / (1 + v0 / C_KMS), f, tw[sel], tf[sel], vmax=10.0, dv=0.1, weights=weights)
    if not np.isfinite(v1):
        return np.nan, np.nan, np.nan, 0, np.nan
    v = v0 + v1 + v0 * v1 / C_KMS
    strength = line_strength(w, f, weights, tw[sel], tf[sel], v)
    error = velocity_error(w, en, weights, tw[sel], tf[sel], v) / max(strength, 0.05)
    return v, error, float(peak1), teff, strength


def line_strength(w, f, weights, tw, tf, v):
    """Depth of the lines of the spectrum relative to the template at the velocity ``v`` (weighted least squares)."""
    m = np.interp(w / (1 + v / C_KMS), tw, tf)
    ok = np.isfinite(m) & np.isfinite(f) & (weights > 0)
    dm = 1.0 - m[ok]
    dm -= np.average(dm, weights=weights[ok])
    df = 1.0 - f[ok]
    df -= np.average(df, weights=weights[ok])
    den = np.sum(weights[ok] * dm**2)
    return float(np.sum(weights[ok] * dm * df) / den) if den > 0 else np.nan


def velocity_error(w, en, weights, tw, tf, v):
    """Error (km/s) of the velocity that a weighted correlation with a template gives, for lines of full depth.

    The velocity is the zero of ``sum w dM (f - M)`` with the weights ``w`` and
    the slope ``dM`` of the template in velocity, so its variance is
    ``sum (w dM)^2 err^2 / (sum w dM^2)^2``. With ``w = 1 / err^2`` this is the
    Fisher limit. The lines
    of a star are weaker or stronger than those of the template by its line
    strength: divide the result by it.
    """
    m = np.interp(w / (1 + v / C_KMS), tw, tf)
    dm = w * np.gradient(m, w) / C_KMS  # per km/s
    ok = np.isfinite(dm) & np.isfinite(en) & (weights > 0)
    den = np.sum(weights[ok] * dm[ok] ** 2)
    return float(np.sqrt(np.sum((weights[ok] * dm[ok] * en[ok]) ** 2)) / den) if den > 0 else np.inf


def measure(directories, out, min_snr, cache, arms=None, chunk=(0, 1), template_set=TEMPLATES, continuum="template",
            library=None, forward=False):
    """Measure the velocities of the products; ``chunk = (i, n)`` takes every n-th product, starting at the i-th.

    Several jobs with the chunks 0 to n - 1 of the same ``n`` cover all
    products once: give each job its own output file. ``template_set`` holds
    ``(Teff, log g)`` of the templates. ``continuum`` is "template" (the
    continuum of :func:`phoenix_template`) or "data"
    (:func:`data_continuum_template`). ``library`` is a file of synthetic
    spectra that replaces the PHOENIX templates (:func:`library_templates`;
    its continuum can also be "model").
    """
    if continuum == "model" and library is None:
        raise ValueError("the continuum of the model needs a library")
    if forward and continuum != "model":
        raise ValueError("the forward fit needs templates over the continuum of their model")
    labels = {}
    inst = get_instrument("qmost")
    templates = {}
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for d in directories:
            selected = [p for p in sorted(Path(d).glob("*_fibers.fits")) if (m := PRODUCT.match(p.name))
                        and "_stack_" not in p.name and not (arms and m["arm"] not in arms)]
            for path in selected[chunk[0]::chunk[1]]:
                m = PRODUCT.match(path.name)
                arm = inst.arms[m["arm"]]
                sp = EchelleSpectrum.read(path)
                if arm.name not in templates:
                    lo, hi = arm.wave_range
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)
                        pixel = float(np.nanmedian(np.abs(np.diff(sp.wave, axis=1))))
                    labels[arm.name] = {t: (t, g, 0.0) for t, g in template_set}
                    if library is not None:
                        templates[arm.name], labels[arm.name] = library_templates(library, arm, continuum, pixel)
                    elif continuum == "data":
                        templates[arm.name] = [(t, *data_continuum_template(t, g, 0.0, arm, cache, pixel))
                                               for t, g in template_set]
                    else:
                        templates[arm.name] = [(t, *phoenix_template(t, g, 0.0, (lo - 20, hi + 20), arm.resolution,
                                                                     cache)) for t, g in template_set]
                hot = {key for key, label in labels[arm.name].items() if label[0] > HOT_TEMPLATE}
                t = sp.order_table
                kind = np.asarray(t["type"]).astype(str)
                good = kind == "OBJECT"
                if "quality" in t:
                    good &= np.asarray(t["quality"]) == 0
                with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    snr = np.nanmedian(sp.flux / sp.err, axis=1)
                bary = np.asarray(t["barycorr"], float)
                zero_err = sp.header.get("HIERARCH SF DRIFT_APPLIED_ERR_KMS", sp.header.get("SF DRIFT_APPLIED_ERR_KMS"))
                zero_err = round(float(zero_err), 3) if zero_err is not None else ""
                # The part of the zero point error that is independent between the exposures of a block; older
                # products have only the error of the comb drift.
                comb_err = sp.header.get("HIERARCH SF DRIFT_PAIR_ERR_KMS",
                                         sp.header.get("HIERARCH SF SIMCAL_DRIFT_ERR_KMS",
                                                       sp.header.get("SF SIMCAL_DRIFT_ERR_KMS")))
                comb_err = round(float(comb_err), 3) if comb_err is not None else ""
                n = 0
                for k in np.nonzero(good & (snr >= min_snr))[0]:
                    v, e, peak, key, strength, *rest = fiber_velocity(sp.wave[k], sp.flux[k], sp.err[k],
                                                                      templates[arm.name], forward=forward, hot=hot)
                    if not np.isfinite(v):
                        continue
                    chi2 = round(float(rest[0]), 3) if rest else ""
                    teff, logg, feh = labels[arm.name][key]
                    v = v + bary[k] + v * bary[k] / C_KMS
                    writer.writerow(dict(night=Path(d).name, frame=m["frame"], arm=arm.name, slit=int(sp.orders[k]),
                                         name=str(t["name"][k]).strip(), ra=float(t["ra"][k]), dec=float(t["dec"][k]),
                                         mjd=float(sp.header.get("MJD-MID", np.nan)), snr=round(float(snr[k]), 2),
                                         rv=round(float(v), 4), rv_err=round(float(e), 4), peak=round(peak, 4),
                                         teff=int(round(teff)), logg=logg, feh=feh, chi2=chi2,
                                         strength=round(float(strength), 3), zero_err=zero_err, comb_err=comb_err,
                                         field_ra=float(sp.header.get("RA", np.nan)),
                                         field_dec=float(sp.header.get("DEC", np.nan))))
                    n += 1
                handle.flush()
                print(f"{path.name}: {n} velocities", flush=True)


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) >= 5 else None


def robust_sigma_error(x, nboot=400, seed=0):
    """Statistical error of :func:`robust_sigma` from a bootstrap of the values; None for fewer than 10 values."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 10:
        return None
    rng = np.random.default_rng(seed)
    draws = rng.choice(x, size=(nboot, len(x)))
    return float(np.std(1.4826 * np.median(np.abs(draws - np.median(draws, axis=1)[:, None]), axis=1)))


def trend(x, y, parts=4, min_values=20):
    """Return the trend of ``y`` with ``x``: medians in parts of the values, and a straight line.

    The values are sorted by ``x`` and cut into ``parts`` parts of equal
    number: each part gets ``lo`` and ``hi`` (its range of ``x``), ``n``, the
    ``median`` of ``y`` and its ``error`` (the robust scatter over the root
    of ``n``). A straight line through the values within 5 robust sigma of
    the median of ``y`` gives ``slope`` and ``slope_error`` (from the robust
    scatter about the line), and ``change``: the slope times the range of
    the central 95% of ``x``, with ``change_error``. Pairs with a NaN do not
    count. With fewer than ``min_values`` pairs, or with one value of ``x``
    only, the result has ``n`` and no trend.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    out = dict(n=int(len(x)), slope=None, slope_error=None, change=None, change_error=None, parts=[])
    if len(x) < min_values or np.ptp(x) == 0:
        return out
    for part in np.array_split(np.argsort(x, kind="stable"), parts):
        out["parts"].append(dict(lo=round(float(x[part].min()), 4), hi=round(float(x[part].max()), 4), n=int(len(part)),
                                 median=round(float(np.median(y[part])), 4),
                                 error=round(robust_sigma(y[part]) / np.sqrt(len(part)), 4)))
    keep = np.abs(y - np.median(y)) <= 5 * robust_sigma(y)
    if keep.sum() < min_values or np.ptp(x[keep]) == 0:
        return out
    slope, level = np.polyfit(x[keep], y[keep], 1)
    error = robust_sigma(y[keep] - slope * x[keep] - level) / np.sqrt(np.sum((x[keep] - x[keep].mean()) ** 2))
    span = float(np.subtract(*np.percentile(x, [97.5, 2.5])))
    out.update(slope=float(f"{slope:.4g}"), slope_error=float(f"{error:.3g}"), change=round(float(slope * span), 4),
               change_error=round(float(error * span), 4))
    return out


ERROR_SCALES = np.arange(0.8, 3.01, 0.05)
ERROR_FLOORS = np.concatenate([[0.0], np.geomspace(0.01, 2.0, 40)])


def pair_sigma(pairs, scale, floor):
    """Error of each velocity difference: ``pairs`` has the difference, the two fit errors and the two comb errors."""
    p = np.asarray(pairs, float).reshape(-1, 5)
    return np.sqrt(scale**2 * (p[:, 1] ** 2 + p[:, 2] ** 2) + 2 * floor**2 + p[:, 3] ** 2 + p[:, 4] ** 2)


def fit_error_model(pairs, min_pairs=30):
    """Return ``(scale, floor)`` of the velocity error model from pairs of exposures, or None with too few pairs.

    The pairs are sorted by their formal error and cut into three parts. The
    function takes the values of ``ERROR_SCALES`` and ``ERROR_FLOORS`` for
    which the robust sigma of the normalized differences is nearest to 1 in
    the three parts (the sum of the squared logarithms). The floor acts on
    the pairs with small errors and the scale on those with large errors.
    """
    p = np.asarray(pairs, float).reshape(-1, 5)
    p = p[np.isfinite(p).all(axis=1)]
    if len(p) < min_pairs:
        return None
    formal = np.hypot(p[:, 1], p[:, 2])
    parts = np.array_split(np.argsort(formal), 3)
    best = (np.inf, 1.0, 0.0)
    for scale in ERROR_SCALES:
        for floor in ERROR_FLOORS:
            z = p[:, 0] / pair_sigma(p, scale, floor)
            cost = 0.0
            for part in parts:
                sigma = robust_sigma(z[part])
                cost += np.log(sigma) ** 2 if sigma else np.inf
            if cost < best[0]:
                best = (cost, float(scale), float(floor))
    return best[1], best[2]


def error_model(pairs_by_night, min_pairs=30):
    """Fit the error model on all nights and test it night by night with the values from the other nights.

    ``pairs_by_night`` maps a night to its pairs (:func:`pair_sigma`).
    Returns a dictionary with ``scale``, ``floor_kms``, the number of pairs,
    the robust sigma of the normalized differences with the adopted values
    (``normalized_sigma``) and with the values of the other nights
    (``normalized_sigma_cv``); None for a missing value.
    """
    every = [p for pairs in pairs_by_night.values() for p in pairs]
    fit = fit_error_model(every, min_pairs)
    if fit is None:
        return dict(pairs=len(every), scale=None, floor_kms=None, normalized_sigma=None, normalized_sigma_cv=None)
    out = dict(pairs=len(every), scale=round(fit[0], 2), floor_kms=round(fit[1], 3))
    p = np.asarray(every, float)
    out["normalized_sigma"] = round(robust_sigma(p[:, 0] / pair_sigma(p, *fit)), 3)
    held_out = []
    for night, pairs in pairs_by_night.items():
        others = [q for n, v in pairs_by_night.items() if n != night for q in v]
        other_fit = fit_error_model(others, min_pairs)
        if other_fit is not None and len(pairs):
            q = np.asarray(pairs, float)
            held_out += list(q[:, 0] / pair_sigma(q, *other_fit))
    sigma = robust_sigma(held_out) if len(held_out) >= min_pairs else None
    out["normalized_sigma_cv"] = None if sigma is None else round(sigma, 3)
    out["pairs_cv"] = len(held_out)
    return out


def arm_differences(rows, min_snr=10.0, min_stars=5):
    """Velocity differences between the arms of one spectrograph for the same star in the same exposure.

    ``rows`` have ``night``, ``frame``, ``arm``, ``name``, ``snr``, ``rv`` and
    ``fit_err``. Returns ``{spectrograph: {"BLUE-GREEN": {...}, ...}}`` with

    * ``median_kms`` and ``median_error_kms``: all differences together;
    * ``exposure_median_kms``: median, robust scatter, minimum and maximum of
      the medians of the exposures with at least ``min_stars`` stars;
    * ``fiber_scatter_kms``: robust scatter of the differences about the
      median of their exposure, ``formal_kms`` the median formal error of a
      difference, ``normalized_sigma`` their ratio star by star, and
      ``excess_kms`` the scatter that the formal errors do not explain.
    """
    by = {}
    for r in rows:
        spec, color = r["arm"].split("_")
        by.setdefault((r["night"], r["frame"], spec, r["name"]), {})[color] = r
    report = {}
    for a, b in (("BLUE", "GREEN"), ("RED", "GREEN"), ("BLUE", "RED")):
        exposures = {}
        for (night, frame, spec, _), group in by.items():
            if a in group and b in group and min(group[a]["snr"], group[b]["snr"]) >= min_snr:
                exposures.setdefault((spec, night, frame), []).append(
                    (group[a]["rv"] - group[b]["rv"], np.hypot(group[a]["fit_err"], group[b]["fit_err"])))
        for spec in sorted({k[0] for k in exposures}):
            sets = [np.array(v) for k, v in exposures.items() if k[0] == spec]
            every = np.concatenate(sets)
            medians = np.array([np.median(x[:, 0]) for x in sets if len(x) >= min_stars])
            if len(medians):
                rest = np.concatenate([np.column_stack([x[:, 0] - np.median(x[:, 0]), x[:, 1]])
                                       for x in sets if len(x) >= min_stars])
            else:
                rest = np.zeros((0, 2))
            sigma, sigma_all = robust_sigma(rest[:, 0]), robust_sigma(every[:, 0])
            formal = float(np.median(rest[:, 1])) if len(rest) else None
            entry = dict(differences=int(len(every)), median_kms=round(float(np.median(every[:, 0])), 3),
                         median_error_kms=None if sigma_all is None else round(sigma_all / np.sqrt(len(every)), 3),
                         exposures=int(len(medians)))
            if len(medians):
                s_exp = robust_sigma(medians)
                entry["exposure_median_kms"] = dict(median=round(float(np.median(medians)), 3),
                                                    robust_sigma=None if s_exp is None else round(s_exp, 3),
                                                    min=round(float(medians.min()), 3),
                                                    max=round(float(medians.max()), 3))
            if sigma is not None:
                entry.update(fiber_scatter_kms=round(sigma, 3), formal_kms=round(formal, 3),
                             normalized_sigma=round(robust_sigma(rest[:, 0] / rest[:, 1]), 3),
                             excess_kms=round(float(np.sqrt(max(sigma**2 - formal**2, 0.0))), 3))
            report.setdefault(spec, {})[f"{a}-{b}"] = entry
    return report


def gaia_stars(fields, path):
    """Gaia DR3 stars with a radial velocity in the fields (cones of 1.4 degrees); cached in ``path`` (CSV)."""
    path = Path(path)
    if not path.exists():
        rows, header = [], None
        for ra, dec in fields:
            query = ("SELECT source_id, ra, dec, radial_velocity, radial_velocity_error, grvs_mag, phot_g_mean_mag, "
                     "rv_template_teff FROM gaiadr3.gaia_source WHERE radial_velocity IS NOT NULL AND "
                     f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, 1.4))")
            data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)).encode()
            with urllib.request.urlopen(GAIA_TAP, data=data, timeout=600) as r:
                lines = r.read().decode().splitlines()
            header = lines[0]
            rows += lines[1:]
            print(f"Gaia field {ra:.3f} {dec:.3f}: {len(lines) - 1} stars", flush=True)
        path.write_text("\n".join([header] + sorted(set(rows))) + "\n")
    return list(csv.DictReader(io.StringIO(path.read_text())))


def velocity_method(rows):
    """The templates and the method of the rows of ``measure``, as text for the summaries: ``dict(templates, fit)``.

    A row of the forward fit has a value in ``chi2``. A library has templates of several metallicities; the
    PHOENIX set has one metallicity (``feh`` 0).
    """
    def values(key):
        return {str(r.get(key, "")).strip() for r in rows} - {"", "nan"}

    library = any(abs(float(v)) > 0 for v in values("feh"))
    return dict(templates="library of synthetic spectra" if library else "PHOENIX set",
                fit="fit of template times continuum" if values("chi2") else "correlation")


def summarize(rv_csvs, out, gaia):
    rows = []
    for rv_csv in rv_csvs:
        with open(rv_csv, newline="") as handle:
            rows += [r for r in csv.DictReader(handle)
                     if float(r["peak"]) > 0.3 and np.isfinite(float(r["rv_err"]))]
    for r in rows:
        for k in ("ra", "dec", "mjd", "snr", "rv", "rv_err", "peak", "field_ra", "field_dec"):
            r[k] = float(r[k])
        # The error of one velocity: its own error and the error of the zero point of its exposure.
        zero, comb = r.get("zero_err"), r.get("comb_err")
        r["fit_err"] = r["rv_err"]
        r["rv_err"] = float(np.hypot(r["fit_err"], float(zero))) if zero not in (None, "") else r["fit_err"]
        # Two exposures of one night share the offset between lamp and sky; only the comb drift of each exposure
        # is independent. The error of a velocity difference uses this part of the zero point error.
        r["pair_err"] = float(np.hypot(r["fit_err"], float(comb))) if comb not in (None, "") else r["rv_err"]
        r["teff_max"] = float(r.get("teff") or 0)
    report = {}
    arms = sorted({r["arm"] for r in rows})
    # The arms of one spectrograph combined: the weighted mean of the arm velocities of one star and exposure. Both
    # errors are those of this mean, with its weights. Another weighting for the pair error (the inverse of its own
    # variance) gave an error that was too small for the mean that is used: with the small zero point errors of a
    # pair, the HRS arms together had 1.36 times their errors.
    combined = {}
    for r in rows:
        combined.setdefault((r["night"], r["frame"], r["arm"].split("_")[0], r["name"]), []).append(r)
    merged = []
    for (night, frame, spec, name), group in combined.items():
        if len(group) < 2:
            continue
        w = np.array([1 / max(g["rv_err"], 0.05) ** 2 for g in group])
        v = np.array([g["rv"] for g in group])
        e, ep = np.array([g["rv_err"] for g in group]), np.array([g["pair_err"] for g in group])
        merged.append(dict(group[0], arm=f"{spec}_ALL", rv=float(np.sum(w * v) / np.sum(w)),
                           rv_err=float(np.sqrt(np.sum((w * e) ** 2)) / np.sum(w)),
                           pair_err=float(np.sqrt(np.sum((w * ep) ** 2)) / np.sum(w)),
                           snr=max(g["snr"] for g in group), arm_scatter=float(np.std(v)),
                           teff_max=max(g["teff_max"] for g in group)))
    stars, by_name, variable = None, None, None
    if gaia:
        if Path(gaia).exists():
            with open(gaia, newline="") as handle:
                header = handle.readline()
        if Path(gaia).exists() and "name" in header.strip().split(","):
            # A table of specforge gaia-reference: the Gaia source of each target name.
            with open(gaia, newline="") as handle:
                table = list(csv.DictReader(handle))
            by_name = {r["name"]: r for r in table if r["radial_velocity"] not in ("", "null")}
            stars = list(by_name.values())
            if "phot_variable_flag" in header.strip().split(","):
                variable = {r["name"]: r["phot_variable_flag"] == "VARIABLE" for r in table}
        else:
            fields = sorted({(round(r["field_ra"], 2), round(r["field_dec"], 2)) for r in rows})
            stars = gaia_stars(fields, gaia)
            gra, gdec = (np.array([float(s[k]) for s in stars]) for k in ("ra", "dec"))
    for arm in arms + sorted({m["arm"] for m in merged}):
        sel = [r for r in rows + merged if r["arm"] == arm]
        by_star = {}
        for r in sel:
            by_star.setdefault((r["night"], r["name"]), []).append(r)
        diffs, pairs_by_night = [], {}
        for (night, name), group in by_star.items():
            group.sort(key=lambda r: r["mjd"])
            flag = np.nan if variable is None or name not in variable else float(variable[name])
            for a, b in zip(group[:-1], group[1:]):
                diffs.append((min(a["snr"], b["snr"]), a["rv"] - b["rv"], np.hypot(a["pair_err"], b["pair_err"]),
                              max(a["teff_max"], b["teff_max"]), flag))
                if "fit_err" in a and arm in arms:  # single arms: the fit error and the comb error are separate
                    comb = [float(np.sqrt(max(r["pair_err"] ** 2 - r["fit_err"] ** 2, 0.0))) for r in (a, b)]
                    pairs_by_night.setdefault(night, []).append((a["rv"] - b["rv"], a["fit_err"], b["fit_err"], *comb))
        d = np.array(diffs) if diffs else np.zeros((0, 5))
        entry = dict(velocities=len(sel), stars=len(by_star), pairs=len(d))
        if arm in arms:
            entry["error_model"] = error_model(pairs_by_night)
        for lo, hi in ((5, 10), (10, 20), (20, 50), (50, 1e9)):
            pick = (d[:, 0] >= lo) & (d[:, 0] < hi)
            sigma = robust_sigma(d[pick, 1])
            entry[f"repeat_kms_snr_{lo}_{hi:g}"] = dict(
                pairs=int(pick.sum()), single_epoch_sigma=None if sigma is None else round(sigma / np.sqrt(2), 3),
                median_formal_error=round(float(np.median(d[pick, 2]) / np.sqrt(2)), 3) if pick.any() else None,
                normalized_sigma=None if sigma is None else round(robust_sigma(d[pick, 1] / d[pick, 2]), 3))
        entry["normalized_sigma_all"] = robust_sigma(d[:, 1] / d[:, 2]) if len(d) else None
        entry["normalized_sigma_all_err"] = robust_sigma_error(d[:, 1] / d[:, 2]) if len(d) else None

        def group_error(pick):
            sigma = robust_sigma(d[pick, 1] / d[pick, 2])
            error = robust_sigma_error(d[pick, 1] / d[pick, 2])
            return dict(pairs=int(pick.sum()), normalized_sigma=None if sigma is None else round(sigma, 3),
                        normalized_sigma_err=None if error is None else round(error, 3),
                        single_epoch_sigma=None if sigma is None else round(robust_sigma(d[pick, 1]) / np.sqrt(2), 3))

        entry["error_by_template"] = {label: group_error((d[:, 3] >= lo) & (d[:, 3] < hi))
                                      for label, lo, hi in ERROR_GROUPS}
        if variable is not None:
            # The repeat test takes the velocity of a star as constant. A pulsating star changes its velocity
            # within minutes: the stars that Gaia DR3 marks as variable are a group of their own.
            entry["error_by_variability"] = {
                label: {name: group_error((d[:, 3] >= lo) & (d[:, 3] < hi) & (d[:, 4] == value))
                        for name, value in VARIABILITY_GROUPS}
                for label, lo, hi in ERROR_GROUPS}
        if stars is not None:
            delta, nights = [], []
            for (night, name), group in by_star.items():
                if by_name is not None:
                    star = by_name.get(name)
                    if star is None or int(star.get("neighbor", 0)):
                        continue
                else:
                    ra, dec = group[0]["ra"], group[0]["dec"]
                    sep = np.hypot((gra - ra) * np.cos(np.radians(dec)), gdec - dec) * 3600
                    j = int(np.argmin(sep))
                    if sep[j] > 1.0:
                        continue
                    star = stars[j]
                if float(star["radial_velocity_error"]) >= 1.0:
                    continue
                gv, mag = float(star["radial_velocity"]), star["grvs_mag"]
                is_dr4 = star.get("ref_epoch") not in (None, "", "null") and float(star["ref_epoch"]) >= 2017.0
                if not is_dr4 and mag not in ("", "null") and float(mag) >= 11:  # Gaia DR3: Katz et al. (2023), eq. 5
                    gv -= 0.02755 * float(mag) ** 2 - 0.55863 * float(mag) + 2.81129
                w = np.array([1 / max(g["rv_err"], 0.05) ** 2 for g in group])
                mags = [float(star[k]) if star.get(k) not in (None, "", "null") else np.nan
                        for k in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag")]
                radius = [np.hypot(((g["ra"] - g["field_ra"] + 180.0) % 360.0 - 180.0) * np.cos(np.radians(g["dec"])),
                                   g["dec"] - g["field_dec"]) for g in group]
                delta.append((float(np.sum(w * np.array([g["rv"] for g in group])) / np.sum(w)) - gv,
                              max(g["snr"] for g in group),
                              float(np.median([float(g.get("teff") or 0) for g in group])),
                              mags[0], mags[1] - mags[2], float(np.median([float(g["slit"]) for g in group])),
                              float(np.median(radius))))
                nights.append(night)
            dd = np.array(delta) if delta else np.zeros((0, 7))

            def offset(pick):
                sigma = robust_sigma(dd[pick, 0])
                return dict(stars=int(pick.sum()),
                            median_offset_kms=round(float(np.median(dd[pick, 0])), 3) if pick.any() else None,
                            robust_scatter_kms=None if sigma is None else round(sigma, 3),
                            offset_error_kms=None if sigma is None else round(sigma / np.sqrt(pick.sum()), 3))

            entry["gaia"] = offset(np.ones(len(dd), bool))
            entry["gaia_by_night"] = {n: offset(np.array(nights) == n) for n in sorted(set(nights))}
            entry["gaia_trends"] = {key: trend(dd[:, j], dd[:, 0])
                                    for j, key in enumerate(("g", "bp_rp", "slit", "radius_deg"), 3)}
            if arm in arms:  # a single arm: the offset for the stars of each template group
                entry["gaia_by_template"] = {label: offset((dd[:, 2] >= lo) & (dd[:, 2] < hi))
                                             for label, lo, hi in TEMPLATE_GROUPS}
        report[arm] = entry
    report["_arm_differences"] = arm_differences(rows)
    report["_method"] = velocity_method(rows)
    Path(out).write_text(json.dumps(report, indent=1))
    for arm, entry in report.items():
        print(arm, json.dumps(entry))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    m.add_argument("directories", nargs="+")
    m.add_argument("--out", required=True)
    m.add_argument("--min-snr", type=float, default=5.0)
    m.add_argument("--cache", default="phoenix")
    m.add_argument("--arms", nargs="*", default=None)
    m.add_argument("--chunk", default="0/1", help="I/N: every N-th product, starting at the I-th (parallel jobs)")
    m.add_argument("--templates", nargs="*", default=None, help="TEFF/LOGG of each template (default: TEMPLATES)")
    m.add_argument("--continuum", choices=("template", "data", "model"), default="template")
    m.add_argument("--library", default=None, help="library of synthetic spectra in place of the PHOENIX templates")
    m.add_argument("--method", choices=("correlation", "forward"), default="correlation")
    s = sub.add_parser("summarize")
    s.add_argument("rv_csv", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--gaia", default=None)
    a = parser.parse_args()
    if a.cmd == "measure":
        first, count = (int(x) for x in a.chunk.split("/"))
        template_set = TEMPLATES if not a.templates else tuple((int(t.split("/")[0]), float(t.split("/")[1]))
                                                               for t in a.templates)
        measure(a.directories, a.out, a.min_snr, a.cache, a.arms, (first, count), template_set, a.continuum,
                a.library, a.method == "forward")
    else:
        summarize(a.rv_csv, a.out, a.gaia)


if __name__ == "__main__":
    main()
