"""Atmospheric absorption bands: a model of their transmission, a fit to a spectrum, and the pixels outside them.

* ``fit_transmission``: a resolved atmospheric transmission model fitted to
  native spectrum samples (``measure_telluric_zero.py``). The caller chooses
  whether to apply the measured offset. The input template must resolve the
  intrinsic absorption lines, before instrumental broadening.
* ``telluric_model``: a model of one band from the HITRAN lines of
  ``specforge/data/linelists``.
* ``telluric_free_pixels``: the pixels outside the bands, for the stellar
  velocities (``measure_velocities.py``, ``check_velocity_errors.py``).

The validation scripts load this file with ``importlib`` (it is not part of
the package).
"""

from dataclasses import dataclass
from importlib import resources

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

C_KMS = 299792.458


@dataclass(frozen=True)
class TransmissionFit:
    """Atmospheric fit; velocities and errors are in km/s.

    ``parameter_covariance`` uses velocity, ln(resolving power), and
    ln(column scale). It marginalizes over the quadratic continuum.
    The tuple representation permits JSON serialization of the fit.
    """

    velocity: float
    error: float
    resolution: float
    column_scale: float
    chi2_reduced: float
    pixels: int
    rejected: int
    parameter_covariance: tuple = ()


def fit_transmission(wave, flux, err, template_wave, transmission, resolution, window,
                     vmax=8.0, clip=4.0):
    """Fit velocity, resolving power, column scale and a quadratic continuum.

    Wavelengths are vacuum Angstrom in the frame of the observatory. The
    template must have uniform log-wavelength steps and extra coverage for
    the velocity search and convolution. A positive velocity means that the
    observed wavelengths are too red. The column scale acts on the resolved
    transmission before convolution with a Gaussian line-spread function.

    Fit raw flux and its errors; do not normalize the continuum first.
    Masked samples stay excluded. The continuum coefficients are solved at
    each nonlinear step. Outlier rejection uses the larger of the stated
    noise and the robust residual scatter. The velocity error marginalizes
    over the fitted parameters and includes excess residual variance.

    Return ``None`` for insufficient coverage, a fit at a search boundary,
    or an unconstrained fit. Invalid template grids raise ``ValueError``.
    A returned fit is not proof of an absolute wavelength reference: stellar
    lines and an incorrect line-spread function can bias its velocity.
    """
    tw, trans = np.asarray(template_wave, float), np.asarray(transmission, float)
    if (tw.ndim != 1 or trans.shape != tw.shape or len(tw) < 10 or not np.all(np.isfinite(tw))
            or not np.all(tw > 0) or not np.all(np.diff(tw) > 0)
            or not np.all(np.isfinite(trans)) or np.any((trans < 0) | (trans > 1))):
        raise ValueError("The template needs increasing wavelengths and transmission in [0, 1].")
    step = np.median(np.diff(np.log(tw)))
    if not np.allclose(np.diff(np.log(tw)), step, rtol=1e-4, atol=0):
        raise ValueError("The template must have uniform log-wavelength steps.")
    lo, hi = window
    if not (0 < lo < hi and np.isfinite(resolution) and resolution > 0 and 0 < vmax < C_KMS and clip > 0):
        raise ValueError("Invalid wavelength window, resolution, velocity limit or clipping threshold.")
    # Four Gaussian sigma plus the full velocity search must lie in the template.
    margin = 4 / (0.6 * resolution * 2.3548)
    if tw[0] > lo / (1 + vmax / C_KMS) * np.exp(-margin) or tw[-1] < hi / (1 - vmax / C_KMS) * np.exp(margin):
        raise ValueError("The template does not cover the fit window and convolution margins.")
    wave, flux, err = (np.asarray(a, float) for a in (wave, flux, err))
    if wave.ndim != 1 or flux.shape != wave.shape or err.shape != wave.shape:
        raise ValueError("Spectrum arrays must be one-dimensional and have the same shape.")
    good = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & (wave > lo) & (wave < hi)
    w, f, e = wave[good], flux[good], err[good]
    if len(w) < 100 or np.ptp(w) < 0.8 * (hi - lo):
        return None
    level = np.median(f)
    if not level > 0 or np.ptp(trans) < 1e-6:
        return None
    f, e = f / level, e / level
    x = (w - (hi + lo) / 2) / ((hi - lo) / 2)
    basis = np.column_stack([np.ones(len(w)), x, x*x])
    keep = np.ones(len(w), bool)

    def residual(p):
        v, log_r, log_column = p
        broadened = gaussian_filter1d(trans ** np.exp(log_column), 1 / (np.exp(log_r) * 2.3548 * step))
        model = np.interp(w / (1 + v / C_KMS), tw, broadened)
        design = basis * model[:, None] / e[:, None]
        coef = np.linalg.lstsq(design[keep], (f / e)[keep], rcond=None)[0]
        return f / e - design @ coef

    lower = np.array([-vmax, np.log(0.6 * resolution), np.log(0.2)])
    upper = np.array([vmax, np.log(1.6 * resolution), np.log(4.0)])
    start = np.array([0.0, np.log(resolution), 0.0])
    # The last iteration only fits: the covariance must refer to the final mask.
    for iteration in range(4):
        fit = least_squares(lambda p: residual(p)[keep], start, bounds=(lower, upper), max_nfev=100)
        if not fit.success:
            return None
        z = residual(fit.x)
        if iteration == 3:
            break
        scale = max(1.0, 1.4826 * np.median(np.abs(z[keep] - np.median(z[keep]))))
        selected = keep & (np.abs(z) < clip * scale)
        if np.array_equal(selected, keep):
            break
        if selected.sum() < 100 or np.ptp(w[selected]) < 0.8 * (hi - lo):
            return None
        keep, start = selected, fit.x
    if np.any(np.minimum(fit.x - lower, upper - fit.x) < 1e-4 * (upper - lower)):
        return None
    # A pseudoinverse would report zero uncertainty for an unconstrained shift.
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    if singular[-1] < 1e-8 * singular[0] or singular[0] == 0:
        return None
    chi2 = float(np.sum(z[keep] ** 2) / (keep.sum() - 6))
    covariance = np.linalg.inv(fit.jac.T @ fit.jac)
    error = float(np.sqrt(covariance[0, 0] * max(1.0, chi2)))
    if not np.isfinite(error) or error >= vmax:
        return None
    return TransmissionFit(float(fit.x[0]), error, float(np.exp(fit.x[1])), float(np.exp(fit.x[2])),
                           chi2, int(keep.sum()), int((~keep).sum()),
                           tuple(tuple(row) for row in (covariance * max(1.0, chi2)).tolist()))


# Vacuum. The edges of a band lie between lines: a line that the edge cuts biases the cross-correlation.
TELLURIC_BANDS = {"A": (7590.0, 7700.0), "B": (6865.0, 6935.0), "W": (8925.0, 8985.5)}
TELLURIC_MOLECULE = {"A": "o2", "B": "o2", "W": "h2o"}
# The water zero-point window ends before the last shipped H2O lines.
# Stellar velocities must exclude those lines too, with a margin for their wings.
STELLAR_TELLURIC_BANDS = {**TELLURIC_BANDS, "W": (8925.0, 9005.0)}


def telluric_free_pixels(wave):
    """Return the finite pixels outside the defined telluric bands.

    ``wave`` must be vacuum Angstrom in the frame of the observatory.
    These fixed bands exclude atmospheric absorption from stellar velocity
    measurements. They do not describe every weak telluric line.
    """
    wave = np.asarray(wave)
    good = np.isfinite(wave)
    for lo, hi in STELLAR_TELLURIC_BANDS.values():
        good &= (wave <= lo) | (wave >= hi)
    return good


def telluric_model(wave, fwhm, depth=0.8, band=None):
    """Return a model telluric transmission on ``wave`` (vacuum) for a Gaussian LSF of ``fwhm`` (Angstrom).

    The strongest line has the central depth ``depth``. ``band`` selects the
    lines of one band of the shipped HITRAN line lists: the O2 A or B band, or
    the H2O band W. If ``band`` is None, the model has all O2 lines.
    """
    molecule = TELLURIC_MOLECULE.get(band, "o2")
    path = resources.files("specforge") / "data" / "linelists" / f"telluric_{molecule}_vacuum.csv"
    rows = [ln.split(",") for ln in path.read_text().splitlines()[2:]]
    lw = np.array([float(r[0]) for r in rows])
    s = np.array([float(r[1]) for r in rows])
    b = np.array([r[2] for r in rows])
    sel = np.ones(len(lw), bool) if band is None else (b == band)
    lw, s = lw[sel], s[sel]
    sig = fwhm / 2.3548
    tau = np.zeros_like(wave, dtype=float)
    scale = -np.log(1 - depth) / s.max()
    for l0, si in zip(lw, s):
        near = np.abs(wave - l0) < 6 * sig
        tau[near] += scale * si * np.exp(-0.5 * ((wave[near] - l0) / sig) ** 2)
    return np.exp(-tau)
