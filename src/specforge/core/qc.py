"""Quality-control tools for reduced spectra (the targets are in ``README.md``).

* ``continuum_normalize`` and ``ccf_shift``: the continuum of a spectrum and
  the weighted cross-correlation of a spectrum with a template.
* ``applied_drift``: the zero point that a product has applied (header).

The velocity templates and the atmospheric bands of the validation are in
``validation/`` (``measure_velocities.py``, ``telluric.py``).
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import median_filter, percentile_filter
from scipy.signal import correlate

from .wavecal import C_KMS


def continuum_normalize(flux, width=301, q=90):
    """Divide ``flux`` by a running ``q``-th percentile over ``width`` pixels (rough continuum).

    Invalid pixels (NaN) stay NaN. (A value of 0 there would be a deep line at
    a fixed pixel: the masked rows of two exposures of one fiber would pull
    their velocity difference toward 0.)
    """
    good = np.isfinite(flux)
    f = np.where(good, flux, 0.0)
    c = percentile_filter(median_filter(f, 9, mode="nearest"), q, size=width, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(good & (c > 0), f / c, np.nan)


def ccf_shift(wave, flux, twave, tflux, vmax=30.0, dv=0.1, weights=None):
    """Return the velocity shift (km/s) of ``flux`` relative to the template ``tflux``.

    Both spectra must be continuum normalized (absorption lines < 1). The
    function interpolates both onto one grid, uniform in log wavelength with
    step ``dv``, and finds the peak of their weighted correlation coefficient
    (FFT) within +-``vmax``. The template mean and variance are computed on
    the observed window at each shift. This prevents changing line power at
    the window edges from moving the peak. Only data covered by the template
    at every trial shift enter. Returns ``(v, ccf_peak, v_grid, ccf)``.
    ``v > 0`` means a redshift. A constant spectrum gives no measurement.
    """
    wave, flux = np.asarray(wave), np.asarray(flux)
    twave, tflux = np.asarray(twave), np.asarray(tflux)
    wt = np.ones_like(flux) if weights is None else np.asarray(weights)
    good_template = np.isfinite(twave) & (twave > 0) & np.isfinite(tflux)
    if good_template.sum() < 2:
        return np.nan, np.nan, None, None
    to = np.argsort(twave[good_template])
    twave, tflux = twave[good_template][to], tflux[good_template][to]
    ok = (np.isfinite(wave) & np.isfinite(flux) & np.isfinite(wt) & (wt >= 0)
          & (wave > twave[0] * (1 + vmax / C_KMS)) & (wave < twave[-1] * (1 - vmax / C_KMS)))
    if ok.sum() < 100:
        return np.nan, np.nan, None, None
    w, f = wave[ok], 1.0 - flux[ok]
    wt = wt[ok]
    o = np.argsort(w)  # an order can run toward decreasing wavelength
    w, f, wt = w[o], f[o], wt[o]
    step = np.log1p(dv / C_KMS)
    nlag = int(np.ceil(vmax / dv))
    lw = np.arange(np.log(w[0]), np.log(w[-1]), step)
    if len(lw) < 50:
        return np.nan, np.nan, None, None
    a = np.interp(lw, np.log(w), f)
    wg = np.interp(lw, np.log(w), wt)
    sw = np.sum(wg)
    if sw <= 0:
        return np.nan, np.nan, None, None
    a -= np.sum(wg * a) / sw
    avar = np.sum(wg * a**2)
    if avar <= np.finfo(float).eps * sw:
        return np.nan, np.nan, None, None
    lt = np.arange(lw[0] - nlag * step, lw[-1] + (nlag + 0.5) * step, step)[: len(lw) + 2 * nlag]
    t = np.interp(lt, np.log(twave), 1.0 - tflux)
    # cc[k] = sum a(lw) t(lw - v_k): the template shifted to the velocity v_k.
    cc = correlate(t, wg * a, mode="valid", method="fft")[::-1]
    if weights is None:
        # Uniform weights need only two rolling sums, not two more FFTs.
        def window_sum(values):
            total = np.concatenate(([0.0], np.cumsum(values)))
            return (total[len(a):] - total[:-len(a)])[::-1]
        tsum, tsq = window_sum(t), window_sum(t**2)
    else:
        tsum = correlate(t, wg, mode="valid", method="fft")[::-1]
        tsq = correlate(t**2, wg, mode="valid", method="fft")[::-1]
    tvar = tsq - tsum**2 / sw
    valid = tvar > np.finfo(float).eps * sw
    if not valid.any():
        return np.nan, np.nan, None, None
    cc = np.where(valid, cc / np.sqrt(avar * np.where(valid, tvar, 1.0)), -np.inf)
    vs = (np.arange(len(cc)) - nlag) * dv
    j = int(np.argmax(cc))
    if 0 < j < len(cc) - 1 and np.isfinite(cc[j - 1:j + 2]).all():
        den = cc[j - 1] - 2 * cc[j] + cc[j + 1]
        off = 0.5 * (cc[j - 1] - cc[j + 1]) / den if den != 0 else 0.0
    else:
        off = 0.0
    return vs[j] + off * dv, cc[j], vs, cc


# ------------------------------------------------------------------------------------
# applied zero point
# ------------------------------------------------------------------------------------
def applied_drift(header):
    """Return the applied zero point of a product, its error (km/s), and its source.

    A product has ``SF DRIFT_APPLIED_KMS``, its error and ``SF DRIFT_SOURCE``
    (``COMB+SKY``, ``COMB``, ``SKY`` or ``ARC``). A header without a value
    gives NaN and ``UNKNOWN``.
    """
    return (float(header.get("SF DRIFT_APPLIED_KMS", np.nan)), float(header.get("SF DRIFT_APPLIED_ERR_KMS", np.nan)),
            str(header.get("SF DRIFT_SOURCE", "UNKNOWN")))
