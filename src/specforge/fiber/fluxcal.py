"""Flux-density comparisons and sensitivity fits for fiber spectra.

The comparison operator averages a flux density over wavelength intervals.
It keeps the native samples unchanged. For Gaia XP, the intervals span one
pixel of its public dispersion model (Montegriffo et al. 2023, Section 8).
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class ComparisonResponse:
    """A weighted sum of unit-area intervals at each comparison wavelength.

    Wavelengths are vacuum Angstrom. ``lower``, ``upper`` and ``weight``
    have shape (band, sample). Each sample's band weights must sum to one.
    """

    wavelength: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    weight: np.ndarray

    def __post_init__(self):
        self.wavelength = np.array(self.wavelength, dtype=float, copy=True)
        self.lower, self.upper, self.weight = [np.array(x, dtype=float, copy=True)
                                              for x in (self.lower, self.upper, self.weight)]
        w = self.wavelength
        if w.ndim != 1 or len(w) < 1 or not np.all(np.isfinite(w)) or np.any(np.diff(w) <= 0):
            raise ValueError("Comparison wavelengths must be finite and increasing.")
        shape = self.lower.shape
        if len(shape) != 2 or shape[1] != len(w) or self.upper.shape != shape or self.weight.shape != shape:
            raise ValueError("Response intervals and weights need shape (band, sample).")
        active = self.weight > 0
        if (not np.all(np.isfinite(self.weight)) or np.any(self.weight < 0)
                or not np.allclose(self.weight.sum(axis=0), 1, rtol=0, atol=1e-12)):
            raise ValueError("Response weights must be nonnegative and sum to one.")
        if (not np.all(np.isfinite(self.lower[active])) or not np.all(np.isfinite(self.upper[active]))
                or np.any(self.upper[active] <= self.lower[active])):
            raise ValueError("Active response intervals must have finite, ordered bounds.")

    def matrix(self, wavelength, valid=None):
        """Return flux-density weights and a mask of fully supported samples.

        Native pixels are constant flux-density bins bounded by midpoint
        edges. A comparison sample is rejected if any interval reaches a
        masked pixel or an input boundary. Rejected matrix rows are zero.
        The input grid can increase or decrease; it cannot have gaps or
        repeated wavelengths. Mask missing flux with ``valid``, not by
        removing its wavelength from the grid.
        """
        w = np.asarray(wavelength, dtype=float)
        if w.ndim != 1 or len(w) < 2 or not np.all(np.isfinite(w)):
            raise ValueError("Native wavelengths must be a finite one-dimensional grid.")
        delta = np.diff(w)
        if not (np.all(delta > 0) or np.all(delta < 0)):
            raise ValueError("Native wavelengths must be strictly monotonic.")
        reverse = delta[0] < 0
        good = np.ones(len(w), bool) if valid is None else np.asarray(valid, dtype=bool)
        if good.shape != w.shape:
            raise ValueError("The pixel mask must match the wavelength grid.")
        if reverse:
            w, good = w[::-1], good[::-1]
        edges = np.r_[w[0] - (w[1] - w[0]) / 2, (w[:-1] + w[1:]) / 2, w[-1] + (w[-1] - w[-2]) / 2]
        matrix = np.zeros((len(self.wavelength), len(w)))
        supported = np.ones(len(self.wavelength), bool)
        for lo, hi, weight in zip(self.lower, self.upper, self.weight):
            active = weight > 0
            # Inactive bands can have undefined dispersion at this wavelength.
            left, right = np.where(active, lo, 0), np.where(active, hi, 1)
            overlap = np.maximum(0, np.minimum(right[:, None], edges[1:])
                                 - np.maximum(left[:, None], edges[:-1]))
            supported &= ~active | ((left >= edges[0]) & (right <= edges[-1])
                                    & ~np.any((overlap > 0) & ~good, axis=1))
            matrix += weight[:, None] * overlap / (right - left)[:, None]
        matrix[~supported] = 0
        return matrix[:, ::-1] if reverse else matrix, supported


def coefficient_covariance(errors, packed_correlation):
    """Expand Gaia's lower-triangle correlations into coefficient covariance.

    Published coefficient errors already include the fitted standard
    deviation. Do not apply that factor a second time.
    """
    errors, packed = np.asarray(errors, float), np.asarray(packed_correlation, float)
    if (errors.ndim != 1 or len(errors) < 1 or np.any(errors <= 0)
            or not np.all(np.isfinite(errors)) or packed.shape != (len(errors) * (len(errors) - 1) // 2,)
            or not np.all(np.isfinite(packed)) or np.any(np.abs(packed) > 1)):
        raise ValueError("Invalid coefficient errors or packed correlations.")
    correlation = np.eye(len(errors))
    lower = np.tril_indices(len(errors), k=-1)
    correlation[lower] = packed
    correlation[(lower[1], lower[0])] = packed
    if np.linalg.eigvalsh(correlation)[0] < -1e-7:
        raise ValueError("Coefficient correlation is not positive semidefinite.")
    return errors[:, None] * correlation * errors[None, :]


def sample_reference(coefficients, errors, correlations, weighted_bases):
    """Sample independent BP and RP coefficients with their full covariance.

    ``weighted_bases`` contains each band's basis matrix, with the BP/RP
    merge weight already applied at each output sample. Units are those
    of the supplied matrices. The coefficient covariance enters both
    matrix indices; the bands are assumed independent.
    """
    if not (len(coefficients) == len(errors) == len(correlations) == len(weighted_bases)) or not len(coefficients):
        raise ValueError("One coefficient set and basis matrix are needed per band.")
    flux, covariance = None, None
    for coef, error, corr, basis in zip(coefficients, errors, correlations, weighted_bases):
        coef, basis = np.asarray(coef, float), np.asarray(basis, float)
        if (coef.ndim != 1 or basis.ndim != 2 or basis.shape[0] != len(coef)
                or not np.all(np.isfinite(coef)) or not np.all(np.isfinite(basis))):
            raise ValueError("Coefficients and basis dimensions must agree and be finite.")
        cov = coefficient_covariance(error, corr)
        if cov.shape[0] != len(coef):
            raise ValueError("Coefficient errors must match the coefficients.")
        sampled, propagated = coef @ basis, basis.T @ cov @ basis
        if flux is None:
            flux, covariance = sampled, propagated
        else:
            if sampled.shape != flux.shape:
                raise ValueError("All bands must use the same output sampling.")
            flux += sampled
            covariance += propagated
    return flux, covariance
