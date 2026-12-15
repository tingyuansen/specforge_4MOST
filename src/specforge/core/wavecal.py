"""Wavelength calibration tools: line lists, line centers, the solution of one fiber.

All wavelengths are in vacuum (Angstrom). ``vac_to_air`` and ``air_to_vac``
convert. A :class:`WaveSolution` is a Chebyshev polynomial of the row for the
wavelength of one fiber. The fiber package gives a first solution;
``identify_and_fit`` then matches the lines and fits.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources

import numpy as np
from numba import njit
from numpy.polynomial import chebyshev as C
from scipy import ndimage


C_KMS = 299792.458

# ------------------------------------------------------------------------------------
# line lists and air/vacuum conversion
# ------------------------------------------------------------------------------------
def load_linelist(name: str = "thar_vacuum.csv", wave_range=None) -> np.ndarray:
    """Read a line list from ``specforge/data/linelists``.

    Returns a structured array with the fields ``wave`` (vacuum, Angstrom),
    ``intensity`` and ``source`` (the catalog of the line). ``wave_range``
    selects a wavelength interval.
    """
    path = resources.files("specforge") / "data" / "linelists" / name
    rows = [ln.strip().split(",") for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    head, rows = rows[0], rows[1:]
    col = {k: j for j, k in enumerate(head)}
    out = np.zeros(len(rows), dtype=[("wave", "f8"), ("intensity", "f8"), ("source", "U8")])
    out["wave"] = [float(r[col["wave_vac"]]) for r in rows]
    out["intensity"] = [float(r[col["intensity"]]) for r in rows]
    out["source"] = [r[col["source"]] for r in rows]
    if wave_range is not None:
        out = out[(out["wave"] > wave_range[0]) & (out["wave"] < wave_range[1])]
    return out


def vac_to_air(wave):
    """Convert vacuum to air wavelengths (Angstrom), IAU standard (Morton 2000).

    Wavelengths below 2000 A are not changed.
    """
    w = np.asarray(wave, float)
    s2 = (1e4 / w) ** 2
    n = 1.0 + 0.0000834254 + 0.02406147 / (130.0 - s2) + 0.00015998 / (38.9 - s2)
    return np.where(w > 2000.0, w / n, w)


def air_to_vac(wave):
    """Convert air to vacuum wavelengths (Angstrom); the inverse of :func:`vac_to_air`.

    The coefficients are those of the VALD3 conversion (N. Piskunov).
    """
    w = np.asarray(wave, float)
    s2 = (1e4 / w) ** 2
    n = (1.0 + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - s2)
         + 0.0001599740894897 / (38.92568793293 - s2))
    return np.where(w > 2000.0, w * n, w)


def linelist_for_resolution(linelist, resolution, purity=0.8, window=2.0):
    """Return the arc lines as they appear at the resolving power ``resolution``.

    The function replaces each catalog line by the intensity-weighted centroid
    of all lines within ``window`` FWHM (Gaussian LSF weights). It drops a line
    if it contributes less than ``purity`` of its blend. It compares
    intensities only within the same source catalog.
    """
    w, inten, src = linelist["wave"], np.maximum(linelist["intensity"], 1e-3), linelist["source"]
    o = np.argsort(w)
    w, inten, src = w[o], inten[o], src[o]
    keep, cen = [], []
    for i in range(len(w)):
        fwhm = w[i] / resolution
        lo, hi = np.searchsorted(w, [w[i] - window * fwhm, w[i] + window * fwhm])
        sl = slice(lo, hi)
        same = src[sl] == src[i]
        g = np.exp(-4 * np.log(2) * ((w[sl] - w[i]) / fwhm) ** 2) * inten[sl] * same
        if inten[i] / g.sum() >= purity:
            keep.append(i)
            cen.append(np.sum(g * w[sl]) / g.sum())
    out = linelist[o][keep].copy()
    out["wave"] = np.array(cen)
    return out

# ------------------------------------------------------------------------------------
# line detection
# ------------------------------------------------------------------------------------
@njit(cache=True)
def _fit_gauss(y, f, w, mu0, sig0):
    """Gauss-Newton fit of ``a + b exp(-(y - mu)^2 / 2 s^2)`` with weights ``w``.

    Returns ``mu, s, b, a, err_mu, ok``. The fit fails (``ok`` False) if the
    width leaves 0.3-10 pixels, the amplitude is not positive, or the center
    moves more than 3 pixels.
    """
    a = np.min(f)
    b = np.max(f) - a
    mu, s = mu0, sig0
    n = len(y)
    J = np.zeros((n, 4))
    for it in range(30):
        g = np.exp(-0.5 * ((y - mu) / s) ** 2)
        model = a + b * g
        r = f - model
        J[:, 0] = 1.0
        J[:, 1] = g
        J[:, 2] = b * g * (y - mu) / s**2
        J[:, 3] = b * g * (y - mu) ** 2 / s**3
        A = np.zeros((4, 4))
        rhs = np.zeros(4)
        for i in range(n):
            for p in range(4):
                rhs[p] += w[i] * J[i, p] * r[i]
                for q in range(4):
                    A[p, q] += w[i] * J[i, p] * J[i, q]
        for p in range(4):
            A[p, p] *= 1.0 + 1e-6
        try:
            d = np.linalg.solve(A, rhs)
        except Exception:
            return mu, s, b, a, np.inf, False
        a += d[0]
        b += d[1]
        mu += d[2]
        s += d[3]
        if s <= 0.3 or s > 10 or b <= 0 or abs(mu - mu0) > 3:
            return mu, s, b, a, np.inf, False
        if abs(d[2]) < 1e-5 and abs(d[3]) < 1e-5:
            break
    try:
        cov = np.linalg.inv(A)
        err = np.sqrt(max(cov[2, 2], 0.0))
    except Exception:
        err = np.inf
    return mu, s, b, a, err, True


def find_lines(flux, var, nsigma=6.0, halfwin=5, sigma_guess=1.5, max_lines=None):
    """Detect emission lines in a 1D arc spectrum and fit their centers.

    A candidate is a local maximum more than ``nsigma`` above a smooth
    background (running minimum, then running median). Each candidate gets a
    Gaussian fit over +-``halfwin`` pixels. Returns a structured array
    (``pix``, ``err``, ``sigma``, ``amp``, ``snr``) sorted by decreasing
    amplitude, with at most ``max_lines`` entries.
    """
    flux = np.asarray(flux, float)
    var = np.asarray(var, float)
    bg = ndimage.minimum_filter1d(flux, 25, mode="nearest")
    bg = ndimage.median_filter(bg, 51, mode="nearest")
    f = flux - bg
    sig = np.sqrt(np.maximum(var, 1e-6))
    snr = f / sig
    m = (snr[1:-1] > nsigma) & (f[1:-1] >= f[:-2]) & (f[1:-1] > f[2:])
    cand = np.nonzero(m)[0] + 1
    out = []
    n = len(f)
    for c in cand:
        lo, hi = max(c - halfwin, 0), min(c + halfwin + 1, n)
        if hi - lo < 6:
            continue
        yy = np.arange(lo, hi, dtype=float)
        mu, s, b, a, err, ok = _fit_gauss(yy, flux[lo:hi], 1.0 / sig[lo:hi] ** 2, float(c), sigma_guess)
        if not ok or not np.isfinite(err) or err > 0.5:
            continue
        out.append((mu, err, s, b, b / sig[c]))
    arr = np.array(out, dtype=[("pix", "f8"), ("err", "f8"), ("sigma", "f8"), ("amp", "f8"), ("snr", "f8")])
    if len(arr) == 0:
        return arr
    # Remove duplicates (two candidates that converge on the same line).
    arr = arr[np.argsort(arr["pix"])]
    keep = np.ones(len(arr), bool)
    keep[1:] = np.diff(arr["pix"]) > 0.5
    arr = arr[keep]
    arr = arr[np.argsort(-arr["amp"])]
    if max_lines is not None:
        arr = arr[:max_lines]
    return arr

# ------------------------------------------------------------------------------------
# solution of one fiber
# ------------------------------------------------------------------------------------
@dataclass
class WaveSolution:
    """Wavelength solution of one fiber: a Chebyshev polynomial of the row."""

    coef: np.ndarray  # Chebyshev coefficients of the wavelength
    ny: int  # number of rows
    rms_pix: float = np.nan  # rms of the line residuals (pixels)
    rms_kms: float = np.nan  # rms of the line residuals (km/s)
    nlines: int = 0  # number of lines in the fit
    lines: np.ndarray = None  # fitted lines: pix, wave, resid_pix

    def wavelength(self, y):
        """Vacuum wavelength at the (possibly fractional) rows ``y``."""
        return C.chebval(2.0 * np.asarray(y, float) / (self.ny - 1) - 1.0, self.coef)

    def dispersion(self, y, dy=0.5):
        """Angstrom per row at the rows ``y``."""
        return (self.wavelength(np.asarray(y) + dy) - self.wavelength(np.asarray(y) - dy)) / (2 * dy)


def identify_and_fit(det, model0, ny, linelist, deg, exclude=None, min_lines=20) -> WaveSolution:
    """Match the detected lines of one fiber to the line list and fit its wavelength solution.

    ``det`` holds the lines of the fiber (:func:`find_lines`) and
    ``model0(y)`` gives a first vacuum wavelength at the rows ``y``. The fit
    is a Chebyshev polynomial of degree ``deg``.

    The fit iterates. In each iteration a detected line is matched to the
    nearest catalog line if the distance is less than the tolerance and no
    second catalog line is near (blend guard). The first two iterations use
    a degree of at most 3. The tolerance starts at 2.5 pixels and decreases
    to 4x the rms (minimum 0.25 pixels).

    ``exclude`` is an optional array of catalog wavelengths. After the
    identification has converged, these lines leave the fit and the fit
    iterates again. They still count as neighbors in the blend guard.
    ``min_lines`` is the minimum number of matches in each iteration. A
    confirmed fiber solution can use fewer lines after blend removal.
    """
    cat = np.sort(linelist["wave"])
    pix = np.asarray(det["pix"], float)
    yh = 2.0 * pix / (ny - 1) - 1.0
    lam = model0(pix)
    disp = np.abs(model0(pix + 0.5) - model0(pix - 0.5))
    fwhm = 2.3548 * np.median(det["sigma"]) * disp

    tol_pix = 2.5
    sol = None
    excl, it_excl = None, 0  # the excluded lines leave the fit after the identification has converged
    for it in range(16):
        # Nearest catalog line of each detected line.
        j = np.clip(np.searchsorted(cat, lam), 1, len(cat) - 1)
        left, right = cat[j - 1], cat[j]
        near = np.where(np.abs(lam - left) < np.abs(lam - right), left, right)
        d = (lam - near) / disp
        # Distance to the second-nearest catalog line (guard against blends and ambiguity).
        second = np.minimum(np.abs(lam - np.where(near == left, cat[np.maximum(j - 2, 0)], left)),
                            np.abs(lam - np.where(near == right, cat[np.minimum(j + 1, len(cat) - 1)], right)))
        unique = second > np.maximum(2.0 * tol_pix * disp, 1.2 * fwhm)
        sel = (np.abs(d) < tol_pix) & unique
        if excl is not None:
            sel &= ~np.isin(near, excl)
        if sel.sum() < min_lines:
            raise RuntimeError(f"wavelength identification failed ({sel.sum()} matches)")
        dy = deg if it >= 2 else min(deg, 3)
        A = C.chebvander(yh[sel], dy)
        target = near[sel]
        good = np.ones(sel.sum(), bool)
        for _ in range(5):  # sigma clipping
            c, *_ = np.linalg.lstsq(A[good], target[good], rcond=None)
            res_pix = (target - A @ c) / disp[sel]
            s = 1.4826 * np.median(np.abs(res_pix[good]))
            newgood = np.abs(res_pix) < max(3.0 * s, 0.02)
            if newgood.sum() == good.sum():
                break
            good = newgood
        sol = WaveSolution(coef=c, ny=ny)
        lam = sol.wavelength(pix)
        disp = np.abs(sol.dispersion(pix))
        rms = float(np.std(res_pix[good]))
        new_tol = max(4.0 * rms, 0.25)
        stable = it >= 3 and abs(new_tol - tol_pix) < 0.02
        if excl is None and (stable or it == 11):
            if exclude is None:
                break
            excl, it_excl = exclude, it
        elif excl is not None and (stable or it == it_excl + 4):
            break
        # During the low-degree iterations, decrease the tolerance by at most 30% per step.
        tol_pix = new_tol if it >= 2 else min(tol_pix, max(tol_pix * 0.7, new_tol))

    idx = np.nonzero(sel)[0][good]
    vel = (near[idx] - A[good] @ c) / near[idx] * C_KMS
    lines = np.zeros(len(idx), dtype=[("pix", "f8"), ("wave", "f8"), ("resid_pix", "f8")])
    lines["pix"], lines["wave"], lines["resid_pix"] = pix[idx], near[idx], res_pix[good]
    sol.rms_pix = float(np.std(res_pix[good]))
    sol.rms_kms = float(np.std(vel))
    sol.nlines = int(len(idx))
    sol.lines = lines
    return sol
