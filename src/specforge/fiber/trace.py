"""Fiber tracing and the spatial profile of the fibers.

A :class:`FiberTraceSet` stores, for each fiber, the center and the Gaussian
width (sigma) of its spatial profile, as Chebyshev polynomials of the row.
Images are ``[spectral row, spatial column]`` in electrons.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from astropy.io import fits
from numpy.polynomial import chebyshev as C
from scipy import ndimage


@dataclass
class FiberTraceSet:
    """Center and Gaussian width of every fiber trace."""

    ny: int
    nx: int
    center_coef: np.ndarray  # (nfiber, deg+1) Chebyshev coefficients in yhat
    sigma_coef: np.ndarray  # (nfiber, deg+1)
    fiber_id: np.ndarray = None  # instrument fiber number of each trace (-1: unknown)
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.fiber_id is None:
            self.fiber_id = np.full(len(self.center_coef), -1, int)

    @property
    def nfiber(self):
        """Number of traced fibers."""
        return len(self.center_coef)

    def _yhat(self, y):
        return 2.0 * np.asarray(y, float) / (self.ny - 1) - 1.0

    def center(self, i, y):
        """Center of fiber ``i`` at the rows ``y`` (pixels)."""
        return C.chebval(self._yhat(y), self.center_coef[i])

    def sigma(self, i, y):
        """Profile width (sigma) of fiber ``i`` at the rows ``y`` (pixels)."""
        return C.chebval(self._yhat(y), self.sigma_coef[i])

    def centers(self, y):
        """Centers of all fibers at the rows ``y``; shape (nfiber, len(y))."""
        return C.chebval(self._yhat(y), self.center_coef.T)

    def sigmas(self, y):
        """Gaussian widths of all fibers at the rows ``y``; shape (nfiber, len(y))."""
        return C.chebval(self._yhat(y), self.sigma_coef.T)

    def shifted(self, dx):
        """A copy with all centers moved by ``dx`` pixels across the slit."""
        coef = self.center_coef.copy()
        coef[:, 0] += dx
        return FiberTraceSet(self.ny, self.nx, coef, self.sigma_coef.copy(), self.fiber_id.copy(), dict(self.meta))

    def to_hdu(self, name="FIBTRACE"):
        """Return the fiber traces as a FITS table."""
        hdu = fits.BinTableHDU.from_columns([
            fits.Column("CENTER", f"{self.center_coef.shape[1]}D", array=self.center_coef),
            fits.Column("SIGMA", f"{self.sigma_coef.shape[1]}D", array=self.sigma_coef),
            fits.Column("FIBER", "J", array=self.fiber_id),
        ], name=name)
        hdu.header["NY"], hdu.header["NX"] = self.ny, self.nx
        return hdu

    @classmethod
    def from_hdu(cls, hdu):
        """Read the fiber traces from a FITS table written by ``to_hdu``."""
        d = hdu.data
        return cls(hdu.header["NY"], hdu.header["NX"], np.array(d["CENTER"]), np.array(d["SIGMA"]),
                   np.array(d["FIBER"]))


def _peaks_1d(p, min_sep, thresh):
    """Sub-pixel positions of the local maxima above ``thresh``, at least ``min_sep`` apart."""
    m = (p[1:-1] > p[:-2]) & (p[1:-1] >= p[2:]) & (p[1:-1] > thresh)
    idx = np.nonzero(m)[0] + 1
    # Keep the highest peak within min_sep.
    order = np.argsort(-p[idx])
    keep = []
    taken = np.zeros(len(p), bool)
    for j in idx[order]:
        if not taken[max(j - min_sep, 0):j + min_sep + 1].any():
            keep.append(j)
            taken[j] = True
    keep = np.sort(np.array(keep, int))
    a, b, c = p[keep - 1], p[keep], p[keep + 1]
    den = a - 2 * b + c
    off = np.where(den != 0, 0.5 * (a - c) / den, 0.0)
    return keep + np.clip(off, -0.5, 0.5)


def trace_fibers(flat, min_sep, rel_thresh=0.08, step=16, halfwin=8, deg=5, deg_fiber=5,
                 min_coverage=0.6, verbose=False) -> FiberTraceSet:
    """Trace every fiber on a fiber flat.

    The function finds the peaks of background-subtracted spatial cuts in the
    central row band, and follows each peak up and down the detector. It
    measures the center and the width in each band. Then it models
    center(row, fiber) and width(row, fiber) jointly as 2D Chebyshev
    polynomials of the row and of the seed position of the fiber, plus a
    constant offset per fiber (the fibers are not perfectly regular on the slit).

    ``min_sep`` is the smallest distance of two traces (pixels). On a dense
    slit the wings of the neighbors reach into a centroid window: a faint
    fiber then moves toward its brighter neighbor, and a curved trace is
    lost. The center and the width therefore come from the three pixels at
    the local maximum (a parabola in the logarithm, exact for a Gaussian
    core).
    """
    ny, nx = flat.shape
    rows = np.arange(halfwin, ny - halfwin, step)
    band = np.stack([np.median(flat[r - halfwin:r + halfwin], axis=0) for r in rows])
    bg = ndimage.minimum_filter1d(band, 4 * min_sep, axis=1)
    bg = ndimage.uniform_filter1d(bg, 4 * min_sep, axis=1)
    sig = band - bg
    k0 = len(rows) // 2
    level = np.percentile(sig[k0], 99)
    seeds = _peaks_1d(ndimage.gaussian_filter1d(sig[k0], 1.0), min_sep, rel_thresh * level)
    nb = len(rows)
    pos = np.full((len(seeds), nb), np.nan)
    wid = np.full((len(seeds), nb), np.nan)

    def refine(prof, x0):
        j0 = int(round(x0))
        lo, hi = max(j0 - 2, 1), min(j0 + 3, nx - 1)
        if hi <= lo:
            return np.nan, np.nan
        j = lo + int(np.argmax(prof[lo:hi]))
        if min(prof[j - 1], prof[j], prof[j + 1]) <= 0:
            return np.nan, np.nan
        la, lb, lc = np.log(prof[j - 1:j + 2])
        curv = la - 2 * lb + lc
        if curv >= 0:
            return np.nan, np.nan
        return j + float(np.clip(0.5 * (la - lc) / curv, -0.5, 0.5)), np.sqrt(-1.0 / curv)

    for j, x0 in enumerate(seeds):
        for direction in (+1, -1):
            x = x0
            k = k0 if direction > 0 else k0 - 1
            miss = 0
            while 0 <= k < nb and miss < 4:
                c, s = refine(sig[k], x)
                if np.isfinite(c) and abs(c - x) < 2.0 and sig[k, int(round(c))] > 0.3 * rel_thresh * level:
                    pos[j, k], wid[j, k] = c, s
                    x = c
                    miss = 0
                else:
                    miss += 1
                k += direction
    good = np.isfinite(pos).sum(axis=1) >= min_coverage * nb
    pos, wid, seeds = pos[good], wid[good], seeds[good]
    order = np.argsort(seeds)
    pos, wid, seeds = pos[order], wid[order], seeds[order]
    # The widths of three pixels are rough; refine_profiles replaces them with Gaussian fits.
    yhat = 2.0 * rows / (ny - 1) - 1.0
    shat = 2.0 * (seeds - seeds.min()) / max(seeds.max() - seeds.min(), 1) - 1.0
    coefs = []
    for Z in (pos, wid):
        Y, S = np.meshgrid(yhat, shat)
        ok = np.isfinite(Z)
        y, s_, z = Y[ok], S[ok], Z[ok]
        m = np.ones(len(z), bool)
        for _ in range(5):
            V = C.chebvander2d(y[m], s_[m], [deg, deg_fiber])
            c, *_ = np.linalg.lstsq(V, z[m], rcond=None)
            res = z - C.chebvander2d(y, s_, [deg, deg_fiber]) @ c
            m = np.abs(res) < 5 * 1.4826 * np.median(np.abs(res[m])) + 0.02
        coefs.append(c.reshape(deg + 1, deg_fiber + 1))
    # 1D coefficients of each fiber from the 2D model, plus a constant offset per fiber.
    cen = np.array([C.chebval(sh, coefs[0].T) for sh in shat])
    sgm = np.array([C.chebval(sh, coefs[1].T) for sh in shat])
    for j in range(len(seeds)):
        ok = np.isfinite(pos[j])
        cen[j, 0] += np.median(pos[j, ok] - C.chebval(yhat[ok], cen[j]))
    ts = FiberTraceSet(ny, nx, cen, sgm, meta=dict(seed_x=seeds, rms=float(np.nanstd(pos - np.array(
        [C.chebval(yhat, c) for c in cen])))))
    if verbose:
        print(f"traced {ts.nfiber} fibers, center rms {ts.meta['rms']:.3f} px")
    return ts


def refine_profiles(flat, traces: FiberTraceSet, max_halfwidth, step=32, halfwin=16, deg=4):
    """Measure the Gaussian center and width of every fiber on the flat, and refit the traces.

    In bands of ``step`` rows, a parabola fit to the logarithm of the profile
    core gives the center and width. A Chebyshev polynomial of degree ``deg``
    (with sigma clipping) then models each fiber. The fit uses the pixels
    within 3 sigma and within ``max_halfwidth`` pixels (below half the fiber
    pitch) of the center: on a dense slit a window of 3 sigma contains the
    flank of a brighter neighbor.
    """
    ny, nx = flat.shape
    rows = np.arange(halfwin, ny - halfwin, step)
    xs = np.arange(nx, dtype=float)
    C_ = np.full((traces.nfiber, len(rows)), np.nan)
    S_ = np.full((traces.nfiber, len(rows)), np.nan)
    for k, r in enumerate(rows):
        prof = np.median(flat[r - halfwin:r + halfwin], axis=0)
        c0, s0 = traces.centers(r), traces.sigmas(r)
        for j in range(traces.nfiber):
            w = min(3 * s0[j], max_halfwidth)
            lo, hi = int(max(c0[j] - w, 0)), int(min(c0[j] + w + 1, nx))
            x, f = xs[lo:hi], prof[lo:hi]
            if len(x) < 5 or f.max() <= 0:
                continue
            # Gaussian fit as a parabola in log(flux), on the core of the profile.
            # Whole pixels at the window edge can be nearer to the neighbor.
            core = (f > 0.3 * f.max()) & (np.abs(x - c0[j]) <= max_halfwidth)
            if core.sum() < 3:
                continue
            p = np.polyfit(x[core] - c0[j], np.log(f[core]), 2)
            if p[0] >= 0:
                continue
            C_[j, k] = c0[j] - p[1] / (2 * p[0])
            S_[j, k] = np.sqrt(-1 / (2 * p[0]))
    yhat = 2.0 * rows / (ny - 1) - 1.0
    cen, sgm = traces.center_coef.copy(), traces.sigma_coef.copy()
    for j in range(traces.nfiber):
        for Z, out in ((C_[j], cen), (S_[j], sgm)):
            ok = np.isfinite(Z)
            if ok.sum() > deg + 3:
                m = ok.copy()
                for _ in range(3):
                    c = C.chebfit(yhat[m], Z[m], min(deg, out.shape[1] - 1))
                    r = Z - C.chebval(yhat, c)
                    m = ok & (np.abs(r) < 4 * 1.4826 * np.nanmedian(np.abs(r[m])) + 1e-3)
                out[j] = 0
                out[j, :len(c)] = c
    return FiberTraceSet(traces.ny, traces.nx, cen, sgm, traces.fiber_id.copy(), dict(traces.meta))


def profile_template(flat, traces: FiberTraceSet, background=None, umax=5.0, du=0.05, rows=None):
    """Return the empirical spatial profile of the fibers, as a function of ``u = (x - c) / sigma``.

    All fibers share the profile. The function bins ``u`` of the pixels near
    every fiber on the background-subtracted flat; each fiber is normalized by
    its pixel sum. The pixels of different fibers and rows sample ``u`` at many
    sub-pixel offsets. These offsets improve sampling but do not remove
    pixel integration. The returned template retains that broadening.
    Beyond 3 sigma, neighboring fibers contaminate the profile, so a
    Gaussian tail replaces it there. Unit integral. The neighbors also
    contaminate it within 3 sigma at a pitch of about 6 sigma: use the result
    as the start of :func:`fit_profile_template`.
    """
    ny, nx = flat.shape
    rows = np.arange(64, ny - 64, 64) if rows is None else rows
    data = flat - (0.0 if background is None else background)
    grid = np.arange(-umax, umax + du / 2, du)
    num = np.zeros(len(grid))
    den = np.zeros(len(grid))
    for y in rows:
        c, sg = traces.centers(y), traces.sigmas(y)
        for j in range(traces.nfiber):
            lo, hi = int(max(c[j] - umax * sg[j], 0)), int(min(c[j] + umax * sg[j] + 1, nx))
            x = np.arange(lo, hi)
            v = data[y, lo:hi]
            tot = v.sum()
            if tot <= 0:
                continue
            u = (x - c[j]) / sg[j]
            k = np.clip(np.round((u - grid[0]) / du).astype(int), 0, len(grid) - 1)
            np.add.at(num, k, v / tot * sg[j])
            np.add.at(den, k, 1.0)
    prof = np.where(den > 0, num / np.maximum(den, 1), 0.0)
    prof = ndimage.gaussian_filter1d(prof, 1.0)
    # Gaussian tail beyond 3 sigma.
    core = np.abs(grid) <= 3.0
    prof[~core] = prof[core][[0, -1]].mean() * np.exp(-0.5 * (grid[~core] ** 2 - 9.0))
    prof = np.clip(prof, 0, None)
    prof /= np.trapezoid(prof, grid)
    return grid, prof


def fit_profile_template(data, var, mask, traces: FiberTraceSet, amplitudes, template, rows=None, edge=3.0, dk=0.1,
                         smooth=1e-4, halfw=4.0):
    """Fit the shared fiber profile to a flat jointly with the neighbor fibers; returns ``(u_grid, profile)``.

    Each pixel of the background-subtracted flat ``data`` is the sum of the
    fibers that reach it: ``sum_j a_j / s_j * P((x - c_j) / s_j)``, with the
    amplitudes ``a_j`` of :func:`~specforge.fiber.extract.extract_fibers`. As in
    that extraction, P is averaged over 5 sub-pixel samples, and each fiber
    reaches ``halfw`` sigma. With the amplitudes fixed, the profile P (linear
    between knots every ``dk`` in ``u``) is a linear least-squares problem. The
    fit thus gives the light between two fibers to the correct fiber.
    :func:`profile_template` bins all light near a fiber; at a fiber pitch of
    6 sigma the neighbor doubles its value at ``|u| = 3``. A flat with a
    regular pitch cannot separate P(u) from P(pitch - u) far from the center.
    Beyond ``edge`` the profile is therefore the Gaussian continuation of its
    value at ``edge``, as in :func:`profile_template`. A second-difference
    penalty (``smooth``, relative to the normal matrix) keeps P smooth. The
    result is on the grid of ``template`` and has unit integral. Call the
    function again with the amplitudes of the new profile; two fits converge.
    """
    grid = np.asarray(template[0], float)
    umax = grid[-1]
    knots = np.arange(-umax, umax + dk / 2, dk)
    # Each knot as a linear function of the free knots within +-edge.
    free = np.flatnonzero(np.abs(knots) <= edge + 1e-9)
    tie = np.zeros((len(knots), len(free)))
    tie[free, np.arange(len(free))] = 1.0
    for k in np.setdiff1d(np.arange(len(knots)), free):
        e = 0 if knots[k] < 0 else len(free) - 1
        tie[k, e] = np.exp(-0.5 * (knots[k] ** 2 - knots[free[e]] ** 2))
    ny, nx = data.shape
    rows = np.arange(64, ny - 64, 64) if rows is None else rows
    x = np.arange(nx)
    normal, rhs = np.zeros((len(knots), len(knots))), np.zeros(len(knots))
    for y in rows:
        design = np.zeros((nx, len(knots)))  # response of each pixel to each knot value
        c, s = traces.centers(y), traces.sigmas(y)
        for j in range(traces.nfiber):
            a = amplitudes[j, y]
            if not np.isfinite(a) or a <= 0:
                continue
            # The pixel window and the sub-pixel samples of extract_fibers.
            lo, hi = max(int(np.floor(c[j] - halfw * s[j])), 0), min(int(np.ceil(c[j] + halfw * s[j])) + 1, nx)
            for offset in (-0.4, -0.2, 0.0, 0.2, 0.4):
                t = ((x[lo:hi] + offset - c[j]) / s[j] + umax) / dk
                inside = (t >= 0) & (t < len(knots) - 1)
                k = np.floor(t[inside]).astype(int)
                f = t[inside] - k
                np.add.at(design, (x[lo:hi][inside], k), a / (5 * s[j]) * (1 - f))
                np.add.at(design, (x[lo:hi][inside], k + 1), a / (5 * s[j]) * f)
        # Pixels outside the outermost fibers see the detector edge and the background model only.
        use = (mask[y] == 0) & (x > c.min()) & (x < c.max()) & np.isfinite(data[y]) & (var[y] > 0)
        d, w = design[use], 1.0 / var[y, use]
        normal += d.T @ (d * w[:, None])
        rhs += d.T @ (data[y, use] * w)
    normal, rhs = tie.T @ normal @ tie, tie.T @ rhs
    second = np.diff(np.eye(len(free)), 2, axis=0)
    coef = tie @ np.linalg.solve(normal + smooth * np.mean(np.diag(normal)) * second.T @ second, rhs)
    prof = np.clip(np.interp(grid, knots, coef), 0, None)
    return grid, prof / np.trapezoid(prof, grid)


def trace_offset(img, traces: FiberTraceSet, background=None, band=50, min_counts=2e4):
    """Return the shift (pixels across the slit) of the fibers in ``img`` relative to ``traces``.

    The flat and a science frame can differ by a fraction of a pixel (flexure).
    In bands of ``band`` rows, each fiber with more than ``min_counts`` gives
    one offset ``d``. The profile ``A G(x - c - d)``, with the Gaussian ``G`` of
    the trace, is linear in ``A`` and ``A d`` to first order:
    ``A G - (A d) G'``. A linear fit to the pixels within 3 sigma gives ``d``
    (a centroid in a window of whole pixels is biased). The result is the
    flux-weighted median of the offsets, or 0 without bright fibers. Call the
    function again with the shifted traces to remove the second-order error.
    """
    data = img - (0.0 if background is None else background)
    x = np.arange(data.shape[1], dtype=float)
    offs, wts = [], []
    for y in range(band, traces.ny - band, band):
        prof = data[y - band // 2:y + band // 2].sum(axis=0)
        c, s = traces.centers(y), traces.sigmas(y)
        for k in range(traces.nfiber):
            lo, hi = int(np.floor(c[k] - 3 * s[k])), int(np.ceil(c[k] + 3 * s[k])) + 1
            if lo < 0 or hi > len(prof):
                continue
            u = (x[lo:hi] - c[k]) / s[k]
            g = np.exp(-0.5 * u**2)
            X = np.vstack([g, g * u / s[k]]).T  # G and its derivative with respect to the shift
            v = prof[lo:hi]
            if v.sum() < min_counts:
                continue
            (a, ad), *_ = np.linalg.lstsq(X, v, rcond=None)
            if a > 0:
                offs.append(ad / a)
                wts.append(v.sum())
    if not offs:
        return 0.0
    o, w = np.array(offs), np.array(wts)
    k = np.argsort(o)
    cw = np.cumsum(w[k])
    return float(o[k][np.searchsorted(cw, 0.5 * cw[-1])])
