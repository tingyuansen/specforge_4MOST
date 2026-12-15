"""Detector-level processing: overscan, gain, variance, masks and frame stacking.

Every processed image is in electrons. It has an explicit variance image and
a bit mask (``MASK_BAD``, ``MASK_SAT``). The orientation is
``[spectral row, spatial column]`` (see ``instruments/base.py``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit, prange
from scipy import ndimage

from ..instruments.base import Detector

MASK_BAD = 1  # bad pixel: dead, hot, or no valid value in a stack
MASK_SAT = 2  # saturated in the raw frame


@dataclass
class Image:
    """A processed 2D frame in electrons, with variance (e-^2) and bit mask."""

    data: np.ndarray
    var: np.ndarray
    mask: np.ndarray


def amplifier_bias(raw: np.ndarray, amp, smooth: int = 51) -> np.ndarray:
    """Return the smoothed bias level (DU) of each data row of one amplifier, from its overscan columns.

    The value of a row is the mean of its overscan pixels within 4 robust
    sigma of their median (a median of integer counts has steps of 0.5 DU). A
    running median over ``smooth`` rows and a short boxcar then remove the
    noise of the single rows.
    """
    r0, r1 = amp.data_rows
    c0, c1 = amp.overscan_cols
    strip = raw[r0:r1, c0:c1].astype(np.float64)
    med = np.median(strip, axis=1, keepdims=True)
    sigma = max(1.4826 * float(np.median(np.abs(strip - med))), 0.5)
    keep = np.abs(strip - med) < 4.0 * sigma
    vec = np.where(keep, strip, 0.0).sum(axis=1) / np.maximum(keep.sum(axis=1), 1)
    if smooth > 1:
        vec = ndimage.median_filter(vec, size=smooth, mode="nearest")
        vec = ndimage.uniform_filter1d(vec, size=max(smooth // 3, 1), mode="nearest")
    return vec


def preprocess(raw: np.ndarray, det: Detector) -> Image:
    """Subtract the bias, trim, convert to electrons, and make variance and mask.

    Each amplifier has its own bias level (:func:`amplifier_bias`), gain and
    read noise. The result is the mosaic of the data regions, in raw order,
    without the prescan and overscan strips between them, then transposed
    and flipped as the detector description says. The variance is
    ``max(counts, 0) + read_noise**2`` (Poisson + read noise). Pixels at or
    above the saturation level of the raw frame get ``MASK_SAT``, and the
    bad rows of the detector (``Detector.traps``: dead runs and charge
    traps) get ``MASK_BAD``. A charge trap takes a few to tens of electrons
    from each pixel of its row that passes it; the flat field does not
    remove this, and in a faint spectrum it is a false absorption line.
    """
    row_starts = sorted({a.data_rows[0] for a in det.amplifiers})
    col_starts = sorted({a.data_cols[0] for a in det.amplifiers})
    heights = [next(a.data_rows[1] - a.data_rows[0] for a in det.amplifiers if a.data_rows[0] == r) for r in row_starts]
    widths = [next(a.data_cols[1] - a.data_cols[0] for a in det.amplifiers if a.data_cols[0] == c) for c in col_starts]
    y0 = dict(zip(row_starts, np.r_[0, np.cumsum(heights)[:-1]]))
    x0 = dict(zip(col_starts, np.r_[0, np.cumsum(widths)[:-1]]))
    shape = (int(sum(heights)), int(sum(widths)))
    data = np.zeros(shape, np.float32)
    var = np.zeros(shape, np.float32)
    sat = np.zeros(shape, bool)
    for a in det.amplifiers:
        (r0, r1), (c0, c1) = a.data_rows, a.data_cols
        block = raw[r0:r1, c0:c1].astype(np.float32)
        ys, xs = slice(y0[r0], y0[r0] + r1 - r0), slice(x0[c0], x0[c0] + c1 - c0)
        sat[ys, xs] = block >= det.saturation
        block = (block - amplifier_bias(raw, a, det.overscan_smooth)[:, None].astype(np.float32)) * np.float32(a.gain)
        data[ys, xs] = block
        var[ys, xs] = np.maximum(block, 0.0) + np.float32(a.read_noise**2)
    if det.transpose:
        data, var, sat = data.T.copy(), var.T.copy(), sat.T.copy()
    if det.flip:
        data, var, sat = data[::-1].copy(), var[::-1].copy(), sat[::-1].copy()
    mask = np.zeros(data.shape, np.uint8)
    mask[sat] |= MASK_SAT
    for row, c0, c1 in det.traps:
        mask[row, c0:c1] |= MASK_BAD
    return Image(data=data, var=var, mask=mask)


@njit(parallel=True, cache=True)
def _clipped_stack(cube, var, bad, nsigma):
    """Per pixel: mean of the frames within ``nsigma`` of the median (numba kernel)."""
    n, ny, nx = cube.shape
    mean = np.empty((ny, nx), np.float32)
    vout = np.empty((ny, nx), np.float32)
    nused = np.zeros((ny, nx), np.int32)
    for y in prange(ny):
        vals = np.empty(n)
        for x in range(nx):
            k = 0
            for i in range(n):
                if not bad[i, y, x]:
                    vals[k] = cube[i, y, x]
                    k += 1
            if k == 0:
                mean[y, x] = np.median(cube[:, y, x])
                vout[y, x] = np.median(var[:, y, x])
                continue
            med = np.median(vals[:k])
            sig2 = 0.0
            for i in range(n):
                sig2 += var[i, y, x]
            sig = np.sqrt(sig2 / n)
            s, sv, c = 0.0, 0.0, 0
            for i in range(n):
                if not bad[i, y, x] and abs(cube[i, y, x] - med) < nsigma * sig:
                    s += cube[i, y, x]
                    sv += var[i, y, x]
                    c += 1
            if c == 0:
                mean[y, x], vout[y, x] = med, sig2 / n
            else:
                mean[y, x], vout[y, x], nused[y, x] = s / c, sv / (c * c), c
    return mean, vout, nused


def combine(images: list[Image], scale: bool = False, nsigma: float = 4.0) -> Image:
    """Stack frames: the mean of the values within ``nsigma`` of the per-pixel median.

    The clipping sigma comes from the propagated variance. With ``scale=True``,
    each frame is first scaled to the median level of the stack (lamp flats have
    small intensity changes from frame to frame). A pixel with no valid value
    gets ``MASK_BAD``.
    """
    cube = np.stack([im.data for im in images]).astype(np.float32)
    var = np.stack([im.var for im in images]).astype(np.float32)
    bad = np.stack([im.mask != 0 for im in images])
    n = len(images)
    if scale and n > 1:
        sub = cube[:, ::7, ::7]
        levels = np.array([np.median(c[c > np.percentile(c, 75)]) for c in sub])
        s = (np.median(levels) / levels).astype(np.float32)
        cube *= s[:, None, None]
        var *= (s**2)[:, None, None]
    if n == 1:
        return Image(cube[0], var[0], images[0].mask.copy())
    mean, v, nk = _clipped_stack(cube, var, bad, nsigma)
    mask = np.zeros(mean.shape, np.uint8)
    mask[nk == 0] = MASK_BAD
    mask |= np.bitwise_and.reduce(np.stack([im.mask for im in images]), axis=0) & MASK_SAT
    return Image(mean, v, mask)
