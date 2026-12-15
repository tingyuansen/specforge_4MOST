"""Scattered light: a smooth 2D model of the light between the traces.

``traces`` is any object with ``norder``, ``left(i, y)`` and ``right(i, y)``
(the edges of trace ``i`` at rows ``y``). One trace is one fiber.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d, median_filter


def scattered_light(img, traces, margin, step, smooth_rows, gap_median, min_gap=1):
    """Return a smooth 2D model of the light between the traces (scattered light).

    In bands of ``step`` rows, each gap between traces gives one value. A gap
    contains the pixels farther than ``margin`` from all trace edges. For a
    wide gap the value is the median of its central half. For a narrow gap
    (below 8 pixels: a dead fiber) it is the minimum, because the wings of
    the trace edges contaminate narrow gaps least at their deepest point. The
    gaps that touch the detector edge are not used (they can contain light of
    a trace that is only partly on the detector). With ``gap_median > 1``, a
    running median over that many adjacent gaps replaces each gap value: a
    gap next to a very bright trace contains the wing of that trace, and the
    median rejects it. A shape-preserving cubic interpolates the gap values
    across the columns (constant beyond the outermost gaps). A Gaussian of
    ``smooth_rows`` rows then smooths the result along the rows. Two gaps
    give a linear interpolation. A band needs two gaps: a band without them
    takes the linear interpolation of the nearest measured bands along the
    rows. An image without any such band is refused.
    """
    ny, nx = img.shape
    centers = np.arange(step // 2, ny, step)
    bands = np.empty((len(centers), nx))
    empty = np.zeros(len(centers), bool)
    xs = np.arange(nx)
    # Slit edges of all orders at all band centers, (norder, nband).
    left = np.array([traces.left(i, centers) for i in range(traces.norder)]) - margin
    right = np.array([traces.right(i, centers) for i in range(traces.norder)]) + margin
    for b, yc in enumerate(centers):
        r0, r1 = max(yc - step // 2, 0), min(yc + step // 2, ny)
        prof = np.median(img[r0:r1], axis=0)
        inside = np.zeros(nx, bool)
        for lo, hi in zip(left[:, b], right[:, b]):
            inside[max(int(np.floor(lo)), 0):max(min(int(np.ceil(hi)) + 1, nx), 0)] = True
        gx, gv = [], []
        edges = np.flatnonzero(np.diff(np.r_[1, inside.astype(int), 1]))
        for a, z in zip(edges[::2], edges[1::2]):  # gap = columns [a, z)
            if z - a < min_gap or a == 0 or z == nx:
                continue
            seg = prof[a:z]
            if z - a >= 8:
                q = (z - a) // 4
                val, xc = np.median(seg[q:z - a - q]), 0.5 * (a + z - 1)
            else:
                k = int(np.argmin(seg))
                val, xc = seg[k], a + k
            gx.append(xc)
            gv.append(val)
        if len(gx) < 2:
            empty[b] = True  # filled from the measured bands below
            continue
        if gap_median > 1:
            gv = median_filter(np.asarray(gv), gap_median, mode="nearest")
        f = PchipInterpolator(gx, gv, extrapolate=False)(xs)
        f[xs < gx[0]], f[xs > gx[-1]] = gv[0], gv[-1]
        bands[b] = f
    if empty.all():
        raise ValueError("No usable inter-trace background gaps in the image")
    if empty.any():
        for x in range(nx):
            bands[empty, x] = np.interp(centers[empty], centers[~empty], bands[~empty, x])
    bands = gaussian_filter1d(bands, smooth_rows / step, axis=0, mode="nearest")
    # Linear interpolation between the band centers along the rows (constant beyond them),
    # in blocks of columns to limit the memory.
    y = np.arange(ny, dtype=float)
    j = np.clip(np.searchsorted(centers, y, side="right") - 1, 0, len(centers) - 2)
    dy = (y - centers[j])[:, None]
    below, above = y < centers[0], y >= centers[-1]
    out = np.empty_like(img, dtype=np.float32)
    for x0 in range(0, nx, 256):
        bb = bands[:, x0:x0 + 256]
        slope = (bb[1:] - bb[:-1]) / np.diff(centers)[:, None]
        block = slope[j] * dy + bb[j]
        block[below], block[above] = bb[0], bb[-1]
        out[:, x0:x0 + 256] = block
    return out
