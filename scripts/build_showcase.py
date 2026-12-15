"""Build the data of the pipeline showcase page (``docs/showcase/index.html``).

The page shows the 4MOST reduction step by step on one exposure of one
spectrograph, and ends with a scorecard of the targets in ``README.md``.
This script writes every number, curve and image of the page:

* ``<out>/data/sNN.json``: the values, curves and text values of step NN
  (``meta.json``: the facts of the example and the build);
* ``<out>/img/sNN_<name>.png``: 8-bit gray images (frames in blocks of
  pixels, and cut-outs at the native pixel scale).

The page contains no measured value of its own. The script takes the traces,
the profile, the wavelengths and the comb lines from the calibration file of
the reduction, and the spectra and QC values from its products. It runs
library functions on the raw frames only where a figure needs an intermediate
result that the reduction does not store: the bias and the electrons of the
science frame, the lamp flat, the first extraction, and the comb and arc
spectra of the calibration frames. The scorecard comes from the summary files
of the measurement tools; the script decides each state from the numbers and
from the required values of the table "Targets" of ``README.md``.

Usage (all paths are arguments; nothing is downloaded)::

    python scripts/build_showcase.py RAW_DIR REDUCED_DIR --out docs/showcase
        --targets TARGETS.json --velocities RV_SUMMARY.json --rv-dir RV_DIR --gaia TARGETS_GAIA.csv
        --snr SNR_ETC.json --snr-guide SNR_ETC_GUIDE.json [--snr-focal SNR_ETC_FOCAL.json]
        [--velocity-errors VELOCITY_ERRORS.json] --fluxcal FLUXCAL_DIR [FLUXCAL_DIR ...]
        --telluric TELLURIC.json [TELLURIC.json ...] [--photometry PHOTOMETRY.json] [--status README.md]
        [--arm LRA_GREEN] [--frame 20261128T010320] [--only s01,s04]

``RAW_DIR`` holds the raw frames of one night and ``REDUCED_DIR`` the products
of that night (``<arm>_<frame>_fibers.fits`` and ``calib/``). ``--targets``
is the file of ``measure_targets.py``, ``--velocities`` that of
``measure_velocities.py summarize`` and ``--rv-dir`` the directory with the
velocity tables of ``measure_velocities.py measure`` (``rv_*.csv``).
``--snr`` and ``--snr-guide`` are the files of ``measure_snr_etc.py predict``
with the seeing of the site monitor and with ``--seeing guide``.
``--snr-focal`` is the file with ``--seeing focal`` (the image size at the
focal plane): with it, this comparison decides the row of the scorecard,
and the two others are further values. ``--velocity-errors`` is the file
of ``validation/check_velocity_errors.py summary``: for the stars with a
hot template it decides in place of the repeat test, which needs a constant
star. Each
``--fluxcal`` directory comes from ``specforge flux-calibrate``
(``fluxcal_summary.json``, ``fluxcal_stars.csv``; the directory of the night
of the example also gives ``sensitivity_*.npz`` and, with ``--residuals``,
``fluxcal_residuals.npz``). ``--gaia`` is the file ``targets_gaia.csv`` of
``specforge gaia-reference``. ``--telluric`` are the files of
``measure_telluric_zero.py``. ``--photometry`` is the file of
``validation/check_photometry.py test``: the color of each observation in
the Gaia bands, which is the measure of the flux target (without it the
scorecard has the rms along the spectrum). A step whose input is missing is not written; the
page then shows a note in its place.

The script needs NumPy, SciPy, Astropy and Numba only. All steps take a few
minutes on one node (four extractions of a frame). Run it again after a new
reduction, then look at every step of the page.
"""

from __future__ import annotations

import argparse
import csv
import inspect
import json
import re
import struct
import time
import warnings
import zlib
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

import specforge
from specforge import EchelleSpectrum
from specforge.core.detector import MASK_SAT, amplifier_bias, combine, preprocess
from specforge.core.obslog import scan
from specforge.core.spectrum import pixel_width
from specforge.core.wavecal import C_KMS, find_lines, linelist_for_resolution, load_linelist
from specforge.fiber import pipeline as fp
from specforge.fiber.comb import COMB_NSIGMA, comb_drift, comb_line_offsets, fit_comb
from specforge.fiber.extract import cosmic_ray_rows, extract_fibers, fiber_background, halo_weight
from specforge.fiber.pipeline import (FiberCalibration, FiberExposure, comb_tilt, continuum_gradient, field_positions,
                                      match_slit_layout, measure_comb_drift, saturated_counts)
from specforge.fiber.sky import master_sky, nebular_mask, sky_lines_only
from specforge.fiber.trace import profile_template, trace_fibers, trace_offset
from specforge.instruments import get_instrument

ROOT = Path(__file__).resolve().parents[1]
PRODUCT = re.compile(r"^(?P<arm>(?P<spec>[A-Z]+)_(?P<color>BLUE|GREEN|RED))_(?P<frame>\d{8}T\d{6})_fibers\.fits$")
COLORS = ("BLUE", "GREEN", "RED")
SPECTROGRAPHS = {"LRA": "LRS-A", "LRB": "LRS-B", "HR": "HRS"}  # product prefix: name in the text
PROFILE_PASSES = 2  # fiber.pipeline.prepare_fiber_calibration: profile fits alternating with extract_fibers
GAIN_SIGMA = 0.2  # pixels within this fraction of sigma of a fiber center measure the gain (the profile is flat there)
BRIGHT_G = 15.5  # Gaia G: stars brighter than this have XP spectra with small errors (the flux calibration test)
EDGE_RADIUS, CENTER_RADIUS = 1.05, 0.8  # degrees from the field center: the edge of the field, and its inner part

warnings.filterwarnings("ignore", category=RuntimeWarning)  # all-NaN slices of masked fiber rows


# ------------------------------------------------------------------------------------
# output helpers
# ------------------------------------------------------------------------------------
def rnd(a, d=3):
    """Round an array (any shape) for JSON; NaN and inf become None."""
    a = np.round(np.asarray(a, float), d)
    if a.ndim == 0:
        return float(a) if np.isfinite(a) else None
    return np.where(np.isfinite(a), a, None).tolist()


def signed(v, digits):
    """Format a signed number without '-0.00' (a value that rounds to zero has no sign)."""
    text = f"{float(v):+.{digits}f}"
    return text[1:] if float(text) == 0 else text


def block(a, fy, fx, how="mean"):
    """Block mean (or maximum) of a 2D array in blocks of ``fy`` x ``fx`` pixels."""
    ny, nx = a.shape[0] // fy * fy, a.shape[1] // fx * fx
    b = np.asarray(a, float)[:ny, :nx].reshape(ny // fy, fy, nx // fx, fx)
    return np.nanmax(b, axis=(1, 3)) if how == "max" else np.nanmean(b, axis=(1, 3))


def to8(a, lo, hi, soft=None):
    """Scale to 0-255 between ``lo`` and ``hi``; ``soft`` (fraction of the range) selects an asinh stretch."""
    x = (np.asarray(a, float) - lo) / (hi - lo)
    if soft:
        x = np.arcsinh(x / soft) / np.arcsinh(1.0 / soft)
    return (255 * np.clip(np.nan_to_num(x), 0, 1) + 0.5).astype(np.uint8)


def png_bytes(img8):
    """Return an 8-bit gray image ``[y, x]`` as the bytes of a PNG file (no image library is needed).

    The rows have the filter "none" or "up" (the difference to the row
    above); the function keeps the smaller file.
    """
    img8 = np.ascontiguousarray(img8, np.uint8)
    h, w = img8.shape

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    up = img8.copy()
    up[1:] = img8[1:] - img8[:-1]  # modulo 256
    bodies = [zlib.compress(np.concatenate([np.full((h, 1), f, np.uint8), rows], axis=1).tobytes(), 9)
              for f, rows in ((0, img8), (2, up))]
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 0, 0, 0, 0))
            + chunk(b"IDAT", min(bodies, key=len)) + chunk(b"IEND", b""))


def bin_mean(a, n):
    """Mean of each ``n`` samples along the last axis (NaN values do not count); the rest at the end is dropped."""
    a = np.asarray(a, float)
    m = a.shape[-1] // n * n
    return np.nanmean(a[..., :m].reshape(a.shape[:-1] + (m // n, n)), axis=-1)


def robust_sigma(x):
    """1.4826 times the median absolute deviation of the finite values; NaN with fewer than 5."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) >= 5 else np.nan


class Output:
    """Writes the JSON files and PNG images of the page."""

    def __init__(self, out):
        self.out = Path(out)
        (self.out / "data").mkdir(parents=True, exist_ok=True)
        (self.out / "img").mkdir(parents=True, exist_ok=True)

    def png(self, name, img8, rows=None, cols=None, levels=None):
        """Write an image in display orientation (x: detector row, y: detector column); return its description.

        ``img8`` is ``[row, column]`` like all specforge images. The page shows the
        dispersion from left to right, so the image is transposed. ``rows`` and
        ``cols`` give the detector range that the image covers. ``levels``
        reduces the image to that number of gray levels: the noise of a
        detector image does not compress, and the page needs no more.
        """
        path = self.out / "img" / f"{name}.png"
        if levels:
            q = 256 // levels
            img8 = (np.asarray(img8) // q * q + q // 2).astype(np.uint8)
        path.write_bytes(png_bytes(np.ascontiguousarray(img8.T)))
        return dict(src=f"img/{name}.png", w=int(img8.shape[0]), h=int(img8.shape[1]),
                    rows=list(rows) if rows is not None else None, cols=list(cols) if cols is not None else None)

    def json(self, name, obj):
        path = self.out / "data" / f"{name}.json"
        path.write_text(json.dumps(obj, separators=(",", ":"), allow_nan=False))
        print(f"  wrote {path.relative_to(self.out)} ({path.stat().st_size / 1e3:.0f} kB)", flush=True)


def defaults(func):
    """Default values of the keyword parameters of a library function (the page states them)."""
    return {k: v.default for k, v in inspect.signature(func).parameters.items() if v.default is not inspect._empty}


def sf(header, key, default=None):
    """The QC value ``SF <key>`` of a product header (``HIERARCH SF <KEY>``), or ``default``."""
    return header.get(f"HIERARCH SF {key}", header.get(f"SF {key}", default))


def eso(header, key, default=None):
    """The value of the ESO keyword ``key`` (without ``HIERARCH ESO``), or ``default``."""
    return header.get(f"HIERARCH ESO {key}", header.get(f"ESO {key}", default))


def mean_header(header, key):
    """Mean of the ``START`` and ``END`` values of an ESO header keyword, or NaN (as ``measure_snr_etc.py``)."""
    values = [eso(header, f"{key} {end}") for end in ("START", "END")]
    values = [float(v) for v in values if v is not None]
    return float(np.mean(values)) if values else np.nan


def arm_label(arm):
    """``LRA_GREEN`` as text: ``LRS-A green``."""
    spec, color = arm.split("_")
    return f"{SPECTROGRAPHS.get(spec, spec)} {color.lower()}"


def ut_hours(mjd, mjd0):
    """Hours after the midnight (UT) before ``mjd0``."""
    return (np.asarray(mjd, float) - np.floor(mjd0)) * 24.0


# ------------------------------------------------------------------------------------
# detector geometry
# ------------------------------------------------------------------------------------
def mosaic_axes(det):
    """Return, for the two raw axes, the data ranges of the amplifiers and their offsets in the mosaic.

    Each entry is ``(raw start, raw stop, offset)``. The first list is for the
    raw rows (the columns of the pipeline image of a transposed detector) and
    the second for the raw columns (its rows).
    """
    def offsets(ranges):
        out, o = [], 0
        for lo, hi in sorted(set(ranges)):
            out.append((int(lo), int(hi), o))
            o += hi - lo
        return out

    return offsets(a.data_rows for a in det.amplifiers), offsets(a.data_cols for a in det.amplifiers)


def pixel_origin(det, row, col):
    """Return the raw position ``(y, x)`` and the amplifier index of the pipeline pixel ``[row, col]``.

    For a transposed detector with amplifiers (``Detector.transpose``): the
    pipeline row counts along the raw x axis (reversed with ``Detector.flip``)
    and the pipeline column along the raw y axis, both without the prescan
    and overscan strips. ``row`` and ``col`` can be arrays.
    """
    ys, xs = mosaic_axes(det)
    nx = sum(hi - lo for lo, hi, _ in xs)
    row, col = np.asarray(row), np.asarray(col)
    xm = nx - 1 - row if det.flip else row

    def raw(value, axis):
        out = np.full(np.shape(value), -1)
        for lo, hi, o in axis:
            inside = (value >= o) & (value < o + hi - lo)
            out = np.where(inside, lo + value - o, out)
        return out

    y, x = raw(col, ys), raw(xm, xs)
    amp = np.full(np.shape(y), -1)
    for i, a in enumerate(det.amplifiers):
        inside = (y >= a.data_rows[0]) & (y < a.data_rows[1]) & (x >= a.data_cols[0]) & (x < a.data_cols[1])
        amp = np.where(inside, i, amp)
    return y, x, amp


def unit_gain(det):
    """A copy of the detector with a gain of 1: ``preprocess`` then gives the mosaic in DU after the bias."""
    return replace(det, gain=1.0, amplifiers=tuple(replace(a, gain=1.0) for a in det.amplifiers))


def photon_transfer(a, b, centers, sigmas, nbins=8, smooth=51, min_level=200.0):
    """Variance against level from two lamp flats in DU, at the pixels at the fiber centers.

    ``a`` and ``b`` are two flats ``[row, column]`` in DU after the bias, and
    ``centers`` and ``sigmas`` the trace centers and widths ``(nfiber, ny)``.
    A photon-transfer measurement on all pixels does not work on fiber
    flats: the profiles are steep, and a small shift between two flats adds
    variance at their flanks. Only the pixels within ``GAIN_SIGMA`` sigma of
    a fiber center count. Along each fiber a running median (``smooth`` rows)
    of the ratio of the two flats removes the change of the lamp. Returns
    ``(row, column, level, variance)`` of each pixel: the mean level of the
    two flats and the squared difference, scaled to the variance of one
    flat. The median of the variance in a level bin is 0.4549 times its mean
    (a chi^2 variable with one degree of freedom); :func:`transfer_bins`
    uses it.
    """
    nf, ny = centers.shape
    rows = np.broadcast_to(np.arange(ny), (nf, ny))
    cols = np.rint(centers).astype(int)
    ok = (np.abs(centers - cols) < GAIN_SIGMA * sigmas) & (cols >= 0) & (cols < a.shape[1])
    cols = np.clip(cols, 0, a.shape[1] - 1)
    va, vb = a[rows, cols].astype(float), b[rows, cols].astype(float)
    ok &= (va > min_level) & (vb > min_level)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(vb > 0, va / vb, np.nan)
    fill = np.nanmedian(ratio, axis=1, keepdims=True)
    s = median_filter(np.where(np.isfinite(ratio), ratio, fill), size=(1, smooth), mode="nearest")
    level = 0.5 * (va + s * vb)
    variance = (va - s * vb) ** 2 / (1 + s**2)
    return rows[ok], cols[ok], level[ok], variance[ok]


def transfer_bins(level, variance, read_noise, nbins=8):
    """Return the level, the variance and the gain (e-/DU) in ``nbins`` bins of the level (5th to 95th percentile).

    ``read_noise`` is in DU. The variance of a bin is the median of the
    squared differences over 0.4549; the gain is ``level / (variance -
    read_noise^2)``.
    """
    edges = np.percentile(level, np.linspace(5, 95, nbins + 1))
    lev, var, gain = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (level >= lo) & (level <= hi)
        if sel.sum() < 100:
            continue
        m, v = float(np.median(level[sel])), float(np.median(variance[sel]) / 0.4549)
        lev.append(m), var.append(v), gain.append(m / (v - read_noise**2) if v > read_noise**2 else np.nan)
    return np.array(lev), np.array(var), np.array(gain)


# ------------------------------------------------------------------------------------
# the example: raw frames, calibration and products
# ------------------------------------------------------------------------------------
class Example:
    """One exposure of one arm: its raw frames, the calibration of its night and the products of its reduction."""

    def __init__(self, raw_dir, reduced_dir, arm_name, frame):
        self.raw_dir, self.reduced = Path(raw_dir), Path(reduced_dir)
        self.inst = get_instrument("qmost")
        self.arm_name, self.frame = arm_name, frame
        self.spec = arm_name.split("_")[0]
        self.arm = self.inst.arms[arm_name]
        self.det = self.arm.detector
        if not self.product(arm_name).exists():
            raise SystemExit(f"no product {self.product(arm_name)}")
        self.cal = FiberCalibration.load(self.reduced / "calib" / f"calib_{arm_name}.fits")
        self.header = fits.getheader(self.product(arm_name))
        self.ny, self.nx = self.cal.traces.ny, self.cal.traces.nx
        self.rows = np.arange(self.ny)
        self.centers = self.cal.traces.centers(np.array([self.ny // 2]))[:, 0]
        self.pitch = float(np.median(np.diff(np.sort(self.centers))))
        self.disp = float(np.nanmedian(np.abs(np.diff(self.cal.wave, axis=1))))  # A per pixel
        self.lam_c = float(np.nanmedian(self.cal.wave))
        self.km_per_px = self.disp / self.lam_c * C_KMS
        self.checks = []  # comparisons of recomputed values with the values of the reduction
        self._cache = {}

    def cached(self, key, func):
        if key not in self._cache:
            self._cache[key] = func()
        return self._cache[key]

    def check(self, name, ok, detail):
        """Record a comparison of a recomputed value with the reduction; a difference is printed, not hidden."""
        self.checks.append(dict(name=name, ok=bool(ok), detail=detail))
        print(f"  check {'ok  ' if ok else 'FAIL'} {name}: {detail}", flush=True)

    # ---- products ----------------------------------------------------------------
    def product(self, arm_name, frame=None):
        return self.reduced / f"{arm_name}_{frame or self.frame}_fibers.fits"

    def arms(self, frame=None):
        """The arms of the spectrograph that have a product of the exposure, in the order blue, green, red."""
        return [a for a in (f"{self.spec}_{c}" for c in COLORS) if self.product(a, frame).exists()]

    def spectrum(self, arm_name=None, frame=None):
        """A product of the reduction (:class:`~specforge.EchelleSpectrum`); text columns without padding."""
        key = ("product", arm_name or self.arm_name, frame or self.frame)

        def run():
            sp = EchelleSpectrum.read(self.product(key[1], key[2]))
            for k, v in sp.order_table.items():
                if np.asarray(v).dtype.kind in "US":
                    sp.order_table[k] = np.char.strip(np.asarray(v).astype(str))
            return sp
        return self.cached(key, run)

    def night(self, arm_name=None):
        """``(frame, header)`` of every single-exposure product of an arm in the reduction, in time order."""
        def run():
            out = []
            for path in sorted(self.reduced.glob(f"{arm_name or self.arm_name}_*_fibers.fits")):
                m = PRODUCT.match(path.name)
                if m:
                    out.append((m["frame"], fits.getheader(path)))
            return sorted(out, key=lambda v: v[1]["MJD-MID"])
        return self.cached(("night", arm_name or self.arm_name), run)

    @property
    def kind(self):
        """The type of each trace in the example exposure (OBJECT, SKY, SIMCAL or UNUSED), from the product."""
        sp = self.spectrum()
        if not np.array_equal(sp.orders, self.cal.fps):
            raise SystemExit("the fibers of the product and of the calibration file differ")
        return sp.order_table["type"]

    # ---- raw frames --------------------------------------------------------------
    def frames(self):
        """``{(arm, frame identifier): Frame}`` of all raw frames of the night."""
        def run():
            t0 = time.time()
            index = {(f.arm, f.name): f for f in scan(self.raw_dir, self.inst)}
            print(f"  scanned {len(index)} frames in {self.raw_dir} ({time.time() - t0:.0f} s)", flush=True)
            return index
        return self.cached("frames", run)

    def image(self, name, det=None):
        """The preprocessed image (electrons, variance, mask) of the frame ``name`` of the arm."""
        return preprocess(self.inst.read_raw(self.frames()[(self.arm_name, name)].path)[0], det or self.det)

    def science(self):
        """The first extraction of the example frame, as ``fiber.pipeline.extract_exposure`` (no halo removal).

        The reduction does not store the image, the scattered light and the
        counts before the halo correction; the figures of several steps need
        them. Returns a dict: the raw frame and its header, the image, the
        shifted traces, the scattered light, counts, variance and leak
        factor, the flat-fielded flux and its error, the lower bound of
        saturated rows, and the trace shift.
        """
        def run():
            t0 = time.time()
            cal, det = self.cal, self.det
            raw, header = self.inst.read_raw(self.frames()[(self.arm_name, self.frame)].path)
            im = preprocess(raw, det)
            bg = fiber_background(im.data, cal.traces)
            dx = trace_offset(im.data, cal.traces, bg)
            dx += trace_offset(im.data, cal.traces.shifted(dx), bg)
            traces = cal.traces.shifted(dx)
            bg = fiber_background(im.data, traces)
            flux, var, leak, _ = extract_fibers(im.data, im.var, im.mask, traces, det.read_noise, background=bg,
                                                template=cal.template, leak=True, dvar=True)
            ff = flux / cal.response
            err = np.sqrt(var / cal.response**2 + (self.arm.noise_floor * np.clip(ff, 0, None)) ** 2)
            sat = saturated_counts(im, traces)
            shift = sf(self.header, "TRACE_SHIFT_PX")
            self.check("trace shift of the science frame", shift is not None and abs(dx - float(shift)) < 2e-3,
                       f"recomputed {dx:+.4f} px, product header {shift}")
            print(f"  first extraction of {self.frame} ({time.time() - t0:.0f} s)", flush=True)
            return dict(raw=raw, header=header, im=im, traces=traces, bg=bg, flux=flux, var=var, leak=leak, ff=ff,
                        err=err, sat=sat, dx=dx)
        return self.cached("science", run)

    def exposure(self):
        """The first extraction as a :class:`~specforge.fiber.pipeline.FiberExposure` (cosmic-ray rows masked)."""
        def run():
            s, sp = self.science(), self.spectrum()
            flux, err = s["ff"].copy(), s["err"].copy()
            flux[s["sat"] > 0] = np.nan
            err[s["sat"] > 0] = np.nan
            cr = cosmic_ray_rows(flux, err)
            flux[cr], err[cr] = np.nan, np.nan
            t = sp.order_table
            # The steps of the page use no other values of the exposure.
            return FiberExposure(self.frames()[(self.arm_name, self.frame)], s["header"], self.cal.wave.copy(), flux,
                                 err, self.kind, t["name"], np.asarray(t["ra"], float), np.asarray(t["dec"], float),
                                 self.arm.resolution, s["leak"], sat_counts=s["sat"], assigned=None, dvar=None,
                                 converged=None), cr
        return self.cached("exposure", run)

    def flat(self):
        """The combined lamp flat of the calibration (electrons) and its scattered light."""
        def run():
            t0 = time.time()
            names = self.cal.meta["flats"]
            master = combine([self.image(n) for n in names], scale=True)
            bg = fiber_background(master.data, self.cal.traces)
            print(f"  lamp flat from {len(names)} frames ({time.time() - t0:.0f} s)", flush=True)
            return master, bg
        return self.cached("flat", run)

    def extracted(self, names):
        """Extract the mean of the calibration frames ``names`` with the traces and the profile of the calibration.

        As ``extracted`` in ``fiber.pipeline.prepare_fiber_calibration``. Returns the image, flux and variance.
        """
        def run():
            t0 = time.time()
            det, ts = self.det, self.cal.traces
            im = combine([self.image(n) for n in names])
            flux, var = extract_fibers(im.data, im.var, im.mask, ts, det.read_noise,
                                       background=fiber_background(im.data, ts), template=self.cal.template)
            print(f"  extracted {len(names)} calibration frame(s) from {names[0]} ({time.time() - t0:.0f} s)",
                  flush=True)
            return im, flux, var
        return self.cached(("extracted", tuple(names)), run)


# ------------------------------------------------------------------------------------
# the steps
# ------------------------------------------------------------------------------------
def step_meta(ex: Example, out: Output, args):
    """Facts about the example and the build, for the title, the introduction and the last section."""
    h, cal = ex.header, ex.cal
    kind = ex.kind
    night = ex.reduced.name
    ranges = {}
    for arm in ex.arms():
        with fits.open(ex.product(arm), memmap=True) as hdul:
            w = hdul["WAVE"].data
            ranges[arm.split("_")[1].lower()] = [float(np.nanmin(w)), float(np.nanmax(w))]
    exposures = ex.night()
    date = str(h["DATE-OBS"])
    built = datetime.now(timezone.utc)
    t = dict(
        spectrograph=SPECTROGRAPHS.get(ex.spec, ex.spec), arm=ex.arm_name.split("_")[1].lower(), arm_name=ex.arm_name,
        frame=ex.frame, night=f"{night[:4]}-{night[4:6]}-{night[6:]}", date=date[:10], ut=date[11:16],
        exptime=f"{float(h['EXPTIME']):.0f}", exptime_min=f"{float(h['EXPTIME']) / 60:.0f}",
        airmass=f"{mean_header(h, 'TEL AIRM'):.2f}", seeing=f"{mean_header(h, 'TEL AMBI FWHM'):.2f}",
        guide_fwhm=f"{float(eso(h, 'TEL GUID FWHM', np.nan)):.2f}",
        moon_alt=f"{float(eso(h, 'TEL MOON ALT', np.nan)):.0f}",
        program=str(eso(h, "OBS PROG ID", "")).strip(), status=str(sf(h, "SETUP_STATUS", "")),
        n_slit=str(len(ex.inst.slit_layout(None)[0])), n_traces=str(cal.traces.nfiber),
        n_object=str(int((kind == "OBJECT").sum())), n_sky=str(int((kind == "SKY").sum())),
        n_simcal=str(int((kind == "SIMCAL").sum())), n_unused=str(int((kind == "UNUSED").sum())),
        n_exposures=str(len(exposures)), n_arms=str(len(ex.arms())),
        wave_lo=f"{min(v[0] for v in ranges.values()):.0f}", wave_hi=f"{max(v[1] for v in ranges.values()):.0f}",
        resolution=f"{ex.arm.resolution:.0f}", version=specforge.__version__,
        product_version=str(h.get("SFVERS", "")),
        built=built.strftime("%Y-%m-%d %H:%M UT"), n_flat=str(len(cal.meta.get("flats", []))),
        n_simarc=str(len(cal.meta.get("simarc", []))), n_simcomb=str(len(cal.meta.get("simcomb", []))))
    for color, (lo, hi) in ranges.items():
        t[f"{color}_lo"], t[f"{color}_hi"] = f"{lo:.0f}", f"{hi:.0f}"
    t["arm_lo"], t["arm_hi"] = t[f"{t['arm']}_lo"], t[f"{t['arm']}_hi"]
    inputs = {k: len(np.atleast_1d(v))
              for k, v in vars(args).items() if k in ("targets", "velocities", "rv_dir", "gaia", "snr", "snr_guide",
                                                      "snr_focal", "velocity_errors", "fluxcal", "telluric",
                                                      "photometry", "status") and v}
    out.json("meta", dict(t=t, ranges=ranges, inputs=inputs, checks=ex.checks,
                          exposures=[dict(frame=f, ut=str(hd["DATE-OBS"])[11:16], exptime=round(float(hd["EXPTIME"])))
                                     for f, hd in exposures]))


def step_raw(ex: Example, out: Output):
    """Step 1: raw frame, bias of each amplifier, gain, variance and saturation (``core.detector.preprocess``)."""
    det, s = ex.det, ex.science()
    raw, h, im = s["raw"], s["header"], s["im"]
    ys, xs = mosaic_axes(det)
    ny_raw, nx_raw = raw.shape
    # The raw frame as [x, y]: the dispersion along the first axis, mirrored with the pipeline image.
    shown = raw.T[::-1] if det.flip else raw.T
    data = np.concatenate([raw[lo:hi] for lo, hi, _ in ys])
    data = np.concatenate([data[:, lo:hi] for lo, hi, _ in xs], axis=1)
    bias_level = float(np.median([amplifier_bias(raw, a, det.overscan_smooth).mean() for a in det.amplifiers]))
    hi_du = float(np.percentile(data, 99.7))
    soft = 0.03
    gain = float(np.mean([a.gain for a in det.amplifiers]))
    hi_e = (hi_du - bias_level) * gain
    imgs = dict(raw=out.png("s01_raw", to8(block(shown, 8, 8), bias_level, hi_du, soft), (0, nx_raw), (0, ny_raw), 32),
                e=out.png("s01_e", to8(block(im.data, 8, 8), 0, hi_e, soft), (0, ex.ny), (0, ex.nx), 32),
                noise=out.png("s01_noise", to8(block(np.sqrt(im.var), 8, 8), det.read_noise, np.sqrt(hi_e), 0.15),
                              (0, ex.ny), (0, ex.nx), 32))

    def strips(axis, n, mirror):
        """The ranges of an axis of the raw frame without data, in the coordinates of the figure."""
        edges = [0] + [v for lo, hi, _ in axis for v in (lo, hi)] + [n]
        out_ = [(a, b) for a, b in zip(edges[::2], edges[1::2]) if b > a]
        return [[n - b, n - a] if mirror else [a, b] for a, b in out_]

    # A native-scale cut-out at the brightest sky line, with a few fibers.
    level = np.median(im.data[:, ex.nx // 2 - 200:ex.nx // 2 + 200], axis=1)
    y_line = ex.ny // 6 + int(np.argmax(level[ex.ny // 6:5 * ex.ny // 6]))
    cy0, cx0 = y_line - 120, ex.nx // 2 - 380
    crop = (slice(cy0, cy0 + 240), slice(cx0, cx0 + 120))
    imgs["e_crop"] = out.png("s01_e_crop", to8(im.data[crop], 0, hi_e, soft), (cy0, cy0 + 240), (cx0, cx0 + 120))
    imgs["noise_crop"] = out.png("s01_noise_crop", to8(np.sqrt(im.var[crop]), det.read_noise, np.sqrt(hi_e), 0.15),
                                 (cy0, cy0 + 240), (cx0, cx0 + 120))
    # The title image: all rows in blocks of 4, the columns around the cut-out at the native scale.
    hx0 = int(np.clip(cx0 - 150, 0, ex.nx - 420))
    imgs["hero"] = out.png("s01_hero", to8(block(im.data[:, hx0:hx0 + 420], 4, 1), 0, hi_e, soft), (0, ex.ny),
                           (hx0, hx0 + 420), 64)
    # The pixel at the center of the brightest fiber of the cut-out, in the sky line.
    px_col = cx0 + int(np.argmax(np.nanmedian(im.data[crop], axis=0)))
    px_row = y_line
    y_raw, x_raw, k_amp = (int(v) for v in pixel_origin(det, px_row, px_col))
    amp = det.amplifiers[k_amp]
    single = amplifier_bias(raw, amp, 1)  # the clipped mean of each row, before the smoothing
    smooth = amplifier_bias(raw, amp, det.overscan_smooth)
    bias = float(smooth[y_raw - amp.data_rows[0]])
    pixel = dict(row=px_row, col=px_col, du=float(raw[y_raw, x_raw]), bias=round(bias, 2), amp=k_amp + 1,
                 raw=[nx_raw - 1 - x_raw if det.flip else x_raw, y_raw],
                 e=round(float(im.data[px_row, px_col]), 1), var=round(float(im.var[px_row, px_col]), 1))
    col0 = next(o for lo, hi, o in ys if lo == amp.data_rows[0])  # pipeline column of the first row of the amplifier
    amps = []
    for i, a in enumerate(det.amplifiers):
        level_a = amplifier_bias(raw, a, det.overscan_smooth)
        x0, x1 = (nx_raw - a.data_cols[1], nx_raw - a.data_cols[0]) if det.flip else a.data_cols
        amps.append(dict(n=i + 1, x=[int(x0), int(x1)], y=[int(a.data_rows[0]), int(a.data_rows[1])],
                         bias=round(float(level_a.mean()), 1), gain=round(a.gain, 3),
                         read_noise=round(a.read_noise, 2)))
    # Gain: the photon transfer of two lamp flats at the fiber centers, for the amplifier of the marked pixel.
    flats = ex.cal.meta["flats"][:2]
    unit = unit_gain(det)
    fa, fb = (ex.image(n, unit).data for n in flats)
    yy = np.arange(ex.ny)
    rows_, cols_, lev, var = photon_transfer(fa, fb, ex.cal.traces.centers(yy), ex.cal.traces.sigmas(yy))
    del fa, fb
    of_amp = pixel_origin(det, rows_, cols_)[2]
    rn_du = amp.read_noise / amp.gain
    for i, a in enumerate(amps):
        sel = of_amp == i
        g = transfer_bins(lev[sel], var[sel], det.amplifiers[i].read_noise / det.amplifiers[i].gain)[2]
        # As scripts/measure_fiber_gain.py: the median over the level bins above 2500 DU.
        bins = transfer_bins(lev[sel], var[sel], det.amplifiers[i].read_noise / det.amplifiers[i].gain)[0]
        a["gain_pair"] = rnd(np.nanmedian(g[bins > 2500]) if np.any(bins > 2500) else np.nan, 3)
    sel = of_amp == k_amp
    t_lev, t_var, t_gain = transfer_bins(lev[sel], var[sel], rn_du, nbins=12)
    gain_header = float(eso(h, "DET OUT1 CONAD", np.nan))
    sat = (im.mask & MASK_SAT) != 0
    if sat.any():  # the saturated pixels of the frame: a native cut-out around the largest group
        cnt = block(sat, 64, 64).sum(axis=1)
        b = int(np.argmax(cnt))
        sy = b * 64 + 32
        sx = int(np.argmax(block(sat, 64, 64)[b])) * 64 + 32
        ys_, xs_ = np.nonzero(sat[sy - 32:sy + 32, sx - 32:sx + 32])  # the group itself, then 80 x 40 pixels around it
        sy, sx = sy - 32 + int(np.median(ys_)), sx - 32 + int(np.median(xs_))
        sy0, sx0 = int(np.clip(sy - 40, 0, ex.ny - 80)), int(np.clip(sx - 20, 0, ex.nx - 40))
        sc = (slice(sy0, sy0 + 80), slice(sx0, sx0 + 40))
        hi_s = float(np.percentile(im.data[sc], 99.5))
        imgs["sat_crop"] = out.png("s01_sat_crop", to8(im.data[sc], 0, hi_s, 0.05), (sy0, sy0 + 80), (sx0, sx0 + 40))
        imgs["sat_mask"] = out.png("s01_sat_mask", to8(sat[sc], 0, 1), (sy0, sy0 + 80), (sx0, sx0 + 40))
    step = 2
    gains = [a["gain"] for a in amps]
    t = dict(exptime=f"{float(h['EXPTIME']):.0f}", raw_rows=str(ny_raw), raw_cols=str(nx_raw),
             n_amps=str(len(det.amplifiers)), overscan=str(amp.overscan_cols[1] - amp.overscan_cols[0]),
             bias=f"{bias:.1f}", bias_lo=f"{min(a['bias'] for a in amps):.0f}",
             bias_hi=f"{max(a['bias'] for a in amps):.0f}",
             bias_range=f"{np.ptp(smooth):.2f}", gain=f"{amp.gain:.2f}", gain_lo=f"{min(gains):.2f}",
             gain_hi=f"{max(gains):.2f}", gain_header=f"{gain_header:.2f}",
             gain_pair=f"{amps[k_amp]['gain_pair']:.2f}", gain_low=f"{100 * (1 - gain_header / amp.gain):.0f}",
             read_noise=f"{amp.read_noise:.1f}",
             saturation=f"{det.saturation:.0f}", px_du=f"{pixel['du']:.0f}", px_bias=f"{pixel['bias']:.1f}",
             px_e=f"{pixel['e']:.0f}", px_var=f"{pixel['var']:.0f}", px_sigma=f"{np.sqrt(pixel['var']):.1f}",
             px_amp=str(k_amp + 1), n_sat=str(int(sat.sum())), has_sat="1" if sat.any() else "",
             flipped="1" if det.flip else "")
    out.json("s01", dict(
        t=t, img=imgs, pixel=pixel, raw_shape=[nx_raw, ny_raw], shape=[ex.ny, ex.nx], amps=amps,
        strips=dict(x=strips(xs, nx_raw, det.flip), y=strips(ys, ny_raw, False),
                    overscan=[[nx_raw - a.overscan_cols[1], nx_raw - a.overscan_cols[0]] if det.flip
                              else list(a.overscan_cols) for a in det.amplifiers[:2]]),
        bias=dict(col=(col0 + np.arange(len(single)))[::step].tolist(), raw=rnd(single[::step], 2),
                  smooth=rnd(smooth[::step], 2), cols=[col0, col0 + len(single)]),
        transfer=dict(level=rnd(t_lev, 0), var=rnd(t_var, 0), gain=rnd(t_gain, 3), read_noise=round(rn_du, 2),
                      adopted=round(amp.gain, 3), header=gain_header, frames=flats)))


def slitlet_of(ex: Example):
    """The slitlet number of each trace (0 and the last number: the calibration fibers at the slit ends)."""
    fps_layout, ssn = ex.inst.slit_layout(None)
    lookup = dict(zip(fps_layout.tolist(), ssn.tolist()))
    return np.array([lookup.get(int(f), -1) for f in ex.cal.fps])


def step_traces(ex: Example, out: Output):
    """Step 2: combined lamp flat, fiber traces and widths (``trace_fibers``, ``refine_profiles``)."""
    master, _ = ex.flat()
    traces = ex.cal.traces
    hi = float(np.percentile(master.data, 99.7))
    imgs = dict(flat=out.png("s02_flat", to8(block(master.data, 8, 8), 0, hi, 0.05), (0, ex.ny), (0, ex.nx), 64))
    # Cut-out at the native scale around the slitlet gap nearest to the detector center.
    xs = np.sort(ex.centers)
    gaps = np.diff(xs)
    wide = gaps > 2.0 * ex.pitch
    j = int(np.argmin(np.abs(0.5 * (xs[1:] + xs[:-1]) - ex.nx / 2) + 1e6 * ~wide))
    cx0 = int(round(0.5 * (xs[j] + xs[j + 1]) - 70))
    cy0 = ex.ny // 2 - 160
    crop = (slice(cy0, cy0 + 320), slice(cx0, cx0 + 140))
    imgs["crop"] = out.png("s02_flat_crop", to8(master.data[crop], 0, hi, 0.05), (cy0, cy0 + 320), (cx0, cx0 + 140))
    ys = np.r_[np.arange(0, ex.ny, 256), ex.ny - 1]
    c, s = traces.centers(ys), traces.sigmas(ys)
    yc = np.arange(cy0, cy0 + 321, 8)
    in_crop = [k for k in range(traces.nfiber) if cx0 - 8 < ex.centers[k] < cx0 + 148]
    ssn = slitlet_of(ex)
    first = [int(k) for k in np.argsort(ex.centers) if ssn[k] > 0 and ssn[k] < ssn.max()
             and (ex.cal.fps[k] - 1 - int((ssn == 0).sum() or 6)) % 29 == 0]
    simcal = [int(k) for k in np.nonzero((ssn == 0) | (ssn == ssn.max()))[0]]
    every = np.argsort(ex.centers)[::4]
    sig_mid = traces.sigmas(np.array([ex.ny // 2]))[:, 0]
    h0 = fits.getheader(str(ex.frames()[(ex.arm_name, ex.cal.meta["flats"][0])].path).split("[")[0])
    t = dict(n_flat=str(len(ex.cal.meta["flats"])), flat_exptime=f"{float(h0['EXPTIME']):.0f}",
             n_traces=str(traces.nfiber), pitch=f"{ex.pitch:.1f}", gap=f"{np.median(gaps[wide]):.0f}",
             gap_lo=f"{gaps[wide].min():.0f}", gap_hi=f"{gaps[wide].max():.0f}",
             sig_lo=f"{np.min(s):.2f}", sig_hi=f"{np.max(s):.2f}",
             fwhm=f"{2.3548 * np.median(sig_mid):.1f}", pitch_sigma=f"{ex.pitch / np.median(sig_mid):.1f}",
             trace_rms=f"{ex.cal.meta.get('trace_rms', np.nan):.3f}", step_rows=str(defaults(trace_fibers)["step"]),
             n_slitlets=str(int(ssn.max() - 1)))
    out.json("s02", dict(t=t, img=imgs, ny=ex.ny, nx=ex.nx, rows=ys.tolist(), mid_row=int(ex.ny // 2),
                         first=rnd(c[first], 1), simcal=rnd(c[simcal], 1), sigma=rnd(s[every], 3),
                         crop=dict(rows=yc.tolist(), fibers=in_crop, center=rnd(traces.centers(yc)[in_crop], 2),
                                   sigma=rnd(traces.sigmas(yc)[in_crop], 3))))


def gap_values(prof, centers, sigmas, nsig=3.5, margin=0.5):
    """Gaps between the fiber edges in one band and their values, as ``core.background.scattered_light`` finds them.

    The pipeline does not return the gap values; the page shows them. A gap
    of 8 columns or more gives the median of its central half, a narrower gap
    its minimum. The gaps at the detector edges are not used. Returns a list
    of ``(first column, column after the last, position, value)``.
    """
    nx = len(prof)
    inside = np.zeros(nx, bool)
    for lo, hi in zip(centers - nsig * sigmas - margin, centers + nsig * sigmas + margin):
        inside[max(int(np.floor(lo)), 0):max(min(int(np.ceil(hi)) + 1, nx), 0)] = True
    edges = np.flatnonzero(np.diff(np.r_[1, inside.astype(int), 1]))
    out = []
    for a, z in zip(edges[::2], edges[1::2]):
        if a == 0 or z == nx:
            continue
        seg = prof[a:z]
        if z - a >= 8:
            q = (z - a) // 4
            out.append((int(a), int(z), 0.5 * (a + z - 1), float(np.median(seg[q:z - a - q]))))
        else:
            k = int(np.argmin(seg))
            out.append((int(a), int(z), float(a + k), float(seg[k])))
    return out


def step_background(ex: Example, out: Output):
    """Step 3: scattered light from the gaps between the slitlets (``fiber.extract.fiber_background``)."""
    master, bg = ex.flat()
    traces = ex.cal.traces
    p = defaults(fiber_background)
    y = (ex.ny // 2) // p["step"] * p["step"] + p["step"] // 2  # the center of a band of the model
    half = p["step"] // 2
    prof = np.median(master.data[y - half:y + half], axis=0)
    c, s = traces.centers(np.array([y]))[:, 0], traces.sigmas(np.array([y]))[:, 0]
    gaps = gap_values(prof, c, s, nsig=p["nsig"])
    model = bg[y]
    peak = np.array([prof[int(round(x))] for x in c])
    hi = float(np.nanpercentile(bg, 99.9))
    img = out.png("s03_bg", to8(block(bg, 8, 8), 0, hi), (0, ex.ny), (0, ex.nx))
    ok = np.isfinite(peak) & (peak > 0)
    t = dict(row=str(y), n_gaps=str(len(gaps)), gap_median=str(p["gap_median"]),
             bg_lo=f"{np.nanpercentile(bg, 0.1):.0f}", bg_hi=f"{hi:.0f}",
             frac=f"{100 * np.median(model[np.round(c[ok]).astype(int)] / peak[ok]):.1f}")
    out.json("s03", dict(t=t, img=dict(bg=img), row=int(y), prof=rnd(prof, 0), model=rnd(model, 1),
                         gaps=[dict(a=a, z=z, x=x, v=round(v, 1)) for a, z, x, v in gaps], nsig=p["nsig"]))


def pixel_profile(x, c, s, template):
    """Pixel-integrated profile of a fiber at the columns ``x``, as in the extraction kernel (5 sub-pixel samples)."""
    u, prof = template
    sub = np.array([np.interp((x - 0.4 + 0.2 * t - c) / s, u, prof, left=0.0, right=0.0) for t in range(5)])
    return sub.mean(axis=0) / s


def row_model(nx, c, s, amp, template, halfw):
    """The model of one detector row: the sum of the fibers, each within ``halfw`` sigma, as in the extraction kernel.

    ``c``, ``s`` and ``amp`` are the centers, widths and amplitudes of the fibers in the row.
    """
    x = np.arange(nx)
    model = np.zeros(nx)
    for j in np.nonzero(np.isfinite(amp))[0]:
        lo, hi = max(int(np.floor(c[j] - halfw * s[j])), 0), min(int(np.ceil(c[j] + halfw * s[j])) + 1, nx)
        model[lo:hi] += amp[j] * pixel_profile(x[lo:hi], c[j], s[j], template)
    return model


def profile_check(master, bg, traces, cases, rows, halfw, du=0.1, min_share=0.3):
    """Data over model of the flat against the distance to the nearest fiber, for each profile.

    ``cases`` maps a name to ``(template, amplitudes)``. ``rows`` are rows
    that the profile fit did not use. Returns the bin centers in ``|u|``, the
    median ratio per bin and case, and the chi^2 of each model.
    """
    edges = np.arange(0, 4.0 + du / 2, du)
    ratio, chi2 = {}, {}
    x = np.arange(master.data.shape[1])
    for name, (tmpl, amp) in cases.items():
        uu, rr, c2 = [], [], 0.0
        for y in rows:
            c, s = traces.centers(np.array([y]))[:, 0], traces.sigmas(np.array([y]))[:, 0]
            d = master.data[y] - bg[y]
            m = row_model(len(x), c, s, amp[:, y], tmpl, halfw)
            use = (x > c.min()) & (x < c.max()) & (master.mask[y] == 0) & (master.var[y] > 0) & (m > 0)
            k = np.searchsorted(0.5 * (np.sort(c)[1:] + np.sort(c)[:-1]), x)
            order = np.argsort(c)
            near = order[k]
            uu.append(np.abs(x - c[near])[use] / s[near][use])
            rr.append(d[use] / m[use])
            c2 += float(np.sum((d[use] - m[use]) ** 2 / master.var[y, use]))
        uu, rr = np.concatenate(uu), np.concatenate(rr)
        b = np.digitize(uu, edges) - 1
        n = np.bincount(b, minlength=len(edges))[:len(edges) - 1]
        keep = n >= min_share * n.max()  # beyond the midpoint between two fibers only the slitlet gaps remain
        ratio[name] = [float(np.median(rr[b == i])) if keep[i] else None for i in range(len(edges) - 1)]
        chi2[name] = c2
    centers = 0.5 * (edges[1:] + edges[:-1])
    last = max(i for i in range(len(centers)) if all(r[i] is not None for r in ratio.values()))
    return centers[:last + 1], {k: v[:last + 1] for k, v in ratio.items()}, chi2


def step_extraction(ex: Example, out: Output):
    """Step 4: profile template and the joint extraction of one detector row (``fiber.extract.extract_fibers``)."""
    from specforge.fiber.trace import fit_profile_template

    master, bg_flat = ex.flat()
    cal, det, traces = ex.cal, ex.det, ex.cal.traces
    # The binned profile, then the joint fits with the neighbor fibers, as in fiber.pipeline.prepare_fiber_calibration.
    t0 = time.time()
    binned = profile_template(master.data, traces, bg_flat)
    tmpl, amp_binned = binned, None
    for _ in range(PROFILE_PASSES):
        amp, _ = extract_fibers(master.data, master.var, master.mask, traces, det.read_noise, background=bg_flat,
                                template=tmpl)
        amp_binned = amp if amp_binned is None else amp_binned
        tmpl = fit_profile_template(master.data - bg_flat, master.var, master.mask, traces, amp, tmpl)
    same = np.allclose(tmpl[1], cal.template[1], rtol=1e-6, atol=1e-9) and np.allclose(binned[0], cal.template[0])
    ex.check("fiber profile", same, f"recomputed profile against the calibration file: largest difference "
             f"{np.max(np.abs(tmpl[1] - cal.template[1])):.2e}")
    print(f"  profile fits ({time.time() - t0:.0f} s)", flush=True)
    halfw = defaults(extract_fibers)["halfw"]
    rows = np.arange(96, ex.ny - 64, 64)  # halfway between the rows of the profile fit (every 64 rows from row 64)
    uc, ratio, chi2 = profile_check(master, bg_flat, traces, dict(binned=(binned, amp_binned),
                                                                   fitted=(cal.template, cal.flat_flux)), rows, halfw)
    s = ex.science()
    im, tr, bg, flux = s["im"], s["traces"], s["bg"], s["flux"]
    kind = ex.kind
    quality = np.asarray(ex.spectrum().order_table["quality"])
    # A bright star with its neighbors, in a row without sky lines near the detector center.
    level = np.nanmedian(flux, axis=1)
    obj = np.flatnonzero((kind == "OBJECT") & (quality == 0) & ~(s["sat"] > 0).any(axis=1))
    star = int(obj[np.argmax(level[obj])])
    sky_level = np.nanmedian(flux[kind == "SKY"], axis=0)
    y0 = ex.ny // 2
    y = y0 - 150 + int(np.argmin(median_filter(sky_level[y0 - 150:y0 + 150], 5)))
    c, sg = tr.centers(np.array([y]))[:, 0], tr.sigmas(np.array([y]))[:, 0]
    order = np.argsort(c)
    pos = int(np.flatnonzero(order == star)[0])
    window = order[max(pos - 4, 0):pos + 5]
    x0, x1 = int(np.floor(c[window[0]] - 4 * sg[window[0]])), int(np.ceil(c[window[-1]] + 4 * sg[window[-1]]))
    x = np.arange(x0, x1 + 1)
    model = row_model(ex.nx, c, sg, flux[:, y], cal.template, halfw)[x]
    data = im.data[y, x] - bg[y, x]
    xf = np.arange(x0, x1 + 0.001, 0.1)
    fibers = []
    for k in window:
        if not np.isfinite(flux[k, y]):
            continue
        curve = flux[k, y] * np.interp((xf - c[k]) / sg[k], *cal.template, left=0, right=0) / sg[k]
        fibers.append(dict(k=int(k), fps=int(cal.fps[k]), type=str(kind[k]), c=round(float(c[k]), 2),
                           s=round(float(sg[k]), 3), flux=round(float(flux[k, y]), 1), curve=rnd(curve, 1)))
    sigma = np.sqrt(np.clip(model + bg[y, x], 0, None) + det.read_noise**2)
    chi = (data - model) / sigma
    # The extracted spectra of all fibers (counts per row), in slit order.
    so = np.argsort(ex.centers)
    hi = float(np.nanpercentile(flux[so], 99.5))
    img = out.png("s04_spectra", to8(block(np.nan_to_num(flux[so]).T, 8, 1), 0, hi, 0.01), (0, ex.ny), (0, len(so)), 64)
    u, prof = cal.template
    gauss = np.exp(-0.5 * u**2) / np.sqrt(2 * np.pi)
    edge = defaults(fit_profile_template)["edge"]
    rb, rf = np.array(ratio["binned"]), np.array(ratio["fitted"])
    sig = float(np.median(traces.sigmas(np.array([ex.ny // 2]))[:, 0]))
    e_ex = defaults(extract_fibers)
    t = dict(row=str(y), chi_rms=f"{np.sqrt(np.mean(chi**2)):.2f}", dx=f"{s['dx']:+.3f}",
             err_floor=f"{100 * e_ex['err_floor']:.0f}",
             peak_floor=f"{100 * e_ex['peak_floor']:.0f}", n_rows=str(ex.ny), n_fibers=str(tr.nfiber),
             sigma=f"{sig:.2f}", edge=f"{edge:.0f}", passes=str(PROFILE_PASSES),
             ratio_binned=f"{rb.min():.2f}", u_ratio_binned=f"{uc[np.argmin(rb)]:.1f}",
             ratio_fitted_lo=f"{rf.min():.2f}", ratio_fitted_hi=f"{rf.max():.2f}",
             chi2_drop=f"{100 * (1 - chi2['fitted'] / chi2['binned']):.0f}", n_check=str(len(rows)))
    out.json("s04", dict(t=t, img=dict(spectra=img), u=rnd(u, 2), prof=rnd(prof, 6), binned=rnd(binned[1], 6),
                         gauss=rnd(gauss, 6), edge=edge, pitch=round(ex.pitch / sig, 2),
                         ratio=dict(u=rnd(uc, 2), binned=rnd(rb, 4), fitted=rnd(rf, 4)), row=int(y),
                         x=x.tolist(), data=rnd(data, 1), model=rnd(model, 1), chi=rnd(chi, 2), xf=rnd(xf, 1),
                         fibers=fibers, star=int(cal.fps[star])))


def step_identify(ex: Example, out: Output):
    """Step 5: fiber identification from the slit layout (``fiber.pipeline.match_slit_layout``)."""
    cal = ex.cal
    fps_layout, ssn = ex.inst.slit_layout(None)
    order = np.argsort(ex.centers)
    xs = ex.centers[order]
    slots, _ = match_slit_layout(xs, ssn)
    ex.check("fiber identification", np.array_equal(fps_layout[slots], cal.fps[order]),
             f"{int(np.sum(fps_layout[slots] == cal.fps[order]))} of {len(xs)} traces at the slit position of the "
             "calibration file")
    g = np.diff(xs)
    pitch = float(np.median(g))
    wide = g[g > 2.5 * pitch]
    t_ = ex.spectrum().order_table
    quality = np.asarray(t_["quality"]).astype(int)
    by_fps = {int(f): i for i, f in enumerate(cal.fps)}
    names = {v: k for k, v in fp.QUALITY.items()}
    slot_list = []
    for f, n in zip(fps_layout.tolist(), ssn.tolist()):
        i = by_fps.get(f)
        if i is None:
            slot_list.append(dict(fps=f, ssn=n, trace=None, x=None, type="NONE", assigned="", q=0, name=""))
            continue
        flags = [names[b] for b in sorted(names) if quality[i] & b]
        slot_list.append(dict(fps=f, ssn=n, trace=int(np.flatnonzero(order == i)[0]), x=round(float(ex.centers[i]), 2),
                              type=str(t_["type"][i]), assigned=str(t_["assigned"][i]), q=int(quality[i]),
                              flags=flags, name=str(t_["name"][i])))
    kinds = [d["type"] for d in slot_list]
    planned = np.asarray(t_["assigned"]) == "OBJECT"
    valid = planned & (quality & fp.FATAL == 0)
    flag_count = {name: int(np.sum(planned & (quality & bit != 0))) for name, bit in fp.QUALITY.items()}
    inner = ssn[(ssn > 0) & (ssn < ssn.max())]
    t = dict(n_slots=str(len(fps_layout)), n_slitlets=str(len(np.unique(inner))),
             slitlet_size=str(int(np.bincount(inner).max())), n_simcal_end=str(int((ssn == 0).sum())),
             n_traces=str(len(xs)), pitch=f"{pitch:.2f}",
             gap=f"{np.median(wide):.0f}" if len(wide) else "",
             n_object=str(kinds.count("OBJECT")), n_sky=str(kinds.count("SKY")),
             n_simcal=str(kinds.count("SIMCAL")), n_unused=str(kinds.count("UNUSED")),
             missing=", ".join(str(d["fps"]) for d in slot_list if d["trace"] is None),
             n_planned=str(int(planned.sum())), n_valid=str(int(valid.sum())),
             valid_pct=f"{100 * valid.sum() / max(planned.sum(), 1):.1f}",
             n_not_converged=str(flag_count["NOT_CONVERGED"]), n_off_target=str(flag_count["OFF_TARGET"]),
             n_saturated=str(flag_count["SATURATED"]))
    out.json("s05", dict(t=t, slots=slot_list, x=rnd(xs, 2), gaps=rnd(g, 2), pitch=pitch,
                         gap=float(np.median(wide)) if len(wide) else None, nx=ex.nx,
                         quality={k: int(v) for k, v in fp.QUALITY.items()}, fatal=int(fp.FATAL)))


def match_lines(pix, wave, catalog, tolerance_px=0.5):
    """Match detected lines to a line list through a wavelength solution: ``(index, catalog wavelength, residual)``.

    ``pix`` are the line positions (rows), ``wave`` the wavelength of each
    row and ``catalog`` the sorted wavelengths of the list. A line matches
    the nearest line of the list within ``tolerance_px`` pixels, as
    ``fiber.comb.arc_span``. The residual is in pixels: positive if the line
    is at a longer wavelength than in the list.
    """
    rows = np.arange(len(wave), dtype=float)
    lam = np.interp(pix, rows, wave)
    disp = np.abs(np.interp(pix, rows, np.gradient(wave)))
    j = np.clip(np.searchsorted(catalog, lam), 1, len(catalog) - 1)
    near = np.where(np.abs(lam - catalog[j - 1]) < np.abs(lam - catalog[j]), catalog[j - 1], catalog[j])
    res = (lam - near) / disp
    ok = np.abs(res) < tolerance_px
    return np.nonzero(ok)[0], near[ok], res[ok]


def comb_fit_points(sig, to_pix, wavenumber, n_range):
    """Residuals (pixels) of measured comb lines against the fitted wavenumbers of ``fiber.comb.fit_comb``.

    Each measurement belongs to the nearest fitted line. Returns the
    wavelength (Angstrom) and the residual of each measurement, and the
    index of its line.
    """
    n = np.arange(n_range[0], n_range[1] + 1)
    lines = np.sort(wavenumber(n))
    j = np.clip(np.searchsorted(lines, sig), 1, len(lines) - 1)
    k = np.where(np.abs(sig - lines[j - 1]) < np.abs(sig - lines[j]), j - 1, j)
    return 1.0 / sig, (sig - lines[k]) * to_pix, k


def step_wavelengths(ex: Example, out: Output):
    """Step 6: arc lamp in the calibration fibers, comb wavelengths, and the comb in all fibers (``fiber.comb``)."""
    cal, arm = ex.cal, ex.arm
    boot = cal.meta["boot"]
    rows = ex.rows.astype(float)
    kind = ex.kind
    comb_im, cf, cv = ex.extracted([cal.meta["arc"]])
    arc_im, af, av = ex.extracted(cal.meta["simarc"])
    ll = linelist_for_resolution(load_linelist("thar_vacuum.csv", arm.wave_range), arm.resolution)
    catalog = np.sort(ll["wave"])
    lines = np.sort(np.asarray(cal.comb_lines, float))
    # The calibration fiber with the most arc lines that agree with its final wavelengths.
    best = None
    for k in np.nonzero(kind == "SIMCAL")[0]:
        if not np.isfinite(cal.wave[k]).all() or np.isfinite(af[k]).mean() < 0.9:
            continue
        det = find_lines(np.nan_to_num(af[k]), np.nan_to_num(av[k], nan=1e12), nsigma=COMB_NSIGMA)
        det = det[np.argsort(det["pix"])]
        idx, cat, res = match_lines(det["pix"], cal.wave[k], catalog)
        if best is None or len(idx) > len(best[2]):
            best = (int(k), det, idx, cat, res)
    k0, det, idx, cat, res = best
    cdet = find_lines(np.nan_to_num(cf[k0]), np.nan_to_num(cv[k0], nan=1e12), nsigma=COMB_NSIGMA)
    cdet = cdet[np.argsort(cdet["pix"])]
    cidx, ccat, cres = match_lines(cdet["pix"], cal.wave[k0], lines, 0.25 * np.min(np.diff(lines)) / ex.disp)
    # A window of rows with arc lines and comb lines, for the figure.
    pix_id = det["pix"][idx]
    mid = pix_id[np.argmin(np.abs(pix_id - ex.ny / 2))]
    zoom = [int(max(mid - 420, 0)), int(min(mid + 420, ex.ny - 1))]
    # The comb lines of the three arms of the spectrograph, fitted together (fiber.comb.fit_comb).
    points, etalon = {}, None
    for name, a in ex.inst.arms.items():
        path = ex.reduced / "calib" / f"combpoints_{name}.npz"
        if a.comb_group == arm.comb_group and path.exists():
            with np.load(path) as z:
                points[name] = (z["wavenumber"], z["to_pix"])
    if ex.arm_name in points:
        sig = np.concatenate([v[0] for v in points.values()])
        to_pix = np.concatenate([v[1] for v in points.values()])
        wavenumber, info = fit_comb(sig, to_pix)
        n = np.arange(info["n_range"][0] - 400, info["n_range"][1] + 401)
        fitted = np.sort(1.0 / wavenumber(n))
        fitted = fitted[(fitted > arm.wave_range[0]) & (fitted < arm.wave_range[1])]
        same = len(fitted) == len(lines) and np.allclose(fitted, lines, atol=1e-6)
        ex.check("comb line list", same, f"{len(fitted)} lines from the comb fit of {len(points)} arms, {len(lines)} "
                 "in the calibration file" + ("" if not same or len(fitted) != len(lines) else
                                              f"; largest difference {np.max(np.abs(fitted - lines)):.1e} A"))
        series = []
        for name, (sg, tp) in points.items():
            lam, r, k = comb_fit_points(sg, tp, wavenumber, info["n_range"])
            step = max(len(lam) // 900, 1)
            o = np.argsort(lam)[::step]
            # the line itself: the median over the calibration fibers, as in the fit
            ids, counts = np.unique(k, return_counts=True)
            ids = ids[counts >= 3]
            med_w = np.array([np.median(lam[k == i]) for i in ids])
            med_r = np.array([np.median(r[k == i]) for i in ids])
            # the fit rejects lines beyond 4 robust sigma (fit_comb); the robust scatter of the lines of the arm
            rob = 1.4826 * float(np.median(np.abs(med_r - np.median(med_r))))
            series.append(dict(arm=name.split("_")[1].lower(), n=int(len(lam)), wave=rnd(lam[o], 1), res=rnd(r[o], 3),
                               range=[round(float(lam.min()), 1), round(float(lam.max()), 1)],
                               med_wave=rnd(med_w, 1), med_res=rnd(med_r, 4), rob=round(rob, 4),
                               med_kept=(np.abs(med_r - np.median(med_r)) < 4 * rob).astype(int).tolist()))
        etalon = dict(series=series, rms=info["rms_pix"], gap_mm=info["gap_mm"], knot=info["knot_spacing"],
                      n_fitted=info["n_fitted"])
    # One comb line in every fiber: its row against the slit position (the slitlets have offsets).
    def line_rows(c, wave_range=None):
        w = np.sort(np.asarray(c.comb_lines, float))
        lam0 = float(w[len(w) // 2])
        r = np.array([np.interp(lam0, c.wave[k], np.arange(c.wave.shape[1])) if np.isfinite(c.wave[k]).all() else np.nan
                      for k in range(c.traces.nfiber)])
        o = np.argsort(c.traces.centers(np.array([c.traces.ny // 2]))[:, 0])
        return dict(wave=round(lam0, 2), fps=c.fps[o].tolist(), row=rnd(r[o] - np.nanmedian(r), 2))

    slit = dict(lrs=dict(line_rows(cal), label=arm_label(ex.arm_name)))
    hr_t = {}
    hr_path = ex.reduced / "calib" / f"calib_HR_{ex.arm_name.split('_')[1]}.fits"
    if hr_path.exists() and ex.spec != "HR":
        hr = FiberCalibration.load(hr_path)
        slit["hrs"] = dict(line_rows(hr), label=arm_label(hr.arm))
        prop = hr.meta["boot"]["propagation"]
        hr_t = dict(hr_wide=str(prop.get("n_wide_offset", "")),
                    hr_wide_px=f"{prop.get('wide_offset_px_max', np.nan):.0f}")
        del hr
    # The comb lines of every 32nd fiber against the final wavelengths.
    rp, rr, res_step = [], [], 32
    for k in np.argsort(ex.centers)[::res_step]:
        lam, v = comb_line_offsets(cf[k], np.sqrt(cv[k]), cal.wave[k], lines)
        if len(lam):
            d = np.abs(np.interp(lam, cal.wave[k], np.gradient(cal.wave[k])))
            rp += list(np.interp(lam, cal.wave[k], rows))
            rr += list(v / C_KMS * lam / d)
    hi = float(np.nanpercentile(comb_im.data, 99.7))
    # Blocks of two fiber pitches across the slit: blocks that do not fit the pitch give a pattern of rings.
    two = int(round(2 * ex.pitch))
    imgs = dict(comb=out.png("s06_comb", to8(block(comb_im.data, 8, two), 0, hi, 0.05), (0, ex.ny),
                             (0, ex.nx // two * two), 64))
    xs = np.sort(ex.centers)
    gaps = np.diff(xs)
    j = int(np.argmin(np.abs(0.5 * (xs[1:] + xs[:-1]) - ex.nx / 2) + 1e6 * (gaps < 2.0 * ex.pitch)))
    cx0, cy0 = int(round(0.5 * (xs[j] + xs[j + 1]) - 70)), int(mid) - 160
    imgs["crop"] = out.png("s06_comb_crop", to8(comb_im.data[cy0:cy0 + 320, cx0:cx0 + 140], 0, hi, 0.05),
                           (cy0, cy0 + 320), (cx0, cx0 + 140))
    # The slit end with the calibration fiber, in the arc-lamp frame: only the calibration fibers have light.
    low = ex.centers[k0] < ex.nx / 2
    science = ex.centers[kind != "SIMCAL"]
    edge_x = 0.5 * ((science.min() + ex.centers[(kind == "SIMCAL") & (ex.centers < science.min())].max()) if low
                    else (science.max() + ex.centers[(kind == "SIMCAL") & (ex.centers > science.max())].min()))
    ax0 = int(np.clip(edge_x - (90 if low else 50), 0, ex.nx - 140))
    hi_a = float(np.nanpercentile(arc_im.data[cy0:cy0 + 320, ax0:ax0 + 140], 99.5))
    imgs["arc"] = out.png("s06_arc_crop", to8(arc_im.data[cy0:cy0 + 320, ax0:ax0 + 140], 0, hi_a, 0.05),
                          (cy0, cy0 + 320), (ax0, ax0 + 140))
    imgs["arc_comb"] = out.png("s06_arc_comb_crop", to8(comb_im.data[cy0:cy0 + 320, ax0:ax0 + 140], 0, hi, 0.05),
                               (cy0, cy0 + 320), (ax0, ax0 + 140))
    arc, prop, comb = boot["arc"], boot["propagation"], boot["comb"]
    excluded = np.asarray(arc.get("excluded", []), float)  # blends of the line list that the arc fit does not use
    rms = cal.arc_qc[:, 1]
    step_max = float(np.nanmax(np.abs(np.diff(np.array(slit["lrs"]["row"], float)))))
    t = dict(n_simcal=str(arc["n_fibers"]), arc_rms=f"{arc['rms_px_median']:.3f}",
             arc_seed="1" if arc.get("seed") else "", n_arc_lines=str(len(idx)), n_comb=str(len(lines)),
             comb_rms=f"{comb['rms_pix']:.3f}", gap_mm=f"{comb['gap_mm']:.3f}",
             spacing_lo=f"{prop['comb_spacing_px_min']:.0f}", spacing_hi=f"{prop['comb_spacing_px_max']:.0f}",
             n_forward=str(prop["n_forward"]),
             rms=f"{np.nanmedian(rms):.3f}", rms_kms=f"{np.nanmedian(rms) * ex.km_per_px:.2f}",
             disp=f"{ex.disp:.3f}", fps=str(cal.fps[k0]), lrs_range=f"{step_max:.1f}", n_res=str(len(rr)),
             res_step=str(res_step), **hr_t)
    if etalon:  # the robust scatter of the lines of each arm about the fit
        parts = [f"{q['rob']:.3f} ({q['arm']})" for q in etalon["series"]]
        t["comb_arms"] = ", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else parts[0]
    out.json("s06", dict(
        t=t, img=imgs, ny=ex.ny, nx=ex.nx, fiber=k0, fps=int(cal.fps[k0]), x=round(float(ex.centers[k0]), 1), zoom=zoom,
        arc=rnd(np.nan_to_num(af[k0]), 0), comb=rnd(np.nan_to_num(cf[k0]), 0),
        ident=dict(pix=rnd(pix_id, 2), wave=rnd(cat, 3), res=rnd(res, 3),
                   used=[int(np.min(np.abs(excluded - w)) > 0.01) if len(excluded) else 1 for w in cat]),
        comb_lines=dict(pix=rnd(cdet["pix"][cidx], 2), wave=rnd(ccat, 3)),
        wave_rows=list(range(0, ex.ny, 64)) + [ex.ny - 1], wave=rnd(cal.wave[k0][list(range(0, ex.ny, 64)) + [-1]], 3),
        etalon=etalon, slit=slit, res=dict(pix=rnd(rp, 0), res=rnd(rr, 3))))


BLOCK_FRAMES = 16  # exposures of the night (the example and others) in the figures of the halo and of the comb drift


def sim_drifts(exposure, cal, centers):
    """The comb drift of each calibration fiber of an exposure: ``[dict(fps, x, v, e, n)]`` (``comb_drift``)."""
    out = []
    for k in np.nonzero(exposure.kind == "SIMCAL")[0]:
        v, e, n = comb_drift(exposure.flux[k], exposure.err[k], exposure.wave[k], cal.comb_lines)
        if n:
            out.append(dict(fps=int(cal.fps[k]), x=round(float(centers[k]), 1), v=round(v, 3), e=round(e, 3), n=n))
    return out


def block_values(ex: Example):
    """Halo points and comb drifts of up to ``BLOCK_FRAMES - 1`` other exposures of the arm on the night of the example.

    The exposures are spread in time. Each one gets the first extraction of the example; only the small values of
    the figures stay in memory. Returns ``[dict(frame, halo=(x, y), sim=[...])]``.
    """
    def run():
        names = sorted(q.name[len(ex.arm_name) + 1:-len("_fibers.fits")]
                       for q in ex.reduced.glob(f"{ex.arm_name}_2*T??????_fibers.fits"))
        names = [n for n in names if n != ex.frame]
        if not names:
            return []
        spread = np.linspace(0, len(names) - 1, min(BLOCK_FRAMES - 1, len(names))).round().astype(int)
        out = []
        for name in sorted({names[i] for i in spread}):
            o = Example(ex.raw_dir, ex.reduced, ex.arm_name, name)
            o._cache["frames"] = ex.frames()
            exposure = o.exposure()[0]
            q = fp.halo_points(exposure, o.cal, ex.arm.halo_profile, ex.arm.halo_rows, ex.arm.halo_along)
            out.append(dict(frame=name, halo=(q[1], q[2]) if q is not None else (np.zeros(0), np.zeros(0)),
                            sim=sim_drifts(exposure, o.cal, ex.centers)))
            del o, exposure
        return out
    return ex.cached("block", run)


def halo_bins(x, y, nbins=8, min_points=5):
    """Means of the halo points in bins of the light of the neighbors: ``[x, y, error of y, n]`` of each bin.

    The first bin ends at 100 e- per row; the others are equal in the
    logarithm of the light, up to the largest value.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < min_points or x.max() <= 100:
        return []
    edges = np.r_[x.min() - 1, np.geomspace(100, x.max() * 1.001, nbins)]
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x > a) & (x <= b)
        if m.sum() >= min_points:
            out.append([round(float(x[m].mean()), 1), round(float(y[m].mean()), 3),
                        round(float(y[m].std(ddof=1) / np.sqrt(m.sum())), 3), int(m.sum())])
    return out


def step_halo(ex: Example, out: Output):
    """Step 7: halo of the fibers (``fiber.pipeline.fit_crosstalk``) and cosmic-ray rows (``cosmic_ray_rows``)."""
    cal, arm, h = ex.cal, ex.arm, ex.header
    exposure, cr = ex.exposure()
    s = ex.science()
    profile = arm.halo_profile
    # The points of a halo fit for the first extraction of the example (the coefficient of the header comes from
    # the second extraction of all exposures).
    points = fp.halo_points(exposure, cal, profile, arm.halo_rows, arm.halo_along)
    ks, x, r = points if points is not None else (np.zeros(0, int), np.zeros(0), np.zeros(0))
    c1, c1_applied = (float(sf(h, k, np.nan)) for k in ("CROSSTALK", "CROSSTALK_APPLIED"))
    offset = np.polyfit(x, r, 1)[1] if len(x) > 4 and np.ptp(x) > 0 else np.nan
    pts = [dict(fps=int(cal.fps[k]), x=round(a, 1), y=round(b, 2)) for k, a, b in zip(ks, x, r)]
    # The same points in other exposures of the night: the fit of the pipeline takes all exposures of the block.
    block = block_values(ex)
    more = [dict(x=round(float(a), 1), y=round(float(b), 2)) for b_ in block for a, b in zip(*b_["halo"])]
    pick = [b_["frame"] for b_ in block]
    bins = halo_bins(np.r_[x, [q["x"] for q in more]], np.r_[r, [q["y"] for q in more]])
    dd = np.linspace(1, profile[0][-1] + 2, 131)
    # The cosmic-ray test on the first extraction (before its rows are masked).
    ff, err = s["ff"], s["err"]
    kind = ex.kind
    p = defaults(cosmic_ray_rows)
    near = median_filter(np.nan_to_num(ff), size=(1, p["width"]), mode="nearest")
    cont = median_filter(np.nan_to_num(ff), size=(1, p["wide"]), mode="nearest")
    best, score = None, -np.inf
    for k, y in zip(*np.nonzero(cr)):
        if kind[k] not in ("OBJECT", "SKY") or not 60 <= y < ex.ny - 60 or cr[k, y - 3:y + 4].sum() > 2:
            continue
        seg = ff[k, y - 40:y + 41]
        if not np.isfinite(seg).all() or cont[k, y] <= 0:
            continue
        if abs(near[k, y] - cont[k, y]) > 3 * err[k, y]:
            continue  # a hit on a sky line or a stellar line: not a clear example
        sc = (ff[k, y] - cont[k, y]) / err[k, y] / max(np.std(seg[np.abs(np.arange(-40, 41)) > 3]) / err[k, y], 1)
        if sc > score:
            best, score = (int(k), int(y)), sc
    k, y = best
    ys = np.arange(y - 40, y + 41)
    col = int(round(s["traces"].center(k, y)))
    im = s["im"].data
    cut = im[y - 12:y + 13, col - 24:col + 25]
    img = out.png("s07_cr", to8(cut, float(np.percentile(cut, 1)), float(np.percentile(cut, 99.5)), 0.05),
                  (y - 12, y + 13), (col - 24, col + 25))
    t = dict(c1=f"{c1:.2e}", c1_pct=f"{100 * c1:.2f}", n_exp=str(1 + len(pick)),
             w2=f"{100 * halo_weight(2.0, profile):.0f}", w3=f"{100 * halo_weight(3.0, profile):.0f}",
             far_from=f"{profile[0][min(11, len(profile[0]) - 1)]:.0f}",
             w_far=f"{100 * profile[1][min(11, len(profile[1]) - 1)]:.2g}",
             width=str(p["width"]), wide=str(p["wide"]), cr_fps=str(cal.fps[k]), cr_row=str(y),
             cr_rows=str(int(sf(h, "CR_ROWS", 0))),
             cr_pct=f"{100 * float(sf(h, 'CR_ROWS', 0)) / (ex.ny * cal.traces.nfiber):.2f}")
    # The halo along the dispersion: its kernel in pixels at the fiber pitch of the detector center.
    centers = cal.traces.centers(np.arange(ex.ny))[:, ex.ny // 2]
    pitch = float(np.median(np.diff(np.sort(centers))))
    t.update(along_px=f"{arm.halo_along * pitch:.0f}", along=f"{arm.halo_along:g}")
    out.json("s07", dict(
        t=t, halo=dict(points=pts, more=more, bins=bins, n_exp=1 + len(pick), c1=c1, applied=c1_applied,
                       offset=rnd(offset, 2), d=rnd(dd, 2),
                       weight=rnd(halo_weight(dd, profile), 5), nodes=[list(profile[0]), list(profile[1])]),
        cr=dict(rows=ys.tolist(), flux=rnd(ff[k, ys], 1), near=rnd(near[k, ys], 1), cont=rnd(cont[k, ys], 1),
                hit=cr[k, ys].astype(int).tolist(), fps=int(cal.fps[k]), row=y, col=col, type=str(kind[k])),
        img=dict(cr=img)))


def sky_exposure(sp):
    """A product before the sky subtraction, as an exposure for the sky functions of the pipeline.

    The spectra of a product are on the flux scale of the fiber (column
    ``flux_scale``: the sky throughput of the reference arm). The sky model
    of the pipeline uses the throughput of the arm itself
    (``sky_scale_applied``), so the function changes the values back to it.
    """
    t = sp.order_table
    factor = np.ones(len(sp.orders))
    if "flux_scale" in t:
        factor = np.asarray(t["flux_scale"], float) / np.asarray(t["sky_scale_applied"], float)
    factor = np.where(np.isfinite(factor) & (factor > 0), factor, 1.0)[:, None]
    # The sky step uses no other values of the exposure.
    return FiberExposure(None, sp.header, sp.wave, (sp.flux + sp.sky) * factor, sp.err * factor, t["type"], t["name"],
                         np.asarray(t["ra"], float), np.asarray(t["dec"], float), 0.0, leak=None, sat_counts=None,
                         assigned=None, dvar=None, converged=None)


def continuum_residuals(wave, flux, err, model, fibers):
    """Residual of the sky continuum of each fiber against a sky model, as a fraction of the continuum.

    As in ``fiber.pipeline.subtract_sky``: a weighted fit of the residual to
    the continuum of the model, on the pixels without strong sky lines and
    outside the nebular windows. NaN for a fiber with fewer than 300 pixels.
    """
    delta = np.full(len(fibers), np.nan)
    for i, k in enumerate(fibers):
        m = model(wave[k])
        lines = sky_lines_only(m)
        cont = m - lines
        ok = (np.isfinite(m) & np.isfinite(flux[k]) & np.isfinite(err[k]) & (err[k] > 0) & (cont > 0)
              & (lines < 0.5 * cont) & ~nebular_mask(wave[k]))
        if ok.sum() > 300:
            w = 1.0 / err[k][ok] ** 2
            delta[i] = np.sum(w * (flux[k] - m)[ok] * cont[ok]) / np.sum(w * cont[ok] ** 2)
    return delta


def edge_values(radius, applied, kind):
    """The sky throughput at the field edge: a dict with ``part`` and ``gain``.

    ``part`` is the fraction of the sky and target fibers beyond
    ``EDGE_RADIUS``. ``gain`` is the median applied throughput of these
    fibers over that of the fibers inside ``CENTER_RADIUS``, minus 1.
    """
    use = np.isin(kind, ("SKY", "OBJECT")) & np.isfinite(radius) & np.isfinite(applied)
    outer, inner = use & (radius > EDGE_RADIUS), use & (radius < CENTER_RADIUS)
    gain = float(np.median(applied[outer]) / np.median(applied[inner]) - 1) if outer.any() and inner.any() else np.nan
    return dict(part=float(outer.sum() / max(use.sum(), 1)), gain=gain)


def step_sky(ex: Example, out: Output):
    """Step 8: the sky model of the sky fibers, the corrections of each fiber, and the sky subtraction."""
    sp, h = ex.spectrum(), ex.header
    t_ = sp.order_table
    kind = t_["type"]
    exposure = sky_exposure(sp)
    before, err = exposure.flux, exposure.err
    sky_idx = exposure.sky_fibers()
    model = master_sky([sp.wave[k] for k in sky_idx], [before[k] for k in sky_idx], [err[k] for k in sky_idx])
    used = sky_idx[model.used]
    # The brightest sky line: the pixels of all sky fibers sample it at sub-pixel steps.
    ksky = used[0]
    wl = float(sp.wave[ksky][int(np.nanargmax(sp.sky[ksky][200:-200])) + 200])
    lo, hi = wl - 8 * ex.disp, wl + 8 * ex.disp
    pts = []
    for k in used:
        m = (sp.wave[k] > lo) & (sp.wave[k] < hi) & np.isfinite(before[k])
        pts.append(dict(fps=int(sp.orders[k]), w=rnd(sp.wave[k][m], 3), f=rnd(before[k][m], 0)))
    wf = np.linspace(lo, hi, 481)
    # The continuum of the sky fibers across the field, and the plane through it (moonlight).
    x, y = field_positions(exposure.ra, exposure.dec, used)
    delta = continuum_residuals(sp.wave, before, err, model, used)
    g, g_err, in_fit, _, _ = continuum_gradient(delta, x[used], y[used])
    length = float(np.hypot(*g))
    ex.check("gradient of the sky continuum", abs(length - float(sf(h, "SKY_GRADIENT", np.nan))) < 0.01,
             f"recomputed from the product {100 * length:.1f}% per degree, header "
             f"{100 * float(sf(h, 'SKY_GRADIENT', np.nan)):.1f}%")
    obj = np.nonzero((kind == "OBJECT") & np.isfinite(x))[0]
    # The corrections of each fiber from its sky lines: measured in this exposure, and applied.
    def px(key):
        return np.asarray(t_[key], float) / ex.disp

    order = np.argsort(ex.centers)
    is_sky = np.zeros(len(kind), bool)
    is_sky[sky_idx] = True
    fibers = dict(fps=sp.orders[order].tolist(), type=[str(v)[:2] for v in kind[order]],
                  shift=rnd(px("sky_shift_applied")[order], 4),
                  scale=rnd(np.asarray(t_["sky_scale_applied"])[order], 4),
                  flux_scale=rnd(np.asarray(t_["flux_scale"])[order], 4) if "flux_scale" in t_ else None)
    radius = fp.field_radius(exposure)
    measured = [dict(fps=int(sp.orders[k]), v=rnd(px("sky_shift")[k], 4), ve=rnd(px("sky_shift_err")[k], 4),
                     a=rnd(t_["sky_scale"][k], 4), ae=rnd(t_["sky_scale_err"][k], 4), r=rnd(radius[k], 3))
                for k in sky_idx]
    fibers["radius"] = rnd(radius[order], 3)
    # The throughput profile of the calibration block against the distance from the field center.
    nodes = int(sf(h, "SCALE_PROFILE_NODES", 0) or 0)
    profile = (np.array([sf(h, f"SCALE_PROFILE_R{j}", np.nan) for j in range(1, nodes + 1)], float),
               np.array([sf(h, f"SCALE_PROFILE_T{j}", np.nan) for j in range(1, nodes + 1)], float)) if nodes else None
    r_max = float(np.nanmax(radius)) if np.isfinite(radius).any() else np.nan
    r_curve = np.linspace(0.0, r_max, 121) if np.isfinite(r_max) else np.zeros(0)
    edge = edge_values(radius, np.asarray(t_["sky_scale_applied"], float), kind)
    ex.check("sky throughput at the field edge", profile is not None and edge["gain"] > 0.05,
             f"profile of {nodes} nodes; the fibers beyond {EDGE_RADIUS} degrees ({100 * edge['part']:.0f}% of the "
             f"fibers) have a sky throughput {100 * edge['gain']:.0f}% above the fibers inside "
             f"{CENTER_RADIUS} degrees")
    shift_sky = px("sky_shift")[sky_idx] - px("sky_shift_applied")[sky_idx]
    # Sky subtraction of a faint target, in the part of the arm with the strongest group of sky lines.
    snr = np.nanmedian(sp.flux / sp.err, axis=1)
    quality = np.asarray(t_["quality"])
    cand = np.nonzero((kind == "OBJECT") & (quality == 0) & np.isfinite(snr))[0]
    star = int(cand[np.argmin(np.abs(snr[cand] - 5.0))])
    lines = np.nan_to_num(sky_lines_only(sp.sky[star]))
    lines[np.abs(sp.wave[star] - wl) < 20] = 0  # not the brightest line: its neighbors would not show
    width = int(round(170 / ex.disp))
    csum = np.cumsum(np.r_[0, lines])
    i0 = int(np.argmax(csum[width:] - csum[:-width]))
    m = slice(i0, i0 + width)
    t = dict(n_sky=f"{sf(h, 'N_SKY', np.nan):.0f}", knots=f"{1 / np.clip(12 / len(used), 0.5, 1.0):.0f}",
             line=f"{wl:.1f}", tau_scale=f"{100 * sf(h, 'SKY_SCALE_TAU', np.nan):.0f}",
             shift_resid=f"{robust_sigma(shift_sky):.3f}", shift_rms=f"{robust_sigma(px('sky_shift')[sky_idx]):.3f}",
             chi2=f"{sf(h, 'SKY_CHI2', np.nan):.2f}", chi2_cv=f"{sf(h, 'SKY_CHI2_CV', np.nan):.2f}",
             gradient=f"{100 * sf(h, 'SKY_GRADIENT', np.nan):.1f}",
             gradient_err=f"{100 * sf(h, 'SKY_GRADIENT_ERR', np.nan):.1f}",
             gradient_applied="1" if sf(h, "SKY_GRADIENT_APPLIED", 0) else "", gradient_min=f"{fp.GRADIENT_NSIGMA:.0f}",
             star_snr=f"{snr[star]:.0f}", edge_radius=f"{EDGE_RADIUS:.2f}", edge_part=f"{100 * edge['part']:.0f}",
             edge_gain=f"{100 * edge['gain']:.0f}")
    out.json("s08", dict(
        t=t, fibers=fibers, measured=measured, master=dict(points=pts, w=rnd(wf, 3), f=rnd(model(wf), 0), line=wl),
        profile=dict(r=rnd(r_curve, 3), t=rnd(fp.profile_at(profile, r_curve), 4)),
        field=dict(x=rnd(x[used], 3), y=rnd(y[used], 3), delta=rnd(100 * delta, 2), used=in_fit.astype(int).tolist(),
                   g=rnd(100 * g, 2), tx=rnd(x[obj], 2), ty=rnd(y[obj], 2)),
        star=dict(fps=int(sp.orders[star]), w=rnd(sp.wave[star][m], 2), before=rnd((sp.flux + sp.sky)[star][m], 0),
                  sky=rnd(sp.sky[star][m], 0), after=rnd(sp.flux[star][m], 0), err=rnd(sp.err[star][m], 0))))


def step_zero_point(ex: Example, out: Output):
    """Step 9: comb drift, offset to the sky lines, tilts, and the barycentric correction of each fiber."""
    cal, h = ex.cal, ex.header
    night = ex.night()
    mjd0 = night[0][1]["MJD-MID"]

    def val(hd, key):
        v = sf(hd, key)
        return None if v is None or isinstance(v, str) else round(float(v), 4)

    exposures = [dict(frame=f, ut=round(float(ut_hours(hd["MJD-MID"], mjd0)), 4), exptime=round(float(hd["EXPTIME"])),
                      comb=val(hd, "SIMCAL_DRIFT_KMS"), comb_err=val(hd, "SIMCAL_DRIFT_ERR_KMS"),
                      sky=val(hd, "SKY_ZERO_KMS"), sky_err=val(hd, "SKY_ZERO_ERR_KMS"),
                      applied=val(hd, "DRIFT_APPLIED_KMS"), applied_err=val(hd, "DRIFT_APPLIED_ERR_KMS"),
                      offset=val(hd, "LAMP_SKY_OFFSET_KMS"), slit=val(hd, "SIMCAL_TILT_KMS"),
                      slit_err=val(hd, "SIMCAL_TILT_ERR_KMS"), source=str(sf(hd, "DRIFT_SOURCE", "")),
                      main=f == ex.frame) for f, hd in night]
    # The comb drift of each calibration fiber of the example, from the first extraction.
    exposure, _ = ex.exposure()
    qc = measure_comb_drift(exposure, cal)
    ex.check("comb drift of the calibration fibers",
             abs(qc.get("simcal_drift_kms", np.nan) - float(sf(h, "SIMCAL_DRIFT_KMS", np.nan))) < 0.05,
             f"first extraction {qc.get('simcal_drift_kms', np.nan):+.3f} km/s, product header "
             f"{float(sf(h, 'SIMCAL_DRIFT_KMS', np.nan)):+.3f}")
    sim = sim_drifts(exposure, cal, ex.centers)
    # Each calibration fiber has a constant of its own, the same in every exposure (fiber.pipeline.comb_drift_errors):
    # the median over the exposures of the night of its residual about the line of each exposure. The figure shows
    # the drift of each fiber with and without it.
    lim = (ex.centers.min(), ex.centers.max())
    resid = {}
    for drifts in [sim] + [b_["sim"] for b_ in block_values(ex)]:
        if len(drifts) > 2:
            v0, slope, _, x0 = comb_tilt([q["x"] for q in drifts], [q["v"] for q in drifts],
                                         [q["e"] for q in drifts], lim)
            for q in drifts:
                resid.setdefault(q["fps"], []).append(q["v"] - (v0 + slope * (q["x"] - x0)))
    for q in sim:
        r_ = resid.get(q["fps"], [])
        q["c"] = round(float(np.median(r_)), 3) if len(r_) >= fp.COMB_CONSTANT_MIN_EXPOSURES else None
    line = None
    if len(sim) > 2:
        v0, slope, _, x0 = comb_tilt([q["x"] for q in sim], [q["v"] for q in sim], [q["e"] for q in sim],
                                     (ex.centers.min(), ex.centers.max()))
        line = dict(v0=round(v0, 4), slope=rnd(slope, 7), x0=round(x0, 1),
                    range=rnd([ex.centers.min(), ex.centers.max()], 1))
    # The tilt of the wavelength scale along an arm: the arms of the spectrograph whose products have it.
    tilts = []
    for arm in ex.arms():
        rows = [(f, hd) for f, hd in ex.night(arm) if sf(hd, "TILT_APPLIED") is not None]
        if not rows:
            continue
        hd0 = dict(rows).get(ex.frame, rows[0][1])
        curve = [dict(w=float(sf(hd0, f"CURVE_W{j}")), v=float(sf(hd0, f"CURVE_V{j}")), e=float(sf(hd0, f"CURVE_E{j}")))
                 for j in range(1, int(sf(hd0, "CURVE_NODES", 0)) + 1)]
        tilts.append(dict(arm=arm.split("_")[1].lower(), pivot=float(sf(hd0, "TILT_PIVOT", np.nan)), curve=curve,
                          source=str(sf(hd0, "TILT_SOURCE", "")),
                          exposures=[dict(ut=round(float(ut_hours(hd["MJD-MID"], mjd0)), 4), sky=val(hd, "SKY_SLOPE"),
                                          sky_err=val(hd, "SKY_SLOPE_ERR"), comb=val(hd, "COMB_SLOPE"),
                                          applied=val(hd, "TILT_APPLIED"), applied_err=val(hd, "TILT_APPLIED_ERR"),
                                          main=f == ex.frame) for f, hd in rows]))
    # The barycentric correction of each fiber of the example.
    sp = ex.spectrum()
    t_ = sp.order_table
    ra, dec = np.asarray(t_["ra"], float), np.asarray(t_["dec"], float)
    ok = np.isfinite(ra) & np.isin(t_["type"], ["OBJECT", "SKY"])
    x, y = field_positions(ra, dec, ok)
    bc = (np.asarray(t_["barycorr"], float) - h["BARYCORR"]) * 1000.0
    fib = dict(x=rnd(x[ok], 3), y=rnd(y[ok], 3), bc=rnd(bc[ok], 1), type=[str(v)[:2] for v in t_["type"][ok]])
    main = next(e for e in exposures if e["main"])
    with_sky = [e for e in exposures if e["sky"] is not None and e["comb"] is not None]
    off = np.array([e["sky"] - e["comb"] for e in with_sky])
    combs = [e["comb"] for e in exposures if e["comb"] is not None]
    consts = [q["c"] for q in sim if q.get("c") is not None]
    t = dict(n_exp=str(len(exposures)), comb=f"{main['comb']:+.2f}", comb_err=f"{main['comb_err']:.2f}",
             has_const="1" if len(consts) > 2 else "",
             const_lo=f"{min(consts):+.2f}" if consts else "", const_hi=f"{max(consts):+.2f}" if consts else "",
             sky=f"{main['sky']:+.2f}" if main["sky"] is not None else "", applied=f"{main['applied']:+.2f}",
             sky_err=f"{main['sky_err']:.2f}" if main["sky_err"] is not None else "",
             applied_err=f"{main['applied_err']:.2f}", applied_px=f"{abs(main['applied']) / ex.km_per_px:.2f}",
             offset=f"{main['offset']:+.2f}" if main["offset"] is not None else "",
             offset_med=f"{np.median(off):+.2f}" if len(off) else "",
             offset_sd=f"{np.std(off):.2f}" if len(off) else "",
             comb_lo=f"{min(combs):+.1f}" if combs else "", comb_hi=f"{max(combs):+.1f}" if combs else "",
             slit=f"{main['slit']:+.2f}" if main["slit"] is not None else "",
             slit_err=f"{main['slit_err']:.2f}" if main["slit_err"] is not None else "",
             has_tilt="1" if tilts else "", tilt_arms=" and ".join(f"the {v['arm']} arm" for v in tilts),
             has_curve="1" if any(v["curve"] for v in tilts) else "",
             bc=f"{h['BARYCORR']:+.2f}", bc_spread=f"{np.ptp(bc[ok]):.0f}",
             field_size=f"{2 * np.max(np.hypot(x[ok], y[ok])):.1f}")
    if tilts:  # the tilt of the exposure in the reddest arm with a tilt
        v = tilts[-1]
        e = next((q for q in v["exposures"] if q["main"]), v["exposures"][0])
        t.update(tilt_arm=v["arm"], tilt=signed(e["applied"], 2),
                 tilt_err=f"{e['applied_err']:.2f}" if e["applied_err"] is not None else "")
    out.json("s09", dict(t=t, exposures=exposures, sim=sim, line=line, tilts=tilts, fibers=fib,
                         mjd0=float(np.floor(mjd0))))


# ---- velocities (the tables of measure_velocities.py) -------------------------------------------
def read_velocities(rv_dir, min_peak=0.3):
    """The velocities of ``measure_velocities.py measure`` with the selection and the errors of its ``summarize``.

    A velocity counts with a correlation peak above ``min_peak`` and a
    finite error. ``rv_err`` becomes the error of the fit and of the zero
    point of the exposure; ``pair_err`` has the comb drift error in place of
    the zero point error (two exposures of a night share the offset between
    lamp and sky).
    """
    rows = []
    for path in sorted(Path(rv_dir).glob("rv_*.csv")):
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle):
                try:
                    v = {k: float(r[k]) for k in ("mjd", "snr", "rv", "rv_err", "peak")}
                except (KeyError, ValueError):
                    continue
                if not v["peak"] > min_peak or not np.isfinite(v["rv_err"]):
                    continue
                zero, comb = r.get("zero_err"), r.get("comb_err")
                fit = v["rv_err"]
                v["rv_err"] = float(np.hypot(fit, float(zero))) if zero not in (None, "") else fit
                v["pair_err"] = float(np.hypot(fit, float(comb))) if comb not in (None, "") else v["rv_err"]
                rows.append(dict(night=r["night"], arm=r["arm"], name=r["name"], **v))
    return rows


def gaia_velocities(path, max_error=1.0):
    """``{target name: Gaia velocity}`` for the stars with an error below ``max_error`` and no close neighbor.

    DR3 velocities (``ref_epoch < 2017`` or missing) with ``grvs_mag`` of 11 or
    more get the correction of Katz et al. (2023, equation 5); DR4 velocities
    (``ref_epoch >= 2017``) need no polynomial offset.
    """
    out = {}
    with open(path, newline="") as handle:
        for r in csv.DictReader(handle):
            if r.get("radial_velocity") in (None, "", "null") or int(r.get("neighbor") or 0):
                continue
            if float(r["radial_velocity_error"]) >= max_error:
                continue
            v, mag = float(r["radial_velocity"]), r.get("grvs_mag")
            is_dr4 = r.get("ref_epoch") not in (None, "", "null") and float(r["ref_epoch"]) >= 2017.0
            if not is_dr4 and mag not in (None, "", "null") and float(mag) >= 11:
                v -= 0.02755 * float(mag) ** 2 - 0.55863 * float(mag) + 2.81129
            out[r["name"]] = v
    return out


def gaia_offsets(rows, gaia):
    """Velocity minus Gaia for each star, arm and night: ``{arm: array of (difference, largest S/N)}``.

    The velocity of a star in one night is the inverse-variance mean of its exposures (errors of 0.05 km/s or more).
    """
    groups = {}
    for r in rows:
        if r["name"] in gaia:
            groups.setdefault((r["arm"], r["night"], r["name"]), []).append(r)
    out = {}
    for (arm, _, name), group in groups.items():
        w = np.array([1 / max(g["rv_err"], 0.05) ** 2 for g in group])
        v = float(np.sum(w * np.array([g["rv"] for g in group])) / np.sum(w))
        out.setdefault(arm, []).append((v - gaia[name], max(g["snr"] for g in group)))
    return {arm: np.array(v) for arm, v in out.items()}


def repeat_pairs(rows):
    """Consecutive exposures of a star in one night: ``{arm: array of (smaller S/N, difference, its error)}``."""
    groups = {}
    for r in rows:
        groups.setdefault((r["arm"], r["night"], r["name"]), []).append(r)
    out = {}
    for (arm, _, _), group in groups.items():
        group.sort(key=lambda r: r["mjd"])
        for a, b in zip(group[:-1], group[1:]):
            out.setdefault(arm, []).append((min(a["snr"], b["snr"]), a["rv"] - b["rv"],
                                            float(np.hypot(a["pair_err"], b["pair_err"]))))
    return {arm: np.array(v) for arm, v in out.items()}


def thin(a, n):
    """At most about ``n`` rows of an array, at equal steps."""
    return a[::max(int(np.ceil(len(a) / n)), 1)]


SPECTRUM_BIN = 8  # pixels per point of the spectra of step 10


def arm_density(sp, k, exptime, nbin=SPECTRUM_BIN):
    """Binned wavelength, counts per second and Angstrom, sky in the same unit, and the error of the binned counts.

    The values of fiber ``k`` of a product, as means of ``nbin`` pixels; the error is that of the mean.
    """
    width = pixel_width(sp.wave[k])
    with np.errstate(invalid="ignore", divide="ignore"):
        f, sky, e = sp.flux[k] / width / exptime, sp.sky[k] / width / exptime, sp.err[k] / width / exptime
        err = np.sqrt(bin_mean(e**2, nbin) / np.maximum(bin_mean(np.isfinite(e).astype(float), nbin) * nbin, 1))
    return bin_mean(sp.wave[k], nbin), bin_mean(f, nbin), bin_mean(sky, nbin), err


def step_spectra(ex: Example, out: Output, args):
    """Step 10: the spectra of the three arms, their S/N, and the velocities of the stars against Gaia."""
    arms = ex.arms()
    specs = {a: ex.spectrum(a) for a in arms}
    main = specs[ex.arm_name]
    t_ = main.order_table
    exptime = float(ex.header["EXPTIME"])
    snr = {a: np.nanmedian(sp.flux / sp.err, axis=1) for a, sp in specs.items()}
    ok = t_["type"] == "OBJECT"
    for sp in specs.values():
        ok &= np.asarray(sp.order_table["quality"]) == 0
    cand = np.nonzero(ok & np.isfinite(snr[ex.arm_name]))[0]
    s_main = snr[ex.arm_name]
    picks = [int(cand[np.argmax(s_main[cand])])]
    for goal in (10.0, 3.0):
        rest = [k for k in cand if k not in picks]
        picks.append(int(rest[np.argmin(np.abs(s_main[rest] - goal))]))
    mags = {}
    if args.gaia:
        with open(args.gaia, newline="") as handle:
            mags = {r["name"]: float(r["phot_g_mean_mag"]) for r in csv.DictReader(handle)
                    if r.get("phot_g_mean_mag") not in (None, "", "null")}
    stars = []
    for k in picks:
        parts, ref = [], None
        for a in arms:
            w, f, sky, err = arm_density(specs[a], k, exptime)
            if a == ex.arm_name:
                ref = float(np.nanmedian(f))
            parts.append(dict(arm=a.split("_")[1].lower(), w=w, f=f, sky=sky, err=err, snr=round(float(snr[a][k]), 1)))
        for q in parts:
            q.update(w=rnd(q["w"], 1), f=rnd(q["f"] / ref, 3), sky=rnd(q["sky"] / ref, 3), err=rnd(q["err"] / ref, 3))
        name = str(t_["name"][k])
        stars.append(dict(fps=int(main.orders[k]), name=name, g=rnd(mags.get(name, np.nan), 1), arms=parts))
    obj = np.nonzero(t_["type"] == "OBJECT")[0]
    snr_data = {a.split("_")[1].lower(): rnd(snr[a][obj], 2) for a in arms}
    s_obj = s_main[obj]
    t = dict(n_obj=str(len(obj)), snr_med=f"{np.nanmedian(s_obj):.1f}",
             n_snr3=str(int(np.sum(s_obj > 3))), n_snr10=str(int(np.sum(s_obj > 10))),
             star_snr=f"{s_main[picks[0]]:.0f}",
             overlap_bg=f"{np.nanmin(specs[arms[1]].wave):.0f}–{np.nanmax(specs[arms[0]].wave):.0f}"
             if len(arms) == 3 else "",
             overlap_gr=f"{np.nanmin(specs[arms[2]].wave):.0f}–{np.nanmax(specs[arms[1]].wave):.0f}"
             if len(arms) == 3 else "")
    data = dict(stars=stars, snr=snr_data, exptime=exptime, bin=SPECTRUM_BIN)
    # Velocities of all nights: against Gaia and between two exposures (the tables of measure_velocities.py).
    if args.rv_dir and args.gaia and args.velocities:
        summary = json.loads(Path(args.velocities).read_text())
        rows = read_velocities(args.rv_dir)
        offsets = gaia_offsets(rows, gaia_velocities(args.gaia))
        pairs = repeat_pairs(rows)
        worst = max((abs(float(np.median(v[:, 0])) - summary[a]["gaia"]["median_offset_kms"]), a)
                    for a, v in offsets.items() if a in summary and summary[a].get("gaia", {}).get("stars"))
        ex.check("velocities against Gaia", worst[0] < 0.01, f"medians of the {len(offsets)} arms from the tables "
                 f"against the summary file: largest difference {worst[0]:.3f} km/s ({worst[1]})")
        gaia_pts, pair_pts, lines = {}, {}, {}
        for a in sorted(offsets):
            spec, color = a.split("_")
            v = thin(offsets[a][np.argsort(offsets[a][:, 1])], 220)
            gaia_pts.setdefault(spec, []).append(dict(arm=color.lower(), dv=rnd(v[:, 0], 2), snr=rnd(v[:, 1], 1),
                                                      n=int(len(offsets[a])),
                                                      median=round(float(np.median(offsets[a][:, 0])), 3)))
            if a in pairs:
                q = thin(pairs[a][np.argsort(pairs[a][:, 0])], 220)
                pair_pts.setdefault(spec, []).append(dict(arm=color.lower(), d=rnd(q[:, 1] / np.sqrt(2), 2),
                                                          snr=rnd(q[:, 0], 1), n=int(len(pairs[a]))))
        for name, e in summary.items():
            if name.startswith("_"):
                continue
            bins = []
            for key, v in e.items():
                if key.startswith("repeat_kms_snr_") and v.get("single_epoch_sigma") is not None:
                    lo, hi = key.split("_")[3:5]
                    bins.append(dict(lo=float(lo), hi=min(float(hi), 1000.0), sigma=v["single_epoch_sigma"],
                                     pairs=v["pairs"]))
            lines[name] = dict(bins=bins, gaia=(e.get("gaia") or {}).get("median_offset_kms"),
                               gaia_err=(e.get("gaia") or {}).get("offset_error_kms"),
                               stars=(e.get("gaia") or {}).get("stars"))
        t.update(has_rv="1", gaia_err_max=f"{defaults(gaia_velocities)['max_error']:g}",
                 n_nights=str(len({r["night"] for r in rows})))
        for name in ("HR_ALL", "LRA_ALL", "LRB_ALL"):
            if name in lines and lines[name]["gaia"] is not None:
                t[f"gaia_{name.split('_')[0].lower()}"] = f"{lines[name]['gaia']:+.2f}"
        data.update(gaia=gaia_pts, pairs=pair_pts, lines=lines)
    out.json("s10", dict(t=t, **data))


def step_fluxcal(ex: Example, out: Output, args):
    """Step 11: the sensitivity of an exposure from its stars with Gaia XP spectra, and the test star by star."""
    night = ex.reduced.name
    found = None
    for d in map(Path, args.fluxcal):
        if not (d / "fluxcal_stars.csv").exists():
            continue
        with open(d / "fluxcal_stars.csv", newline="") as handle:
            rows = [r for r in csv.DictReader(handle) if r["night"] == night and r["spectrograph"] == ex.spec]
        if rows and list(d.glob(f"sensitivity_{ex.spec}_*.npz")):
            found = (d, rows)
            break
    if found is None:
        print("  no flux calibration files of the night of the example: step 11 is not written", flush=True)
        return
    fdir, rows = found
    counts = {}
    for r in rows:
        counts[r["frame"]] = counts.get(r["frame"], 0) + 1
    frame = ex.frame
    if not (fdir / f"sensitivity_{ex.spec}_{frame}.npz").exists() or len(ex.arms(frame)) < 3:
        usable = [f for f in counts if (fdir / f"sensitivity_{ex.spec}_{f}.npz").exists() and len(ex.arms(f)) == 3
                  and ex.product(ex.arm_name, f).stat().st_size > 5e7]
        if not usable:
            print("  no exposure with a sensitivity function and three arm products: step 11 is not written",
                  flush=True)
            return
        frame = max(usable, key=lambda f: counts[f])
    rows = [r for r in rows if r["frame"] == frame]
    with np.load(fdir / f"sensitivity_{ex.spec}_{frame}.npz") as z:
        wave, log_s = z["wavelength"], z["log_sensitivity"]
    others = []
    for path in sorted(fdir.glob(f"sensitivity_{ex.spec}_*.npz")):
        if frame not in path.name:
            with np.load(path) as z:
                others.append(z["log_sensitivity"])
    level = np.nanmedian(log_s)

    def curve(a):
        return [rnd(np.exp(v - level), 4) for v in a]

    # The test: the residual of each star against the sensitivity from the other stars (fluxcal_residuals.npz).
    residuals = None
    if (fdir / "fluxcal_residuals.npz").exists():
        with np.load(fdir / "fluxcal_residuals.npz", allow_pickle=False) as z:
            sel = (z["frame"].astype(str) == frame) & (z["spectrograph"].astype(str) == ex.spec) & (
                z["night"].astype(str) == night)
            residuals = dict(wave=z["wave"], arm=z["arm"], r=z["residual"][sel], slit=z["slit"][sel].astype(int),
                             g=z["g"][sel].astype(float))
    tested = [r for r in rows if r.get("rms") not in (None, "")]
    bright = [r for r in tested if float(r["g"]) < BRIGHT_G]
    # Six stars from blue to red: in each of six groups of color, the star with the rms nearest to the median rms of
    # the bright stars (typical stars, not the best or the worst of each color).
    pool = sorted(bright if len(bright) >= 6 else tested, key=lambda r: float(r["bp_rp"]))
    typical = float(np.median([float(r["rms"]) for r in pool]))
    picked = [min(g, key=lambda r: abs(float(r["rms"]) - typical)) for g in np.array_split(np.array(pool, dtype=object),
                                                                                          min(6, len(pool)))]
    specs = [ex.spectrum(a, frame) for a in ex.arms(frame)]
    h = specs[1].header
    exptime = float(h["EXPTIME"])
    stars = []
    for r in picked:
        k = int(np.nonzero(specs[1].orders == int(r["slit"]))[0][0])
        parts, ref_c, ref_f = [], None, None
        for j, sp in enumerate(specs):
            w, f, _, _ = arm_density(sp, k, exptime, 12)
            good = np.isfinite(log_s[j])
            sens = np.interp(w, wave[good], log_s[j][good], left=np.nan, right=np.nan) if good.any() else w * np.nan
            with np.errstate(invalid="ignore"):
                cal_f = f / np.exp(sens)
            if j == 1:
                ref_c, ref_f = float(np.nanmedian(f)), float(np.nanmedian(cal_f))
            parts.append((w, f, cal_f))
        res = None
        if residuals is not None and np.any(residuals["slit"] == int(r["slit"])):
            rr = residuals["r"][np.nonzero(residuals["slit"] == int(r["slit"]))[0][0]]
            res = [dict(w=rnd(residuals["wave"][(residuals["arm"] == j) & np.isfinite(rr)], 0),
                        r=rnd(np.exp(rr[(residuals["arm"] == j) & np.isfinite(rr)]), 4)) for j in range(3)]
        stars.append(dict(fps=int(r["slit"]), name=r["name"], g=round(float(r["g"]), 2),
                          bp_rp=round(float(r["bp_rp"]), 2), rms=round(float(r["rms"]), 4),
                          snr=round(float(r["snr"]), 1), ratio=res,
                          arms=[dict(w=rnd(w, 1), counts=rnd(f / ref_c, 3), flux=rnd(c / ref_f, 3))
                                for w, f, c in parts]))
    band = None
    if residuals is not None and len(residuals["r"]):
        use = residuals["r"][residuals["g"] < BRIGHT_G] if np.sum(residuals["g"] < BRIGHT_G) >= 5 else residuals["r"]
        p16, p50, p84 = np.nanpercentile(np.exp(use), [16, 50, 84], axis=0)
        n = np.isfinite(use).sum(axis=0)
        band = []
        for j in range(3):
            m = (residuals["arm"] == j) & (n >= 5)
            band.append(dict(w=rnd(residuals["wave"][m], 0), lo=rnd(p16[m], 4), mid=rnd(p50[m], 4), hi=rnd(p84[m], 4)))
    rms_b = np.array([float(r["rms"]) for r in bright])
    rms_all = np.array([float(r["rms"]) for r in tested])
    t = dict(ut=str(h["DATE-OBS"])[11:16], other="1" if frame != ex.frame else "",
             same="" if frame != ex.frame else "1", n_stars=str(len(rows)), n_bright=str(len(bright)),
             bright_g=f"{BRIGHT_G:.1f}", rms_med=f"{100 * np.median(rms_b):.1f}" if len(rms_b) else "",
             below=f"{100 * np.mean(rms_b < 0.05):.0f}" if len(rms_b) else "", n_other=str(len(others)),
             step=f"{np.median(np.diff(wave)):.0f}", target="5", test_lo="4000", test_hi="9000")
    out.json("s11", dict(t=t, wave=rnd(wave, 0), sens=curve(log_s),
                         others=[[rnd(np.exp(v - np.nanmedian(o)), 3) for v in o] for o in others], stars=stars,
                         band=band, rms=dict(g=rnd([float(r["g"]) for r in tested], 2), rms=rnd(rms_all, 4)),
                         arms=[a.split("_")[1].lower() for a in ex.arms(frame)]))


# ---- scorecard: the targets of README.md against the summary files ------------------------------
STATES = ("met", "met with a condition", "not met", "not measured")
MIN_PAIRS = 10  # a value of the velocity tests needs this number of pairs (as measure_velocities.py summarize)
MIN_BRIGHT = 5  # an exposure counts in the flux calibration test with this number of bright stars
NEAR_LIMIT = 0.95  # a value inside its range that uses more than this part of the range gets a note of its row


def markdown_table(text, heading):
    """Rows of the first table of the section ``## heading``, as dictionaries with the column titles as keys."""
    lines = text.splitlines()
    start = next((i for i, line in enumerate(lines) if line.strip() == f"## {heading}"), None)
    if start is None:
        return []
    header, rows = None, []
    for line in lines[start + 1:]:
        if line.startswith("## "):
            break
        if not line.lstrip().startswith("|"):
            if header is not None:
                break
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if header is None:
            header = cells
        elif not set("".join(cells)) <= set("-: "):
            rows.append(dict(zip(header, cells)))
    return rows


def requirement(text):
    """The required value of one cell of the table "Targets", or None for a cell without a target.

    Returns ``dict(kind, lo, hi, text)``. The kinds: ``max`` (a value below
    ``hi``), ``abs`` (an offset whose size is below ``hi``), ``min`` (a
    fraction above ``lo``) and ``range`` (a value from ``lo`` to ``hi`` whose
    ideal value is 1). A percentage becomes a fraction.
    """
    t = text.strip().replace("−", "-").replace("–", "-")
    if t in ("", "-"):
        return None
    number = r"(\d+(?:\.\d+)?)"
    m = re.search(number + r"\s*±\s*" + number, t)
    if m:
        return dict(kind="range", lo=float(m[1]) - float(m[2]), hi=float(m[1]) + float(m[2]), text=t)
    m = re.search(number + r"\s*(?:-|to)\s*" + number, t)
    if m:
        return dict(kind="range", lo=float(m[1]), hi=float(m[2]), text=t)
    m = re.search(r"within\s+" + number + r"\s*%", t)
    if m:
        return dict(kind="range", lo=1 - float(m[1]) / 100, hi=1 + float(m[1]) / 100, text=t)
    m = re.search(r"([<>])\s*" + number + r"\s*(%)?", t)
    if m:
        value = float(m[2]) / (100 if m[3] else 1)
        if m[1] == ">":
            return dict(kind="min", lo=value, hi=None, text=t)
        return dict(kind="abs" if "offset" in t else "max", lo=None, hi=value, text=t)
    raise ValueError(f'no required value in the cell "{text}" of the table "Targets"')


def status_targets(path):
    """The table "Targets" of ``README.md``: one dict per row with the requirements of LRS and HRS."""
    rows = [dict(target=v["Target"], how=v.get("How measured", ""), LRS=requirement(v.get("LRS", "-")),
                 HRS=requirement(v.get("HRS", "-")))
            for v in markdown_table(Path(path).read_text(), "Targets") if v.get("Target")]
    if not rows:
        raise ValueError(f'no table "Targets" in {path}')
    return rows


def find_target(rows, *words):
    """The row of the table "Targets" whose first cell has all ``words`` (case does not matter)."""
    found = [r for r in rows if all(w.lower() in r["target"].lower() for w in words)]
    if len(found) != 1:
        raise ValueError(f'{len(found)} rows of the table "Targets" match {words}')
    return found[0]


def budget(req, value):
    """The part of the target range that a value uses: 0 is the ideal value, 1 the limit, more is beyond it."""
    kind = req["kind"]
    if kind == "max":
        return value / req["hi"]
    if kind == "abs":
        return abs(value) / req["hi"]
    if kind == "min":
        return (1.0 - value) / (1.0 - req["lo"])
    return (value - 1.0) / (req["hi"] - 1.0) if value >= 1.0 else (1.0 - value) / (1.0 - req["lo"])


def judge(req, value, err=None):
    """The state of one value against its requirement: ``met``, ``limit``, ``not_met`` or ``none``.

    ``limit``: the value is beyond the limit by less than its statistical
    error ``err``. ``none``: no value, or no requirement.
    """
    if req is None or value is None or not np.isfinite(value):
        return "none"
    if budget(req, value) <= 1.0:
        return "met"
    kind = req["kind"]
    if kind == "min":
        beyond = req["lo"] - value
    elif kind == "range":
        beyond = value - req["hi"] if value > req["hi"] else req["lo"] - value
    else:
        beyond = abs(value) - req["hi"]
    return "limit" if err is not None and np.isfinite(err) and beyond <= err else "not_met"


def spectrograph_of(series):
    """``LRS`` or ``HRS`` for an arm or spectrograph name (``LRA_GREEN``, ``HR_ALL``, ``LRB``)."""
    return "HRS" if series.startswith("HR") else "LRS"


def series_label(series):
    """``LRA_GREEN`` as ``LRS-A green``; ``HR_ALL`` as ``HRS, arms together``; ``LRB`` as ``LRS-B``."""
    spec, _, color = series.partition("_")
    name = SPECTROGRAPHS.get(spec, spec)
    return name if not color else f"{name}, arms together" if color == "ALL" else f"{name} {color.lower()}"


def mark(target, series, value, text, err=None, **extra):
    """One value of the scorecard: its state and its place on the track of its target."""
    req = target[spectrograph_of(series)]
    value = None if value is None or not np.isfinite(value) else float(value)
    state = judge(req, value, err)
    return dict(series=series, label=series_label(series), spec=series.split("_")[0], value=value, text=text,
                err=None if err is None else float(err), state=state,
                budget=None if value is None or req is None else round(float(budget(req, value)), 4),
                req=None if req is None else dict(kind=req["kind"], lo=req["lo"], hi=req["hi"]), **extra)


def named(m):
    """A value of the scorecard as text: ``LRS-B blue (1.27 ± 0.09)``."""
    return f"{m['label']} ({m['text']})"


def join(items):
    """``a``, ``a and b`` or ``a, b and c``."""
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1] if items else ""


def bound_holds(m):
    """True if the upper limit of a mark shows that its target holds (see :func:`row_state`)."""
    return bool(m.get("upper")) and m["req"]["kind"] in ("max", "abs") and m["state"] == "met" \
        and m["budget"] <= NEAR_LIMIT


def upper_limits(marks):
    """A note for the upper limits that show that their target holds, or an empty string."""
    held = [m for m in marks if m["state"] != "none" and bound_holds(m)]
    if not held:
        return ""
    notes = sorted({m.get("note", "") for m in held} - {""})
    return f"Upper limit: {join(map(named, held))}{' (' + '; '.join(notes) + ')' if notes else ''}."


def near_limits(marks):
    """A note for the measured values inside their range and close to its limit (``NEAR_LIMIT``), or an empty string.

    A value inside its range meets its target: this is a note for the
    reader and no condition. A value outside its range and within its
    statistical error (``limit`` of :func:`judge`) is a condition.
    """
    near = [m for m in marks if m["state"] == "met" and not m.get("upper") and m["budget"] > NEAR_LIMIT]
    if not near:
        return ""
    names = list(dict.fromkeys(m.get("input", "") for m in near))
    return " ".join(f"Close to the limit{' with ' + name if name else ''}: "
                    f"{join(named(m) for m in near if m.get('input', '') == name)}." for name in names)


SNR_MONITOR, SNR_GUIDE = "the seeing of the site monitor", "the image size of the guide star"


def row_state(marks, conditions=()):
    """The state of one target from its values: one of ``STATES``, and the conditions as sentences.

    The values of a target can come from alternative inputs (``input`` of a
    mark). The target is met if every value of every input is inside its
    range. It is met with a condition if this holds for one input only, if a
    value is at its limit (``limit`` of :func:`judge`: outside the range,
    within its statistical error), if an arm has no value, or if the caller
    gives ``conditions``. It is not met if no input has all its values
    inside. A value inside its range and close to the limit is no condition
    (:func:`near_limits` names it for the notes of the row).

    An upper limit (``upper`` of a mark) is not a measured value. For a
    target that asks for a value below a limit (the kinds ``max`` and
    ``abs``), an upper limit below ``NEAR_LIMIT`` of that limit shows that
    the target holds: it is no condition, and :func:`upper_limits` names it
    for the notes of the row. Every other upper limit is a condition.
    """
    conditions = list(conditions)
    measured = [m for m in marks if m["state"] != "none"]
    if not measured:
        return "not measured", conditions
    inputs = []
    for m in measured:
        if m.get("input", "") not in inputs:
            inputs.append(m.get("input", ""))
    ok = {}
    for name in inputs:
        group = [m for m in measured if m.get("input", "") == name]
        bad = [m for m in group if m["state"] == "not_met"]
        ok[name] = not bad
        if bad:
            conditions.append(f"Not met{' with ' + name if name else ''} in {join(map(named, bad))}.")
        elif len(inputs) > 1:
            conditions.append(f"Met with {name} in all arms.")
    limit = [m for m in measured if m["state"] == "limit"]
    if limit:
        conditions.append(f"At the limit, inside its statistical error: {join(map(named, limit))}.")
    upper = [m for m in measured if m.get("upper") and not bound_holds(m)]
    if upper:
        conditions.append(f"Upper limit only: {join(map(named, upper))}.")
    missing = [m for m in marks if m["state"] == "none" and m.get("expected")]
    if missing:
        conditions.append(f"No measurement in {join(m['label'] for m in missing)}.")
    if not any(ok.values()):
        return "not met", conditions
    return ("met" if all(ok.values()) and not conditions else "met with a condition"), conditions


HOT_GROUP = "templates of 7000 K and hotter"  # of the velocity summary; "hot templates" in the test of the errors


def scorecard(status, targets=None, velocities=None, snr=None, snr_guide=None, fluxcal=None, telluric=None,
              photometry=None, snr_focal=None, velocity_errors=None):
    """The rows of the scorecard: each target of ``status`` with the values of the summary files.

    ``status`` comes from :func:`status_targets`; ``targets`` is the file of
    ``measure_targets.py``, ``velocities`` that of ``measure_velocities.py
    summarize``, ``snr``, ``snr_guide`` and ``snr_focal`` those of
    ``measure_snr_etc.py predict`` (seeing of the site monitor; image size
    of the guide star as the seeing; the seeing for which the calculator has
    the image size of the guide star at the focal plane),
    ``fluxcal`` a list of ``(summary, star rows)`` of
    ``specforge flux-calibrate`` and ``telluric`` the contents of the
    files of ``measure_telluric_zero.py``. ``velocity_errors`` is the file
    of ``validation/check_velocity_errors.py summary``: the test of the
    velocity errors that does not need a constant star. A row whose file is
    missing is left out. Each row has its values (``marks``), further values for the
    detail figure (``sub``), its state (:func:`row_state`) and its
    conditions.
    """
    rows = []

    def add(key, label, target, unit, marks, sub=(), conditions=(), note="", facts=()):
        state, conditions = row_state(marks, conditions)
        rows.append(dict(key=key, label=label, unit=unit, how=target["how"],
                         target={k: target[k]["text"] if target[k] else None for k in ("LRS", "HRS")},
                         marks=marks, sub=list(sub), state=state, conditions=conditions, note=note,
                         facts=[f for f in [upper_limits(marks), near_limits(marks)] + list(facts) if f]))

    def between(values, fmt, scale=1.0):
        """Smallest and largest of the values as text."""
        values = [v * scale for v in values if v is not None]
        if not values:
            return ""
        lo, hi = fmt.format(min(values)), fmt.format(max(values))
        return lo if lo == hi else f"{lo} to {hi}"

    def exposures(arm, key):
        return [round(float(e[key]), 4) for e in targets[arm]["exposures"] if e.get(key) is not None
                and np.isfinite(e[key])]

    def outside(marks, noun="exposures"):
        """A condition for the arms with single exposures beyond the limit (the value of an arm is a median)."""
        bad = [m for m in marks if m.get("worst") and any(judge(m["req"], w) == "not_met" for w in m["worst"])]
        return [f"Single {noun} beyond the limit in {join(m['label'] for m in bad)}."] if bad else []

    if targets:
        arms = sorted(targets)
        # Wavelength zero point of the single fibers: the sky fibers after the correction of each fiber.
        target = find_target(status, "zero point", "fiber")
        marks, sub = [], []
        for arm in arms:
            s = targets[arm]["summary"]
            after, before = s.get("sky_shift_resid_px", {}), s.get("sky_shift_rms_px", {})
            if after.get("n"):
                marks.append(mark(target, arm, after["median"], f"{after['median']:.3f} px", n=after["n"],
                                  dist=exposures(arm, "sky_shift_resid_px"), worst=[after["max"]]))
                sub.append(mark(target, arm, before["median"], f"{before['median']:.3f} px", group="before",
                                dist=exposures(arm, "sky_shift_rms_px")))
            else:
                km = s.get("km_s_per_px", {}).get("median")
                spec = arm.split("_")[0]
                pair = ((velocities or {}).get("_arm_differences", {}).get(spec, {})
                        .get(f"{arm.split('_')[1]}-GREEN", {}))
                if km and pair.get("fiber_scatter_kms") is not None:  # the stars against the green arm
                    v = pair["fiber_scatter_kms"] / km
                    marks.append(mark(target, arm, v, f"below {v:.2f} px", upper=True,
                                      note="scatter of the stars against the green arm"))
                else:
                    marks.append(mark(target, arm, None, "", expected=True))
        for report in telluric or []:
            for key, e in report.items():
                arm = key.split(" ")[0]
                km = targets.get(arm, {}).get("summary", {}).get("km_s_per_px", {}).get("median")
                if e.get("spectra") and km:
                    offset = dict(target, **{k: dict(target[k], kind="abs") for k in ("LRS", "HRS")})
                    sub.append(mark(offset, arm, e["median_kms"] / km, f"{signed(e['median_kms'] / km, 3)} px",
                                    group="telluric", n=e["spectra"]))
        before = between([m["value"] for m in sub if m["group"] == "before"], "{:.3f}")
        bands = between([m["value"] for m in sub if m["group"] == "telluric"], "{:+.3f}")
        add("zero", "Wavelength zero point of a fiber", target, "px", marks, sub, outside(marks),
            "rms of the sky-line shifts of the sky fibers after the correction of each fiber, median of the exposures",
            [f"Before the correction of each fiber: {before} px." if before else "",
             f"Atmospheric bands in the spectra of bright stars, median offset of an arm: {bands} px."
             if bands else ""])
        # Sky residuals.
        target = find_target(status, "sky residuals")
        marks, sub = [], []
        for arm in arms:
            s = targets[arm]["summary"]
            cv, noise = s["sky_chi2_cv"], s["sky_chi2"]
            marks.append(mark(target, arm, cv["median"], f"{cv['median']:.2f}", dist=exposures(arm, "sky_chi2_cv"),
                              worst=[cv["min"], cv["max"]], inside=s.get("sky_chi2_cv_in_0.8_1.2")))
            sub.append(mark(target, arm, noise["median"], f"{noise['median']:.2f}", group="noise",
                            dist=exposures(arm, "sky_chi2"), inside=s.get("sky_chi2_in_0.8_1.2")))
        add("sky", "Sky residuals of the sky fibers", target, "chi2", marks, sub, outside(marks),
            "reduced chi^2 of the sky fibers with the errors of the products, median of the exposures",
            [f"With the photon and read noise only: {between([m['value'] for m in sub], '{:.2f}')}; "
             f"{between([m['inside'] for m in sub], '{:.0f}', 100)}% of the exposures of an arm are in the range."])
        # Valid spectra.
        target = find_target(status, "valid")
        marks = []
        for arm in arms:
            v = targets[arm]["summary"]["valid_fraction"]
            marks.append(mark(target, arm, v["median"], f"{100 * v['median']:.1f}%", worst=[v["min"]],
                              dist=exposures(arm, "valid_fraction"),
                              inside=targets[arm]["summary"].get("valid_fraction_above_0.97")))
        add("valid", "Target fibers with a valid spectrum", target, "fraction", marks, (), outside(marks),
            "target fibers of the observation plan without a fatal flag, median of the exposures")
        # Error model of the flux.
        target = find_target(status, "error model")
        marks, sub = [], []
        for arm in arms:
            e = targets[arm]["summary"]["error_model_flux"]
            if e["all"].get("n"):
                marks.append(mark(target, arm, e["all"]["median"], f"{e['all']['median']:.2f}", n=e["all"]["n"]))
            for key, v in e.items():
                if key != "all" and v.get("n", 0) >= MIN_PAIRS:
                    lo, hi = key.split("_")[1:3]
                    sub.append(mark(target, arm, v["median"], f"{v['median']:.2f}", n=v["n"],
                                    group=f"S/N {lo} to {hi}" if hi != "inf" else f"S/N above {lo}"))
        add("err_flux", "Error model of the flux", target, "sigma", marks, sub, (),
            "robust sigma of the difference of two exposures of a target over its error, median of the targets")
    if velocities:
        arms = [a for a in velocities if not a.startswith("_")]
        single = [a for a in arms if not a.endswith("_ALL")]

        def bins(e):
            for key, v in e.items():
                if key.startswith("repeat_kms_snr_") and v.get("single_epoch_sigma") is not None \
                        and v.get("pairs", 0) >= MIN_PAIRS:
                    lo, hi = key.split("_")[3:5]
                    yield (f"S/N {lo} to {hi}" if float(hi) < 1e8 else f"S/N above {lo}"), v

        # Repeatability: the arms of a spectrograph together, and the single arms, in bins of the S/N.
        target = find_target(status, "repeatability")
        marks = [mark(target, a, v["single_epoch_sigma"], f"{v['single_epoch_sigma']:.2f} km/s", n=v["pairs"], group=g)
                 for a in arms if a.endswith("_ALL") for g, v in bins(velocities[a])]
        sub = [mark(target, a, v["single_epoch_sigma"], f"{v['single_epoch_sigma']:.2f} km/s", n=v["pairs"], group=g)
               for a in single for g, v in bins(velocities[a])]
        bad = [f"{m['label']}, {m['group']} ({m['text']})" for m in sub if m["state"] == "not_met"]
        add("rv_repeat", "Velocity of one exposure, repeat exposures", target, "km/s", marks, sub,
            [f"Not met in single arms: {join(bad)}."] if bad else (),
            "robust scatter of the difference of two exposures of a star over sqrt(2), in bins of the S/N")
        # Zero point against Gaia.
        target = find_target(status, "zero point", "Gaia")
        marks, sub = [], []
        for a in arms:
            g = velocities[a].get("gaia") or {}
            if g.get("stars") and g.get("median_offset_kms") is not None:
                m = mark(target, a, g["median_offset_kms"], f"{signed(g['median_offset_kms'], 2)} km/s",
                         err=g.get("offset_error_kms"), n=g["stars"], scatter=g.get("robust_scatter_kms"))
                if a.endswith("_ALL"):
                    sub.append(dict(m, group="arms together"))
                else:
                    marks.append(m)
        add("rv_zero", "Velocity zero point against Gaia", target, "km/s", marks, sub, (),
            "median of the velocity of a star minus its Gaia velocity (Gaia error below 1 km/s)")
        # Error model of the velocities: all pairs, and the groups of templates.
        target = find_target(status, "error model")
        marks, sub = [], []
        for a in single:
            e = velocities[a]
            if e.get("normalized_sigma_all") is not None and e.get("pairs", 0) >= MIN_PAIRS:
                err = e.get("normalized_sigma_all_err")
                marks.append(mark(target, a, e["normalized_sigma_all"],
                                  f"{e['normalized_sigma_all']:.2f} ± {err or 0:.2f}", err=err, n=e["pairs"]))
            for group, v in (e.get("error_by_template") or {}).items():
                if v.get("normalized_sigma") is not None and v.get("pairs", 0) >= MIN_PAIRS:
                    sub.append(mark(target, a, v["normalized_sigma"], f"{v['normalized_sigma']:.2f} ± "
                                    f"{v.get('normalized_sigma_err') or 0:.2f}", err=v.get("normalized_sigma_err"),
                                    n=v["pairs"], group=f"templates of {group}"))
        conditions, facts = [], []
        total = sum(m["n"] for m in marks)
        for group in dict.fromkeys(m["group"] for m in sub):
            bad = [m for m in sub if m["group"] == group and m["state"] == "not_met"]
            near = [m for m in sub if m["group"] == group and m["state"] == "limit"]
            if not (bad or near):
                continue
            share = 100 * sum(m["n"] for m in sub if m["group"] == group) / max(total, 1)
            # The repeat test takes the velocity of a star as constant, and most stars with a hot template are in
            # the instability strip. For them the test of the errors alone decides (the double difference of two
            # halves of each spectrum: a change of the star cancels), if its file is given.
            alone = []
            for m in (bad + near) if group == HOT_GROUP else ():
                v = ((velocity_errors or {}).get(m["series"]) or {}).get("hot templates", {}).get(
                    "double_difference") or {}
                if v.get("sigma") is not None:
                    alone.append(mark(target, m["series"], v["sigma"], f"{v['sigma']:.2f} ± "
                                      f"{v.get('sigma_err') or 0:.2f}", err=v.get("sigma_err"), n=v["pairs"],
                                      group="errors alone, hot templates"))
            decided = {a["series"] for a in alone if a["state"] in ("met", "limit")}
            if near:
                facts.append(f"At the limit, inside its statistical error, for the {group}: {join(map(named, near))}"
                             f"; this group has {share:.0f}% of the pairs.")
            if bad:
                failed = f"for the {group} in {join(map(named, bad))}; this group has {share:.0f}% of the pairs"
                if all(m["series"] in decided for m in bad):
                    facts.append(f"The repeat test is not met {failed}. These stars change their velocity between "
                                 "two exposures.")
                else:
                    conditions.append(f"Not met {failed}.")
            if alone:
                facts.append("The test of the errors alone, in which a change of the star between two exposures "
                             f"cancels: {join(map(named, alone))}.")
            sub += alone
            # The test takes the velocity of a star as constant. The pairs of the stars that Gaia DR3 marks as
            # variable, and the value of the other pairs in the arms that are not met or at the limit.
            classes = {a: (velocities[a].get("error_by_variability") or {}).get(group.removeprefix("templates of "))
                       or {} for a in single}
            flagged = sum((c.get("Gaia variable") or {}).get("pairs", 0) for c in classes.values())
            known = flagged + sum((c.get("not variable") or {}).get("pairs", 0) for c in classes.values())
            rest = [f"{m['label']} ({v['normalized_sigma']:.2f} ± {v.get('normalized_sigma_err') or 0:.2f})"
                    for m in bad + near
                    if (v := classes[m["series"]].get("not variable") or {}).get("normalized_sigma") is not None]
            if flagged:
                facts.append(f"Gaia marks {100 * flagged / known:.0f}% of the pairs of the {group} as variable "
                             "stars. A pulsating star changes its velocity between two exposures."
                             + (f" Without these stars: {join(rest)}." if rest else ""))
        add("err_rv", "Error model of the velocities", target, "sigma", marks, sub, conditions,
            "robust sigma of the difference of two exposures of a star over its error; all pairs of an arm", facts)
    if fluxcal:
        target = find_target(status, "flux calibration")
        marks, sub, above = [], [], []
        medians = {}
        for summary, stars in fluxcal:
            for spec, e in summary.items():
                v = (e.get("g_below_15.5") or {}).get("rms") or {}
                if not v.get("n"):
                    continue
                night = next((r["night"] for r in stars if r["spectrograph"] == spec), "")
                per = {}
                for r in stars:
                    if r["spectrograph"] == spec and r.get("rms") not in (None, "") and float(r["g"]) < BRIGHT_G \
                            and str(r.get("arms", "3")) == "3":
                        per.setdefault(r["frame"], []).append(float(r["rms"]))
                dist = [round(float(np.median(x)), 4) for x in per.values() if len(x) >= MIN_BRIGHT]
                medians.setdefault(spec, []).extend(dist)
                m = mark(target, spec, v["median"], f"{100 * v['median']:.1f}%", n=v["n"], group=night, dist=dist,
                         inside=v.get("fraction_below_0_05"), worst=[max(dist)] if dist else None)
                (marks if target[spectrograph_of(spec)] else sub).append(m)
                if target[spectrograph_of(spec)] and v.get("fraction_below_0_05") is not None:
                    above.append(100 * (1 - v["fraction_below_0_05"]))
        colors = {spec: (v.get(f"G < {BRIGHT_G}") or {}) for spec, v in
                  ((photometry or {}).get("gaia_bands_by_spectrograph") or {}).items()}
        colors = {spec: v for spec, v in colors.items() if v.get("rms") is not None and target[spectrograph_of(spec)]}
        if colors:
            # The measure of the target: synthetic photometry in the Gaia bands. The rms over the observations of
            # the color BP - RP of the calibrated spectrum against that of the XP spectrum, as a flux ratio.
            spectra = [dict(m, group="spectrum") for m in marks]
            marks = [mark(target, spec, 10 ** (0.4 * v["rms"]) - 1, f"{100 * (10 ** (0.4 * v['rms']) - 1):.1f}%",
                          n=v["n"], inside=v.get("within_limit")) for spec, v in sorted(colors.items())]
            within = between([m["inside"] for m in marks], "{:.0f}", 100)
            facts = [f"{within}% of the single observations are within the limit in this color.",
                     f"A stricter test, the rms along the spectrum from 4000 to 9000 A against the XP spectrum: "
                     f"{between([m['value'] for m in spectra], '{:.1f}', 100)}% for the median star of a night"
                     + (f"; {min(above):.0f} to {max(above):.0f}% of the stars are above the limit."
                        if above and max(above) > 0 else ".")]
            add("flux", "Relative flux calibration against Gaia XP", target, "fraction", marks, spectra + sub, (),
                f"rms over the observations of the synthetic color BP - RP of the calibrated spectrum against that "
                f"of the Gaia XP spectrum, stars brighter than G = {BRIGHT_G}", facts)
        else:
            conditions = outside(marks)
            if above and max(above) > 0:
                conditions.append(f"The target is for each fiber: {min(above):.0f} to {max(above):.0f}% of the stars "
                                  f"brighter than G = {BRIGHT_G} are above the limit against their Gaia XP spectrum.")
            add("flux", "Relative flux calibration against Gaia XP", target, "fraction", marks, sub, conditions,
                f"rms of observed over Gaia XP from 4000 to 9000 A, median of the stars brighter than G = {BRIGHT_G} "
                "of a night")
    if snr or snr_guide or snr_focal:
        target = find_target(status, "S/N")

        def values(report, **extra):
            out = []
            for arm in sorted(a for a in (report or {}) if not a.startswith("_")):
                e = report[arm]
                if e.get("stars", {}).get("n"):
                    x = e.get("exposures") or {}
                    stars = e["stars"]
                    out.append(mark(target, arm, stars["median"], f"{stars['median']:.2f}", n=stars["n"],
                                    inside=x.get("fraction_in_0_8_1_2"),
                                    counts=(e.get("target_counts") or {}).get("median"),
                                    spread=[v for v in (stars.get("p16"), stars.get("p84")) if v is not None], **extra))
            return out

        def inside(marks):
            return between([m["inside"] for m in marks], "{:.0f}", 100)

        if snr_focal:
            # The image size at the focal plane is a condition of the exposure, and the guide camera measures it:
            # this comparison decides. The two other seeing inputs are further values of the row.
            marks = values(snr_focal)
            monitor, guide = values(snr, group=SNR_MONITOR), values(snr_guide, group=SNR_GUIDE)
            facts = [f"{inside(marks)}% of the exposures of an arm are in the range."]
            if monitor:
                low = [m for m in monitor if m["state"] == "not_met"]
                facts.append(f"With {SNR_MONITOR} as the input of the calculator, the arms are at "
                             f"{between([m['value'] for m in monitor], '{:.2f}')}"
                             + (f" ({join(map(named, low))} outside the range)" if low else "")
                             + ": the image of the telescope at its focal plane is larger than the model of the "
                               "calculator gives for this seeing.")
            if guide:
                facts.append(f"With {SNR_GUIDE} as the seeing input, the calculator counts the telescope twice: "
                             f"{between([m['value'] for m in guide], '{:.2f}')}.")
            add("snr", "S/N against the exposure time calculator", target, "ratio", marks, monitor + guide, (),
                "S/N per pixel of a star over the S/N of the calculator for the same star, at the image size that "
                "the guide camera measures at the focal plane; median of the stars", facts)
        else:
            marks = values(snr, input=SNR_MONITOR) + values(snr_guide, input=SNR_GUIDE)
            facts = [f"With {name}, {inside([m for m in marks if m['input'] == name])}% of the exposures of an arm "
                     "are in the range." for name in dict.fromkeys(m["input"] for m in marks)]
            add("snr", "S/N against the exposure time calculator", target, "ratio", marks, (), (),
                "S/N per pixel of a star over the S/N of the calculator for the same star and conditions, median of "
                "the stars", facts)
    return rows


def scorecard_text(rows, targets):
    """Numbers of the scorecard for the sentences of the page: counts of the states and ranges of the values.

    A range has the values that decide the row. An upper limit is not a measured value: it has its own entry.
    """
    shown = {r["key"] for r in rows}
    count = {state: sum(r["state"] == state for r in rows) for state in STATES}
    n_exp = max((v["summary"]["exposures"] for v in (targets or {}).values()), default=0)
    by = {r["key"]: r for r in rows}

    def span(key, fmt, source="marks", scale=1.0, field="value", **where):
        """Smallest and largest value of a row as text (``a to b``), for the sentences of the page."""
        values = [m[field] * scale for m in by.get(key, {}).get(source, []) if m.get(field) is not None
                  and all(m.get(k) == v or (k == "spec_in" and m["spec"] in v) for k, v in where.items())]
        if not values:
            return ""
        lo, hi = fmt.format(min(values)), fmt.format(max(values))
        return lo if lo == hi else f"{lo} to {hi}"

    # The values of the S/N row by their seeing input: the input of a mark, or the group of a further value.
    snr_values = by.get("snr", {}).get("marks", []) + by.get("snr", {}).get("sub", [])
    focal = [m for m in snr_values if not (m.get("input") or m.get("group"))]

    def blue(name):
        return join(f"{m['value']:.2f}" for m in snr_values if m["series"].endswith("BLUE")
                    and (m.get("input") or m.get("group") or "") == name)

    t = dict(
        n_rows=str(len(rows)), n_met=str(count["met"]), n_cond=str(count["met with a condition"]),
        all_met="1" if count["met"] == len(rows) else "",
        n_not=str(count["not met"]),
        n_exposures=str(n_exp), n_arm_exposures=str(sum(v["summary"]["exposures"] for v in (targets or {}).values())),
        n_arms=str(len(targets or {})), no_time="" if "time" in shown else "1",
        zero=span("zero", "{:.3f}", upper=None), zero_upper=span("zero", "{:.2f}", upper=True),
        zero_upper_arms=join(m["label"] for m in by.get("zero", {}).get("marks", []) if m.get("upper")),
        rv_hr=span("rv_repeat", "{:.2f}", spec_in=("HR",)), rv_lr=span("rv_repeat", "{:.2f}", spec_in=("LRA", "LRB")),
        gaia_hr=span("rv_zero", "{:+.2f}", spec_in=("HR",)), gaia_lr=span("rv_zero", "{:+.2f}", spec_in=("LRA", "LRB")),
        flux=span("flux", "{:.1f}", scale=100.0), sky=span("sky", "{:.2f}"),
        flux_spectrum=span("flux", "{:.1f}", "sub", scale=100.0, group="spectrum"),
        flux_within=span("flux", "{:.0f}", scale=100.0, field="inside") if span(
            "flux", "{:.1f}", "sub", group="spectrum") else "",
        sky_noise=span("sky", "{:.2f}", "sub", group="noise"),
        valid=span("valid", "{:.1f}", scale=100.0), err_flux=span("err_flux", "{:.2f}"),
        err_rv=span("err_rv", "{:.2f}"), snr_focal=span("snr", "{:.2f}") if focal else "",
        snr_blue_focal=blue("") if focal else "", snr_blue_monitor=blue(SNR_MONITOR), snr_blue_guide=blue(SNR_GUIDE))
    return t


def step_scorecard(ex: Example, out: Output, args):
    """Step 12: the targets of ``README.md`` against the values of the summary files."""
    def load(path):
        return json.loads(Path(path).read_text()) if path else None

    status = status_targets(args.status)
    fluxcal = []
    for d in map(Path, args.fluxcal):
        if (d / "fluxcal_summary.json").exists() and (d / "fluxcal_stars.csv").exists():
            with open(d / "fluxcal_stars.csv", newline="") as handle:
                fluxcal.append((load(d / "fluxcal_summary.json"), list(csv.DictReader(handle))))
    targets = load(args.targets)
    rows = scorecard(status, targets, load(args.velocities), load(args.snr), load(args.snr_guide), fluxcal,
                     [load(p) for p in args.telluric], load(args.photometry), load(args.snr_focal),
                     load(args.velocity_errors))
    if not rows:
        print("  no summary files: step 12 is not written", flush=True)
        return
    t = scorecard_text(rows, targets)
    out.json("s12", dict(t=t, rows=rows, states=list(STATES),
                         targets=[dict(target=r["target"], how=r["how"], lrs=r["LRS"]["text"] if r["LRS"] else None,
                                       hrs=r["HRS"]["text"] if r["HRS"] else None) for r in status],
                         groups=[dict(title="Wavelengths and velocities", keys=["zero", "rv_repeat", "rv_zero"]),
                                 dict(title="Fluxes and sky", keys=["flux", "sky"]),
                                 dict(title="Signal-to-noise ratio", keys=["snr"]),
                                 dict(title="Errors and valid spectra", keys=["err_flux", "err_rv", "valid"])]))


STEPS = {"s01": step_raw, "s02": step_traces, "s03": step_background, "s04": step_extraction,
         "s05": step_identify, "s06": step_wavelengths, "s07": step_halo, "s08": step_sky,
         "s09": step_zero_point, "s10": step_spectra, "s11": step_fluxcal,
         "s12": step_scorecard}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("raw_dir", help="raw frames of the night of the example")
    ap.add_argument("reduced_dir", help="products of that night (<arm>_<frame>_fibers.fits, calib/)")
    ap.add_argument("--out", default=str(ROOT / "docs" / "showcase"), help="the page directory")
    ap.add_argument("--arm", default="LRA_GREEN", help="the arm of the single-arm steps")
    ap.add_argument("--frame", default="20261128T010320", help="frame identifier of the example exposure")
    ap.add_argument("--targets", help="file of measure_targets.py")
    ap.add_argument("--velocities", help="file of measure_velocities.py summarize")
    ap.add_argument("--rv-dir", help="directory with the tables rv_*.csv of measure_velocities.py measure")
    ap.add_argument("--gaia", help="targets_gaia.csv of specforge gaia-reference")
    ap.add_argument("--snr", help="file of measure_snr_etc.py predict (seeing of the site monitor)")
    ap.add_argument("--snr-guide", help="file of measure_snr_etc.py predict --seeing guide")
    ap.add_argument("--snr-focal", help="file of measure_snr_etc.py predict --seeing focal: it decides the S/N row")
    ap.add_argument("--velocity-errors", help="file of validation/check_velocity_errors.py summary")
    ap.add_argument("--fluxcal", nargs="*", default=[], help="directories of specforge flux-calibrate")
    ap.add_argument("--telluric", nargs="*", default=[], help="files of measure_telluric_zero.py")
    ap.add_argument("--photometry", help="file of check_photometry.py test (the color in the Gaia bands)")
    ap.add_argument("--status", default=str(ROOT / "README.md"), help="markdown file with the table Targets")
    ap.add_argument("--only", help="comma-separated steps to build (for example s01,s04)")
    args = ap.parse_args(argv)
    only = set(args.only.split(",")) if args.only else set(STEPS) | {"meta"}
    out = Output(args.out)
    t0 = time.time()
    ex = Example(args.raw_dir, args.reduced_dir, args.arm, args.frame)
    for name, func in STEPS.items():
        if name in only:
            print(f"[{name}] {func.__doc__.splitlines()[0]}", flush=True)
            t1 = time.time()
            func(ex, out, args) if "args" in inspect.signature(func).parameters else func(ex, out)
            print(f"  {name} done ({time.time() - t1:.0f} s)", flush=True)
    if "meta" in only:
        print("[meta] facts of the example and the build", flush=True)
        step_meta(ex, out, args)
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
