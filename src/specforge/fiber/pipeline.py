"""Fiber pipeline for multi-object spectra (4MOST).

For each setup ("arm") of a night:

0. Calibration block (:func:`calibration_block`): the lamp flats taken
   together, nearest in time to the science frames, and the arc nearest to
   them.
1. Lamp flats: fiber traces, profile template, scattered light, and the
   extracted fiber flat (relative throughput x 1D pixel response).
2. Wavelengths (:func:`~specforge.fiber.comb.comb_wavelengths`): the arc
   lamp reaches only the calibration fibers and gives their solution, from
   the seed of each arm; the comb in the same fibers then gives each comb
   line its wavelength (the comb lines of the arms of a spectrograph are
   fitted together); the comb in all fibers is their line list, identified
   fiber by fiber along the slit. A joint fit of the lines of all fibers (a
   smooth function of the row and the slit position, and a zero point per
   fiber) gives the final wavelengths.
3. Science frames (:func:`reduce_exposures`, all frames of a setup together):
   trace shift (flexure), scattered-light subtraction, crosstalk-aware
   extraction, flat fielding, and the noise floor of bright spectra. Then the
   halo of the fibers: the coefficient ``c1`` from the sky fibers, a second
   extraction without the halo in the scattered-light fit, and the
   subtraction of the halo light from every fiber. Then the sky:

   a. a super-sampled B-spline sky from the sky fibers;
   b. for each fiber, the wavelength shift, the throughput and the line
      width relative to the sky model, from the sky lines (a sky fiber
      against the model fitted without it). The shift and the line width of
      a fiber come from all exposures of the calibration block
      (:func:`block_shifts`), the throughput from the exposures of a field
      (:func:`combine_fibers`).
      :func:`~specforge.fiber.sky.shrink` moves a noisy value toward the mean
      of the sky fibers; the pipeline applies the result;
   c. a new sky model, subtracted from every fiber. The error includes the
      variance of the sky model and the sky model error;
   d. the zero point of each exposure (:func:`comb_zero_points`): the comb in
      the calibration fibers gives the drift of the spectrograph, and the sky
      model against catalog sky lines gives the offset between lamp light
      and sky light, a Gaussian process over time (:func:`drift_model`). The
      pipeline corrects the wavelengths. An exposure without a comb gets the
      comb drift of the other exposures at its time; a block without a comb
      has the sky zero points alone;
   e. for an arm with ``FiberArm.sky_tilt``, the tilt of the wavelength
      scale along the arm (:func:`wavelength_tilts`): the sky lines of the
      parts of the arm give the tilt of each exposure, and the comb in the
      calibration fibers gives its change between the exposures. Also the
      shape of the sky-line offsets that a straight line does not describe:
      one curve for the exposures of the calibration block
      (:func:`scale_curve`).

   QC: the chi^2 of each sky fiber against the sky model fitted without it,
   the intrinsic scatter of the shifts and throughputs, and the measured and
   applied zero points.

Products: one ``<arm>_<frame>_fibers.fits`` per exposure, in the
:class:`~specforge.core.spectrum.EchelleSpectrum` layout. There, one "order" is one
fiber: ``ORDERS`` holds the slit position of each fiber. The table holds the target
name, type, coordinates, barycentric correction, and the sky-line shift and
throughput of each fiber (before shrinkage).
"""

from __future__ import annotations

import json
import os
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

from ..core.detector import MASK_SAT, combine, preprocess
from ..core.obslog import barycentric_correction, safe_name, scan
from ..core.spectrum import EchelleSpectrum, stack
from ..core.wavecal import C_KMS, linelist_for_resolution, load_linelist
from ..instruments import ARC, SCIENCE, SIMARC, SIMCOMB, TRACEFLAT, detect_instrument, get_instrument
from ..instruments.base import reduction_rank
from .comb import calibration_fiber_stage, comb_drift, comb_line_offsets, comb_slope, comb_wavelengths
from .extract import cosmic_ray_rows, extract_fibers, fiber_background, halo_image, neighbor_light
from .sky import fit_sky_lines, master_sky, nebular_mask, shrink, sky_lines_only, sky_slope, sky_zero_point
from .trace import FiberTraceSet, fit_profile_template, profile_template, refine_profiles, trace_fibers, trace_offset


# ------------------------------------------------------------------------------------
# calibrations
# ------------------------------------------------------------------------------------
@dataclass
class FiberCalibration:
    """All calibrations of one fiber setup for one night."""

    arm: str
    traces: FiberTraceSet
    template: tuple  # (u_grid, profile) from fiber.profile_template
    flat_flux: np.ndarray  # extracted lamp flat (nfiber, ny)
    response: np.ndarray  # relative throughput x 1D response (nfiber, ny)
    wave: np.ndarray  # vacuum wavelength (nfiber, ny)
    fps: np.ndarray  # fiber slit position (instrument fiber number) of each trace; -1: unknown
    meta: dict
    arc_qc: np.ndarray  # (nfiber, 2): number of arc lines and rms (pixels) of each solution; NaN: none
    comb_lines: np.ndarray  # wavelengths of the comb lines
    lsf_fwhm: np.ndarray  # FWHM of the line spread function of each fiber (pixels; fiber.comb.lsf_fwhm)

    def save(self, path):
        """Write all calibrations to one FITS file (``calib_<arm>.fits``)."""
        prim = fits.PrimaryHDU()
        prim.header["ARM"] = self.arm
        prim.header["META"] = json.dumps(self.meta, default=float)
        hdus = [prim, self.traces.to_hdu(),
                fits.ImageHDU(np.vstack(self.template).astype(np.float64), name="PROFILE"),
                fits.ImageHDU(self.flat_flux.astype(np.float32), name="FLATFLUX"),
                fits.ImageHDU(self.response.astype(np.float32), name="RESPONSE"),
                fits.ImageHDU(self.wave, name="WAVE"),
                fits.BinTableHDU.from_columns([fits.Column("FPS", "J", array=self.fps),
                                               fits.Column("ARC_NLINES", "D", array=self.arc_qc[:, 0]),
                                               fits.Column("ARC_RMS_PIX", "D", array=self.arc_qc[:, 1]),
                                               fits.Column("LSF_FWHM_PIX", "D",
                                                           array=np.asarray(self.lsf_fwhm, float))],
                                              name="FIBERS"),
                fits.ImageHDU(np.asarray(self.comb_lines, float), name="COMBLINES")]
        fits.HDUList(hdus).writeto(path, overwrite=True)

    @classmethod
    def load(cls, path):
        """Read a file written by :meth:`save`."""
        with fits.open(path) as h:
            t = h["FIBERS"].data
            return cls(h[0].header["ARM"], FiberTraceSet.from_hdu(h["FIBTRACE"]),
                       tuple(np.array(h["PROFILE"].data)), np.array(h["FLATFLUX"].data, float),
                       np.array(h["RESPONSE"].data, float), np.array(h["WAVE"].data), np.array(t["FPS"]),
                       json.loads(h[0].header.get("META", "{}")),
                       np.column_stack([t["ARC_NLINES"], t["ARC_RMS_PIX"]]), np.array(h["COMBLINES"].data),
                       np.array(t["LSF_FWHM_PIX"], float))


def match_slit_layout(x, ssn, sigma=3.0, skip_cost=4.0, max_skip=4):
    """Assign sorted trace positions ``x`` to the slots of a slit layout (dynamic programming).

    ``ssn`` gives the slitlet number of each slot, in slit order. The expected
    distance between two traces is ``s`` per slot plus ``delta`` per slitlet
    boundary between them. The function measures ``s`` (the median gap) and
    ``delta`` (from the largest gaps, one per slitlet boundary: the slitlet
    gaps of 4MOST are about 4 pitches, the gap of a dead fiber 2 pitches). A
    slot without a trace (a dead fiber) costs ``skip_cost``; a gap that
    differs from its expected value costs
    ``((gap - expected) / sigma)^2``. The path of the lowest total cost gives
    the slot of each trace. Returns the slot indices and the cost per trace.
    More traces than slots raise a ``RuntimeError``.
    """
    x = np.sort(np.asarray(x, float))
    ssn = np.asarray(ssn)
    n, m = len(x), len(ssn)
    if n > m:
        raise RuntimeError(f"{n} traces but {m} slots in the slit layout: the tracing found false fibers")
    g = np.diff(x)
    s = float(np.median(g))
    nb = np.r_[0, np.cumsum(ssn[1:] != ssn[:-1])]  # slitlet boundaries before each slot
    delta = float(np.median(np.sort(g)[-int(nb[-1]):]) - s) if nb[-1] else 0.0
    cost = np.full((n, m), np.inf)
    back = np.zeros((n, m), int)
    cost[0] = skip_cost * np.arange(m)  # slots before the first trace are dead
    for i in range(1, n):
        for j in range(i, m):
            k = np.arange(max(j - 1 - max_skip, i - 1), j)
            expected = s * (j - k) + delta * (nb[j] - nb[k])
            c = cost[i - 1, k] + ((g[i - 1] - expected) / sigma) ** 2 + skip_cost * (j - k - 1)
            b = int(np.argmin(c))
            cost[i, j], back[i, j] = c[b], k[b]
    end = cost[n - 1] + skip_cost * (m - 1 - np.arange(m))
    j = int(np.argmin(end))
    slots = np.zeros(n, int)
    for i in range(n - 1, -1, -1):
        slots[i] = j
        j = back[i, j]
    return slots, float(end.min()) / n


def identify_fibers(traces, layout):
    """Return the instrument fiber number of every trace, and metadata.

    ``layout`` is (fiber numbers, slitlet numbers) in slit order, from
    :meth:`Instrument.slit_layout`. The function matches the traces to it with
    :func:`match_slit_layout`: a numbering of the traces in order is wrong
    after any missing fiber.
    """
    x = traces.centers(traces.ny // 2)
    order = np.argsort(x)
    fps_layout, ssn = layout
    slots, cost = match_slit_layout(x[order], ssn)
    fps = np.full(len(x), -1, int)
    fps[order] = fps_layout[slots]
    return fps, dict(method="slit layout", cost_per_trace=round(cost, 3), matched=int((fps > 0).sum()))


CAL_GAP_H = 1.0  # lamp flats more than this time apart (hours) belong to different calibration blocks


def calibration_block(flats, arcs, t_ref):
    """Return the lamp flats of one calibration block and the arc for them.

    Flats more than ``CAL_GAP_H`` hours apart belong to different blocks (for
    example the afternoon before and the morning after a night). The fibers
    can move between two blocks; a combination of their flats then rejects the
    slopes of the fiber profiles as outliers. The function returns the block
    nearest in time to ``t_ref`` (MJD, for example the science frames) and
    the arc nearest in time to that block.
    """
    fl = sorted(flats, key=lambda f: f.mjd)
    blocks = [[fl[0]]]
    for f in fl[1:]:
        if (f.mjd - blocks[-1][-1].mjd) * 24.0 > CAL_GAP_H:
            blocks.append([f])
        else:
            blocks[-1].append(f)
    block = min(blocks, key=lambda b: abs(np.median([f.mjd for f in b]) - t_ref))
    t_block = np.median([f.mjd for f in block])
    return block, min(arcs, key=lambda f: abs(f.mjd - t_block))


def calibration_frames(frames, instrument, arm_name):
    """Select one flat block and arc with the detector configuration of the science frames.

    A setup with several science detector configurations must be reduced in
    separate runs. Without science frames, use the configuration of the
    latest flat. Time selection then uses only matching calibrations.
    """
    inst = get_instrument(instrument)
    flats = [f for f in frames if f.arm == arm_name and f.kind == TRACEFLAT]
    arcs = [f for f in frames if f.arm == arm_name and f.kind == ARC]
    sci = [f for f in frames if f.arm == arm_name and f.kind == SCIENCE]
    if not flats or not arcs:
        raise RuntimeError(f"{arm_name}: need lamp flats and an arc")

    def key(frame):
        return inst.detector_configuration(inst.read_header(frame.path))

    configs = {key(f) for f in sci} if sci else {key(max(flats, key=lambda f: f.mjd))}
    if len(configs) != 1:
        raise RuntimeError(f"{arm_name}: science frames have different detector configurations; reduce them separately")
    config = configs.pop()
    flats = [f for f in flats if key(f) == config]
    arcs = [f for f in arcs if key(f) == config]
    if not flats or not arcs:
        raise RuntimeError(f"{arm_name}: need lamp flats and an arc with the science detector configuration")
    t_ref = np.median([f.mjd for f in sci]) if sci else max(f.mjd for f in flats)
    return calibration_block(flats, arcs, t_ref)


def nearest_frame(frames, instrument, arm_name, kind, reference):
    """Return the frame of one type nearest in time to the frame ``reference``, with its detector configuration."""
    inst = get_instrument(instrument)

    def key(frame):
        return inst.detector_configuration(inst.read_header(frame.path))

    found = [f for f in frames if f.arm == arm_name and f.kind == kind and key(f) == key(reference)]
    if not found:
        raise RuntimeError(f"{arm_name}: no {kind} frame with the detector configuration of {reference.name}")
    return min(found, key=lambda f: abs(f.mjd - reference.mjd))


SEQUENCE_GAP_MIN = 10.0  # frames of one calibration sequence follow each other within this time (minutes)


def sequence_frames(frames, instrument, arm_name, kind, reference):
    """Return the frames of one type that form one sequence with the frame nearest in time to ``reference``.

    The day calibrations repeat each lamp setting several times within a few
    minutes. The sequence is the nearest frame (:func:`nearest_frame`) and the
    frames of the same type and detector configuration before and after it
    with gaps below ``SEQUENCE_GAP_MIN``. Their mean has more lines above the
    detection limit and no cosmic rays.
    """
    inst = get_instrument(instrument)
    nearest = nearest_frame(frames, inst, arm_name, kind, reference)
    config = inst.detector_configuration(inst.read_header(nearest.path))
    same = sorted((f for f in frames if f.arm == arm_name and f.kind == kind
                   and inst.detector_configuration(inst.read_header(f.path)) == config), key=lambda f: f.mjd)
    i = same.index(nearest)
    lo = hi = i
    while lo > 0 and (same[lo].mjd - same[lo - 1].mjd) * 1440.0 < SEQUENCE_GAP_MIN:
        lo -= 1
    while hi < len(same) - 1 and (same[hi + 1].mjd - same[hi].mjd) * 1440.0 < SEQUENCE_GAP_MIN:
        hi += 1
    return same[lo:hi + 1]


def prepare_fiber_calibration(frames, instrument, arm_name, verbose=True) -> dict:
    """Make the calibrations of one arm that need no other arm; returns a draft for :func:`finish_fiber_calibration`.

    The draft has the traces, the profile, the fiber flat, the fiber
    identities, the extracted comb frame, and the arc solution of the
    calibration fibers with their comb lines (``draft["stage"]``,
    :func:`~specforge.fiber.comb.calibration_fiber_stage`): the arms that see
    the same etalon share these comb lines (``FiberArm.comb_group``).
    """
    inst = get_instrument(instrument)
    t0 = time.time()
    flats, arc_frame = calibration_frames(frames, inst, arm_name)
    h = inst.read_header(flats[0].path)
    arm = inst.arm(h)
    det = arm.detector
    master = combine([preprocess(inst.read_raw(f.path)[0], det) for f in flats], scale=True)
    ts = trace_fibers(master.data, min_sep=arm.trace_min_sep)
    ts = refine_profiles(master.data, ts, max_halfwidth=arm.trace_min_sep)
    bg = fiber_background(master.data, ts)
    tmpl = profile_template(master.data, ts, bg)
    for _ in range(2):  # the joint profile fit needs the amplitudes, and the amplitudes need the profile
        amp, _ = extract_fibers(master.data, master.var, master.mask, ts, det.read_noise, background=bg,
                                template=tmpl)
        tmpl = fit_profile_template(master.data - bg, master.var, master.mask, ts, amp, tmpl)
    flat_flux, _ = extract_fibers(master.data, master.var, master.mask, ts, det.read_noise, background=bg,
                                  template=tmpl)
    med = np.nanmedian(flat_flux, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        response = flat_flux / med[None, :]
    response[~np.isfinite(response) | (response < 0.05)] = np.nan
    fps, idmeta = identify_fibers(ts, inst.slit_layout(flats[0].path))
    ts.fiber_id = fps

    def extracted(*group):
        # Saturated pixels (strong lines) do not enter: their profile is flat, and the charge bleeds along the
        # dispersion. Several frames of one sequence give their clipped mean.
        im = combine([preprocess(inst.read_raw(f.path)[0], det) for f in group])
        return extract_fibers(im.data, im.var, im.mask, ts, det.read_noise, background=fiber_background(im.data, ts),
                              template=tmpl)

    draft = dict(arm_name=arm_name, arm=arm, traces=ts, template=tmpl, flat_flux=flat_flux, response=response,
                 fps=fps, idmeta=idmeta, arc=extracted(arc_frame), t0=t0,
                 linelist=linelist_for_resolution(load_linelist("thar_vacuum.csv", arm.wave_range), arm.resolution),
                 slit=ts.centers(np.array([ts.ny // 2]))[:, 0], meta=dict(flats=[f.name for f in flats],
                                                                         arc=arc_frame.name))
    simarc, simcomb = (sequence_frames(frames, inst, arm_name, kind, arc_frame) for kind in (SIMARC, SIMCOMB))
    table = inst.fiber_table(arc_frame.path)
    simcal = np.array([f > 0 and table.get(int(f), {}).get("type") == "SIMCAL" for f in fps])
    draft["stage"] = calibration_fiber_stage(extracted(*simarc), extracted(*simcomb), simcal, draft["linelist"],
                                             inst.arc_seed(arm, fps, ts.ny), draft["slit"], verbose)
    draft["meta"].update(simarc=[f.name for f in simarc], simcomb=[f.name for f in simcomb])
    return draft


def flat_response(flat_flux, wave, fallback=None, margin=64, min_fibers=10):
    """Return the fiber flat ``(nfiber, ny)``: the lamp flat over the lamp spectrum at the wavelength of each pixel.

    The lamp spectrum (with the efficiency of the arm) is a function of the
    wavelength. A fiber is offset from its neighbors by tens of rows at a
    fixed wavelength, and the spectrum is steep at the dichroic edges and at
    the blue end. A flat that is normalized at a fixed row then has an error
    of several percent there, different for each fiber.

    The function scales each fiber by its throughput (the median of the flat
    over the median flat of all fibers, row by row), interpolates it on a
    common wavelength grid (the median wavelength of each row, extended by
    ``margin`` rows at both ends) and takes the median over the fibers: the
    lamp spectrum in the counts of a typical fiber. The response of a fiber
    is its flat over this spectrum at the wavelengths of its pixels. A grid
    point needs ``min_fibers`` fibers. The dispersion of a fiber cancels: the
    flat and a science spectrum have the same counts per pixel for the same
    flux density.

    A fiber without wavelengths keeps ``fallback`` (its flat over the median
    flat at each row).
    """
    flat_flux, wave = np.asarray(flat_flux, float), np.asarray(wave, float)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        row = flat_flux / np.nanmedian(flat_flux, axis=0)[None, :]
        response = row.copy() if fallback is None else np.array(fallback, float)
        solved = np.isfinite(wave).all(axis=1) & (np.diff(wave, axis=1) > 0).all(axis=1)
        if solved.sum() < min_fibers:
            return response
        throughput = np.nanmedian(row, axis=1)
        solved &= np.isfinite(throughput) & (throughput > 0)
        ref = np.median(wave[solved], axis=0)
        n = np.arange(1, margin + 1)
        grid = np.concatenate([ref[0] - (ref[1] - ref[0]) * n[::-1], ref, ref[-1] + (ref[-1] - ref[-2]) * n])
        on_grid = np.full((int(solved.sum()), len(grid)), np.nan)
        for i, k in enumerate(np.nonzero(solved)[0]):
            on_grid[i] = np.interp(grid, wave[k], flat_flux[k] / throughput[k], left=np.nan, right=np.nan)
        lamp = np.nanmedian(on_grid, axis=0)
        lamp[np.isfinite(on_grid).sum(axis=0) < min_fibers] = np.nan
        for k in np.nonzero(solved)[0]:
            response[k] = flat_flux[k] / np.interp(wave[k], grid, lamp, left=np.nan, right=np.nan)
    response[~np.isfinite(response) | (response < 0.05)] = np.nan
    return response


def finish_fiber_calibration(draft, extra_points=None, verbose=True) -> FiberCalibration:
    """Solve the wavelengths of all fibers of a draft of :func:`prepare_fiber_calibration`.

    ``extra_points`` holds the comb lines of the other arms of the comb group
    (the ``points`` of their stages, concatenated as two arrays), or None.
    """
    arm, arm_name, ts, fps = draft["arm"], draft["arm_name"], draft["traces"], draft["fps"]
    af, av = draft["arc"]
    meta = dict(draft["meta"])
    wave, wqc, boot = comb_wavelengths((af, av), draft["stage"], arm.wave_range, slit=draft["slit"], verbose=verbose,
                                       extra_points=extra_points)
    comb_lines, lsf = boot.pop("lines"), boot.pop("fwhm")
    with np.errstate(invalid="ignore"):
        decreasing = np.nanmedian(np.diff(wave, axis=1)) < 0
    if decreasing:
        # The sky steps interpolate on the wavelengths of a fiber and need them to increase with the row.
        raise RuntimeError(f"{arm_name}: the wavelength decreases with the row; set Detector.flip for this arm")
    rms = np.array([v[1] for v in wqc.values()])
    idmeta = draft["idmeta"]
    meta.update(fiber_id=idmeta, boot=boot, wave_rms_px_median=float(np.median(rms)), n_wave=len(wqc),
                trace_rms=ts.meta.get("rms"))
    if verbose:
        print(f"  [{arm_name}] {ts.nfiber} fibers ({idmeta['matched']} identified by {idmeta['method']}), "
              f"{len(wqc)} wavelength solutions (median rms {np.median(rms):.3f} px) "
              f"({time.time() - draft['t0']:.1f}s)")
    arc_qc = np.full((ts.nfiber, 2), np.nan)
    for k, (nl, r, _) in wqc.items():
        arc_qc[k] = nl, r
    response = flat_response(draft["flat_flux"], wave, fallback=draft["response"])
    return FiberCalibration(arm_name, ts, draft["template"], draft["flat_flux"], response, wave, fps, meta,
                            arc_qc, comb_lines, lsf)


def group_comb_points(frames, instrument, arm_name, drafts, cache_dir=None, verbose=True):
    """Return the comb lines of the other arms of the comb group of ``arm_name``: two arrays, or None.

    The arms of one comb group see the same etalon (``FiberArm.comb_group``),
    so their comb lines are the same lines. ``drafts`` is a dict of drafts by
    arm name; the function adds the draft of each partner arm that it must
    make (:func:`prepare_fiber_calibration`). With ``cache_dir``, the comb
    lines of each arm are kept in ``combpoints_<arm>.npz`` and read from
    there when present: runs of the single arms of one night then share
    them. A partner arm without calibration frames, or whose calibration
    fibers have no arc solution, gives no lines (a printed note).
    """
    inst = get_instrument(instrument)
    group = inst.arms[arm_name].comb_group
    available = {f.arm for f in frames if f.kind == TRACEFLAT}
    sig, to_pix = [], []
    for name, arm in inst.arms.items():
        if arm.comb_group != group or name not in available:
            continue
        cache = None if cache_dir is None else Path(cache_dir) / f"combpoints_{name}.npz"
        points = None
        if name in drafts:
            points = drafts[name]["stage"]["points"]
        elif cache is not None and cache.exists():
            with np.load(cache) as z:
                points = (z["wavenumber"], z["to_pix"])
        elif name != arm_name:
            try:
                drafts[name] = prepare_fiber_calibration(frames, inst, name, verbose=False)
                points = drafts[name]["stage"]["points"]
            except (RuntimeError, ValueError) as e:
                if verbose:
                    print(f"  [{arm_name}] no comb lines from {name}: {e}")
        if points is None:
            continue
        if cache is not None and not cache.exists():
            # Runs of other arms can read this file at any time: write it under another name, then rename it.
            tmp = cache.with_name(f"{cache.stem}.{os.getpid()}.tmp.npz")
            np.savez(tmp, wavenumber=points[0], to_pix=points[1])
            os.replace(tmp, cache)
        if name != arm_name:
            sig.append(points[0]), to_pix.append(points[1])
    return (np.concatenate(sig), np.concatenate(to_pix)) if sig else None

# ------------------------------------------------------------------------------------
# science
# ------------------------------------------------------------------------------------


LAMP_LIT = 20.0  # a calibration fiber is lit if its median flux is this many times the median of the sky fibers
LAMP_GUARD = 3  # sky fibers within this many traces of a lit calibration fiber do not enter the sky model
DRIFT_TAU_KMS = 0.5  # prior scatter of the wavelength drift between the arc and an exposure (about 0.1 px)
DRIFT_LENGTH_H = 1.0  # correlation time of the drift (hours)
DRIFT_MEAN_KMS = 5.0  # prior scatter of the mean drift of a night (about 0.25 px): the model does not pull it to zero
OFFSET_TAU_KMS = 0.3  # change of the offset between the sky zero point and the comb drift within a night
OFFSET_LENGTH_H = 2.0  # correlation time of this change (hours)
OFFSET_PRIOR_KMS = 1.0  # prior scatter of this offset for an arm without a measured value
SKY_ZERO_SYS_KMS = 0.1  # error of the sky-line zero point of one wavelength segment, beyond the photon noise
# Smallest error of the comb drift of one exposure. Without the constants of the fibers (comb_drift_errors) the
# noise of the drift is 0.006 to 0.018 km/s (2026-11-27, seven arms).
COMB_ERR_MIN_KMS = 0.01
# The tilt of the wavelength scale along an arm (km/s per 1000 A; wavelength_tilts).
TILT_OFFSET_TAU = 0.2  # change of "sky slope minus comb slope" within a night
TILT_SKY_TAU = 0.5  # change of the sky slope within a night, for a block without a comb slope
TILT_LENGTH_H = 2.0  # correlation time of these changes (hours)
TILT_PRIOR = 3.0  # prior scatter of the mean: it does not pull the tilt of a night to zero
TILT_SLOPE_MAX = 5.0  # a larger sky slope of one exposure is not a tilt of the scale: not used
TILT_MIN_EXPOSURES = 3  # fewer exposures with a sky slope: no tilt correction in the block
# The shape of the sky-line offsets along an arm beyond a straight line (km/s; scale_curve).
CURVE_SEGMENTS = 8  # parts of the arm with a sky-line offset each
CURVE_MIN_EXPOSURES = 5  # a part needs this number of exposures with an offset; else it gives no value
CURVE_MIN_NODES = 4  # fewer parts with a value: no curve
CURVE_MAX_KMS = 5.0  # a larger offset of one part in one exposure is not used
CURVE_ERR_FLOOR = 0.03  # smallest error of the value of a part (the catalog wavelengths of its lines)
COMB_SLOPE_ERR_MIN = 0.02  # smallest error of the comb slope of one exposure
COMB_SLOPE_MIN_FRACTION = 0.5  # a calibration fiber counts if it has a comb slope in this fraction of the exposures


def fiber_configuration(kind, names, ra, dec):
    """Return the target assignment in row order, with coordinates rounded to 0.036 arcsec.

    A field label can be reused for different assignments. Names alone are
    also insufficient: some observing programs reuse target labels. Empty
    coordinates have a common value so that unused fibers compare equal.
    """
    def coord(value):
        return f"{value:.5f}" if np.isfinite(value) else ""

    return tuple((str(k), str(n), coord(r), coord(d)) for k, n, r, d in zip(kind, names, ra, dec))


@dataclass
class FiberExposure:
    """One science exposure after extraction and flat fielding (before the sky)."""

    frame: object
    header: fits.Header
    wave: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    kind: np.ndarray  # per fiber: OBJECT, SKY, SIMCAL or UNUSED
    names: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    resolution: float
    leak: np.ndarray  # response of the extraction to a faint halo, per fiber and row (fiber.extract)
    sat_counts: np.ndarray  # lower bound of the counts of saturated fiber rows; 0: not saturated
    assigned: np.ndarray  # per fiber: the type in the observation plan (a fiber off its target is UNUSED)
    dvar: np.ndarray  # derivative of err^2 to the flux, per pixel (the variance follows the measured counts)
    converged: np.ndarray  # per fiber: False if its positioner moved but did not converge on its position
    # Part of err^2 that the exposures of a field share (the halo correction): set by reduce_exposures.
    sysvar: np.ndarray = None

    @property
    def field(self):
        """The field label (header ``OBJECT``)."""
        return str(self.header.get("OBJECT", ""))

    @property
    def field_key(self):
        """The field label and the assignment of its fibers."""
        return self.field, fiber_configuration(self.kind, self.names, self.ra, self.dec)

    def sky_fibers(self):
        """Indices of the usable sky fibers: not empty, and not within ``LAMP_GUARD`` traces of a lit calibration fiber.

        A lit simultaneous-calibration fiber (a lamp spectrum far brighter than
        the sky) puts its wings, halo and saturated lines into its neighbors on
        the slit, and the sky model would take them for sky.
        """
        valid = np.isfinite(self.wave) & np.isfinite(self.flux) & np.isfinite(self.err) & (self.err > 0)
        sky = (self.kind == "SKY") & valid.any(axis=1)
        cal = np.nonzero(self.kind == "SIMCAL")[0]
        if sky.any() and len(cal):
            with np.errstate(invalid="ignore"):
                level = np.nanmedian(self.flux, axis=1)
            sky_level = max(float(np.nanmedian(level[sky])), 1.0)
            for k in cal[np.nan_to_num(level[cal]) > LAMP_LIT * sky_level]:
                sky[max(k - LAMP_GUARD, 0):k + LAMP_GUARD + 1] = False
        return np.nonzero(sky)[0]


def saturated_counts(im, traces: FiberTraceSet):
    """Return a lower bound of the counts of each fiber row with a saturated pixel; 0 elsewhere; shape (nfiber, ny).

    A fiber row is saturated if a pixel within 2 sigma of the trace center has
    ``MASK_SAT``. The bound is the counts of the fiber profile (Gaussian) with
    its peak at the saturation level of the frame.
    """
    sat = (im.mask & MASK_SAT) != 0
    out = np.zeros((traces.nfiber, traces.ny))
    if not sat.any():
        return out
    level = float(np.median(im.data[sat]))  # electrons, after the bias subtraction
    y = np.arange(traces.ny)
    c, s = traces.centers(y), traces.sigmas(y)
    nx = sat.shape[1]
    cs = np.concatenate([np.zeros((traces.ny, 1), int), np.cumsum(sat, axis=1)], axis=1)
    for k in range(traces.nfiber):
        lo = np.clip(np.ceil(c[k] - 2 * s[k]).astype(int), 0, nx)  # the pixel centers within 2 sigma
        hi = np.clip(np.floor(c[k] + 2 * s[k]).astype(int) + 1, 0, nx)
        hit = cs[y, hi] > cs[y, lo]
        out[k, hit] = level * np.sqrt(2 * np.pi) * s[k, hit]
    return out


def extract_exposure(frame, cal: FiberCalibration, instrument, halo=None) -> FiberExposure:
    """Trace shift (flexure), scattered light, crosstalk-aware extraction and flat fielding of one science frame.

    ``halo`` is ``(c1, counts)``: the halo coefficient and the extracted counts
    of a first extraction. Then the function removes the halo light of all
    fibers (:func:`~specforge.fiber.extract.halo_image`, with the profile
    ``halo_image_profile`` of the arm) from the image before the
    scattered-light fit. In the gaps between the fibers, the halo of a
    bright star is not scattered light. In the scattered-light model, it would
    spread over the fibers on both sides of the star.

    Saturated fiber rows (:func:`saturated_counts`) get no value; the returned
    exposure keeps the lower bound of their counts (``sat_counts``). Rows with
    a cosmic ray that the fit of the row keeps
    (:func:`~specforge.fiber.extract.cosmic_ray_rows`) get no value either;
    ``SF CR_ROWS`` gives their number.
    """
    inst = get_instrument(instrument)
    arm = inst.arm(inst.read_header(frame.path))
    det = arm.detector
    raw, header = inst.read_raw(frame.path)
    im = preprocess(raw, det)
    # Flexure between the flat and this frame: shift all traces (a fraction of a pixel).
    bg = fiber_background(im.data, cal.traces)
    dx = trace_offset(im.data, cal.traces, bg)
    dx += trace_offset(im.data, cal.traces.shifted(dx), bg)  # the second call removes the second-order error
    traces = cal.traces.shifted(dx)
    header["HIERARCH SF TRACE_SHIFT_PX"] = (round(dx, 4), "trace shift relative to the flat")
    status = inst.setup_status(arm.name)
    if status is not None:
        header["HIERARCH SF SETUP_STATUS"] = (status, "validation status of the setup")
    if halo is None:
        bg = fiber_background(im.data, traces)
    else:
        light = halo_image(halo[1], traces, halo[0], im.data.shape[1], arm.halo_image_profile, cal.template,
                           rows=arm.halo_rows)
        bg = fiber_background(im.data - light, traces)
    flux, var, leak, dvar = extract_fibers(im.data, im.var, im.mask, traces, det.read_noise, background=bg,
                                           template=cal.template, leak=True, dvar=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        flux = flux / cal.response
        dvar = dvar / cal.response  # in the units of the flat-fielded flux
        # Photon and read noise, plus the noise floor of bright spectra (independent between exposures).
        err = np.sqrt(var / cal.response**2 + (arm.noise_floor * np.clip(flux, 0, None)) ** 2)
    sat = saturated_counts(im, traces)
    flux[sat > 0] = np.nan
    err[sat > 0] = np.nan
    cr = cosmic_ray_rows(flux, err)
    flux[cr] = np.nan
    err[cr] = np.nan
    header["HIERARCH SF CR_ROWS"] = (int(cr.sum()), "fiber rows with a cosmic ray (no value)")
    table = inst.fiber_table(frame.path)

    def column(key, default):
        return np.array([table.get(int(f), {}).get(key, default) if f > 0 else default for f in cal.fps])

    kind = column("type", "UNUSED")
    assigned = np.array([table.get(int(f), {}).get("assigned", k) if f > 0 else k for f, k in zip(cal.fps, kind)])
    return FiberExposure(frame, header, cal.wave.copy(), flux, err, kind, column("name", ""),
                         column("ra", np.nan), column("dec", np.nan), arm.resolution, leak, sat_counts=sat,
                         assigned=assigned, dvar=dvar, converged=column("converged", True).astype(bool))


def halo_points(ex, cal: FiberCalibration, profile, rows=None, along=0.0):
    """Points of the halo fit of one exposure: one per sky fiber; None with fewer than 5.

    Returns the arrays ``(fibers, neighbor light, excess)``: the index of
    each sky fiber with a point, its median neighbor light and its median
    counts above the sky model, on its continuum pixels
    (:func:`fit_crosstalk`).
    """
    sky_idx = ex.sky_fibers()
    if len(sky_idx) < 5:
        return None
    raw = ex.flux * cal.response
    nl = neighbor_light(raw, cal.traces, profile, rows, along) * ex.leak
    # Rows with a saturated fiber within the halo reach have halo light of unknown size.
    unknown = neighbor_light(ex.sat_counts, cal.traces, profile) > 0
    model = master_sky([ex.wave[k] for k in sky_idx], [ex.flux[k] for k in sky_idx], [ex.err[k] for k in sky_idx])
    # All sky fibers enter: the sky model rejects the most contaminated ones, but these fibers determine c1.
    fibers, pts = [], []
    for k in sky_idx:
        S = model(ex.wave[k]) * cal.response[k]
        e = ex.err[k] * cal.response[k]
        cont = (np.isfinite(raw[k]) & np.isfinite(S) & np.isfinite(e) & ~unknown[k]
                & (sky_lines_only(S) < 2 * np.nanmedian(e)) & ~nebular_mask(ex.wave[k]))
        if cont.sum() > 100:
            fibers.append(int(k))
            pts.append((np.median(nl[k][cont]), np.median((raw[k] - S)[cont])))
    return (np.array(fibers), *np.array(pts).T) if len(pts) >= 5 else None


def fit_crosstalk(exs, cal: FiberCalibration, profile, rows=None, along=0.0):
    """Return the halo crosstalk coefficient ``c1`` of a setup and its error, from the sky fibers of all exposures.

    The continuum of a sky fiber (counts per row, sky-line and nebular pixels
    excluded) is the response times the sky model, plus
    ``c1 * neighbor_light * leak`` (:func:`~specforge.fiber.extract.neighbor_light`,
    with the halo ``profile`` of the arm, its row terms ``rows`` and its
    kernel ``along`` the dispersion, and the leak factor of the extraction).
    Each sky fiber gives one point: its
    median excess over the sky model and its median neighbor light. The
    excesses of the fibers differ by more than their photon noise, so the rows
    of one fiber are not independent points. A straight line through the
    points of one exposure gives ``c1``; the scatter of the points gives its
    error. The function combines the exposures with inverse-variance weights.
    Exposures with bright stars next to sky fibers determine the result.
    Returns ``(0, inf)`` if no exposure has enough sky fibers.

    The value differs by 1 to 15% from night to night. The far halo follows
    it; the halo of the fibers within 5 pitches does not
    (``FiberArm.halo_near``, :func:`reduce_exposures`). A fit of the far
    fibers alone has an error 15 times as large and is not used.
    """
    est = []
    for ex in exs:
        pts = halo_points(ex, cal, profile, rows, along)
        if pts is None:
            continue
        _, x, r = pts
        if np.ptp(x) <= 0:
            continue
        b, a = np.polyfit(x, r, 1)
        res = r - (a + b * x)
        err = np.sqrt(np.sum(res**2) / (len(x) - 2) / np.sum((x - x.mean()) ** 2))
        est.append((b, err))
    if not est:
        return 0.0, np.inf
    c, e = np.array(est).T
    w = 1.0 / e**2
    return float(np.sum(w * c) / np.sum(w)), float(1.0 / np.sqrt(np.sum(w)))


TILT_MAX_KMS = 15.0  # a larger difference of the comb drift between the slit ends is not a tilt: no correction
TILT_MIN_FIBERS = 2  # calibration fibers with a comb drift at each slit end, for a tilt
# The sky throughput of a fiber that a partner arm measured (FiberArm.sky_throughput_from) differs from the
# throughput in this arm by this fraction (rms; the green and red arms of 4MOST differ by 0.02 to 0.03).
PARTNER_SCALE_TAU = 0.03


def comb_tilt(x, v, e, slit_range):
    """Fit ``v = v0 + slope * (x - x0)`` to the comb drifts ``v`` (errors ``e``) of the calibration fibers at ``x``.

    ``x`` is the position of each fiber across the slit and ``slit_range``
    the positions of the first and the last fiber of the slit. Returns
    ``(v0, slope, slope_err, x0)``: ``x0`` is the weighted mean position, so
    ``v0`` is the weighted mean drift. The error of the slope comes from the
    scatter of the fibers around the line. Without ``TILT_MIN_FIBERS`` fibers
    in the first and in the last quarter of the slit, the slope and its error
    are NaN: the fibers of one slit end have no lever arm.
    """
    x, v, e = (np.asarray(a, float) for a in (x, v, e))
    w = 1.0 / np.maximum(e, 1e-3) ** 2
    x0 = float(np.sum(w * x) / np.sum(w))
    v0 = float(np.sum(w * v) / np.sum(w))
    lo, hi = slit_range
    quarter = 0.25 * (hi - lo)
    if min((x < lo + quarter).sum(), (x > hi - quarter).sum()) < TILT_MIN_FIBERS:
        return v0, np.nan, np.nan, x0
    sxx = np.sum(w * (x - x0) ** 2)
    slope = float(np.sum(w * (x - x0) * (v - v0)) / sxx)
    resid = v - v0 - slope * (x - x0)
    scatter2 = np.sum(w * resid**2) / max(len(x) - 2, 1) / np.mean(w)
    return v0, slope, float(np.sqrt(scatter2 / np.sum((x - x0) ** 2))), x0


def measure_comb_drift(ex: FiberExposure, cal: FiberCalibration, fibers=None):
    """Return QC values of the comb in the calibration fibers of a science exposure, or ``{}`` without a comb.

    Each lit calibration fiber gives the velocity offset of its comb lines
    against the comb line list of the calibration
    (:func:`~specforge.fiber.comb.comb_drift`). ``simcal_drift_kms`` is the
    inverse-variance mean over the fibers and ``simcal_drift_err_kms`` the
    standard error from their scatter: the scatter around the line along the
    slit if the tilt is applied (:func:`slit_tilt`), else around the mean. A
    tilt is not an error of the mean drift. ``simcal_drift_low_kms`` and
    ``simcal_drift_high_kms`` are the means of the two ends of the slit.
    The calibration fibers are at the two ends of the slit, so they also
    give the change of the drift along the slit (:func:`comb_tilt`):
    ``simcal_tilt_kms`` is the difference between the last and the first
    fiber of the slit, with its error, and ``simcal_tilt_slope`` and
    ``simcal_tilt_x0`` are the slope (km/s per pixel across the slit) and
    its reference position. :func:`reduce_exposures` applies the tilt and
    the mean drift (with the offset to the sky lines).

    With a dictionary ``fibers`` the function also gives the residual of
    each calibration fiber about the mean or the line along the slit
    (``fibers["residuals"]``: fiber index to km/s) and the number of terms
    of that model (``fibers["terms"]``), for :func:`comb_drift_errors`.
    """
    centers = cal.traces.centers(np.array([cal.traces.ny // 2]))[:, 0]
    rows = []
    for k in np.nonzero(ex.kind == "SIMCAL")[0]:
        v, e, n = comb_drift(ex.flux[k], ex.err[k], ex.wave[k], cal.comb_lines)
        if n:
            rows.append((k, v, e))
    if len(rows) < 2:
        return {}
    k, v, e = np.array(rows).T
    w = 1.0 / np.maximum(e, 1e-3) ** 2
    out = dict(simcal_drift_kms=float(np.sum(w * v) / np.sum(w)),
               simcal_drift_err_kms=float(np.std(v, ddof=1) / np.sqrt(len(v))), simcal_fibers=float(len(v)))
    resid, terms = v - np.mean(v), 1
    for name, part in (("low", k < 0.5 * len(ex.kind)), ("high", k > 0.5 * len(ex.kind))):
        if part.any():
            out[f"simcal_drift_{name}_kms"] = float(np.sum(w[part] * v[part]) / np.sum(w[part]))
    x = centers[k.astype(int)]
    v0, slope, slope_err, x0 = comb_tilt(x, v, e, (centers.min(), centers.max()))
    if np.isfinite(slope):
        span = float(centers.max() - centers.min())
        out.update(simcal_tilt_kms=slope * span, simcal_tilt_err_kms=slope_err * span, simcal_tilt_slope=slope,
                   simcal_tilt_x0=x0)
        if abs(slope * span) <= TILT_MAX_KMS and len(v) > 2:
            resid, terms = v - v0 - slope * (x - x0), 2
            out["simcal_drift_err_kms"] = float(np.sqrt(np.sum(resid**2) / (len(v) - 2) / len(v)))
    if fibers is not None:
        fibers.update(residuals={int(a): float(b) for a, b in zip(k, resid)}, terms=terms)
    return out


COMB_CONSTANT_MIN_EXPOSURES = 3  # fewer exposures in a block: the constants of the fibers are not measured


def comb_drift_errors(comb_qc, fibers):
    """Replace the error of the comb drift of each exposure by the scatter of its fibers without their constants.

    ``comb_qc`` has the values of :func:`measure_comb_drift` for the
    exposures of a block and ``fibers`` the residuals of their calibration
    fibers (its argument ``fibers``). The comb drift of a calibration fiber
    has a constant of its own, the same in all exposures (0.2 to 0.6 km/s
    rms between the fibers on 2026-11-27). The scatter of the fibers about
    their mean in one exposure is mostly these constants, and they do not
    change the mean drift from one exposure to the next while the same
    fibers have a comb. The error of the drift is that of its change: the
    scatter of the residuals after the constant of each fiber (its median
    over the exposures) is removed, with the factor ``m / (m - 1)`` for the
    ``m`` exposures that give the constants. With the constants in it, the
    error was 8 to 14 times this value (0.06 to 0.20 km/s against 0.006 to
    0.018 km/s), and the sky zero point of each exposure had too much
    weight in the zero point (:func:`comb_zero_points`). The value with the
    constants stays as ``simcal_drift_scatter_kms``. With fewer than
    ``COMB_CONSTANT_MIN_EXPOSURES`` exposures with a comb, nothing changes.
    """
    have = [i for i, f in enumerate(fibers) if f.get("residuals")]
    m = len(have)
    if m < COMB_CONSTANT_MIN_EXPOSURES:
        return comb_qc
    keys = sorted({k for i in have for k in fibers[i]["residuals"]})
    R = np.full((len(fibers), len(keys)), np.nan)
    for i in have:
        for k, r in fibers[i]["residuals"].items():
            R[i, keys.index(k)] = r
    count = np.isfinite(R).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        constant = np.where(count >= 2, np.nanmedian(R, axis=0), np.nan)
    for i in have:
        x = (R[i] - constant)[np.isfinite(R[i]) & np.isfinite(constant)]
        terms = fibers[i]["terms"]
        if len(x) > terms and "simcal_drift_err_kms" in comb_qc[i]:
            comb_qc[i]["simcal_drift_scatter_kms"] = comb_qc[i]["simcal_drift_err_kms"]
            comb_qc[i]["simcal_drift_err_kms"] = float(np.sqrt(np.sum(x**2) / (len(x) - terms) / len(x) * m / (m - 1)))
    return comb_qc


def measure_comb_slopes(ex: FiberExposure, cal: FiberCalibration):
    """Return ``{fiber index: slope}`` of the comb of each lit calibration fiber along the dispersion.

    The slope (km/s per 1000 A) is that of a straight line through the
    offsets of the comb lines of the fiber against the comb line list
    (:func:`~specforge.fiber.comb.comb_slope`): a stretch of the spectrum
    since the calibration, plus a constant of the fiber (the residual of its
    wavelength solution). Empty without a comb.
    """
    out = {}
    for k in np.nonzero(ex.kind == "SIMCAL")[0]:
        slope, _ = comb_slope(*comb_line_offsets(ex.flux[k], ex.err[k], ex.wave[k], cal.comb_lines))
        if np.isfinite(slope):
            out[int(k)] = slope
    return out


def common_comb_slope(slopes):
    """Return the comb slope that the calibration fibers share in each exposure: value and error, shape (n, 2).

    ``slopes`` has one dictionary of :func:`measure_comb_slopes` per
    exposure. The slope of a fiber is the stretch of the spectrograph in that
    exposure plus a constant of the fiber, which is several times larger
    than the change of the stretch within a night. The mean over the fibers
    would jump when a fiber has no value in one exposure. So the constant of
    each fiber (its median over the exposures) is removed first. The value
    of an exposure is the median of the remaining slopes of its fibers, plus
    the median of the constants; the error is the robust standard error over
    the fibers. The level of the result has no meaning of its own: the sky
    lines give the level of the tilt (:func:`wavelength_tilts`). A fiber
    counts if it has a slope in ``COMB_SLOPE_MIN_FRACTION`` of the exposures.
    NaN for an exposure with fewer than two such fibers.
    """
    n = len(slopes)
    out = np.full((n, 2), np.nan)
    fibers = sorted({k for d in slopes for k in d})
    if not n or not fibers:
        return out
    S = np.array([[d.get(k, np.nan) for k in fibers] for d in slopes], float)
    S = S[:, np.isfinite(S).sum(axis=0) >= max(COMB_SLOPE_MIN_FRACTION * n, 1)]
    if S.shape[1] < 2:
        return out
    constant = np.nanmedian(S, axis=0)
    level = float(np.median(constant))
    for i in range(n):
        r = (S[i] - constant)[np.isfinite(S[i])]
        if len(r) >= 2:
            med = float(np.median(r))
            sigma = 1.4826 * float(np.median(np.abs(r - med)))
            out[i] = level + med, max(1.2533 * sigma / np.sqrt(len(r)), COMB_SLOPE_ERR_MIN)
    return out


def wavelength_tilts(mjd, sky, comb=None):
    """Return the tilt of the wavelength scale of each exposure: ``(applied, error, source)``, km/s per 1000 A.

    The wavelength scale of an arm has a tilt against the sky lines: the
    comb wavelengths come from the arc lamp in the calibration fibers, and
    the spectrograph stretches the spectrum between the calibration and an
    exposure. ``sky`` holds the slope of the sky-line offsets along the arm
    in each exposure and its error (:func:`~specforge.fiber.sky.sky_slope`;
    NaN: none), shape (n, 2). One sky slope has an error of 0.1 to 0.2 km/s
    per 1000 A. ``comb`` holds the comb slope of the calibration fibers
    (:func:`common_comb_slope`): it follows the change of the stretch from
    exposure to exposure with a small error, and its level has no meaning.

    The model is that of the zero point (:func:`comb_zero_points`): ``tilt =
    comb slope + offset``, and the offset "sky slope minus comb slope" is a
    Gaussian process over time around a constant (``TILT_OFFSET_TAU``,
    ``TILT_LENGTH_H``, wide prior ``TILT_PRIOR`` on the constant). Without a
    comb slope in every exposure, the sky slopes alone give the tilt
    (``TILT_SKY_TAU``). A sky slope beyond ``TILT_SLOPE_MAX`` is not used,
    and a slope far from the prediction of the others is rejected
    (:func:`_drift_gp`). ``source`` is ``COMB+SKY``, ``SKY`` or ``NONE``:
    with fewer than ``TILT_MIN_EXPOSURES`` sky slopes, the tilt is zero.
    """
    sky = np.asarray(sky, float).reshape(-1, 2)
    n = len(sky)
    none = np.zeros(n), np.full(n, np.nan), "NONE"
    has = np.isfinite(sky).all(axis=1) & (sky[:, 1] > 0) & (np.abs(sky[:, 0]) < TILT_SLOPE_MAX)
    if has.sum() < TILT_MIN_EXPOSURES:
        return none
    comb = None if comb is None else np.asarray(comb, float).reshape(-1, 2)
    with_comb = comb is not None and len(comb) == n and bool(np.isfinite(comb).all())
    if with_comb:
        comb_err = np.maximum(comb[:, 1], COMB_SLOPE_ERR_MIN)
        y, y_err = sky[:, 0] - comb[:, 0], np.hypot(sky[:, 1], comb_err)
        tau = TILT_OFFSET_TAU
    else:
        y, y_err, tau = sky[:, 0], sky[:, 1], TILT_SKY_TAU
    posterior, used = _drift_gp(mjd, np.where(has, y, np.nan), np.where(has, y_err, np.nan), tau, TILT_LENGTH_H, 4.0,
                                TILT_PRIOR)
    if used.sum() < TILT_MIN_EXPOSURES:
        return none
    mean, sd = posterior(used)
    if with_comb:
        return comb[:, 0] + mean, np.hypot(comb_err, sd), "COMB+SKY"
    return mean, sd, "SKY"


def slit_tilt(qc, cal: FiberCalibration):
    """Return the velocity offset of each fiber from the tilt of the comb drift along the slit (km/s), or None.

    The offset is zero at the mean position of the calibration fibers and
    changes linearly across the slit (:func:`comb_tilt`). No correction
    without a tilt in ``qc``, or if the tilt is above ``TILT_MAX_KMS``.
    """
    slope = qc.get("simcal_tilt_slope")
    if slope is None or not np.isfinite(slope) or abs(qc["simcal_tilt_kms"]) > TILT_MAX_KMS:
        return None
    centers = cal.traces.centers(np.array([cal.traces.ny // 2]))[:, 0]
    return slope * (centers - qc["simcal_tilt_x0"])


def measure_sky_lines(ex: FiberExposure):
    """Return the sky-line shift (A), the throughput and the line width (A^2) of every fiber, shape (nfiber, 6).

    The columns are the shift, its error, the throughput, its error, the
    width term and its error (:func:`~specforge.fiber.sky.fit_sky_lines`).

    A sky fiber is measured against the sky model fitted without it; nebular
    windows are not used (:func:`~specforge.fiber.sky.fit_sky_lines`). NaN if
    the exposure has fewer than 3 sky fibers or the fiber has no sky lines.
    A wavelength range without catalog sky lines gives no correction. Stellar
    absorption in a blue sky fiber must not set its shift or throughput.
    """
    nf = len(ex.kind)
    corr = np.full((nf, 6), np.nan)
    sky_idx = ex.sky_fibers()
    if len(sky_idx) < 3:
        return corr
    wave = ex.wave[np.isfinite(ex.wave)]
    if not len(wave):
        return corr
    cat = load_linelist("sky_vacuum.csv", (float(wave.min()), float(wave.max())))
    if not np.any(~nebular_mask(cat["wave"])):
        return corr
    model = master_sky([ex.wave[k] for k in sky_idx], [ex.flux[k] for k in sky_idx], [ex.err[k] for k in sky_idx])
    used = sky_idx[model.used]
    for k in range(nf):
        ref = model.leave_one_out(int(np.nonzero(used == k)[0][0])) if k in used else model
        r = fit_sky_lines(ex.wave[k], ex.flux[k], ex.err[k], ref, mask=nebular_mask(ex.wave[k]))
        if r is not None:
            corr[k] = r["shift"], r["shift_err"], r["scale"], r["scale_err"], r["width"], r["width_err"]
    return corr


def partner_throughputs(out_dir, arm, frames, fps):
    """Return the sky throughputs that the partner arms measured for the fibers of each frame.

    The lamp flat does not give the throughput of a fiber for the light of
    the sky: the two differ by 7 to 10% (rms over the fibers of 4MOST). The
    sky lines of a fiber measure the difference (:func:`measure_sky_lines`).
    An arm with few or no sky lines cannot measure it. The difference is a
    property of the fiber and nearly the same in the arms of a spectrograph,
    so such an arm takes it from its partner arms
    (``FiberArm.sky_throughput_from``).

    For each frame the function reads the products of the partner arms of the
    same exposure in ``out_dir`` (``<partner>_<frame>_fibers.fits``; the fiber
    table only) and returns ``{partner: (nfiber, 2)}``: the throughput and its
    error on the fibers with the slit positions ``fps``; NaN without a
    measurement. A partner without a product is not in the dictionary.
    """
    out = []
    for frame in frames:
        found = {}
        for partner in arm.sky_throughput_from:
            path = Path(out_dir) / f"{partner}_{frame.name}_fibers.fits"
            if not path.exists():
                continue
            with fits.open(path) as h:
                t = h["ORDERS"].data
                rows = {int(o): (float(v), float(e)) for o, v, e in zip(t["order"], t["sky_scale"], t["sky_scale_err"])}
            found[partner] = np.array([rows.get(int(f), (np.nan, np.nan)) if f > 0 else (np.nan, np.nan) for f in fps])
        out.append(found)
    return out


def partner_shifts(out_dir, arm, frames, fps):
    """Return the sky-line shift of each fiber from the arm ``arm.sky_shift_from`` as a velocity (km/s), or None.

    The sky-line shift of a fiber is its place on the slit along the
    dispersion: one value for a calibration block (:func:`block_shifts`),
    and the same velocity in the arms of a spectrograph. An arm with few or
    no sky lines cannot measure it. The function reads the applied shift
    (column ``sky_shift_applied``, Angstrom) and the wavelengths of the
    product of the other arm for the first frame that has one, and returns
    ``c * shift / wavelength`` on the fibers with the slit positions
    ``fps`` (the wavelength is the median of the fiber). A fiber without a
    value gets 0. None without a product of that arm: the arm then keeps
    its own shifts.
    """
    for frame in frames:
        path = Path(out_dir) / f"{arm.sky_shift_from}_{frame.name}_fibers.fits"
        if not path.exists():
            continue
        with fits.open(path) as h:
            t = h["ORDERS"].data
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                center = np.nanmedian(np.asarray(h["WAVE"].data, float), axis=1)
            velocity = C_KMS * np.asarray(t["SKY_SHIFT_APPLIED"], float) / center
        rows = dict(zip(np.asarray(t["ORDER"]).astype(int).tolist(), velocity.tolist()))
        out = np.array([rows.get(int(f), 0.0) if f > 0 else 0.0 for f in fps], float)
        return np.where(np.isfinite(out), out, 0.0)
    return None


def reference_throughputs(out_dir, arm, frames, fps):
    """Return the flux scale of the fibers of each frame from the reference arm: a list of arrays or None.

    The sky throughput that an arm applies to a fiber comes from its own sky
    lines. Its error is several percent for a fiber with a bright star, which
    hides the sky lines, and it is not the same error in each arm: the
    spectrum of a star then has steps between the arms (6% for stars
    brighter than G = 15.5). The throughput itself is the same in the arms
    within 0.5 to 1.6% (twilight frames). So the spectra of all arms of a
    spectrograph get the throughput of one arm as their flux scale
    (``FiberArm.flux_scale_from``); each arm still subtracts the sky with
    its own value.

    For each frame the function reads ``sky_scale_applied`` and
    ``sky_scale_profile`` (the throughput profile at the fiber) of the
    product of the reference arm of the same exposure in ``out_dir`` and
    returns both on the fibers with the slit positions ``fps``, shape
    ``(2, nfiber)`` (NaN: no value); None for a frame without that product,
    and None if the arm has no reference arm.
    """
    name = getattr(arm, "flux_scale_from", None)
    if not name:
        return None
    out = []
    for frame in frames:
        path = Path(out_dir) / f"{name}_{frame.name}_fibers.fits"
        if not path.exists():
            out.append(None)
            continue
        with fits.open(path) as h:
            t = h["ORDERS"].data
            rows = {int(o): (float(v), float(p))
                    for o, v, p in zip(t["order"], t["sky_scale_applied"], t["sky_scale_profile"])}
        out.append(np.array([rows.get(int(f), (np.nan, np.nan)) if f > 0 else (np.nan, np.nan) for f in fps]).T)
    return out


def flux_scale(scale, reference, trend=None):
    """Return the flux scale of each fiber from the reference arm; the throughput ``scale`` where it has no value.

    ``reference`` is ``(throughput, profile)`` of the fibers in the reference
    arm (:func:`reference_throughputs`), or None. The throughput profile
    against the field radius and along the slit is not the same in the arms
    (at the edge of the field the green arm of LRS is 3 to 9% above the red
    arm; along the slit the two differ by 1 to 3%). The flux scale of a
    fiber is thus its ratio to the profile in the reference arm, times the
    profile of this arm at the fiber (``trend``; None: 1).
    """
    scale = np.asarray(scale, float)
    if reference is None:
        return scale
    value, profile = (np.asarray(x, float) for x in reference)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = value / profile * (1.0 if trend is None else np.asarray(trend, float))
    return np.where(np.isfinite(out) & (value > 0.2), out, scale)


def partner_corrections(partners):
    """Combine the partner throughputs of the exposures of one field: one ``(nfiber, 2)`` array per partner arm.

    ``partners`` is a list of the dictionaries of :func:`partner_throughputs`.
    The inverse-variance mean over the exposures gives one value per fiber
    and partner arm. Its error gets ``PARTNER_SCALE_TAU`` once: the
    difference between two arms is the same in all exposures of a field. The
    arrays have the throughput and its error of each fiber, for
    :func:`combine_fibers`.
    """
    out = []
    for name in sorted({k for p in partners for k in p}):
        c = np.array([p[name] for p in partners if name in p])
        mean, sw = inverse_variance_mean(c[:, :, 0], c[:, :, 1])
        with np.errstate(divide="ignore"):
            out.append(np.column_stack([mean, np.where(sw > 0, np.sqrt(1.0 / sw + PARTNER_SCALE_TAU**2), np.nan)]))
    return out


PROFILE_MIN_FIBERS = 30  # sky fibers of the outermost part of the field for the throughput profile
PROFILE_PARTS = 10  # the largest part has one tenth of the fibers
PROFILE_MIN_NODES = 3  # fewer parts: no profile
PROFILE_SLIT_PARTS = 12  # parts of the slit for the change of the throughput along the slit
SHAPE_PARTS = 8  # parts of an arm in wavelength for the throughput shape
SHAPE_MIN_PIXELS = 200  # valid pixels of a sky fiber in a part
SHAPE_MAX_ERR = 0.02  # largest error of the value of a sky fiber in a part (fraction of its sky)


def field_radius(ex: FiberExposure):
    """Return the distance of each fiber from the field center (degrees); NaN for a fiber without coordinates."""
    ra0, dec0 = ex.header.get("RA"), ex.header.get("DEC")
    if ra0 is None or dec0 is None:
        return np.full(len(ex.kind), np.nan)
    d_ra = (np.asarray(ex.ra, float) - float(ra0) + 180.0) % 360.0 - 180.0
    return np.hypot(d_ra * np.cos(np.radians(float(dec0))), np.asarray(ex.dec, float) - float(dec0))


def throughput_profile(radius, values, min_fibers=PROFILE_MIN_FIBERS):
    """Return the sky throughput against the distance from the field center: ``(radius, throughput)`` of its nodes.

    The lamp flat does not light the field as the sky does. At the edge of
    the 4MOST field the sky lines of a fiber are 15 to 50% brighter against
    the lamp flat than in the center, and the change is steep (most of it is
    in the last 0.2 degree). ``radius`` and ``values`` are the distances
    (degrees) and the sky-line throughputs of the sky fibers of all exposures
    of a calibration block. The nodes are the medians of parts of the
    fibers, sorted by distance: the outermost ``min_fibers`` fibers, the next
    ``min_fibers`` fibers, then parts that double in size toward the center
    (at most one part in ``PROFILE_PARTS`` of all fibers), where the profile
    is flat. Returns None with fewer than ``PROFILE_MIN_NODES`` parts: then
    the throughput has no profile.
    """
    r, v = np.asarray(radius, float), np.asarray(values, float)
    ok = np.isfinite(r) & np.isfinite(v) & (v > 0.2)
    order = np.argsort(r[ok])
    r, v = r[ok][order], v[ok][order]
    nodes, hi, size = [], len(r), min_fibers
    largest = max(len(r) // PROFILE_PARTS, min_fibers)
    while hi >= min_fibers:
        lo = hi - size if hi - size >= min_fibers else 0  # the last part takes the fibers that are left
        nodes.append((float(np.median(r[lo:hi])), float(np.median(v[lo:hi]))))
        hi = lo
        if len(nodes) >= 2:
            size = min(2 * size, largest)
    if len(nodes) < PROFILE_MIN_NODES:
        return None
    nodes = np.array(nodes[::-1])
    return nodes[:, 0], nodes[:, 1]


def slit_profile(position, values, parts=PROFILE_SLIT_PARTS, min_fibers=PROFILE_MIN_FIBERS):
    """Return the sky throughput against the position on the slit: ``(position, throughput)`` of its nodes.

    ``values`` are the throughputs of the sky fibers of a calibration block
    over the profile against the field radius (:func:`throughput_profile`),
    and ``position`` their positions on the slit (the index of the trace).
    The light of the lamp and the light of the sky do not fill the
    spectrograph in the same way, and the difference changes along the slit
    by 1 to 3%, not by the same amount in the arms. The nodes are the
    medians of ``parts`` parts with equal numbers of fibers, divided by
    their median. Returns None if a part has fewer than ``min_fibers``
    fibers. Apply it with a linear interpolation, constant beyond the first
    and the last node.
    """
    x, v = np.asarray(position, float), np.asarray(values, float)
    ok = np.isfinite(x) & np.isfinite(v) & (v > 0.2)
    if ok.sum() < parts * min_fibers:
        return None
    order = np.argsort(x[ok], kind="stable")
    groups = np.array_split(order, parts)
    nodes = np.array([(np.median(x[ok][g]), np.median(v[ok][g])) for g in groups])
    return nodes[:, 0], nodes[:, 1] / np.median(nodes[:, 1])


def scatter_profile(radius, ratio, min_fibers=PROFILE_MIN_FIBERS):
    """Return the scatter of the sky throughputs about their profile against the distance from the field center.

    ``ratio`` is the throughput of each sky fiber over the profile at its
    place (:func:`throughput_profile` times :func:`slit_profile`). The
    scatter of a part is 1.4826 times the median of ``|ratio - 1|``, with the
    parts of :func:`throughput_profile`. Inside 1.1 degrees the fibers
    scatter by 3 to 5% about the profile; beyond 1.2 degrees the 16 to 84%
    range is 0.85 to 1.3, and one scatter for the field took 5 to 13% of
    these precise values for failed measurements (their sky lines stayed
    with 20 to 30% of their flux). Returns ``(radius, scatter)`` of the
    nodes (apply with :func:`profile_at`) or None.
    """
    dev = 1.0 + 1.4826 * np.abs(np.asarray(ratio, float) - 1.0)  # the parts take the median of values above 0.2
    nodes = throughput_profile(radius, dev, min_fibers)
    return None if nodes is None else (nodes[0], nodes[1] - 1.0)


def profile_at(profile, radius):
    """Return the throughput profile at the distances ``radius``: 1 without a profile or without a distance.

    The profile is linear between its nodes and constant inside the first
    node. Beyond the last node it continues with the slope of the last two
    nodes, for at most the distance between them.
    """
    radius = np.asarray(radius, float)
    if profile is None:
        return np.ones(radius.shape)
    r, t = profile
    step = r[-1] - r[-2]
    slope = (t[-1] - t[-2]) / step if step > 0 else 0.0
    out = np.interp(radius, r, t) + slope * np.clip(radius - r[-1], 0.0, step)
    return np.where(np.isfinite(radius), out, 1.0)


def shape_values(wave, flux, err, sky, edges):
    """Return the light of one sky fiber over its sky in each part of the arm: an array like the parts.

    ``flux`` is the spectrum before the sky subtraction, ``sky`` the sky
    that the pipeline subtracts, and ``edges`` the wavelengths of the part
    limits. The value of a part is ``sum(flux) / sum(sky)`` over its valid
    pixels: 1 for a fiber whose sky has the throughput that the pipeline
    applied. A part is NaN with fewer than ``SHAPE_MIN_PIXELS`` valid
    pixels, or if the error of its value is above ``SHAPE_MAX_ERR``.
    """
    out = np.full(len(edges) - 1, np.nan)
    ok = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(sky) & np.isfinite(err)
    part = np.searchsorted(edges, wave, side="right") - 1
    part[wave == edges[-1]] = len(out) - 1  # the last limit belongs to the last part
    for j in range(len(out)):
        m = ok & (part == j)
        total = float(sky[m].sum()) if m.sum() >= SHAPE_MIN_PIXELS else 0.0
        if total > 0 and np.sqrt(float(np.sum(err[m] ** 2))) < SHAPE_MAX_ERR * total:
            out[j] = float(flux[m].sum()) / total
    return out


def throughput_shape(radius, values, edges):
    """Return the sky of a fiber over the sky model as a function of wavelength and field radius, or None.

    The throughput profile (:func:`throughput_profile`) is one number per
    fiber. At the edge of the 4MOST field the sky of a fiber also changes
    against the sky model inside an arm: with one number, the sky that
    stays in the sky fibers beyond 1.05 degrees after the subtraction goes
    from -4 to +4% of the sky along the blue arm and from +4 to -2% along
    the red arm, the same on four nights. The stars do not have all of
    this shape (in the blue and red arms about half of it against Gaia
    XP), so it belongs to the sky that a fiber gets, and the pipeline
    applies it to the subtracted sky only.
    ``radius`` and ``values`` are the distances and the values of
    :func:`shape_values` of the sky fibers of all exposures of a block
    (shape ``(fibers, parts)``). Each part of the arm gets a profile
    against the radius, with the nodes of :func:`throughput_profile`.
    Returns ``(centers, profiles)`` for the parts with a profile: the
    central wavelengths and one ``(radius, value)`` pair of node arrays per
    part. None with fewer than 2 such parts.
    """
    values = np.asarray(values, float).reshape(len(radius), -1)
    centers = 0.5 * (np.asarray(edges[:-1], float) + np.asarray(edges[1:], float))
    profiles = [throughput_profile(radius, values[:, j]) for j in range(values.shape[1])]
    keep = [j for j, profile in enumerate(profiles) if profile is not None]
    if len(keep) < 2:
        return None
    return np.round(centers[keep], 1), [profiles[j] for j in keep]  # 0.1 A: the value of the product header


def shape_at(shape, radius):
    """Return the throughput shape at the distances ``radius``: an array ``(fibers, parts)``.

    The value of a part is linear between the nodes of its profile and
    constant beyond them. A fiber without a distance gets 1, and so does
    every fiber without a shape (None).
    """
    radius = np.asarray(radius, float)
    if shape is None:
        return np.ones((len(radius), 1))
    table = np.array([np.interp(radius, r, t) for r, t in shape[1]]).T
    return np.where(np.isfinite(radius)[:, None], table, 1.0)


def shape_factor(wave, centers, table):
    """Return the sky of each pixel over the sky model with the throughput of its fiber: an array like ``wave``.

    ``table`` has the shape of each fiber at the wavelengths ``centers``
    (:func:`shape_at`). The factor is linear in wavelength between the
    centers and constant beyond the first and the last one.
    """
    centers, table = np.atleast_1d(np.asarray(centers, float)), np.asarray(table, float)
    g = np.ones(np.shape(wave))
    for k in range(len(g)):
        if len(centers) > 1 and np.isfinite(table[k]).all():
            g[k] = np.interp(np.where(np.isfinite(wave[k]), wave[k], centers[0]), centers, table[k])
    return g


def shape_qc(shape):
    """Return the header values of a shape: the number of parts, their centers and their values at the last node."""
    qc = dict(shape_parts=float(len(shape[0])))
    for j, (center, (_, values)) in enumerate(zip(*shape), 1):
        qc.update({f"shape_w{j}": float(center), f"shape_edge{j}": round(float(values[-1]), 4)})
    return qc


def block_shifts(corrs, is_sky, nsigma=4.0):
    """Return the sky-line shift and the line width of each fiber from all exposures of a calibration block.

    Both are properties of a fiber: the position of the fiber on the slit
    and its line-spread function. In one night of 4MOST the shift of a fiber
    changes by 0.005 to 0.03 pixel between the exposures, and the fibers
    differ by 0.02 to 0.07 pixel. One value per fiber for the block has less
    noise than one value per field, and a fiber with a bright star (no
    usable sky lines in its own exposure) gets the value from the other
    exposures.

    ``corrs`` is a list of (nfiber, 6) arrays (:func:`measure_sky_lines`).
    The shift of an exposure is relative to the sky model of its own sky
    fibers, so the function first removes the median shift of the fibers of
    each exposure. The value of a fiber is the inverse-variance mean over the
    exposures without the values more than ``nsigma`` errors from the median
    of the fiber. :func:`~specforge.fiber.sky.shrink` then uses the fibers
    ``is_sky`` (sky fibers in any exposure) for the intrinsic scatter.
    Returns ``(shift, width, tau_shift, tau_width)``.
    """
    c = np.array(corrs, float)
    out = []
    for j in (0, 4):
        v, e = c[:, :, j].copy(), c[:, :, j + 1]
        ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
        if j == 0:
            for i in range(len(v)):
                if ok[i].sum() >= 10:
                    v[i] -= np.median(v[i][ok[i]])
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            center = np.nanmedian(np.where(ok, v, np.nan), axis=0)
            ok &= np.abs(v - center[None, :]) < nsigma * np.where(ok, e, 1.0)
            mean, sw = inverse_variance_mean(v, e, ok)
            err = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
        val, _, _, tau = shrink(mean, err, is_sky)
        out.append((val, tau))
    (shift, tau_shift), (width, tau_width) = out
    return shift, width, tau_shift, tau_width


def inverse_variance_mean(values, errors, ok=None):
    """Return the inverse-variance mean over the first axis and the sum of the weights.

    A value enters if it and its error are finite, the error is above 0
    and ``ok`` (None: all) is True. The mean is NaN where no value enters.
    """
    values, errors = np.asarray(values, float), np.asarray(errors, float)
    use = np.isfinite(values) & np.isfinite(errors) & (errors > 0)
    if ok is not None:
        use &= ok
    w = np.where(use, 1.0 / np.where(use, errors, 1.0) ** 2, 0.0)
    sw = w.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(sw > 0, (w * np.nan_to_num(values)).sum(axis=0) / sw, np.nan), sw


def combine_fibers(corrs, is_sky, trend=None, spread=None):
    """Combine the sky-line throughputs of the exposures of one field and shrink them (empirical Bayes).

    ``corrs`` is a list of (nfiber, 2) arrays: the throughput of each fiber
    and its error (columns 2 and 3 of :func:`measure_sky_lines`, or an
    array of :func:`partner_corrections`). The inverse-variance mean over
    the exposures gives one throughput per fiber;
    :func:`~specforge.fiber.sky.shrink` then uses the sky fibers for the
    intrinsic scatter. ``trend`` is the throughput profile at the position
    of each fiber in the field and on the slit (:func:`profile_at`,
    :func:`slit_profile`). The throughput of a fiber is shrunk as its ratio
    to the profile: a fiber at the edge of the field is then not a failed
    measurement, and a fiber without a measurement gets the value of the
    profile. ``spread`` is the scatter of that ratio at the place of each
    fiber (:func:`scatter_profile`): the lower limit of its intrinsic
    scatter. A throughput of 0.2 or less becomes 1. Returns ``(scale,
    tau_scale)``.
    """
    c = np.array(corrs, float)
    mean, sw = inverse_variance_mean(c[:, :, 0], c[:, :, 1])
    with np.errstate(divide="ignore"):
        err = np.where(sw > 0, 1.0 / np.sqrt(sw), np.nan)
    if trend is not None:
        val, _, _, tau = shrink(mean / trend, err / trend, is_sky, tau_min=spread)
        val = val * trend
    else:
        val, _, _, tau = shrink(mean, err, is_sky)
    return np.where(val > 0.2, val, 1.0), tau


def _chi2(parts, eps, frac=0.0, sig_a=0.0):
    """Mean chi^2 of sky-fiber residuals ``(r, var, lines, continuum)`` with the model error ``(eps, frac, sig_a)``."""
    z2 = np.concatenate([p[0] ** 2 / (p[1] + (eps * p[2]) ** 2 + (frac * p[3]) ** 2 + sig_a**2) for p in parts])
    return float(np.mean(np.minimum(z2, 100.0)))


SKY_ERR_MIN_PIXELS = 300  # fewest pixels for one term of the sky model error
SKY_ERR_LEVELS = 1.5  # the bright and the faint continuum must differ by this factor for the term with the sky level


def sky_model_error(parts):
    """Return the sky model error ``(eps, frac, sig_a)`` and its 2-fold cross-validated chi^2.

    ``parts`` holds, per sky fiber, the residuals against the sky model fitted
    without that fiber, their variance, the sky-line flux and the sky
    continuum (the model without the lines). The model error has the variance
    ``(eps * lines)^2 + (frac * continuum)^2 + sig_a^2``:

    * ``sig_a`` (counts): an offset of a fiber that does not depend on the sky
      (the bias level of its rows, scattered light);
    * ``frac``: an error in proportion to the sky continuum (the sky
      throughput of the fiber, a gradient of the moonlight across the field).
      In bright time the continuum is far above the noise, and a constant
      term cannot describe this error along an arm whose sky level changes;
    * ``eps``: line-shape and wavelength differences between fibers, which
      grow with the line flux.

    Each parameter makes the median of ``z^2`` equal to that of a chi^2
    variable with one degree of freedom (0.455): ``sig_a`` on the third of the
    continuum pixels with the faintest sky and ``frac`` on the third with
    the brightest sky (in turns, until both agree), then ``eps`` on the line
    pixels. If the sky of the
    bright third is not ``SKY_ERR_LEVELS`` times that of the faint third, the
    two terms cannot be separated: ``sig_a`` then comes from all continuum
    pixels and ``frac`` is 0. A term with fewer than ``SKY_ERR_MIN_PIXELS``
    pixels is 0. The median is robust against a few bad fibers. The test: the
    parameters from the even sky fibers give the chi^2 of the odd ones, and
    the reverse.
    """
    def solve(r2, e2, extra):  # smallest a >= 0 with median(r2 / (e2 + a^2 extra)) <= 0.455
        if len(r2) < SKY_ERR_MIN_PIXELS or np.median(r2 / e2) <= 0.455 or not np.any(extra > 0):
            return 0.0
        lo, hi = 0.0, 1.0
        while np.median(r2 / (e2 + hi**2 * extra)) > 0.455:
            hi *= 2.0
            if hi > 1e6:
                return np.nan
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if np.median(r2 / (e2 + mid**2 * extra)) > 0.455 else (lo, mid)
        return hi

    def fit(ps):
        r2 = np.concatenate([p[0] ** 2 for p in ps])
        e2 = np.concatenate([p[1] for p in ps])
        sl = np.concatenate([p[2] for p in ps])
        sky = np.clip(np.concatenate([p[3] for p in ps]), 0, None)
        cont, line = sl < np.sqrt(e2), sl > 3 * np.sqrt(e2)
        sig_a = frac = 0.0
        if cont.sum() >= 3 * SKY_ERR_MIN_PIXELS:
            low, high = np.percentile(sky[cont], [33.3, 66.7])
            faint, bright = cont & (sky <= low), cont & (sky >= high)
            level = np.median(sky[bright])
            if level > 0 and level > SKY_ERR_LEVELS * np.median(sky[faint]):
                for _ in range(8):  # each term with the other one in place, until both agree
                    sig_a = solve(r2[faint], e2[faint] + (frac * sky[faint]) ** 2, np.ones(faint.sum()))
                    frac = solve(r2[bright], e2[bright] + sig_a**2, sky[bright] ** 2)
            else:
                sig_a = solve(r2[cont], e2[cont], np.ones(cont.sum()))
        else:
            sig_a = solve(r2[cont], e2[cont], np.ones(cont.sum()))
        eps = solve(r2[line], e2[line] + sig_a**2 + (frac * sky[line]) ** 2, sl[line] ** 2)
        return eps, frac, sig_a

    eps, frac, sig_a = fit(parts)
    if len(parts) < 4:
        return eps, frac, sig_a, np.nan
    a, b = parts[0::2], parts[1::2]
    chi2_cv = 0.5 * (_chi2(b, *fit(a)) + _chi2(a, *fit(b)))
    return eps, frac, sig_a, chi2_cv


EXPECTED_SMOOTH = 31  # pixels: running median that gives the expected flux of the object in a fiber
EXPECTED_NSIGMA = 4.0  # a pixel farther from the expected flux keeps its variance (a stellar line, a cosmic ray)


def expected_errors(flux, err, sky, dvar, smooth=EXPECTED_SMOOTH, nsigma=EXPECTED_NSIGMA):
    """Return the errors at the expected flux of each pixel, not at its measured flux.

    The variance of an extracted pixel comes from its fitted counts, so a
    pixel that is high by chance has a larger error. An inverse-variance mean
    of such pixels is too low, by about one count per pixel: 10% of the flux
    of a spectrum with a S/N of 1 per pixel. The expected flux of a pixel is
    the sky model ``sky`` plus the running median (``smooth`` pixels) of the
    flux above the sky. The function moves the variance to that flux with
    ``dvar``, the derivative of the variance to the flux
    (:func:`~specforge.fiber.extract.extract_fibers`). A pixel more than
    ``nsigma`` from its expected flux keeps its variance: the line of a
    bright star is not noise. The change of a variance is limited to a factor
    of 4. All arrays have the shape (nfiber, ny).
    """
    out = err.copy()
    for k in range(len(flux)):
        ok = np.isfinite(flux[k]) & np.isfinite(err[k]) & (err[k] > 0) & np.isfinite(sky[k]) & np.isfinite(dvar[k])
        if ok.sum() < 3 * smooth:
            continue
        above = (flux[k] - sky[k])[ok]
        dev = above - median_filter(above, smooth, mode="nearest")
        var = err[k][ok] ** 2
        new = np.where(np.abs(dev) < nsigma * err[k][ok], var - dvar[k][ok] * dev, var)
        out[k, ok] = np.sqrt(np.clip(new, 0.25 * var, 4.0 * var))
    return out


GRADIENT_NSIGMA = 4.0  # a gradient of the sky continuum is applied if it is this many errors from zero
GRADIENT_MIN_FIBERS = 20  # fewest sky fibers with coordinates for the gradient
GRADIENT_MAX = 0.5  # largest gradient that is applied (fraction of the continuum per degree)


def field_positions(ra, dec, reference):
    """Return the positions ``(x, y)`` of the fibers in degrees, relative to the mean of the fibers ``reference``."""
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    dec0 = float(np.nanmean(dec[reference]))
    ra0 = float(np.degrees(np.arctan2(np.nanmean(np.sin(np.radians(ra[reference]))),
                                      np.nanmean(np.cos(np.radians(ra[reference]))))))
    x = ((ra - ra0 + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec0))
    return x, dec - dec0


def continuum_gradient(delta, x, y, nsigma=4.0):
    """Fit a plane ``c + gx x + gy y`` to the continuum residuals ``delta`` of sky fibers at ``(x, y)``.

    The sky continuum of bright time (moonlight) changes across the field.
    ``delta`` is the residual of the continuum of each sky fiber against the
    sky model, as a fraction of the continuum. A fiber more than ``nsigma``
    robust deviations from the plane does not enter (a source in a sky
    fiber). Returns ``(g, g_err, used, predicted, held_out)``: the gradient
    ``(gx, gy)`` per degree, the error of its length (from the scatter of
    the fibers around the plane), the fibers of the fit, the plane at each
    fiber without its constant, and the same from a fit without that fiber
    (for a test of the plane on the fibers that it used).
    """
    delta, x, y = (np.asarray(a, float) for a in (delta, x, y))
    use = np.isfinite(delta) & np.isfinite(x) & np.isfinite(y)
    A = np.column_stack([np.ones(len(delta)), np.nan_to_num(x), np.nan_to_num(y)])
    coef = np.zeros(3)
    for _ in range(3):
        if use.sum() < 5:
            return np.zeros(2), np.inf, use, np.zeros(len(delta)), np.zeros(len(delta))
        coef = np.linalg.lstsq(A[use], delta[use], rcond=None)[0]
        resid = delta - A @ coef
        sigma = 1.4826 * np.median(np.abs(resid[use] - np.median(resid[use])))
        keep = np.isfinite(delta) & np.isfinite(x) & np.isfinite(y) & (np.abs(resid) < nsigma * max(sigma, 1e-6))
        if np.array_equal(keep, use):
            break
        use = keep
    inverse = np.linalg.inv(A[use].T @ A[use])
    resid = delta - A @ coef
    scatter2 = float(np.sum(resid[use] ** 2) / max(use.sum() - 3, 1))
    g = coef[1:]
    length = float(np.hypot(*g))
    if length > 0:
        unit = g / length
        g_err = float(np.sqrt(scatter2 * unit @ inverse[1:, 1:] @ unit))
    else:
        g_err = float(np.sqrt(scatter2 * 0.5 * (inverse[1, 1] + inverse[2, 2])))
    predicted = A[:, 1:] @ g
    # The value of the plane at a fiber from the fit without that fiber: (prediction - h * value) / (1 - h).
    leverage = np.einsum("ij,jk,ik->i", A, inverse, A)
    full = A @ coef
    held_out = np.where(use, (full - leverage * delta) / np.clip(1 - leverage, 1e-3, None), full) - coef[0]
    return g, g_err, use, predicted, np.where(np.isfinite(held_out), held_out, 0.0)


def scale_curve(segments, zero, tilt, pivot, nseg=CURVE_SEGMENTS):
    """Return the shape of the sky-line offsets along an arm that a straight line does not describe, or None.

    The wavelength scale of an arm comes from the comb, whose wavelengths
    come from the arc lamp in the calibration fibers. Against the sky lines
    it has a zero point and a tilt, which change from exposure to exposure,
    and a shape of 0.5 to 1.5 km/s that does not: an arch in the green arms
    of 4MOST, the same on every night. ``segments`` holds, for each
    exposure, ``(center, velocity, error)`` of the parts of the arm
    (:func:`~specforge.fiber.sky.sky_zero_point` with ``nseg`` segments),
    ``zero`` the sky zero point of each exposure at the wavelength ``pivot``
    (km/s; NaN: not used) and ``tilt`` its applied tilt (km/s per 1000 A).

    For each part, the value is the median over the exposures of "velocity
    minus zero point minus tilt", and its error comes from their robust
    scatter. A part with fewer than ``CURVE_MIN_EXPOSURES`` exposures gives
    no value. A weighted straight line through the values is removed: the
    zero point and the tilt of an exposure keep their meaning, and the curve
    changes neither the mean offset of the sky lines nor their slope.
    Returns ``(centers, values, errors, exposures)`` (Angstrom, km/s, km/s,
    the smallest number of exposures of a part), or None with fewer than
    ``CURVE_MIN_NODES`` parts. Apply it with a linear interpolation between
    the centers and a constant value beyond the first and the last one: the
    curve has no information there.
    """
    rows = []
    for seg, z, t in zip(segments, zero, tilt):
        if seg is None or len(seg) == 0 or not (np.isfinite(z) and np.isfinite(t)):
            continue
        a = np.asarray(seg, float).reshape(-1, 3)
        r = a[:, 1] - z - t * (a[:, 0] - pivot) / 1000.0
        keep = np.isfinite(r) & (np.abs(r) < CURVE_MAX_KMS)
        rows.append(np.column_stack([a[keep, 0], r[keep]]))
    if not rows:
        return None
    a = np.concatenate(rows)
    if len(a) < CURVE_MIN_NODES * CURVE_MIN_EXPOSURES:
        return None
    a = a[np.argsort(a[:, 0])]
    # The centers of one part agree between the exposures within a few Angstrom; two parts are one part width apart.
    width = (a[-1, 0] - a[0, 0]) / max(nseg - 1, 1)
    start = np.r_[0, np.nonzero(np.diff(a[:, 0]) > 0.3 * width)[0] + 1, len(a)]
    nodes = []
    for lo, hi in zip(start[:-1], start[1:]):
        if hi - lo < CURVE_MIN_EXPOSURES:
            continue
        v = a[lo:hi, 1]
        med = float(np.median(v))
        err = 1.4826 * float(np.median(np.abs(v - med))) / np.sqrt(hi - lo)
        nodes.append((float(np.median(a[lo:hi, 0])), med, max(err, CURVE_ERR_FLOOR), hi - lo))
    if len(nodes) < CURVE_MIN_NODES:
        return None
    w, v, e, n = np.array(nodes).T
    wt = 1.0 / e**2
    x0, v0 = np.sum(wt * w) / np.sum(wt), np.sum(wt * v) / np.sum(wt)
    slope = np.sum(wt * (w - x0) * (v - v0)) / np.sum(wt * (w - x0) ** 2)
    return w, v - v0 - slope * (w - x0), e, int(n.min())


def subtract_sky(ex: FiberExposure, shift, scale, sky_zero_sys_kms, width=None, curve_segments=0):
    """Apply the per-fiber shifts and throughputs, fit the sky again, and subtract it from every fiber.

    ``width`` is the line-width term of each fiber (A^2,
    :func:`~specforge.fiber.sky.fit_sky_lines`). The sky of fiber ``k`` is
    then ``S + width[k] * S''``: the sky model ``S`` has the mean line width
    of the sky fibers. The model comes from the sky fibers with this term
    removed, so sky fibers with wide and with narrow lines agree.

    The sky continuum of bright time changes across the field. A plane
    through the continuum residuals of the sky fibers
    (:func:`continuum_gradient`) gives the continuum of each fiber at its
    position, if the gradient is ``GRADIENT_NSIGMA`` errors from zero. The
    test of the sky fibers uses the plane fitted without the tested fiber.

    Returns ``(wave, flux, err, sysvar, sky, qc, zero, segments, fine)``. ``err`` is the
    error at the expected flux of each pixel (:func:`expected_errors`), and
    includes the variance of the sky model and the sky model error
    (:func:`sky_model_error`).
    ``sysvar`` is the part of ``err^2`` that the exposures of a field share: the
    sky model error and the error of the crosstalk correction. ``qc``
    has the number of sky fibers, the leave-one-out chi^2 of the sky fibers
    without and with the model error (cross-validated; nebular windows
    excluded), and the model error: ``sky_line_err`` (fraction of the line
    flux), ``sky_cont_err`` (fraction of the sky continuum) and
    ``sky_add_err`` (counts per pixel). ``zero`` is the
    zero point of the sky model against catalog sky lines, ``(km/s, error)``;
    the error of each wavelength segment includes ``sky_zero_sys_kms``.
    ``segments`` has the center, the velocity and the error of each segment
    (:func:`~specforge.fiber.sky.sky_zero_point`), for the tilt of the
    wavelength scale. ``fine`` has the same for ``curve_segments`` parts of
    the arm (:func:`scale_curve`; an empty list for 0). With fewer than 3 sky fibers (after the rejection of
    the sky model), the function subtracts no sky and returns no QC values.
    """
    wave = ex.wave + shift[:, None]
    flux, err = ex.flux / scale[:, None], ex.err / scale[:, None]
    sysvar = (np.zeros_like(flux) if ex.sysvar is None else ex.sysvar) / scale[:, None] ** 2
    sky = np.zeros_like(flux)
    sky_idx = ex.sky_fibers()
    if len(sky_idx) < 3:
        return wave, flux, err, sysvar, sky, {}, (np.nan, np.nan), [], []
    model = master_sky([wave[k] for k in sky_idx], [flux[k] for k in sky_idx], [err[k] for k in sky_idx])
    width = np.zeros(len(flux)) if width is None else np.nan_to_num(width)

    grad = np.zeros(len(flux))  # change of the sky continuum of each fiber across the field (fraction)

    def fiber_sky(sky_model, k, sel=slice(None), gradient=None):
        """The sky of fiber k: the model with the line width of the fiber and the continuum at its position."""
        s = sky_model(wave[k, sel])
        gradient = grad[k] if gradient is None else gradient
        if gradient != 0:
            s = s + gradient * (s - sky_lines_only(s))
        return s + width[k] * sky_model.second(wave[k, sel]) if width[k] != 0 else s

    def sky_level(sky_model):
        """The sky fibers at the mean line width and at the mean continuum of the field (first order)."""
        out = []
        for k in sky_idx:
            f = flux[k]
            if width[k] != 0:
                f = f - width[k] * sky_model.second(wave[k])
            if grad[k] != 0:
                m = sky_model(wave[k])
                f = f - grad[k] * (m - sky_lines_only(m))
            out.append(f)
        return out

    if np.any(width[sky_idx] != 0) and len(model.used) >= 3:
        # The sky fibers at the mean line width (first order), then the model again.
        model = master_sky([wave[k] for k in sky_idx], sky_level(model), [err[k] for k in sky_idx])
    used = sky_idx[model.used]
    n = len(used)
    if n < 3:
        return wave, flux, err, sysvar, sky, {}, (np.nan, np.nan), [], []
    # A gradient of the sky continuum across the field (moonlight): a plane through the continuum residuals of
    # the sky fibers. It is applied if it is significant; the fibers without coordinates keep the mean sky.
    gradient_qc, held_out = {}, np.zeros(n)
    if np.isfinite(np.asarray(ex.ra, float)[used]).sum() >= GRADIENT_MIN_FIBERS:
        x, y = field_positions(ex.ra, ex.dec, used)
        delta = np.full(n, np.nan)
        for i, k in enumerate(used):
            m = model(wave[k])
            lines = sky_lines_only(m)
            cont = m - lines
            ok = (np.isfinite(m) & np.isfinite(flux[k]) & np.isfinite(err[k]) & (err[k] > 0) & (cont > 0)
                  & (lines < 0.5 * cont) & ~nebular_mask(wave[k]))
            if ok.sum() > 300:
                w = 1.0 / err[k][ok] ** 2
                delta[i] = np.sum(w * (flux[k] - m)[ok] * cont[ok]) / np.sum(w * cont[ok] ** 2)
        slope, slope_err, _, _, plane_out = continuum_gradient(delta, x[used], y[used])
        length = float(np.hypot(*slope))
        applied = np.isfinite(slope_err) and slope_err > 0 and GRADIENT_NSIGMA * slope_err < length < GRADIENT_MAX
        gradient_qc = dict(sky_gradient=length, sky_gradient_applied=float(applied),
                           sky_gradient_err=float(slope_err) if np.isfinite(slope_err) else np.nan)
        if applied:
            grad = np.nan_to_num(slope[0] * x + slope[1] * y)
            held_out = plane_out
            model = master_sky([wave[k] for k in sky_idx], sky_level(model), [err[k] for k in sky_idx])
            if not np.array_equal(sky_idx[model.used], used):  # the rejection of the model changed: no held-out plane
                used = sky_idx[model.used]
                n = len(used)
                held_out = grad[used]
                if n < 3:
                    return wave, flux, err, sysvar, sky, {}, (np.nan, np.nan), [], []
    # Errors at the expected flux: they do not follow the noise of the pixel.
    expected = np.full_like(flux, np.nan)
    for k in range(len(flux)):
        ok = np.isfinite(wave[k])
        expected[k, ok] = fiber_sky(model, k, ok)
    err = expected_errors(flux, err, expected, ex.dvar / scale[:, None])
    # Variance of one sky fiber (median over the sky fibers), on the grid of the first sky fiber.
    g = wave[used[0]]
    var1 = np.nanmedian(np.array([np.interp(g, wave[k], err[k] ** 2) for k in used]), axis=0)
    # Residuals of each sky fiber against the sky model fitted without it (model variance var1 / (n - 1)).
    # Pixels near nebular lines are excluded: an H II region has its own spatial and velocity structure.
    parts = []
    for i, k in enumerate(used):
        S = fiber_sky(model.leave_one_out(i), k, gradient=held_out[i])
        e2 = err[k] ** 2 + np.interp(wave[k], g, var1) / (n - 1)
        ok = np.isfinite(S) & np.isfinite(flux[k]) & np.isfinite(e2) & ~nebular_mask(wave[k])
        lines = sky_lines_only(S)
        parts.append(((flux[k] - S)[ok], e2[ok], lines[ok], (S - lines)[ok]))
    eps, frac, sig_a, chi2_cv = sky_model_error(parts)
    qc = dict(n_sky=n, sky_chi2=_chi2(parts, 0.0), sky_chi2_cv=chi2_cv, sky_line_err=float(eps),
              sky_cont_err=float(frac), sky_add_err=float(sig_a), **gradient_qc)
    # Sky subtraction. The error includes the variance of the sky model (var1 / n) and its model error.
    for k in range(len(flux)):
        ok = np.isfinite(wave[k])
        sky[k, ok] = fiber_sky(model, k, ok)
        lines = sky_lines_only(sky[k])
        model_err2 = (eps * lines) ** 2 + (frac * np.clip(sky[k] - lines, 0, None)) ** 2 + sig_a**2
        sysvar[k] += model_err2
        err[k] = np.sqrt(err[k] ** 2 + np.interp(wave[k], g, var1) / n + model_err2)
    dv, dv_err, segments = sky_zero_point(model, g, var1 / n, ex.resolution, sys_kms=sky_zero_sys_kms)
    fine = sky_zero_point(model, g, var1 / n, ex.resolution, sys_kms=sky_zero_sys_kms,
                          nseg=curve_segments)[2] if curve_segments else []
    return wave, flux, err, sysvar, sky, qc, (dv, dv_err), segments, fine


def _drift_gp(mjd, dv, dv_err, tau, length_h, nsigma, mean_tau):
    """Return ``(posterior, used)`` of the Gaussian process of :func:`drift_model`.

    ``posterior(mask)`` gives the mean and the standard deviation at every
    time from the measurements in ``mask``. ``used`` marks the measurements
    that stay after the rejection.
    """
    t = np.asarray(mjd, float) * 24.0
    dv, dv_err = np.asarray(dv, float), np.asarray(dv_err, float)
    K = mean_tau**2 + tau**2 * np.exp(-0.5 * ((t[:, None] - t[None, :]) / length_h) ** 2)
    prior_var = mean_tau**2 + tau**2
    o = np.isfinite(dv) & np.isfinite(dv_err)

    def posterior(use):
        if not use.any():
            return np.zeros(len(t)), np.full(len(t), np.sqrt(prior_var))
        A = K[np.ix_(use, use)] + np.diag(dv_err[use] ** 2)
        mean = K[:, use] @ np.linalg.solve(A, dv[use])
        var = prior_var - np.einsum("ij,ji->i", K[:, use], np.linalg.solve(A, K[use, :]))
        return mean, np.sqrt(np.maximum(var, 0.0))

    while o.sum() > 2:
        z = np.zeros(len(t))
        for i in np.nonzero(o)[0]:
            m, sd = posterior(o & (np.arange(len(t)) != i))
            z[i] = abs(dv[i] - m[i]) / np.hypot(sd[i], dv_err[i])
        if z.max() <= nsigma:
            break
        o[np.argmax(z)] = False
    return posterior, o


def drift_model(mjd, dv, dv_err, tau=DRIFT_TAU_KMS, length_h=DRIFT_LENGTH_H, nsigma=4.0, mean_tau=0.0):
    """Gaussian-process estimate of the wavelength drift (km/s) at the times ``mjd``.

    The drift is a constant plus a part that changes with time. The constant
    has the prior scatter ``mean_tau`` around zero (zero: the arc zero
    point). The other part has the prior covariance
    ``tau^2 exp(-dt^2 / 2 L^2)``. With ``mean_tau = 0`` every estimate moves
    toward zero: a night with a mean drift of 2 km/s and errors of 0.3 km/s
    then gets drifts that are too small by 0.1 km/s on average and by up to
    0.5 km/s at its first exposure. A ``mean_tau`` above the largest drift
    removes this bias. The measurements ``dv`` (NaN: none) have the errors
    ``dv_err``. A measurement more than ``nsigma`` from the prediction of the
    other measurements is rejected (one at a time, the worst first). Returns
    the posterior mean and standard deviation at every time. An exposure
    without a measurement gets the drift of its neighbors in time.
    """
    posterior, used = _drift_gp(mjd, dv, dv_err, tau, length_h, nsigma, mean_tau)
    return posterior(used)


def comb_zero_points(mjd, sky_zeros, comb, offset_prior=None, pair=False):
    """Return the zero point of each exposure from the comb of the calibration fibers and the sky lines.

    The comb in the calibration fibers of a science exposure gives the drift
    of the spectrograph since the calibration: one value for each exposure,
    with a small error. Lamp light and sky light do not have the same zero
    point. The sky zero point minus the comb drift is an offset that changes
    slowly, so the model is ``zero point = comb drift + offset``. The offset
    is a Gaussian process over time around a constant (:func:`drift_model`
    with ``OFFSET_TAU_KMS`` and ``OFFSET_LENGTH_H``). The constant has the
    prior ``offset_prior`` (mean and scatter in km/s, measured for the
    spectrograph) or, without it, zero with the scatter ``OFFSET_PRIOR_KMS``.

    An exposure has up to two independent estimates of its zero point: its
    own sky zero point, and its comb drift plus the offset that the other
    exposures predict. The result is their inverse-variance mean. An exposure
    without sky lines (the blue arm) has the second estimate only; with no
    sky zero point in the block, the offset is its prior.

    An exposure without a comb drift (no comb in its calibration fibers)
    gets the drift of the other exposures at its time (:func:`drift_model`)
    with the error of that prediction; it gets no tilt along the slit
    (:func:`slit_tilt`). A block without any comb drift has the sky zero
    points alone: :func:`drift_model` of these, source ``SKY`` (``ARC``
    without sky zero points: the wavelengths of the calibration stay).

    ``sky_zeros`` and ``comb`` have the shape (n, 2): value and error in km/s
    (NaN: no value). Returns ``(applied, error, offset, source)``:
    ``offset`` is the estimate of the offset at each exposure and ``source``
    is ``COMB+SKY`` if a sky zero point entered, else ``COMB`` (or ``SKY``,
    ``ARC`` without a comb).

    With ``pair`` the result has a fifth array: the part of the error of each
    zero point that is independent between the exposures of the block. The
    offset changes slowly, and the exposures share it; the own sky zero
    point and the own comb drift are independent. The independent part is
    ``hypot(f * sky error, (1 - f) * comb error)``, with ``f`` the weight of
    the own sky zero point. The difference of two velocities of one star in
    one block has this error.
    """
    sky = np.asarray(sky_zeros, float).reshape(-1, 2)
    comb = np.asarray(comb, float).reshape(-1, 2).copy()
    n = len(sky)
    missing = ~(np.isfinite(comb).all(axis=1) & (comb[:, 1] > 0))
    if missing.all():
        usable = np.isfinite(sky).all(axis=1) & (sky[:, 1] > 0)
        applied, error = drift_model(mjd, np.where(usable, sky[:, 0], np.nan), np.where(usable, sky[:, 1], np.nan),
                                     mean_tau=DRIFT_MEAN_KMS)
        result = applied, error, np.full(n, np.nan), "SKY" if usable.any() else "ARC"
        return result + (error,) if pair else result
    if missing.any():
        m, sd = drift_model(mjd, np.where(missing, np.nan, comb[:, 0]), np.where(missing, np.nan, comb[:, 1]),
                            mean_tau=DRIFT_MEAN_KMS)
        comb[missing] = np.column_stack([m, sd])[missing]
    mean0, sd0 = (0.0, OFFSET_PRIOR_KMS) if offset_prior is None else offset_prior
    comb_err = np.maximum(comb[:, 1], COMB_ERR_MIN_KMS)
    has_sky = np.isfinite(sky).all(axis=1) & (sky[:, 1] > 0)
    y = np.where(has_sky, sky[:, 0] - comb[:, 0] - mean0, np.nan)
    y_err = np.where(has_sky, np.hypot(sky[:, 1], comb_err), np.nan)
    posterior, used = _drift_gp(mjd, y, y_err, OFFSET_TAU_KMS, OFFSET_LENGTH_H, 4.0, sd0)
    off, off_sd = posterior(used)
    applied, error = comb[:, 0] + mean0 + off, np.hypot(comb_err, off_sd)
    independent = comb_err.copy()  # without the own sky zero point: the comb drift; the offset is shared
    for i in np.nonzero(used)[0]:
        m, sd = posterior(used & (np.arange(n) != i))  # the offset from the other exposures
        w_comb, w_sky = 1.0 / (comb_err[i] ** 2 + sd[i] ** 2), 1.0 / sky[i, 1] ** 2
        applied[i] = (w_comb * (comb[i, 0] + mean0 + m[i]) + w_sky * sky[i, 0]) / (w_comb + w_sky)
        error[i] = 1.0 / np.sqrt(w_comb + w_sky)
        f = w_sky / (w_comb + w_sky)
        independent[i] = np.hypot(f * sky[i, 1], (1.0 - f) * comb_err[i])
    result = applied, error, mean0 + off, "COMB+SKY" if used.any() else "COMB"
    return result + (independent,) if pair else result


EXTRACT_WORKERS = "SPECFORGE_EXTRACT_WORKERS"  # environment variable: processes for the extraction of one arm
_WORKER = {}  # the calibration and the instrument of a worker process (set once per process)


def _extract_init(cal, instrument_name):
    _WORKER["cal"], _WORKER["inst"] = cal, get_instrument(instrument_name)


def _extract_task(task):
    frame, halo = task
    return extract_exposure(frame, _WORKER["cal"], _WORKER["inst"], halo=halo)


def extract_frames(frames, cal: FiberCalibration, instrument, halos=None, workers=None):
    """Extract several science frames of one setup (:func:`extract_exposure`); returns the list of exposures.

    The frames do not depend on each other, so they can run at the same
    time. ``workers`` is the number of processes; None takes the environment
    variable ``SPECFORGE_EXTRACT_WORKERS`` (default 1: one frame after the
    other in this process). The worker processes are new Python processes
    (not forks: the thread pools of the numerical libraries do not survive a
    fork), and each one gets the calibration once. The result does not
    depend on the number of workers. ``halos`` has the ``halo`` argument of
    each frame, or None.
    """
    inst = get_instrument(instrument)
    halos = [None] * len(frames) if halos is None else list(halos)
    if workers is None:
        workers = int(os.environ.get(EXTRACT_WORKERS, "1") or 1)
    if workers <= 1 or len(frames) < 2:
        return [extract_exposure(f, cal, inst, halo=h) for f, h in zip(frames, halos)]
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(min(workers, len(frames)), mp_context=multiprocessing.get_context("spawn"),
                             initializer=_extract_init, initargs=(cal, inst.name)) as pool:
        return list(pool.map(_extract_task, zip(frames, halos)))


def extract_with_halo(frames, cal: FiberCalibration, instrument):
    """Extract the science frames of one setup and measure the halo coefficient ``c1``.

    Returns ``(exs, c1, c1_err, c1_applied)``. The first extraction gives
    ``c1`` (:func:`fit_crosstalk`). A second extraction removes the halo of
    the first one before the scattered-light fit, and gives the final ``c1``.
    The halo light stays in the returned spectra. ``c1_applied`` is the
    coefficient of the far halo (:func:`applied_crosstalk`).

    Far from a star, the halo and the scattered light cannot be separated:
    each further extraction would move more of the smooth light into the halo.
    One halo-removal pass is the convention. The two steps have their own
    profiles. The image that the second extraction takes out has the profile
    of a first extraction (``halo_image_profile`` of the arm, to 12 pitches).
    The halo of the spectra of the second extraction reaches farther
    (``halo_profile``, to about 26 pitches): the scattered-light fit of the
    first extraction takes a part of the far halo for itself. With one
    profile of 12 pitches for both steps, the light that stayed in the sky
    fibers followed the light of the fibers at 6 to 20 pitches in all arms.
    ``scripts/measure_halo_regression.py`` measures both profiles with these
    steps.
    """
    inst = get_instrument(instrument)
    arm = inst.arm(inst.read_header(frames[0].path))
    exs = extract_frames(frames, cal, inst)
    c1, c1_err = fit_crosstalk(exs, cal, arm.halo_image_profile, arm.halo_rows, arm.halo_along)
    c1_applied, _ = applied_crosstalk(c1, c1_err, arm)
    exs = extract_frames(frames, cal, inst, halos=[(c1_applied, ex.flux * cal.response) for ex in exs])
    c1, c1_err = fit_crosstalk(exs, cal, arm.halo_profile, arm.halo_rows, arm.halo_along)
    return exs, c1, c1_err, applied_crosstalk(c1, c1_err, arm)[0]


def applied_crosstalk(c1, c1_err, arm):
    """Return the coefficient of the far halo and its variance from the fitted ``c1`` (:func:`fit_crosstalk`).

    The fitted value is applied as it is; a negative value means no far
    halo (0). A block without a fit (no exposure with enough sky fibers:
    ``c1_err`` is not finite) takes the coefficient of the near halo
    (``FiberArm.halo_near``) with an error of 100%.
    """
    if np.isfinite(c1_err):
        return max(c1, 0.0), c1_err**2
    return arm.halo_near, arm.halo_near**2


def reduce_exposures(frames, cal: FiberCalibration, instrument, partners=None, flux_scales=None, shifts=None):
    """Reduce the science exposures of one setup together (step 3 of the module docstring).

    ``partners`` is the result of :func:`partner_throughputs` for ``frames``
    (one dictionary per frame), or None: the sky throughputs of the fibers
    from other arms of the same exposures. ``flux_scales`` is the result of
    :func:`reference_throughputs`, or None: the flux scale of the fibers of
    each frame from the reference arm (step 8). ``shifts`` is the result of
    :func:`partner_shifts`, or None: the sky-line shift of each fiber from
    another arm as a velocity, which replaces the shift of this arm (step 3).

    1. Extraction and flat fielding of each exposure, and the halo
       coefficient ``c1`` from the sky fibers (:func:`extract_with_halo`: a
       second extraction without the halo in the scattered-light fit).
    2. The subtraction of the halo light from every fiber: ``halo_near``
       times the light of the fibers within 5 pitches and ``c1`` times the
       light of the other fibers, times ``leak``
       (:func:`~specforge.fiber.extract.neighbor_light`, ``parts``). The
       near halo has the same strength on all nights, and the fitted ``c1``
       of a night, which the far halo follows, differs from it by 1 to 15%
       (:func:`applied_crosstalk`). The variance gets the error of this
       correction: the relative error of the halo profile
       (``crosstalk_rel_err`` of the arm) and the error of ``c1``. The light
       of a saturated fiber row is unknown, and so is its halo. The
       saturation level gives a lower bound of this halo in the other
       fibers. A pixel where the bound is above its error gets no value.
       Elsewhere the bound enters the error.
    3. The comb drift of the calibration fibers and its tilt along the slit
       (:func:`measure_comb_drift`); the tilt is applied to the wavelengths
       (:func:`slit_tilt`). Then the sky-line shift, throughput and line
       width of each fiber in each exposure. The shift and the line width
       get one value per fiber for all exposures (:func:`block_shifts`), the
       throughput one value per fiber and field (:func:`combine_fibers`),
       with the values of the partner arms (:func:`partner_corrections`).
       With ``shifts``, the shift of a fiber is that of another arm, as a
       velocity (:func:`partner_shifts`).
    4. Sky subtraction of each exposure with these values.
    5. Zero point of each exposure, applied to the wavelengths: the comb
       drift plus the offset to the sky zero points (:func:`comb_zero_points`).
       An exposure without a comb gets the comb drift of the other exposures
       at its time; a block without a comb has the sky zero points alone.
    6. For an arm with ``sky_tilt``: the tilt of the wavelength scale along
       the arm (:func:`wavelength_tilts`), applied with the zero point as
       ``v(lambda) = zero point + tilt * (lambda - pivot)``. The pivot is the
       central wavelength of the arm, and the sky zero point of an exposure
       is referred to it. The correction is the same for all fibers, so the
       sky values per pixel do not change. The shape of the sky-line
       offsets beyond this line, one curve for all exposures of the block
       (:func:`scale_curve`), is a third term of ``v(lambda)``.
    7. The sky of a fiber as a function of wavelength
       (:func:`throughput_shape`): the light of the sky fibers of all
       exposures over their sky, in ``SHAPE_PARTS`` parts of the arm, against
       the distance from the field center. With ``g`` its value at a pixel
       (:func:`shape_factor`), the subtracted sky of a fiber is ``g`` times
       the sky model with the throughput of the fiber. The light of the
       target does not change. The sky QC values of the header are those
       before this step.
    8. The flux scale. The sky subtraction of a fiber uses the throughput
       ``s`` from the sky lines of this arm. With a reference arm
       (``flux_scales``), the spectrum, its error and its sky then change to
       the throughput ``r`` of that arm: all values times ``s / r``. The
       residual of the sky subtraction does not change relative to the
       error. The column ``flux_scale`` of the fiber table has ``r``.

    Returns a list of ``(spectrum, qc)``, one per frame.
    """
    inst = get_instrument(instrument)
    arm = inst.arm(inst.read_header(frames[0].path))
    exs, c1, c1_err, c1_applied = extract_with_halo(frames, cal, inst)
    c1_var = applied_crosstalk(c1, c1_err, arm)[1]
    for ex in exs:
        raw = ex.flux * cal.response
        # The simultaneous lamp can change between exposures of one setup.
        rel_err = inst.arm(ex.header).crosstalk_rel_err
        # The near halo has its fixed coefficient; the far halo has the coefficient of the block.
        close, far = (part * ex.leak for part in neighbor_light(raw, cal.traces, arm.halo_profile, arm.halo_rows,
                                                                 arm.halo_along, parts=True))
        light = arm.halo_near * close + c1_applied * far
        ex.flux = (raw - light) / cal.response
        ex.sysvar = (rel_err * light / cal.response) ** 2 + c1_var * (far / cal.response) ** 2
        ex.err = np.sqrt(ex.err**2 + ex.sysvar)
        if ex.sat_counts.any():
            close, far = neighbor_light(ex.sat_counts, cal.traces, arm.halo_profile, arm.halo_rows, arm.halo_along,
                                        parts=True)
            u = (arm.halo_near * close + c1_applied * far) * ex.leak / cal.response
            bad = u > ex.err
            ex.err = np.sqrt(ex.err**2 + u**2)  # the bound differs between the exposures: not in sysvar
            ex.flux[bad] = np.nan
            ex.err[bad] = np.nan
    # The comb in the calibration fibers: the drift since the calibration and its change along the slit. The tilt
    # is applied first: the sky-line shifts of the fibers then measure what the tilt does not explain.
    comb_fibers = [{} for _ in exs]
    comb_qc = comb_drift_errors([measure_comb_drift(ex, cal, f) for ex, f in zip(exs, comb_fibers)], comb_fibers)
    comb_slopes = common_comb_slope([measure_comb_slopes(ex, cal) for ex in exs]) if arm.sky_tilt else None
    for ex, q in zip(exs, comb_qc):
        tilt = slit_tilt(q, cal)
        if tilt is not None:
            ex.wave = ex.wave / (1 + tilt[:, None] / C_KMS)
            q["slit_tilt_applied"] = 1.0
    corrs = [measure_sky_lines(ex) for ex in exs]
    nf = cal.traces.nfiber
    disp = np.nanmedian(np.abs(np.diff(cal.wave, axis=1)))
    results = []
    # The shift and the line width of a fiber: one value for all exposures of the block. The throughput of a
    # fiber for the sky changes with its position in the field: one value per field.
    block_sky = np.zeros(nf, bool)
    for ex in exs:
        block_sky[ex.sky_fibers()] = True
    shift, width, tau_shift, tau_width = block_shifts(corrs, block_sky)
    if shifts is not None:  # an arm with few or no sky lines: the shifts of another arm, as velocities
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            center = np.nanmedian(cal.wave, axis=1)
        shift = np.where(np.isfinite(center), np.asarray(shifts, float) / C_KMS * center, 0.0)
    # The throughput against the distance from the field center: one profile for the block, from the sky fibers
    # of all exposures (the values of this arm and of its partner arms).
    radius = [field_radius(ex) for ex in exs]
    samples = []
    for i, ex in enumerate(exs):
        k = ex.sky_fibers()
        for values in [corrs[i]] + (list(partners[i].values()) if partners is not None else []):
            col = 2 if values.shape[1] == 6 else 0
            samples.append((radius[i][k], values[k, col], k))
    sample_r, sample_v = (np.concatenate([a[j] for a in samples]) for j in (0, 1))
    profile = throughput_profile(sample_r, sample_v)
    # The same along the slit, for the throughputs over the profile against the radius.
    sample_k = np.concatenate([a[2] for a in samples])
    along = slit_profile(sample_k, sample_v / profile_at(profile, sample_r))
    slit_trend = np.ones(nf) if along is None else np.interp(np.arange(nf, dtype=float), *along)
    # The fibers scatter about the profile more at the edge of the field than in its center.
    spread = None if profile is None else scatter_profile(
        sample_r, np.where(sample_v > 0.2, sample_v, np.nan) / (profile_at(profile, sample_r) * slit_trend[sample_k]))
    trends = {}
    for key in sorted({ex.field_key for ex in exs}):
        idx = [i for i, ex in enumerate(exs) if ex.field_key == key]
        is_sky = np.zeros(nf, bool)
        for i in idx:
            is_sky[exs[i].sky_fibers()] = True
        other = partner_corrections([partners[i] for i in idx]) if partners is not None else []
        trend = profile_at(profile, radius[idx[0]]) * slit_trend
        r0 = radius[idx[0]]
        tau_min = None if spread is None else np.where(np.isfinite(r0), profile_at(spread, r0), 0.0)
        scale, tau_scale = combine_fibers([corrs[i][:, 2:4] for i in idx] + other, is_sky, trend, tau_min)
        for i in idx:
            trends[i] = trend
            wave, flux, err, sysvar, sky, qc, zero, segments, fine = subtract_sky(
                exs[i], shift, scale, SKY_ZERO_SYS_KMS, width, CURVE_SEGMENTS if arm.sky_tilt else 0)
            qc.update(sky_shift_tau_px=tau_shift / disp, sky_scale_tau=tau_scale,
                      sky_width_tau_px2=tau_width / disp**2)
            if profile is not None:
                qc.update(scale_profile_nodes=float(len(profile[0])))
                for j, (pr, pt) in enumerate(zip(*profile), 1):
                    qc.update({f"scale_profile_r{j}": round(float(pr), 4), f"scale_profile_t{j}": round(float(pt), 4)})
            if spread is not None:
                for j, ps in enumerate(spread[1], 1):
                    qc.update({f"scale_profile_s{j}": round(float(ps), 4)})
            if along is not None:
                for j, (px, pt) in enumerate(zip(*along), 1):
                    qc.update({f"scale_slit_x{j}": round(float(px), 1), f"scale_slit_t{j}": round(float(pt), 4)})
            if arm.sky_throughput_from:
                qc.update(sky_scale_partners=float(len(partners[i])) if partners is not None else 0.0)
            if arm.sky_shift_from:
                qc.update(sky_shift_partner=float(shifts is not None))
            results.append((i, wave, flux, err, sysvar, sky, qc, zero, scale, segments, fine))
    results.sort(key=lambda r: r[0])
    # The throughput as a function of wavelength: the light of the sky fibers over their sky in parts of the arm,
    # against the distance from the field center, from all exposures of the block.
    edges = np.linspace(min(float(np.nanmin(r[1])) for r in results), max(float(np.nanmax(r[1])) for r in results),
                        SHAPE_PARTS + 1)
    rows = [(radius[i][k], shape_values(wave[k], flux[k], err[k], sky[k], edges))
            for i, wave, flux, err, _, sky, *_ in results for k in exs[i].sky_fibers()]
    sky_shape = throughput_shape([r for r, _ in rows], [v for _, v in rows], edges) if rows else None
    mjd = np.array([ex.frame.mjd for ex in exs])
    zeros = np.array([r[7] for r in results], float).reshape(-1, 2)
    comb = np.array([(q.get("simcal_drift_kms", np.nan), q.get("simcal_drift_err_kms", np.nan)) for q in comb_qc])
    # The tilt of the wavelength scale along the arm. The sky zero point of an exposure is the value of its line at
    # the weighted mean wavelength of its segments: refer it to the pivot, where the zero point is applied.
    pivot = arm.central_wavelength
    slopes = np.array([sky_slope(r[9]) for r in results], float).reshape(-1, 3)
    tilt, tilt_err, tilt_source, curve = np.zeros(len(exs)), np.full(len(exs), np.nan), "NONE", None
    if arm.sky_tilt:
        tilt, tilt_err, tilt_source = wavelength_tilts(mjd, slopes[:, :2], comb_slopes)
        if tilt_source != "NONE":
            ref = np.isfinite(slopes[:, 2])
            zeros[ref, 0] += tilt[ref] * (pivot - slopes[ref, 2]) / 1000.0
            curve = scale_curve([r[10] for r in results], np.where(ref, zeros[:, 0], np.nan), tilt, pivot)
    applied, applied_err, offset, drift_source, pair_err = comb_zero_points(mjd, zeros, comb, arm.comb_sky_offset,
                                                                             pair=True)
    out = []
    for (i, wave, flux, err, sysvar, sky, qc, zero, scale, _, _), a, ae, pe in zip(results, applied, applied_err,
                                                                                pair_err):
        ex = exs[i]
        if np.isfinite(zero[0]):
            qc.update(sky_zero_kms=zero[0], sky_zero_err_kms=zero[1])
        if arm.sky_tilt:
            # All values in km/s per 1000 A; the pivot in Angstrom.
            if np.isfinite(slopes[i, 0]):
                qc.update(sky_slope=float(slopes[i, 0]), sky_slope_err=float(slopes[i, 1]))
            if comb_slopes is not None and np.isfinite(comb_slopes[i]).all():
                qc.update(comb_slope=float(comb_slopes[i, 0]), comb_slope_err=float(comb_slopes[i, 1]))
            qc.update(tilt_source=tilt_source)
            if tilt_source != "NONE":
                qc.update(tilt_applied=float(tilt[i]), tilt_applied_err=float(tilt_err[i]), tilt_pivot=float(pivot))
            if curve is not None:  # the nodes of the curve: wavelength (A), value and error (km/s)
                qc.update(curve_nodes=float(len(curve[0])), curve_exposures=float(curve[3]))
                for j, (cw, cv, ce) in enumerate(zip(*curve[:3]), 1):
                    qc.update({f"curve_w{j}": round(float(cw), 1), f"curve_v{j}": round(float(cv), 4),
                               f"curve_e{j}": round(float(ce), 4)})
        qc.update(comb_qc[i])
        if np.isfinite(offset[i]):
            qc.update(lamp_sky_offset_kms=float(offset[i]))
        qc.update(drift_source=drift_source, drift_applied_kms=float(a), drift_applied_err_kms=float(ae))
        if np.isfinite(pe):  # the part that is independent between the exposures of the block
            qc.update(drift_pair_err_kms=float(pe))
        qc.update(crosstalk=c1, crosstalk_err=c1_err, halo_along=float(arm.halo_along), halo_row_terms=1.0,
                  halo_near=float(arm.halo_near), crosstalk_applied=c1_applied, noise_floor=float(arm.noise_floor),
                  saturated_rows=float((ex.sat_counts > 0).any(axis=0).sum()))
        if tilt_source != "NONE":  # zero point, tilt and curve: one correction for all fibers
            bend = np.interp(wave, curve[0], curve[1]) if curve is not None else 0.0
            wave = wave / (1 + (a + tilt[i] * (wave - pivot) / 1000.0 + bend) / C_KMS)
        else:
            wave = wave / (1 + a / C_KMS)  # the sky values per pixel do not change
        table = None
        if sky_shape is not None:  # the sky that the fiber gets; the light of its target does not change
            table = shape_at(sky_shape, radius[i])
            sky = sky * shape_factor(wave, sky_shape[0], table)
            qc.update(shape_qc(sky_shape))
        subtracted, syserr, reference = flux - sky, np.sqrt(sysvar), None
        if flux_scales is not None:
            reference = flux_scale(scale, flux_scales[i], trends[i])
            factor = (scale / reference)[:, None]
            subtracted, err, syserr, sky = subtracted * factor, err * factor, syserr * factor, sky * factor
            qc.update(flux_scale_fibers=float(np.sum(reference != scale)))
        out.append((_product(ex, cal, inst, arm, wave, subtracted, err, syserr, sky, scale, corrs[i], qc,
                             shift, width, reference, trends[i], table), qc))
    return out


# Quality flags of a fiber spectrum (column QUALITY of the fiber table; 0: valid).
QUALITY = dict(NO_SPECTRUM=1, FEW_PIXELS=2, NO_WAVELENGTH=4, OFF_TARGET=8, SATURATED=16, NOT_CONVERGED=32)
WARNINGS = QUALITY["NOT_CONVERGED"]  # flags of a valid spectrum that needs care
FATAL = sum(QUALITY.values()) - WARNINGS  # a spectrum with one of these flags is not valid
MIN_VALID_FRACTION = 0.8  # a spectrum with a smaller fraction of valid pixels gets FEW_PIXELS


def fiber_quality(ex: FiberExposure, wave, flux, err):
    """Return the quality flags of every fiber of an exposure (bits of ``QUALITY``).

    A spectrum is valid if it has none of the flags of ``FATAL``; 0 is a valid spectrum without a warning.

    * ``NO_SPECTRUM``: no pixel has a flux and an error.
    * ``FEW_PIXELS``: less than ``MIN_VALID_FRACTION`` of the pixels have them (masked rows, no flat field).
    * ``NO_WAVELENGTH``: the fiber has no wavelength solution.
    * ``OFF_TARGET``: the fiber has a target or sky position in the observation plan, but its positioner did
      not move or the fiber is not healthy (its type is UNUSED).
    * ``SATURATED``: a row of the fiber is saturated.
    * ``NOT_CONVERGED`` (a warning): the positioner moved but did not converge on its position. The spectrum
      is that of the target in most cases, with a lower flux.
    """
    ok = np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(wave)
    fraction = ok.mean(axis=1)
    q = np.zeros(len(ex.kind), int)
    q[fraction == 0] |= QUALITY["NO_SPECTRUM"]
    q[(fraction > 0) & (fraction < MIN_VALID_FRACTION)] |= QUALITY["FEW_PIXELS"]
    q[~np.isfinite(wave).any(axis=1)] |= QUALITY["NO_WAVELENGTH"]
    q[(ex.assigned != ex.kind) & (ex.kind == "UNUSED")] |= QUALITY["OFF_TARGET"]
    q[(ex.sat_counts > 0).any(axis=1)] |= QUALITY["SATURATED"]
    q[~np.asarray(ex.converged, bool) & (ex.kind != "UNUSED")] |= QUALITY["NOT_CONVERGED"]
    return q


def _product(ex: FiberExposure, cal, inst, arm, wave, flux, err, syserr, sky, scale, corr, qc,
             shift=None, width=None, reference=None, trend=None, shape=None) -> EchelleSpectrum:
    """The product of one exposure: spectra, QC values in the header, and the fiber table.

    ``corr`` holds the sky-line values that this exposure measured for each
    fiber; ``scale``, ``shift`` and ``width`` are the applied values.
    ``reference`` is the flux scale of the fibers if it is not ``scale``
    (:func:`flux_scale`): the spectra are on this throughput, and the table
    gets the column ``flux_scale``. ``trend`` is the throughput profile at
    each fiber (column ``sky_scale_profile``; None: 1). ``shape`` is the
    table of the sky shape of each fiber (:func:`shape_at`; column
    ``sky_scale_shape``), which ``sky`` has.
    """
    hdr = ex.header.copy()
    hdr["SFFRAME"] = ex.frame.name
    hdr["MJD-MID"] = ex.frame.mjd
    hdr["WAVEREF"] = ("vacuum", "wavelength reference of WAVE")
    hdr["GAIN"] = (arm.detector.gain, "e-/DU applied (measured; see instruments/)")
    hdr["RDNOISE"] = (arm.detector.read_noise, "read noise (e-)")
    hdr["BUNIT"] = ("electron", "FLUX, ERR, SKY: e-/pixel / fiber flat")
    for k, v in qc.items():  # all QC values as HIERARCH SF <NAME>
        if isinstance(v, str) or np.isfinite(v):
            hdr["HIERARCH SF " + k.upper()] = v
    v_center = barycentric_correction(inst, ex.header, ex.frame.mjd)
    hdr["BARYCORR"] = (v_center, "km/s (field center)")
    # Per fiber: the correction changes by up to about 0.1 km/s across the field.
    bary = np.full(len(ex.kind), v_center)
    has = np.isfinite(ex.ra) & np.isfinite(ex.dec)
    if has.any():
        bary[has] = barycentric_correction(inst, ex.header, ex.frame.mjd, coord=(ex.ra[has], ex.dec[has]))
    quality = fiber_quality(ex, wave, flux, err)
    assigned = ex.assigned
    for name in ("OBJECT", "SKY"):  # the fibers of the observation plan and those with a valid spectrum
        planned = assigned == name
        hdr[f"HIERARCH SF N_{name}"] = (int(planned.sum()), f"{name} fibers in the observation plan")
        hdr[f"HIERARCH SF VALID_{name}"] = (int((planned & (quality & FATAL == 0)).sum()), "of these, valid")
        hdr[f"HIERARCH SF CLEAN_{name}"] = (int((planned & (quality == 0)).sum()), "of these, with QUALITY 0")
    extra = {} if reference is None else dict(flux_scale=reference)
    if reference is not None:
        hdr["FLUXSCAL"] = (arm.flux_scale_from, "arm of the throughput in flux_scale")
    if shape is not None:
        extra["sky_scale_shape"] = shape
    return EchelleSpectrum(wave=wave, flux=flux, err=err, sky=sky,
                           blaze=cal.response * (scale if reference is None else reference)[:, None],
                           orders=cal.fps.copy(), header=hdr, flaterr=syserr,
                           order_table=dict(type=ex.kind, assigned=assigned, quality=quality, name=ex.names,
                                            ra=ex.ra, dec=ex.dec, barycorr=bary,
                                            sky_shift=corr[:, 0], sky_shift_err=corr[:, 1],
                                            sky_scale=corr[:, 2], sky_scale_err=corr[:, 3],
                                            sky_scale_applied=scale,
                                            sky_scale_profile=np.ones(len(scale)) if trend is None else trend,
                                            sky_width=corr[:, 4], sky_width_err=corr[:, 5],
                                            sky_shift_applied=np.zeros(len(scale)) if shift is None else shift,
                                            sky_width_applied=np.zeros(len(scale)) if width is None else width,
                                            **extra))


def _write_field_stacks(specs, arm_name, out_dir):
    """Write sums of exposures with the same field label and fiber assignment."""
    groups = {}
    for sp in specs:
        tab = sp.order_table
        key = (str(sp.header.get("OBJECT", "")),
               fiber_configuration(tab["type"], tab["name"], tab["ra"], tab["dec"]))
        groups.setdefault(key, []).append(sp)
    paths = []
    for name in sorted({key[0] for key in groups}):
        keys = sorted(key for key in groups if key[0] == name)
        for i, key in enumerate(keys, 1):
            if len(groups[key]) < 2:
                continue
            suffix = f"_config{i}" if len(keys) > 1 else ""
            path = Path(out_dir) / f"{arm_name}_{safe_name(name)}{suffix}_stack_fibers.fits"
            stack(groups[key]).write(path)
            paths.append(path)
    return paths


def reduce_night_fiber(raw_dir, out_dir, instrument=None, arms=None, verbose=True):
    """Reduce all science frames of one night of fiber data; returns the product paths.

    ``instrument`` is a name or an :class:`~specforge.instruments.Instrument`;
    None detects it from the headers (``INSTRUME``). ``arms`` selects arms, for example
    ``["LRA_GREEN"]``. An arm that uses the sky throughputs of partner arms
    (``FiberArm.sky_throughput_from``) is reduced after them and reads their
    products of the same exposures in ``out_dir``; without these products it
    uses its own sky lines only (header ``SF SKY_SCALE_PARTNERS`` 0). The
    same holds for the arm of the flux scale (``FiberArm.flux_scale_from``):
    without its product, an exposure keeps the throughput of its own arm.
    An arm that takes the sky-line shifts of its fibers from another arm
    (``FiberArm.sky_shift_from``) keeps its own shifts without the products
    of that arm (header ``SF SKY_SHIFT_PARTNER`` 0).
    Output: ``out_dir/calib/calib_<arm>.fits``,
    ``out_dir/<arm>_<frame>_fibers.fits`` (one per exposure), and
    ``out_dir/<arm>_<field>_stack_fibers.fits`` (the sum of the exposures of a
    field, :func:`~specforge.core.spectrum.stack`).
    """
    inst = get_instrument(instrument if instrument is not None else detect_instrument(raw_dir))
    out_dir = Path(out_dir)
    (out_dir / "calib").mkdir(parents=True, exist_ok=True)
    frames = scan(raw_dir, inst)
    arms = arms or sorted({f.arm for f in frames if f.kind == SCIENCE and f.arm != "unknown"})
    # An arm that reads the products of other arms (sky throughputs, flux scale) comes after them.
    arms = sorted(arms, key=lambda a: (reduction_rank(inst.arms, a), a))
    products = []
    drafts = {}
    for arm_name in arms:
        if verbose:
            print(f"[{Path(raw_dir).name}] {arm_name}")
        sci = [f for f in frames if f.arm == arm_name and f.kind == SCIENCE]
        status = inst.setup_status(arm_name)
        if status not in (None, "VALIDATED"):  # always shown: the products need the caveat of the validation report
            print(f"  [{arm_name}] setup status {status}: see the validation report of the instrument in docs/")
        try:
            if arm_name not in drafts:
                drafts[arm_name] = prepare_fiber_calibration(frames, inst, arm_name, verbose)
            extra = group_comb_points(frames, inst, arm_name, drafts, out_dir / "calib", verbose)
            cal = finish_fiber_calibration(drafts.pop(arm_name), extra, verbose)
        except (RuntimeError, ValueError) as e:  # missing calibrations, an unknown setup, a failed solution
            print(f"  [{arm_name}] skipped: {e}")  # always shown: the setup has no products
            drafts.pop(arm_name, None)
            continue
        for name in [n for n in drafts if n not in arms[arms.index(arm_name):]]:
            del drafts[name]  # a partner arm that this run does not reduce: its comb lines are in the calib directory
        cal.save(out_dir / "calib" / f"calib_{arm_name}.fits")
        if not sci:
            continue
        t = time.time()
        try:
            arm = inst.arms.get(arm_name)
            partners = (partner_throughputs(out_dir, arm, sci, cal.fps)
                        if getattr(arm, "sky_throughput_from", ()) else None)
            if partners is not None and verbose:
                n = sum(len(p) for p in partners)
                print(f"  [{arm_name}] sky throughputs of {n} partner products "
                      f"({', '.join(arm.sky_throughput_from)}; {len(sci)} exposures)")
            references = reference_throughputs(out_dir, arm, sci, cal.fps)
            if references is not None and verbose:
                print(f"  [{arm_name}] flux scale from {arm.flux_scale_from}: "
                      f"{sum(r is not None for r in references)} of {len(sci)} exposures")
            shifts = partner_shifts(out_dir, arm, sci, cal.fps) if getattr(arm, "sky_shift_from", None) else None
            if getattr(arm, "sky_shift_from", None) and verbose:
                print(f"  [{arm_name}] fiber shifts from {arm.sky_shift_from}: "
                      f"{'none (no product)' if shifts is None else f'{int(np.sum(shifts != 0))} fibers'}")
            reduced = reduce_exposures(sci, cal, inst, partners, references, shifts)
        except (RuntimeError, ValueError) as e:  # for example a calibration that does not fit the science frames
            print(f"  [{arm_name}] science frames skipped: {e}")  # always shown: the other setups continue
            continue
        specs = []
        for f, (spec, qc) in zip(sci, reduced):
            path = out_dir / f"{arm_name}_{f.name}_fibers.fits"
            spec.write(path)
            products.append(path)
            specs.append(spec)
            if verbose:
                q = ", ".join(f"{k} {v}" if isinstance(v, str) else f"{k} {v:+.3f}" if "kms" in k
                              else f"{k} {v:.2e}" if "crosstalk" in k or k == "halo_near" else f"{k} {v:.2f}"
                              for k, v in qc.items())
                print(f"    {f.name} ({spec.header.get('OBJECT', '')}): {q}")
        products.extend(_write_field_stacks(specs, arm_name, out_dir))
        if verbose:
            print(f"  [{arm_name}] {len(sci)} science frames ({time.time() - t:.1f}s)")
    return products
