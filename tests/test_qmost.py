"""Unit tests of the 4MOST (QMOST) support: synthetic data; no observational data needed.

They cover the steps that 4MOST added to the fiber chain: detectors with
several amplifiers, files with one image extension per arm, a dense slit with
wide slitlet gaps, and the wavelength calibration with a Fabry-Perot comb.
"""

import numpy as np
import pytest
from astropy.io import fits

from specforge.core.detector import MASK_BAD, MASK_SAT, preprocess
from specforge.core.obslog import scan
from specforge.fiber.comb import calibration_fiber_stage, comb_drift, comb_linelist, comb_wavelengths, propagate_comb
from specforge.fiber.pipeline import FATAL, QUALITY, FiberExposure, fiber_quality, match_slit_layout
from specforge.fiber.trace import refine_profiles, trace_fibers
from specforge.instruments import (ARC, BIAS, SCIENCE, SIMARC, SIMCOMB, TRACEFLAT, TWILIGHT, Amplifier, Detector,
                                   detect_instrument, get_instrument)
from specforge.instruments.qmost import N_SLIT, SLITLETS, split_path


def test_preprocess_with_four_amplifiers():
    """Each amplifier gets its bias and gain; the result is the mosaic of the data regions."""
    rng = np.random.default_rng(1)
    rows, cols = ((4, 24), (32, 52)), (((4, 34), (34, 38)), ((42, 72), (38, 42)))
    amps = tuple(Amplifier(r, c, o, gain, 2.0 + k) for k, (r, (c, o), gain) in enumerate(
        (r, co, g) for r, gs in zip(rows, ((1.0, 2.0), (0.5, 1.5))) for co, g in zip(cols, gs)))
    det = Detector(amplifiers=amps, gain=1.0, read_noise=2.0,
                   saturation=60000.0, overscan_smooth=1)
    raw = np.zeros((56, 76), np.float32)
    bias = {}
    for k, a in enumerate(amps):
        bias[k] = 900.0 + 37.0 * k
        raw[a.data_rows[0]:a.data_rows[1], a.data_cols[0]:a.data_cols[1]] = bias[k] + 100.0 * (k + 1)
        noise = rng.integers(-1, 2, (20, 4))
        raw[a.data_rows[0]:a.data_rows[1], a.overscan_cols[0]:a.overscan_cols[1]] = bias[k] + noise
    raw[10, 10] = 65000.0
    im = preprocess(raw, det)
    assert im.data.shape == (40, 60)
    for k, a in enumerate(amps):
        block = im.data[20 * (k // 2):20 * (k // 2) + 20, 30 * (k % 2):30 * (k % 2) + 30]
        assert np.median(block) == pytest.approx(100.0 * (k + 1) * a.gain, abs=1.0 * a.gain)
        var = im.var[20 * (k // 2) + 10, 30 * (k % 2) + 20]
        assert var == pytest.approx(100.0 * (k + 1) * a.gain + a.read_noise**2, abs=1.5 * a.gain)
    assert im.mask[6, 6] == MASK_SAT and (im.mask != 0).sum() == 1
    # Transposed and flipped: the image is [spectral, spatial] with the spectral axis reversed.
    from dataclasses import replace

    flipped = preprocess(raw, replace(det, transpose=True, flip=True))
    assert flipped.data.shape == (60, 40)
    assert np.array_equal(flipped.data, im.data.T[::-1])
    assert flipped.mask[60 - 1 - 6, 6] == MASK_SAT
    # A charge trap is masked in the processed image (after the transpose and the flip).
    trapped = preprocess(raw, replace(det, transpose=True, flip=True, traps=((12, 5, 9),)))
    assert np.all(trapped.mask[12, 5:9] & MASK_BAD) and not np.any(trapped.mask[12, :5] & MASK_BAD)
    assert np.array_equal(trapped.data, flipped.data)


def _qmost_file(path, dpr_type="OBJECT", spectrograph="CCDLRA", n=4):
    """Write a small file with the structure of a 4MOST raw frame; returns the path."""
    primary = fits.PrimaryHDU()
    h = primary.header
    h["INSTRUME"], h["OBJECT"], h["EXPTIME"] = "QMOST", "20261127T044432Z", 900.0
    h["MJD-OBS"], h["DATE-OBS"], h["RA"], h["DEC"] = 61371.21685, "2026-11-27T05:12:15.962", 78.29, -36.94
    h["HIERARCH ESO DPR TYPE"], h["HIERARCH ESO INS PATH"] = dpr_type, spectrograph
    h["HIERARCH ESO DET READ CURNAME"], h["HIERARCH ESO DET BINX"], h["HIERARCH ESO DET BINY"] = "Science Mode", 1, 1
    hdus = [primary]
    for name in ("RED_DATA", "GREEN_DATA", "BLUE_DATA"):
        image = fits.ImageHDU(np.full((8, 8), 1000, np.uint16), name=name)
        image.header["HIERARCH ESO DET CHIP ID"] = "S-" + name
        hdus.append(image)
    root = {"CCDHR": 1, "CCDLRA": 2, "CCDLRB": 3}[spectrograph]
    cols = dict(FIB_ID=np.arange(1, 2 * n + 1), OBJ_UID=np.arange(2 * n), OBJECT=[f"star{i}" for i in range(2 * n)],
                OBJ_RA=np.linspace(78, 79, 2 * n), OBJ_DEC=np.linspace(-37, -36, 2 * n),
                OBJ_BL=np.full(2 * n, 15.5), OBJ_GR=np.r_[14.0, 0.0, np.full(2 * n - 2, 15.0)],
                OBJ_RD=np.full(2 * n, 14.5), FIB_ST=np.r_[2, 2, 1, np.full(2 * n - 3, 2)],
                FIB_USE=np.r_[1, 1, 1, 3, np.full(2 * n - 4, 1)],
                FIB_ROOT=np.r_[np.full(n, root), np.full(n, root % 3 + 1)],
                SLIT_POS=np.r_[7 + np.arange(n), 7 + np.arange(n)])
    forms = dict(FIB_ID="I", OBJ_UID="K", OBJECT="26A", OBJ_RA="D", OBJ_DEC="D", OBJ_BL="E", OBJ_GR="E", OBJ_RD="E",
                 FIB_ST="B", FIB_USE="B", FIB_ROOT="B", SLIT_POS="I")
    hdus.append(fits.BinTableHDU.from_columns([fits.Column(k, forms[k], array=v) for k, v in cols.items()],
                                              name="FIBINFO"))
    success = np.ones(2 * n, np.uint8)
    success[[1, 3]] = 0
    moves = np.full(2 * n, 8, np.int16)
    moves[1], moves[3] = 0, 11  # fiber 2 did not move; fiber 4 moved but did not converge
    hdus.append(fits.BinTableHDU.from_columns([fits.Column("FIB_ID", "I", array=cols["FIB_ID"]),
                                               fits.Column("FIB_ITER", "I", array=moves),
                                               fits.Column("FIB_SUCCESS", "B", array=success)], name="METROLOGY"))
    fits.HDUList(hdus).writeto(path)
    return path


def test_qmost_file_gives_one_frame_per_arm(tmp_path):
    """The scan finds the instrument and three frames per file, with their arms, types and identifiers."""
    kinds = {"OBJECT": SCIENCE, "BIAS": BIAS, "FLAT,DAY": TRACEFLAT, "FLAT,SKY": TWILIGHT, "WAVE,DAY": ARC,
             "WAVE,DAY,SIMUARC": SIMARC, "WAVE,DAY,SIMUFPE": SIMCOMB}
    for i, dpr in enumerate(kinds):
        _qmost_file(tmp_path / f"QMOST.2026-11-27T05:12:{10 + i}.000.fits", dpr, "CCDHR" if i == 1 else "CCDLRA")
    (tmp_path / "QMOST.2026-11-27T05:12:59.000.fits.part").write_bytes(b"\0" * 2880)  # a running download
    assert detect_instrument(tmp_path) == "qmost"
    frames = scan(tmp_path, "qmost")
    assert len(frames) == 3 * len(kinds)
    assert [f.arm for f in frames[:6]] == ["LRA_RED", "LRA_GREEN", "LRA_BLUE", "HR_RED", "HR_GREEN", "HR_BLUE"]
    assert [f.kind for f in frames[::3]] == list(kinds.values())
    assert all(f.name == "20261127T051215" for f in frames)
    inst = get_instrument("4most")
    file, ext = split_path(frames[1].path)
    assert file.exists() and ext == "GREEN_DATA"
    raw, header = inst.read_raw(frames[1].path)
    assert raw.shape == (8, 8) and raw.dtype == np.float32 and header["EXTNAME"] == "GREEN_DATA"
    assert inst.arm(header).name == "LRA_GREEN" and inst.arm(header).detector.flip
    assert not inst.arms["LRA_RED"].detector.flip
    for arm in inst.arms.values():  # measured values: one gain and one read noise per amplifier
        amps = arm.detector.amplifiers
        assert len(amps) == 4 and all(1.0 < a.gain < 1.2 and 2.4 < a.read_noise < 3.8 for a in amps)
        assert [a.data_rows[0] for a in amps] == [32, 32, 3176, 3176]
        assert [a.data_cols[0] for a in amps] == [32, 3168] * 2
    with pytest.raises(ValueError, match="image extension"):
        inst.read_raw(file)
    header["HIERARCH ESO DET BINX"] = 2
    with pytest.raises(ValueError, match="not calibrated"):
        inst.arm(header)


def test_qmost_fiber_table(tmp_path):
    """The fiber table has the fibers of the frame's spectrograph, by slit position, with safe types."""
    inst = get_instrument("qmost")
    path = _qmost_file(tmp_path / "a.fits", "OBJECT", "CCDLRA")
    table = inst.fiber_table(f"{path}[GREEN_DATA]")
    assert len(table) == N_SLIT
    assert [table[p]["type"] for p in (1, 6, 819, 824)] == ["SIMCAL"] * 4
    assert table[7]["type"] == "OBJECT" and table[7]["name"] == "star0" and table[7]["mag"] == 14.0
    assert table[8]["type"] == "UNUSED"  # the positioner of the fiber did not move (METROLOGY)
    assert table[8]["assigned"] == "OBJECT" and table[7]["assigned"] == "OBJECT"
    assert table[7]["converged"]
    assert np.isnan(table[8]["mag"])  # a magnitude of 0 is no magnitude
    assert table[9]["type"] == "UNUSED"  # the fiber is not healthy (FIB_ST)
    assert table[10]["type"] == "SKY" and not table[10]["converged"]  # its positioner moved but did not converge
    assert table[11]["type"] == "UNUSED" and table[11]["name"] == ""  # not assigned in this spectrograph
    assert inst.fiber_table(f"{path}[RED_DATA]")[7]["mag"] == 14.5
    flat = _qmost_file(tmp_path / "b.fits", "FLAT,DAY", "CCDLRA")
    types = {r["type"] for r in inst.fiber_table(f"{flat}[GREEN_DATA]").values()}
    assert types == {"SIMCAL", "UNUSED"}  # a calibration frame has no targets
    fps, ssn = inst.slit_layout(flat)
    assert len(fps) == N_SLIT and ssn[5] == 0 and ssn[6] == 1 and ssn[6 + 29] == 2 and ssn[-7] == 28 and ssn[-6] == 29


def _slit_positions(rng, pitch=6.5, gap=26.0):
    """Positions of the 824 slots of the 4MOST slit, with irregular slitlet gaps."""
    x, out = 140.0, []
    for i in range(N_SLIT):
        if i and SLITLETS[i] != SLITLETS[i - 1]:
            x += gap + rng.uniform(-3.5, 3.5) - pitch
        out.append(x)
        x += pitch + rng.normal(0, 0.05)
    return np.array(out)


def test_slit_layout_with_wide_slitlet_gaps():
    """Slitlet gaps of four fiber pitches and missing fibers give the correct slots."""
    rng = np.random.default_rng(3)
    x = _slit_positions(rng)
    missing = [40, 41, 300, 822]
    keep = np.setdiff1d(np.arange(N_SLIT), missing)
    slots, cost = match_slit_layout(x[keep], SLITLETS)
    assert np.array_equal(slots, keep)
    assert cost < 0.5


def test_dense_slit_tracing_keeps_faint_and_curved_fibers():
    """At a pitch of 5 sigma, the tracing follows faint fibers between bright neighbors and curved traces."""
    rng = np.random.default_rng(5)
    ny, nf, pitch, sigma = 600, 40, 6.5, 1.25
    nx = int(40 + nf * pitch + 60)
    y = np.arange(ny)
    yh = 2.0 * y / (ny - 1) - 1.0
    base = 30.0 + pitch * np.arange(nf)
    amp = np.full(nf, 8000.0)
    amp[[7, 20, 33]] = 2500.0  # low-throughput fibers
    center = base[:, None] + 10.0 * yh[None, :] ** 2 + 5.0 * yh[None, :] * (np.arange(nf)[:, None] / nf)
    x = np.arange(nx)
    flat = np.zeros((ny, nx))
    for j in range(nf):
        flat += amp[j] * np.exp(-0.5 * ((x[None, :] - center[j][:, None]) / sigma) ** 2)
    flat = rng.poisson(flat + 20.0).astype(float) - 20.0
    ts = trace_fibers(flat, min_sep=3)
    assert ts.nfiber == nf
    ts = refine_profiles(flat, ts, max_halfwidth=3)
    rows = np.arange(40, ny - 40, 40)
    assert np.max(np.abs(ts.centers(rows) - center[:, rows])) < 0.1
    assert np.max(np.abs(ts.sigmas(rows) - sigma)) < 0.15


def _comb_data(rng, nf=24, ny=2400, sim=(0, 1, 2, 21, 22, 23), gap=4.0e6, noise=True, offset=None):
    """Synthetic comb and arc spectra of a slit with slitlet steps; returns spectra, truth and lists.

    ``offset`` adds a wavelength offset (Angstrom) to each fiber: a fiber that is not on the line of the slit.
    """
    y = np.arange(ny)
    u = y - 0.5 * (ny - 1)
    k = np.arange(nf)
    # Smile along the slit (6 pixels), a slitlet step of 1.5 pixels in the middle, and a different dispersion per
    # fiber.
    shift = 24.0 * ((k - 0.5 * (nf - 1)) / nf) ** 2 + np.where(k >= nf // 2, 1.5, 0.0)
    truth = np.array([6200.0 + 0.33 * (u - s) - 2.0e-6 * (u - s) ** 2 * (1 + 0.02 * i / nf)
                      for i, s in enumerate(shift)])
    if offset is not None:
        truth = truth + np.asarray(offset, float)[:, None]
    # Comb: wavenumber n / (2 d), with a slow change of the effective gap d (Angstrom).
    n = np.arange(int(2 * gap / truth.max()) - 2, int(2 * gap / truth.min()) + 3)
    lam = 2 * gap / n
    lam = lam * (1 + 2.0e-6 * (lam - 6200.0) / 400.0)
    comb_lines = np.sort(lam[(lam > truth.min() - 5) & (lam < truth.max() + 5)])
    arc_lines = np.sort(rng.choice(np.arange(truth.min() + 15, truth.max() - 15, 6.0), 70, replace=False)
                        + rng.uniform(-2, 2, 70))

    def spectrum(lines, amps, wave):
        pix = np.interp(lines, wave, y, left=np.nan, right=np.nan)
        f = np.full(ny, 30.0)
        for p, a in zip(pix, amps):
            if np.isfinite(p):
                lo, hi = max(int(p) - 8, 0), min(int(p) + 9, ny)
                f[lo:hi] += a * np.exp(-0.5 * ((y[lo:hi] - p) / 1.3) ** 2)
        return rng.normal(f, np.sqrt(f + 9.0)) if noise else f

    comb_amp = rng.uniform(4000, 8000, len(comb_lines))
    arc_amp = rng.uniform(1500, 20000, len(arc_lines))
    comb = np.array([spectrum(comb_lines, comb_amp, w) for w in truth])
    simcal = np.isin(k, sim)
    simarc = np.array([spectrum(arc_lines, arc_amp, w) if s else rng.normal(0, 3, ny) for w, s in zip(truth, simcal)])
    simcomb = np.array([spectrum(comb_lines, comb_amp, w) if s else rng.normal(0, 3, ny)
                        for w, s in zip(truth, simcal)])
    linelist = np.array(list(zip(arc_lines, arc_amp, ["test"] * len(arc_lines))),
                        dtype=[("wave", "f8"), ("intensity", "f8"), ("source", "U8")])
    return comb, simarc, simcomb, simcal, truth, comb_lines, linelist


def _stage_args(comb, simarc, simcomb, simcal, truth, linelist):
    """The arguments of ``comb_wavelengths``: the arc solution of the calibration fibers from a seed 2 pixels off."""
    y = np.arange(truth.shape[1])

    def var(f):
        return np.maximum(f, 0) + 9.0

    seed = np.array([np.interp(y + 2.0, y, t) for t in truth])  # the solution of another night
    stage = calibration_fiber_stage((simarc, var(simarc)), (simcomb, var(simcomb)), simcal, linelist, seed)
    assert abs(stage["boot"]["seed_shift_px"] + 2.0) < 0.3
    return (comb, var(comb)), stage, (5700.0, 6700.0)


def _linelist(waves):
    """A line list in the layout of ``load_linelist``."""
    return np.array([(w, 1.0, "COMB") for w in waves], dtype=[("wave", "f8"), ("intensity", "f8"), ("source", "U8")])


def test_comb_linelist_gives_the_comb_wavelengths():
    """Calibration fibers with known wavelengths give the wavelength of each comb line."""
    rng = np.random.default_rng(11)
    comb, simarc, simcomb, simcal, truth, comb_lines, _ = _comb_data(rng)
    lines, info = comb_linelist(simcomb[simcal], np.maximum(simcomb[simcal], 0) + 9, truth[simcal])
    inside = comb_lines[(comb_lines > truth[simcal].min() + 3) & (comb_lines < truth[simcal].max() - 3)]
    found = lines["wave"][np.argmin(np.abs(lines["wave"][:, None] - inside[None, :]), axis=0)]
    assert np.max(np.abs(found - inside)) / 0.33 < 0.02  # pixels
    assert info["rms_pix"] < 0.05 and abs(info["gap_mm"] - 0.4) < 0.01 and info["extrapolated_lines"] == 0


def test_comb_lines_beyond_the_arc_lines_take_wavelengths_from_another_arm():
    """Where an arm has no arc lines, the comb lines of an arm with arc lines there give the wavelengths."""
    rng = np.random.default_rng(16)
    _, _, simcomb, simcal, truth, comb_lines, _ = _comb_data(rng)
    var = np.maximum(simcomb[simcal], 0) + 9
    lo, hi = truth[simcal].min(), truth[simcal].max()
    cut = lo + 0.6 * (hi - lo)  # the arc lines of this arm end here
    spans = [(lo, cut)] * int(simcal.sum())
    alone, info_alone = comb_linelist(simcomb[simcal], var, truth[simcal], spans=spans)
    assert info_alone["extrapolated_lines"] > 20 and info_alone["fit_range_A"][1] < cut + 1
    # Another arm measured the same comb beyond the cut (wavenumber and the conversion to pixels).
    other = comb_lines[(comb_lines > cut - 20) & (comb_lines < hi + 30)]
    extra = (1.0 / other, other**2 / 0.33)
    both, info = comb_linelist(simcomb[simcal], var, truth[simcal], spans=spans, extra_points=extra)
    assert info["extrapolated_lines"] == 0 and info["n_points_other_arms"] == len(other)
    beyond = comb_lines[(comb_lines > cut + 5) & (comb_lines < hi - 3)]

    def error_px(lines):
        return np.max(np.abs(lines["wave"][np.argmin(np.abs(lines["wave"][:, None] - beyond[None, :]), axis=0)]
                             - beyond)) / 0.33

    assert error_px(both) < 0.02
    assert error_px(alone) > error_px(both)  # the continuation without arc lines is less accurate


def test_comb_wavelengths_of_all_fibers():
    """The arc lamp in the calibration fibers and the comb in all fibers give all wavelengths."""
    rng = np.random.default_rng(12)
    comb, simarc, simcomb, simcal, truth, _, linelist = _comb_data(rng)
    wave, qc, info = comb_wavelengths(*_stage_args(comb, simarc, simcomb, simcal, truth, linelist))
    assert len(qc) == len(truth)
    inner = slice(60, -60)
    assert np.max(np.abs(wave - truth)[:, inner]) / 0.33 < 0.05  # pixels, also across the slitlet step
    assert info["propagation"]["pass_difference_px_max"] < 0.01
    assert max(info["propagation"]["closure_px"].values()) < 0.3


def test_comb_numbering_error_is_detected():
    """A calibration fiber with a wavelength error of one comb spacing stops the calibration."""
    rng = np.random.default_rng(13)
    comb, _, simcomb, simcal, truth, comb_lines, _ = _comb_data(rng, noise=False)
    lines = _linelist(comb_lines)
    seeds = {int(k): truth[k].copy() for k in np.nonzero(simcal)[0]}
    sols, info = propagate_comb((comb, np.maximum(comb, 0) + 9.0), lines, seeds, 4)
    assert len(sols) == len(truth)
    spacing = np.median(np.diff(comb_lines))
    for k in seeds:
        if k > len(truth) / 2:
            seeds[k] = seeds[k] + spacing  # the far end is wrong by one comb line
    with pytest.raises(RuntimeError, match="comb fit failed in all calibration fibers at one end"):
        propagate_comb((comb, np.maximum(comb, 0) + 9.0), lines, seeds, 4)


def test_comb_pass_does_not_cross_a_gap_of_one_comb_spacing():
    """Dark fibers with a shift of one comb spacing across them stop the pass: the numbering cannot continue."""
    rng = np.random.default_rng(14)
    comb, _, _, simcal, truth, comb_lines, _ = _comb_data(rng, noise=False)
    lines = _linelist(comb_lines)
    seeds = {int(k): truth[k].copy() for k in np.nonzero(simcal)[0]}
    spacing = np.median(np.diff(comb_lines)) / 0.33  # pixels
    y = np.arange(truth.shape[1])
    moved = comb.copy()
    for k in range(8, len(truth)):  # all fibers above fiber 7 move by one comb spacing; fibers 8 to 10 are dark
        moved[k] = np.interp(y - spacing, y, comb[k])
    moved[8:11] = 0.0
    with pytest.raises(RuntimeError, match="comb (pass did not reach|fit failed in all calibration fibers)"):
        propagate_comb((moved, np.maximum(moved, 0) + 9.0), lines, seeds, 4)


def test_comb_crosses_slitlet_offsets_larger_than_one_comb_spacing(monkeypatch):
    """Tilted slitlets with offsets beyond the step limit (the high-resolution slit) get the correct wavelengths."""
    import specforge.fiber.comb as comb_module

    rng = np.random.default_rng(17)
    # Offsets along the dispersion in pixels (0.33 A per pixel). The comb spacing is 12.8 to 16.5 pixels and the
    # step limit 5.8 pixels. Three calibration fibers at each end; three slitlets of six fibers with a tilt of
    # 2.5 pixels per fiber and steps of +9 (above the limit), +20 (above one comb spacing), -18 and +8.5 pixels
    # at their ends.
    offset_px = np.r_[0.0, -1.0, -2.0, 7.0 - 2.5 * np.arange(6), 14.5 - 2.5 * np.arange(6), -16.0 + 2.5 * np.arange(6),
                      5.0, 6.0, 7.0]
    comb, simarc, simcomb, simcal, truth, _, linelist = _comb_data(rng, offset=-0.33 * offset_px)
    args = _stage_args(comb, simarc, simcomb, simcal, truth, linelist)
    wave, qc, info = comb_wavelengths(*args)
    prop = info["propagation"]
    assert len(qc) == len(truth) and prop["n_forward"] == prop["n_backward"] == len(truth)
    assert np.max(np.abs(wave - truth)[:, 60:-60]) / 0.33 < 0.05  # pixels: no fiber is wrong by a comb line
    assert prop["rejected"] == dict(no_fit=0, step=0, variation=0)
    assert prop["n_wide_offset"] >= 8 and 19.0 < prop["wide_offset_px_max"] < 21.0  # four steps in each pass
    assert prop["pass_difference_px_max"] < 0.01 and max(prop["closure_px"].values()) < 0.3
    # Without the offset of the comb lines, a pass cannot cross these steps: the limits of the step stay.
    monkeypatch.setattr(comb_module, "MATCH_FRACTION", 2.0)
    with pytest.raises(RuntimeError, match="comb pass did not reach the calibration fibers"):
        comb_wavelengths(*args)


def test_line_offset_is_unique_only_if_the_comb_spacing_changes():
    """The offset of a fiber from its comb lines: all lines match at one offset, a regular comb is ambiguous."""
    from specforge.fiber.comb import line_offset

    disp = np.full(150, 0.1)
    comb = 5000.0 + np.cumsum(np.linspace(3.0, 4.2, 180))  # the spacing changes by 40% along the arm
    lines = comb[15:165] - 3.3  # a fiber with an offset of 3.3 A: about one comb spacing
    off, fraction, second = line_offset(lines, disp, comb, 2.5 * 4.2, 0.25 * 3.0)
    assert abs(off - 3.3) < 0.002 and fraction == 1.0 and second < 0.2
    regular = 5000.0 + 3.5 * np.arange(180)  # the same spacing everywhere: every comb line fits
    _, fraction, second = line_offset(regular[15:165] - 3.3, disp, regular, 2.5 * 3.5, 0.25 * 3.5)
    assert fraction == 1.0 and second == 1.0


def test_comb_drift_measures_a_shift_of_the_comb():
    """A comb that moved by a known velocity since the calibration gives that velocity."""
    rng = np.random.default_rng(15)
    comb, _, _, _, truth, comb_lines, _ = _comb_data(rng)
    k, velocity = 5, -1.5  # km/s
    wave = truth[k] * (1 + velocity / 299792.458)  # the calibration gives each line this wavelength now
    flux = comb[k]
    v, err, n = comb_drift(flux, np.sqrt(np.maximum(flux, 0) + 9.0), wave, comb_lines)
    assert n > 100 and err < 0.2
    assert abs(v - velocity) < 4 * err + 0.05
    dark = comb_drift(rng.normal(0, 3, len(wave)), np.full(len(wave), 3.0), wave, comb_lines)
    assert dark[2] == 0 and np.isnan(dark[0])


def test_fiber_quality_flags():
    """Each fiber gets flags for missing pixels, a missing wavelength solution, a missed target and saturation."""
    n, ny = 6, 100
    wave = np.tile(np.linspace(5000.0, 6000.0, ny), (n, 1))
    flux, err = np.ones((n, ny)), np.ones((n, ny))
    flux[1] = np.nan  # no spectrum
    flux[2, :30] = np.nan  # 70% valid pixels
    wave[3] = np.nan  # no wavelength solution
    kind = np.array(["OBJECT", "OBJECT", "SKY", "OBJECT", "UNUSED", "OBJECT"])
    assigned = np.array(["OBJECT", "OBJECT", "SKY", "OBJECT", "OBJECT", "OBJECT"])
    sat = np.zeros((n, ny))
    sat[5, 10] = 5e4
    ex = FiberExposure(None, fits.Header(), wave, flux, err, kind, kind, wave[:, 0], wave[:, 0], 5000.0,
                       leak=np.ones((n, ny)), sat_counts=sat, assigned=assigned, dvar=np.zeros((n, ny)),
                       converged=np.ones(n, bool))
    q = fiber_quality(ex, wave, flux, err)
    assert q[0] == 0
    assert q[1] == QUALITY["NO_SPECTRUM"] and q[2] == QUALITY["FEW_PIXELS"]
    assert q[3] == QUALITY["NO_SPECTRUM"] | QUALITY["NO_WAVELENGTH"]
    assert q[4] == QUALITY["OFF_TARGET"] and q[5] == QUALITY["SATURATED"]
    # A positioner that did not converge: a warning on a valid spectrum, not on a fiber that is off target.
    ex.converged = np.array([False, True, True, True, False, True])
    q = fiber_quality(ex, wave, flux, err)
    assert q[0] == QUALITY["NOT_CONVERGED"] and q[0] & FATAL == 0
    assert q[4] == QUALITY["OFF_TARGET"] and q[5] & FATAL != 0


def _native_product(color, n=5, ny=400, masked=()):
    """A small native product of one arm of LRS-A, with flat spectra and one emission line."""
    from specforge.core.spectrum import EchelleSpectrum
    from specforge.instruments.qmost import ARMS

    lo, hi, _ = ARMS[f"LRA_{color}"]
    wave = np.tile(np.linspace(lo + 200.0, lo + 200.0 + 0.3 * (ny - 1), ny), (n, 1))
    flux = np.full((n, ny), 100.0) + 5000.0 * np.exp(-0.5 * ((np.arange(ny) - 200.0) / 1.5) ** 2)[None, :]
    for row, pix in masked:
        flux[row, pix] = np.nan
    header = fits.Header()
    header["INSTRUME"], header["EXTNAME"], header["HIERARCH ESO INS PATH"] = "QMOST", f"{color}_DATA", "CCDLRA"
    header["EXPTIME"], header["MJD-MID"], header["HIERARCH SF DRIFT_APPLIED_KMS"] = 900.0, 61371.2, -1.5
    table = dict(type=np.array(["SIMCAL", "OBJECT", "SKY", "UNUSED", "OBJECT"]),
                 name=np.array(["SIMCAL", "a", "", "", "b"]), ra=np.array([np.nan, 55.0906958, 10.0, np.nan, 20.0]),
                 dec=np.array([np.nan, -31.34241944, -5.0, np.nan, 5.0]),
                 barycorr=np.array([0.0, 30.0, 0.0, 0.0, 0.0]), quality=np.array([0, 0, 0, 8, 2]))
    return EchelleSpectrum(wave=wave, flux=flux, err=np.full((n, ny), 10.0), sky=np.full((n, ny), 40.0),
                           blaze=np.ones((n, ny)), orders=np.array([6, 7, 8, 9, 10]),
                           header=header, order_table=table)


def test_l1_container_has_the_layout_of_the_user_manual(tmp_path):
    """The L1 file has the 17 extensions of the User Manual, conserved counts, and bad pixels with ivar 0."""
    from specforge.ops.l1 import target_uid, wavelength_grid, write_l1

    assert target_uid(55.0906958, -31.34241944) == "03402177-3120327"  # the example of the User Manual
    products = {c: _native_product(c, masked=[(4, 50)] if c == "GREEN" else ()) for c in ("BLUE", "GREEN")}
    path = write_l1(products, tmp_path / "LRA_test_L1.fits")
    inst = get_instrument("qmost")
    with fits.open(path) as h:
        names = [hdu.name for hdu in h]
        assert names == (["PRIMARY"] + [f"{k}_{c}" for c in ("BLUE", "GREEN", "RED") for k in ("SPECTRA", "IVAR")]
                         + [f"{k}_{c}_NOSS" for c in ("BLUE", "GREEN", "RED") for k in ("SPECTRA", "IVAR")]
                         + ["SENSFUNC_BLUE", "SENSFUNC_GREEN", "SENSFUNC_RED", "FIBINFO"])
        gain = inst.arms["LRA_GREEN"].detector.gain
        flux, ivar = h["SPECTRA_GREEN"].data, h["IVAR_GREEN"].data
        grid = h["SPECTRA_GREEN"].header["CRVAL1"] + h["SPECTRA_GREEN"].header["CDELT1"] * np.arange(flux.shape[1])
        assert np.allclose(grid, wavelength_grid(inst.arms["LRA_GREEN"]))
        native = products["GREEN"]
        inside = (grid > native.wave[0, 5]) & (grid < native.wave[0, -6])
        # The counts are conserved (row 0: no velocity shift, no masked pixel).
        assert np.sum(flux[0, inside]) * gain == pytest.approx(np.sum(native.flux[0, 5:-5]), rel=0.01)
        assert np.median((flux * np.sqrt(ivar))[0, inside]) == pytest.approx(10.0 * np.sqrt(0.32 / 0.3), rel=0.25)
        assert np.all(ivar[:, ~((grid >= native.wave[0, 0]) & (grid <= native.wave[0, -1] * 1.0002))] == 0)
        # The barycentric correction of row 1 moves its line by 30 km/s.
        peak0, peak1 = grid[np.argmax(flux[0])], grid[np.argmax(flux[1])]
        assert peak1 - peak0 == pytest.approx(native.wave[0, 200] * 30.0 / 299792.458, abs=0.33)
        # The masked native pixel of row 4 gives output pixels without a value.
        near = np.abs(grid - native.wave[4, 50]) < 0.3
        assert np.all(ivar[4, near] == 0) and np.all(flux[4, near] == 0) and (ivar[4, inside] > 0).mean() > 0.98
        nosky = h["SPECTRA_GREEN_NOSS"].data[0, inside]
        assert np.allclose(nosky, flux[0, inside] + 40.0 * 0.32 / 0.3 / gain, rtol=0.02)
        assert not np.any(h["IVAR_RED"].data)  # no red product
        assert np.isnan(h["SENSFUNC_BLUE"].data).all()  # no flux calibration
        t = h["FIBINFO"].data
        assert list(t["SLIT_POS"]) == [6, 7, 8, 9, 10] and list(t["NSPEC"]) == [1, 2, 3, 4, 5]
        assert [u.strip() for u in t["FIBRE_USE"]] == ["C", "O", "S", "I", "O"]
        assert t["TARGET_UID"][1] == "03402177-3120327"
        assert t["QUALITY"][4].tolist() == [2, 2, -1] and t["HELIO_COR"][1] == 30.0
        center = inst.arms["LRA_GREEN"].central_wavelength
        assert t["WAVE_COR"][0, 1] == pytest.approx(1.5 / 299792.458 * center, rel=1e-3)
        assert h[0].header["FLUXCAL"] == "NONE" and h["SPECTRA_BLUE"].header["BUNIT"] == "adu"


def test_l1_container_takes_the_sensitivity_function_and_the_calibration_values(tmp_path):
    """SENSFUNC converts the count rate to a flux density; RMS_ARC and RESOLUTION come from the calibration."""
    from specforge.ops.l1 import sensitivity_function, wavelength_grid, write_l1

    inst = get_instrument("qmost")
    arm = inst.arms["LRA_GREEN"]
    grid = wavelength_grid(arm)
    step, gain = grid[1] - grid[0], arm.detector.gain
    samples = np.arange(3800.0, 9400.0 + 1e-6, 40.0)
    log_s = np.full((3, len(samples)), np.nan)
    inside = (samples > 5400) & (samples < 7000)
    rate = 2.0e15 * (1 + 0.2 * (samples[inside] - 6200.0) / 800.0)  # e- s-1 A-1 per (erg s-1 cm-2 A-1)
    log_s[1, inside] = np.log(rate)
    sensitivity = dict(wavelength=samples, arms=np.array(["BLUE", "GREEN", "RED"]), log_sensitivity=log_s, stars=42)
    sens = sensitivity_function(grid, sensitivity, "GREEN", gain)
    j = int(np.argmin(np.abs(grid - 6200.0)))
    # A star of 1e-14 erg s-1 cm-2 A-1 gives 2e15 * 1e-14 = 20 e- per second and Angstrom: its count rate per pixel in
    # DU times the sensitivity function is its flux density, 1e-14 erg s-1 cm-2 Angstrom-1.
    count_rate = 20.0 * step / gain
    assert count_rate * sens[j] == pytest.approx(1.0e-14, rel=0.01)
    assert np.isnan(sens[grid < samples[inside][0]]).all() and np.isnan(sens[grid > samples[inside][-1]]).all()
    assert np.isnan(sensitivity_function(grid, sensitivity, "BLUE", gain)).all()
    assert np.isnan(sensitivity_function(grid, None, "GREEN", gain)).all()
    # The container: the same function in every row, and the header says where it comes from.
    np.savez(tmp_path / "sensitivity_LRA_test.npz", **sensitivity)
    calib = tmp_path / "calib"
    calib.mkdir()
    product = _native_product("GREEN")
    ny = product.wave.shape[1]
    fibers = fits.BinTableHDU.from_columns(
        [fits.Column("FPS", "J", array=np.asarray(product.orders)),
         fits.Column("ARC_RMS_PIX", "D", array=np.full(len(product.orders), 0.02)),
         fits.Column("LSF_FWHM_PIX", "D", array=np.r_[np.full(len(product.orders) - 1, 2.6), np.nan])], name="FIBERS")
    wave = np.tile(6000.0 + 0.33 * np.arange(ny), (len(product.orders), 1))
    fits.HDUList([fits.PrimaryHDU(), fibers, fits.ImageHDU(wave, name="WAVE")]).writeto(calib / "calib_LRA_GREEN.fits")
    path = write_l1({"GREEN": product}, tmp_path / "LRA_test_L1.fits",
                    sensitivity=tmp_path / "sensitivity_LRA_test.npz", calib_dir=calib)
    with fits.open(path) as h:
        assert h[0].header["FLUXCAL"] == "GAIAXP" and h[0].header["FLUXNSTR"] == 42
        data = h["SENSFUNC_GREEN"].data
        assert data.shape[0] == len(product.orders) and np.allclose(data[0], data[-1], equal_nan=True)
        assert data[2, j] == pytest.approx(sens[j]) and np.isnan(h["SENSFUNC_RED"].data).all()
        rms = h["FIBINFO"].data["RMS_ARC"]
        assert np.allclose(rms[:, 1], 0.02 * 0.33, rtol=1e-3) and np.isnan(rms[:, 0]).all()
        fwhm = h["FIBINFO"].data["RESOLUTION"]  # the FWHM of the line spread function in Angstrom
        assert np.allclose(fwhm[:-1, 1], 2.6 * 0.33, rtol=1e-3) and np.isnan(fwhm[-1, 1]) and np.isnan(fwhm[:, 2]).all()
        assert "FLUXFRAM" not in h[0].header
    # An exposure without stars takes the sensitivity of the exposure of its spectrograph nearest in time.
    from specforge.ops.l1 import nearest_sensitivity

    sdir = tmp_path / "sens"
    sdir.mkdir()
    for name in ("LRA_20261127T010000", "LRA_20261127T050000", "LRB_20261127T030500"):
        np.savez(sdir / f"sensitivity_{name}.npz", **sensitivity)
    assert nearest_sensitivity(sdir, "LRA", "20261127T050000") == (sdir / "sensitivity_LRA_20261127T050000.npz",
                                                                  "20261127T050000")
    assert nearest_sensitivity(sdir, "LRA", "20261127T030000")[1] == "20261127T010000"  # 2 h against 2 h: the first
    assert nearest_sensitivity(sdir, "LRA", "20261127T031000")[1] == "20261127T050000"
    assert nearest_sensitivity(sdir, "HR", "20261127T030000") == (None, None)
    assert nearest_sensitivity(None, "LRA", "20261127T030000") == (None, None)
    path = write_l1({"GREEN": product}, tmp_path / "LRA_other_L1.fits",
                    sensitivity=sdir / "sensitivity_LRA_20261127T010000.npz", calib_dir=calib,
                    sensitivity_frame="20261127T010000")
    with fits.open(path) as h:
        assert h[0].header["FLUXCAL"] == "GAIAXP" and h[0].header["FLUXFRAM"] == "20261127T010000"
        assert "another exposure" in h[0].header.comments["FLUXCAL"]


def test_comb_line_offsets_give_the_drift_and_the_stretch():
    """The offsets of the comb lines give the drift (as comb_drift) and a stretch along the dispersion."""
    from specforge.fiber.comb import comb_line_offsets, comb_slope

    rng = np.random.default_rng(15)
    comb, _, _, _, truth, comb_lines, _ = _comb_data(rng)
    k = 5
    flux, err = comb[k], np.sqrt(np.maximum(comb[k], 0) + 9.0)
    center = np.mean(truth[k])
    stretch = 4.0  # km/s per 1000 A
    wave = truth[k] * (1 + (-1.5 + stretch * (truth[k] - center) / 1000.0) / 299792.458)
    lam, v = comb_line_offsets(flux, err, wave, comb_lines)
    assert len(lam) > 100 and np.all(np.diff(lam) > 0)
    drift = comb_drift(flux, err, wave, comb_lines)
    assert drift[2] == len(v) and drift[0] == float(np.median(v))
    slope, slope_err = comb_slope(lam, v)
    assert slope == pytest.approx(stretch, abs=4 * slope_err + 0.1)
    assert len(comb_line_offsets(rng.normal(0, 3, len(wave)), np.full(len(wave), 3.0), wave, comb_lines)[0]) == 0


def test_arc_seed_is_required():
    """Every arm has its arc seed; a missing seed or a seed for another number of rows stops the arm."""
    from types import SimpleNamespace

    inst = get_instrument("qmost")
    simcal = np.r_[1:7, 819:825]  # the slit positions of the calibration fibers
    for arm in inst.arms.values():
        seed = inst.arc_seed(arm, simcal, 6144)
        assert seed.shape == (12, 6144) and np.isfinite(seed).all(axis=1).sum() >= 10
    with pytest.raises(RuntimeError, match="rows"):
        inst.arc_seed(inst.arms["LRA_GREEN"], simcal, 4096)
    with pytest.raises(RuntimeError, match="no arc seed"):
        inst.arc_seed(SimpleNamespace(name="NONE"), simcal, 6144)


def test_tilt_correction_is_set_for_the_arms_with_sky_lines():
    """The green and red arms of LRS correct the tilt and the curve of the wavelength scale; the others do not."""
    arms = get_instrument("qmost").arms
    lrs = {"LRA_GREEN", "LRA_RED", "LRB_GREEN", "LRB_RED"}
    assert {name for name, arm in arms.items() if arm.sky_tilt} == lrs


def test_flux_scale_of_all_arms_is_the_throughput_of_the_red_arm():
    """Green and blue take their flux scale from the red arm of their spectrograph; the red arm has its own."""
    arms = get_instrument("qmost").arms
    for spec in ("LRA", "LRB", "HR"):
        assert arms[f"{spec}_RED"].flux_scale_from is None
        assert arms[f"{spec}_GREEN"].flux_scale_from == arms[f"{spec}_BLUE"].flux_scale_from == f"{spec}_RED"


def test_line_spread_function_from_comb_lines_with_the_width_of_the_etalon():
    """Comb lines are Voigt profiles; the arc lines of the calibration fibers give the part of the etalon."""
    from scipy.special import voigt_profile

    from specforge.core.wavecal import find_lines
    from specforge.fiber.comb import etalon_fwhm, line_fwhm, lsf_fwhm

    x = np.arange(4000, dtype=float)
    centers = np.arange(40.0, 3960.0, 37.3)

    def spectrum(fwhm_gauss, fwhm_lorentz):
        sigma, gamma = fwhm_gauss / 2.3548, 0.5 * fwhm_lorentz
        f = sum(voigt_profile(x - c, sigma, gamma) for c in centers)
        return 2.0e5 * f + 50.0

    def measured(fwhm_gauss, fwhm_lorentz):
        f = spectrum(fwhm_gauss, fwhm_lorentz)
        return line_fwhm(find_lines(f, np.maximum(f, 1.0)))

    lorentz = 3.4  # the etalon lines of a high-resolution arm: wider than the line spread function
    arc = measured(2.6, 0.0)  # a calibration fiber: the arc lamp and the comb
    comb = measured(2.6, lorentz)
    assert arc == pytest.approx(2.6, rel=0.01) and comb > 4.3
    etalon = float(etalon_fwhm(comb, arc))
    assert etalon == pytest.approx(lorentz, rel=0.15)
    assert float(lsf_fwhm(comb, etalon)) == pytest.approx(2.6, rel=1e-6)  # the calibration fiber itself
    # Other fibers of the slit with other line spread functions: the comb lines give them within 5% (a Gaussian
    # fit does not see the wings of the etalon lines, so the differences between the fibers come out too small).
    for truth in (2.3, 2.9, 3.3):
        assert float(lsf_fwhm(measured(truth, lorentz), etalon)) == pytest.approx(truth, rel=0.05)
    assert float(lsf_fwhm(measured(2.3, lorentz), etalon)) < 2.6 < float(lsf_fwhm(measured(2.9, lorentz), etalon))
    assert float(etalon_fwhm(2.5, 2.6)) == 0.0 and np.isnan(lsf_fwhm(1.0, 3.4))
    few = find_lines(spectrum(2.6, 0.0)[:400], np.full(400, 100.0))
    assert np.isnan(line_fwhm(few))  # fewer than 15 bright lines: no width


def test_compare_reads_l1_containers_in_the_layout_of_the_user_manual(tmp_path):
    """The comparison of the native products with their own L1 container: the same spectra, no disagreement."""
    from specforge.ops.compare import READERS, compare, read_l1
    from specforge.ops.l1 import write_l1

    rng = np.random.default_rng(3)
    native, l1 = tmp_path / "native", tmp_path / "l1"
    native.mkdir()
    products = {}
    for color in ("BLUE", "GREEN", "RED"):
        sp = _native_product(color, ny=1200)
        lines = rng.uniform(100, 1100, 40)
        absorption = 1 - sum(0.5 * np.exp(-0.5 * ((np.arange(1200) - c) / 1.6) ** 2) for c in lines)
        sp.flux[:] = 4000.0 * absorption[None, :] + rng.normal(0, 10.0, sp.flux.shape)
        sp.header["ARCFILE"], sp.header["BUNIT"] = "QMOST.2026-11-27T03:00:00.000.fits", "e-"
        sp.write(native / f"LRA_{color}_20261127T030000_fibers.fits")
        products[color] = sp
    path = write_l1(products, l1 / "LRA_20261127T030000_L1.fits")
    fibers = read_l1(l1)
    assert READERS["l1"] is read_l1 and len(fibers) == 15  # 5 rows of each of the 3 arms
    one = next(f for f in fibers if f["arm"] == "LRA_GREEN" and f["fiber"] == 7)
    assert one["type"] == "OBJECT" and one["unit"] == "adu" and one["frame"] == "QMOST.2026-11-27T03:00:00.000"
    assert one["ra"] == pytest.approx(55.0906958) and np.nanmedian(one["sky"]) > 0
    assert np.isnan(one["flux"][0]) and np.isfinite(one["flux"]).sum() > 900  # outside the native range: no value
    summary, rows = compare(native, l1, reader_b=read_l1)
    assert summary["matched"] == 15 and summary["unmatched_b"] == 0 and summary["frames"] == 1
    v = [r["velocity_kms"] for r in rows if r["type"] == "OBJECT" and "velocity_kms" in r]
    assert len(v) == 6 and np.max(np.abs(v)) < 1.0  # the same wavelengths in both (barycentric)
    assert summary["by_reason"]["velocity"] == 0 and summary["by_reason"]["valid pixels"] == 0
    # A file without the type column and without the spectrograph in its header is still read.
    with fits.open(path) as hdul:
        table = hdul["FIBINFO"]
        keep = [c for c in table.columns if c.name != "TYPE"]
        hdul["FIBINFO"] = fits.BinTableHDU.from_columns(keep, name="FIBINFO")
        del hdul[0].header["HIERARCH ESO INS PATH"]
        (tmp_path / "other").mkdir()
        hdul.writeto(tmp_path / "other" / "X_L1.fits")
    other = read_l1(tmp_path / "other")
    assert len(other) == 15 and other[0]["arm"] is None
    assert sorted({f["type"] for f in other}) == ["OBJECT", "SIMCAL", "SKY", "UNUSED"]
