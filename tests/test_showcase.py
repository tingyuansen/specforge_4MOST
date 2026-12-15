"""Tests of ``scripts/build_showcase.py``: the functions that need no raw frame, product or result file.

The last tests read the page (``docs/showcase``) and ``README.md``: every text value of the page must exist
in the data files, and the builder must find each target of the table "Targets".
"""

import importlib.util
import json
import re
import struct
import zlib
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "showcase"


@pytest.fixture(scope="module")
def show():
    spec = importlib.util.spec_from_file_location("build_showcase", ROOT / "scripts" / "build_showcase.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---- output helpers ----------------------------------------------------------------------------
def test_numbers_for_json(show):
    assert show.rnd(np.float32(1.23456), 2) == 1.23 and show.rnd(np.nan) is None
    assert show.rnd([1.0, np.inf, 2.5555], 2) == [1.0, None, 2.56]
    assert json.dumps(show.rnd(np.array([[np.nan, 1.0]])), allow_nan=False) == "[[null, 1.0]]"
    assert show.bin_mean([1.0, 3.0, np.nan, 5.0, 7.0], 2).tolist() == [2.0, 5.0]  # the rest at the end is dropped
    assert np.isnan(show.robust_sigma([1.0, 2.0])) and show.robust_sigma(np.arange(11.0)) == pytest.approx(1.4826 * 3)


def test_block_and_scale(show):
    a = np.arange(24.0).reshape(4, 6)
    assert show.block(a, 2, 3).tolist() == [[4.0, 7.0], [16.0, 19.0]]
    assert show.block(a, 2, 3, "max").tolist() == [[8.0, 11.0], [20.0, 23.0]]
    assert show.block(a[:, :5], 3, 2).shape == (1, 2)  # incomplete blocks are dropped
    img = show.to8(np.array([-5.0, 0.0, 50.0, 100.0, 200.0, np.nan]), 0, 100)
    assert img.dtype == np.uint8 and img.tolist() == [0, 0, 128, 255, 255, 0]
    soft = show.to8(np.array([0.0, 10.0, 100.0]), 0, 100, soft=0.05)
    assert soft[0] == 0 and soft[2] == 255 and soft[1] > 3 * 26  # the asinh stretch lifts faint values (linear: 26)


def read_png(data):
    """Decode an 8-bit gray PNG with the filters "none" and "up"."""
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos, chunks = 8, {}
    while pos < len(data):
        n, tag = struct.unpack(">I4s", data[pos:pos + 8])
        body = data[pos + 8:pos + 8 + n]
        assert struct.unpack(">I", data[pos + 8 + n:pos + 12 + n])[0] == zlib.crc32(tag + body) & 0xFFFFFFFF
        chunks[tag] = body
        pos += 12 + n
    w, h, depth, color = struct.unpack(">IIBB", chunks[b"IHDR"][:10])
    assert (depth, color) == (8, 0)
    rows = np.frombuffer(zlib.decompress(chunks[b"IDAT"]), np.uint8).reshape(h, w + 1)
    img = rows[:, 1:].copy()
    if rows[0, 0] == 2:
        img = np.cumsum(img.astype(np.uint16), axis=0).astype(np.uint8)
    return img


def test_png_round_trip(show, tmp_path):
    rng = np.random.default_rng(3)
    noise = rng.integers(0, 256, (17, 31)).astype(np.uint8)
    smooth = np.add.outer(np.arange(40), np.arange(25)).astype(np.uint8)  # the filter "up" is smaller here
    for img in (noise, smooth):
        assert np.array_equal(read_png(show.png_bytes(img)), img)
    out = show.Output(tmp_path)
    desc = out.png("s00_test", np.arange(200).reshape(10, 20).astype(np.uint8), rows=(5, 15), cols=(0, 20), levels=4)
    back = read_png((tmp_path / "img" / "s00_test.png").read_bytes())
    assert back.shape == (20, 10)  # the page shows the rows from left to right
    assert desc == dict(src="img/s00_test.png", w=10, h=20, rows=[5, 15], cols=[0, 20])
    assert len(np.unique(back)) <= 4
    out.json("s00", dict(t=dict(a="1")))
    assert json.loads((tmp_path / "data" / "s00.json").read_text()) == {"t": {"a": "1"}}
    with pytest.raises(ValueError):
        out.json("bad", dict(v=float("nan")))


def test_header_values(show):
    header = {"HIERARCH SF SKY_CHI2": 1.02, "ESO TEL AIRM START": 1.2, "ESO TEL AIRM END": 1.4}
    assert show.sf(header, "SKY_CHI2") == 1.02 and show.sf(header, "NONE", 7) == 7
    assert show.eso(header, "TEL AIRM START") == 1.2
    assert show.mean_header(header, "TEL AIRM") == pytest.approx(1.3) and np.isnan(show.mean_header(header, "X"))
    assert show.arm_label("LRA_GREEN") == "LRS-A green" and show.series_label("HR_ALL") == "HRS, arms together"
    assert show.series_label("LRB") == "LRS-B" and show.spectrograph_of("HR_BLUE") == "HRS"
    assert show.ut_hours(61372.25, 61372.9) == pytest.approx(6.0)


# ---- detector geometry -------------------------------------------------------------------------
def small_detector(flip):
    from specforge.instruments.base import Amplifier, Detector

    rows, cols = ((2, 12), (16, 26)), (((2, 10), (10, 12)), ((14, 22), (12, 14)))
    quadrants = [(r, c) for r in rows for c in cols]
    amps = tuple(Amplifier(r, c, o, 1.0 + 0.1 * i, 3.0) for i, (r, (c, o)) in enumerate(quadrants))
    return Detector(amplifiers=amps, gain=1.0, read_noise=3.0, saturation=65000.0, transpose=True, flip=flip,
                    overscan_smooth=1)


@pytest.mark.parametrize("flip", [False, True])
def test_pixel_origin_follows_the_mosaic_of_the_pipeline(show, flip):
    from specforge.core.detector import preprocess

    det = small_detector(flip)
    assert show.mosaic_axes(det) == ([(2, 12, 0), (16, 26, 10)], [(2, 10, 0), (14, 22, 8)])
    yy, xx = np.mgrid[0:28, 0:24].astype(np.float32)
    unit = show.unit_gain(det)
    for raw, k in ((yy, 0), (xx, 1)):
        frame = raw.copy()
        for a in det.amplifiers:  # no bias: the overscan columns have the value 0
            frame[:, a.overscan_cols[0]:a.overscan_cols[1]] = 0
        image = preprocess(frame, unit).data
        assert image.shape == (16, 20)
        rows, cols = np.mgrid[0:16, 0:20]
        origin = show.pixel_origin(det, rows, cols)
        assert np.array_equal(image, origin[k])
    y, x, amp = show.pixel_origin(det, 0, 19)
    assert (int(y), int(x)) == ((25, 21) if flip else (25, 2)) and int(amp) == (3 if flip else 2)


def test_photon_transfer_gives_the_gain(show):
    rng = np.random.default_rng(5)
    ny, nx, gain, rn = 600, 400, 1.25, 3.0  # gain in e-/DU, read noise in DU
    centers = np.linspace(20.3, 380.1, 60)[:, None] + np.zeros(ny)
    sigmas = np.full(centers.shape, 2.0)
    level = np.linspace(1500.0, 9000.0, ny)  # DU along each fiber
    x = np.arange(nx)
    truth = np.zeros((ny, nx))
    for c in centers[:, 0]:
        truth += level[:, None] * np.exp(-0.5 * ((x[None, :] - c) / 2.0) ** 2)

    def flat(scale):
        return rng.poisson(scale * truth * gain) / gain + rng.normal(0, rn, truth.shape)

    rows, cols, lev, var = show.photon_transfer(flat(1.0), flat(1.03), centers, sigmas)
    assert len(lev) > 5000 and np.all(np.abs(centers[0, 0] - cols[rows == 0][:1]) < 1)
    # only pixels near a fiber center count: their level is near the peak
    assert np.median(lev / level[rows]) > 0.95
    levels, variances, gains = show.transfer_bins(lev, var, rn, nbins=6)
    assert len(levels) == 6 and np.all(np.diff(levels) > 0) and np.all(np.diff(variances) > 0)
    assert np.median(gains) == pytest.approx(gain, rel=0.05)


# ---- single steps ------------------------------------------------------------------------------
def test_gap_values_between_the_fibers(show):
    prof = np.full(100, 500.0)
    prof[30:44] = 12.0  # a wide gap: the median of its central half
    prof[36] = 400.0  # one bright pixel does not change a median
    prof[70:74] = [40.0, 9.0, 30.0, 50.0]  # a narrow gap: its minimum
    centers = np.r_[np.arange(5.0, 30, 6), np.arange(47.0, 70, 6), np.arange(77.0, 100, 6)]
    gaps = show.gap_values(prof, centers, np.full(len(centers), 1.0), nsig=2.0, margin=0.5)
    assert [(a, z) for a, z, _, _ in gaps] == [(33, 44), (69, 74)]  # the gaps at the detector edges are not used
    assert gaps[0][3] == 12.0 and gaps[0][2] == pytest.approx(38.0)
    assert gaps[1][3] == 9.0 and gaps[1][2] == 71.0


def test_row_model_is_the_sum_of_the_fiber_profiles(show):
    u = np.arange(-5, 5.0001, 0.05)
    template = (u, np.exp(-0.5 * u**2) / np.sqrt(2 * np.pi))
    c, s, amp = np.array([20.3, 27.1, 50.0]), np.array([1.3, 1.2, 1.4]), np.array([1000.0, 50.0, np.nan])
    model = show.row_model(80, c, s, amp, template, halfw=4.0)
    assert model.sum() == pytest.approx(1050.0, rel=2e-3)  # a profile has unit integral; no value: no light
    assert model[45:].sum() == 0 and model[20] > model[27] > 0


def test_lines_match_a_list_through_a_solution(show):
    wave = 5000.0 + 0.5 * np.arange(1000) + 1e-6 * np.arange(1000) ** 2
    catalog = np.array([5020.0, 5100.0, 5250.0, 5400.0])
    rows = np.arange(1000.0)
    pix = np.interp([5020.1, 5100.0, 5249.9, 5330.0], wave, rows)  # the last line is not in the list
    idx, cat, res = show.match_lines(pix, wave, catalog)
    assert idx.tolist() == [0, 1, 2] and cat.tolist() == [5020.0, 5100.0, 5250.0]
    assert res == pytest.approx([0.2, 0.0, -0.2], abs=0.01)  # pixels: 0.1 A at 0.5 A per pixel

    def wavenumber(n):
        return 1e-4 * (1.5 + 2e-3 * np.asarray(n, float))

    sig = wavenumber([3, 10, 10, 40]) + np.array([0.0, 2e-9, -2e-9, 1e-9])
    lam, r, _ = show.comb_fit_points(sig, np.full(4, 1e8), wavenumber, (0, 50))
    assert lam == pytest.approx(1.0 / sig) and r == pytest.approx([0.0, 0.2, -0.2, 0.1], abs=1e-6)


def test_products_go_back_to_the_throughput_of_their_arm(show):
    from specforge import EchelleSpectrum

    n = 3
    flux, sky = np.full((n, 50), 10.0), np.full((n, 50), 30.0)
    table = dict(type=np.array(["SKY", "OBJECT", "SKY"]), name=np.array(["", "a", ""]), ra=np.zeros(n), dec=np.zeros(n),
                 sky_scale_applied=np.array([1.0, 0.8, 1.0]), flux_scale=np.array([1.1, 1.0, np.nan]))
    sp = EchelleSpectrum(wave=np.tile(np.arange(50.0), (n, 1)), flux=flux, err=np.ones((n, 50)), sky=sky,
                         blaze=np.ones((n, 50)), orders=np.arange(1, n + 1), order_table=table)
    ex = show.sky_exposure(sp)
    assert ex.flux[:, 0].tolist() == pytest.approx([44.0, 50.0, 40.0])  # (flux + sky) * flux_scale / sky_scale
    assert ex.err[:, 0].tolist() == pytest.approx([1.1, 1.25, 1.0])
    assert ex.sky_fibers().tolist() == [0, 2]

    # The sky throughput at the field edge against the inner field.
    radius = np.array([0.1, 0.5, 0.7, 1.1, 1.2, np.nan])
    applied = np.array([1.0, 1.0, 1.02, 1.3, 1.5, 9.0])
    kind = np.array(["SKY", "OBJECT", "OBJECT", "SKY", "OBJECT", "OBJECT"])
    edge = show.edge_values(radius, applied, kind)
    assert (edge["part"], edge["gain"]) == pytest.approx((0.4, 0.4))

    def model(w):
        return np.full(len(w), 100.0)

    delta = show.continuum_residuals(sp.wave, np.full((n, 50), 103.0), np.ones((n, 50)), model, [0, 1])
    assert np.all(np.isnan(delta))  # 50 pixels are too few for a value
    wave = np.tile(np.linspace(6000.0, 6100.0, 400), (2, 1))
    delta = show.continuum_residuals(wave, np.array([np.full(400, 103.0), np.full(400, 95.0)]), np.ones((2, 400)),
                                     lambda w: np.full(len(w), 100.0), [0, 1])
    assert delta == pytest.approx([0.03, -0.05])


# ---- velocities --------------------------------------------------------------------------------
RV_HEADER = "night,frame,arm,slit,name,mjd,snr,rv,rv_err,peak,zero_err,comb_err\n"


def test_velocity_tables(show, tmp_path):
    (tmp_path / "rv_a.csv").write_text(
        RV_HEADER
        + "n1,f1,HR_RED,7,star1,100.00,30,10.0,0.3,0.9,0.4,0.1\n"
        + "n1,f2,HR_RED,7,star1,100.02,20,10.6,0.3,0.9,0.4,0.1\n"
        + "n1,f3,HR_RED,7,star1,100.04,25,10.2,0.3,0.9,0.4,0.1\n"
        + "n1,f1,HR_RED,8,star2,100.00,40,-5.0,0.2,0.2,0.4,0.1\n"  # a low correlation peak: not used
        + "n1,f1,HR_RED,9,star3,100.00,40,-5.0,nan,0.9,0.4,0.1\n"  # no error: not used
        + "n2,f9,HR_RED,7,star1,101.00,50,11.0,0.3,0.9,,\n")
    (tmp_path / "other.csv").write_text(RV_HEADER + "n1,f1,HR_RED,1,x,100,30,0,0.3,0.9,0.4,0.1\n")
    rows = show.read_velocities(tmp_path)
    assert len(rows) == 4 and {r["name"] for r in rows} == {"star1"}
    assert rows[0]["rv_err"] == pytest.approx(0.5) and rows[0]["pair_err"] == pytest.approx(np.hypot(0.3, 0.1))
    assert rows[3]["rv_err"] == rows[3]["pair_err"] == 0.3  # no zero point error in the table
    pairs = show.repeat_pairs(rows)["HR_RED"]
    assert pairs.shape == (2, 3)  # two pairs in the first night; the second night has one exposure
    assert pairs[:, 0].tolist() == [20.0, 20.0] and pairs[:, 1] == pytest.approx([-0.6, 0.4])
    assert pairs[0, 2] == pytest.approx(np.hypot(0.3, 0.1) * np.sqrt(2))
    (tmp_path / "gaia.csv").write_text(
        "name,neighbor,radial_velocity,radial_velocity_error,grvs_mag,ref_epoch\n"
        "star1,0,10.0,0.5,10.0,2016.0\n" "star2,0,3.0,2.0,9.0,2016.0\n" "star4,1,3.0,0.2,9.0,2016.0\n"
        "star5,0,,,,\n" "star6,0,20.0,0.5,12.0,2016.0\n" "star7,0,20.0,0.5,12.0,2017.5\n")
    gaia = show.gaia_velocities(tmp_path / "gaia.csv")
    assert set(gaia) == {"star1", "star6", "star7"} and gaia["star1"] == 10.0
    assert gaia["star6"] == pytest.approx(20.0 - (0.02755 * 144 - 0.55863 * 12 + 2.81129))  # DR3 Katz et al. (2023)
    assert gaia["star7"] == 20.0  # DR4 needs no Katz et al. (2023) correction
    offsets = show.gaia_offsets(rows, gaia)["HR_RED"]
    assert offsets.shape == (2, 2)  # one value for each night of the star
    assert sorted(offsets[:, 0]) == pytest.approx([(10.0 + 10.6 + 10.2) / 3 - 10.0, 1.0])
    assert show.thin(np.arange(100), 30).tolist() == list(range(0, 100, 4))


# ---- scorecard ---------------------------------------------------------------------------------
STATUS = """# Status

## Targets

Text before the table.

| Target | LRS | HRS | How measured |
|---|---|---|---|
| Wavelength zero point per fiber and exposure | < 0.1 px rms | < 0.1 px rms | Sky lines |
| RV repeatability, one suitable star | < 2 km/s | < 0.5 km/s | Repeats |
| RV zero point against Gaia RVS (Gaia error < 1 km/s) | offset < 1 km/s | offset < 0.5 km/s | Gaia |
| Relative flux calibration | < 5% rms per fiber | - | XP |
| Sky residuals in sky fibers | reduced chi^2 1 ± 0.2 | reduced chi^2 1 ± 0.2 | Sky fibers |
| S/N against magnitude | within 20% of the ETC | within 20% of the ETC | ETC |
| Science fibers with a valid flagged spectrum | > 97% | > 97% | Flags |
| Throughput, one night on one node | < 6 h | < 3 h | Log |
| Error model: normalized repeat differences (flux, RV) | robust sigma 0.8-1.25 | robust sigma 0.8-1.25 | Repeats |

Text after the table.

## Next

| Target | LRS |
|---|---|
| not this table | 1 |
"""


@pytest.fixture()
def status(show, tmp_path):
    path = tmp_path / "status.md"
    path.write_text(STATUS)
    return show.status_targets(path)


def test_requirements_of_the_table_of_targets(show, status, tmp_path):
    assert len(status) == 9 and status[0]["how"] == "Sky lines"
    kinds = [(r["LRS"]["kind"], r["LRS"]["lo"], r["LRS"]["hi"]) for r in status]
    assert kinds == [("max", None, 0.1), ("max", None, 2.0), ("abs", None, 1.0), ("max", None, 0.05),
                     ("range", 0.8, 1.2), ("range", 0.8, 1.2), ("min", 0.97, None), ("max", None, 6.0),
                     ("range", 0.8, 1.25)]
    assert status[3]["HRS"] is None and status[1]["HRS"]["hi"] == 0.5 and status[2]["HRS"]["kind"] == "abs"
    assert show.requirement("0.8 to 1.25")["hi"] == 1.25 and show.requirement(" - ") is None
    with pytest.raises(ValueError):
        show.requirement("good")
    assert show.find_target(status, "zero point", "gaia")["HRS"]["hi"] == 0.5
    with pytest.raises(ValueError):
        show.find_target(status, "zero point")  # two rows
    with pytest.raises(ValueError):
        show.find_target(status, "wall time")
    (tmp_path / "empty.md").write_text("# Status\n\n## Targets\n\nno table\n")
    with pytest.raises(ValueError):
        show.status_targets(tmp_path / "empty.md")


def test_state_of_one_value(show):
    upper = dict(kind="max", lo=None, hi=0.1)
    offset = dict(kind="abs", lo=None, hi=0.5)
    least = dict(kind="min", lo=0.97, hi=None)
    around = dict(kind="range", lo=0.8, hi=1.25)
    assert show.budget(upper, 0.05) == 0.5 and show.budget(offset, -0.25) == 0.5
    assert show.budget(least, 0.985) == pytest.approx(0.5) and show.budget(least, 1.0) == 0
    assert show.budget(around, 1.125) == pytest.approx(0.5) and show.budget(around, 0.9) == pytest.approx(0.5)
    assert show.budget(around, 1.0) == 0
    assert [show.judge(upper, v) for v in (0.02, 0.1, 0.11)] == ["met", "met", "not_met"]
    assert [show.judge(offset, v) for v in (-0.49, 0.6, -0.6)] == ["met", "not_met", "not_met"]
    assert [show.judge(least, v) for v in (0.99, 0.96)] == ["met", "not_met"]
    assert [show.judge(around, v) for v in (0.8, 1.25, 0.79, 1.27)] == ["met", "met", "not_met", "not_met"]
    # a value beyond the limit by less than its statistical error is at the limit, not beyond it
    assert show.judge(around, 1.27, err=0.09) == "limit" and show.judge(around, 1.5, err=0.09) == "not_met"
    assert show.judge(around, 0.7, err=0.2) == "limit" and show.judge(least, 0.96, err=0.02) == "limit"
    assert show.judge(None, 1.0) == "none" and show.judge(upper, None) == "none" and show.judge(upper, np.nan) == "none"


def test_state_of_one_target(show):
    req = dict(kind="range", lo=0.8, hi=1.2, text="1 ± 0.2")
    target = dict(LRS=req, HRS=req)

    def marks(*values, **extra):
        return [show.mark(target, f"LRA_{c}", v, f"{v}", **extra) for c, v in zip(("BLUE", "GREEN", "RED"), values)]

    assert show.row_state(marks(0.9, 1.0, 1.1)) == ("met", [])
    state, why = show.row_state(marks(0.9, 1.0, 1.3))
    assert state == "not met" and why == ["Not met in LRS-A red (1.3)."]
    assert show.row_state([show.mark(target, "LRA_RED", None, "")])[0] == "not measured"
    # alternative inputs: met with one of them only
    state, why = show.row_state(marks(0.7, 1.0, 1.0, input="input A") + marks(1.0, 1.1, 1.1, input="input B"))
    assert state == "met with a condition"
    assert why == ["Not met with input A in LRS-A blue (0.7).", "Met with input B in all arms."]
    assert show.row_state(marks(0.7, 1.0, 1.0, input="A") + marks(1.0, 1.1, 1.3, input="B"))[0] == "not met"
    both = show.row_state(marks(0.9, 1.0, 1.0, input="A") + marks(1.0, 1.1, 1.1, input="B"))
    assert both == ("met with a condition", ["Met with A in all arms.", "Met with B in all arms."])
    # a value at its limit, an upper limit, an arm without a value, and a condition of the caller
    at_limit = [show.mark(target, "LRB_BLUE", 1.22, "1.22 ± 0.05", err=0.05)]
    assert show.row_state(marks(1.0, 1.0, 1.0) + at_limit) == (
        "met with a condition", ["At the limit, inside its statistical error: LRS-B blue (1.22 ± 0.05)."])
    # an upper limit says nothing about a target with a range on both sides
    bound = [show.mark(target, "HR_BLUE", 0.9, "below 0.9", upper=True)]
    state, why = show.row_state(marks(1.0, 1.0, 1.0) + bound)
    assert state == "met with a condition" and why == ["Upper limit only: HRS blue (below 0.9)."]
    assert show.upper_limits(bound) == ""
    # for a target "below a limit" it shows that the target holds, unless it is close to the limit or beyond it
    below = dict(target="zero point", how="", LRS=show.requirement("< 0.1 px"), HRS=show.requirement("< 0.1 px"))
    held = [show.mark(below, "HR_BLUE", 0.03, "below 0.03 px", upper=True, note="from stars")]
    assert show.row_state(held) == ("met", []) and show.upper_limits(held) == (
        "Upper limit: HRS blue (below 0.03 px) (from stars).")
    for value in (0.097, 0.2):
        loose = [show.mark(below, "HR_BLUE", value, f"below {value} px", upper=True)]
        assert show.row_state(loose)[0] != "met" and show.upper_limits(loose) == ""
    # a value inside its range that uses more than 95% of it: the target is met, and the row gets a note
    close = marks(1.0, 1.0, 1.0) + [show.mark(target, "HR_BLUE", 0.808, "0.81")]
    assert show.row_state(close) == ("met", []) and show.near_limits(close) == "Close to the limit: HRS blue (0.81)."
    inside = marks(1.0, 1.0, 1.0) + [show.mark(target, "HR_BLUE", 0.82, "0.82")]
    assert show.row_state(inside) == ("met", []) and show.near_limits(inside) == ""
    near = [show.mark(target, "HR_BLUE", 1.195, "1.20", input="A")]
    two = marks(1.0, 1.0, 1.0, input="A") + near + marks(1.0, 1.0, 1.0, input="B")
    assert show.row_state(two)[1] == ["Met with A in all arms.", "Met with B in all arms."]
    assert show.near_limits(two) == "Close to the limit with A: HRS blue (1.20)."
    state, why = show.row_state(marks(1.0, 1.0, 1.0) + [show.mark(target, "HR_BLUE", None, "", expected=True)])
    assert state == "met with a condition" and why == ["No measurement in HRS blue."]
    assert show.row_state(marks(1.0, 1.0, 1.0), ["A condition."]) == ("met with a condition", ["A condition."])
    assert show.join(["a"]) == "a" and show.join(["a", "b"]) == "a and b" and show.join(["a", "b", "c"]) == "a, b and c"


def spread(median, lo=None, hi=None, n=10):
    return dict(n=n, median=median, p16=median, p84=median, min=median if lo is None else lo,
                max=median if hi is None else hi)


def arm_report(resid=0.01, chi2=1.0, chi2_max=1.1, valid=0.99, flux=1.0, n_resid=10):
    exposures = [dict(sky_shift_resid_px=resid, sky_shift_rms_px=3 * resid, sky_chi2=chi2 + 0.05, sky_chi2_cv=chi2,
                      valid_fraction=valid)] * 3
    summary = {"exposures": 3, "km_s_per_px": spread(5.0),
               "sky_shift_resid_px": spread(resid, n=n_resid) if n_resid else dict(n=0),
               "sky_shift_rms_px": spread(3 * resid) if n_resid else dict(n=0),
               "sky_chi2_cv": spread(chi2, 0.9, chi2_max), "sky_chi2": spread(chi2 + 0.05),
               "sky_chi2_cv_in_0.8_1.2": float(chi2_max <= 1.2), "sky_chi2_in_0.8_1.2": 0.9,
               "valid_fraction": spread(valid, valid - 0.005), "valid_fraction_above_0.97": 1.0,
               "error_model_flux": {"snr_3_10": spread(flux, n=40), "snr_10_30": spread(flux, n=3),
                                    "all": spread(flux, n=43)}}
    return dict(summary=summary, exposures=exposures)


def velocity_report(sigma=0.1, offset=0.1, normalized=1.0, err=0.05, hot=1.0, pairs=100):
    return {"pairs": pairs, "repeat_kms_snr_5_10": dict(pairs=40, single_epoch_sigma=sigma),
            "repeat_kms_snr_10_20": dict(pairs=4, single_epoch_sigma=9.0),  # too few pairs: not a value
            "repeat_kms_snr_50_1e+09": dict(pairs=60, single_epoch_sigma=sigma / 2),
            "normalized_sigma_all": normalized, "normalized_sigma_all_err": err,
            "error_by_template": {
                "4000 to 6500 K": dict(pairs=pairs - 10, normalized_sigma=1.0, normalized_sigma_err=0.05),
                "7000 K and hotter": dict(pairs=10, normalized_sigma=hot, normalized_sigma_err=0.3)},
            "gaia": dict(stars=200, median_offset_kms=offset, offset_error_kms=0.02, robust_scatter_kms=0.6)}


def test_scorecard_from_the_summary_files(show, status):
    targets = {"HR_BLUE": arm_report(n_resid=0), "HR_GREEN": arm_report(resid=0.02),
               "LRA_GREEN": arm_report(chi2_max=1.3), "LRA_RED": arm_report(valid=0.99)}
    velocities = {"HR_BLUE": velocity_report(hot=3.0), "HR_GREEN": velocity_report(),
                  "HR_ALL": velocity_report(sigma=0.2),
                  "LRA_GREEN": velocity_report(sigma=1.5, offset=-0.4, normalized=1.28, err=0.09),
                  "LRA_ALL": velocity_report(sigma=0.6), "_method": dict(templates="library"),
                  "_arm_differences": {"HR": {"BLUE-GREEN": dict(fiber_scatter_kms=0.4)}}}
    monitor = {"LRA_BLUE": dict(stars=dict(n=50, median=0.76, p16=0.7, p84=0.85),
                                exposures=dict(fraction_in_0_8_1_2=0.3)),
               "LRA_GREEN": dict(stars=dict(n=50, median=0.95), exposures=dict(fraction_in_0_8_1_2=1.0)),
               "_conditions": {}}
    guide = {"LRA_BLUE": dict(stars=dict(n=50, median=0.96), exposures=dict(fraction_in_0_8_1_2=0.9)),
             "LRA_GREEN": dict(stars=dict(n=50, median=1.15), exposures=dict(fraction_in_0_8_1_2=0.6))}
    stars = [dict(night="n1", spectrograph="LRA", frame=f, g="14.0", rms=str(v), arms="3")
             for f, values in (("f1", [0.02, 0.03, 0.03, 0.04, 0.09]), ("f2", [0.03] * 5), ("f3", [0.2] * 2))
             for v in values] + [dict(night="n1", spectrograph="LRA", frame="f1", g="17.0", rms="0.3", arms="3")]
    fluxcal = [({"LRA": {"g_below_15.5": {"rms": dict(n=12, median=0.03, fraction_below_0_05=0.75)}},
                 "HR": {"g_below_15.5": {"rms": dict(n=30, median=0.03, fraction_below_0_05=0.8)}}}, stars)]
    telluric = [{"LRA_GREEN B": dict(spectra=100, median_kms=-0.3)}]
    rows = {r["key"]: r for r in show.scorecard(status, targets, velocities, monitor, guide, fluxcal, telluric)}
    assert list(rows) == ["zero", "sky", "valid", "err_flux", "rv_repeat", "rv_zero", "err_rv", "flux", "snr"]
    assert all(r["state"] in show.STATES for r in rows.values())

    zero = rows["zero"]
    assert zero["state"] == "met" and zero["target"] == {"LRS": "< 0.1 px rms", "HRS": "< 0.1 px rms"}
    # No sky lines: the scatter of the stars against the green arm (0.4 km/s at 5 km/s per pixel). An upper limit
    # below the limit shows that the target holds: no condition, and a note of the row.
    upper = zero["marks"][0]
    assert upper["series"] == "HR_BLUE" and upper["upper"] and upper["value"] == pytest.approx(0.08)
    assert zero["conditions"] == []
    assert zero["facts"][0] == ("Upper limit: HRS blue (below 0.08 px) "
                                "(scatter of the stars against the green arm).")
    assert [m["group"] for m in zero["sub"]] == ["before", "before", "before", "telluric"]
    assert zero["sub"][-1]["value"] == pytest.approx(-0.06) and zero["sub"][-1]["state"] == "met"
    assert zero["marks"][1]["budget"] == pytest.approx(0.2) and zero["marks"][1]["dist"] == [0.02] * 3
    assert len(zero["facts"]) == 3 and "0.030 to 0.060" in zero["facts"][1]

    assert rows["sky"]["state"] == "met with a condition"  # one arm has an exposure beyond the range
    assert rows["sky"]["conditions"] == ["Single exposures beyond the limit in LRS-A green."]
    assert rows["valid"]["state"] == "met" and rows["valid"]["marks"][0]["text"] == "99.0%"
    assert rows["err_flux"]["state"] == "met" and [m["group"] for m in rows["err_flux"]["sub"]] == ["S/N 3 to 10"] * 4

    repeat = rows["rv_repeat"]
    assert repeat["state"] == "met" and [m["series"] for m in repeat["marks"]] == ["HR_ALL"] * 2 + ["LRA_ALL"] * 2
    assert [m["group"] for m in repeat["marks"][:2]] == ["S/N 5 to 10", "S/N above 50"]
    assert repeat["marks"][0]["req"]["hi"] == 0.5 and repeat["marks"][2]["req"]["hi"] == 2.0
    assert rows["rv_zero"]["state"] == "met" and rows["rv_zero"]["marks"][-1]["text"] == "-0.40 km/s"
    assert [m["series"] for m in rows["rv_zero"]["sub"]] == ["HR_ALL", "LRA_ALL"]

    errors = rows["err_rv"]
    assert errors["state"] == "met with a condition" and len(errors["conditions"]) == 2
    assert errors["conditions"][0].startswith("Not met for the templates of 7000 K and hotter in HRS blue (3.00 ± ")
    assert "10% of the pairs" in errors["conditions"][0]
    assert errors["conditions"][1] == "At the limit, inside its statistical error: LRS-A green (1.28 ± 0.09)."
    assert errors["facts"] == []  # the summary has no classes of Gaia
    classes = {"7000 K and hotter": {"Gaia variable": dict(pairs=3, normalized_sigma=None, normalized_sigma_err=None),
                                     "not variable": dict(pairs=7, normalized_sigma=2.5, normalized_sigma_err=0.6)}}
    with_classes = dict(velocities, HR_BLUE=dict(velocities["HR_BLUE"], error_by_variability=classes))
    again = {r["key"]: r for r in show.scorecard(status, targets, with_classes, monitor, guide, fluxcal, telluric)}
    assert again["err_rv"]["conditions"] == errors["conditions"]
    assert again["err_rv"]["facts"] == [
        "Gaia marks 30% of the pairs of the templates of 7000 K and hotter as variable stars. A pulsating star "
        "changes its velocity between two exposures. Without these stars: HRS blue (2.50 ± 0.60)."]
    # The test of the errors alone decides for the hot templates: met there, the repeat test is a note of the row.
    alone = {"HR_BLUE": {"hot templates": {"double_difference": dict(pairs=32, sigma=1.1, sigma_err=0.2)}}}
    solved = {r["key"]: r for r in show.scorecard(status, targets, velocities, monitor, guide, fluxcal, telluric,
                                                  velocity_errors=alone)}["err_rv"]
    assert solved["conditions"] == [errors["conditions"][1]]
    assert solved["facts"][0].startswith("The repeat test is not met for the templates of 7000 K and hotter in HRS "
                                         "blue (3.00 ± ")
    assert solved["facts"][1].endswith("cancels: HRS blue (1.10 ± 0.20).") and solved["sub"][-1]["value"] == 1.1
    alone["HR_BLUE"]["hot templates"]["double_difference"]["sigma"] = 2.2
    still = {r["key"]: r for r in show.scorecard(status, targets, velocities, monitor, guide, fluxcal, telluric,
                                                 velocity_errors=alone)}["err_rv"]
    assert still["conditions"] == errors["conditions"] and "cancels: HRS blue (2.20 ± 0.20)." in still["facts"][0]
    # A group at the limit, inside its statistical error, is a note of the row and no condition.
    close = dict(velocities, HR_BLUE=velocity_report(hot=1.45))
    row = {r["key"]: r for r in show.scorecard(status, targets, close, monitor, guide, fluxcal, telluric)}["err_rv"]
    assert row["conditions"] == [errors["conditions"][1]]
    assert row["facts"][0].startswith("At the limit, inside its statistical error, for the templates of 7000 K and "
                                      "hotter: HRS blue (1.45 ± 0.30)")

    flux = rows["flux"]
    assert flux["state"] == "met with a condition" and flux["target"]["HRS"] is None
    assert flux["marks"][0]["dist"] == [0.03, 0.03]  # the medians of the exposures with 5 bright stars or more
    assert "25 to 25% of the stars" in flux["conditions"][0]
    assert [m["series"] for m in flux["sub"]] == ["HR"] and flux["sub"][0]["state"] == "none"
    # With the color in the Gaia bands (the measure of the target) the rms over the observations decides the row,
    # and the test along the spectrum is a note.
    photometry = dict(gaia_bands_by_spectrograph={
        "LRA": {"G < 15.5": dict(n=3000, rms=0.0236, robust_sigma=0.0217, within_limit=0.956, noise=0.003)},
        "LRB": {"G < 15.5": dict(n=3100, rms=0.0250, robust_sigma=0.0220, within_limit=0.950, noise=0.003)},
        "HR": {"G < 15.5": dict(n=10)}})
    with_color = {r["key"]: r for r in show.scorecard(status, targets, velocities, monitor, guide, fluxcal, telluric,
                                                      photometry)}["flux"]
    assert with_color["state"] == "met" and with_color["conditions"] == []
    assert [m["series"] for m in with_color["marks"]] == ["LRA", "LRB"]
    first = with_color["marks"][0]
    assert first["value"] == pytest.approx(10 ** (0.4 * 0.0236) - 1) and first["n"] == 3000
    assert with_color["sub"][0].get("group") == "spectrum" and with_color["sub"][0]["dist"] == [0.03, 0.03]
    assert with_color["facts"][0] == "95 to 96% of the single observations are within the limit in this color."
    assert "25 to 25% of the stars are above the limit" in with_color["facts"][1]
    words = show.scorecard_text([with_color], targets)
    assert words["flux"] == "2.2 to 2.3" and words["flux_within"] == "95 to 96" and words["flux_spectrum"]

    snr = rows["snr"]
    assert snr["state"] == "met with a condition" and len(snr["marks"]) == 4
    assert snr["conditions"] == ["Not met with the seeing of the site monitor in LRS-A blue (0.76).",
                                 "Met with the image size of the guide star in all arms."]
    assert snr["facts"][0].startswith("With the seeing of the site monitor, 30 to 100% of the exposures")

    # the sentences of the page: the range of the measured values, and the upper limit on its own
    words = show.scorecard_text(list(rows.values()), targets)
    assert words["zero"] == "0.010 to 0.020"
    assert words["zero_upper"] == "0.08" and words["zero_upper_arms"] == "HRS blue"
    assert (words["n_rows"], words["n_met"], words["n_not"]) == ("9", "5", "0") and words["no_time"] == "1"
    assert words["snr_blue_monitor"] == "0.76" and words["snr_blue_guide"] == "0.96"
    assert words["n_exposures"] == "3" and words["n_arm_exposures"] == "12"

    assert words["snr_focal"] == "" and words["snr_blue_focal"] == ""

    # The comparison at the image size of the focal plane decides the row; the other inputs are further values.
    focal = {"LRA_BLUE": dict(stars=dict(n=50, median=0.89), exposures=dict(fraction_in_0_8_1_2=0.94)),
             "LRA_GREEN": dict(stars=dict(n=50, median=1.07), exposures=dict(fraction_in_0_8_1_2=0.89))}
    row = show.scorecard(status, snr=monitor, snr_guide=guide, snr_focal=focal)[0]
    assert row["state"] == "met" and row["conditions"] == [] and [m["value"] for m in row["marks"]] == [0.89, 1.07]
    assert all("input" not in m for m in row["marks"]) and len(row["sub"]) == 4
    assert {m["group"] for m in row["sub"]} == {show.SNR_MONITOR, show.SNR_GUIDE}
    assert row["facts"][0] == "89 to 94% of the exposures of an arm are in the range."
    assert "0.76 to 0.95 (LRS-A blue (0.76) outside the range)" in row["facts"][1]
    assert "twice: 0.96 to 1.15" in row["facts"][2]
    words = show.scorecard_text([row], targets)
    assert words["snr_focal"] == "0.89 to 1.07" and words["snr_blue_focal"] == "0.89"
    assert words["snr_blue_monitor"] == "0.76" and words["snr_blue_guide"] == "0.96"
    low = dict(focal, LRA_BLUE=dict(stars=dict(n=50, median=0.7), exposures=dict(fraction_in_0_8_1_2=0.2)))
    assert show.scorecard(status, snr=monitor, snr_guide=guide, snr_focal=low)[0]["state"] == "not met"

    # a file that is missing leaves its rows out; a value beyond the limit in every input is "not met"
    assert [r["key"] for r in show.scorecard(status, velocities=velocities)] == ["rv_repeat", "rv_zero", "err_rv"]
    guide["LRA_BLUE"]["stars"]["median"] = 0.7
    assert show.scorecard(status, snr=monitor, snr_guide=guide)[0]["state"] == "not met"
    assert show.scorecard(status) == []


# ---- the repository ----------------------------------------------------------------------------
def test_builder_finds_every_target_of_readme_md(show):
    status = show.status_targets(ROOT / "README.md")
    for words in (("zero point", "fiber"), ("sky residuals",), ("valid",), ("error model",), ("repeatability",),
                  ("zero point", "Gaia"), ("flux calibration",), ("S/N",)):
        assert show.find_target(status, *words)["LRS"] is not None


@pytest.mark.skipif(not (PAGE / "data" / "meta.json").exists(), reason="the page has no data files")
def test_every_text_value_of_the_page_is_in_the_data_files():
    html = (PAGE / "index.html").read_text()
    data = {p.stem: json.loads(p.read_text()) for p in (PAGE / "data").glob("*.json")}
    html = re.sub(r"<!--.*?-->", "", html, flags=re.S)
    assert len(set(re.findall(r"\{(\w+)\.(\w+)\}", html))) > 150

    def value(key):  # as the page: the text values of a file (t) and those of an optional part (its own key t)
        name, _, k = key.partition(".")
        d = data.get(name) or {}
        tables = [d.get("t")] + [p.get("t") for p in d.values() if isinstance(p, dict)]
        return next((t[k] for t in tables if isinstance(t, dict) and k in t), None)

    def optional(match):  # an element with data-if stays only if its value is not empty; data-ifnot is the reverse
        has = value(match[3]) not in (None, "", "0")
        return match[0] if has == (match[2] == "data-if") else ""

    shown = re.sub(r'<(\w+)[^>]*?(data-if|data-ifnot)="(\w+\.\w+)"[^>]*>.*?</\1>', optional, html, flags=re.S)
    used = set(re.findall(r"\{(\w+\.\w+)\}", shown))
    missing = sorted(key for key in used if key.split(".")[0] in data and value(key) is None)
    assert not missing, missing
    for d in data.values():  # the images of the data files exist
        for desc in (d.get("img") or {}).values():
            assert (PAGE / desc["src"]).exists(), desc["src"]
    script = (PAGE / "showcase.js").read_text()
    assert all(f"'{name}'" in script for name in data), "a data file that the page does not load"


def test_page_text_rules():
    """The page names no other instrument and has no em dash; the notice of an independent reduction is there."""
    html = (PAGE / "index.html").read_text()
    text = re.sub(r"<[^>]+>", " ", re.sub(r"<(script|style).*?</\1>", "", html, flags=re.S))
    for word in ("GIRAFFE", "FLAMES", "MIKE", "—", "&mdash;", "fibre", "centre"):
        assert word.lower() not in text.lower(), word
    assert "not the official 4MOST consortium pipeline" in text and "provisional" in text
    assert "Yuan-Sen Ting, The Ohio State University" in text
    assert len(re.findall(r'<section class="scrolly"', html)) == 12
