"""Tests of the functions of the scripts (``scripts/``, ``validation/``) that need no data files."""

import importlib.util
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest
from scipy.signal import fftconvolve

ROOT = Path(__file__).resolve().parent.parent


def load(name):
    """Load a script of ``scripts/`` or ``validation/`` as a module."""
    path = next(p for p in (ROOT / d / f"{name}.py" for d in ("scripts", "validation")) if p.exists())
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pair_interpolation_keeps_the_error_model():
    """The difference of two noisy spectra on shifted grids, over the propagated error, has unit variance."""
    m = load("measure_targets")
    rng = np.random.default_rng(1)
    x = np.arange(4000.0)
    for shift in (0.0, 0.3, 0.5):
        e = np.full(len(x), 2.0) * (1 + 0.3 * np.sin(x / 50))
        a = rng.normal(0, 1, len(x)) * e
        b = rng.normal(0, 1, len(x)) * e
        fb, eb = m.interpolate(x[5:-5], x + shift, b, e)
        z = (a[5:-5] - fb) / np.sqrt(e[5:-5] ** 2 + eb**2)
        assert abs(np.std(z) - 1) < 0.04
    value, error = m.interpolate(np.array([-1.0, 10.5, 5000.0]), x, x * 2, np.ones(len(x)))
    assert np.isnan(value[0]) and np.isnan(value[2]) and value[1] == pytest.approx(21.0)
    assert error[1] == pytest.approx(np.sqrt(0.5))


def test_slit_trend_measures_a_tilt_and_a_curve():
    m = load("measure_targets")
    rng = np.random.default_rng(2)
    position = np.sort(rng.uniform(7, 818, 80))
    x = 2 * (position - position.min()) / np.ptp(position) - 1
    shift = 0.02 * x - 0.03 * x**2 + rng.normal(0, 0.003, 80)
    shift[5] = 2.0  # one failed fiber
    slope, curve = m.slit_trend(position, shift)
    assert slope == pytest.approx(0.04, abs=0.005) and curve == pytest.approx(0.03, abs=0.005)
    assert m.slit_trend(position[:10], shift[:10]) == (None, None)


def test_seeing_input_for_the_image_size_of_the_guide_star():
    """The calculator adds its optics and dome to the seeing: the input for a measured image size is smaller."""
    m = load("measure_snr_etc")
    kernel = float(np.hypot(*m.ETC_KERNEL))
    assert m.delivered_fwhm(0.02, kernel) == pytest.approx(kernel, abs=0.02)  # no seeing: the image of the telescope
    assert m.delivered_fwhm(1.0, kernel) > np.hypot(1.0, kernel)  # a Moffat profile: more than the sum in quadrature
    table = m.focal_table()
    assert np.all(np.diff(table[1]) > 0)
    seeing = m.focal_seeing(1.1, 1.0, table=table)
    assert m.delivered_fwhm(seeing, kernel) == pytest.approx(1.1, abs=0.01)
    assert 0.9 < seeing < np.sqrt(1.1**2 - kernel**2) < m.zenith_seeing(1.1, 1.0)
    assert m.focal_seeing(1.1, 1.3, table=table) == pytest.approx(seeing * 1.3**-0.6)
    assert np.isnan(m.focal_seeing(0.3, 1.0, table=table)) and np.isnan(m.focal_seeing(float("nan"), 1.0, table=table))


def test_halo_profile_does_not_increase_and_follows_precise_values():
    m = load("measure_halo_regression")
    c = np.array([4.0, 0.7, 0.3, 0.2, 0.25, 0.1, 0.12, 0.0])
    err = np.array([0.1, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05])
    d = m.decreasing(c, err)
    assert np.all(np.diff(d) <= 1e-12) and d[0] == 4.0 and d[1] == 0.7 and d[-1] == 0.0
    assert d[3] == d[4] == pytest.approx(0.225) and d[5] == d[6] == pytest.approx(0.11)
    assert np.sum(d) == pytest.approx(np.sum(c))  # pooling keeps the weighted sum (equal errors here)
    # A value with a small error keeps its place; its noisy neighbor moves.
    d = m.decreasing([1.0, 0.2, 0.5], [0.01, 0.2, 0.01])
    assert d[1] == d[2] and abs(d[2] - 0.5) < 0.01


def test_halo_reach_ends_at_the_last_distance_with_a_signal():
    m = load("measure_halo_regression")
    err = np.full(10, 1.0)
    assert m.reach([50, 20, 10, 6, 5, 0.5, 0.0, 1.0, 0.0, 0.2], err) == 5  # the rest sums to less than twice its error
    assert m.reach([50, 20, 10, 6, 5, 3.0, 3.0, 3.0, 3.0, 3.0], err) == 10
    assert m.reach([50, 20, 10, 6, 5, 1.5, 1.5, 1.5, 1.5, 1.5], err) == 9  # a faint tail counts as a sum
    assert m.reach([50, 0, 0, 0, 0, 0, 0, 0, 0, 0], err) == 1 and m.reach([0.0] * 10, err) == 1


def test_halo_residuals_find_the_light_of_far_neighbors():
    """Light of the fibers at 13 to 20 places that stays in the sky fibers gives a coefficient in that bin only."""
    m = load("check_halo_residuals")
    sums = m.neighbor_sums(np.arange(10.0), [0, 4, 9], bins=((1, 1), (2, 3)))
    assert sums.tolist() == [[1.0, 5.0], [8.0, 16.0], [8.0, 13.0]]  # the ends of the slit have one side only
    rng = np.random.default_rng(2)
    left, light, group = [], [], []
    for exposure in range(12):
        level = rng.lognormal(6.0, 1.5, 820)  # fibers of many brightnesses
        fibers = np.sort(rng.choice(820, 80, replace=False))
        x = m.neighbor_sums(level, fibers)
        far = m.BINS.index((13, 20))
        left.append(3.0 * exposure + 2e-5 * x[:, far] + rng.normal(0, 0.3, len(fibers)))  # an offset of the exposure
        light.append(x), group.append(np.full(len(fibers), exposure))
    out = m.fit(np.concatenate(left), np.vstack(light), np.concatenate(group))
    by = {tuple(b["places"]): b for b in out["bins"]}
    assert by[(13, 20)]["coefficient"] == pytest.approx(2e-5, abs=4 * by[(13, 20)]["error"])
    assert by[(13, 20)]["coefficient"] > 5 * by[(13, 20)]["error"]
    for places in ((1, 1), (2, 2), (6, 12), (41, 80)):
        assert abs(by[places]["coefficient"]) < 4 * by[places]["error"]
    assert out["scatter_after"] < out["scatter"] and out["scatter_after"] == pytest.approx(0.3, rel=0.25)
    assert m.fit(np.zeros(5), np.zeros((5, len(m.BINS))), np.zeros(5)) is None
    # Large coefficients come back without a bias (an offset per exposure, not a median of each column).
    left, light, group = [], [], []
    for exposure in range(30):
        level = rng.lognormal(6.0, 1.5, 820)
        fibers = np.sort(rng.choice(820, 80, replace=False))
        x = np.hstack([m.near_sums(level, fibers), m.neighbor_sums(level, fibers, m.FAR_BINS)])
        left.append(5.0 + 5.56e-3 * x[:, 0] + 28.86e-3 * x[:, 1] + rng.normal(0, 0.3, len(fibers)))
        light.append(x), group.append(np.full(len(fibers), exposure))
    out = m.fit(np.concatenate(left), np.vstack(light), np.concatenate(group),
                bins=tuple((0, i) for i in range(4)) + m.FAR_BINS)
    values = [b["coefficient"] for b in out["bins"]]
    assert values[0] == pytest.approx(5.56e-3, rel=0.01) and values[1] == pytest.approx(28.86e-3, rel=0.005)
    assert abs(values[2]) < 1e-4 and abs(values[3]) < 5e-5


def test_halo_residuals_in_parts_of_the_rows(tmp_path):
    """A halo of the fiber below that changes along the rows gives the row term of that side only."""
    from astropy.io import fits

    m = load("check_halo_residuals")
    assert m.near_sums(np.arange(10.0), [0, 4]).tolist() == [[0.0, 1.0, 2.0, 12.0], [3.0, 5.0, 8.0, 25.0]]
    rng = np.random.default_rng(5)
    nf, ny, c1 = 400, 160, 5e-3
    term = np.linspace(-0.3, 0.3, ny)  # the relative change of the halo of the fiber below, along the rows
    for n in range(6):
        level = rng.lognormal(5.0, 1.8, nf)
        kind = np.where(rng.random(nf) < 0.3, "SKY", "OBJECT")
        counts = np.tile(level[:, None], (1, ny))
        counts[kind == "SKY"] = 20.0
        left = c1 * term[None, :] * np.roll(counts, 1, axis=0) + rng.normal(0, 0.3, (nf, ny))  # light that stays
        flux = np.where((kind == "SKY")[:, None], left, counts - 20.0)
        sky = np.full((nf, ny), 20.0) - np.where((kind == "SKY")[:, None], left, 0.0)
        table = fits.BinTableHDU.from_columns([fits.Column("TYPE", "8A", array=kind),
                                               fits.Column("QUALITY", "J", array=np.zeros(nf, int))], name="ORDERS")
        primary = fits.PrimaryHDU()
        primary.header["HIERARCH SF CROSSTALK_APPLIED"] = c1
        primary.header["HIERARCH SF SKY_CHI2_CV"] = 1.0 + 0.01 * n
        wave = np.tile(np.linspace(5000.0, 6000.0, ny), (nf, 1))
        fits.HDUList([primary, table] + [fits.ImageHDU(a, name=name) for name, a in (
            ("WAVE", wave), ("FLUX", flux), ("SKY", sky), ("ERR", np.full((nf, ny), 0.3)),
            ("BLAZE", np.ones((nf, ny))))]).writeto(tmp_path / f"HR_GREEN_2026112{n}T010101_fibers.fits")
    report = m.check([tmp_path], "HR_GREEN", rows=4)
    values = report["rows"]["values"]
    assert report["rows"]["halo_coefficient"] == c1 and [v["part"] for v in values] == [0, 1, 2, 3]
    # A product with a fixed near halo: the values are relative to it, not to the coefficient of the far halo.
    assert m.near_coefficient({"HIERARCH SF CROSSTALK_APPLIED": 4e-3, "HIERARCH SF HALO_NEAR": 6e-3}) == 6e-3
    assert m.near_coefficient({"HIERARCH SF CROSSTALK_APPLIED": 4e-3, "HIERARCH SF HALO_NEAR": 0.0}) == 4e-3
    assert m.near_coefficient({"HIERARCH SF CROSSTALK_APPLIED": 4e-3}) == 4e-3
    for v, expected in zip(values, (-0.225, -0.075, 0.075, 0.225)):
        assert v["below"][0] == pytest.approx(expected, abs=max(4 * v["below"][1], 0.01))
        for name in ("above", "second", "third"):
            assert abs(v[name][0]) < max(4 * v[name][1], 0.01)
    assert values[0]["wavelength"] < values[3]["wavelength"]


def test_halo_line_test_finds_a_halo_taken_row_by_row(tmp_path):
    """Lines of a bright fiber that stay inverted in the sky fiber next to it give a negative coefficient."""
    from astropy.io import fits

    m = load("check_halo_residuals")
    rng = np.random.default_rng(7)
    nf, ny, c1 = 200, 900, 5e-3
    lines = 1.0 - 0.5 * (rng.random(ny) < 0.05)  # absorption lines of the stars
    for case, missing in (("a", -0.6), ("b", 0.0)):
        for n in range(3):
            kind = np.array(["OBJECT"] * nf)
            kind[::2] = "SKY"
            counts = np.full((nf, ny), 30.0)
            stars = np.arange(11, nf - 10, 20)  # one bright star next to the sky fibers 10 and 12, 30 and 32, ...
            counts[stars] = 20000.0 * lines
            left = rng.normal(0, 5.0, (nf, ny))
            for s in stars:  # the halo of the lines that the model did not have
                left[s - 1] += missing * c1 * (counts[s] - 20000.0)
                left[s + 1] += missing * c1 * (counts[s] - 20000.0)
            sky = np.where((kind == "SKY")[:, None], 30.0 - left, 30.0)
            flux = np.where((kind == "SKY")[:, None], left, counts - 30.0)
            table = fits.BinTableHDU.from_columns([fits.Column("TYPE", "8A", array=kind),
                                                   fits.Column("QUALITY", "J", array=np.zeros(nf, int))], name="ORDERS")
            primary = fits.PrimaryHDU()
            primary.header["HIERARCH SF CROSSTALK_APPLIED"] = c1
            primary.header["HIERARCH SF SKY_CHI2_CV"] = 1.0
            out = tmp_path / case
            out.mkdir(exist_ok=True)
            fits.HDUList([primary, table] + [fits.ImageHDU(a, name=name) for name, a in (
                ("WAVE", np.tile(np.linspace(5000.0, 6000.0, ny), (nf, 1))), ("FLUX", flux), ("SKY", sky),
                ("ERR", np.full((nf, ny), 5.0)), ("BLAZE", np.ones((nf, ny))))]).writeto(
                out / f"HR_GREEN_2026112{n}T010101_fibers.fits")
    bad = m.check([tmp_path / "a"], "HR_GREEN")["lines"]["1"]
    good = m.check([tmp_path / "b"], "HR_GREEN")["lines"]
    assert bad["sky_fibers"] > 20 and bad["coefficient"] == pytest.approx(-0.6, abs=0.05)
    assert bad["chi2"] > 1.5 and bad["chi2_without"] == pytest.approx(1.0, abs=0.1)
    assert abs(good["1"]["coefficient"]) < 4 * good["1"]["error"] and good["1"]["chi2"] == pytest.approx(1.0, abs=0.1)
    assert good["2"] is None  # no sky fiber with a bright fiber at 2 places alone


def test_halo_row_table_is_a_broken_line():
    """The builder gives a constant for noise, follows a step with nodes, and keeps the halo at or above zero."""
    m = load("build_halo_rows")
    rng = np.random.default_rng(6)
    x = (np.arange(64) + 0.5) / 64
    err = np.full(64, 0.01)
    nodes, values = m.fit_curve(x, 0.05 + rng.normal(0, 0.01, 64), err)
    assert len(nodes) == 1 and values[0] == pytest.approx(0.05, abs=0.005)
    truth = np.where(x > 0.9, 10.0, 0.1 - 0.2 * x)  # a slope and a jump at the end of the arm
    nodes, values = m.fit_curve(x, truth + rng.normal(0, 0.01, 64), err)
    assert 3 <= len(nodes) < 20
    line = m.broken_line(x, nodes, values)
    assert np.max(np.abs(line - truth)[(x < 0.88) | (x > 0.92)]) < 0.06
    report = dict(arm="LRA_BLUE", exposures=5, rows=dict(parts=64, halo_coefficient=3e-3, values=[
        dict(rows=float(a), below=(-3.0 if a < 0.1 else 0.2, 0.02), above=(0.1, 0.02), second=(0.0, 0.02),
             third=(0.0, 0.02)) for a in x]))
    curves = m.arm_curves(report)
    assert min(curves["below"][1]) == -1.0 and max(curves["below"][1]) == pytest.approx(0.2, abs=0.03)
    # The curves at 2 and at 3 to 5 places stay above minus the weight of the profile there.
    low = m.lowest("LRA_GREEN")
    assert low["below"] == -1.0 and -0.35 < low["second"] < -0.1 and -0.1 < low["third"] < -0.02
    deep = dict(report, rows=dict(report["rows"], values=[dict(v, third=(-0.6 if v["rows"] > 0.9 else 0.0, 0.005))
                                                       for v in report["rows"]["values"]]))
    assert min(m.arm_curves(deep, bounds=low)["third"][1]) == pytest.approx(low["third"], abs=0.005)
    assert min(m.arm_curves(deep)["third"][1]) == pytest.approx(-0.6, abs=0.05)
    assert m.fit_curve([], [], [])[1].tolist() == [0.0]
    assert curves["above"] == [[curves["above"][0][0]], [0.1]] and curves["parts"] == 64
    # A curve stays only in the sections of the rows where it passes on another night.
    def rows(above):
        return dict(arm="LRA_BLUE", exposures=5, rows=dict(parts=64, halo_coefficient=3e-3, values=[
            dict(rows=float(a), below=(-3.0 if a < 0.1 else 0.2, 0.02), above=(above(a), 0.02), second=(0.0, 0.02),
                 third=(0.0, 0.02)) for a in x]))

    design, night = rows(lambda a: 0.5 if a < 0.25 else 0.1), rows(lambda a: 0.1)
    tested = m.arm_curves(design, test=night)
    assert tested["sections_without_term"] == {"above": [0, 1]} and tested["below"] == curves["below"]
    line = m.broken_line(x, *tested["above"])
    assert np.all(np.abs(line[x < 0.18]) < 1e-3) and np.allclose(line[x > 0.32], 0.1, atol=0.01)
    # A constant difference of the night (its halo coefficient) is not a failure.
    assert m.arm_curves(design, test=rows(lambda a: 0.6 if a < 0.25 else 0.2))["sections_without_term"] == {}
    # The values of a reduction with a table add to that table.
    again = m.arm_curves(report, previous=curves)
    assert again["above"][1] == [0.2] and min(again["below"][1]) == -1.0  # -1 and -3 stay at the bound


def test_halo_relative_error_from_the_residuals():
    m = load("measure_halo_regression")
    rng = np.random.default_rng(3)
    halo = rng.uniform(0, 100, 6000)
    resid = rng.normal(0, 1, 6000) * np.sqrt(2.0**2 + (0.15 * halo) ** 2)
    s0, rel = m.relative_error(resid, halo)
    assert rel == pytest.approx(0.15, abs=0.02) and s0 == pytest.approx(2.0, abs=0.7)


def test_velocity_error_describes_the_scatter_of_a_weighted_correlation():
    """Injected velocities: the error of ``fiber_velocity`` agrees with the scatter, for weak and for strong lines."""
    m = load("measure_velocities")
    rng = np.random.default_rng(8)
    tw = np.arange(5000.0, 6600.0, 0.05)
    centers = rng.uniform(5020, 6580, 180)
    depth = rng.uniform(0.2, 0.7, 180)

    def spectrum(wave, strength):
        return 1 - strength * (depth * np.exp(-0.5 * ((wave[:, None] - centers) / 0.55) ** 2)).sum(axis=1).clip(0, 0.9)

    templates = [(5500, tw, spectrum(tw, 1.0))]
    w = np.linspace(5200.0, 6400.0, 4000)
    typical = {}
    for strength in (1.0, 0.4):
        pulls, errors, strengths = [], [], []
        for _ in range(60):
            v_true = rng.uniform(-40, 40)
            level = 400.0 * (0.3 + 0.7 * (w - w[0]) / np.ptp(w))  # the noise changes along the spectrum
            truth = level * spectrum(w / (1 + v_true / m.C_KMS), strength)
            err = np.sqrt(truth)
            flux = truth + rng.normal(0, 1, len(w)) * err
            v, e, peak, _, a = m.fiber_velocity(w, flux, err, templates)
            pulls.append((v - v_true) / e), errors.append(e), strengths.append(a)
        assert np.median(strengths) == pytest.approx(strength, rel=0.15)
        assert 0.75 < np.std(pulls) < 1.3 and abs(np.mean(pulls)) < 0.4
        typical[strength] = np.median(errors)
    assert typical[0.4] > 2.0 * typical[1.0]  # weak lines: larger errors


def test_noise_error_agrees_with_the_fit_error_for_a_spectrum_with_many_lines():
    """Copies with added noise: their scatter is the error of the fit if chi^2 has one minimum."""
    m = load("measure_velocities")
    rng = np.random.default_rng(4)
    tw = np.arange(5000.0, 5800.0, 0.05)
    centers, depth = rng.uniform(5020, 5780, 90), rng.uniform(0.2, 0.6, 90)
    tf = 1 - (depth * np.exp(-0.5 * ((tw[:, None] - centers) / 0.5) ** 2)).sum(axis=1).clip(0, 0.9)
    w = np.linspace(5100.0, 5700.0, 2400)
    truth = 150.0 * np.interp(w / (1 + 12.0 / m.C_KMS), tw, tf)
    err = np.sqrt(truth)
    flux = truth + rng.normal(0, 1, len(w)) * err
    clean = np.ones(len(w), bool)
    v, e, _ = m.forward_velocity(w, flux, err, clean, tw, tf, 10.0)
    assert abs(v - 12.0) < 4 * e
    copies = m.noise_error(w, flux, err, clean, tw, tf, v)
    assert 0.6 * e < copies < 1.6 * e
    assert copies == m.noise_error(w, flux, err, clean, tw, tf, v)  # a fixed seed: the tables do not change
    # A spectrum without the lines of the template: the copies do not hold a minimum, or scatter by many km/s.
    flat = 150.0 + rng.normal(0, 1, len(w)) * np.sqrt(150.0)
    lost = m.noise_error(w, flat, np.full(len(w), np.sqrt(150.0)), clean, tw, tf, 10.0)
    assert np.isnan(lost) or lost > 10 * e


def test_arm_differences_separate_the_exposure_offset_from_the_fiber_scatter():
    m = load("measure_velocities")
    rng = np.random.default_rng(11)
    rows = []
    for e in range(12):
        offset = 0.8 + rng.normal(0, 0.1)  # the zero points of the two arms differ in each exposure
        for star in range(40):
            v = rng.uniform(-50, 50)
            fiber = rng.normal(0, 0.3)  # the zero point of the blue fiber
            for arm, shift, err in (("LRA_BLUE", offset + fiber, 0.2), ("LRA_GREEN", 0.0, 0.2), ("LRA_RED", 0.0, 0.2)):
                rows.append(dict(night="n", frame=f"f{e}", arm=arm, name=f"s{e}_{star}", snr=30.0,
                                 rv=v + shift + rng.normal(0, err), fit_err=err))
    rows.append(dict(night="n", frame="f0", arm="LRA_BLUE", name="faint", snr=6.0, rv=500.0, fit_err=0.2))
    rows.append(dict(night="n", frame="f0", arm="LRA_GREEN", name="faint", snr=6.0, rv=0.0, fit_err=0.2))
    out = m.arm_differences(rows)["LRA"]
    blue, red = out["BLUE-GREEN"], out["RED-GREEN"]
    assert blue["differences"] == 480 and blue["exposures"] == 12
    assert blue["median_kms"] == pytest.approx(0.8, abs=0.08)
    assert blue["exposure_median_kms"]["robust_sigma"] == pytest.approx(0.1, abs=0.07)
    assert blue["excess_kms"] == pytest.approx(0.3, abs=0.06) and blue["normalized_sigma"] > 1.3
    assert abs(red["median_kms"]) < 0.05 and red["excess_kms"] < 0.12
    assert red["normalized_sigma"] == pytest.approx(1.0, abs=0.12)


def test_twilight_check_bins_the_fibers_and_measures_gray_and_color_terms():
    m = load("check_twilight_flat")
    rng = np.random.default_rng(12)
    sampling = m.SAMPLING
    nf = 30
    gray, color = rng.normal(0, 0.05, nf), rng.normal(0, 0.03, nf)
    x = (sampling - 6500.0) / 5000.0
    arms = []
    for lo, hi in ((3800.0, 5500.0), (5300.0, 7200.0), (6900.0, 9400.0)):
        r = gray[:, None] + color[:, None] * x[None, :] + rng.normal(0, 0.002, (nf, len(sampling)))
        r[:, (sampling < lo) | (sampling > hi)] = np.nan
        arms.append(r)
    g, c = m.fiber_terms(arms)
    assert np.max(np.abs(c - color)) < 0.004 and np.max(np.abs(g - gray)) < 0.02
    # Binning: a fiber gives the mean of its pixels in each complete sample.
    wave = np.vstack([np.linspace(5000.0, 6000.0, 4000), np.linspace(5010.0, 6010.0, 4000)])
    flux = np.vstack([np.full(4000, 2.0), wave[1] / 1000.0])
    flux[0, 100:110] = np.nan
    b = m.binned(wave, flux)
    j = int(np.argmin(np.abs(sampling - 5520.0)))
    assert b[0, j] == pytest.approx(2.0) and b[1, j] == pytest.approx(5.52, abs=0.002)
    assert np.isnan(b[0, int(np.argmin(np.abs(sampling - 4800.0)))]) and np.isnan(b[1, 0])
    assert np.isnan(b[0, int(np.argmin(np.abs(sampling - 6000.0)))])  # half a sample at the end of the fiber


def test_sky_throughput_check_compares_arms_and_star_colors():
    m = load("check_sky_throughput")
    rng = np.random.default_rng(13)
    n = 300
    truth = np.exp(rng.normal(0, 0.08, n))
    green = {s: ("OBJECT", truth[s] * (1 + rng.normal(0, 0.01)), 0.01) for s in range(n)}
    red = {s: ("OBJECT", truth[s] * (1 + rng.normal(0, 0.02)), 0.02) for s in range(n)}
    red[5] = ("SIMCAL", 1.0, 0.01)
    green[7] = ("OBJECT", 1.0, 0.2)  # a large error: not used
    count, scatter, formal, spread, corr = m.arm_ratio(red, green)
    assert count == n - 2 and scatter == pytest.approx(np.hypot(0.01, 0.02), rel=0.25)
    assert formal == pytest.approx(scatter, rel=0.3) and spread == pytest.approx(0.08, rel=0.25) and corr > 0.9
    assert m.arm_ratio({k: v for k, v in list(red.items())[:10]}, green) is None
    # Stars: a blue arm without the throughput makes the color follow the throughput of the fiber.
    stars = [dict(night="n", frame="f", spectrograph="X", slit=str(s), g="15.0", noise="0.01", rms="0.05", arms="3",
                  color=str(-1.15 * np.log(truth[s]) + rng.normal(0, 0.02))) for s in range(10, 110)]
    stars.append(dict(night="n", frame="f", spectrograph="X", slit="7", g="15.0", noise="0.01", rms="0.05", arms="3",
                      color="3.0"))
    tables = {("n", "f", "X", "GREEN"): green, ("n", "f", "X", "RED"): red}
    color, throughput = m.star_colors(stars, tables)
    assert len(color) == 100 and np.polyfit(throughput, color, 1)[0] == pytest.approx(-1.15, abs=0.1)


def test_sky_throughput_check_gives_the_table_against_the_field_radius(tmp_path):
    from astropy.io import fits

    m = load("check_sky_throughput")
    rng = np.random.default_rng(4)
    n, ny = 400, 50
    radius = 1.28 * np.sqrt(rng.uniform(0, 1, n))
    angle = rng.uniform(0, 2 * np.pi, n)
    dec0 = -40.0
    ra = 10.0 + radius * np.cos(angle) / np.cos(np.radians(dec0))
    dec = dec0 + radius * np.sin(angle)
    truth = 0.97 + 0.03 * radius**2 + 0.08 * radius**10
    applied = np.where(radius > 1.15, 1.03, truth)  # the fibers at the edge got the mean of the field
    kind = np.where(np.arange(n) % 4 == 0, "SKY", "OBJECT")
    sky = np.full((n, ny), 100.0) * (truth / applied)[:, None] ** 0  # the subtracted sky model of each fiber
    left = (truth / applied - 1)[:, None] * 100.0 * np.ones((1, ny))  # sky that stays where the applied value is low
    table = fits.BinTableHDU.from_columns(
        [fits.Column("ORDER", "J", array=np.arange(1, n + 1)), fits.Column("TYPE", "8A", array=kind),
         fits.Column("RA", "D", array=ra), fits.Column("DEC", "D", array=dec),
         fits.Column("SKY_SCALE", "D", array=truth), fits.Column("SKY_SCALE_APPLIED", "D", array=applied),
         fits.Column("SKY_SCALE_PROFILE", "D", array=truth)], name="ORDERS")
    header = fits.Header({"RA": 10.0, "DEC": dec0})
    fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(left, name="FLUX"), fits.ImageHDU(sky, name="SKY"),
                  table]).writeto(tmp_path / "LRA_RED_x_fibers.fits")
    rows = m.radial_rows([tmp_path / "LRA_RED_x_fibers.fits"])
    assert rows.shape == (n, 6) and np.allclose(rows[:, 0], radius, atol=1e-6)
    parts = m.radial_table(rows)
    assert len(parts) == len(m.RADII) - 1 and sum(p["sky_fibers"] + p["target_fibers"] for p in parts) == n
    inner, outer = parts[0], parts[-1]
    assert inner["sky_left"] == pytest.approx(0.0, abs=1e-9) and inner["sky_applied"] == inner["sky_measured"]
    assert outer["target_applied"] == 1.03 and outer["target_measured"] > 1.3 and outer["profile"] > 1.3
    assert outer["sky_left"] == pytest.approx(outer["sky_measured"] / 1.03 - 1, rel=0.1)

    # The sky that stays against wavelength: a slope along the arm in the fibers at the field edge.
    ny = 2000
    wave = np.tile(np.linspace(7000.0, 9400.0, ny), (n, 1))
    slope = np.where(radius > 1.15, -0.03, 0.0)[:, None] * (wave - 8200.0) / 1000.0
    sky = np.full((n, ny), 200.0)
    fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(wave, name="WAVE"),
                  fits.ImageHDU(sky * slope, name="FLUX"), fits.ImageHDU(sky, name="SKY"),
                  table]).writeto(tmp_path / "LRA_RED_y_fibers.fits")
    edges, rows = m.wavelength_rows([tmp_path / "LRA_RED_y_fibers.fits"])
    assert len(edges) == m.PARTS + 1 and rows.shape == (int((kind == "SKY").sum()), m.PARTS + 1)
    parts = m.wavelength_table(rows)
    assert len(parts) == m.PARTS and [len(p["left"]) for p in parts] == [len(m.EDGE_GROUPS)] * m.PARTS
    assert parts[0]["left"][0] == 0.0 and parts[-1]["left"][0] == 0.0  # the inner field
    assert (parts[0]["left"][-1], parts[-1]["left"][-1]) == pytest.approx((3.15, -3.15), abs=0.05)
    assert sum(parts[0]["fibers"]) <= rows.shape[0] and parts[0]["fibers"][-1] >= m.MIN_FIBERS


def test_telluric_zero_summary_and_band_coverage():
    m = load("measure_telluric_zero")
    rng = np.random.default_rng(14)
    rows = [(f"n/e{e}", 0.4 + 0.1 * e + rng.normal(0, 0.3), 0.3) for e in range(4) for _ in range(40)]
    rows += [("n/few", 9.0, 0.3)] * 2  # an exposure with two spectra gives no exposure median
    s = m.summarize(rows)
    assert s["spectra"] == 162 and s["median_kms"] == pytest.approx(0.55, abs=0.12)
    assert s["robust_scatter_kms"] == pytest.approx(0.33, abs=0.08) and s["exposures"]["n"] == 4
    assert s["exposures"]["min_kms"] == pytest.approx(0.4, abs=0.15)
    assert s["exposures"]["max_kms"] == pytest.approx(0.7, abs=0.15)
    assert m.summarize([]) == dict(spectra=0)
    wave = np.linspace(6899.0, 9500.0, 100)
    assert m.covered("A", wave) and m.covered("W", wave) and not m.covered("B", wave)
    assert not m.covered("A", np.full(10, np.nan))


def test_telluric_zero_fit_recovers_a_shift_with_another_depth_and_resolution():
    """A band with a deeper column and a lower resolving power than the start values: the fit gives the shift."""
    from scipy.ndimage import gaussian_filter1d

    m = load("measure_telluric_zero")
    rng = np.random.default_rng(15)
    tw, trans = m.resolved_template("A")
    step = np.median(np.diff(np.log(tw)))
    values = []
    for shift in (0.7, -1.2):
        resolution = 5600.0
        observed = gaussian_filter1d(trans**1.8, 1 / (resolution * 2.3548 * step))
        wave = np.arange(7560.0, 7730.0, 0.42)
        level = 4.0e6 * (1 + 2e-4 * (wave - 7650.0))
        flux = level * np.interp(wave / (1 + shift / m.C_KMS), tw, observed)
        err = np.sqrt(np.clip(flux, 100, None))
        fit = m.fit_transmission(wave, flux + rng.normal(0, 1, len(wave)) * err, err, tw, trans, 6500.0,
                                 m.TELLURIC_BANDS["A"], vmax=m.VMAX)
        assert fit is not None and fit.resolution == pytest.approx(resolution, rel=0.05)
        assert fit.column_scale == pytest.approx(1.8, rel=0.15)
        values.append((fit.velocity - shift) / fit.error)
        assert abs(fit.velocity - shift) < 0.08
    assert np.max(np.abs(values)) < 4


def test_spectrum_figure_divides_out_the_dichroic_edges_and_uses_the_package_style():
    from types import SimpleNamespace

    m = load("plot_spectra")
    assert m.dichroic_ends("LRA_BLUE") == (False, True) and m.dichroic_ends("LRA_GREEN") == (True, True)
    assert m.dichroic_ends("LRB_RED") == (True, False) and m.dichroic_ends("HR_GREEN") == (False, False)
    # A lamp spectrum with two dichroic edges and a broad dip of the lamp in the middle.
    ny = 3000
    rows = np.arange(ny, dtype=float)
    efficiency = 1 / (1 + np.exp(-(rows - 150) / 25)) / (1 + np.exp((rows - 2850) / 25))
    lamp = 3.0e4 * efficiency * (1 - 0.3 * np.exp(-0.5 * ((rows - 1500) / 80) ** 2))
    edge = m.edge_function(lamp, True, True)
    assert np.all(edge[400:2600] == 1.0)  # the dip of the lamp is not an edge
    assert edge[100] == pytest.approx(efficiency[100] / 0.9, rel=0.05) and edge[2950] < 0.05
    assert np.max(np.abs(np.diff(edge))) < 0.02  # continuous at the plateau
    assert np.all(m.edge_function(lamp, False, False) == 1.0) and np.all(m.edge_function(lamp, True, False)[2000:] == 1)
    # Three stars in two arms: one panel per product, the brightest star at the top.
    rng = np.random.default_rng(16)
    nf = 6
    wave = np.tile(5300.0 + 0.65 * rows, (nf, 1))
    level = np.array([50.0, 4000.0, 900.0, 2500.0, 10.0, 6000.0])[:, None]
    line = 1 - 0.6 * np.exp(-0.5 * ((wave - 6564.61) / 1.5) ** 2)
    flux = level * efficiency[None, :] * line + rng.normal(0, 1, (nf, ny)) * np.sqrt(level * efficiency[None, :] + 9)
    table = dict(type=np.array(["OBJECT"] * 5 + ["SKY"]), quality=np.array([0, 0, 0, 8, 0, 0]),
                 name=np.array([f"star{i}" for i in range(nf)]))
    sp = SimpleNamespace(wave=wave, flux=flux, err=np.sqrt(level * efficiency[None, :] + 9), order_table=table)
    assert m.bright_targets(sp, 3, 20.0) == ["star1", "star2"]  # star3 has a fatal flag, star5 is a sky fiber
    lamps = np.tile(lamp, (nf, 1))
    fig, names = m.figure([sp, sp], stars=3, min_snr=5.0, lamps=[lamps, None], ends=[(True, True), (False, False)])
    assert names == ["star1", "star2", "star0"] and len(fig.axes) == 2
    top, bottom = fig.axes
    assert len(top.lines) >= 3 and top.get_ylabel() == "flux + offset" and "wavelength" in bottom.get_xlabel()
    x, y = top.lines[0].get_data()  # the brightest star, shifted by two offsets; flat up to the edge
    inner = (x > 5390) & (x < 5450)  # on the edge: the efficiency is 0.4 to 0.95 here
    assert np.nanmedian(y[inner]) == pytest.approx(1 + 2 * m.OFFSET, abs=0.1)
    assert top.get_xlim()[0] < bottom.get_xlim()[0] + 30  # with the edge function the panel starts at the edge
    assert top.xaxis.get_ticklabels()[0].get_fontfamily() == ["serif"]


def test_snr_comparison_helpers():
    m = load("measure_snr_etc")
    # Two templates nearest in color, interpolated; outside the range the end values.
    values = [np.array([10.0 * (i + 1)]) for i in range(len(m.TEMPLATES))]
    assert m.interpolate_color(0.39, values)[0] == pytest.approx(15.0)
    assert m.interpolate_color(-0.5, values)[0] == 10.0 and m.interpolate_color(3.0, values)[0] == 50.0
    header = {"HIERARCH ESO TEL AIRM START": 1.1, "HIERARCH ESO TEL AIRM END": 1.3}
    assert m.mean_header(header, "TEL AIRM") == pytest.approx(1.2)
    assert np.isnan(m.mean_header({}, "TEL AIRM"))
    rng = np.random.default_rng(17)
    rows = [dict(night="n", frame=f"f{e}", snr=float(s), ratio=0.9 + 0.02 * e + rng.normal(0, 0.05),
                 target_ratio=0.8, sky_ratio=1.3) for e in range(5) for s in rng.uniform(4, 60, 30)]
    rows += [dict(night="n", frame="few", snr=20.0, ratio=3.0, target_ratio=0.8, sky_ratio=1.3)] * 3
    s = m.summarize(rows)
    assert s["stars"]["n"] == 153 and s["stars"]["median"] == pytest.approx(0.94, abs=0.03)
    assert s["exposures"]["n"] == 5 and s["exposures"]["fraction_in_0_8_1_2"] == 1.0  # three stars: no median
    assert s["exposures"]["min"] == pytest.approx(0.90, abs=0.03) and s["snr_10_30"]["n"] > 30
    assert s["target_counts"]["median"] == 0.8 and s["sky_counts"]["median"] == 1.3
    assert s["seeing_0_0.6"] == dict(n=0)  # rows without a seeing value are in no bin
    # The counts in bins of the seeing: stars with S/N above 10 only, with the image size of the guide star.
    rows = [dict(night="n", frame="a", snr=20.0, ratio=0.9, target_ratio=0.7, sky_ratio=1.0, seeing=0.5,
                 guide_fwhm=1.1)] * 12
    rows += [dict(night="n", frame="b", snr=20.0, ratio=1.0, target_ratio=1.0, sky_ratio=1.0, seeing=1.3,
                  guide_fwhm=1.4)] * 8
    rows += [dict(night="n", frame="b", snr=5.0, ratio=1.0, target_ratio=3.0, sky_ratio=1.0, seeing=1.3,
                  guide_fwhm=1.4)] * 4
    s = m.summarize(rows)
    assert s["seeing_0_0.6"]["n"] == 12 and s["seeing_0_0.6"]["median"] == 0.7
    assert s["seeing_0_0.6"]["guide_fwhm"] == 1.1 and s["seeing_0.6_0.8"] == dict(n=0)
    assert s["seeing_1.1_inf"]["n"] == 8 and s["seeing_1.1_inf"]["median"] == 1.0
    assert set(m.arm_summaries([dict(r, arm="X_BLUE") for r in rows])) == {"X_BLUE"}
    s = m.summarize([dict(r, bp_rp=0.7 if r["seeing"] < 1 else 1.3) for r in rows])
    assert s["color_0.6_0.9"]["median"] == 0.7 and s["color_1.2_1.6"]["n"] == 8 and s["color_1.6_inf"] == dict(n=0)


def test_box_sum_counts_pixel_fractions_and_isolated_stars():
    m = load("check_box_extraction")
    image = np.ones((4, 40))
    centers = np.array([10.0, 10.3, 1.0, 20.5])
    box = m.box_sum(image, centers, half_width=3.5)
    assert box[0] == pytest.approx(7.0) and box[1] == pytest.approx(7.0) and np.isnan(box[2])
    assert box[3] == pytest.approx(7.0)
    # A Gaussian profile: the box of +-3.5 pixels has its light for any position of the center in a pixel.
    x = np.arange(40.0)
    for center in (15.0, 15.25, 15.5):
        profile = np.exp(-0.5 * ((x - center) / 1.25) ** 2) / (1.25 * np.sqrt(2 * np.pi))
        assert m.box_sum(profile[None, :], np.array([center]))[0] == pytest.approx(1.0, abs=0.012)
    counts = np.array([10.0, 20.0, 5000.0, 30.0, 40.0, 9000.0, 4000.0, 10.0, 10.0, 7000.0, 5.0, 5.0])
    kind = np.array(["OBJECT"] * 12)
    kind[9] = "SKY"
    assert m.isolated_bright(counts, kind, 5, limit=0.03) == [2]  # 5 and 6 are neighbors, 9 is a sky fiber


def test_velocity_error_model_recovers_scale_and_floor_and_passes_on_other_nights():
    m = load("measure_velocities")
    rng = np.random.default_rng(18)
    pairs_by_night = {}
    for night in ("a", "b", "c"):
        fit = rng.uniform(0.03, 0.6, (400, 2))  # the fit errors of the two exposures
        comb = np.full((400, 2), 0.04)
        sigma = np.sqrt(1.4**2 * (fit**2).sum(axis=1) + 2 * 0.08**2 + (comb**2).sum(axis=1))
        dv = rng.normal(0, 1, 400) * sigma
        pairs_by_night[night] = [(d, f[0], f[1], c[0], c[1]) for d, f, c in zip(dv, fit, comb)]
    out = m.error_model(pairs_by_night)
    assert out["pairs"] == 1200 and out["scale"] == pytest.approx(1.4, abs=0.15)
    assert out["floor_kms"] == pytest.approx(0.08, abs=0.04)
    assert out["normalized_sigma"] == pytest.approx(1.0, abs=0.06)
    assert out["normalized_sigma_cv"] == pytest.approx(1.0, abs=0.08) and out["pairs_cv"] == 1200
    # With the errors of the fit alone the same pairs fail.
    p = np.array([q for v in pairs_by_night.values() for q in v])
    assert m.robust_sigma(p[:, 0] / m.pair_sigma(p, 1.0, 0.0)) > 1.3
    assert m.error_model({"a": pairs_by_night["a"][:10]})["scale"] is None


def test_compare_products_finds_one_changed_value_and_treats_nan_as_equal(tmp_path):
    from astropy.io import fits

    cp = load("compare_products")

    def product(directory, name, flux, quality):
        directory.mkdir(exist_ok=True)
        table = fits.BinTableHDU.from_columns([fits.Column("QUALITY", "J", array=quality),
                                               fits.Column("sky_scale", "D", array=[1.0, np.nan])], name="ORDERS")
        header = fits.Header({"DATE": directory.name})  # a header difference does not count
        fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(flux, name="FLUX"), table]).writeto(
            directory / name)

    flux = np.array([[1.0, np.nan, 3.0], [4.0, 5.0, 6.0]])
    for d in ("a", "b", "c"):
        product(tmp_path / d, "LRA_GREEN_x_fibers.fits", flux, [0, 4])
    product(tmp_path / "a", "LRA_RED_x_fibers.fits", flux, [0, 4])
    changed = flux.copy()
    changed[1, 2] += 1e-12
    product(tmp_path / "b", "LRA_RED_x_fibers.fits", changed, [0, 5])
    same = cp.compare_directories(tmp_path / "a", tmp_path / "c", "LRA_GREEN*_fibers.fits")
    assert same["files"] == 1 and same["identical"] == 1 and not same["different"] and not same["missing"]
    r = cp.compare_directories(tmp_path / "a", tmp_path / "b")
    assert r["files"] == 2 and r["identical"] == 1 and not r["missing"]
    found = {(d["extension"], d["column"]): d for d in r["different"]["LRA_RED_x_fibers.fits"]}
    assert set(found) == {("FLUX", None), ("ORDERS", "QUALITY")}
    assert found[("FLUX", None)]["different"] == 1 and 0 < found[("FLUX", None)]["largest"] < 2e-12
    assert cp.compare_directories(tmp_path / "a", tmp_path / "c")["missing"] == ["LRA_RED_x_fibers.fits"]
    assert cp.array_difference(np.array([np.nan, 1.0]), np.array([2.0, 1.0])) == (1, None)


def test_velocity_region_helpers_and_the_wavelength_range_of_the_fit():
    m = load("check_velocity_regions")
    assert m.parse_region("8400-8750") == (8400.0, 8750.0, True)
    assert m.parse_region("!8400-8750") == (8400.0, 8750.0, False)
    with pytest.raises(ValueError):
        m.parse_region("8750-8400")
    assert m.parse_template("4800/2.5/-0.5") == (4800, 2.5, -0.5)
    o = m.offset([1.0, 1.2, 0.8, 1.1, 0.9, 40.0, np.nan])
    assert o["n"] == 5 and o["median"] == 1.0 and o["error"] > 0
    assert m.offset([1.0, 2.0]) == dict(n=2)
    # The fit with a wavelength range: a spectrum whose two halves have different velocities.
    mv = m.mv
    rng = np.random.default_rng(5)
    tw = np.linspace(6000.0, 7000.0, 40000)
    centers = rng.uniform(6020.0, 6980.0, 120)
    tf = 1.0 - sum(0.4 * np.exp(-0.5 * ((tw - c) / 0.4) ** 2) for c in centers)
    w = np.linspace(6010.0, 6990.0, 3000)
    blue = w < 6500.0
    flux = np.where(blue, np.interp(w / (1 + 20.0 / mv.C_KMS), tw, tf), np.interp(w / (1 + 50.0 / mv.C_KMS), tw, tf))
    flux = 1000.0 * flux + rng.normal(0, 3.0, len(w))
    err = np.full(len(w), 3.0)
    templates = [(5000, tw, tf)]
    v_blue = mv.fiber_velocity(w, flux, err, templates, wave_range=(6000.0, 6500.0), min_pixels=300)[0]
    v_red = mv.fiber_velocity(w, flux, err, templates, wave_range=(6000.0, 6500.0, False), min_pixels=300)[0]
    assert v_blue == pytest.approx(20.0, abs=1.0) and v_red == pytest.approx(50.0, abs=1.0)
    assert np.isnan(mv.fiber_velocity(w, flux, err, templates, wave_range=(100.0, 200.0))[0])


def test_sky_line_window_offset_recovers_a_shift_and_a_tilt():
    m = load("check_sky_line_regions")
    rng = np.random.default_rng(8)
    wave = np.linspace(8000.0, 8400.0, 1000)
    lines = np.sort(rng.uniform(8010.0, 8390.0, 25))
    strength = rng.uniform(0.5, 3.0, 25)
    resolution = 7000.0
    sigma = 8200.0 / resolution / 2.3548
    for shift in (-3.0, 0.0, 2.5):
        spectrum = 50.0 + m.line_model(wave, lines * (1 + shift / m.C_KMS), strength * 100.0, sigma)
        spectrum += rng.normal(0, 1.0, len(wave))
        v, peak = m.window_offset(wave, spectrum, lines, strength, resolution)
        assert v == pytest.approx(shift, abs=0.15) and peak > 0.95
    # No lines, too few pixels, or a shift beyond the range: no value.
    assert np.isnan(m.window_offset(wave, np.full(len(wave), 50.0), lines[:0], strength[:0], resolution)[0])
    assert np.isnan(m.window_offset(wave[:20], spectrum[:20], lines, strength, resolution)[0])
    far = 50.0 + m.line_model(wave, lines * (1 + 30.0 / m.C_KMS), strength * 100.0, sigma)
    assert np.isnan(m.window_offset(wave, far, lines[:1], strength[:1], resolution)[0])
    assert m.slope([7000.0, 8000.0, 9000.0], [1.0, 0.2, -0.6]) == pytest.approx(-0.8, abs=1e-6)
    assert np.isnan(m.slope([7000.0], [1.0]))
    assert m.robust([1.0, 2.0]) == dict(n=2) and m.robust([1.0, 1.1, 0.9, 1.0, 1.0, np.nan])["n"] == 5


def test_comb_scales_of_two_spectrographs_give_their_offset_and_tilt():
    """Two line lists of one comb with a zero point and a tilt between them give both; other lines do not match."""
    m = load("check_comb_scales")
    rng = np.random.default_rng(4)
    truth = np.sort(2 * 2.83e6 / np.arange(620, 1070))  # Angstrom: a gap of 0.283 mm, 5290 to 9130 A
    offset, tilt = 1.3, -0.7  # km/s, km/s per 1000 A
    v = offset + tilt * (truth - truth.mean()) / 1000.0
    a = truth * (1 + (v + rng.normal(0, 0.05, len(truth))) / m.C_KMS)
    r = m.compare(a, truth)
    assert r["n"] > 400 and r["slope"] == pytest.approx(tilt, abs=0.05) and r["rms"] < 0.08
    assert np.median(r["medians"]) == pytest.approx(offset, abs=0.25) and len(r["centers"]) == 8
    assert r["medians"][0] > r["medians"][-1]
    # A list moved by half a line spacing has no matches; too few common lines give no slope.
    half = truth[:-1] + 0.5 * np.diff(truth)
    assert len(m.match_lines(half, truth)[0]) == 0 and "slope" not in m.compare(a[:10], truth)


def test_guide_star_seeing_moves_to_the_zenith():
    """The image size of the guide star at the zenith is its FWHM times airmass^-0.6; missing values give NaN."""
    m = load("measure_snr_etc")
    assert m.zenith_seeing(1.2, 1.0) == pytest.approx(1.2)
    assert m.zenith_seeing(1.2, 1.5) == pytest.approx(1.2 * 1.5**-0.6)
    assert np.isnan(m.zenith_seeing(np.nan, 1.2)) and np.isnan(m.zenith_seeing(0.0, 1.2))
    assert np.isnan(m.zenith_seeing(1.2, np.nan))


def test_template_library_gives_templates_at_the_resolving_power_of_the_arm(tmp_path):
    """A library of synthetic spectra gives one template per spectrum, with its labels and the chosen continuum."""
    from types import SimpleNamespace

    build = load("build_template_library")
    mv = load("measure_velocities")
    assert len(build.GRID) > 40 and build.parse_labels("4750/2.5/-0.5") == (4750.0, 2.5, -0.5)
    assert build.alpha_enhancement(0.0) == 0.0 and build.alpha_enhancement(-2.0) == 0.4
    assert build.microturbulence(5800, 4.4) == 1.0 and build.microturbulence(4000, 1.0) == 2.0
    air = np.array([5000.0, 8542.09])
    assert build.air_to_vacuum(air) == pytest.approx([5001.394, 8544.44], abs=0.01)
    # Two parts of a grid: narrow lines, and one wide line on a sloped pseudo-continuum.
    wave = np.exp(np.arange(np.log(6000.0), np.log(6800.0), 1 / 300000.0))
    narrow = 1 - 0.5 * np.exp(-0.5 * ((wave[None, :] - np.array([6300.0, 6500.0])[:, None]) / 0.05) ** 2).sum(axis=0)
    wide = 1 - 0.6 / (1 + ((wave - 6564.6) / 8.0) ** 2)
    for i, flux in enumerate((narrow, wide)):
        np.savez(tmp_path / f"part{i}.npz", wave=wave, flux=flux[None, :].astype(np.float32),
                 teff=np.array([[5000.0], [9000.0]][i]), logg=np.array([[2.5], [4.0]][i]),
                 feh=np.array([[-0.5], [0.0]][i]), alpha=np.zeros(1), vmic=np.ones(1), meta="{}")
    build.merge([tmp_path / "part1.npz", tmp_path / "part0.npz"], tmp_path / "library.npz")
    arm = SimpleNamespace(name="TEST", wave_range=(6100.0, 6700.0), resolution=6500.0)
    templates, labels = mv.library_templates(tmp_path / "library.npz", arm, continuum="model")
    assert labels == {0: (5000.0, 2.5, -0.5), 1: (9000.0, 4.0, 0.0)} and [t[0] for t in templates] == [0, 1]
    _, tw, tf = templates[0]
    line = (tw > 6299) & (tw < 6301)
    assert tw[0] < 6090 and tw[-1] > 6710 and 0.93 < tf[line].min() < 0.97  # 0.125 A of area in a line of 1 A
    # The continuum of the model keeps the wings of the wide line; the running maximum of 6 A removes them.
    wing = (templates[1][1] > 6585) & (templates[1][1] < 6590)
    flat, _ = mv.library_templates(tmp_path / "library.npz", arm, continuum="template")
    assert np.median(templates[1][2][wing]) < 0.95 < 0.97 < np.median(flat[1][2][wing])
    with pytest.raises(ValueError):
        mv.library_templates(tmp_path / "library.npz", SimpleNamespace(name="X", wave_range=(4000.0, 5000.0),
                                                                        resolution=6500.0))


def test_forward_velocity_measures_a_star_with_wide_lines():
    """Template times a smooth continuum: wide Balmer lines on a sloped continuum give the velocity and its error."""
    mv = load("measure_velocities")
    rng = np.random.default_rng(6)
    tw = np.exp(np.arange(np.log(3900.0), np.log(5600.0), 1 / 200000.0))
    tf = np.ones_like(tw)
    for center in (4102.9, 4341.7, 4862.7):
        tf -= 0.5 / (1 + ((tw - center) / 6.0) ** 2) + 0.2 * np.exp(-0.5 * ((tw - center) / 0.5) ** 2)
    w = np.linspace(3950.0, 5550.0, 6000)
    truth = 37.0
    continuum = 800.0 * (1 + 0.3 * (w - 4750.0) / 800.0 + 0.1 * ((w - 4750.0) / 800.0) ** 2)
    model = continuum * np.interp(w / (1 + truth / mv.C_KMS), tw, tf)
    err = np.sqrt(model + 100.0)
    clean = np.ones(len(w), bool)
    values = []
    for _ in range(40):
        flux = model + rng.normal(0, 1, len(w)) * err
        flux[rng.integers(0, len(w), 3)] += 2000.0  # cosmic rays
        values.append(mv.forward_velocity(w, flux, err, clean, tw, tf, truth + rng.normal(0, 8)))
    v, e, chi2 = np.array(values).T
    assert abs(v.mean() - truth) < 3 * v.std() / np.sqrt(len(v)) + 0.1
    assert v.std() == pytest.approx(np.median(e), rel=0.35) and 0.9 < np.median(chi2) < 1.1
    # No velocity if the minimum is at the end of the scan, or without a start velocity.
    assert np.isnan(mv.forward_velocity(w, model, err, clean, tw, tf, truth + 300.0)[0])
    assert np.isnan(mv.forward_velocity(w, model, err, clean, tw, tf, np.nan)[0])
    # The complete measurement: the correlation gives the start, the forward fit the velocity and its error.
    flux = model + rng.normal(0, 1, len(w)) * err
    out = mv.fiber_velocity(w, flux, err, [(0, tw, tf)], forward=True)
    assert len(out) == 6 and abs(out[0] - truth) < 4 * out[1] + 0.2 and out[3] == 0 and 0.8 < out[5] < 1.2
    assert len(mv.fiber_velocity(w, flux, err, [(0, tw, tf)])) == 5


def test_forward_velocity_of_a_hot_star_does_not_use_the_hydrogen_lines():
    """A hot template: the hydrogen lines have no weight, and a spectrum without another line has no velocity."""
    mv = load("measure_velocities")
    rng = np.random.default_rng(8)
    w = np.linspace(3950.0, 5550.0, 6000)
    free = mv.hydrogen_free_pixels(w)
    assert not free[np.argmin(np.abs(w - 4341.68))] and not free[np.argmin(np.abs(w - 4833.0))]
    assert free[np.argmin(np.abs(w - 4500.0))] and free[np.argmin(np.abs(w - 4894.0))]
    assert mv.hydrogen_free_pixels(w, 600.0)[np.argmin(np.abs(w - 4833.0))]  # the mask moves with the star
    balmer = (4102.89, 4341.68, 4862.68)
    metals = (4045.0, 4227.0, 4233.0, 4481.0, 4550.0, 4584.0, 4924.0, 5018.0, 5169.0)
    tw = np.exp(np.arange(np.log(3900.0), np.log(5600.0), 1 / 200000.0))

    def spectrum(wave, v_metals, v_balmer, depth=0.08):
        f = np.ones_like(wave)
        for center in balmer:  # wide wings and a core
            x = wave / (1 + v_balmer / mv.C_KMS) - center
            f -= 0.45 / (1 + (x / 6.0) ** 2) + 0.25 * np.exp(-0.5 * x**2)
        for center in metals:
            f -= depth * np.exp(-0.5 * ((wave / (1 + v_metals / mv.C_KMS) - center) / 0.5) ** 2)
        return f

    tf = spectrum(tw, 0.0, 0.0)
    truth = -22.0
    continuum = 2500.0 * (1 + 0.2 * (w - 4750.0) / 800.0)
    # The hydrogen lines of this star do not follow the template: they are 25 km/s off its few and weak other lines.
    model = continuum * spectrum(w, truth, truth + 25.0)
    err = np.sqrt(model + 100.0)
    masked, plain = [], []
    for _ in range(16):
        flux = model + rng.normal(0, 1, len(w)) * err
        masked.append(mv.fiber_velocity(w, flux, err, [(0, tw, tf)], forward=True, hot={0})[:2])
        plain.append(mv.fiber_velocity(w, flux, err, [(0, tw, tf)], forward=True)[0])
    v, e = np.array(masked).T
    assert abs(v.mean() - truth) < 3 * np.median(e) / np.sqrt(len(v)) + 0.2
    assert v.std() == pytest.approx(np.median(e), rel=0.6)
    assert np.mean(plain) - truth > 10.0  # with the hydrogen lines, the velocity follows them
    # A spectrum with hydrogen lines only (a white dwarf): no velocity from a hot template.
    white_dwarf = continuum * spectrum(w, truth, truth, depth=0.0)
    flux = white_dwarf + rng.normal(0, 1, len(w)) * np.sqrt(white_dwarf + 100.0)
    assert np.isnan(mv.fiber_velocity(w, flux, np.sqrt(white_dwarf + 100.0), [(0, tw, tf)], forward=True, hot={0})[0])
    # The detection threshold: lines that lower chi^2 by about 9 give a velocity only with a threshold below it.
    faint = continuum * spectrum(w, truth, truth)
    pixels = mv.hydrogen_free_pixels(w, truth)
    lines = (continuum * (spectrum(w, truth, truth, depth=0.0) - spectrum(w, truth, truth)))[pixels]
    big = np.full(len(w), np.sqrt(np.sum(lines**2) / 9.0))  # large errors: the lines are 3 sigma together
    fit = dict(knot_spacing=mv.HOT_KNOT_SPACING)
    assert mv.forward_velocity(w, faint, big, pixels, tw, tf, truth + 3.0, **fit)[0] == pytest.approx(truth, abs=0.5)
    assert np.isnan(mv.forward_velocity(w, faint, big, pixels, tw, tf, truth + 3.0, min_detection=25.0, **fit)[0])
    assert np.isfinite(mv.forward_velocity(w, faint, big, pixels, tw, tf, truth + 3.0, min_detection=4.0, **fit)[0])


def test_velocity_method_names_the_templates_and_the_fit():
    """The summary says which templates and which method gave the velocities."""
    mv = load("measure_velocities")
    phoenix = [dict(feh="0.0", chi2=""), dict(feh="0.0", chi2="")]
    assert mv.velocity_method(phoenix) == dict(templates="PHOENIX set", fit="correlation")
    library = [dict(feh="-1.0", chi2="1.2"), dict(feh="0.0", chi2="0.9")]
    assert mv.velocity_method(library) == dict(templates="library of synthetic spectra",
                                               fit="fit of template times continuum")
    assert mv.velocity_method([dict(rv="1")]) == dict(templates="PHOENIX set", fit="correlation")  # an old table


def test_flux_repeats_separate_the_error_of_the_star_from_the_error_of_the_observation():
    """Two observations of one star share the error of its reference; the difference has the errors of the two."""
    m = load("check_flux_repeats")
    rng = np.random.default_rng(9)
    nsample, nstar = 120, 60
    arm = np.repeat(np.arange(3), nsample // 3)
    star = rng.normal(0, 0.03, (nstar, nsample)) + np.repeat(rng.normal(0, 0.02, (nstar, 3)), nsample // 3, axis=1)
    residual, name, spec, night, slit = [], [], [], [], []
    for k in range(nstar):
        for obs in range(2):  # the two spectrographs: nothing in common but the star
            residual.append(star[k] + rng.normal(0, 0.01, nsample) + 0.4 * obs)  # and another gray value
            name.append(f"s{k}"), spec.append(("LRA", "LRB")[obs]), night.append("n1"), slit.append(10 * k + obs)
    residual = np.array(residual)
    residual[3, :50] = np.nan  # missing samples in one curve
    out = m.summarize(residual, np.full(residual.shape, 0.03**2 + 0.01**2), arm, np.array(name), np.array(spec),
                      np.array(night), np.array(slit), np.ones(len(name), bool))
    r = out["other spectrograph"]
    assert r["pairs"] == nstar and out["same fiber"] == dict(pairs=0)
    assert r["change"] == pytest.approx(0.01 / np.sqrt(2), rel=0.15)  # half the difference of two errors of 1%
    assert r["repeat"] == pytest.approx(np.hypot(0.03, 0.02 * np.sqrt(2 / 3)), rel=0.2) and r["correlation"] > 0.85
    assert r["step_repeat"] > 5 * r["step_change"] and r["noise"] == pytest.approx(np.hypot(0.03, 0.01), rel=0.01)
    assert m.pair_group(("LRA", "n1", 5), ("LRA", "n1", 5)) == "same fiber"
    assert m.pair_group(("LRA", "n1", 5), ("LRA", "n1", 6)) == "other fiber"
    assert m.pair_group(("LRA", "n1", 5), ("LRA", "n2", 5)) == "other night"
    assert m.pair_parts(np.full(nsample, np.nan), residual[0], arm) is None


def test_regression_check_accepts_identical_products_and_small_numerical_differences(tmp_path):
    from astropy.io import fits

    cr = load("check_regression")
    rng = np.random.default_rng(2)
    flux = rng.normal(1000.0, 30.0, (3, 200))
    flux[1, :20] = np.nan

    def product(directory, name, flux, chi2=1.02, date="a"):
        directory.mkdir(exist_ok=True)
        table = fits.BinTableHDU.from_columns([fits.Column("ORDER", "J", array=[1, 2, 3]),
                                               fits.Column("TYPE", "8A", array=["OBJECT", "OBJECT", "SKY"])],
                                              name="ORDERS")
        header = fits.Header({"DATE": date})  # a header value that is not a QC value does not count
        header["HIERARCH SF SKY_CHI2_CV"], header["HIERARCH SF DRIFT_APPLIED_KMS"] = chi2, -1.25
        wave = np.tile(np.linspace(5000.0, 5100.0, 200), (3, 1))
        fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(wave, name="WAVE"),
                      fits.ImageHDU(flux.astype(np.float32), name="FLUX"),
                      fits.ImageHDU(np.full(flux.shape, 30.0, np.float32), name="ERR"),
                      table]).writeto(directory / name)

    for name in ("LRA_GREEN_x_fibers.fits", "LRA_RED_x_fibers.fits"):
        product(tmp_path / "ref", name, flux)
    product(tmp_path / "ref", "LRA_RED_F_stack_fibers.fits", flux)  # a stack is not a product of the test
    reference = cr.summarize(tmp_path / "ref")
    assert set(reference) == {"LRA_GREEN_x_fibers.fits", "LRA_RED_x_fibers.fits"}
    values = reference["LRA_RED_x_fibers.fits"]["values"]
    assert values["valid"] == pytest.approx(580 / 600) and values["SKY_CHI2_CV"] == 1.02
    assert values["flux_median"] == pytest.approx(1000.0, abs=5.0) and values["err_median"] == 30.0
    # The same data with another header: identical.
    for name in reference:
        product(tmp_path / "same", name, flux, date="b")
    r = cr.check(cr.summarize(tmp_path / "same"), reference)
    assert r["passed"] and r["identical"] == 2 and r["within_tolerances"] == 0
    # A difference in the last bits: within the tolerances, and not identical.
    product(tmp_path / "bits", "LRA_GREEN_x_fibers.fits", flux)
    product(tmp_path / "bits", "LRA_RED_x_fibers.fits", flux * (1 + 3e-7))
    r = cr.check(cr.summarize(tmp_path / "bits"), reference)
    assert r["passed"] and r["identical"] == 1 and r["within_tolerances"] == 1
    assert not cr.check(cr.summarize(tmp_path / "bits"), reference, identical=True)["passed"]
    # A change of the results, a missing product and a new product.
    product(tmp_path / "bad", "LRA_GREEN_x_fibers.fits", flux * 1.01, chi2=1.10)
    product(tmp_path / "bad", "LRA_BLUE_x_fibers.fits", flux)
    r = cr.check(cr.summarize(tmp_path / "bad"), reference)
    assert not r["passed"] and r["missing"] == ["LRA_RED_x_fibers.fits"] and r["new"] == ["LRA_BLUE_x_fibers.fits"]
    assert set(r["outside"]["LRA_GREEN_x_fibers.fits"]) == {"flux_median", "SKY_CHI2_CV"}
    assert set(cr.environment()) == {"python", "machine", "numpy", "scipy", "numba", "astropy"}


def test_line_width_check_compares_the_calibration_with_isolated_sky_lines(tmp_path):
    import json

    from astropy.io import fits

    m = load("check_line_widths")
    lines = m.isolated_lines((5240.0, 7190.0), 0.327)
    assert np.min(np.abs(lines - 5578.89)) < 0.02 and np.min(np.abs(lines - 6302.05)) < 0.02  # [O I]: single lines
    assert not np.any(np.abs(lines - 5891.6) < 8.0)  # the sodium doublet is not isolated
    assert len(m.isolated_lines((3926.0, 4355.0), 0.07)) == 0  # no sky line in the blue arm of HRS
    # A night with 3 exposures: sky lines with a FWHM of 2.4 to 3.0 pixels along the slit, and a calibration that
    # is 4% too wide in all fibers.
    rng = np.random.default_rng(6)
    nf, ny = 60, 4000
    wave = np.tile(5400.0 + 0.327 * np.arange(ny), (nf, 1))
    truth = np.linspace(2.4, 3.0, nf)
    (tmp_path / "calib").mkdir()
    meta = json.dumps(dict(boot=dict(widths=dict(arc_fwhm_px=2.86, etalon_fwhm_px=0.93))))
    header = fits.Header({"ARM": "LRA_GREEN", "META": meta})
    fibers = fits.BinTableHDU.from_columns([fits.Column("FPS", "J", array=np.arange(1, nf + 1)),
                                            fits.Column("LSF_FWHM_PIX", "D", array=1.04 * truth)], name="FIBERS")
    fits.HDUList([fits.PrimaryHDU(header=header), fibers,
                  fits.ImageHDU(wave, name="WAVE")]).writeto(tmp_path / "calib" / "calib_LRA_GREEN.fits")
    kind = np.array(["SKY" if k % 2 == 0 else "OBJECT" for k in range(nf)])
    for frame in ("a", "b", "c"):
        sky = np.full((nf, ny), 80.0)
        for lam in lines:
            sky += 6000.0 * np.exp(-0.5 * ((wave - lam) / 0.327 / (truth[:, None] / 2.3548)) ** 2)
        err = np.sqrt(sky)
        flux = rng.normal(0.0, 1.0, sky.shape) * err  # the sky-subtracted spectrum of a sky fiber: noise
        table = fits.BinTableHDU.from_columns([fits.Column("ORDER", "J", array=np.arange(1, nf + 1)),
                                               fits.Column("TYPE", "8A", array=kind)], name="ORDERS")
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(wave, name="WAVE"), fits.ImageHDU(flux, name="FLUX"),
                      fits.ImageHDU(sky, name="SKY"), fits.ImageHDU(err, name="ERR"),
                      table]).writeto(tmp_path / f"LRA_GREEN_{frame}_fibers.fits")
    r = m.arm_report(tmp_path, "LRA_GREEN")
    assert r["fibers"] == nf and r["sky_fibers"] == 30 and r["arc_fwhm_px"] == 2.86
    assert r["ratio"] == pytest.approx(1 / 1.04, abs=0.01) and r["correlation"] > 0.95
    center = wave[0, ny // 2]
    assert r["resolving_power"]["median"] == pytest.approx(center / (1.04 * 2.7 * 0.327), rel=0.02)


def test_block_check_gives_the_values_of_one_product():
    from specforge.core.spectrum import EchelleSpectrum

    m = load("check_block")
    n, ny = 6, 40
    sky = np.full((n, ny), 200.0)
    flux = np.zeros((n, ny))
    flux[1] = 500.0
    flux[[0, 3]] = 4.0  # 2% of the sky stays in the two sky fibers
    table = dict(type=np.array(["SKY", "OBJECT", "OBJECT", "SKY", "SIMCAL", "UNUSED"]),
                 sky_scale_shape=np.ones((n, 8)), sky_shift_applied=np.array([0.01, -0.01, 0.01, -0.01, 0.0, 0.0]))
    sp = EchelleSpectrum(wave=np.tile(np.linspace(6000, 6100, ny), (n, 1)), flux=flux, err=np.ones((n, ny)), sky=sky,
                         blaze=np.ones((n, ny)), orders=np.arange(1, n + 1), order_table=table)
    qc = dict(drift_source="COMB+SKY", drift_applied_kms=-1.2, tilt_source="COMB", tilt_applied=0.3, curve_nodes=8.0,
              **{f"shape_edge{j}": 1.0 + 0.01 * j for j in range(1, 9)})
    v = m.frame_values(sp, qc)
    assert v["sky_fibers"] == 2 and v["sky_left"] == pytest.approx(0.02) and v["shape_parts"] == 8
    assert v["shape_edge"] == pytest.approx([1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.08])
    assert (v["zero_point"], v["tilt"], v["curve_nodes"], v["valid"]) == ("COMB+SKY", "COMB", 8.0, 1.0)
    assert v["shift_partner"] is None and v["shift_rms"] == pytest.approx(0.00816, abs=1e-5)
    del sp.order_table["sky_scale_shape"]
    assert m.frame_values(sp, {})["shape_parts"] is None and m.frame_values(sp, {})["shape_edge"] == []


# validation/telluric.py: known-truth tests of the resolved-transmission fit.

def fit_transmission(*args, **kwargs):
    """``fit_transmission`` of ``validation/telluric.py``."""
    return load("telluric").fit_transmission(*args, **kwargs)


def fixture_spectrum(velocity, resolution, column):
    """Saturated blends convolved in transmission, with a curved continuum."""
    tw = np.exp(np.arange(np.log(6855), np.log(6945), 1e-6))
    centers = np.array([6869.2, 6874.1, 6874.29, 6881.0, 6881.18, 6892.1, 6901.5, 6910.2, 6928.0])
    depths = np.array([2, 1, 7, 5, 0.5, 900, 3, 1, 6])  # includes zero transmission at the saturated core
    optical = sum(d * np.exp(-0.5 * ((tw - c) / 0.05)**2) for c, d in zip(centers, depths))
    trans = np.exp(-optical)
    # Independent explicit convolution; edges have transmission one.
    sigma = 1e6 / (resolution * 2.3548)
    xk = np.arange(-int(5*sigma), int(5*sigma) + 1)
    kernel = np.exp(-0.5 * (xk / sigma)**2)
    blurred = 1 - fftconvolve(1 - trans**column, kernel / kernel.sum(), mode="same")
    wave = np.linspace(6865.01, 6934.99, 400)
    x = (wave - 6900) / 35
    flux = 10000 * (1 + 0.2*x + 0.1*x*x) * np.interp(wave / (1 + velocity / 299792.458), tw, blurred)
    return wave, flux, np.full(len(wave), 30.0), tw, trans


@pytest.mark.parametrize("velocity,resolution,column", [(-5.2, 6500, 0.4), (3.1, 8600, 1.5), (0., 17000, 2.5)])
def test_transmission_velocity_and_nuisance_parameters(velocity, resolution, column):
    arrays = fixture_spectrum(velocity, resolution, column)
    for direction in (1, -1):
        w, f, e, tw, t = arrays
        fit = fit_transmission(w[::direction], f[::direction], e[::direction], tw, t, resolution, (6865, 6935))
        assert fit is not None
        assert abs(fit.velocity - velocity) < 0.01
        assert abs(fit.resolution / resolution - 1) < 0.003
        assert abs(fit.column_scale / column - 1) < 0.003
        assert 0 < fit.error < 1
        covariance = np.asarray(fit.parameter_covariance)
        assert covariance.shape == (3, 3) and np.linalg.eigvalsh(covariance).min() > 0
        assert np.sqrt(covariance[0, 0]) == fit.error
        json.dumps(asdict(fit), allow_nan=False)


def test_transmission_masked_pixels_and_outliers():
    w, f, e, tw, t = fixture_spectrum(2.3, 8600, 1.2)
    f[::19] = np.nan
    e[12] = 0
    f[153] += 5000
    f[222] -= 5000
    fit = fit_transmission(w, f, e, tw, t, 8600, (6865, 6935))
    assert fit is not None and fit.rejected >= 2
    assert abs(fit.velocity - 2.3) < 0.01
    assert fit.pixels + fit.rejected == np.sum(np.isfinite(f) & (e > 0))


def test_transmission_noise_errors():
    w, f, e, tw, t = fixture_spectrum(-1.5, 8600, 1.1)
    rng = np.random.default_rng(127)
    pulls = []
    for _ in range(24):
        fit = fit_transmission(w, f + e * rng.normal(size=len(w)), e, tw, t, 8600, (6865, 6935))
        assert fit is not None
        residual = [fit.velocity+1.5, np.log(fit.resolution/8600), np.log(fit.column_scale/1.1)]
        pulls.append(residual/np.sqrt(np.diag(fit.parameter_covariance)))
    assert np.max(np.abs(np.mean(pulls, axis=0))) < 0.5
    assert np.all((np.std(pulls, axis=0) > 0.6) & (np.std(pulls, axis=0) < 1.4))


def test_transmission_rejects_missing_information_and_boundaries():
    w, f, e, tw, t = fixture_spectrum(0, 8600, 1)
    assert fit_transmission(w, f, e, tw, np.ones_like(t), 8600, (6865, 6935)) is None
    assert fit_transmission(w, np.full_like(f, np.nan), e, tw, t, 8600, (6865, 6935)) is None
    assert fit_transmission(w[:200], f[:200], e[:200], tw, t, 8600, (6865, 6935)) is None
    assert fit_transmission(w, np.ones_like(f), e / 10000, tw, t, 8600, (6865, 6935)) is None
    w, f, e, tw, t = fixture_spectrum(12, 8600, 1)
    assert fit_transmission(w, f, e, tw, t, 8600, (6865, 6935)) is None
    with pytest.raises(ValueError, match="uniform"):
        fit_transmission(w, f, e, np.linspace(tw[0], tw[-1], len(tw)), t, 8600, (6865, 6935))
    with pytest.raises(ValueError, match="margins"):
        fit_transmission(w, f, e, tw[1500:-1500], t[1500:-1500], 8600, (6865, 6935))
