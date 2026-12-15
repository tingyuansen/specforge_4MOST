"""Tests of the trend analyses of the external tests (``validation/``): velocities, flux and S/N."""

import csv
import json

import numpy as np
import pytest
from astropy.io import fits

from test_scripts import load


def test_trend_gives_the_medians_of_the_parts_and_the_change_of_a_line():
    m = load("measure_velocities")
    rng = np.random.default_rng(3)
    x = rng.uniform(10.0, 14.0, 400)
    y = 0.2 * (x - 12.0) + rng.normal(0, 0.3, 400)
    y[:3] = 40.0  # failed velocities do not enter the line
    t = m.trend(np.r_[x, np.nan], np.r_[y, 1.0])
    assert t["n"] == 400 and len(t["parts"]) == 4 and sum(p["n"] for p in t["parts"]) == 400
    assert t["slope"] == pytest.approx(0.2, abs=3 * t["slope_error"]) and 0.008 < t["slope_error"] < 0.02
    assert t["change"] == pytest.approx(0.2 * 3.8, abs=0.1) and t["change_error"] == pytest.approx(3.8 * 0.013, rel=0.3)
    assert t["parts"][0]["hi"] <= t["parts"][1]["lo"] and t["parts"][0]["median"] < t["parts"][3]["median"]
    assert t["parts"][0]["error"] == pytest.approx(0.03, rel=0.4)
    flat = m.trend(x, rng.normal(0, 0.3, 400))
    assert abs(flat["change"]) < 3 * flat["change_error"]
    assert m.trend(x[:10], y[:10]) == dict(n=10, slope=None, slope_error=None, change=None, change_error=None, parts=[])
    assert m.trend(np.ones(50), y[:50])["slope"] is None


def test_velocity_summary_has_the_trends_against_gaia(tmp_path):
    m = load("measure_velocities")
    rng = np.random.default_rng(5)
    stars, rows = [], []
    for i in range(120):
        g, color, slit = rng.uniform(11, 14), rng.uniform(0.5, 1.5), int(rng.integers(7, 818))
        ra, dec = 10.0 + rng.uniform(-1, 1), -30.0 + rng.uniform(-1, 1)
        gaia_rv = rng.normal(0, 30)
        stars.append(dict(name=f"s{i}", neighbor=0, radial_velocity=gaia_rv, radial_velocity_error=0.3, grvs_mag=10.0,
                          phot_g_mean_mag=g, phot_bp_mean_mag=g + 0.4 * color, phot_rp_mean_mag=g - 0.6 * color))
        for frame in ("a", "b"):  # the offset against Gaia grows with the color: 1 km/s per magnitude
            rows.append(dict(night="20261126", frame=frame, arm="LRA_GREEN", slit=slit, name=f"s{i}", ra=ra, dec=dec,
                             mjd=61371.0 + 0.01 * (frame == "b"), snr=30.0,
                             rv=gaia_rv + 1.0 * (color - 1.0) + rng.normal(0, 0.2), rv_err=0.2, peak=0.9, teff=5500,
                             strength=1.0, zero_err=0.1, comb_err=0.05, field_ra=10.0, field_dec=-30.0, logg=4.5,
                             feh=0.0, chi2=""))
    for path, table in ((tmp_path / "gaia.csv", stars), (tmp_path / "rv.csv", rows)):
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    m.summarize([tmp_path / "rv.csv"], tmp_path / "out.json", str(tmp_path / "gaia.csv"))
    trends = json.loads((tmp_path / "out.json").read_text())["LRA_GREEN"]["gaia_trends"]
    assert set(trends) == {"g", "bp_rp", "slit", "radius_deg"} and trends["bp_rp"]["n"] == 120
    color = trends["bp_rp"]
    assert color["slope"] == pytest.approx(1.0, abs=4 * color["slope_error"]) and color["change"] > 0.7
    for key in ("g", "slit", "radius_deg"):
        assert abs(trends[key]["change"]) < 4 * trends[key]["change_error"]
    assert 0 < trends["radius_deg"]["parts"][0]["lo"] < trends["radius_deg"]["parts"][-1]["hi"] < 1.5


def test_velocity_summary_separates_the_pairs_of_the_variable_stars(tmp_path):
    m = load("measure_velocities")
    rng = np.random.default_rng(8)
    stars, rows = [], []
    for i in range(90):
        pulsating, no_source = i < 30, i >= 80
        if not no_source:
            stars.append(dict(name=f"s{i}", neighbor=0, radial_velocity="", radial_velocity_error="", grvs_mag="",
                              phot_g_mean_mag=15.0, phot_bp_mean_mag=15.2, phot_rp_mean_mag=14.7,
                              phot_variable_flag="VARIABLE" if pulsating else "NOT_AVAILABLE"))
        velocity = rng.normal(0, 50)
        for j, frame in enumerate(("a", "b")):  # a pulsating star changes its velocity between the exposures
            rows.append(dict(night="20261126", frame=frame, arm="HR_BLUE", slit=10 + i, name=f"s{i}", ra=10.0,
                             dec=-30.0, mjd=61371.0 + 0.01 * j, snr=20.0,
                             rv=velocity + 6.0 * j * pulsating + rng.normal(0, 0.5),
                             rv_err=0.5, peak=0.9, teff=7500, strength=1.0, zero_err=0.1, comb_err=0.0, field_ra=10.0,
                             field_dec=-30.0, logg=3.0, feh=-1.5, chi2=1.0))
    for path, table in ((tmp_path / "targets_gaia.csv", stars), (tmp_path / "rv.csv", rows)):
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    m.summarize([tmp_path / "rv.csv"], tmp_path / "out.json", str(tmp_path / "targets_gaia.csv"))
    arm = json.loads((tmp_path / "out.json").read_text())["HR_BLUE"]
    hot = arm["error_by_variability"]["7000 K and hotter"]
    assert hot["Gaia variable"]["pairs"] == 30 and hot["not variable"]["pairs"] == 50  # 10 targets have no Gaia source
    assert hot["not variable"]["normalized_sigma"] == pytest.approx(1.0, abs=0.35)
    assert arm["error_by_template"]["7000 K and hotter"]["pairs"] == 90
    assert arm["error_by_template"]["7000 K and hotter"]["normalized_sigma"] > hot["not variable"]["normalized_sigma"]
    assert arm["error_by_variability"]["4000 to 6500 K"]["not variable"] == dict(
        pairs=0, normalized_sigma=None, normalized_sigma_err=None, single_epoch_sigma=None)
    # a table of another kind has no classes
    m.summarize([tmp_path / "rv.csv"], tmp_path / "plain.json", None)
    assert "error_by_variability" not in json.loads((tmp_path / "plain.json").read_text())["HR_BLUE"]


def test_velocity_summary_gives_the_arms_together_the_errors_of_their_mean(tmp_path):
    """Arms with a large shared zero point error and small pair errors: the pairs of the mean follow its pair error."""
    m = load("measure_velocities")
    rng = np.random.default_rng(9)
    rows = []
    fit = {"HR_BLUE": 0.03, "HR_GREEN": 0.03, "HR_RED": 0.2}  # one arm with a large error: 1.27 with the old formula
    for i in range(400):
        velocity = rng.normal(0, 30)
        for j, frame in enumerate(("a", "b")):
            for arm, e in fit.items():
                rows.append(dict(night="20261126", frame=frame, arm=arm, slit=10 + i, name=f"s{i}", ra=10.0,
                                 dec=-30.0, mjd=61371.0 + 0.01 * j, snr=60.0, rv=velocity + rng.normal(0, e),
                                 rv_err=e, peak=0.9, teff=5000, strength=1.0, zero_err=0.2, comb_err=0.0,
                                 field_ra=10.0, field_dec=-30.0, logg=4.5, feh=0.0, chi2=1.0))
    with open(tmp_path / "rv.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    m.summarize([tmp_path / "rv.csv"], tmp_path / "out.json", None)
    out = json.loads((tmp_path / "out.json").read_text())
    group = out["HR_ALL"]["error_by_template"]["4000 to 6500 K"]
    assert group["pairs"] == 400 and group["normalized_sigma"] == pytest.approx(1.0, abs=0.12)
    for arm in fit:
        assert out[arm]["error_by_template"]["4000 to 6500 K"]["normalized_sigma"] == pytest.approx(1.0, abs=0.12)


def test_double_difference_of_two_halves_does_not_see_a_change_of_the_star(tmp_path):
    """A pulsating star fails the repeat test and passes the test of the errors alone; too small errors fail both."""
    m = load("check_velocity_errors")
    rng = np.random.default_rng(6)
    rows, stars = [], []
    for i in range(150):
        hot, pulsating = i >= 60, 60 <= i < 110
        stars.append(dict(name=f"s{i}", phot_variable_flag="VARIABLE" if 60 <= i < 80 else "NOT_AVAILABLE"))
        velocity, offset = rng.normal(0, 40), rng.normal(0, 3.0)  # the offset of half B against half A (the template)
        change = rng.normal(0, 8.0) if pulsating else 0.0  # of the velocity of the star between the exposures
        scale = 2.0 if i >= 130 else 1.0  # the last hot stars: the true noise is twice the error
        for j, frame in enumerate(("a", "b")):
            v = velocity + j * change
            rows.append(dict(night="n", frame=frame, arm="HR_BLUE", slit=i, name=f"s{i}", teff=7500 if hot else 5500,
                             snr=20.0, rv=round(v + rng.normal(0, 0.35 * scale), 4), rv_err=0.35, comb_err=0.05,
                             rv_a=round(v + rng.normal(0, 0.5 * scale), 4), err_a=0.5,
                             rv_b=round(v + offset + rng.normal(0, 0.5 * scale), 4), err_b=0.5))
    rows[0].update(rv_b="nan", err_b="nan")  # a half without a velocity: no double difference for this pair
    for path, table in ((tmp_path / "halves.csv", rows), (tmp_path / "targets_gaia.csv", stars)):
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    report = m.summary([tmp_path / "halves.csv"], tmp_path / "out.json", str(tmp_path / "targets_gaia.csv"))
    assert report == json.loads((tmp_path / "out.json").read_text())
    arm = report["HR_BLUE"]
    cool = arm["cool templates"]
    assert cool["double_difference"]["pairs"] == 59 and cool["repeat_all"]["pairs"] == 60
    assert cool["double_difference"]["sigma"] == pytest.approx(1.0, abs=0.3)
    assert cool["repeat"]["sigma"] == pytest.approx(1.0, abs=0.3)
    variable = arm["hot templates, Gaia variable"]
    assert variable["repeat"]["sigma"] > 5 and variable["double_difference"]["sigma"] == pytest.approx(1.0, abs=0.5)
    assert variable["double_difference"]["sigma_err"] > 0 and variable["double_difference"]["pairs"] == 20
    # the hot stars without the flag: 30 pulsating stars, 20 constant stars, 20 stars with errors that are too small
    assert arm["hot templates, not variable"]["double_difference"]["pairs"] == 70
    assert arm["hot templates"]["double_difference"]["sigma"] < arm["hot templates"]["repeat"]["sigma"]
    small = m.group_value([p[2] for p in m.double_differences(rows[260:])])
    assert small["pairs"] == 20 and small["sigma"] == pytest.approx(2.0, abs=0.7)
    assert m.group_value([0.5, -0.3])["sigma"] is None


def test_halves_of_a_spectrum_are_interleaved_blocks():
    m = load("check_velocity_errors")
    a = m.halves(np.zeros(1000), block=150)
    assert a[:150].all() and not a[150:300].any() and a[300:450].all() and a.sum() == 550


def test_snr_summary_has_bins_of_the_magnitude_and_groups_of_the_moon(tmp_path):
    m = load("measure_snr_etc")
    base = dict(night="n", spectrograph="LRA", arm="LRA_GREEN", sky_ratio=1.0)
    rows = [dict(base, frame="dark", g=12.0, snr=80.0, ratio=1.0, target_ratio=1.0, moon_altitude=-20.0,
                 moon_sun_angle=140.0, moon_distance=120.0)] * 12
    rows += [dict(base, frame="bright", g=15.0, snr=20.0, ratio=0.8, target_ratio=0.9, sky_ratio=0.7,
                  moon_altitude=30.0, moon_sun_angle=140.0, moon_distance=50.0)] * 12
    # A faint star below the limit of the S/N counts in the bin of its magnitude, and in no other value.
    rows += [dict(base, frame="bright", g=18.0, snr=1.0, ratio=0.5, target_ratio=0.6, moon_altitude=30.0,
                  moon_sun_angle=140.0, moon_distance=50.0)] * 4
    s = m.arm_summaries(rows)["LRA_GREEN"]
    assert s["stars"]["n"] == 24 and s["mag_0_13"]["snr"] == dict(n=12, median=1.0, p16=1.0, p84=1.0)
    assert s["mag_14.5_16"]["counts"]["median"] == 0.9 and s["mag_17.5_inf"]["snr"]["median"] == 0.5
    assert s["mag_13_14.5"] == dict(snr=dict(n=0), counts=dict(n=0))
    assert s["moon_down"]["snr"]["n"] == 12 and s["moon_down"]["moon_distance"] == 120.0
    assert s["moon_135_180"]["snr"]["median"] == 0.8 and s["moon_135_180"]["sky"]["median"] == 0.7
    assert s["moon_135_180"]["moon_distance"] == 50.0 and s["moon_0_120"]["moon_distance"] is None
    # A star table without the columns of the Moon takes them from the conditions of the summary file.
    keep = [k for k in rows[0] if not k.startswith("moon")]
    with open(tmp_path / "stars.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, keep, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    conditions = {"n/LRA_dark": dict(moon_sun_angle=140.0, moon_altitude=-20.0, moon_distance=120.0),
                  "n/LRA_bright": dict(moon_sun_angle=125.0, moon_altitude=30.0, moon_distance=50.0)}
    (tmp_path / "out.json").write_text(json.dumps(dict(_conditions=conditions)))
    m.summary(tmp_path / "stars.csv", tmp_path / "out.json")
    report = json.loads((tmp_path / "out.json").read_text())
    assert report["_conditions"] == conditions and report["LRA_GREEN"]["moon_120_135"]["snr"]["n"] == 12
    assert report["LRA_GREEN"]["moon_down"]["counts"]["median"] == 1.0


def test_flux_trends_of_exposures_arms_moon_and_field_position(tmp_path):
    m = load("check_flux_trends")
    rng = np.random.default_rng(9)
    night = tmp_path / "20261126"
    night.mkdir()
    rows = []
    for e in range(24):
        airmass, mjd = 1.0 + 0.03 * e, 61371.05 + 0.006 * e
        header = fits.Header()
        header["HIERARCH ESO TEL AIRM START"], header["HIERARCH ESO TEL AIRM END"] = airmass - 0.02, airmass + 0.02
        header["HIERARCH ESO TEL AMBI FWHM START"], header["HIERARCH ESO TEL AMBI FWHM END"] = 0.8, 1.0
        header["HIERARCH ESO TEL GUID FWHM"] = 1.2
        if e < 23:  # the last exposure has no product: no airmass
            fits.PrimaryHDU(header=header).writeto(night / f"LRA_GREEN_f{e:02d}_fibers.fits")
        for k in range(10):
            radius = rng.uniform(0.05, 1.1)
            rows.append(dict(night="20261126", frame=f"f{e:02d}", spectrograph="LRA", name=f"s{e}_{k}",
                             slit=7 + 80 * k, g=14.0, snr=40.0, arms=3, gray=rng.normal(0, 0.02),
                             rms=0.02 * airmass * (1 + abs(rng.normal(0, 0.1))), noise=0.015,
                             color=0.05 * (radius - 0.6) + rng.normal(0, 0.01),
                             ra=(0.1 - radius / np.cos(np.radians(-30))) % 360, dec=-30.0, field_ra=0.1,
                             field_dec=-30.0, mjd=mjd))
    rows += [dict(rows[0], name="faint", g=17.0), dict(rows[0], name="two arms", arms=2), dict(rows[0], rms="")]
    with open(tmp_path / "stars.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    stars = m.read_stars([tmp_path / "stars.csv"], 15.5)
    assert len(stars) == 240 and max(r["radius"] for r in stars) < 1.11  # also across RA = 0
    assert stars[0]["radius"] == pytest.approx((0.1 - rows[0]["ra"] + 180) % 360 - 180, rel=0.2)
    cond = m.conditions(stars, [night])
    first = cond[("20261126", "LRA", "f00")]
    assert first["airmass"] == 1.0 and first["seeing"] == 0.9 and first["guide_fwhm"] == 1.2
    assert 0 <= first["moon_sun_angle"] <= 180 and -90 <= first["moon_altitude"] <= 90
    assert np.isnan(cond[("20261126", "LRA", "f23")]["airmass"])
    exposures = m.exposure_summary(stars, cond)
    assert exposures["n"] == 24 and exposures["min"] == pytest.approx(0.0215, abs=0.002)
    assert exposures["max"] == pytest.approx(0.036, abs=0.003) and exposures["fraction_below_0_05"] == 1.0
    assert exposures["table"][23]["airmass"] is None and exposures["table"][0]["stars"] == 10
    json.dumps(exposures)  # no NaN in the table
    moon, trends = m.spectrograph_trends(stars, cond, exposures["table"])
    assert sum(g["spectra"] for g in moon.values()) == 240 and sum(g["exposures"] for g in moon.values()) == 24
    airmass = trends["airmass"]["rms"]  # one value per exposure with an airmass
    assert airmass["n"] == 23 and airmass["slope"] == pytest.approx(0.0215, abs=0.004)
    assert "gray" not in trends["airmass"]
    assert trends["seeing"]["rms"]["slope"] is None  # all exposures have the same seeing
    radius = trends["radius_deg"]
    assert radius["color"]["n"] == 240
    assert radius["color"]["slope"] == pytest.approx(0.05, abs=4 * radius["color"]["slope_error"])
    assert abs(radius["gray"]["change"]) < 4 * radius["gray"]["change_error"]
    assert abs(trends["slit"]["color"]["change"]) < 4 * trends["slit"]["color"]["change_error"]
    # Residual curves: a step of the blue arm that differs from star to star, and noise.
    arm = np.repeat(np.arange(3), 40)
    residual = rng.normal(0, 0.01, (50, 120))
    residual[:, arm == 0] += rng.normal(0, 0.03, (50, 1))
    residual[0, arm == 2] = np.nan  # a curve without its red arm does not count
    parts = m.arm_parts(residual, np.full(residual.shape, 0.01**2), arm)
    assert parts["spectra"] == 49 and parts["BLUE"]["step_scatter"] == pytest.approx(0.03, rel=0.4)
    assert parts["GREEN"]["step_scatter"] < 0.004 and parts["RED"]["inside"] == pytest.approx(0.01, rel=0.15)
    assert parts["BLUE"]["rms"] > parts["GREEN"]["rms"] and parts["GREEN"]["noise"] == pytest.approx(0.01)
    assert m.arm_parts(residual[:3], residual[:3], arm) == dict(spectra=2)


def test_photometry_gives_the_part_of_the_reference_in_the_flux_residual(tmp_path):
    """Three instruments with independent errors: the slope of E against D is the variance part of the reference."""
    m = load("check_photometry")
    rng = np.random.default_rng(11)
    n = 4000
    ours, xp, camera = rng.normal(0, 0.02, n), rng.normal(0, 0.01, n), rng.normal(0, 0.008, n)
    v = m.variance_share(ours - xp, camera - xp)
    assert v["n"] > 3900 and v["xp_share_error"] < 0.02
    assert v["xp_share"] == pytest.approx(0.2, abs=4 * v["xp_share_error"])
    assert v["scatter_spectrum"] == pytest.approx(np.hypot(0.02, 0.01), rel=0.05)
    assert m.variance_share(ours[:10], camera[:10]) == dict(n=10)

    # a constant residual changes every band by the same magnitude; a band without samples has no value
    band = np.where((m.SAMPLING > 5000) & (m.SAMPLING < 6000), 1.0, 0.0)
    flat = np.full(len(m.SAMPLING), 2.0e-16)
    magnitude, d = m.synthetic(flat, np.full(len(m.SAMPLING), 0.05), band)
    assert d == pytest.approx(-2.5 * 0.05 / np.log(10), abs=1e-9) and np.isfinite(magnitude)
    assert np.isnan(m.synthetic(flat, np.where(m.SAMPLING < 5600, 0.05, np.nan), band)[1])

    # the complete test on stars with a color error of the spectrum of 3% and of the reference of 1%
    stars, references, rows = {}, {}, []
    wave = m.SAMPLING
    for b, (lo, hi) in zip(m.BANDS, ((4200, 5600), (5600, 7000), (7000, 8600))):
        np.savetxt(tmp_path / f"filter_{b}.dat", np.c_[wave, np.where((wave >= lo) & (wave < hi), 0.8, 0.0)])
    bands = m.pass_bands(tmp_path)
    for i in range(900):
        ra, dec, color = 30.0 + rng.uniform(-0.9, 0.9), -20.0 + rng.uniform(-0.9, 0.9), rng.uniform(0.6, 1.4)
        truth = 1e-15 * (wave / 6000.0) ** (2.0 * color - 2.0)
        reference = truth * np.exp(rng.normal(0, 0.01) * (wave - 6000.0) / 1500.0)
        spectrum = truth * np.exp(rng.normal(0, 0.03) * (wave - 6000.0) / 1500.0)
        stars[i] = dict(curve=np.log(spectrum / reference), g=14.0, color=color, ra=ra, dec=dec, radius=0.5)
        references[i] = (reference, None)
        mags = [m.synthetic(truth, np.zeros(len(wave)), bands[b])[0] + 0.02 * color + rng.normal(0, 0.004)
                for b in m.BANDS]
        rows.append(dict(raj2000=ra + 0.2 / 3600, dej2000=dec, **{f"{b}_psf": mags[j] for j, b in enumerate(m.BANDS)},
                         **{f"e_{b}_psf": 0.005 for b in m.BANDS}))
    with open(tmp_path / "cell_30.0_-20.0.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, m.COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    table = m.table(stars, references, bands, m.read_photometry(tmp_path))
    assert len(table) == 900 and m.match(30.0, -25.0, m.read_photometry(tmp_path)) is None
    result = m.summarize(table)
    v = result["G < 15.5"]["g-i"]
    assert v["n"] > 850 and v["xp_share"] == pytest.approx(0.1, abs=0.05)
    assert v["scatter_spectrum"] > 2 * v["scatter_photometry"]
    assert result["G 15.5 to 16.5"]["g-i"] == dict(n=0) and result["G < 15.5, beyond 1.0 degree"]["stars"] == 0
    assert m.field_cells([_star_table(tmp_path)]) == [(30.0, -20.0)]
    # The relative flux calibration of one observation as a color in the Gaia bands (cut to the samples).
    for band, (lo, hi) in zip(m.GAIA_BANDS, ((3800, 6700), (6300, 9400))):
        np.savetxt(tmp_path / f"filter_{band}.dat", np.c_[wave, np.where((wave >= lo) & (wave < hi), 0.6, 0.0)])
    gaia_bands = m.pass_bands(tmp_path, m.GAIA_BANDS)
    cut = m.pass_bands(tmp_path, m.GAIA_BANDS, (4000.0, 9000.0))
    assert cut["bp"][wave < 4000].sum() == 0 and cut["rp"][wave > 9000].sum() == 0
    assert cut["rp"].sum() < gaia_bands["rp"].sum()
    nobs = 600
    tilt = rng.normal(0, 0.02, nobs)  # a color error of 2% per 1500 A
    sample = np.tile(wave, 3)
    arm = np.repeat(np.arange(3), len(wave))
    limits = ((0.0, 5400.0), (5300.0, 7100.0), (7000.0, 1e5))
    covered = np.any([(arm == j) & (sample > lo) & (sample < hi) for j, (lo, hi) in enumerate(limits)], axis=0)
    curve = tilt[:, None] * (sample - 6000.0) / 1500.0 + rng.normal(0, 0.01, (nobs, len(sample)))
    np.savez(tmp_path / "residuals.npz", wave=sample, arm=arm, residual=np.where(covered, curve, np.nan),
             variance=np.full(curve.shape, 1e-4), source_id=np.arange(nobs) % 300, g=np.full(nobs, 14.0),
             bp_rp=np.ones(nobs), ra=np.full(nobs, 30.2), dec=np.full(nobs, -20.0), field_ra=np.full(nobs, 30.0),
             field_dec=np.full(nobs, -20.0), spectrograph=np.where(np.arange(nobs) % 2, "LRB", "LRA"))
    flat = {i: (np.full(len(wave), 1e-15), None) for i in range(300)}
    colors, names = m.observation_colors([tmp_path / "residuals.npz"], flat, gaia_bands)
    assert colors.shape == (nobs, 4) and np.allclose(colors[:, 0], 14.0)
    assert names.tolist() == ["LRA", "LRB"] * (nobs // 2)
    expected = -2.5 / np.log(10) * tilt * (np.mean(wave[(wave >= 3800) & (wave < 6700)])
                                           - np.mean(wave[(wave >= 6300) & (wave < 9400)])) / 1500.0
    assert np.corrcoef(colors[:, 2], expected)[0, 1] > 0.99 and np.std(colors[:, 2] - expected) < 0.004
    assert 0.0005 < np.median(colors[:, 3]) < 0.004  # the noise of one value from the errors of the samples
    summary = m.color_summary(colors)
    v = summary["G < 15.5"]
    assert v["n"] == nobs and v["rms"] == pytest.approx(np.std(expected), rel=0.1) and v["within_limit"] > 0.6
    assert summary["G 15.5 to 16.5"] == dict(n=0)
    assert len(m.observation_colors([tmp_path / "residuals.npz"], {0: flat[0]}, gaia_bands)[0]) == 2  # two observations
    # Two Gaia directories can have the same star: the first one gives its reference.
    assert m.merge_references([{1: "a", 2: "b"}, {2: "c", 3: "d"}]) == {1: "a", 2: "b", 3: "d"}


def _star_table(tmp_path):
    path = tmp_path / "stars.csv"
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, ["field_ra", "field_dec"])
        writer.writeheader()
        writer.writerows([dict(field_ra=30.0, field_dec=-20.0), dict(field_ra=30.04, field_dec=-20.03)])
    return path
