"""Tests of ``validation/check_equivalent_widths.py`` with injected lines; they need no data files."""

import csv
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from specforge.core.spectrum import EchelleSpectrum
from specforge.core.wavecal import C_KMS, air_to_vac

ROOT = Path(__file__).resolve().parent.parent
WINDOWS = (4994.0, 5006.0, 4976.0, 4990.0, 5010.0, 5024.0)  # a line at 5000 A and its two side bands
DEPTH, SIGMA = 0.4, 1.2
TRUTH = DEPTH * SIGMA * np.sqrt(2 * np.pi)  # equivalent width of the Gaussian line (Angstrom)


@pytest.fixture(scope="module")
def ew():
    spec = importlib.util.spec_from_file_location("check_equivalent_widths",
                                                  ROOT / "validation" / "check_equivalent_widths.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _spectrum(shift=1.0, level=1000.0, step=0.3, center=5000.0):
    """Counts of a tilted continuum with one Gaussian line, at ``shift = 1 + v / c``; and their Poisson errors."""
    n = int(round(100.0 / step))
    wave = (4950.0 + step * np.arange(n)) * (1 + 2e-6 * np.arange(n))  # the step changes along the spectrum
    rest = wave / shift
    flux = level * (1 + 0.002 * (rest - center)) * (1 - DEPTH * np.exp(-0.5 * ((rest - center) / SIGMA) ** 2))
    return wave, flux, np.sqrt(flux)


def test_equivalent_width_of_an_injected_line_and_its_error_against_a_monte_carlo(ew):
    wave, flux, err = _spectrum()
    value, error = ew.equivalent_width(wave, flux, err, WINDOWS)
    assert value == pytest.approx(TRUTH, rel=2e-3)  # without noise: the sum over the pixels and the tilted continuum
    rng = np.random.default_rng(3)
    draws = np.array([ew.equivalent_width(wave, flux + rng.normal(0, 1, len(wave)) * err, err, WINDOWS)
                      for _ in range(600)])
    z = (draws[:, 0] - TRUTH) / draws[:, 1]
    assert abs(np.mean(draws[:, 0]) - TRUTH) < 4 * error / np.sqrt(len(draws))
    assert np.std(z) == pytest.approx(1.0, abs=0.08)
    assert np.median(draws[:, 1]) == pytest.approx(error, rel=0.02)


def test_the_windows_follow_the_velocity_of_the_star(ew):
    shift = 1 + 600.0 / C_KMS  # 10 A at 5000 A
    wave, flux, err = _spectrum(shift)
    value, error = ew.equivalent_width(wave, flux, err, WINDOWS, shift)
    assert value == pytest.approx(TRUTH, rel=2e-3)  # in the rest frame
    at_rest, _ = ew.equivalent_width(wave, flux, err, WINDOWS)
    assert abs(at_rest - TRUTH) > 10 * error  # the windows of a star at rest do not have the line


def test_a_masked_pixel_in_the_line_or_a_spectrum_that_is_too_short_gives_no_value(ew):
    wave, flux, err = _spectrum()
    masked = flux.copy()
    masked[np.argmin(np.abs(wave - 5001.0))] = np.nan
    assert np.isnan(ew.equivalent_width(wave, masked, err, WINDOWS)[0])
    band = flux.copy()
    band[(wave > 4977.0) & (wave < 4983.0)] = np.nan  # less than half of the blue band: the rest gives its level
    assert ew.equivalent_width(wave, band, err, WINDOWS)[0] == pytest.approx(TRUTH, rel=5e-3)
    band[(wave > 4977.0) & (wave < 4989.0)] = np.nan
    assert np.isnan(ew.equivalent_width(wave, band, err, WINDOWS)[0])
    cut = wave > 4980.0  # the blue band is not covered
    assert np.isnan(ew.equivalent_width(wave[cut], flux[cut], err[cut], WINDOWS)[0])
    gap = wave.copy()
    gap[:5] = np.nan  # pixels without a wavelength are not used
    assert ew.equivalent_width(gap, flux, err, WINDOWS, width=np.gradient(wave))[0] == pytest.approx(TRUTH, rel=2e-3)


def test_lines_are_in_vacuum_and_each_arm_has_the_lines_inside_its_range(ew):
    from specforge.instruments import get_instrument

    every = ew.lines_vacuum()
    assert set(every) == set(ew.FEATURES) | set(ew.NARROW)
    assert every["Halpha"][0] == pytest.approx(float(air_to_vac(6554.0))) and every["Halpha"][0] - 6554.0 > 1.7
    lo, hi, blue_lo, blue_hi, red_lo, red_hi = every["MgI5711"]
    assert 0.5 * (lo + hi) == pytest.approx(float(air_to_vac(5711.088)), abs=2e-3)
    for lo, hi, blue_lo, blue_hi, red_lo, red_hi in every.values():  # a band of a Lick index can overlap its window
        assert blue_lo < blue_hi < 0.5 * (lo + hi) < red_lo < red_hi and blue_lo < lo < hi < red_hi
    for name, arm in get_instrument("qmost").arms.items():
        lines = ew.lines_vacuum(name)
        assert lines and all(arm.wave_range[0] < w[2] and w[5] < arm.wave_range[1] for w in lines.values())
        assert name.startswith("HR_") or not set(lines) & set(ew.NARROW)  # single lines: high resolution only
    assert all(line in ew.lines_vacuum(ew.GALAH_ARM[band]) for line, band in ew.GALAH_LINES.items())


def test_pair_statistics_give_the_scatter_and_test_the_errors(ew):
    rng = np.random.default_rng(5)
    n, sigma = 4000, 0.02
    snr = rng.uniform(15, 100, n)
    other = np.arange(n) < 500  # pairs in two fibers: an error of 0.03 that the fiber adds to each value
    pairs = np.column_stack([snr, 0.5 + rng.normal(0, sigma, n), np.full(n, sigma), 0.5 + rng.normal(0, sigma, n),
                             np.full(n, sigma), ~other])
    pairs[other, 1] += rng.normal(0, 0.03, other.sum())
    pairs[other, 3] += rng.normal(0, 0.03, other.sum())
    s = ew.pair_statistics(pairs[~other])
    assert s["other_fiber"]["pairs"] == 0 and s["other_fiber"]["normalized_sigma"] is None
    assert ew.pair_statistics(pairs)["other_fiber"]["normalized_sigma"] == pytest.approx(np.hypot(1, 1.5), rel=0.1)
    n = n - other.sum()
    pairs = pairs[~other]
    assert s["pairs"] == n and s["normalized_sigma"] == pytest.approx(1.0, abs=0.05)
    assert s["scatter"] == pytest.approx(sigma, rel=0.05) and s["median_ew"] == pytest.approx(0.5, abs=0.002)
    assert 0.005 < s["normalized_sigma_err"] < 0.04 and sum(b["pairs"] for b in s["by_snr"].values()) == n
    pairs[:, [2, 4]] *= 0.5  # errors that are too small by a factor of 2
    assert ew.pair_statistics(pairs)["normalized_sigma"] == pytest.approx(2.0, abs=0.1)
    assert ew.pair_statistics(pairs[:3])["normalized_sigma"] is None


def _product(path, mjd, velocity, bary, seed, n=6, masked=()):
    """A fiber product with the injected line in ``n`` stars at the velocity ``velocity`` (barycentric)."""
    rng = np.random.default_rng(seed)
    shift = (1 + velocity / C_KMS) / (1 + bary / C_KMS)
    wave, flux, err = _spectrum(shift, level=40000.0)  # S/N 200: the error of the equivalent width is 1%
    noisy = flux + rng.normal(0, 1, (n, len(wave))) * err
    for k in masked:
        noisy[k, np.argmin(np.abs(wave - 5000.0 * shift))] = np.nan
    header = fits.Header()
    header["MJD-MID"] = mjd
    table = dict(type=np.array(["OBJECT"] * (n - 1) + ["SKY"]), name=np.array([f"star{k}" for k in range(n)]),
                 quality=np.zeros(n, int), barycorr=np.full(n, bary))
    EchelleSpectrum(wave=np.tile(wave, (n, 1)), flux=noisy, err=np.tile(err, (n, 1)), sky=np.zeros_like(noisy),
                    blaze=np.ones_like(noisy), orders=np.arange(1, n + 1), header=header,
                    order_table=table).write(path)


def test_repeat_pairs_the_exposures_of_a_star_with_its_barycentric_velocity(ew, tmp_path, monkeypatch):
    night = tmp_path / "20261127"
    night.mkdir()
    velocity, bary = 120.0, -25.0  # the windows move by the velocity of the star less the barycentric correction
    for j in range(3):
        _product(night / f"LRA_BLUE_20261127T0{j}0000_fibers.fits", 61371.0 + 0.02 * j, velocity, bary, seed=j,
                 masked=(0,) if j == 1 else ())
    rv = tmp_path / "rv.csv"
    with open(rv, "w", newline="") as handle:
        writer = csv.DictWriter(handle, ("name", "rv", "peak"))
        writer.writeheader()
        for k in range(6):
            for offset in (-0.4, 0.0, 0.3):
                writer.writerow(dict(name=f"star{k}", rv=velocity + offset, peak=0.9 if k != 4 else 0.1))
    assert ew.star_velocities([rv]) == {f"star{k}": velocity for k in (0, 1, 2, 3, 5)}  # star4: no good velocity
    monkeypatch.setattr(ew, "lines_vacuum", lambda arm=None: {"line": WINDOWS})
    report = ew.repeat([night], [rv], tmp_path / "out.json", min_snr=15.0)
    s = report["LRA_BLUE"]["line"]
    # Stars 1 to 3 have three exposures (two pairs each); star 0 has a masked pixel in the second exposure (one
    # pair of the first and the third); the sky fiber and the star without a velocity have none.
    assert s["pairs"] == 7 and s["median_ew"] == pytest.approx(TRUTH, rel=0.02)
    assert s["median_err"] == pytest.approx(0.0107, rel=0.05) and s["scatter"] < 3 * s["median_err"]
    assert "LRA_BLUE | line | 7" in ew.repeat_table(report)


def test_galah_spectrum_is_read_in_vacuum_and_compared_with_the_same_function(ew, tmp_path):
    air = 4950.0 + 0.05 * np.arange(2000)
    vac = air_to_vac(air)
    flux = 1 - DEPTH * np.exp(-0.5 * ((vac - 5000.0) / SIGMA) ** 2)
    header = fits.Header()
    header["CRVAL1"], header["CRPIX1"], header["PC1_1"], header["CDELT1"] = 4950.0, 1.0, 0.05, 1.0
    fits.PrimaryHDU(flux, header=header).writeto(tmp_path / "s.fits")
    wave, f, err = ew.read_galah(tmp_path / "s.fits", snr=50.0)
    assert np.allclose(wave, vac, atol=1e-6) and err[0] == pytest.approx(1 / 50.0)
    value, error = ew.equivalent_width(wave, f, err, WINDOWS)
    assert value == pytest.approx(TRUTH, rel=2e-3) and 0 < error < 0.02
    wide = ew.lower_resolution(wave, f, 28000.0, 4000.0)  # the line is wider and has the same equivalent width
    assert wide.min() > f.min() + 0.02 and ew.lower_resolution(wave, f, 28000.0, 30000.0) is f
    assert ew.equivalent_width(wave, wide, err, WINDOWS)[0] == pytest.approx(TRUTH, rel=5e-3)
    mean, mean_err = ew.weighted_mean([1.0, 2.0], [0.1, 0.2])
    assert mean == pytest.approx(1.2) and mean_err == pytest.approx(0.1 / np.sqrt(1.25))
    rng = np.random.default_rng(9)
    n = 500
    rows = np.column_stack([0.1 * 1.05 + rng.normal(0, 0.004, n), np.full(n, 0.004),
                            0.1 + rng.normal(0, 0.003, n), np.full(n, 0.003)])
    s = ew.difference_statistics(rows)
    assert s["stars"] == n and s["median_ratio"] == pytest.approx(1.05, abs=0.01)
    assert s["median_difference"] == pytest.approx(0.005, abs=4 * s["median_difference_err"])
    assert s["normalized_sigma"] == pytest.approx(1.0, abs=0.1) and s["scatter"] == pytest.approx(0.005, rel=0.1)
    assert ew.difference_statistics(rows[:3]) == dict(stars=3)
