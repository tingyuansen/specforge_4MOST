"""Unit tests of the fiber (multi-object) core (synthetic data; no observational data needed)."""

from types import SimpleNamespace

import numpy as np
import pytest

from math import erf

from numpy.polynomial import chebyshev as C

from specforge.fiber.extract import (band_cholesky_solve, cosmic_ray_rows, extract_fibers, halo_image, halo_weight,
                                     neighbor_light)
from specforge.fiber.pipeline import (FiberCalibration, FiberExposure, comb_zero_points, drift_model,
                                      expected_errors, fit_crosstalk, match_slit_layout,
                                      measure_sky_lines, saturated_counts, sky_model_error)
from specforge.core.wavecal import find_lines, identify_and_fit, load_linelist
from specforge.fiber.sky import fit_sky_lines, master_sky, shrink, sky_lines_only, sky_zero_point
from specforge.fiber.trace import FiberTraceSet, trace_offset
from specforge.fiber.wavecal import common_offsets, cv_degree, fiber_wavelengths, seed_shift




def test_stellar_absorption_does_not_set_blue_sky_corrections():
    """A blue range with no catalog sky lines must retain the arc and flat calibration."""
    from types import SimpleNamespace
    from specforge.fiber.pipeline import block_shifts, combine_fibers

    wave = np.linspace(4200, 4400, 2048)
    shifts = np.array([-0.05, 0.0, 0.05, 0.02])
    flux = np.full((4, len(wave)), 1000.0)
    for center in [4226, 4260, 4300, 4340, 4380]:
        flux -= 400 * np.exp(-0.5 * ((wave[None, :] + shifts[:, None] - center) / 0.4) ** 2)
    ex = SimpleNamespace(kind=np.array(["SKY", "SKY", "SKY", "OBJECT"]), wave=np.tile(wave, (4, 1)),
                         flux=flux, err=np.ones_like(flux), sky_fibers=lambda: np.arange(3))
    corr = measure_sky_lines(ex)
    assert np.isnan(corr).all()
    shift, width, tau_shift, tau_width = block_shifts([corr], ex.kind == "SKY")
    scale, tau_scale = combine_fibers([corr[:, 2:4]], ex.kind == "SKY")
    assert np.array_equal(shift, np.zeros(4))
    assert np.array_equal(scale, np.ones(4))
    assert np.array_equal(width, np.zeros(4))
    assert tau_shift == tau_scale == tau_width == 0.0


def test_sky_fibers_require_valid_wavelengths_and_errors():
    """A bright extraction without a wavelength solution cannot enter the sky model."""
    from types import SimpleNamespace

    wave = np.tile(np.linspace(8500, 8700, 100), (5, 1))
    err = np.ones_like(wave)
    wave[2] = np.nan
    err[3] = np.nan
    err[4] = 0.0
    ex = SimpleNamespace(kind=np.full(5, "SKY"), wave=wave, flux=np.ones_like(wave), err=err)
    assert np.array_equal(FiberExposure.sky_fibers(ex), [0, 1])


@pytest.mark.parametrize("remaining", [1, 2])
def test_joint_wavelength_fit_rejects_fibers_that_lose_their_lines(remaining):
    """A free fiber zero point needs three lines after the last rejection, too."""
    from specforge.core.wavecal import WaveSolution
    from specforge.fiber.wavecal import joint_fit

    rng = np.random.default_rng(43)
    ny, nf = 4096, 10
    rows = np.arange(ny)
    slit = np.linspace(-1, 1, nf)
    catalog = np.linspace(8250, 9350, 21)
    truth, sols = [], {}
    for k, pos in enumerate(slit):
        coef = np.array([8800 + 0.2 * pos, 600 + 0.15 * pos, -0.5 + 0.1 * pos, 0.05])
        wave = C.chebval(2 * rows / (ny - 1) - 1, coef)
        truth.append(wave)
        pix = np.interp(catalog, wave, rows) + rng.normal(0, 0.01, len(catalog))
        if k == nf - 1:
            error = 0.7 * np.arange(-10, 11, dtype=float)
            error[10:10 + remaining] = 0.0
            pix += error
        lines = np.array(list(zip(pix, catalog)), dtype=[("pix", "f8"), ("wave", "f8")])
        sols[k] = WaveSolution(coef, ny, nlines=len(lines), lines=lines)
    wave, qc, _ = joint_fit(sols, slit, ny, deg_y=3, degrees_s=[1], nboot=20)
    assert nf - 1 not in qc and np.isnan(wave[-1]).all()
    assert len(qc) == nf - 1
    assert all(q[0] >= 3 for q in qc.values())
    assert np.nanmax(np.abs(wave[:-1] - np.array(truth)[:-1])) / 0.3 < 0.1


def test_banded_solver_matches_dense():
    """The banded Cholesky solver and its selected inverse agree with dense linear algebra."""
    rng = np.random.default_rng(0)
    n, bw = 40, 2
    M = 4 * np.eye(n)
    for k in range(1, bw + 1):
        v = rng.uniform(0.1, 0.5, n - k)
        M += np.diag(v, k) + np.diag(v, -k)
    A = np.zeros((bw + 1, n))
    for k in range(bw + 1):
        A[k, : n - k] = np.diag(M, k)
    b = rng.normal(size=n)
    x, dg = band_cholesky_solve(A, b, bw)
    assert np.allclose(x, np.linalg.solve(M, b), atol=1e-12)
    assert np.allclose(dg, np.diag(np.linalg.inv(M)), atol=1e-12)


def _synthetic_fibers(nf=12, ny=200, nx=260, spacing=6.0, sigma=2.4, seed=1, shift=0.0):
    """Gaussian fibers with random amplitudes, pixel-integrated, with Poisson and read noise.

    The fibers in the image are ``shift`` pixels from the returned traces.
    """
    rng = np.random.default_rng(seed)
    centers = 30 + spacing * np.arange(nf)
    amp = rng.uniform(200, 5000, size=(nf, ny))
    xs = np.arange(nx)
    img = np.zeros((ny, nx))
    for j in range(nf):
        c = centers[j] + shift
        a = np.array([0.5 * (erf((x + 0.5 - c) / (sigma * 2**0.5)) - erf((x - 0.5 - c) / (sigma * 2**0.5)))
                      for x in xs])
        img += amp[j][:, None] * a[None, :]
    rn = 4.0
    data = rng.poisson(img).astype(float) + rng.normal(0, rn, img.shape)
    var = np.clip(data, 0, None) + rn**2
    cc = np.zeros((nf, 2))
    cc[:, 0] = centers
    sc = np.zeros((nf, 2))
    sc[:, 0] = sigma
    return data, var, FiberTraceSet(ny, nx, cc, sc), amp, rn


def test_crosstalk_aware_extraction_is_unbiased():
    """Joint extraction of overlapping fibers is unbiased, with unit-variance pulls.

    The fibers are 2.5 sigma apart, so about 10% of the light of a fiber falls
    within the window of each neighbor. A fit of each fiber alone would be
    biased by the neighbors; the joint fit is not.
    """
    data, var, ts, amp, rn = _synthetic_fibers()
    f, v = extract_fibers(data, var, np.zeros(data.shape, np.uint8), ts, rn, bw=3)
    pull = (f - amp) / np.sqrt(v)
    assert abs(np.nanmean(pull)) < 0.1
    assert 0.85 < np.nanstd(pull) < 1.15
    # One fiber alone (no neighbors in the model) is biased by the crosstalk.
    one = FiberTraceSet(ts.ny, ts.nx, ts.center_coef[5:6], ts.sigma_coef[5:6])
    f1, _ = extract_fibers(data, var, np.zeros(data.shape, np.uint8), one, rn)
    assert np.nanmedian(f1[0] / amp[5]) > 1.05


def test_extraction_variance_derivative_removes_the_bias_of_weighted_means():
    """The variance of a fiber row follows its fitted flux; ``dvar`` gives the variance at the true flux.

    Faint fibers (30 e- per row, read noise 4 e-, pitch 5 sigma). The
    inverse-variance mean of the rows of a fiber is low by more than 0.1
    sigma of one row. With the variance moved to the true flux, it is not.
    """
    from scipy.special import erf as erf_array

    rng = np.random.default_rng(21)
    nf, ny, nx, sigma, rn, level = 8, 6000, 80, 1.25, 4.0, 30.0
    centers = 15 + 6.5 * np.arange(nf)
    edges = (np.arange(nx + 1) - 0.5 - centers[:, None]) / (sigma * 2**0.5)
    profile = (0.5 * np.diff(erf_array(edges), axis=1)).sum(axis=0)
    img = rng.poisson(np.tile(level * profile, (ny, 1))).astype(float) + rng.normal(0, rn, (ny, nx))
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], sc[:, 0] = centers, sigma
    ts = FiberTraceSet(ny, nx, cc, sc)
    f, v, dv = extract_fibers(img, np.clip(img, 0, None) + rn**2, np.zeros(img.shape, np.uint8), ts, rn, dvar=True)
    assert np.all((dv > 0.95) & (dv < 1.3))  # 1 for photon noise, about 1.15 for read noise
    sig = np.sqrt(np.median(v))
    naive = (np.sum(f / v, axis=1) / np.sum(1 / v, axis=1) - level) / sig
    assert np.mean(naive) < -0.1 and np.all(naive < -0.07)
    v_true = v + dv * (level - f)
    fixed = (np.sum(f / v_true, axis=1) / np.sum(1 / v_true, axis=1) - level) / sig
    assert np.max(np.abs(fixed)) < 0.04  # one fiber: 6000 rows, standard error 0.013
    slope = np.polyfit((f - level).ravel(), v.ravel(), 1)[0]  # the variance follows the flux of the row ...
    assert 1.0 < slope < 1.2
    assert abs(np.polyfit((f - level).ravel(), v_true.ravel(), 1)[0]) < 0.03  # ... and the corrected one does not
    assert np.std(v_true) < 0.1 * np.std(v)


def test_expected_errors_follow_the_expected_flux_and_keep_stellar_lines():
    """Errors at the expected flux: no bias of the weighted mean of a faint spectrum; a deep stellar line stays."""
    rng = np.random.default_rng(22)
    ny, read_var = 4000, 45.0
    sky = 60.0 + 300.0 * np.exp(-0.5 * ((np.arange(ny)[:, None] - np.arange(200, ny, 400)) / 1.5) ** 2).sum(axis=1)
    faint = 10.0 + 5.0 * np.sin(np.arange(ny) / 300.0)  # a faint object with a smooth spectrum
    star = 4000.0 * (1 - 0.6 * np.exp(-0.5 * ((np.arange(ny) - 2000) / 3.0) ** 2))  # a bright star with a deep line
    truth = np.array([faint, faint, star]) + sky
    flux = rng.poisson(truth).astype(float) + rng.normal(0, np.sqrt(read_var), truth.shape)
    err = np.sqrt(np.clip(flux, 0, None) + read_var)  # as from the extraction
    skies, dvar = np.tile(sky, (3, 1)), np.ones_like(flux)
    new = expected_errors(flux, err, skies, dvar)
    cont = sky < 61.0
    sigma = np.sqrt(70.0 + read_var)
    for k in (0, 1):
        obj = (flux[k] - sky)[cont]
        before = np.sum(obj / err[k][cont] ** 2) / np.sum(1 / err[k][cont] ** 2) - np.mean(faint[cont])
        after = np.sum(obj / new[k][cont] ** 2) / np.sum(1 / new[k][cont] ** 2) - np.mean(faint[cont])
        assert before / sigma < -0.06 and abs(after) / sigma < 0.03
        assert abs(np.median(new[k] ** 2 / (truth[k] + read_var)) - 1) < 0.02  # the true variance
        assert np.std(new[k] ** 2 / (truth[k] + read_var)) < 0.5 * np.std(err[k] ** 2 / (truth[k] + read_var))
    core = slice(1997, 2004)  # the line core is 100 sigma below the continuum: its variance stays
    assert np.array_equal(new[2][core], err[2][core])
    assert np.max(np.abs(new[2] ** 2 / (truth[2] + read_var) - 1)) < 0.12
    # Without the derivative of a fiber (NaN), its errors stay.
    dvar[1] = np.nan
    assert np.array_equal(expected_errors(flux, err, skies, dvar)[1], err[1])


def test_extraction_rejects_cosmic_rays():
    """Cosmic rays (1-3 pixels, 300-5000 e-) do not bias the fluxes: the fit rejects pixels beyond 6 sigma.

    Fewer than 1% of the fiber rows with a hit are more than 5 sigma off (a hit
    just below the threshold stays). With one iteration (no rejection), more
    than 10% are.
    """
    data, var, ts, amp, rn = _synthetic_fibers(ny=400)
    rng = np.random.default_rng(7)
    ny, nx = data.shape
    cr = np.zeros_like(data)
    for _ in range(150):
        y, x = rng.integers(0, ny), rng.integers(25, 105)
        dx, dy = ((1, 0), (0, 1), (1, 1))[rng.integers(0, 3)]
        for t in range(rng.integers(1, 4)):
            if y + t * dy < ny:
                cr[y + t * dy, x + t * dx] += rng.uniform(300, 5000)
    img = data + cr
    var = np.clip(img, 0, None) + rn**2  # as from the detector step: the hits add to the variance
    cen = ts.centers(np.arange(ny))
    hit = np.array([[cr[y, int(cen[j, y] - 10):int(cen[j, y] + 11)].any() for y in range(ny)]
                    for j in range(len(amp))])
    mask = np.zeros(img.shape, np.uint8)
    f, v = extract_fibers(img, var, mask, ts, rn, bw=3)
    pull = (f - amp) / np.sqrt(v)
    assert hit.sum() > 300 and np.mean(np.abs(pull[hit]) > 5) < 0.01 and abs(np.nanmean(pull[hit])) < 0.2
    f1, v1 = extract_fibers(img, var, mask, ts, rn, bw=3, niter=1)
    assert np.mean(np.abs((f1 - amp) / np.sqrt(v1))[hit] > 5) > 0.1

def test_cosmic_ray_rows_finds_spikes_and_keeps_lines():
    """Spikes of 1-2 rows (15-100 sigma) on the continuum are found; resolved lines (FWHM 3-6 rows) are kept."""
    rng = np.random.default_rng(4)
    nf, ny = 20, 3000
    y = np.arange(ny)
    flux = np.full((nf, ny), 200.0)
    for k in range(nf):
        for c in rng.uniform(20, ny - 20, 30):  # lines with peaks of up to about 1000 sigma
            flux[k] += rng.uniform(50, 20000) * np.exp(-0.5 * ((y - c) / (rng.uniform(3, 6) / 2.3548)) ** 2)
    err = np.sqrt(flux + 16.0)
    obs = flux + rng.normal(0, err)
    hit = np.zeros(obs.shape, bool)
    for _ in range(100):
        k, r, n = rng.integers(nf), rng.integers(5, ny - 6), rng.integers(1, 3)
        obs[k, r:r + n] += rng.uniform(15, 100) * err[k, r:r + n]
        hit[k, r:r + n] = True
    m = cosmic_ray_rows(obs, err)
    on_continuum = hit & (flux < 250)
    assert on_continuum.sum() > 100 and np.mean(m[on_continuum]) > 0.95
    near = hit.copy()
    near[:, 1:] |= hit[:, :-1]
    near[:, :-1] |= hit[:, 1:]
    assert (m & ~near).sum() <= 3  # false hits (the rows next to a hit can be hit too)
    # A bright spectrum with 0.3% structure at the scale of one row beyond its errors: no false hits.
    bright = 3e5 * (1 + rng.normal(0, 0.003, (nf, ny)))
    noisy = bright + rng.normal(0, np.sqrt(3e5), bright.shape)
    assert not cosmic_ray_rows(noisy, np.full(bright.shape, np.sqrt(3e5))).any()


def test_wavelength_solution_from_a_seed_of_another_night():
    """A seed solution with a shift of several pixels selects the lines; a seed of another setup stops the solution."""
    rng = np.random.default_rng(58)
    ny, nf = 4096, 6
    y = np.arange(ny)
    u = y - (ny - 1) / 2
    pix = np.sort(rng.choice(np.arange(60, ny - 60, 16), 85, replace=False)) + rng.uniform(-2, 2, 85)
    catalog = np.interp(pix, y, 6800 + 0.185 * u - 1.5e-6 * u * u)
    flux, truth = [], []
    for k in range(nf):
        shift = (k - (nf - 1) / 2) * 0.05
        f = np.full(ny, 50.0)
        for p_, amp in zip(pix, rng.uniform(1000, 3000, len(pix))):
            f += amp * np.exp(-0.5 * ((y - p_ - shift) / 1.2) ** 2)
        flux.append(f + rng.normal(0, np.sqrt(f + 16)))
        up = u - shift
        truth.append(6800 + 0.185 * up - 1.5e-6 * up * up)
    flux, truth = np.array(flux), np.array(truth)
    linelist = np.array(list(zip(catalog, np.ones(len(catalog)), ["test"] * len(catalog))),
                        dtype=[("wave", "f8"), ("intensity", "f8"), ("source", "U8")])
    var = np.maximum(flux, 0) + 16
    # The seed: the solution of another night, 7.3 pixels away, with a small error of its shape. One fiber has none.
    seed = np.array([np.interp(y - 7.3, y, t) + 0.02 * np.sin(y / 600.0) for t in truth])
    seed[2] = np.nan
    assert seed_shift(pix, seed[0], np.sort(catalog))[0] == pytest.approx(7.3 - 2.5 * 0.05, abs=0.3)
    wave, qc, boot = fiber_wavelengths(flux, var, linelist, seed)
    assert boot["seed"] and boot["seeded_fibers"] == nf - 1 and abs(boot["seed_shift_px"] - 7.3) < 0.3
    assert len(qc) == nf and np.max(np.abs(wave - truth) / 0.185) < 0.05
    # A seed of another setup matches no shift: no solution.
    wrong = np.array([8000 + 0.3 * u for _ in range(nf)])
    with pytest.raises(RuntimeError, match="match their seed"):
        fiber_wavelengths(flux, var, linelist, wrong)


def test_comb_tilt_along_the_slit():
    """The calibration fibers at the two slit ends give the mean drift and its change along the slit."""
    from specforge.fiber.pipeline import comb_tilt, slit_tilt

    rng = np.random.default_rng(31)
    x = np.r_[10 + 6.5 * np.arange(6), 5300 + 6.5 * np.arange(6)]  # six fibers at each end
    truth = -1.0 + 2.0 * (x - x.mean()) / (x.max() - x.min())  # 2 km/s from end to end
    err = np.full(12, 0.15)
    slopes, means = [], []
    for _ in range(200):
        v0, slope, slope_err, x0 = comb_tilt(x, truth + rng.normal(0, 0.15, 12), err, (0.0, 5400.0))
        slopes.append(slope * (x.max() - x.min())), means.append(v0)
    assert np.mean(slopes) == pytest.approx(2.0, abs=0.03) and np.mean(means) == pytest.approx(-1.0, abs=0.02)
    assert np.std(slopes) == pytest.approx(slope_err * (x.max() - x.min()), rel=0.35)
    assert x0 == pytest.approx(x.mean())
    # One slit end alone gives no tilt.
    assert np.isnan(comb_tilt(x[:6], truth[:6], err[:6], (0.0, 5400.0))[1])
    # The offsets of the fibers: zero at the reference position, linear across the slit; none for a wild value.
    centers = np.linspace(0, 5400, 823)
    cal = SimpleNamespace(traces=SimpleNamespace(ny=100, centers=lambda rows: centers[:, None] + 0 * rows))
    qc = dict(simcal_tilt_slope=2.0 / 5400, simcal_tilt_x0=2700.0, simcal_tilt_kms=2.0)
    tilt = slit_tilt(qc, cal)
    assert tilt[0] == pytest.approx(-1.0) and tilt[-1] == pytest.approx(1.0) and abs(tilt[411]) < 0.01
    assert slit_tilt(dict(qc, simcal_tilt_kms=40.0), cal) is None and slit_tilt({}, cal) is None


def test_master_sky_rejects_contaminated_fiber():
    """The master sky rejects a sky fiber that contains a star, and fits the sky line."""
    w = np.linspace(5570, 5590, 400)
    sky = 30 + 500 * np.exp(-0.5 * ((w - 5578.9) / 0.1) ** 2)
    waves, fluxes, errs = [], [], []
    rng = np.random.default_rng(0)
    for k in range(6):
        wk = w + 0.013 * k
        s = 30 + 500 * np.exp(-0.5 * ((wk - 5578.9) / 0.1) ** 2)
        if k == 5:
            s = s + 400  # a star in this "sky" fiber
        waves.append(wk)
        fluxes.append(s + rng.normal(0, 3, len(w)))
        errs.append(np.full(len(w), 3.0))
    model = master_sky(waves, fluxes, errs)
    assert 5 not in model.used
    assert np.std(model(w[20:-20]) - sky[20:-20]) < 5
    # The fit without one fiber is close to the full fit.
    assert np.std(model.leave_one_out(0)(w[20:-20]) - model(w[20:-20])) < 2


def test_leave_one_out_sky_requires_remaining_wavelength_coverage():
    """A held-out fiber cannot define the wavelength coverage of its reference sky."""
    waves = [6500 + np.arange(160) * 0.1 + shift for shift in (0, 1.6, 1.9, 2.2, 2.5, 2.8)]
    fluxes = [20 + 30 * np.exp(-0.5 * ((w - 6508) / 0.3) ** 2) for w in waves]
    model = master_sky(waves, fluxes, [np.ones(160) for _ in waves])
    assert len(model.used) == 6
    for held in (0, 5):
        other = [w for j, w in enumerate(waves) if j != held]
        lo, hi = min(w.min() for w in other), max(w.max() for w in other)
        probe = np.array([lo - 0.01, lo + 0.1, 6508, hi - 0.1, hi + 0.01])
        ref = model.leave_one_out(held)
        for values in (ref(probe), ref.derivative()(probe)):
            assert np.isnan(values[[0, -1]]).all()
            assert np.isfinite(values[1:-1]).all()
        assert abs(ref(6508) - 50) < 0.1


def test_sky_lines_ignore_missing_continuum_pixels():
    """Missing continuum pixels must not create emission features in nearby valid pixels."""
    sky = np.full(200, 20.0)
    sky[95:105] = 50.0
    sky[:10] = sky[40:45] = sky[-10:] = np.nan
    lines = sky_lines_only(sky)
    valid = np.isfinite(sky)
    assert np.isnan(lines[~valid]).all()
    np.testing.assert_array_equal(lines[valid], (sky - 20)[valid])
    assert np.isnan(sky_lines_only(np.full(20, np.nan))).all()


def test_slit_layout_matching_skips_dead_fibers():
    """Traces of a slit with dead fibers get the correct slots (a numbering in order would be wrong)."""
    rng = np.random.default_rng(3)
    ssn = np.repeat(np.arange(9), 15)  # 9 slitlets of 15 fibers
    nb = np.r_[0, np.cumsum(ssn[1:] != ssn[:-1])]
    pos = 10.0 * np.arange(len(ssn)) + 25.0 * nb  # pitch 10 px; slitlet gaps of 3.5 pitches (4MOST: about 4)
    alive = np.ones(len(ssn), bool)
    alive[[0, 17, 18, 60, 134]] = False  # dead fibers, two of them adjacent, one at each end
    x = pos[alive] + rng.normal(0, 0.3, alive.sum())
    slots, cost = match_slit_layout(x, ssn)
    assert np.array_equal(slots, np.nonzero(alive)[0])
    assert cost < 1.0


def test_cv_degree_finds_the_degree_of_the_dispersion():
    """Cross-validation selects the polynomial degree of the true solution, not a higher one."""
    rng = np.random.default_rng(4)
    ny, true = 4096, np.array([5480.0, 140.0, -0.8, 0.25, -0.12, 0.06])  # degree 5, Chebyshev
    lines = []
    for _ in range(20):
        pix = np.sort(rng.uniform(20, ny - 20, 50))
        disp = np.abs(C.chebval(2 * pix / (ny - 1) - 1, C.chebder(true))) * 2 / (ny - 1)
        lines.append((pix, C.chebval(2 * pix / (ny - 1) - 1, true) + rng.normal(0, 0.07, 50) * disp))
    deg, rms = cv_degree(lines, ny)
    assert deg == 5
    assert 0.06 < rms[5] < 0.09 and rms[4] > 1.5 * rms[5]


def test_clean_arc_fit_can_use_fewer_than_twenty_lines():
    """An established seed remains valid when blend removal leaves 14 clean lines."""
    ny = 4096
    rows = np.arange(ny)
    pix = np.linspace(80.3, ny - 80.2, 28)

    def truth(y):
        return 8800 + 0.3 * (np.asarray(y) - ny / 2) + 1e-6 * (np.asarray(y) - ny / 2) ** 2

    catalog = truth(pix)
    flux = 20 + np.sum(5000 * np.exp(-0.5 * ((rows[None, :] - pix[:, None]) / 1.4) ** 2), axis=0)
    linelist = np.array(list(zip(np.r_[catalog[0] - 100, catalog, catalog[-1] + 100])), dtype=[("wave", "f8")])
    args = (find_lines(flux, flux + 16, nsigma=5.0), truth, ny, linelist, 5)
    with pytest.raises(RuntimeError, match="14 matches"):
        identify_and_fit(*args, exclude=catalog[::2])
    sol = identify_and_fit(*args, exclude=catalog[::2], min_lines=12)
    assert sol.nlines == 14
    assert np.max(np.abs(sol.wavelength(rows) - truth(rows)) / 0.3) < 0.01


def test_cv_degree_uses_supported_models_on_common_fibers():
    """Sparse fibers cannot cause underdetermined fits or unequal validation samples."""
    import warnings

    rng = np.random.default_rng(21)
    lines = []
    for n in (8, 25, 30):
        pix = np.linspace(30, 4060, n)
        wave = C.chebval(2 * pix / 4095 - 1, [6500, 300, -1, 0.4]) + rng.normal(0, 0.001, n)
        lines.append((pix, wave))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        degree, errors = cv_degree(lines, 4096)
        assert (degree, errors) == cv_degree(lines[1:], 4096)
        assert np.all(np.isfinite(list(errors.values())))
        degree, errors = cv_degree(lines[:1], 4096)
        assert set(errors) == {3, 4, 5}
        assert degree in errors and np.all(np.isfinite(list(errors.values())))


def test_joint_wavelength_fit_removes_blends_from_retained_fiber_solutions():
    """Shared dispersion recovers sparse fibers without reintroducing known blended lines."""
    from specforge.core.wavecal import WaveSolution
    from specforge.fiber.wavecal import joint_fit

    rng = np.random.default_rng(19)
    ny, nf = 4096, 10
    rows = np.arange(ny)
    slit = np.linspace(-1, 1, nf)
    catalog = np.linspace(8250, 9350, 35)
    excluded = catalog[::2]
    truth, sols = [], {}
    for k, pos in enumerate(slit):
        coef = np.array([8800 + rng.normal(0, 0.2), 600 + 0.15 * pos, -0.5 + 0.1 * pos, 0.05])
        wave = C.chebval(2 * rows / (ny - 1) - 1, coef)
        truth.append(wave)
        indices = np.arange(len(catalog))
        if k == nf - 2:
            indices = np.array([0, 1, 8, 9, 16, 17, 24])  # three clean lines: insufficient for an individual cubic
        elif k == nf - 1:
            indices = np.arange(0, 12, 2)  # no clean lines: this fiber must remain unsolved
        lam = catalog[indices]
        pix = np.interp(lam, wave, rows) + rng.normal(0, 0.02, len(lam))
        pix += 0.8 * np.isin(lam, excluded)
        lines = np.array(list(zip(pix, lam)), dtype=[("pix", "f8"), ("wave", "f8")])
        sols[k] = WaveSolution(coef, ny, nlines=len(lines), lines=lines)
    kwargs = dict(deg_y=3, degrees_s=[1], nboot=20)
    bad, _, _ = joint_fit(sols, slit, ny, **kwargs)
    good, qc, info = joint_fit(sols, slit, ny, exclude=excluded, **kwargs)
    assert np.nanmedian(np.abs(bad[:-1] - np.array(truth)[:-1])) / 0.3 > 0.2
    assert np.nanmax(np.abs(good[:-1] - np.array(truth)[:-1])) / 0.3 < 0.1
    assert nf - 2 in qc and nf - 1 not in qc and np.isnan(good[-1]).all()
    assert info["excluded_from_retained_fits"] > 0
    assert sols[nf - 2].nlines == 7  # the caller's seed solutions remain available


class _Lines:
    def __init__(self, wave, resid):
        self.lines = np.zeros(len(wave), dtype=[("wave", "f8"), ("resid_pix", "f8")])
        self.lines["wave"], self.lines["resid_pix"] = wave, resid


def test_common_offsets_are_medians_over_fibers():
    """The common offset of a catalog line is its median residual over the fibers that found it."""
    rng = np.random.default_rng(5)
    cat, offset = np.array([5000.0, 5001.0, 5002.0]), np.array([0.3, -0.05, 0.0])
    sols = {k: _Lines(cat[:2] if k % 5 == 0 else cat, offset[:2] + rng.normal(0, 0.01, 2) if k % 5 == 0 else
                      offset + rng.normal(0, 0.01, 3)) for k in range(30)}
    u, med = common_offsets(sols)
    assert np.allclose(u, cat) and np.allclose(med, offset, atol=0.01)


def test_sky_line_fit_recovers_shift_and_throughput():
    """The sky-line fit measures a fiber's wavelength shift and throughput under a stellar spectrum."""
    rng = np.random.default_rng(6)
    w = np.linspace(8500, 8700, 1600)
    lines = rng.uniform(8505, 8695, 25)

    def sky(x):
        return 20 + sum(300 * np.exp(-0.5 * ((x - c) / 0.23) ** 2) for c in lines)

    model = master_sky([w + 0.01 * k for k in range(8)],
                       [sky(w + 0.01 * k) + rng.normal(0, 3, len(w)) for k in range(8)],
                       [np.full(len(w), 3.0)] * 8)
    shift, scale = 0.02, 0.93  # Angstrom (0.16 pixel) and throughput
    star = 2000 * (1 - 0.4 * np.exp(-0.5 * ((w - 8542) / 0.6) ** 2)) * (1 + 0.1 * (w - 8600) / 100)
    err = np.sqrt(star + 300) / 3
    flux = scale * sky(w + shift) + star + rng.normal(0, 1, len(w)) * err
    r = fit_sky_lines(w, flux, err, model)
    assert abs(r["shift"] - shift) < 3 * r["shift_err"] and r["shift_err"] < 0.004
    assert abs(r["scale"] - scale) < 3 * r["scale_err"] and r["scale_err"] < 0.02


def test_sky_line_fit_measures_the_line_width_and_keeps_the_throughput():
    """A fiber with wider lines than the sky model: the fit gives the width term and the true throughput.

    A fit of the amplitude alone gives a throughput that is too low, because
    the peaks of wide lines are lower.
    """
    rng = np.random.default_rng(16)
    w = np.linspace(8500, 8700, 1600)
    lines = rng.uniform(8505, 8695, 25)

    def sky(x, sigma):
        return 20 + sum(300 * 0.23 / sigma * np.exp(-0.5 * ((x - c) / sigma) ** 2) for c in lines)  # same line flux

    model = master_sky([w + 0.01 * k for k in range(8)],
                       [sky(w + 0.01 * k, 0.23) + rng.normal(0, 2, len(w)) for k in range(8)],
                       [np.full(len(w), 2.0)] * 8)
    scale, sigma = 0.93, 0.245  # the lines of this fiber are 6.5% wider
    err = np.full(len(w), 2.0)
    flux = scale * sky(w, sigma) + rng.normal(0, 1, len(w)) * err
    r = fit_sky_lines(w, flux, err, model)
    truth = 0.5 * (sigma**2 - 0.23**2)
    # The width term is the first order of the broadening: 10% low for lines that are 6.5% wider.
    assert 0.82 * truth < r["width"] < 1.05 * truth and r["width_err"] < 0.1 * truth
    assert abs(r["scale"] - scale) < 0.008
    assert abs(r["shift"]) < max(3 * r["shift_err"], 0.002)
    S = model(w)
    ok = np.isfinite(S)
    amplitude = np.linalg.lstsq(np.vstack([S[ok] - 20, np.ones(ok.sum())]).T, flux[ok], rcond=None)[0][0]
    assert amplitude < scale - 0.02  # the bias of a fit without the width term
    # The sky of the fiber, S + b S'', leaves smaller residuals on the lines than the scaled model.
    d2 = model.second(w)
    line = ok & (S > 60) & np.isfinite(d2)
    with_width = (flux / r["scale"] - S - r["width"] * d2)[line]
    without = (flux / amplitude - S)[line]
    assert np.std(with_width) < 0.6 * np.std(without)
    # A fiber with the line width of the model: no width, the same throughput.
    r0 = fit_sky_lines(w, scale * sky(w, 0.23) + rng.normal(0, 1, len(w)) * err, err, model)
    assert abs(r0["width"]) < 3 * r0["width_err"] and abs(r0["scale"] - scale) < 3 * r0["scale_err"]


def test_sky_subtraction_with_line_widths_that_change_along_the_slit():
    """Sky fibers with line widths that change along the slit: the width term brings the chi^2 of the sky to 1."""
    from types import SimpleNamespace
    from specforge.fiber.pipeline import block_shifts, combine_fibers, subtract_sky

    rng = np.random.default_rng(17)
    nf, ny = 40, 1600
    w0 = np.linspace(8500, 8700, ny)
    lines = rng.uniform(8505, 8695, 25)
    amp = rng.uniform(200, 3000, 25)
    sigmas = 0.23 * (1 + 0.05 * np.cos(np.arange(nf) / nf * 2 * np.pi))  # +-5% along the slit
    wave = np.array([w0 + 0.013 * (k % 9) for k in range(nf)])
    truth = np.array([40 + (amp * 0.23 / sg * np.exp(-0.5 * ((wv[:, None] - lines) / sg) ** 2)).sum(axis=1)
                      for wv, sg in zip(wave, sigmas)])
    err = np.sqrt(truth + 30.0)
    kind = np.array(["SKY"] * nf, dtype="U8")  # room for "OBJECT"
    kind[::4] = "OBJECT"  # faint targets: their fibers have the sky only
    ex = SimpleNamespace(kind=kind, wave=wave, flux=truth + rng.normal(0, 1, truth.shape) * err, err=err,
                         sysvar=None, dvar=np.zeros_like(truth), resolution=18000.0, ra=np.full(nf, np.nan),
                         dec=np.full(nf, np.nan), sky_fibers=lambda: np.nonzero(kind == "SKY")[0])
    corr = measure_sky_lines(ex)
    shift, width, _, tau_width = block_shifts([corr], kind == "SKY")
    scale, _ = combine_fibers([corr[:, 2:4]], kind == "SKY")
    expected = 0.5 * (sigmas**2 - np.mean(sigmas[kind == "SKY"] ** 2))
    assert np.corrcoef(width, expected)[0, 1] > 0.95 and tau_width > 0.5 * np.std(expected)
    assert np.std(width - expected) < 0.25 * np.std(expected)
    assert np.std(scale - 1) < 0.005  # the same throughput for wide and narrow lines
    plain = subtract_sky(ex, shift, scale, 0.1)
    fitted = subtract_sky(ex, shift, scale, 0.1, width)
    assert plain[5]["sky_chi2"] > 1.1 and abs(fitted[5]["sky_chi2"] - 1) < 0.05
    assert fitted[5]["sky_line_err"] < 0.4 * plain[5]["sky_line_err"]  # the model error of the lines
    for k in np.nonzero(kind == "OBJECT")[0]:  # the fibers that are not in the sky model
        z_plain = (plain[1][k] - plain[4][k]) / err[k]
        z = (fitted[1][k] - fitted[4][k]) / err[k]
        assert np.nanstd(z) < 1.08 and np.nanstd(z) <= np.nanstd(z_plain) + 0.01


def test_shrinkage_keeps_precise_values_and_damps_noisy_ones():
    """Empirical Bayes shrinkage: precise values stay, values with large errors move to the mean."""
    rng = np.random.default_rng(7)
    true = rng.normal(0, 0.05, 200)
    err = np.where(np.arange(200) < 100, 0.005, 0.5)
    v = true + rng.normal(0, 1, 200) * err
    out, post, m, tau = shrink(v, err, np.arange(200) < 100)
    assert abs(tau - 0.05) < 0.01
    assert np.std(out[:100] - true[:100]) < 0.007  # precise: unchanged
    assert np.std(out[100:] - true[100:]) < 0.06 < np.std(v[100:] - true[100:])  # noisy: better than the raw values


def test_shrinkage_ignores_a_failed_measurement():
    """One failed reference value (far off, small error) does not raise tau, and it gets the mean."""
    rng = np.random.default_rng(8)
    true = rng.normal(0, 0.02, 30)
    err = np.full(30, 0.01)
    v = true + rng.normal(0, 1, 30) * err
    v[5] = 3.0  # a failed measurement with a small error
    out, post, m, tau = shrink(v, err, np.ones(30, bool))
    assert tau < 0.04 and abs(m) < 0.02
    assert abs(out[5] - m) < 1e-12  # no correction for the failed fiber
    v[5], err[5] = 8.0, 3.0  # a value far off, but with a large error: it must not raise tau
    out, post, m, tau = shrink(v, err, np.ones(30, bool))
    assert tau < 0.04


def test_shrinkage_keeps_precise_values_where_the_fibers_scatter_more():
    """A fiber at the field edge, 25% off the mean with a small error, keeps its value with the local scatter."""
    rng = np.random.default_rng(9)
    v = 1.0 + rng.normal(0, 0.03, 40)
    err = np.full(40, 0.003)
    v[0] = 1.25
    out, _, m, tau = shrink(v, err, np.arange(40) > 0)
    assert abs(out[0] - m) < 1e-12  # one scatter for all fibers: a failed measurement
    out, _, _, _ = shrink(v, err, np.arange(40) > 0, tau_min=np.where(np.arange(40) == 0, 0.15, 0.0))
    assert abs(out[0] - 1.25) < 0.001
    assert np.allclose(out[1:], shrink(v, err, np.arange(40) > 0)[0][1:])  # the other fibers do not change


def test_sky_zero_point_recovers_a_velocity_shift():
    """A sky made from the catalog lines, shifted by 0.4 km/s, gives that zero point (OH lines near 8700 A)."""
    rng = np.random.default_rng(8)
    R, v_true = 17000.0, 0.4
    w = np.linspace(8500, 8990, 4096)
    cat = load_linelist("sky_vacuum.csv", (8480, 9010))
    sig = 8750.0 / R / 2.3548
    sky = 50 + sum(I * 400 * np.exp(-0.5 * ((w - lam * (1 + v_true / 299792.458)) / sig) ** 2)
                   for lam, I in zip(cat["wave"], cat["intensity"]))
    var = sky / 20.0  # the variance of a master sky from 20 fibers
    model = master_sky([w], [sky + rng.normal(0, 1, len(w)) * np.sqrt(var)], [np.sqrt(var)])
    v, err, segs = sky_zero_point(model, w, var, R, sys_kms=0.1)
    assert len(segs) >= 3
    assert abs(v - v_true) < max(3 * err, 0.03)


def test_master_sky_is_not_pulled_down_by_errors_that_follow_the_noise():
    """Injected truth: faint sky fibers whose errors come from their own counts give an unbiased sky."""
    rng = np.random.default_rng(11)
    nfiber, npix, read_var = 60, 1200, 50.0
    w0 = np.linspace(7000, 7360, npix)
    line = 400.0 * np.exp(-0.5 * ((w0[:, None] - np.array([7100.0, 7250.0])) / 0.5) ** 2).sum(axis=1)
    waves, fluxes, errs, truths = [], [], [], []
    for k in range(nfiber):
        w = w0 + 0.3 * k / nfiber
        truth = 20.0 + 400.0 * np.exp(-0.5 * ((w[:, None] - np.array([7100.0, 7250.0])) / 0.5) ** 2).sum(axis=1)
        f = rng.poisson(truth + 30.0) - 30.0 + rng.normal(0, np.sqrt(read_var - 30.0), npix)
        waves.append(w), fluxes.append(f), truths.append(truth)
        errs.append(np.sqrt(np.clip(f, 0, None) + read_var))  # as in an extraction: the variance follows the counts
    cont = line < 1.0
    sigma = np.sqrt(20.0 + read_var)
    # The inverse-variance mean with these errors is low by more than 0.1 sigma: the test can see the bias.
    f, e = np.array(fluxes), np.array(errs)
    naive = (f / e**2).sum(axis=0) / (1 / e**2).sum(axis=0)
    assert np.mean(naive[cont] - 20.0) / sigma < -0.1
    model = master_sky(waves, fluxes, errs)
    bias = np.mean([np.nanmean((model(w) - t)[cont]) for w, t in zip(waves, truths)]) / sigma
    assert abs(bias) < 0.02
    peak = np.mean([np.nanmax(model(w)) / np.max(t) for w, t in zip(waves, truths)])
    assert abs(peak - 1) < 0.02  # the lines keep their flux
    # The leave-one-out sky of a fiber does not depend on that fiber.
    assert abs(np.nanmean((model.leave_one_out(0)(waves[0]) - truths[0])[cont])) / sigma < 0.05


def test_drift_model_fills_gaps_and_rejects_outliers():
    """The drift of an exposure without sky lines comes from its neighbors in time; a 5-sigma outlier is rejected."""
    mjd = 55927.0 + np.array([0.0, 2.0, 4.0, 6.0, 8.0, 10.0]) / 1440.0
    dv = np.array([np.nan, 0.40, 0.45, 1.20, 0.38, 0.42])
    err = np.array([np.nan, 0.1, 0.1, 0.1, 0.1, 0.1])
    mean, sd = drift_model(mjd, dv, err)
    assert np.all(np.abs(mean - 0.41) < 0.05)
    assert sd[0] < 0.1  # the first exposure is constrained by the others


def test_drift_model_with_a_prior_on_the_mean_does_not_pull_a_night_toward_zero():
    """A night with a mean drift of -2 km/s: the zero-mean model is biased; a wide prior on the mean is not."""
    rng = np.random.default_rng(3)
    mjd = 60000.0 + np.arange(20) * 20.0 / 1440.0
    truth = -2.0 + 0.5 * np.sin(np.arange(20) / 6.0)
    err = np.full(20, 0.3)
    dv = truth + rng.normal(0, 0.3, 20)
    biased, _ = drift_model(mjd, dv, err)
    mean, sd = drift_model(mjd, dv, err, mean_tau=4.0)
    assert np.mean(biased - truth) > 0.05  # toward zero
    assert abs(np.mean(mean - truth)) < 0.08 and abs(mean[0] - truth[0]) < 3 * sd[0]
    assert np.sqrt(np.mean((mean - truth) ** 2)) < 0.2  # better than one measurement
    # No measurement: the prior, with its scatter.
    mean, sd = drift_model(mjd[:3], np.full(3, np.nan), np.full(3, np.nan), mean_tau=4.0)
    assert np.all(mean == 0) and np.allclose(sd, np.hypot(4.0, 0.5))


def test_comb_zero_points_follow_the_comb_and_take_the_offset_from_the_sky():
    """Zero point = comb drift + lamp-to-sky offset; an arm without sky lines gets the prior offset."""
    rng = np.random.default_rng(5)
    n = 24
    mjd = 60000.0 + np.arange(n) * 20.0 / 1440.0
    drift = -2.5 + 2.0 * np.arange(n) / n + rng.normal(0, 0.3, n)  # the spectrograph: not smooth in time
    offset = -0.8 + 0.2 * np.sin(np.arange(n) / 8.0)  # lamp to sky: slow
    truth = drift + offset
    comb = np.column_stack([drift + rng.normal(0, 0.1, n), np.full(n, 0.1)])
    sky = np.column_stack([truth + rng.normal(0, 0.3, n), np.full(n, 0.3)])
    applied, error, off, source = comb_zero_points(mjd, sky, comb)
    assert source == "COMB+SKY"
    rms = np.sqrt(np.mean((applied - truth) ** 2))
    assert rms < 0.2 and rms < 0.7 * np.sqrt(np.mean((sky[:, 0] - truth) ** 2))  # better than the sky lines alone
    assert abs(np.mean(applied - truth)) < 0.08
    assert 0.5 < np.mean(((applied - truth) / error) ** 2) < 1.6  # the errors describe the scatter
    assert np.max(np.abs(off - offset)) < 0.35
    # One wrong sky zero point does not move its exposure.
    bad = sky.copy()
    bad[10, 0] += 5.0
    applied_bad = comb_zero_points(mjd, bad, comb)[0]
    assert abs(applied_bad[10] - truth[10]) < 0.4
    # Sky lines in three exposures only: the other exposures get the comb drift and the offset of these three.
    few = np.full((n, 2), np.nan)
    few[[2, 11, 20]] = sky[[2, 11, 20]]
    applied, error, _, source = comb_zero_points(mjd, few, comb)
    assert source == "COMB+SKY" and np.sqrt(np.mean((applied - truth) ** 2)) < 0.35
    # No sky lines: the comb drift plus the measured offset of the spectrograph, with its scatter in the error.
    none = np.full((n, 2), np.nan)
    applied, error, off, source = comb_zero_points(mjd, none, comb, offset_prior=(-0.76, 0.25))
    assert source == "COMB" and np.allclose(applied, comb[:, 0] - 0.76) and np.allclose(off, -0.76)
    assert np.allclose(error, np.sqrt(0.1**2 + 0.25**2 + 0.3**2))
    assert abs(np.mean(applied - truth)) < 0.15
    # No sky lines and no measured offset: the comb drift, with an error that says so.
    applied, error, _, source = comb_zero_points(mjd, none, comb)
    assert source == "COMB" and np.allclose(applied, comb[:, 0]) and np.all(error > 1.0)
    # The independent part of the error: the differences of the zero points of two exposures follow it, and the
    # shared offset is not in it. Without sky lines it is the error of the comb drift.
    applied, error, _, _, independent = comb_zero_points(mjd, sky, comb, pair=True)
    assert np.all(independent <= error + 1e-12) and np.all(independent >= 0.1 * error)
    noise = applied - truth
    ratio = np.diff(noise) / np.hypot(independent[1:], independent[:-1])
    assert 0.6 < np.std(ratio) < 1.4
    assert np.allclose(comb_zero_points(mjd, none, comb, offset_prior=(-0.76, 0.25), pair=True)[4], 0.1)


def test_comb_drift_errors_remove_the_constant_of_each_fiber():
    """Each calibration fiber has a constant offset: the error of the drift is the scatter without the constants."""
    from specforge.fiber.pipeline import comb_drift_errors

    rng = np.random.default_rng(14)
    m, n = 17, 12
    constant = rng.normal(0, 0.3, n)
    noise = 0.03
    qc, fibers = [], []
    for i in range(m):
        resid = constant + rng.normal(0, noise, n)
        resid -= resid.mean()
        qc.append(dict(simcal_drift_kms=0.1 * i, simcal_drift_err_kms=float(np.std(resid, ddof=1) / np.sqrt(n))))
        fibers.append(dict(residuals={k: float(r) for k, r in enumerate(resid)}, terms=1))
    out = comb_drift_errors([dict(q) for q in qc], fibers)
    plain = np.array([q["simcal_drift_err_kms"] for q in qc])
    new = np.array([q["simcal_drift_err_kms"] for q in out])
    assert np.median(plain) == pytest.approx(np.std(constant, ddof=1) / np.sqrt(n), rel=0.2)  # the constants
    assert np.median(new) == pytest.approx(noise / np.sqrt(n), rel=0.3)  # the noise of the drift
    assert all(q["simcal_drift_scatter_kms"] == p for q, p in zip(out, plain))
    assert [q["simcal_drift_kms"] for q in out] == [q["simcal_drift_kms"] for q in qc]  # the drift does not change
    # A fiber without a comb in one exposure: the others still give the error. Too few exposures: no change.
    del fibers[3]["residuals"][5]
    assert np.isfinite(comb_drift_errors([dict(q) for q in qc], fibers)[3]["simcal_drift_err_kms"])
    few = comb_drift_errors([dict(q) for q in qc[:2]], fibers[:2])
    assert [q["simcal_drift_err_kms"] for q in few] == list(plain[:2])
    assert comb_drift_errors([{}, {}], [{}, {}]) == [{}, {}]


def test_trace_offset_measures_a_shift():
    """A frame whose fibers sit 0.2 pixel from the traces gives that shift (two iterations)."""
    img, _, ts, _, _ = _synthetic_fibers(nf=12, ny=200, nx=260, spacing=14.0, sigma=2.4, shift=0.2)
    dx = trace_offset(img, ts, min_counts=1e3, band=20)
    dx += trace_offset(img, ts.shifted(dx), min_counts=1e3, band=20)
    assert abs(dx - 0.2) < 0.02


def test_sky_model_error_recovers_extra_variance():
    """The sky model error (lines, fraction of the sky, offset) of synthetic residuals; cross-validated chi^2 of 1."""
    rng = np.random.default_rng(9)

    def parts(eps, frac, sig_a, level):
        out = []
        for _ in range(20):
            sky = level(np.arange(3000.0))
            e2 = np.full(3000, 4.0) + 0.01 * sky
            sl = np.where(np.arange(3000) % 100 < 10, 200.0, 0.0)  # sky lines on 10% of the pixels
            r = rng.normal(0, np.sqrt(e2 + (eps * sl) ** 2 + (frac * sky) ** 2 + sig_a**2))
            out.append((r, e2, sl, sky))
        return out

    # A sky level that changes along the arm: the three terms are separate.
    eps, frac, sig_a, chi2 = sky_model_error(parts(0.05, 0.04, 1.5, lambda x: 20.0 + 0.1 * x))
    assert abs(eps - 0.05) < 0.012 and abs(frac - 0.04) < 0.008 and abs(sig_a - 1.5) < 0.6
    assert abs(chi2 - 1.0) < 0.1
    # Only an offset: no term with the sky level.
    eps, frac, sig_a, chi2 = sky_model_error(parts(0.05, 0.0, 1.5, lambda x: 20.0 + 0.1 * x))
    assert abs(eps - 0.05) < 0.012 and frac < 0.006 and abs(sig_a - 1.5) < 0.25 and abs(chi2 - 1.0) < 0.1
    # Only a fraction of the sky: the chi^2 stays 1 over the range of the sky level.
    p = parts(0.0, 0.06, 0.0, lambda x: 5.0 + 0.2 * x)
    eps, frac, sig_a, chi2 = sky_model_error(p)
    assert abs(frac - 0.06) < 0.012 and abs(chi2 - 1.0) < 0.1
    bright = [(r[2500:], e[2500:], sl[2500:], s[2500:]) for r, e, sl, s in p]
    faint = [(r[:500], e[:500], sl[:500], s[:500]) for r, e, sl, s in p]
    from specforge.fiber.pipeline import _chi2
    assert abs(_chi2(bright, eps, frac, sig_a) - 1) < 0.15 and abs(_chi2(faint, eps, frac, sig_a) - 1) < 0.2
    # A flat sky level: one constant term, as before.
    eps, frac, sig_a, chi2 = sky_model_error(parts(0.05, 0.0, 1.5, lambda x: 30.0 + 0 * x))
    assert frac == 0.0 and abs(sig_a - 1.5) < 0.2 and abs(eps - 0.05) < 0.012 and abs(chi2 - 1.0) < 0.1


# A Gaussian profile template (``fiber.trace.profile_template``): the profile of the fibers of these tests.
_U = np.arange(-6.0, 6.0 + 1e-9, 0.01)
GAUSSIAN = (_U, np.exp(-0.5 * _U**2) / np.sqrt(2 * np.pi))


def test_halo_image_agrees_with_neighbor_light():
    """The extraction of the halo image gives c1 * neighbor_light in every fiber (weights set by the read noise)."""
    nf, ny, pitch, sigma, c1 = 30, 40, 14.0, 2.4, 1e-3
    nx = int(60 + pitch * nf)
    centers = 30 + pitch * np.arange(nf)
    amp = np.full((nf, ny), 10.0)
    amp[10] = 1e5  # one bright fiber
    xs = np.arange(nx)
    img = np.zeros((ny, nx))
    for j in range(nf):
        a = [0.5 * (erf((x + 0.5 - centers[j]) / (sigma * 2**0.5)) - erf((x - 0.5 - centers[j]) / (sigma * 2**0.5)))
             for x in xs]
        img += amp[j][:, None] * np.array(a)[None, :]
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], sc[:, 0] = centers, sigma
    ts = FiberTraceSet(ny, nx, cc, sc)
    profile = ((1.0, 2.0, 4.0, 8.0), (1.0, 0.5, 0.2, 0.05))
    var, mask = np.full(img.shape, 900.0), np.zeros(img.shape, np.uint8)
    f0, _ = extract_fibers(img, var, mask, ts, 30.0)
    f1, _ = extract_fibers(img + halo_image(amp, ts, c1, nx, profile, GAUSSIAN), var, mask, ts, 30.0)
    expected = c1 * neighbor_light(amp, ts, profile)
    ratio = np.median(f1 - f0, axis=1) / np.median(expected, axis=1)
    d = np.abs(np.arange(nf) - 10)
    assert np.all(np.abs(ratio[(d >= 2) & (d <= 7)] - 1) < 0.03)
    assert np.all(np.abs(ratio[d == 1] - 1) < 0.1)  # the halo is curved across the profile of the next fiber


def test_halo_weight_interpolates_and_tapers():
    """The halo weight interpolates log w, keeps the first value below one pitch, and falls to 0 after the table."""
    profile = ((1.0, 2.0, 4.0), (1.0, 0.5, 0.2))
    w = halo_weight(np.array([0.8, 1.0, 1.5, 3.0, 4.0, 5.0, 6.0, 7.0]), profile)
    assert np.allclose(w[:2], 1.0)
    assert np.isclose(w[2], np.sqrt(0.5))  # halfway in log w
    assert np.isclose(w[3], np.sqrt(0.5 * 0.2))
    assert np.isclose(w[4], 0.2) and np.isclose(w[5], 0.1)  # linear taper over 2 pitches
    assert w[6] == 0 and w[7] == 0


def test_fit_crosstalk_recovers_the_halo_coefficient():
    """Sky fibers next to a bright star get c1 * neighbor light; fit_crosstalk recovers c1 within its error."""
    rng = np.random.default_rng(11)
    nf, ny, pitch, c1_true = 40, 800, 14.0, 1.2e-3
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], sc[:, 0] = 30 + pitch * np.arange(nf), 2.4
    traces = FiberTraceSet(ny, int(60 + pitch * nf), cc, sc)
    profile = ((1.0, 2.0, 4.0, 8.0), (1.0, 0.5, 0.2, 0.05))
    wave = np.tile(np.linspace(8500.0, 8560.0, ny), (nf, 1))
    sky = 100 + 3000 * np.exp(-0.5 * ((wave - 8530.0) / 0.3) ** 2)  # continuum and one sky line
    kind = np.array(["SKY" if k % 2 else "OBJECT" for k in range(nf)])
    star = np.where(kind == "OBJECT", 300.0, 0.0)[:, None] * np.ones(ny)
    star[10] = 2e5  # a bright star with sky fibers on both sides
    clean = sky + star
    raw = clean + c1_true * neighbor_light(clean, traces, profile)
    err = np.sqrt(raw + 16.0)
    ex = FiberExposure(None, None, wave, raw + rng.normal(0, 1, raw.shape) * err, err, kind, np.array([""] * nf),
                       np.full(nf, np.nan), np.full(nf, np.nan), 17000.0, leak=np.ones((nf, ny)),
                       sat_counts=np.zeros((nf, ny)), assigned=kind, dvar=np.zeros((nf, ny)),
                       converged=np.ones(nf, bool))
    cal = FiberCalibration("test", traces, None, np.ones((nf, ny)), np.ones((nf, ny)), wave, np.arange(1, nf + 1), {},
                           np.zeros((nf, 2)), np.zeros(0), np.full(nf, np.nan))
    c1, c1_err = fit_crosstalk([ex], cal, profile)
    assert abs(c1 - c1_true) < max(3 * c1_err, 0.05 * c1_true)


def test_neighbor_light_in_two_parts():
    """The light of the fibers within 5 pitches and of the others: the parts add up to the total."""
    rng = np.random.default_rng(13)
    nf, ny, pitch = 160, 60, 7.0
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], sc[:, 0] = 30 + pitch * np.arange(nf), 1.4
    traces = FiberTraceSet(ny, int(60 + pitch * nf), cc, sc)
    profile = (tuple(float(d) for d in range(1, 21)), tuple(np.geomspace(1.0, 0.02, 20)))
    rows = (((0.2, 0.8), (0.1, -0.1)), ((0.5,), (0.05,)), ((0.5,), (0.02,)), ((0.5,), (0.01,)))
    clean = np.full((nf, ny), 100.0)
    clean[::2] += rng.lognormal(8.0, 1.5, nf // 2)[:, None]
    for kw in ({}, dict(rows=rows), dict(along=1.0), dict(rows=rows, along=1.0)):
        near, far = neighbor_light(clean, traces, profile, parts=True, **kw)
        assert np.allclose(near + far, neighbor_light(clean, traces, profile, **kw)) and np.all(near >= 0)
    # A fiber alone: its neighbors to 5 pitches get the near part, from 6 pitches the far part.
    one = np.zeros((nf, ny))
    one[80] = 1000.0
    near, far = neighbor_light(one, traces, profile, parts=True)
    assert near[85, 0] > 0 and far[85, 0] == pytest.approx(0.0, abs=1e-9)
    assert near[86, 0] == pytest.approx(0.0, abs=1e-9) and far[86, 0] > 0
    assert far[75, 0] == pytest.approx(0.0, abs=1e-9) and near[80, 0] == 0.0
    for empty in (np.zeros((nf, ny)), np.zeros((1, ny))):
        tr = traces if len(empty) > 1 else FiberTraceSet(ny, 100, cc[:1], sc[:1])
        parts = neighbor_light(empty, tr, profile, along=1.0, parts=True)
        assert len(parts) == 2 and all(part.shape == empty.shape and not part.any() for part in parts)


def test_leak_factor_makes_the_halo_correction_exact_for_bright_fibers():
    """With Poisson weights, a bright fiber picks up more of a halo (up to 1.7 times); c1 * neighbor_light * leak gives
    it to 10% (the halo is not flat across the fiber, which the leak factor neglects)."""
    nf, ny, pitch, sigma, c1 = 24, 30, 14.26, 2.18, 1e-3
    nx = int(60 + pitch * nf)
    centers = 30 + pitch * np.arange(nf)
    xs = np.arange(nx)
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], sc[:, 0] = centers, sigma
    ts = FiberTraceSet(ny, nx, cc, sc)
    profile = ((1.0, 2.0, 4.0, 8.0), (1.0, 0.5, 0.2, 0.05))
    d = np.abs(np.arange(nf) - 10)
    for level in (0.0, 3000.0, 30000.0):  # the light of the fibers that receive the halo
        amp = np.full((nf, ny), level)
        amp[10] = 3e5  # a bright star
        img = np.zeros((ny, nx))
        for j in range(nf):
            a = [0.5 * (erf((x + 0.5 - centers[j]) / (sigma * 2**0.5)) - erf((x - 0.5 - centers[j]) / (sigma * 2**0.5)))
                 for x in xs]
            img += amp[j][:, None] * np.array(a)[None, :]
        mask = np.zeros(img.shape, np.uint8)
        f0, _ = extract_fibers(img, img + 18.5, mask, ts, 4.3)
        f1, _, leak = extract_fibers(img + halo_image(amp, ts, c1, nx, profile, GAUSSIAN), img + 18.5, mask, ts, 4.3,
                                     leak=True)
        expected = c1 * neighbor_light(amp, ts, profile) * leak
        ratio = np.median(f1 - f0, axis=1)[(d >= 2) & (d <= 8)] / np.median(expected, axis=1)[(d >= 2) & (d <= 8)]
        assert np.all(np.abs(ratio - 1) < 0.1)


def test_saturated_counts_marks_only_the_saturated_fiber_rows():
    from types import SimpleNamespace

    from specforge.core.detector import MASK_SAT

    data, var, traces, amp, rn = _synthetic_fibers(nf=6, ny=50)
    mask = np.zeros(data.shape, np.uint8)
    x = int(round(traces.center(2, 10)))
    mask[10, x] = MASK_SAT  # the center pixel of fiber 2 in row 10
    mask[30, x + 1] = MASK_SAT  # 1 pixel from fiber 2, 5 pixels (more than 2 sigma) from fiber 3
    data[10, x] = data[30, x + 1] = 50000.0
    out = saturated_counts(SimpleNamespace(data=data, mask=mask), traces)
    hit = np.argwhere(out > 0)
    assert {tuple(h) for h in hit} == {(2, 10), (2, 30)}
    assert np.isclose(out[2, 10], 50000.0 * np.sqrt(2 * np.pi) * traces.sigma(2, 10))


def test_sky_fibers_next_to_a_lit_lamp_fiber_are_not_used():
    nfib, ny = 20, 100
    flux = np.full((nfib, ny), 10.0)
    kind = np.array(["SKY"] * nfib, dtype=object)
    kind[10] = "SIMCAL"
    ex = FiberExposure(None, {"OBJECT": "f"}, np.ones((nfib, ny)), flux, np.ones((nfib, ny)), kind,
                       np.array([""] * nfib), np.zeros(nfib), np.zeros(nfib), 20000.0, leak=np.ones((nfib, ny)),
                       sat_counts=np.zeros((nfib, ny)), assigned=kind, dvar=np.zeros((nfib, ny)),
                       converged=np.ones(nfib, bool))
    assert len(ex.sky_fibers()) == nfib - 1  # lamp off: every sky fiber
    flux[10] = 1e4  # lamp on
    assert set(ex.sky_fibers()) == set(range(nfib)) - set(range(7, 14))


def _fiber_image(level, traces, shape):
    """Fibers with the profile ``shape(u)`` (unit integral), integrated over each pixel; ``level`` per fiber."""
    grid = np.arange(-5, 5 + 1e-9, 0.05)
    norm = np.trapezoid(shape(grid), grid)
    y = np.arange(traces.ny)
    c, s = traces.centers(y), traces.sigmas(y)
    image = np.zeros((traces.ny, traces.nx))
    for offset in np.linspace(-0.475, 0.475, 20):
        x = np.arange(traces.nx)[None, :] + offset
        for j, a in enumerate(level):
            image += a / s[j][:, None] * shape((x - c[j][:, None]) / s[j][:, None]) / norm / 20
    return image


def test_peak_floor_keeps_the_wings_of_a_star_narrower_than_the_flat():
    """A stellar profile 10% narrower than the lamp profile: the rejection must not bias the flux.

    Starlight and lamp light fill a fiber differently, so the profile of a
    star differs from the flat in the wings. Without the model error relative
    to the peak, the 6-sigma rejection removes wing pixels that depend on the
    flux, and the flux of a bright star is biased by about 2%.
    """
    from specforge.fiber.trace import fit_profile_template, profile_template

    def lamp(u):
        return np.exp(-np.abs(u) ** 2.5 / 2.5)

    ny, nf, sigma, pitch = 512, 14, 2.0, 12.0
    cc, sc = np.zeros((nf, 2)), np.zeros((nf, 2))
    cc[:, 0], cc[:, 1], sc[:, 0] = 20.3 + pitch * np.arange(nf), 1.5, sigma
    ts = FiberTraceSet(ny, int(40 + pitch * nf), cc, sc)
    flat = _fiber_image(np.random.default_rng(5).uniform(0.7, 1.3, nf) * 2e5, ts, lamp)
    mask = np.zeros(flat.shape, np.uint8)
    template = profile_template(flat, ts)
    for _ in range(2):
        amp, _ = extract_fibers(flat, flat + 16.0, mask, ts, 4.0, template=template)
        template = fit_profile_template(flat, flat + 16.0, mask, ts, amp, template)
    level = np.full(nf, 2e3)
    level[6] = 1e5
    model = _fiber_image(level, ts, lambda u: lamp(u / 0.9))
    rng = np.random.default_rng(1)
    image = rng.poisson(model).astype(float) + rng.normal(0, 4.0, model.shape)
    bias = {}
    for floor in (0.0, 0.02):
        f, _ = extract_fibers(image, np.clip(image, 0, None) + 16.0, mask, ts, 4.0, template=template,
                              peak_floor=floor)
        bias[floor] = np.median(f[6]) / 1e5 - 1
    assert bias[0.0] > 0.01 and abs(bias[0.02]) < 0.003



def test_flat_response_is_normalized_at_the_wavelength_of_each_pixel():
    """Fibers offset along the dispersion: the flat over the lamp spectrum at fixed wavelength has no edge error."""
    from specforge.fiber.pipeline import flat_response

    rng = np.random.default_rng(21)
    nf, ny = 60, 900
    rows = np.arange(ny, dtype=float)
    offset = np.linspace(-12.0, 36.0, nf)  # Angstrom: tens of rows at a fixed wavelength
    scale = 1.0 + rng.normal(0, 0.004, nf)  # the dispersion of the fibers differs a little
    wave = 5000.0 + offset[:, None] + scale[:, None] * rows[None, :] + 2e-5 * rows[None, :] ** 2

    def lamp(w):  # a dichroic edge at the blue end and a slope
        return 3.0e4 * (1 + 2e-4 * (w - 5400.0)) / (1 + np.exp(-(w - 5080.0) / 18.0))

    def spectrum(w):  # a science spectrum with another shape
        return 500.0 * (1 + 0.3 * np.sin(w / 70.0))

    throughput = rng.uniform(0.7, 1.2, nf)
    pixels = 1 + rng.normal(0, 0.01, (nf, ny))  # the response of the pixels of each fiber
    dispersion = np.gradient(wave, axis=1)
    flat = throughput[:, None] * lamp(wave) * dispersion * pixels
    counts = throughput[:, None] * spectrum(wave) * lamp(wave) / lamp(5400.0) * dispersion * pixels
    by_row = flat / np.median(flat, axis=0)[None, :]
    response = flat_response(flat, wave, fallback=by_row)
    # All fibers must give the same spectrum at the same wavelength.
    grid = np.arange(5045.0, 5850.0, 5.0)
    new = np.array([np.interp(grid, w, c / r) for w, c, r in zip(wave, counts, response)])
    old = np.array([np.interp(grid, w, c / r) for w, c, r in zip(wave, counts, by_row)])
    spread_new = np.nanstd(new / np.nanmedian(new, axis=0), axis=0)
    spread_old = np.nanstd(old / np.nanmedian(old, axis=0), axis=0)
    assert spread_old[grid < 5100].max() > 0.15  # the flat at a fixed row is wrong at the edge
    assert spread_new.max() < 0.004
    # The response keeps the throughput and the pixels of the fiber (and its dispersion relative to the others).
    inner = (response / (throughput[:, None] * pixels))[:, 60:-60]
    assert np.nanstd(inner / np.nanmedian(inner)) < 0.008
    assert np.nanstd((by_row / (throughput[:, None] * pixels))[:, :100]) > 0.1
    # A fiber without wavelengths keeps the flat at the fixed row.
    wave[7] = np.nan
    response = flat_response(flat, wave, fallback=by_row)
    assert np.allclose(response[7], by_row[7]) and np.isfinite(response[8]).mean() > 0.9


def test_partner_arms_give_the_sky_throughput_of_an_arm_without_sky_lines(tmp_path):
    from astropy.io import fits

    from specforge.fiber.pipeline import (PARTNER_SCALE_TAU, combine_fibers, partner_corrections,
                                          partner_throughputs)

    rng = np.random.default_rng(31)
    nf = 200
    fps = np.arange(1, nf + 1)
    fps[3] = -1  # a trace without an identity
    truth = np.exp(rng.normal(0, 0.08, nf))  # sky throughput against the lamp flat
    frames = [SimpleNamespace(name=f"f{i}") for i in range(3)]
    for frame in frames[:2]:  # the third exposure has no partner products
        for partner, err in (("X_GREEN", 0.02), ("X_RED", 0.01)):
            order = np.arange(1, nf + 1)[::-1]  # another order of the rows, and one fiber less
            keep = order != 50
            value = truth[order - 1] + rng.normal(0, err, nf)
            value[order == 60] = np.nan  # a fiber without sky lines in this arm
            table = fits.BinTableHDU.from_columns(
                [fits.Column("order", "J", array=order[keep]), fits.Column("sky_scale", "D", array=value[keep]),
                 fits.Column("sky_scale_err", "D", array=np.full(keep.sum(), err))], name="ORDERS")
            fits.HDUList([fits.PrimaryHDU(), table]).writeto(tmp_path / f"{partner}_{frame.name}_fibers.fits")
    arm = SimpleNamespace(sky_throughput_from=("X_GREEN", "X_RED"))
    partners = partner_throughputs(tmp_path, arm, frames, fps)
    assert [sorted(p) for p in partners] == [["X_GREEN", "X_RED"], ["X_GREEN", "X_RED"], []]
    green = partners[0]["X_GREEN"]
    assert green.shape == (nf, 2) and np.isnan(green[3]).all() and np.isnan(green[49]).all() and np.isnan(green[59, 0])
    assert green[10, 0] == pytest.approx(truth[10], abs=0.1) and green[10, 1] == 0.02
    other = partner_corrections(partners)
    assert len(other) == 2 and other[0].shape == (nf, 2)
    # Two exposures: the noise of the measurement falls, the difference between the arms stays.
    assert other[0][10, 1] == pytest.approx(np.hypot(0.02 / np.sqrt(2), PARTNER_SCALE_TAU))
    # The arm itself has no sky lines: its fibers get the throughput of the partner arms.
    own = [np.full((nf, 2), np.nan) for _ in frames]
    is_sky = np.zeros(nf, bool)
    is_sky[::4] = True
    alone, _ = combine_fibers(own, is_sky)
    scale, tau = combine_fibers(own + other, is_sky)
    assert np.all(alone == 1.0)
    ok = np.ones(nf, bool)
    ok[[3, 49]] = False
    assert scale[3] == pytest.approx(scale[49]) and abs(scale[3] - 1) < 0.03  # no measurement: the mean
    assert np.std(np.log(scale[ok] / truth[ok])) < 0.03 < 0.06 < np.std(np.log(truth[ok]))
    assert tau == pytest.approx(0.08, abs=0.03)
    # A fiber with a good measurement of its own keeps it.
    own[0][:, 0], own[0][:, 1] = truth * 1.2, 0.005
    scale, _ = combine_fibers(own + other, is_sky)
    assert np.median(scale[ok] / truth[ok]) == pytest.approx(1.2, abs=0.02)


def test_comb_drift_error_does_not_count_the_tilt_along_the_slit(monkeypatch):
    """Twelve calibration fibers with a tilt of 2 km/s: the error of the mean drift is their scatter about the line."""
    from specforge.fiber import pipeline

    rng = np.random.default_rng(41)
    nf = 824
    centers = np.linspace(0.0, 5400.0, nf)
    kind = np.array(["OBJECT"] * nf)
    kind[:6] = kind[-6:] = "SIMCAL"
    cal = SimpleNamespace(comb_lines=np.arange(10.0), traces=SimpleNamespace(
        ny=100, centers=lambda rows: centers[:, None] + 0 * rows))
    truth = -0.5 + 2.0 * (centers - 2700.0) / 5400.0
    errors = []
    for tilt in (1.0, 0.0):
        values = iter(tilt * (truth[kind == "SIMCAL"] + 0.5) - 0.5 + rng.normal(0, 0.05, 12))
        monkeypatch.setattr(pipeline, "comb_drift", lambda *a, **k: (next(values), 0.05, 100))
        ex = SimpleNamespace(kind=kind, flux=np.zeros((nf, 4)), err=np.ones((nf, 4)), wave=np.ones((nf, 4)))
        fibers = {}
        qc = pipeline.measure_comb_drift(ex, cal, fibers)
        assert len(fibers["residuals"]) == 12 and fibers["terms"] == 2  # the line along the slit (also a flat one)
        assert abs(np.mean(list(fibers["residuals"].values()))) < 0.05
        assert qc["simcal_drift_kms"] == pytest.approx(-0.5, abs=0.05)
        assert qc["simcal_tilt_kms"] == pytest.approx(2.0 * tilt, abs=0.1)
        errors.append(qc["simcal_drift_err_kms"])
    assert errors[0] == pytest.approx(0.05 / np.sqrt(12), rel=0.6) and errors[1] == pytest.approx(errors[0], rel=0.8)
    assert errors[0] < 0.03  # the scatter of all fibers about their mean would give 0.3


def test_block_shifts_give_one_shift_and_width_per_fiber_from_all_exposures():
    from specforge.fiber.pipeline import block_shifts

    rng = np.random.default_rng(51)
    nf, nexp = 300, 12
    shift = rng.normal(0, 0.05, nf)
    width = rng.normal(0, 0.03, nf)
    corrs = []
    for i in range(nexp):
        c = np.full((nf, 6), np.nan)
        c[:, 0] = shift + rng.normal(0, 0.2) + rng.normal(0, 0.03, nf)  # each exposure has its own reference
        c[:, 1] = 0.03
        c[:, 4] = width + rng.normal(0, 0.02, nf)
        c[:, 5] = 0.02
        c[:, 2:4] = 1.0, 0.01
        bright = rng.uniform(size=nf) < 0.2  # a bright star: no sky lines in this exposure
        c[bright] = np.nan
        corrs.append(c)
    corrs[3][7, 0] = shift[7] + 2.0  # a failed measurement with a small error
    corrs[3][7, 1] = 0.01
    for i in range(1, nexp):
        corrs[i][11] = np.nan  # a fiber with one measurement: 0.2 above the median of its exposure
    corrs[0][11, :2] = np.nanmedian(corrs[0][:, 0]) + 0.2, 0.03
    for i in range(nexp):
        corrs[i][12] = np.nan  # a fiber without a measurement
    is_sky = np.zeros(nf, bool)
    is_sky[::3] = True
    s, w, tau_s, tau_w = block_shifts(corrs, is_sky)
    ok = np.ones(nf, bool)
    ok[[11, 12]] = False
    reference = np.median(shift)
    assert np.std((s - shift + reference)[ok]) < 0.013  # 0.03 / sqrt(9.6 exposures)
    assert abs(s[7] - shift[7] + reference) < 0.04  # the failed measurement did not enter
    assert np.std((w - width)[ok]) < 0.011
    assert tau_s == pytest.approx(0.05, rel=0.25) and tau_w == pytest.approx(0.03, rel=0.3)
    assert abs(s[12] - np.median(s)) < 0.01  # no measurement: the mean of the sky fibers
    assert 0.1 < s[11] - np.median(s) < 0.18  # one value with an error of 0.03: shrunk by tau^2 / (tau^2 + err^2)
    # One exposure alone has three times the error.
    s1, *_ = block_shifts(corrs[:1], is_sky)
    seen = ok & np.isfinite(corrs[0][:, 0])
    assert np.std((s1 - shift + reference)[seen]) > 2 * np.std((s - shift + reference)[seen])


def test_sky_continuum_gradient_across_the_field():
    """Moonlight: the sky continuum changes by 4% per degree. The plane gives each fiber the continuum at its place."""
    from specforge.fiber.pipeline import continuum_gradient, subtract_sky

    rng = np.random.default_rng(61)
    nf, ny = 160, 1500
    w0 = np.linspace(6000.0, 6400.0, ny)
    wave = np.array([w0 + 0.02 * (k % 7) for k in range(nf)])
    centers, amp = rng.uniform(6010, 6390, 12), rng.uniform(300, 2000, 12)
    x, y = rng.uniform(-1.2, 1.2, nf), rng.uniform(-1.2, 1.2, nf)
    kind = np.array(["SKY"] * nf, dtype="U8")  # room for "OBJECT"
    kind[::2] = "OBJECT"  # faint targets: their fibers have the sky only

    def exposure(gx, gy, coordinates=True):
        continuum = 150.0 * (1 + 0.2 * (wave - 6200.0) / 200.0) * (1 + gx * x + gy * y)[:, None]
        lines = (amp * np.exp(-0.5 * ((wave[:, :, None] - centers) / 0.5) ** 2)).sum(axis=2)
        truth = continuum + lines
        err = np.sqrt(truth + 25.0)
        ex = SimpleNamespace(kind=kind, wave=wave, flux=truth + rng.normal(0, 1, truth.shape) * err, err=err,
                             sysvar=None, dvar=np.zeros_like(truth), resolution=6000.0,
                             ra=np.full(nf, np.nan), dec=np.full(nf, np.nan),
                             sky_fibers=lambda: np.nonzero(kind == "SKY")[0])
        if coordinates:
            ex.ra, ex.dec = 10.0 + x / np.cos(np.radians(-40.0)), -40.0 + y
        return ex

    ones, zeros = np.ones(nf), np.zeros(nf)
    tilted = subtract_sky(exposure(0.04, -0.02), zeros, ones, 0.1)
    plain = subtract_sky(exposure(0.04, -0.02, coordinates=False), zeros, ones, 0.1)
    qc = tilted[5]
    assert qc["sky_gradient_applied"] == 1.0 and qc["sky_gradient"] == pytest.approx(np.hypot(0.04, 0.02), abs=0.004)
    assert qc["sky_gradient_err"] < 0.003 and "sky_gradient" not in plain[5]
    assert abs(qc["sky_chi2"] - 1) < 0.06 and plain[5]["sky_chi2"] > 1.08  # the test uses the plane without the fiber
    # Without the plane the model error has the scatter of the continuum (3% of 150 counts): here as an offset,
    # because the sky level changes little along this arm.
    assert qc["sky_add_err"] < 2.5 < 3.5 < plain[5]["sky_add_err"] and qc["sky_cont_err"] < 0.006
    # The fibers that are not in the sky model: no continuum left at the edge of the field.
    obj = np.nonzero(kind == "OBJECT")[0]
    left = np.array([np.nanmedian(tilted[1][k] - tilted[4][k]) for k in obj])
    left_plain = np.array([np.nanmedian(plain[1][k] - plain[4][k]) for k in obj])
    expected = 150.0 * (0.04 * x[obj] - 0.02 * y[obj])
    assert np.corrcoef(left_plain, expected)[0, 1] > 0.9 and abs(np.corrcoef(left, expected)[0, 1]) < 0.3
    assert np.std(left) < 0.3 * np.std(left_plain)
    # No gradient: no plane.
    flat = subtract_sky(exposure(0.0, 0.0), zeros, ones, 0.1)
    assert flat[5]["sky_gradient_applied"] == 0.0 and abs(flat[5]["sky_chi2"] - 1) < 0.06
    # The plane does not follow one sky fiber with a source.
    delta = 0.03 * x - 0.01 * y + rng.normal(0, 0.004, nf)
    delta[5] += 0.5
    g, g_err, used, predicted, held_out = continuum_gradient(delta, x, y)
    assert not used[5] and g[0] == pytest.approx(0.03, abs=0.002) and g[1] == pytest.approx(-0.01, abs=0.002)
    assert np.std((held_out - predicted)[used]) < 0.002 and g_err < 0.001


def test_extract_frames_keeps_the_order_and_reads_the_number_of_workers(monkeypatch):
    """One worker: the frames run in this process, in order, each with its halo argument."""
    from specforge.fiber import pipeline

    calls = []
    monkeypatch.setattr(pipeline, "extract_exposure",
                        lambda frame, cal, inst, halo=None: calls.append((frame, halo)) or f"ex-{frame}")
    monkeypatch.delenv(pipeline.EXTRACT_WORKERS, raising=False)
    assert pipeline.extract_frames(["a", "b", "c"], None, "qmost") == ["ex-a", "ex-b", "ex-c"]
    assert calls == [("a", None), ("b", None), ("c", None)]
    calls.clear()
    monkeypatch.setenv(pipeline.EXTRACT_WORKERS, "")  # an empty value is one worker
    assert pipeline.extract_frames(["a", "b"], None, "qmost", halos=[1, 2]) == ["ex-a", "ex-b"]
    assert calls == [("a", 1), ("b", 2)]
    # One frame needs no pool, whatever the number of workers.
    assert pipeline.extract_frames(["a"], None, "qmost", workers=8) == ["ex-a"]


def test_sky_slope_is_the_line_through_the_segments():
    """A tilt of the segment velocities gives its slope; the line has the weighted mean velocity at the center."""
    from specforge.fiber.sky import sky_slope

    rng = np.random.default_rng(3)
    centers = np.array([7300.0, 7900.0, 8500.0, 9100.0])
    errors = np.array([0.1, 0.1, 0.2, 0.1])
    truth = -0.8  # km/s per 1000 A
    values = []
    for _ in range(400):
        v = 0.3 + truth * (centers - 8200.0) / 1000.0 + rng.normal(0, 1, 4) * errors
        values.append(sky_slope(list(zip(centers, v, errors))))
    slope, err, center = np.array(values).T
    assert abs(slope.mean() - truth) < 0.02 and np.std(slope) == pytest.approx(err[0], rel=0.15)
    wt = 1 / errors**2
    assert center[0] == pytest.approx(np.sum(wt * centers) / np.sum(wt))
    # No slope from two segments, or from segments at one wavelength.
    assert np.isnan(sky_slope([(7300.0, 0.1, 0.1), (9100.0, -0.2, 0.1)])[0])
    assert np.isnan(sky_slope([(8000.0, 0.1, 0.1)] * 3)[0]) and np.isnan(sky_slope([])[0])


def test_comb_slope_measures_a_stretch_of_the_comb():
    """Comb lines whose offsets change along the arm give that slope; outliers do not."""
    from specforge.fiber.comb import comb_slope

    rng = np.random.default_rng(8)
    lam = np.linspace(7000.0, 9500.0, 300)
    v = -1.0 - 1.5 * (lam - 8250.0) / 1000.0 + rng.normal(0, 0.3, len(lam))
    v[::40] += 30.0  # wrong matches
    slope, err = comb_slope(lam, v)
    assert slope == pytest.approx(-1.5, abs=4 * err) and err < 0.05
    assert np.isnan(comb_slope(lam[:10], v[:10])[0])


def test_common_comb_slope_ignores_the_constants_of_the_fibers():
    """The fibers differ by constants of several km/s per 1000 A; a missing fiber must not move the result."""
    from specforge.fiber.pipeline import common_comb_slope

    rng = np.random.default_rng(12)
    n, fibers = 20, [0, 1, 2, 3, 4, 5, 818, 819, 820, 821, 822, 823]
    constant = dict(zip(fibers, rng.normal(0, 2.5, len(fibers))))
    constant[818], constant[2] = 4.0, 3.0
    change = -0.6 * np.arange(n) / n
    slopes = [{k: constant[k] + change[i] + rng.normal(0, 0.03) for k in fibers} for i in range(n)]
    for i in (4, 5, 11):  # two fibers without a comb in three exposures
        del slopes[i][818], slopes[i][2]
    out = common_comb_slope(slopes)
    d = out[:, 0] - change
    assert np.std(d) < 0.03 and np.all(out[:, 1] < 0.06)  # one level for all exposures
    plain = np.array([np.mean(list(s.values())) for s in slopes]) - change
    assert np.std(plain) > 3 * np.std(d)  # the mean over the fibers jumps
    assert np.isnan(common_comb_slope([{}, {}])).all() and np.isnan(common_comb_slope([{1: 0.5}] * 3)).all()


def test_wavelength_tilts_follow_the_comb_and_take_the_level_from_the_sky():
    """Tilt = comb slope + offset: better than the sky slopes alone; no sky slopes, no tilt."""
    from specforge.fiber.pipeline import wavelength_tilts

    rng = np.random.default_rng(21)
    n = 28
    mjd = 60000.0 + np.arange(n) * 16.0 / 1440.0
    stretch = -0.2 - 0.9 * (np.arange(n) / n) ** 2  # the spectrograph during the night
    stretch[-2:] -= 0.4  # a fast change
    truth = stretch + 1.1 + 0.1 * np.sin(np.arange(n) / 9.0)  # the sky lines: a slow offset to the comb
    comb = np.column_stack([stretch - 3.0 + rng.normal(0, 0.03, n), np.full(n, 0.03)])  # level without meaning
    sky = np.column_stack([truth + rng.normal(0, 0.15, n), np.full(n, 0.15)])
    applied, error, source = wavelength_tilts(mjd, sky, comb)
    assert source == "COMB+SKY"
    rms = np.sqrt(np.mean((applied - truth) ** 2))
    assert rms < 0.08 and abs(np.mean(applied - truth)) < 0.05
    assert 0.15 < np.mean(((applied - truth) / error) ** 2) < 2.0  # the errors do not understate the scatter
    alone, _, source = wavelength_tilts(mjd, sky)
    assert source == "SKY" and rms < np.sqrt(np.mean((alone - truth) ** 2)) < 0.15
    assert abs(alone[-1] - truth[-1]) > abs(applied[-1] - truth[-1])  # the comb follows the fast change
    # One wrong sky slope does not move its exposure; a slope beyond the limit is not used.
    bad = sky.copy()
    bad[10, 0] += 3.0
    bad[15, 0] = 9.0
    assert np.max(np.abs(wavelength_tilts(mjd, bad, comb)[0] - applied)) < 0.05
    # Too few sky slopes: no correction.
    few = np.full((n, 2), np.nan)
    few[:2] = sky[:2]
    applied, error, source = wavelength_tilts(mjd, few, comb)
    assert source == "NONE" and np.all(applied == 0) and np.isnan(error).all()


def test_scale_curve_gives_the_shape_of_the_sky_offsets_beyond_a_line():
    """One curve for the exposures of a block: the median shape of the sky-line offsets, without mean and slope."""
    from specforge.fiber.pipeline import CURVE_MIN_EXPOSURES, scale_curve

    rng = np.random.default_rng(12)
    centers = np.linspace(5450.0, 7100.0, 8)
    pivot = 6250.0
    arch = 1.0 - 2.0 * ((centers - 6000.0) / 900.0) ** 2  # km/s
    zero, tilt = rng.normal(-1.0, 0.5, 20), rng.normal(-0.6, 0.3, 20)
    segments = []
    for z, t in zip(zero, tilt):
        c = centers + rng.normal(0, 2.0, 8)
        v = z + t * (c - pivot) / 1000.0 + np.interp(c, centers, arch) + rng.normal(0, 0.15, 8)
        segments.append([(a, b, 0.15) for a, b in zip(c, v)][1:])  # the first part has no sky line
    segments[3][2] = (segments[3][2][0], 40.0, 0.15)  # one wrong value
    w, v, e, n = scale_curve(segments, zero, tilt, pivot)
    assert len(w) == 7 and n == 19 and np.allclose(w, centers[1:], atol=2.0)
    # The curve is the arch without its own mean and slope.
    expected = arch[1:] - np.polyval(np.polyfit(centers[1:], arch[1:], 1), centers[1:])
    assert np.all(np.abs(v - np.polyval(np.polyfit(w, v, 1), w) - expected) < 4 * e + 0.05)
    assert abs(np.polyfit(w, v, 1, w=1 / e)[0]) < 1e-9 and np.all(e < 0.08)
    # An exposure without a zero point does not count; a block with few exposures has no curve.
    zero_few = np.where(np.arange(20) < CURVE_MIN_EXPOSURES - 1, zero, np.nan)
    assert scale_curve(segments, zero_few, tilt, pivot) is None
    assert scale_curve([[] for _ in zero], zero, tilt, pivot) is None
    # A straight line of offsets has no curve.
    line = [[(c, z + (t + 0.4) * (c - pivot) / 1000.0, 0.1) for c in centers] for z, t in zip(zero, tilt)]
    assert np.all(np.abs(scale_curve(line, zero, tilt, pivot)[1]) < 1e-9)


def test_flux_scale_comes_from_the_reference_arm(tmp_path):
    """The spectra of an arm take the throughput of the reference arm as their flux scale, where it has a value."""
    from astropy.io import fits

    from specforge.fiber.pipeline import flux_scale, reference_throughputs
    from specforge.instruments.base import reduction_rank

    nf = 12
    fps = np.arange(1, nf + 1)
    fps[2] = -1  # a trace without an identity
    applied = np.linspace(0.9, 1.1, nf)
    applied[7] = np.nan
    profile = np.linspace(1.0, 1.2, nf)  # the throughput profile of the reference arm at each fiber
    frames = [SimpleNamespace(name="f0"), SimpleNamespace(name="f1")]
    order = np.arange(1, nf + 1)[::-1]
    keep = order != 5
    table = fits.BinTableHDU.from_columns(
        [fits.Column("order", "J", array=order[keep]),
         fits.Column("sky_scale_applied", "D", array=applied[order - 1][keep]),
         fits.Column("sky_scale_profile", "D", array=profile[order - 1][keep])], name="ORDERS")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(tmp_path / "X_RED_f0_fibers.fits")
    assert reference_throughputs(tmp_path, SimpleNamespace(flux_scale_from=None), frames, fps) is None
    first, second = reference_throughputs(tmp_path, SimpleNamespace(flux_scale_from="X_RED"), frames, fps)
    assert second is None  # no product of the reference arm for this exposure
    assert first.shape == (2, nf) and first[0, 0] == applied[0] and first[1, 3] == profile[3]
    assert np.isnan(first[:, [2, 4, 7]][0]).all()
    own = np.full(nf, 1.05)
    scale = flux_scale(own, first, profile)  # the same profile in both arms: the throughput of the reference arm
    assert scale == pytest.approx(np.where(np.isin(np.arange(nf), [2, 4, 7]), 1.05, applied), nan_ok=True)
    assert np.all(scale[[2, 4, 7]] == 1.05)  # no reference value: the own throughput
    assert np.all(flux_scale(own, None) == own)
    # A fiber at the edge of the field: the profile is 1.25 in the red arm and 1.35 in the green arm, and the fiber
    # is 4% above the profile. The flux scale of the green arm keeps the 4% of the fiber and the profile of its arm.
    edge = flux_scale(np.array([1.30]), np.array([[1.25 * 1.04], [1.25]]), np.array([1.35]))
    assert edge[0] == pytest.approx(1.35 * 1.04)
    # A star with 1000 counts per pixel over a true throughput of 1.0: the two arms measure 1.06 and 0.97, and the
    # spectra differ by 9%. On the flux scale of the reference arm they agree.
    counts = 1000.0
    green, red = counts / 1.06, counts / 0.97
    assert green * 1.06 / flux_scale(np.array([1.06]), np.array([[0.97], [1.0]]))[0] == pytest.approx(red)
    # The order of the reduction: an arm comes after the arms whose products it reads.
    arms = dict(X_RED=SimpleNamespace(sky_throughput_from=(), flux_scale_from=None),
                X_GREEN=SimpleNamespace(sky_throughput_from=(), flux_scale_from="X_RED"),
                X_BLUE=SimpleNamespace(sky_throughput_from=("X_GREEN", "X_RED"), flux_scale_from="X_RED"))
    assert [reduction_rank(arms, a) for a in ("X_RED", "X_GREEN", "X_BLUE")] == [0, 1, 2]
    assert reduction_rank(arms, "OTHER") == 0



def test_throughput_profile_follows_the_steep_rise_at_the_edge_of_the_field():
    """The lamp flat is low at the field edge: the sky throughput rises there, and a fiber on the profile stays."""
    from specforge.fiber.pipeline import combine_fibers, field_radius, profile_at, throughput_profile

    def truth(r):
        return 0.97 + 0.03 * r**2 + 0.08 * r**10

    rng = np.random.default_rng(12)
    n = 1500  # sky fibers of the exposures of a block; uniform over the area of the field
    r = 1.28 * np.sqrt(rng.uniform(0, 1, n))
    v = truth(r) * (1 + rng.normal(0, 0.04, n))
    v[::50] = np.nan  # fibers without a measurement
    profile = throughput_profile(r, v)
    assert profile is not None and len(profile[0]) >= 5 and np.all(np.diff(profile[0]) > 0)
    grid = np.linspace(0.0, 1.27, 60)
    assert np.max(np.abs(profile_at(profile, grid) / truth(grid) - 1)) < 0.06
    inner = grid < 1.1
    assert np.max(np.abs(profile_at(profile, grid[inner]) / truth(grid[inner]) - 1)) < 0.02
    assert profile_at(profile, np.array([np.nan]))[0] == 1.0 and np.all(profile_at(None, grid) == 1.0)
    assert throughput_profile(r[:80], v[:80]) is None  # too few fibers: no profile
    # One field: 80 fibers, 30 of them sky fibers. Fiber 0 is at the edge and on the profile; fiber 1 is at the
    # edge and has no measurement (a bright star); fiber 2 is in the center and its measurement failed.
    nf = 80
    rf = 1.2 * np.sqrt(rng.uniform(0, 1, nf))
    rf[:2] = 1.25
    rf[2] = 0.3
    value = truth(rf) * (1 + rng.normal(0, 0.04, nf))
    value[0], value[1], value[2] = truth(1.25) * 1.03, np.nan, 2.5
    corr = np.column_stack([value, np.full(nf, 0.005)])
    is_sky = np.arange(nf) >= 50
    plain, _ = combine_fibers([corr], is_sky)
    scale, _ = combine_fibers([corr], is_sky, profile_at(profile, rf))
    assert plain[0] < 1.15  # without the profile the edge fiber is a failed measurement and gets the mean
    assert scale[0] == pytest.approx(truth(1.25) * 1.03, rel=0.02)
    assert scale[1] == pytest.approx(truth(1.25), rel=0.08)  # the profile, not the mean of the field
    assert scale[2] == pytest.approx(truth(0.3), rel=0.03)  # a failed measurement gets the profile
    # The change along the slit: 1.5% from one slit end to the other, in the ratio to the radial profile.
    from specforge.fiber.pipeline import slit_profile

    slit = rng.integers(0, 800, n).astype(float)
    ratio = (1 + 0.015 * (slit / 400.0 - 1)) * (1 + rng.normal(0, 0.03, n))
    along = slit_profile(slit, ratio)
    assert along is not None and len(along[0]) == 12 and np.median(along[1]) == pytest.approx(1.0, abs=0.003)
    fitted = np.interp(np.array([50.0, 400.0, 750.0]), *along)
    assert fitted[2] - fitted[0] == pytest.approx(0.015 * 700 / 400, abs=0.008)
    assert slit_profile(slit[:200], ratio[:200]) is None  # too few fibers for the parts
    ex = SimpleNamespace(header={"RA": 359.5, "DEC": -60.0}, kind=np.array(["OBJECT"] * 3),
                         ra=np.array([359.5, 0.5, np.nan]), dec=np.array([-59.0, -60.0, -60.0]))
    assert field_radius(ex) == pytest.approx([1.0, 0.5, np.nan], nan_ok=True)


def test_throughput_shape_follows_the_sky_of_the_edge_fibers(tmp_path):
    """At the field edge the sky of a fiber changes against the sky model inside an arm."""
    from specforge.core.spectrum import EchelleSpectrum
    from specforge.fiber.pipeline import SHAPE_PARTS, shape_at, shape_factor, shape_values, throughput_shape

    rng = np.random.default_rng(4)
    ny, nfib = 1600, 420
    wave = np.tile(np.linspace(5300.0, 7100.0, ny), (nfib, 1))
    radius = np.sort(rng.uniform(0.0, 1.25, nfib))
    edge = np.clip((radius - 0.95) / 0.3, 0.0, 1.0)  # 0 inside 0.95 degree, 1 at 1.25 degrees

    def truth(w, k):  # the sky of fiber k over the sky model with the throughput that the pipeline applied
        return 1.0 + edge[k] * (-0.04) * (w - 6200.0) / 1000.0

    sky = 300.0 + sum(peak * np.exp(-0.5 * ((wave - center) / 0.8) ** 2)
                      for peak, center in ((2000.0, 5577.0), (1500.0, 6300.0)))
    factor = np.array([truth(wave[k], k) for k in range(nfib)])
    err = np.sqrt(sky)
    total = sky * factor + rng.normal(0, 1, sky.shape) * err  # sky fibers before the subtraction
    edges = np.linspace(5300.0, 7100.0, SHAPE_PARTS + 1)
    one = shape_values(wave[-1], total[-1], err[-1], sky[-1], edges)
    assert one.shape == (SHAPE_PARTS,) and one[0] > 1.02 and one[-1] < 0.98
    assert np.isnan(shape_values(wave[0], total[0], 40 * err[0], sky[0], edges)).all()  # too noisy: no value
    assert np.isnan(shape_values(wave[0, :900], total[0, :900], err[0, :900], sky[0, :900], edges)[5:]).all()
    values = np.array([shape_values(wave[k], total[k], err[k], sky[k], edges) for k in range(nfib)])
    shape = throughput_shape(radius, values, edges)
    centers, profiles = shape
    assert len(centers) == SHAPE_PARTS == len(profiles) and np.all(np.round(centers, 1) == centers)
    table = shape_at(shape, radius)
    g = shape_factor(wave, centers, table)
    inner, outer = radius < 0.9, radius > 1.1
    assert np.abs(g[inner] - 1).max() < 0.004
    inside = (wave[0] > centers[0]) & (wave[0] < centers[-1])
    assert np.abs(g[outer] / factor[outer] - 1)[:, inside].max() < 0.012  # the shape of the edge fibers
    assert np.abs(np.median(g[outer] / factor[outer], axis=0) - 1)[inside].max() < 0.006
    assert np.all(g[:, wave[0] < centers[0]] == g[:, [np.argmax(wave[0] >= centers[0]) - 1]])  # constant beyond
    # With the shape a fiber at the edge has no sky left at either end of the arm, and its star keeps its light.
    star = 500.0
    k = int(np.nonzero(outer)[0][5])
    before, after = star + sky[k] * factor[k] - sky[k], star + sky[k] * factor[k] - sky[k] * g[k]
    assert abs(np.median(after[:200]) - star) < 2.5 and abs(np.median(after[-200:]) - star) < 2.5
    assert abs(np.median(before[:200]) - star) > 5.0 and abs(np.median(before[-200:]) - star) > 5.0
    # Without a distance a fiber keeps its spectrum; without a shape all fibers do.
    assert np.all(shape_at(shape, np.array([np.nan, 0.5]))[0] == 1.0)
    assert np.all(shape_factor(wave[:2], [6000.0], shape_at(None, radius[:2])) == 1.0)
    assert throughput_shape(radius[:40], values[:40], edges) is None  # too few sky fibers for a profile
    # A product keeps the table: one vector for each fiber.
    sp = EchelleSpectrum(wave=wave[-3:], flux=total[-3:] - sky[-3:] * g[-3:], err=err[-3:], sky=sky[-3:] * g[-3:],
                         blaze=np.ones((3, ny)), orders=np.arange(1, 4), order_table=dict(sky_scale_shape=table[-3:]))
    sp.write(tmp_path / "product.fits")
    back = EchelleSpectrum.read(tmp_path / "product.fits")
    assert np.array_equal(back.order_table["sky_scale_shape"], table[-3:])
    assert np.array_equal(shape_factor(back.wave, centers, back.order_table["sky_scale_shape"]), g[-3:])


def test_blue_arm_takes_the_fiber_shifts_of_the_green_arm_as_velocities(tmp_path):
    """An arm with few or no sky lines applies the sky-line shifts of another arm, as velocities."""
    from types import SimpleNamespace

    from specforge.core.spectrum import EchelleSpectrum
    from specforge.core.wavecal import C_KMS
    from specforge.fiber.pipeline import partner_shifts
    from specforge.instruments import get_instrument
    from specforge.instruments.base import reduction_rank

    arms = get_instrument("qmost").arms
    for spec in ("LRA", "LRB", "HR"):
        assert arms[f"{spec}_BLUE"].sky_shift_from == f"{spec}_GREEN" and arms[f"{spec}_GREEN"].sky_shift_from is None
        assert reduction_rank(arms, f"{spec}_BLUE") > reduction_rank(arms, f"{spec}_GREEN")
    alone = dict(A=SimpleNamespace(sky_throughput_from=(), flux_scale_from=None, sky_shift_from="B"),
                 B=SimpleNamespace(sky_throughput_from=(), flux_scale_from=None, sky_shift_from=None))
    assert reduction_rank(alone, "A") == 1 and reduction_rank(alone, "B") == 0

    n, ny = 5, 60
    wave = np.tile(np.linspace(5400.0, 5600.0, ny), (n, 1))
    wave[4] = np.nan  # a fiber without a wavelength solution
    shift = np.array([0.011, -0.007, 0.0, 0.004, 0.02])  # Angstrom, the applied values of the green arm
    green = EchelleSpectrum(wave=wave, flux=np.ones((n, ny)), err=np.ones((n, ny)), sky=np.ones((n, ny)),
                            blaze=np.ones((n, ny)), orders=np.array([3, 4, 5, 6, 7]),
                            order_table=dict(sky_shift_applied=shift))
    frames = [SimpleNamespace(name="20261127T030000"), SimpleNamespace(name="20261127T033000")]
    arm = arms["HR_BLUE"]
    assert partner_shifts(tmp_path, arm, frames, np.arange(1, 9)) is None  # no product of the green arm
    green.write(tmp_path / "HR_GREEN_20261127T033000_fibers.fits")  # the second frame has one: the block value
    v = partner_shifts(tmp_path, arm, frames, np.array([0, 3, 4, 5, 6, 7, 8]))
    center = np.median(wave[0])
    assert v.shape == (7,) and v[0] == 0.0 and v[6] == 0.0  # no slit position; a fiber that the green arm has not
    assert v[1:5] == pytest.approx(C_KMS * shift[:4] / center, rel=1e-9) and v[5] == 0.0  # NaN wavelengths: no shift
    # The blue arm applies the same velocity: its shift in Angstrom follows its own wavelength.
    blue_center = 4100.0
    assert v[1] / C_KMS * blue_center == pytest.approx(shift[0] * blue_center / center)


def test_halo_steps_take_their_own_profiles(monkeypatch):
    """The first coefficient uses the profile of the halo image, the final one the profile of the subtraction."""
    from types import SimpleNamespace

    from specforge.fiber import pipeline as fp
    from specforge.instruments import get_instrument

    inst = get_instrument("qmost")
    arm = inst.arms["HR_RED"]
    assert len(arm.halo_image_profile[0]) == 12 < len(arm.halo_profile[0]) == len(arm.halo_profile[1])
    assert all(len(a.halo_image_profile[1]) == 12 and min(a.halo_profile[1]) > 0 for a in inst.arms.values())
    assert all(np.all(np.diff(a.halo_profile[1]) <= 0) and a.halo_profile[0][0] == 1.0 for a in inst.arms.values())
    monkeypatch.setattr(inst, "read_header", lambda path: {}, raising=False)
    monkeypatch.setattr(inst, "arm", lambda header: arm, raising=False)
    calls, halos = [], []

    def extract(frames, cal, instrument, halos_=None, **kw):
        halos.append(kw.get("halos", halos_))
        return [SimpleNamespace(flux=np.ones((2, 3)))]

    monkeypatch.setattr(fp, "extract_frames", lambda frames, cal, instrument, halos=None, workers=None: extract(
        frames, cal, instrument, halos))
    rows_seen = []
    monkeypatch.setattr(fp, "fit_crosstalk", lambda exs, cal, profile, rows=None, along=0.0: (
        rows_seen.append((rows, along)), calls.append(profile))[0] or (5e-3, 1e-5))
    cal = SimpleNamespace(response=np.ones((2, 3)))
    exs, c1, c1_err, applied = fp.extract_with_halo([SimpleNamespace(path="frame")], cal, inst)
    assert calls == [arm.halo_image_profile, arm.halo_profile] and applied > 0
    assert rows_seen == [(arm.halo_rows, 1.0)] * 2  # both fits use the row terms and the kernel of the arm
    for a in inst.arms.values():  # every arm has its four curves, with increasing positions and no negative halo
        assert a.halo_along == 1.0 and len(a.halo_rows) == 4 and 1e-3 < a.halo_near < 1e-2
        profiles = (a.halo_profile[1], a.halo_image_profile[1])
        lows = (-1.0, -1.0, -min(w[1] for w in profiles), -min(min(w[2:5]) for w in profiles))
        for (positions, values), low in zip(a.halo_rows, lows):
            assert len(positions) == len(values) >= 1 and np.all(np.diff(positions) > 0)
            assert 0.0 < positions[0] and positions[-1] < 1.0 and min(values) >= low - 1e-9
    assert halos[0] is None and halos[1][0][0] == 5e-3  # the second extraction gets c1 as it is
    # A block without a fit (no sky fibers) takes the near halo for the far halo, with an error of 100%.
    assert fp.applied_crosstalk(0.0, np.inf, arm) == (arm.halo_near, arm.halo_near**2)
    applied, var = fp.applied_crosstalk(-1e-4, 1e-5, arm)
    assert applied == 0.0 and var == pytest.approx(1e-10)  # a negative fit: no far halo


def test_near_halo_row_terms_follow_side_and_distance():
    """The row terms add the light of the nearest fibers with the curve of their side and distance."""
    from specforge.fiber.extract import halo_image, halo_row_terms, near_weight, neighbor_light

    assert near_weight([0.5, 1.0, 1.5, 2.0, 3.0], 1).tolist() == [1.0, 1.0, 0.5, 0.0, 0.0]
    assert near_weight([1.0, 1.5, 2.0, 2.5, 3.0], 2).tolist() == [0.0, 0.5, 1.0, 0.5, 0.0]
    assert near_weight([2.0, 2.5, 3.0, 4.0, 5.0, 5.5, 6.0], 3).tolist() == [0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0]
    ny, nf, pitch = 40, 15, 8.0

    class Traces:
        nfiber = nf

        def centers(self, y):
            return 20.0 + pitch * np.arange(nf)[:, None] + np.zeros((1, len(y)))

        def sigmas(self, y):
            return np.full((nf, len(y)), 1.6)

    traces = Traces()
    flux = np.zeros((nf, ny))
    flux[7] = 1000.0  # one bright fiber
    profile = ((1.0, 2.0, 3.0), (1.0, 0.2, 0.1))
    # Curves: the light from below changes along the rows; the light from above has a constant; 2 pitches; 3 to 5.
    rows = (((0.0, 1.0), (-0.5, 0.5)), ((0.5,), (0.2,)), ((0.5,), (0.05,)), ((0.5,), (0.01,)))
    terms = halo_row_terms(ny, rows)
    assert terms.shape == (4, ny) and terms[0, 0] == pytest.approx(-0.5 + 0.5 / ny) and np.all(terms[1] == 0.2)
    plain = neighbor_light(flux, traces, profile)
    full = neighbor_light(flux, traces, profile, rows)
    assert np.allclose(full[8], plain[8] + terms[0] * 1000.0)  # the fiber above the bright one: the curve "below"
    assert np.allclose(full[6], plain[6] + 0.2 * 1000.0)
    assert np.allclose(full[9], plain[9] + 0.05 * 1000.0) and np.allclose(full[11], plain[11] + 0.01 * 1000.0)
    assert np.allclose(full[14], plain[14]) and np.allclose(full[7], plain[7])
    assert np.allclose(full[4], plain[4] + 0.01 * 1000.0) and np.allclose(full[13], plain[13])  # 3 to 5 pitches only
    # No row terms: the same values as before.
    zero = tuple(((0.5,), (0.0,)) for _ in range(4))
    assert np.array_equal(neighbor_light(flux, traces, profile, zero), plain)
    # The halo image has the same terms: its extraction gives the neighbor light.
    counts = flux.copy()
    image = halo_image(counts, traces, 1.0, 160, profile, GAUSSIAN)
    with_rows = halo_image(counts, traces, 1.0, 160, profile, GAUSSIAN, rows=rows)
    assert np.array_equal(halo_image(counts, traces, 1.0, 160, profile, GAUSSIAN, rows=zero), image)
    g = 1.0 / (2.0 * np.sqrt(np.pi) * 1.6)
    x8, x6 = int(20 + 8 * pitch), int(20 + 6 * pitch)  # the centers of the fibers 8 and 6
    extra = (with_rows - image) / g
    assert extra[5, x8] == pytest.approx(terms[0, 5] * 1000.0) and extra[30, x8] == pytest.approx(terms[0, 30] * 1000.0)
    assert extra[5, x6] == pytest.approx(0.2 * 1000.0)


def test_halo_light_is_smooth_along_the_dispersion():
    """With the kernel along the dispersion, a line of a bright fiber is wide and shallow in its neighbors."""
    from specforge.fiber.extract import HALO_ALONG_CLASSES, along_kernel, neighbor_light

    ny, nf, pitch = 600, 9, 7.0

    class Traces:
        nfiber = nf

        def centers(self, y):
            return 20.0 + pitch * np.arange(nf)[:, None] + np.zeros((1, len(y)))

    traces = Traces()
    profile = ((1.0, 2.0, 3.0), (1.0, 0.2, 0.1))
    k = along_kernel(pitch)
    assert k.sum() == pytest.approx(1.0) and k.argmax() == len(k) // 2 and len(k) == 2 * 56 + 1
    assert k[len(k) // 2 + 7] / k.max() == pytest.approx(2.0**-1.65)  # at one scale from the center
    flux = np.zeros((nf, ny))
    flux[4] = 1000.0
    flux[4, 295:300] = 200.0  # an absorption line of the bright fiber
    plain = neighbor_light(flux, traces, profile)
    smooth = neighbor_light(flux, traces, profile, along=1.0)
    assert plain[5, 297] == pytest.approx(200.0) and plain[5, 100] == pytest.approx(1000.0)
    assert smooth[5, 100] == pytest.approx(1000.0, rel=1e-6)  # the continuum does not change
    assert smooth[5, 5] == pytest.approx(1000.0, rel=1e-6)  # nor the ends of the rows
    depth = lambda a, row: 1.0 - a[row] / a[100]  # noqa: E731
    assert 0.1 < depth(smooth[5], 297) < 0.35 and depth(plain[5], 297) == pytest.approx(0.8)
    assert depth(smooth[6], 297) < 0.6 * depth(smooth[5], 297)  # wider at two pitches
    assert depth(smooth[5], 310) > 0.02 and depth(plain[5], 310) == 0.0
    # The equivalent width of the line is the same: the kernel moves light, it makes none.
    assert np.sum(1000.0 - smooth[5]) == pytest.approx(np.sum(1000.0 - plain[5]), rel=0.02)
    assert np.allclose(smooth[4], 0.0)  # no light of the fiber itself
    # A row without a value in the bright fiber: the halo comes from the rows around it.
    flux[4, 400:403] = np.nan
    assert neighbor_light(flux, traces, profile)[5, 401] == 0.0
    assert neighbor_light(flux, traces, profile, along=1.0)[5, 401] == pytest.approx(1000.0, rel=1e-3)
    assert np.all(neighbor_light(np.zeros((nf, ny)), traces, profile, along=1.0) == 0.0)
    assert HALO_ALONG_CLASSES[0] == 1.0 and all(np.diff(HALO_ALONG_CLASSES) > 0)
    # A kernel that is longer than the rows, without and with a row that has no value; one fiber alone.
    short = np.full((nf, 40), 100.0)
    wide = ((1.0, 4.0), (1.0, 0.1))
    assert np.allclose(neighbor_light(short, traces, wide, along=1.0), neighbor_light(short, traces, wide))
    short[2, 7] = np.nan
    assert np.allclose(neighbor_light(short, traces, wide, along=1.0)[3], neighbor_light(np.full((nf, 40), 100.0),
                                                                                         traces, wide)[3])

    class One(Traces):
        nfiber = 1

        def centers(self, y):
            return np.full((1, len(y)), 20.0)

    assert np.all(neighbor_light(np.ones((1, 50)), One(), profile, along=1.0) == 0.0)
    # The row terms use the smoothed light too.
    rows = (((0.5,), (0.5,)), ((0.5,), (0.0,)), ((0.5,), (0.0,)), ((0.5,), (0.0,)))
    both = neighbor_light(flux, traces, profile, rows, along=1.0)
    again = neighbor_light(flux, traces, profile, along=1.0)
    assert np.allclose(both[5], 1.5 * again[5]) and np.allclose(both[3], again[3])
