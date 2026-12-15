"""Gaia references, the flux-density comparison and the sensitivity fit of the flux calibration (synthetic data)."""

from astropy.table import Table
import numpy as np
import pytest
from specforge.fiber.fluxcal import ComparisonResponse
from specforge.fiber.fluxcal import coefficient_covariance, sample_reference
from specforge.ops.gaiaxp import load_references


def test_reference_cache_validates_basis_and_duplicate_ids(tmp_path, monkeypatch):
    from specforge.ops import gaiaxp

    row = dict(source_id=9)
    for i, b in enumerate(('bp', 'rp')):
        row.update({f'{b}_basis_function_id': 56 + i, f'{b}_coefficients': np.ones(55),
                    f'{b}_coefficient_errors': np.ones(55) * .1, f'{b}_coefficient_correlations': np.zeros(1485)})
    t = Table(rows=[row])
    path = tmp_path / 'continuous.ecsv'
    t.write(path)
    # An independent simple linear map makes cache-I/O tests independent of GaiaXPy.
    monkeypatch.setattr(gaiaxp, 'coefficient_bases', lambda w: np.ones((2, 55, len(w))))
    refs = load_references([path], [6400., 6500.])
    assert np.array_equal(refs[9][0], [110., 110.])
    assert np.allclose(refs[9][1], 1.1)
    with pytest.raises(ValueError, match='Duplicate continuous'):
        load_references([path, path], [6400., 6500.])
    t['rp_basis_function_id'][0] = 56
    t.write(path, overwrite=True)
    with pytest.raises(ValueError, match='Unsupported Gaia XP basis'):
        load_references([path], [6400., 6500.])


def test_reference_cache_supports_dr4_and_rejects_mixed_releases(tmp_path, monkeypatch):
    from specforge.ops import gaiaxp

    row_dr4 = dict(
        source_id=17,
        bp_basis_function_id=0,
        bp_coefficients=np.ones(51),
        bp_coefficient_errors=np.ones(51) * 0.1,
        bp_coefficient_correlations=np.zeros(51 * 50 // 2),
        rp_basis_function_id=1,
        rp_coefficients=np.ones(55),
        rp_coefficient_errors=np.ones(55) * 0.1,
        rp_coefficient_correlations=np.zeros(55 * 54 // 2),
    )
    p_dr4 = tmp_path / "xp_continuous_dr4.ecsv"
    Table(rows=[row_dr4]).write(p_dr4)
    assert gaiaxp.detect_release([p_dr4]) == "dr4"
    assert gaiaxp.xp_files(tmp_path) == [p_dr4]
    monkeypatch.setattr(
        gaiaxp,
        "coefficient_bases",
        lambda w, release="dr3": (np.ones((51, len(w))), np.ones((55, len(w)))),
    )
    monkeypatch.setattr(
        gaiaxp,
        "_dr4_corrections",
        lambda: ({"bp": None, "rp": None}, lambda c, _corr, _band: c + 1.0),
    )
    refs = load_references([p_dr4], [6400.0, 6500.0])
    assert np.array_equal(refs[17][0], [212.0, 212.0])
    assert np.allclose(refs[17][1], 1.06)

    row_dr3 = dict(
        source_id=18,
        bp_basis_function_id=56,
        bp_coefficients=np.ones(55),
        bp_coefficient_errors=np.ones(55) * 0.1,
        bp_coefficient_correlations=np.zeros(1485),
        rp_basis_function_id=57,
        rp_coefficients=np.ones(55),
        rp_coefficient_errors=np.ones(55) * 0.1,
        rp_coefficient_correlations=np.zeros(1485),
    )
    p_dr3 = tmp_path / "xp_continuous_dr3.ecsv"
    Table(rows=[row_dr3]).write(p_dr3)
    with pytest.raises(ValueError, match="Mixed Gaia releases"):
        load_references([p_dr4, p_dr3], [6400.0, 6500.0])


def test_response_preserves_density_and_rejects_missing_support():
    native = np.arange(0.5, 10.0)
    response = ComparisonResponse([2., 5., 8.], [[1., 3., 6.], [0., 4., 7.]],
                                  [[3., 7., 10.], [4., 6., 9.]], [[.25, .5, 0.], [.75, .5, 1.]])
    matrix, ok = response.matrix(native)
    assert ok.all()
    assert np.allclose(matrix @ np.ones(10), 1)
    # A linear flux density averaged over each symmetric interval gives its center.
    assert np.allclose(matrix @ native, [2., 5., 8.])
    reverse, ok_reverse = response.matrix(native[::-1])
    assert np.array_equal(ok_reverse, ok)
    assert np.array_equal(reverse @ native[::-1], matrix @ native)
    mask = np.ones(10, bool)
    mask[4] = False
    missing, ok = response.matrix(native, mask)
    assert np.array_equal(ok, [True, False, True])
    assert not missing[1].any()
    _, edge_ok = response.matrix(native[1:])
    assert np.array_equal(edge_ok, [False, True, True])
    with pytest.raises(ValueError, match='monotonic'):
        response.matrix(np.array([1., 2., 2., 4.]))


def test_response_partial_pixel_integrals_and_zero_weight_bands():
    # Independent integration of piecewise-constant levels on [0,1], [1,2], [2,3].
    response = ComparisonResponse([1.5], [[.75], [np.nan]], [[2.5], [np.nan]], [[1.], [0.]])
    m, ok = response.matrix([.5, 1.5, 2.5])
    assert ok[0]
    assert np.allclose(m @ [4., 2., 8.], [(4 * .25 + 2 + 8 * .5) / 1.75])
    with pytest.raises(ValueError, match='sum to one'):
        ComparisonResponse([1.], [[0.]], [[2.]], [[.5]])
    with pytest.raises(ValueError, match='ordered bounds'):
        ComparisonResponse([1.], [[2.]], [[0.]], [[1.]])


def test_reference_covariance_matches_random_coefficient_draws():
    rng = np.random.default_rng(47)
    coefficients = [np.array([4., 1.]), np.array([2., 3.])]
    errors = [np.array([.2, .3]), np.array([.1, .4])]
    correlations = [np.array([.65]), np.array([-.3])]
    # The two bands have different errors and changing merge weights.
    bases = [np.array([[1., .6, 0.], [.2, .4, 0.]]), np.array([[0., .4, .8], [0., .3, 1.]])]
    flux, covariance = sample_reference(coefficients, errors, correlations, bases)
    assert np.allclose(flux, [4.2, 4.5, 4.6])
    assert np.allclose(covariance, covariance.T)
    assert np.linalg.eigvalsh(covariance).min() > 0
    draws = np.zeros((30000, 3))
    for coef, err, rho, basis in zip(coefficients, errors, correlations, bases):
        z = rng.normal(size=(30000, 2))
        # Generate correlated errors without using the covariance implementation.
        z[:, 1] = rho[0] * z[:, 0] + np.sqrt(1 - rho[0]**2) * z[:, 1]
        draws += (coef + z * err) @ basis
    covariance_error = np.sqrt((covariance**2 + np.outer(np.diag(covariance), np.diag(covariance))) / 29999)
    assert np.all(np.abs(np.cov(draws.T) - covariance) < 5 * covariance_error)
    with pytest.raises(ValueError, match='positive semidefinite'):
        coefficient_covariance(np.ones(3), [-.9, -.9, -.9])
    with pytest.raises(ValueError, match='Invalid coefficient'):
        coefficient_covariance([1., 1.], [1.01])


def test_public_gaia_calibrator_basis_and_uncertainty(monkeypatch):
    from importlib.util import find_spec
    if find_spec('gaiaxpy') is None:
        pytest.skip('Gaia XP preparation is an optional dependency.')
    import matplotlib as mpl
    monkeypatch.setitem(mpl.rcParams, 'text.usetex', False)
    import pandas as pd
    from specforge.ops.gaiaxp import coefficient_bases, comparison_response

    wave = np.array([6300., 6350., 6380., 6410., 6440., 6500., 6800., 7000.])
    basis = coefficient_bases(wave)
    assert not mpl.rcParams['text.usetex']
    import gaiaxpy
    coeff, errors, correlations = [], [], []
    row = {'source_id': 1}
    for i, band in enumerate(('bp', 'rp')):
        c = np.zeros(55)
        c[:3] = [100., 15., -8.]
        e = np.linspace(.1, .2, 55) * (i + 1)
        corr = np.zeros(1485)
        row.update({f'{band}_coefficients': c, f'{band}_coefficient_errors': e,
                    f'{band}_coefficient_correlations': corr, f'{band}_n_parameters': 55,
                    f'{band}_standard_deviation': 2. + i})
        coeff.append(c)
        errors.append(e)
        correlations.append(corr)
    output, _ = gaiaxpy.calibrate(pd.DataFrame([row]), sampling=wave / 10, save_file=False)
    flux, cov = sample_reference(coeff, errors, correlations, basis)
    assert np.allclose(flux, output.iloc[0]['flux'] * 100, rtol=1e-12, atol=0)
    assert np.allclose(np.sqrt(np.diag(cov)), output.iloc[0]['flux_error'] * 100, rtol=1e-7, atol=0)
    response = comparison_response(wave)
    assert response.lower[0, 0] < wave[0] < response.upper[0, 0]  # BP dispersion decreases.
    assert response.lower[1, -1] < wave[-1] < response.upper[1, -1]
    m, ok = response.matrix(np.linspace(6000., 7200., 3001))
    assert ok.all() and np.allclose(m.sum(axis=1), 1)
    from specforge.ops import gaiaxp
    if gaiaxp._is_v3():
        bases_dr4 = coefficient_bases(wave, release="dr4")
        c_bp = np.zeros(51)
        c_bp[:3] = [1000.0, 120.0, -40.0]
        c_rp = np.zeros(55)
        c_rp[:3] = [1400.0, -90.0, 50.0]
        e_bp, e_rp = np.linspace(1.0, 2.0, 51), np.linspace(1.5, 3.0, 55)
        corr_bp, corr_rp = np.zeros(51 * 50 // 2), np.zeros(55 * 54 // 2)
        df4 = pd.DataFrame([dict(
            source_id=2, bp_coefficients=c_bp, bp_coefficient_errors=e_bp, bp_coefficient_correlations=corr_bp,
            bp_n_parameters=51, bp_standard_deviation=1.0, rp_coefficients=c_rp, rp_coefficient_errors=e_rp,
            rp_coefficient_correlations=corr_rp, rp_n_parameters=55, rp_standard_deviation=1.0,
        )])
        out4, _ = gaiaxpy.calibrate(df4, sampling=wave / 10, save_file=False, release="dr4",
                                    input_correction=True, disable_info=True)
        corr_by_band, apply_corr = gaiaxp._dr4_corrections()
        coeffs_c = [np.asarray(apply_corr(c, corr_by_band[b], b), float) for b, c in (("bp", c_bp), ("rp", c_rp))]
        flux4, cov4 = sample_reference(coeffs_c, [e_bp, e_rp], [corr_bp, corr_rp], bases_dr4)
        assert np.allclose(flux4, out4.iloc[0]["flux"] * 100, rtol=1e-12, atol=0)
        assert np.allclose(np.sqrt(np.diag(cov4)), out4.iloc[0]["flux_error"] * 100, rtol=1e-7, atol=0)
        resp4 = comparison_response(wave, release="dr4")
        m4, ok4 = resp4.matrix(np.linspace(6000., 7200., 3001))
        assert ok4.all() and np.allclose(m4.sum(axis=1), 1)


def test_gaia_match_moves_the_source_to_the_epoch_and_flags_neighbors():
    from specforge.ops import gaiaref as m

    def source(sid, ra, dec, pmra=0.0, pmdec=0.0):
        return dict(source_id=str(sid), ra=str(ra), dec=str(dec), pmra=str(pmra), pmdec=str(pmdec),
                    ref_epoch="2016.0")

    sources = [source(1, 10.0, -20.0, pmra=300.0, pmdec=-200.0),  # 3.3 and 2.2 arcsec in 11 years
               source(2, 10.01, -20.0), source(3, 10.01 + 2.0 / 3600 / np.cos(np.radians(20.0)), -20.0),
               source(4, 11.0, -21.0, pmra="", pmdec="")]
    dt = 2026.9 - 2016.0
    moved = (10.0 + 0.3 * dt / 3600 / np.cos(np.radians(20.0)), -20.0 - 0.2 * dt / 3600)
    targets = [dict(name="fast", ra=moved[0], dec=moved[1], epoch=2026.9),
               dict(name="pair", ra=10.01, dec=-20.0, epoch=2026.9),
               dict(name="no proper motion", ra=11.0, dec=-21.0 + 0.5 / 3600, epoch=2026.9),
               dict(name="nothing", ra=12.0, dec=-22.0, epoch=2026.9),
               dict(name="fast", ra=0.0, dec=0.0, epoch=2026.9)]  # the second row of a name is not used
    out = {r["name"]: r for r in m.match(targets, sources)}
    assert set(out) == {"fast", "pair", "no proper motion"}
    assert out["fast"]["source_id"] == "1" and out["fast"]["sep_arcsec"] < 0.01 and out["fast"]["neighbor"] == 0
    assert out["pair"]["source_id"] == "2" and out["pair"]["neighbor"] == 1
    assert out["no proper motion"]["source_id"] == "4" and out["no proper motion"]["sep_arcsec"] == pytest.approx(0.5)
    assert out["fast"]["target_ra"] == moved[0] and float(out["fast"]["ra"]) == 10.0


def test_flux_calibration_solve_recovers_gray_values_and_sensitivity():
    from specforge.ops import fluxcal as m
    rng = np.random.default_rng(4)
    nstar, nch = 40, 60
    gray = rng.normal(0, 0.3, nstar)
    gray -= np.median(gray)
    sens = np.sin(np.arange(nch) / 9.0) + 2.0
    L = gray[:, None] + sens[None, :] + rng.normal(0, 0.01, (nstar, nch))
    L[rng.uniform(size=L.shape) < 0.1] = np.nan
    L[3] += 0.5 * np.linspace(-1, 1, nch)  # one star with a wrong color does not change the others
    L[:, 5] = np.nan  # a sample without stars
    L[:4, 6] = 1.0
    L[4:, 6] = np.nan  # a sample with 4 stars only: no sensitivity
    g, s = m.solve(L)
    assert np.isnan(s[5]) and np.isnan(s[6])
    ok = np.isfinite(s)
    offset = np.median(s[ok] - sens[ok])
    assert np.max(np.abs(s[ok] - sens[ok] - offset)) < 0.02
    keep = np.arange(nstar) != 3
    assert np.max(np.abs((g - gray + offset)[keep])) < 0.02


def test_weighted_median_follows_the_weights_and_ignores_missing_values():
    from specforge.ops import fluxcal as fc
    v = np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [5.0, np.nan, 1.0, 3.0, np.nan]])
    assert np.allclose(fc.weighted_median(v, np.ones(v.shape), 1), [3.0, 3.0])
    w = np.array([[1.0, 1.0, 1.0, 1.0, 10.0], [0.0, 1.0, 1.0, 1.0, 1.0]])
    assert np.allclose(fc.weighted_median(v, w, 1), [5.0, 1.0])  # row 2: only the values 1 and 3 count
    assert np.allclose(fc.weighted_median(v, np.ones(v.shape), 0), [1.0, 2.0, 1.0, 3.0, 5.0])
    assert np.isnan(fc.weighted_median(np.full((2, 3), np.nan), np.ones((2, 3)), 1)).all()


def test_sensitivity_comes_from_the_stars_whose_sky_error_is_small():
    """Faint stars under a bright sky have a color error; with the weights they do not move the sensitivity."""
    from specforge.ops import fluxcal as fc
    rng = np.random.default_rng(3)
    nstar, nch = 60, 90
    x = np.linspace(-0.5, 0.5, nch)
    truth = 0.3 * np.sin(4 * x)
    gray = rng.normal(0, 0.1, nstar)
    faint = np.arange(nstar) >= 15  # three quarters of the stars
    sky_ratio = np.where(faint, 3.0, 0.05)[:, None] * np.ones(nch)
    L = truth[None, :] + gray[:, None] + rng.normal(0, 0.01, (nstar, nch))
    L[faint] += 0.3 * x[None, :]  # the sky error of the faint stars: a color term of 0.3
    V = np.full((nstar, nch), 0.01**2)
    _, plain = fc.solve(L)
    _, weighted = fc.solve(L, fc.sample_weights(V, sky_ratio, np.full(nch, 0.05)))

    def slope(s):
        return np.polyfit(x, s - truth, 1)[0]

    assert abs(slope(plain) - 0.3) < 0.03  # the median star is a faint star
    assert abs(slope(weighted)) < 0.03
    assert np.std(weighted - truth - np.mean(weighted - truth)) < 0.01
    # A star without a sky ratio (no support in that sample) has no weight there.
    w = fc.sample_weights(V, np.where(np.arange(nch) < 5, np.nan, sky_ratio), np.full(nch, 0.05))
    assert (w[:, :5] == 0).all() and (w[:, 5:] > 0).all()


def test_dr4_healpix_region_mapping_covers_all_twelve_faces():
    from specforge.ops.gaiaref import _sid_to_region

    reg_set = {"001", "012", "111", "932", "A01", "B13"}
    # Face 0, digits starting 12... -> must hit "012", NOT "001" via zero-padding.
    sid_f0 = ((0 << 24) | (1 << 22) | (2 << 20)) << 35
    assert _sid_to_region(sid_f0, reg_set) == "012"
    # Face 1, digits starting 11... -> "111".
    sid_f1 = ((1 << 24) | (1 << 22) | (1 << 20)) << 35
    assert _sid_to_region(sid_f1, reg_set) == "111"
    # Face 9, digits starting 32... -> "932".
    sid_f9 = ((9 << 24) | (3 << 22) | (2 << 20)) << 35
    assert _sid_to_region(sid_f9, reg_set) == "932"
    # Face 10 -> "A01", Face 11 -> "B13" (must NOT collide with face-1 "111").
    sid_f10 = ((10 << 24) | (0 << 22) | (1 << 20)) << 35
    sid_f11 = ((11 << 24) | (1 << 22) | (3 << 20)) << 35
    assert _sid_to_region(sid_f10, reg_set) == "A01"
    assert _sid_to_region(sid_f11, reg_set) == "B13"


def test_calibrators_relaxed_keeps_nss_and_variables_only_for_fallback(tmp_path):
    from specforge.ops import fluxcal as fc

    (tmp_path / "targets_gaia.csv").write_text(
        "name,source_id,has_xp_continuous,neighbor,phot_variable_flag,non_single_star,ruwe,"
        "phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag\n"
        "clean,1,True,0,NOT_AVAILABLE,0,1.0,14.0,14.5,13.5\n"
        "var_star,2,True,0,VARIABLE,0,1.0,14.0,14.5,13.5\n"
        "nss_star,3,True,0,NOT_AVAILABLE,1,1.0,14.0,14.5,13.5\n"
        "high_ruwe,4,True,0,NOT_AVAILABLE,0,2.5,14.0,14.5,13.5\n"
        "crowded,5,True,1,NOT_AVAILABLE,0,1.0,14.0,14.5,13.5\n"
    )
    assert set(fc.calibrators(tmp_path)) == {"clean"}
    assert set(fc.calibrators(tmp_path, relaxed=True)) == {"clean", "var_star", "nss_star"}


def test_edge_windows_start_at_the_arm_ends_and_cover_at_most_half_of_the_arm():
    from specforge.ops.fluxcal import EDGE_WINDOWS, edge_windows

    win = edge_windows(3922.0, 4357.0, blue_limit=0.0)
    assert np.all(np.diff(win[:, 0]) > 0) and np.allclose(win[:, 0], (win[:, 1] + win[:, 2]) / 2)
    assert len(win) == 2 * len(EDGE_WINDOWS) and np.all(win[:, 2] - win[:, 1] == 80)
    blue, red = win[win[:, 0] < 4140], win[win[:, 0] > 4140]
    assert np.allclose(blue[:, 0] - 3922, [40, 80, 120, 160]) and np.allclose(4357 - red[::-1, 0], blue[:, 0] - 3922)
    assert blue[:, 1].min() == 3922 and red[:, 2].max() == 4357 and np.all(blue[:, 2] <= (3922 + 4357) / 2)
    assert len(edge_windows(5000.0, 5200.0)) == 2  # a short arm gets only the windows at its ends
    assert edge_windows(3922.0, 4357.0)[:, 1].min() >= 4000  # none over Ca II H and K


def test_edge_sensitivity_recovers_a_curved_sensitivity_at_the_arm_ends():
    """Stars with gray offsets and sloped spectra; the sensitivity falls at the ends of each arm."""
    from types import SimpleNamespace

    from specforge.ops.fluxcal import edge_sensitivity, edge_windows

    rng = np.random.default_rng(3)
    arms = [(3919.0, 4359.0), (5154.0, 5733.0), (6097.0, 6788.0)]

    def log_s(w, lo, hi):
        c = (lo + hi) / 2
        return 2.0 - 0.5 * ((w - c) / 250.0) ** 2

    n = 12
    gray = rng.normal(0, 0.2, n)
    amp, slope = rng.uniform(1, 3, n), rng.normal(0, 0.3, n)

    def flux_density(k, w):
        return amp[k] * (1 + slope[k] * (w - 5000.0) / 3000.0)

    spectra = []
    for lo, hi in arms:
        wave = np.tile(np.arange(lo, hi + 0.25, 0.5), (n, 1))
        rate = np.array([np.exp(log_s(wave[k], lo, hi) + gray[k]) * flux_density(k, wave[k]) for k in range(n)])
        flux = rate * 0.5 * 100.0  # electrons per pixel of 0.5 A in 100 s
        spectra.append(SimpleNamespace(wave=wave, flux=flux, err=0.001 * flux, sky=np.zeros_like(flux),
                                       header={"EXPTIME": 100.0}))

    def references(wavelengths, ids):
        return {k: (flux_density(k, wavelengths), np.diag(np.full(len(wavelengths), 1e-12))) for k in ids}

    centers, values = edge_sensitivity(spectra, list(range(n)), list(range(n)), gray, [0.01] * 3, references)
    for i, (lo, hi) in enumerate(arms):
        ok = np.isfinite(centers[i])
        assert ok.sum() == len(edge_windows(lo, hi)) == (5 if i == 0 else 8)  # the blue arm: none below 4000 A
        err = values[i, ok] - log_s(centers[i, ok], lo, hi)
        # Second order: W**2 / 24 times the curvature of ln s, 0.004 for 80 A and a fall of 40% at the arm end.
        assert np.all(np.abs(err) < 0.005)
    # Fewer stars than MIN_STARS give no value.
    centers, values = edge_sensitivity(spectra, list(range(5)), list(range(5)), gray[:5], [0.01] * 3, references)
    assert np.isnan(values).all()


def test_arm_curve_adds_the_windows_beyond_the_samples_and_reads_files_without_them():
    from specforge.ops.fluxcal import SAMPLING, arm_curve

    log_s = np.full((3, len(SAMPLING)), np.nan)
    inner = (SAMPLING >= 3960) & (SAMPLING <= 4280)
    log_s[0, inner] = 1.0
    old = dict(wavelength=SAMPLING, arms=np.array(["BLUE", "GREEN", "RED"]), log_sensitivity=log_s)
    w, v = arm_curve(old, "BLUE")
    assert w.min() == 3960 and w.max() == 4280 and len(arm_curve(old, "GREEN")[0]) == 0
    edge_w = np.full((3, 4), np.nan)
    edge_w[0] = [3932.0, 3958.0, 4300.0, 4347.0]  # 3958 is within EDGE_MARGIN of the first sample
    new = dict(old, edge_wavelength=edge_w, edge_log_sensitivity=np.where(np.isfinite(edge_w), 0.5, np.nan))
    w, v = arm_curve(new, "BLUE")
    assert w[0] == 3932 and w[-1] == 4347 and 3958 not in w and np.all(np.diff(w) > 0)
    assert v[0] == 0.5 and v[len(w) // 2] == 1.0
