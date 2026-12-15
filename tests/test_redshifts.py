"""Tests of ``validation/check_redshifts.py`` with injected truth; they need no data files."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "check_redshifts", Path(__file__).resolve().parent.parent / "validation" / "check_redshifts.py")
cz = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cz)


def _spectrum(rng, z, v, lines, sigma_kms=70.0, lo=6800.0, hi=7800.0, step=0.35, noise=8.0, slope=0.02):
    """A continuum with a slope and Gaussian emission lines ``(rest wavelength, peak)`` at ``z`` and offset ``v``."""
    wave = np.arange(lo, hi, step)
    flux = 100.0 + slope * (wave - lo)
    for rest, peak in lines:
        c = rest * (1 + z) * (1 + v / cz.C_KMS)
        flux = flux + peak * np.exp(-0.5 * ((wave / c - 1) * cz.C_KMS / sigma_kms) ** 2)
    return wave, flux + rng.normal(0, noise, wave.size), np.full(wave.size, noise)


def test_line_fit_recovers_the_velocity_and_its_error_against_a_monte_carlo():
    """H-alpha and [N II] at a known offset from the catalog redshift: no bias, and the error describes the scatter."""
    rng = np.random.default_rng(3)
    z, truth = 0.1, 35.0
    lines = [(6564.614, 60.0), (6585.27, 24.0), (6549.86, 24.0 / 3.05)]
    out = [cz.fit_group(*_spectrum(rng, z, truth, lines), z, ("HA", "NII")) for _ in range(80)]
    v, e = np.array([r["v"] for r in out]), np.array([r["v_err"] for r in out])
    assert all(r["detection"] > cz.DETECTION and not r["edge"] for r in out)
    assert abs(v.mean() - truth) < 3 * v.std() / np.sqrt(len(v))
    assert 0.8 < np.std((v - truth) / e) < 1.25  # the error from the curvature against the scatter of the trials
    assert np.median([r["sigma"] for r in out]) == pytest.approx(70.0, rel=0.1)
    assert 0.8 < np.median([r["chi2"] for r in out]) < 1.2


def test_doublet_with_a_free_ratio_and_a_spectrum_without_lines():
    rng = np.random.default_rng(4)
    z = 0.12
    doublet = [(3727.092, 30.0), (3729.875, 42.0)]
    out = [cz.fit_group(*_spectrum(rng, z, -50.0, doublet, sigma_kms=50.0, lo=4000.0, hi=4400.0, step=0.3), z,
                        ("OII",)) for _ in range(40)]
    v, e = np.array([r["v"] for r in out]), np.array([r["v_err"] for r in out])
    assert abs(v.mean() + 50.0) < 3 * v.std() / np.sqrt(len(v)) and 0.75 < np.std((v + 50.0) / e) < 1.3
    # Noise alone: no detection in most trials (the search has many independent velocities).
    empty = [cz.fit_group(*_spectrum(rng, z, 0.0, [], lo=4000.0, hi=4400.0, step=0.3), z, ("OII",)) for _ in range(40)]
    assert sum(cz.good(dict(r, edge=int(r["edge"]))) for r in empty) <= 1
    # A line outside the spectrum, or in an atmospheric band, gives no fit.
    wave, flux, err = _spectrum(rng, z, 0.0, [], lo=4000.0, hi=4400.0, step=0.3)
    assert cz.fit_group(wave, flux, err, 0.4, ("OII",)) is None
    assert cz.fit_group(*_spectrum(rng, 0.162, 0.0, [(6564.614, 60.0)]), 0.162, ("HA", "NII")) is None


def test_fields_boxes_and_matches_across_ra_zero():
    index, fields = cz.assign_fields([(359.9, -22.0), (0.2, -22.1), (11.2, -24.7), (359.8, -22.2)])
    assert index.tolist() == [0, 0, 1, 0] and len(fields) == 2
    ra, dec = cz.center([359.5, 0.5], [-22.0, -22.0])
    assert min(ra, 360 - ra) < 1e-6 and dec == pytest.approx(-22.0, abs=0.01)
    assert cz.field_name(11.22, -24.74) == "011.2-24.7"
    (r1, d1), (r2, d2) = cz.boxes(0.3, -22.0, 1.4)
    assert r1[0] == 0.0 and r2[1] == 360.0 and r2[0] == pytest.approx(360 + 0.3 - 1.4 / np.cos(np.radians(23.4)))
    assert d1 == d2 == (-23.4, -20.6)
    assert len(cz.boxes(120.0, -45.0, 1.4)) == 1
    idx = cz.match_positions([10.0, 10.0, 359.99999], [-5.0, -5.01, 0.0], [10.0002, 0.00001, 10.1],
                             [-5.0, 0.0, -5.0], 1.0)
    assert idx.tolist() == [0, -1, 1]  # 0.72 arcsec; no object; 0.07 arcsec across RA 0


def test_match_counts_the_galaxies_of_each_catalog_and_field(tmp_path):
    targets = [dict(name="t1", ra=11.2, dec=-24.7, field="A"), dict(name="t2", ra=11.3, dec=-24.7, field="A"),
               dict(name="t3", ra=11.4, dec=-24.7, field="A"), dict(name="t4", ra=50.0, dec=-40.0, field="B")]
    rows = [dict(catalog="desi", id="1", ra=11.2, dec=-24.7001, z=0.2, z_err_kms=10, quality=0, kind="GALAXY",
                 secure=1, field="A"),
            dict(catalog="desi", id="2", ra=11.3, dec=-24.7, z=1.2, z_err_kms=10, quality=0, kind="QSO", secure=1,
                 field="A"),
            dict(catalog="desi", id="3", ra=11.4, dec=-24.7, z=0.0001, z_err_kms=10, quality=0, kind="GALAXY",
                 secure=1, field="A"),
            dict(catalog="desi", id="4", ra=11.5, dec=-24.7, z=0.3, z_err_kms=10, quality=4, kind="GALAXY",
                 secure=0, field="A")]
    cz.write_csv(tmp_path / "catalog_desi.csv", rows, cz.CATALOG_COLUMNS)
    matches, counts = cz.match_catalogs(targets, tmp_path, 1.0)
    assert counts[("desi", "A")] == dict(catalog_objects=4, matched=3, secure=3, galaxies=1, no_answer=0)
    assert counts[("desi", "B")]["catalog_objects"] == 0
    assert [(m["name"], m["galaxy"]) for m in matches] == [("t1", 1), ("t2", 0), ("t3", 0)]  # a quasar, a star
    table = cz.count_table(counts).splitlines()
    assert table[2] == "| A | 1 (3, 4) |" and table[3] == "| B | - |" and table[4] == "| all | 1 (3, 4) |"


def test_catalog_rows_get_one_form():
    text = ("#\n#   VizieR Astronomical Server\n#Column\tcz\t(I7)\n_RAJ2000\t_DEJ2000\t6dFGS\tcz\te_cz\tq_cz\n"
            "deg\tdeg\t \tkm/s\tkm/s\t \n-------\t-------\t---\t---\t---\t-\n"
            "011.2500000\t-24.7400000\tg0045000-244424\t  14989.6\t 30\t4\n"
            "011.3000000\t-24.7000000\tx\t \t \t1\n011.3000000\t-24.7000000\ty\t100\t 60\t2\n\n")
    rows = cz.normalize("6dfgs", cz.parse_table(text, "\t"))
    assert len(rows) == 2 and rows[0]["z"] == pytest.approx(0.05, rel=1e-3) and rows[0]["id"] == "g0045000-244424"
    assert rows[0]["ra"] == 11.25 and rows[0]["dec"] == -24.74
    assert rows[0]["z_err_kms"] == 46.0 and rows[0]["secure"] == 1  # the error is not below that of the paper
    assert rows[1]["z_err_kms"] == 60.0 and rows[1]["secure"] == 0
    rows = cz.normalize("desi", [
        {"_RAJ2000": "36.0", "_DEJ2000": "-5.0", "TargetID": "1", "z": "0.5", "e_z": "0.0001", "ZWARN": "0",
         "OType": "GALAXY", "delChi2": "500"},
        {"_RAJ2000": "36.0", "_DEJ2000": "-5.0", "TargetID": "2", "z": "0.3", "e_z": "0.0001", "ZWARN": "0",
         "OType": "GALAXY", "delChi2": "12"},
        {"_RAJ2000": "36.0", "_DEJ2000": "-5.0", "TargetID": "3", "z": "1.5", "e_z": "0.0003", "ZWARN": "4",
         "OType": "QSO", "delChi2": "900"}])
    assert rows[0]["z_err_kms"] == pytest.approx(0.0001 * cz.C_KMS / 1.5, abs=0.01) and rows[0]["kind"] == "GALAXY"
    assert [r["secure"] for r in rows] == [1, 0, 0]
    rows = cz.normalize("sdss", cz.parse_table("#Table1\nspecObjID,z,zErr,zWarning,class,ra,dec\n"
                                               "77,0.25,2e-5,0,GALAXY,26.0,-0.03\n", ","))
    assert rows[0]["secure"] == 1 and rows[0]["z_err_kms"] == 10.0 and rows[0]["dec"] == -0.03
    rows = cz.normalize("ozdes", [{"_RAJ2000": "9.4", "_DEJ2000": "-44.0", "ID": "a", "z": "0.2", "q_z": "4",
                                   "Type": "AGN_monitoring,RedMaGiC"}])
    assert np.isnan(rows[0]["z_err_kms"]) and rows[0]["secure"] == 1 and "AGN" in rows[0]["kind"]
    (url,) = cz.catalog_urls("desi", 35.86, -5.04, 1.3)
    assert url.startswith(cz.VIZIER) and "V%2F161%2Fzcatdr1" in url and "ZCAT_PRIM=1" in url and "-c.rd=1.3000" in url
    urls = cz.catalog_urls("sdss", 0.3, -1.0, 1.3)
    assert len(urls) == 2 and all(u.startswith(cz.SKYSERVER) and "SpecObj" in u for u in urls)


def test_summary_separates_the_catalog_offset_from_the_difference_of_the_arms():
    """Galaxies with a catalog error of 80 km/s, a common offset of +12 km/s and a red arm that is 6 km/s high."""
    rng = np.random.default_rng(5)
    lines, matches, errors = [], [], []
    for g in range(300):
        cat = rng.normal(0, 80.0)  # the error of the catalog redshift of this galaxy
        errors.append(cat)
        matches.append(dict(catalog="2dfgrs", name=f"g{g}", secure=1, galaxy=1, z=0.1 + 1.1 * cat / cz.C_KMS))
        if g % 2:
            matches.append(dict(catalog="desi", name=f"g{g}", secure=1, galaxy=1, z=0.1))
        for frame in ("f1", "f2"):
            # H-beta is in the overlap of the blue and green arms; the blue arm gives it 2 km/s more.
            for arm, groups in (("BLUE", (("OII", 0.0), ("HB", 2.0))), ("GREEN", (("HB", 0.0), ("OIII", 0.0))),
                                ("RED", (("HA+NII", 6.0), ("SII", 6.0)))):
                for group, shift in groups:
                    lines.append(dict(name=f"g{g}", field="f", catalog="2dfgrs", id=str(g), z=0.1, z_err_kms=80.0,
                                      spectrograph="LRA", arm=arm, frame=frame, group=group,
                                      v=12.0 + shift - cat + rng.normal(0, 4.0), v_err=4.0, sigma=60.0,
                                      detection=100.0, chi2=1.0, snr=12.0, edge=0, n_pix=200, median_snr=5.0))
    lines.append(dict(lines[0], name="weak", detection=10.0))  # not a detection
    lines.append(dict(lines[0], name="blunder", v=450.0))  # a wrong catalog redshift
    s = cz.summarize(lines, matches)
    c = s["catalogs"]["2dfgrs"]
    assert s["detections"] == len(lines) - 1 and c["with_lines"] == 301 and c["blunders"] == 1 and c["galaxies"] == 300
    # The mean of the six groups is 12 + 14 / 6 km/s; the median over the galaxies has the catalog errors.
    assert c["offset"]["median"] == pytest.approx(12 + 14 / 6 - np.median(errors), abs=1.0)
    assert c["offset"]["scatter"] == pytest.approx(80, rel=0.2)
    assert c["offset_lra"]["n"] == 300 and c["offset_lrb"]["n"] == 0 and c["offset_red"]["n"] == 300
    assert c["fields"] == {"f": c["offset"]}
    assert c["catalog_error_median"] == 80.0 and c["our_error_median"] == pytest.approx(4 / np.sqrt(12), abs=0.01)
    between = s["between_catalogs"]["2dfgrs-desi"]  # the catalog error alone, without the spectra
    assert between["n"] == 150 and between["median"] == pytest.approx(np.median(errors[1::2]), abs=0.5)
    assert between["scatter"] == pytest.approx(80, rel=0.25)
    red = s["arms"]["red-green"]
    assert red["median"] == pytest.approx(6.0, abs=0.6) and red["normalized_sigma"] == pytest.approx(1.0, abs=0.15)
    assert s["arms"]["blue-green"]["median"] == pytest.approx(1.0, abs=0.6) and s["arms"]["blue-green"]["n"] == 600
    overlap = s["overlap"]["blue-green"]  # the same lines in the two arms
    assert overlap["n"] == 600 and overlap["median"] == pytest.approx(2.0, abs=0.7) and overlap["excess"] < 2.5
    assert s["overlap"]["red-green"]["n"] == 0 and "red-blue" not in s["overlap"]
    assert s["repeats"]["red"]["n"] == 300 and s["repeats"]["red"]["normalized_sigma"] == pytest.approx(1.0, abs=0.2)
    assert abs(s["groups"]["SII"]["minus_others"]["median"]) < 1.0 and s["groups"]["SII"]["detections"] == 600
    assert s["groups"]["OII"]["minus_others"]["median"] == pytest.approx(-2.0, abs=0.8)
