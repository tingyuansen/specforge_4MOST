"""Operations tools without network access: ingest, ledger, database, QC pages, comparison and L1 export."""

from astropy.io import fits
import numpy as np
import pytest
from specforge.core.spectrum import EchelleSpectrum
from specforge.ops import ingest as ing
from specforge.ops.compare import compare, compare_fiber, match


# test_ops: Tests of the operations tools (ingest, ledger, database, QC pages, comparison) without network access.

def _fits(path, value=1.0):
    hdu = fits.PrimaryHDU(np.full((20, 20), value, np.float32))
    hdu.writeto(path, checksum=True, overwrite=True)  # adds CHECKSUM and DATASUM
    return path


def _rows(n, release="2000-01-01T00:00:00Z", start="2026-11-27T0{}:00:00"):
    return [dict(dp_id=f"QMOST.2026-11-27T0{i}:00:00.000", dp_cat="SCIENCE", dp_type="OBJECT",
                 ins_mode="NORMAL", filter_path="NDF5,", object="F", exposure=60.0, exp_start=start.format(i),
                 access_estsize=10, release_date=release, last_mod_date="2015-01-01") for i in range(n)]


def test_night_is_the_evening_date():
    assert ing.night_of("2012-01-02T07:49:43.423Z") == "20120101"
    assert ing.night_of("2012-01-01T23:10:00") == "20120101"
    assert ing.night_of("2012-01-01T17:00:00") == "20120101"  # a night starts at solar noon at Paranal


def test_late_day_calibrations_belong_to_the_night_before_them():
    from specforge.ops.archive import night_of_mjd

    # the arcs and lamp flats of the morning of 2026-12-06 ended at 13:03 UT
    assert ing.night_of("2026-12-06T12:00:34.593Z") == "20261205"
    assert ing.night_of("2026-12-06T13:02:47.117Z") == "20261205"
    assert ing.night_of("2026-12-06T16:59:59") == "20261205"
    assert ing.night_of("2026-12-06T22:47:10.763Z") == "20261206"
    # the same convention for the time of a product (MJD 61380.0 is 2026-12-06T00:00 UT)
    assert night_of_mjd(61380.0 + 3.0 / 24) == "20261205"
    assert night_of_mjd(61380.0 + 13.0 / 24) == "20261205"
    assert night_of_mjd(61380.0 + 16.9 / 24) == "20261205"
    assert night_of_mjd(61380.0 + 17.1 / 24) == "20261206"


def test_refile_moves_the_frames_of_another_night_convention(tmp_path):
    raw, ledger = tmp_path / "raw", tmp_path / "ledger.sqlite"
    starts = dict(A="2026-12-06T03:00:00", B="2026-12-06T12:30:00", C="2026-12-06T13:00:00", D="2026-12-06T23:00:00")
    led = ing.Ledger(ledger)
    led.add([dict(dp_id=k, dp_cat="CALIB", dp_type="FLAT,DAY", exp_start=v, release_date="2000-01-01T00:00:00Z",
                  last_mod_date="2015-01-01") for k, v in starts.items()], "QMOST")
    # the state that the convention "start minus 12 hours" left: B and C are in the night after their own
    for k, night in dict(A="20261205", B="20261206", C="20261206", D="20261206").items():
        fields = dict(night=night)
        if k != "C":  # C is listed and not yet downloaded
            (raw / night).mkdir(parents=True, exist_ok=True)
            fields.update(state="verified", path=str(_fits(raw / night / f"{k}.fits")))
        led.set(k, **fields)
    led.close()

    moves = [("B", "20261206", "20261205"), ("C", "20261206", "20261205")]
    assert ing.refile(raw, ledger, dry_run=True) == moves
    assert (raw / "20261206" / "B.fits").exists()  # a dry run moves nothing
    assert ing.refile(raw, ledger) == moves
    assert (raw / "20261205" / "B.fits").exists() and not (raw / "20261206" / "B.fits").exists()
    assert (raw / "20261205" / "A.fits").exists() and (raw / "20261206" / "D.fits").exists()
    led = ing.Ledger(ledger)
    rows = {r["dp_id"]: dict(r) for r in led.db.execute("select dp_id, night, path, state from frames")}
    led.close()
    assert {k: r["night"] for k, r in rows.items()} == dict(A="20261205", B="20261205", C="20261205", D="20261206")
    assert rows["B"]["path"] == str(raw / "20261205" / "B.fits") and rows["B"]["state"] == "verified"
    assert rows["C"]["path"] is None and rows["C"]["state"] == "listed"
    assert ing.refile(raw, ledger) == []  # nothing is left to move

    # a file at the new place is never replaced
    led = ing.Ledger(ledger)
    led.set("B", night="20261206")
    led.close()
    _fits(raw / "20261206" / "B.fits")
    with pytest.raises(FileExistsError):
        ing.refile(raw, ledger)
    assert (raw / "20261206" / "B.fits").exists() and (raw / "20261205" / "B.fits").exists()


def test_verify_finds_damaged_files(tmp_path):
    good = _fits(tmp_path / "a.fits")
    assert ing.verify(good)[0]
    data = bytearray(good.read_bytes())
    data[-100] ^= 0xFF  # one changed byte in the data
    bad = tmp_path / "b.fits"
    bad.write_bytes(bytes(data))
    assert not ing.verify(bad)[0]
    short = tmp_path / "c.fits"
    short.write_bytes(bytes(data[:-10]))
    assert not ing.verify(short)[0]


def test_download_refuses_a_truncated_response(tmp_path, monkeypatch):
    import http.server
    import threading

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200)
            self.send_header("Content-Length", "10000")
            self.end_headers()
            self.wfile.write(b"x" * 5760)  # the connection closes before the announced length

        def log_message(self, *args):
            pass

    server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.handle_request)
    thread.start()
    monkeypatch.setattr(ing, "PORTAL", f"http://127.0.0.1:{server.server_port}/")
    with pytest.raises(OSError, match="5760 of 10000"):
        ing.download("QMOST.2026-11-27T00:00:00.000", tmp_path / "a.fits")
    thread.join()
    server.server_close()
    assert not (tmp_path / "a.fits").exists() and not (tmp_path / "a.fits.part").exists()


def test_download_joins_byte_ranges_and_tries_a_failed_range_again(tmp_path, monkeypatch):
    """A portal with byte ranges gives the file from parallel ranges; one failed range is fetched again."""
    import http.server
    import threading

    payload = bytes(np.random.default_rng(4).integers(0, 256, 10 * 2880, dtype=np.uint8))
    requests, failed = [], []

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            lo, hi = (int(v) for v in self.headers["Range"].split("=")[1].split("-"))
            hi = min(hi, len(payload) - 1)
            requests.append((lo, hi))
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(payload)}")
            self.send_header("Content-Length", str(hi - lo + 1))
            self.end_headers()
            if lo == 2 * 2880 and not failed:  # the first answer to this range ends after 1000 bytes
                failed.append(lo)
                self.wfile.write(payload[lo:lo + 1000])
                self.close_connection = True
                return
            self.wfile.write(payload[lo:hi + 1])

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever)
    thread.start()
    try:
        monkeypatch.setattr(ing, "PORTAL", f"http://127.0.0.1:{server.server_port}/")
        monkeypatch.setattr(ing, "RANGE_BYTES", 2880)
        monkeypatch.setattr(ing.time, "sleep", lambda seconds: None)
        path = ing.download("QMOST.2026-11-27T05:12:15.963", tmp_path / "a.fits", connections=3)
    finally:
        server.shutdown()
        thread.join()
        server.server_close()
    assert path.read_bytes() == payload and not (tmp_path / "a.fits.part").exists()
    # The first request is the one-byte probe; the short range continues from its byte 1000.
    assert requests[0] == (0, 0) and failed == [2 * 2880] and (2 * 2880 + 1000, 3 * 2880 - 1) in requests
    assert sorted(set(requests[1:]) - {(2 * 2880 + 1000, 3 * 2880 - 1)}) == [(k * 2880, (k + 1) * 2880 - 1)
                                                                            for k in range(10)]


def test_downloads_of_one_process_share_five_connections(tmp_path, monkeypatch):
    """ESO asks for at most five concurrent downloads: three files over eight connections each stay within them."""
    import threading
    import time
    from concurrent.futures import ThreadPoolExecutor

    payload = b"SIMPLE" + bytes(np.random.default_rng(5).integers(0, 256, 40 * 2880 - 6, dtype=np.uint8))
    lock, open_now, peak = threading.Lock(), [0], [0]

    class Answer:  # one open request to the portal
        def __init__(self, lo, hi):
            self.status, self.left = 206, payload[lo:hi + 1]
            self.headers = {"Content-Range": f"bytes {lo}-{hi}/{len(payload)}"}

        def __enter__(self):
            return self

        def __exit__(self, *error):
            with lock:
                open_now[0] -= 1

        def read(self, n=-1):
            time.sleep(0.001)  # the other downloads run in this time
            block, self.left = self.left[:n], self.left[n:]
            return block

    def urlopen(request, timeout=None):
        lo, hi = (int(v) for v in request.get_header("Range").split("=")[1].split("-"))
        with lock:
            open_now[0] += 1
            peak[0] = max(peak[0], open_now[0])
        return Answer(lo, min(hi, len(payload) - 1))

    monkeypatch.setattr(ing.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(ing, "RANGE_BYTES", 2880)
    assert ing.MAX_CONNECTIONS == 5 and ing.CONNECTIONS <= ing.MAX_CONNECTIONS
    with ThreadPoolExecutor(3) as pool:
        paths = list(pool.map(lambda k: ing.download(f"QMOST.{k}", tmp_path / f"{k}.fits", connections=8), range(3)))
    assert all(p.read_bytes() == payload for p in paths)
    assert peak[0] == ing.MAX_CONNECTIONS and open_now[0] == 0


def _product(path, frame="20261127T030000", field="F1", mjd=61371.125, chi2=1.02, masked=0):
    nf, ny = 4, 500
    rng = np.random.default_rng(1)
    flux = rng.normal(1000, 10, (nf, ny))
    h = fits.Header()
    h["SFFRAME"], h["OBJECT"], h["MJD-MID"], h["EXPTIME"] = frame, field, mjd, 600.0
    flux[1, :masked] = np.nan
    h["HIERARCH SF SKY_CHI2_CV"], h["HIERARCH SF NOISE_FLOOR"] = chi2, 0.0014
    table = dict(type=np.array(["OBJECT", "OBJECT", "SKY", "UNUSED"]), name=np.array(["s1", "s2", "", ""]),
                 ra=np.array([10.0, 10.01, np.nan, np.nan]), dec=np.array([-5.0, -5.0, np.nan, np.nan]),
                 barycorr=np.zeros(4), sky_shift=np.zeros(4), sky_shift_err=np.zeros(4), sky_scale=np.ones(4),
                 sky_scale_err=np.zeros(4))
    sp = EchelleSpectrum(wave=np.tile(np.linspace(5000, 5100, ny), (nf, 1)), flux=flux, err=np.full((nf, ny), 10.0),
                         sky=np.zeros((nf, ny)), blaze=np.ones((nf, ny)),
                         orders=np.arange(1, nf + 1), header=h, flaterr=np.zeros((nf, ny)), order_table=table)
    sp.write(path)
    return path


def test_archive_finds_fibers_by_position_name_and_flag(tmp_path):
    from specforge.ops.archive import FLAGS, Archive, build

    first = _product(tmp_path / "LRA_GREEN_20261127T030000_fibers.fits")
    _product(tmp_path / "LRA_GREEN_20261127T040000_fibers.fits", frame="20261127T040000", field="F2", mjd=61371.167,
             chi2=1.5, masked=100)
    db = tmp_path / "spectra.sqlite"
    assert build(tmp_path, db) == 2 and build(tmp_path, db) == 0  # a product that did not change is not read again
    a = Archive(db)
    try:
        rows = a.query(ra=10.0, dec=-5.0, radius=5.0)  # the second star is 36 arcsec away
        assert [(r["name"], r["field"]) for r in rows] == [("s1", "F1"), ("s1", "F2")]
        assert rows[0]["setup"] == "LRA_GREEN" and rows[0]["night"] == "20261126" and rows[0]["flags"] == 0
        assert rows[0]["snr"] == pytest.approx(100.0, rel=0.02)
        partial = a.query(flags_any=FLAGS["PARTIAL_DATA"])
        assert [(r["name"], r["field"], r["valid"]) for r in partial] == [("s2", "F2", 0.8)]
        outside = FLAGS["SKY_QC_OUTSIDE"]  # a flag of the exposure: all its fibers have it
        assert len(a.query(flags_any=outside, type=None)) == 4 and len(a.query(flags_none=outside)) == 2
        assert len(a.query(name="s%", frame="20261127T040000", type="OBJECT", min_snr=50)) == 2
        one = a.spectrum(partial[0])
        assert one.flux.shape == (1, 500) and np.isnan(one.flux[0, :100]).all() and one.orders[0] == 2
        wave, flux, err = EchelleSpectrum.read(partial[0]["path"]).order(2)  # by slit position: valid pixels
        assert len(wave) == len(flux) == len(err) == 400 and np.isfinite(flux).all() and wave[0] > 5020
        with pytest.raises(ValueError):
            a.query(flags_any=-1)
    finally:
        a.close()
    first.unlink()
    assert build(tmp_path, db) == 0
    a = Archive(db)
    try:
        assert {r["field"] for r in a.query()} == {"F2"}  # the rows of a product that is gone are removed
    finally:
        a.close()


def test_qc_pages_mark_the_values_outside_the_targets(tmp_path):
    from specforge.ops.qcpages import night_pages

    _product(tmp_path / "LRA_GREEN_20261127T030000_fibers.fits")
    _product(tmp_path / "LRA_GREEN_20261127T040000_fibers.fits", frame="20261127T040000", chi2=1.5)
    _product(tmp_path / "LRA_GREEN_F1_stack_fibers.fits")  # a stack has no page
    out = tmp_path / "qc"
    assert night_pages(tmp_path, out) == 2
    index = (out / "index.html").read_text()
    assert index.count("class='bad'") == 1 and "LRA_GREEN_20261127T040000_fibers.html" in index
    page = (out / "LRA_GREEN_20261127T030000_fibers.html").read_text()
    assert "SKY_CHI2_CV" in page and "class='bad'" not in page and "OBJECT: 2, SKY: 1, UNUSED: 1" in page
    assert (out / "LRA_GREEN_20261127T030000_fibers.png").stat().st_size > 10000


def test_compare_finds_a_velocity_shift_and_a_flux_scale():
    from specforge.ops.compare import C_KMS, compare_fiber, disagreements

    rng = np.random.default_rng(5)
    w = np.linspace(6000, 6200, 4000)
    lines = rng.uniform(6005, 6195, 60)

    def spectrum(shift_kms, scale):
        x = w / (1 + shift_kms / C_KMS)
        f = 1 - sum(0.5 * np.exp(-0.5 * ((x - c) / 0.12) ** 2) for c in lines)
        return scale * 5000 * f

    a = dict(frame="e", fiber=1, type="OBJECT", wave=w, flux=spectrum(0, 1) + rng.normal(0, 5, w.size),
             err=np.full(w.size, 5.0), sky=None)
    b = dict(a, flux=spectrum(1.0, 1.3) + rng.normal(0, 6.5, w.size), err=np.full(w.size, 6.5))
    r = compare_fiber(a, b)
    assert abs(r["velocity_kms"] - 1.0) < 0.05 and abs(r["scale"] - 1.3) < 0.01
    assert set(disagreements(r)) == {"velocity", "flux scale"}
    assert disagreements(compare_fiber(a, dict(a))) == []


# test_comparison_coverage: Comparison must expose unavailable data and retain masked gaps and arm identity.

def spectrum(start=6000., arm=None):
    wave = np.linspace(start, start + 200, 2000)
    return dict(frame="exposure", fiber=7, type="OBJECT", ra=12., dec=-3.,
                arm=arm, wave=wave, flux=np.full(wave.size, 100.), err=np.ones(wave.size),
                sky=np.zeros(wave.size), unit="electron")


def test_all_masked_reference_is_reported_without_crashing():
    a, b = spectrum(), spectrum()
    b["wave"] = b["wave"] + .01
    b["flux"][:] = np.nan
    result = compare_fiber(a, b)
    assert result["n"] == 0
    assert result["status"] == "insufficient_overlap"
    assert result["valid_disagree"] == 1.


def test_different_grid_does_not_interpolate_across_masked_band():
    a, b = spectrum(), spectrum()
    b["wave"] = b["wave"] + .01
    b["flux"][600:1000] = np.nan
    result = compare_fiber(a, b)
    assert result["n"] < 1610
    assert .19 < result["valid_disagree"] < .21


def test_match_chooses_the_same_arm_of_the_same_exposure_and_fiber():
    blue, red = spectrum(4000., "blue"), spectrum(6000., "red")
    target = spectrum(6000., "red")
    pairs = match([blue, red], [target])
    assert len(pairs) == 1 and pairs[0][0] is red


def test_match_uses_wavelength_overlap_when_reference_has_no_arm_name():
    blue, red = spectrum(4000., "blue"), spectrum(6000., "red")
    pairs = match([blue, red], [spectrum(6000.)])
    assert len(pairs) == 1 and pairs[0][0] is red


def test_ambiguous_duplicate_reference_is_not_silently_selected():
    a = spectrum()
    with pytest.raises(ValueError, match='Ambiguous'):
        match([a, dict(a)], [spectrum()])


def test_close_pair_without_fiber_numbers_is_skipped_not_fatal():
    a, close = dict(spectrum(), fiber=None), dict(spectrum(), fiber=None, ra=12. + .5 / 3600)
    ambiguous = []
    assert match([a, close], [dict(spectrum(), fiber=None)], ambiguous) == [] and len(ambiguous) == 1


def test_position_match_crosses_ra_zero():
    a = dict(spectrum(), fiber=None, ra=359.9999)
    b = dict(spectrum(), fiber=None, ra=.0001)
    assert len(match([a], [b])) == 1


def test_match_of_an_exposure_does_not_test_every_pair_of_spectra(monkeypatch):
    """An exposure has 2500 spectra: the match takes the candidates of a fiber number, or those near a position."""
    from specforge.ops import compare as module

    arms = (("blue", 4000.), ("green", 6000.), ("red", 8000.))
    a = [dict(spectrum(center, arm), fiber=k, ra=12.0 + k / 600.0) for arm, center in arms for k in range(150)]
    b = [dict(s) for s in a[::-1]]
    calls = []
    real = module._span
    monkeypatch.setattr(module, "_span", lambda s: calls.append(1) or real(s))
    used = []
    pairs = match(a, b, used=used)
    assert len(pairs) == 450 and all(x["fiber"] == y["fiber"] and x["arm"] == y["arm"] for x, y in pairs)
    assert len(calls) == 900 and len({id(x) for x in used}) == 450  # one interval per spectrum, not per pair
    # Without fiber numbers on one side the position decides, with the same pairs.
    by_position = match(a, [dict(s, fiber=None) for s in b])
    assert [(x["fiber"], x["arm"]) for x, _ in by_position] == [(x["fiber"], x["arm"]) for x, _ in pairs]
    # A spectrum without a position has no match by position, and an exposure that is not there has none.
    assert match(a, [dict(b[0], fiber=None, ra=None)]) == [] and match(a, [dict(b[0], frame="other")]) == []


def test_report_accounts_for_unmatched_and_untested_spectra(tmp_path):
    a = spectrum()
    empty = dict(a, flux=np.full(2000, np.nan))
    absent = dict(a, frame="missing")
    summary, rows = compare(None, None, reader_a=lambda _: [a], reader_b=lambda _: [empty, absent],
                            out_json=tmp_path / "report.json")
    assert summary["spectra_b"] == 2 and summary["matched"] == 1
    assert summary["unmatched_b"] == 1 and summary["untested"] == 1
    assert rows[0]["status"] == "insufficient_overlap"
    assert "insufficient overlap" in rows[0]["disagreements"]


# test_l1: Native-grid Phase 3 export and unit-aware independent-table reading.


def test_compare_identical_native_samples_preserves_shared_masked_gaps():
    from specforge.ops.compare import compare_fiber

    w = np.linspace(6400., 6500., 2001)
    flux = 1000*(1-.5*np.exp(-.5*((w-6450)/.2)**2))
    error = np.full_like(w, 3.)
    flux[100:140], error[100:140] = np.nan, np.nan
    a = dict(wave=w, flux=flux, err=error, sky=np.full_like(w, 20.), frame='RAW1', fiber=1, type='OBJECT')
    result = compare_fiber(a, dict(a))
    assert result['valid_disagree'] == result['velocity_kms'] == result['ratio_rms'] == result['sky_diff_sigma'] == 0
    assert result['scale'] == result['snr_ratio'] == 1


def test_compare_refuses_to_sum_calibrated_densities_as_counts():
    from specforge.ops.compare import match

    part = dict(frame='a', fiber=1, density=True, wave=np.linspace(6000., 6100., 100))
    with pytest.raises(ValueError, match='calibrated flux densities'):
        match([part, dict(part, frame='b')], [dict(part, frames=['a', 'b'])])


def test_missing_optional_extra_gives_the_install_command(monkeypatch):
    import importlib.util

    from specforge import cli

    real = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda name, *a: None if name == "pyvo" else real(name, *a))
    with pytest.raises(SystemExit, match=r'pip install "specforge\[ops\]"'):
        cli._require_extras("ingest")
    cli._require_extras("reduce-fiber")  # no optional library
