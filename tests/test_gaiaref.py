"""The Gaia queries of specforge.ops.gaiaref: retries, the ESA fallbacks and cut results (no network)."""
import urllib.error
import urllib.parse

import numpy as np
import pytest

from specforge.ops import gaiaref

CSV = b"source_id,ra\n1,10.0\n2,11.0\n"

# Gaia DR4 sources (source_id, ra, dec): the level-12 HEALPix index of a position is source_id >> 35.
SOURCES = [
    (4902756334330438272, 14.526633200968107, -61.45688105471104),  # southern polar cap
    (5769586493940097408, 200.01634654321344, -85.00966839456544),
    (3121929749424712192, 93.10519387911836, -0.02426020430784205),  # equatorial belt
    (2765238419206443136, 0.009871918479902, 10.004549042828772),  # next to RA = 0
    (1050006941369685888, 149.9436465522192, 59.996378253371496),  # northern polar cap
]


@pytest.fixture(autouse=True)
def fresh_run(monkeypatch):
    monkeypatch.setattr(gaiaref, "_DOWN", set())
    monkeypatch.setattr(gaiaref.time, "sleep", lambda s: None)


class Answer:
    def __init__(self, body):
        self.body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.body


def services(calls, heidelberg=None, esa=CSV):
    """An urlopen for the Heidelberg service (failing when ``heidelberg`` is None) and the ESA archive."""

    def urlopen(request, timeout=None):
        fields = urllib.parse.parse_qs(request.data.decode())
        calls.append((request.full_url, fields["MAXREC"][0]))
        if request.full_url == gaiaref.TAP:
            if heidelberg is None:
                raise urllib.error.HTTPError(request.full_url, 500, "Internal Server Error", {}, None)
            return Answer(heidelberg)
        if request.full_url == gaiaref.ESA_TAP:
            return Answer(esa)
        raise urllib.error.URLError("down")

    return urlopen


def test_healpix_index_is_the_one_of_gaia_source_ids():
    sid, ra, dec = (np.array(c) for c in zip(*SOURCES))
    assert list(gaiaref.hp12(ra.astype(float), dec.astype(float))) == [int(s) >> 35 for s in sid]


def test_cone_grid_stays_inside_the_cone():
    ra, dec = gaiaref._cone_grid(359.5, -30.0, 1.35, 0.05)
    d0, r0 = np.radians(-30.0), np.radians(359.5)
    cos_sep = np.sin(d0) * np.sin(np.radians(dec)) + np.cos(d0) * np.cos(np.radians(dec)) * np.cos(np.radians(ra) - r0)
    assert np.degrees(np.arccos(np.clip(cos_sep, -1, 1))).max() <= 1.35 + 1e-9
    assert ((ra >= 0) & (ra < 360)).all() and len(ra) > 2000


def test_a_failing_service_sends_this_query_and_the_next_ones_to_the_fallback(monkeypatch):
    calls = []
    monkeypatch.setattr(gaiaref.urllib.request, "urlopen", services(calls))
    assert gaiaref.tap_sync("SELECT 1", fallback=gaiaref.ESA_TAP) == CSV
    assert [u for u, _ in calls] == [gaiaref.TAP] * 4 + [gaiaref.ESA_TAP]
    assert calls[-1][1] == str(gaiaref.ESA_ROWS)
    calls.clear()
    assert gaiaref.tap_sync("SELECT 2", fallback=gaiaref.ESA_TAP) == CSV
    assert [u for u, _ in calls] == [gaiaref.ESA_TAP]


def test_a_working_service_is_the_only_one_asked(monkeypatch):
    calls = []
    monkeypatch.setattr(gaiaref.urllib.request, "urlopen", services(calls, heidelberg=CSV))
    assert gaiaref.tap_sync("SELECT 1", fallback=gaiaref.ESA_TAP) == CSV
    assert [u for u, _ in calls] == [gaiaref.TAP]


def test_without_fallback_the_last_error_is_raised(monkeypatch):
    monkeypatch.setattr(gaiaref.urllib.request, "urlopen", services([]))
    with pytest.raises(urllib.error.HTTPError):
        gaiaref.tap_sync("SELECT 1")


def test_a_result_that_can_be_cut_raises(monkeypatch):
    monkeypatch.setattr(gaiaref, "ESA_ROWS", 2)
    monkeypatch.setattr(gaiaref.urllib.request, "urlopen", services([]))
    with pytest.raises(RuntimeError, match="can be cut"):
        gaiaref.tap_sync("SELECT 1", fallback=gaiaref.ESA_TAP)


def test_dr4_fields_come_from_the_bulk_files_once_heidelberg_fails(tmp_path, monkeypatch):
    asked, cones = [], []

    def tap_sync(query, tap=gaiaref.TAP, **kw):
        asked.append(query)
        raise urllib.error.HTTPError(tap, 500, "Internal Server Error", {}, None)

    def cdn_cone(ra, dec):
        cones.append((ra, dec))
        return f"source_id,ra\n{len(cones)},{ra}\n"

    monkeypatch.setattr(gaiaref, "tap_sync", tap_sync)
    monkeypatch.setattr(gaiaref, "cdn_cone", cdn_cone)
    rows = gaiaref.gaia_sources({(10.0, -30.0): 2026.9, (12.0, -31.0): 2026.9}, tmp_path / "s.csv", release="dr4")
    assert len(asked) == 1 and cones == [(10.0, -30.0), (12.0, -31.0)]
    assert [r["source_id"] for r in rows] == ["1", "2"]
