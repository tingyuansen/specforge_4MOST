"""Unit tests of the unattended cycle (no archive, no reduction: both are replaced)."""

import json
from datetime import datetime, timezone

import pytest

from specforge.ops import ingest as ing
from specforge.ops import nightly


def _ledger(root, frames):
    """A ledger with ``(dp_id, start time, state)`` frames of the instrument."""
    (root / "raw").mkdir(parents=True, exist_ok=True)
    led = ing.Ledger(root / "ledger.sqlite")
    led.add([dict(dp_id=d, exp_start=t, release_date="2000-01-01", last_mod_date="x") for d, t, _ in frames],
            nightly.INSTRUMENT)
    for d, _, state in frames:
        led.set(d, state=state)
    led.close()


def test_night_is_closed_after_the_day_calibrations():
    assert not nightly.closed("20261126", datetime(2026, 11, 27, 23, 0, tzinfo=timezone.utc))
    assert nightly.closed("20261126", datetime(2026, 11, 28, 0, 0, tzinfo=timezone.utc))


def test_cycle_reduces_only_closed_and_complete_nights(tmp_path, monkeypatch):
    """An open night and a night with a frame that is not verified wait; a reduced night is not reduced again."""
    _ledger(tmp_path, [("A1", "2026-11-26T23:00:00", "verified"), ("A2", "2026-11-27T09:00:00", "verified"),
                       ("B1", "2026-11-27T23:00:00", "verified"), ("B2", "2026-11-28T09:00:00", "failed"),
                       ("C1", "2026-11-28T23:00:00", "verified")])
    calls = []

    def fake_reduce(root, night, nproc, run, cores=None, download=True):
        calls.append(night)
        return dict(night=night, status="complete", arms={"LRA_GREEN": dict(products=2, error=None)}, products=2)

    monkeypatch.setattr(nightly, "reduce_night", fake_reduce)
    now = datetime(2026, 11, 29, 20, 0, tzinfo=timezone.utc)
    r = nightly.cycle(tmp_path, download=False, now=now)
    assert calls == ["20261126"]
    assert {n: e["status"] for n, e in r["nights"].items()} == {"20261126": "complete", "20261127": "incomplete",
                                                                "20261128": "open"}
    assert r["nights"]["20261127"]["not_verified"] == ["B2"] and r["status"] == "attention"
    assert json.loads((tmp_path / "state.json").read_text())["nights"]["20261126"]["products"] == 2
    assert json.loads((tmp_path / "last_cycle.json").read_text())["status"] == "attention"
    assert not (tmp_path / ".nightly.lock").exists()
    # The next cycle does not reduce the night again, unless it is asked to.
    r = nightly.cycle(tmp_path, download=False, now=datetime(2026, 11, 29, 21, 0, tzinfo=timezone.utc))
    assert calls == ["20261126"] and r["nights"]["20261126"]["status"] == "done_before"
    nightly.cycle(tmp_path, since="2026-11-26", until="2026-11-26", download=False, reprocess=True,
                  now=datetime(2026, 11, 29, 22, 0, tzinfo=timezone.utc))
    assert calls == ["20261126", "20261126"]


def test_cycle_keeps_going_after_a_failed_night_and_refuses_a_second_cycle(tmp_path, monkeypatch):
    _ledger(tmp_path, [("A1", "2026-11-25T23:00:00", "verified"), ("B1", "2026-11-26T23:00:00", "verified")])

    def fake_reduce(root, night, nproc, run, cores=None, download=True):
        if night == "20261125":
            raise ValueError("broken night")
        return dict(night=night, status="complete", arms={}, products=1)

    monkeypatch.setattr(nightly, "reduce_night", fake_reduce)
    now = datetime(2026, 11, 29, 20, 0, tzinfo=timezone.utc)
    r = nightly.cycle(tmp_path, download=False, now=now)
    assert r["nights"]["20261125"]["status"] == "failed" and "broken night" in r["nights"]["20261125"]["error"]
    assert r["nights"]["20261126"]["status"] == "complete"
    assert "20261125" not in json.loads((tmp_path / "state.json").read_text())["nights"]  # it is tried again
    (tmp_path / ".nightly.lock").write_text("other")
    with pytest.raises(RuntimeError, match="another cycle"):
        nightly.cycle(tmp_path, download=False, now=now)


def test_arms_are_reduced_after_the_arms_whose_products_they_read():
    """Red first (its throughput is the flux scale), then green, then blue (sky throughputs of green and red)."""
    arms = ["HR_BLUE", "HR_GREEN", "HR_RED", "LRA_BLUE", "LRA_GREEN", "LRA_RED"]
    first, second, third = nightly.arm_phases(arms)
    assert first == ["HR_RED", "LRA_RED"] and second == ["HR_GREEN", "LRA_GREEN"] and third == ["HR_BLUE", "LRA_BLUE"]
    assert nightly.arm_phases(["LRB_GREEN"]) == [["LRB_GREEN"]]
    assert nightly.arm_phases(["LRB_BLUE"]) == [["LRB_BLUE"]]
    assert nightly.arm_phases(["LRB_BLUE", "LRB_GREEN"]) == [["LRB_GREEN"], ["LRB_BLUE"]]


def test_process_plan_shares_the_cores_between_the_arms_that_run_together():
    groups = [["a", "b", "c", "d", "e", "f"], ["g", "h", "i"]]
    assert nightly.process_plan(groups, nproc=1) == [(1, None), (1, None)]  # the environment decides
    assert nightly.process_plan(groups, nproc=4) == [(4, None), (3, None)]
    assert nightly.process_plan(groups, nproc=6, cores=36) == [(6, 6), (3, 12)]  # a small group gets more per arm
    assert nightly.process_plan(groups, nproc=6, cores=4) == [(6, 1), (3, 1)]


def test_reduce_arm_sets_the_extraction_processes_only_for_its_own_call(monkeypatch):
    from specforge.fiber import pipeline

    seen = []
    monkeypatch.setattr(pipeline, "reduce_night_fiber",
                        lambda *a, **k: seen.append(nightly.os.environ.get(pipeline.EXTRACT_WORKERS)) or ["p"])
    monkeypatch.setenv(pipeline.EXTRACT_WORKERS, "2")
    assert nightly._reduce_arm("raw", "out", "LRA_GREEN", workers=5) == ("LRA_GREEN", 1, None)
    assert nightly._reduce_arm("raw", "out", "LRA_GREEN") == ("LRA_GREEN", 1, None)
    assert seen == ["5", "2"]
    assert nightly.os.environ[pipeline.EXTRACT_WORKERS] == "2"
    monkeypatch.delenv(pipeline.EXTRACT_WORKERS)
    nightly._reduce_arm("raw", "out", "LRA_GREEN", workers=3)
    assert seen[-1] == "3" and pipeline.EXTRACT_WORKERS not in nightly.os.environ


def test_flux_step_gives_the_reason_when_it_cannot_run_and_does_not_stop_the_night(tmp_path, monkeypatch):
    from specforge.ops import fluxcal

    reduced, out = tmp_path / "work" / "reduced", tmp_path / "work" / "sensitivity"
    monkeypatch.setattr(nightly, "find_spec", lambda name: None)
    r = nightly.flux_step(tmp_path, "20261126", reduced, out)
    assert r["status"] == "skipped" and "GaiaXPy" in r["reason"]
    monkeypatch.setattr(nightly, "find_spec", lambda name: object())
    r = nightly.flux_step(tmp_path, "20261126", reduced, out, download=False)
    assert r["status"] == "skipped" and "no Gaia reference" in r["reason"]
    gaia = tmp_path / "gaia" / "20261126"
    gaia.mkdir(parents=True)
    (gaia / "targets_gaia.csv").write_text("name\n")
    calls = []

    def fake_run(directories, gaia_dir, out_dir):
        calls.append((directories, gaia_dir))
        out_dir.mkdir(parents=True)
        for frame in ("a", "b"):
            (out_dir / f"sensitivity_LRA_{frame}.npz").write_text("x")
        return dict(LRA=dict(all=dict(rms=dict(median=0.03))), HR=dict(all=dict(rms=dict(n=0))))

    monkeypatch.setattr(fluxcal, "run", fake_run)
    r = nightly.flux_step(tmp_path, "20261126", reduced, out, download=False)
    assert r == dict(status="complete", files=2, rms_median=dict(LRA=0.03, HR=None)) and calls == [([reduced], gaia)]

    def broken(directories, gaia_dir, out_dir):
        raise ValueError("no calibrators")

    monkeypatch.setattr(fluxcal, "run", broken)
    r = nightly.flux_step(tmp_path, "20261126", reduced, out, download=False)
    assert r["status"] == "failed" and "no calibrators" in r["error"]


def test_flux_step_forwards_gaia_release_when_downloading(tmp_path, monkeypatch):
    from specforge.ops import fluxcal, gaiaref

    reduced, out = tmp_path / "work" / "reduced", tmp_path / "work" / "sensitivity"
    monkeypatch.setattr(nightly, "find_spec", lambda name: object())
    seen = []

    def fake_build(dirs, gaia_dir, xp=False, release="dr3"):
        seen.append((xp, release))
        gaia_dir.mkdir(parents=True, exist_ok=True)
        (gaia_dir / "targets_gaia.csv").write_text("name\n")

    def fake_run(dirs, gaia_dir, out_dir):
        out_dir.mkdir(parents=True, exist_ok=True)
        return dict(LRA=dict(all=dict(rms=dict(median=0.025))))

    monkeypatch.setattr(gaiaref, "build", fake_build)
    monkeypatch.setattr(fluxcal, "run", fake_run)
    r = nightly.flux_step(tmp_path, "20261126", reduced, out, download=True, gaia_release="dr4")
    assert r["status"] == "complete" and seen == [(True, "dr4")]


def test_cycle_without_ingest_keeps_the_gaia_download(tmp_path, monkeypatch):
    """``ingest=False`` skips only the ESO ingest; the reduction still gets ``download=True`` for Gaia."""
    _ledger(tmp_path, [("A1", "2026-11-26T23:00:00", "verified")])
    seen = []

    def no_ingest(*args, **kwargs):
        raise AssertionError("the ingest must not run")

    def fake_reduce(root, night, nproc, run, cores=None, download=True):
        seen.append(download)
        return dict(night=night, status="complete", arms={}, products=1)

    monkeypatch.setattr(ing, "ingest", no_ingest)
    monkeypatch.setattr(nightly, "reduce_night", fake_reduce)
    now = datetime(2026, 11, 29, 20, 0, tzinfo=timezone.utc)
    r = nightly.cycle(tmp_path, "2026-11-26", "2026-11-26", now=now, ingest=False)
    assert r["status"] == "complete" and "ingest" not in r and seen == [True]
    r = nightly.cycle(tmp_path, "2026-11-26", "2026-11-26", now=now, reprocess=True)  # the default still ingests
    assert r["status"] == "failed" and "must not run" in r["error"]
