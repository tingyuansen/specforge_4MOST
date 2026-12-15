"""Unattended cycle for 4MOST: ingest, reduction, flux calibration, L1 containers, QC pages and the spectra database.

``cycle(root)`` does one pass over a managed directory ``root``:

1. **Ingest.** New raw frames of the ESO archive go to ``root/raw/<night>/``
   and into the ledger ``root/ledger.sqlite`` (:mod:`specforge.ops.ingest`).
2. **Select nights.** A night is ready when it is closed and all its frames
   in the archive listing are verified on disk. A night is closed 36 hours
   after the noon (UT) of its evening date: the day calibrations follow the
   night in the morning, and the night ends at 17:00 UT
   (:func:`specforge.ops.ingest.night_of`), 7 hours before it is closed. A
   ready night is reduced once; ``reprocess`` reduces
   the nights of the given range again.
3. **Reduce** every arm of the night that has science frames
   (:func:`specforge.fiber.pipeline.reduce_night_fiber`), ``nproc`` arms at
   the same time, each in its own process. The blue arms come after the
   green and red arms: they use their sky throughputs (:func:`arm_phases`).
   With ``cores``, the arms that run together share that number of
   processes for the extraction of their exposures (:func:`process_plan`).
   The products of a night go to a
   new directory ``root/work/<night>.<run>``; it replaces
   ``root/reduced/<night>`` only when all steps of the night are complete.
4. **Flux calibration** (:func:`flux_step`): the Gaia DR3 sources and XP
   spectra of the targets of the night (``gaia/<night>/``) and the
   sensitivity functions of its exposures (``sensitivity/<night>/``).
5. **L1 containers** (``l1/``), **QC pages** (``qc/``) and the **database**
   ``root/spectra.sqlite`` of all reduced nights.

Each cycle writes ``root/runs/<time>.json`` and ``root/last_cycle.json``: the
ingest summary, and for each night its status, the arms without products
with their reason, the numbers of products and the wall time. ``root/state.json``
has the reduced nights. A lock file prevents two cycles at the same time. A
night that fails keeps its previous products and is tried again in the next
cycle.

The cycle does not start a schedule: call it from cron or a batch job.
"""

from __future__ import annotations

import json
import os
import shutil
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from importlib.util import find_spec
from pathlib import Path

from .. import __version__
from . import ingest as ing

INSTRUMENT = "QMOST"  # ESO archive name
CLOSE_HOURS = 36.0  # a night is closed this long after the noon (UT) of its evening date


def _now():
    return datetime.now(timezone.utc)


def _write(path, value):
    """Write JSON to ``path`` through a temporary file (a reader never sees a partial file)."""
    tmp = Path(path).with_name(Path(path).name + ".tmp")
    tmp.write_text(json.dumps(value, indent=1, default=str))
    os.replace(tmp, path)


@contextmanager
def _lock(root):
    path = Path(root) / ".nightly.lock"
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise RuntimeError(f"another cycle uses {root} (remove {path} if no cycle runs)") from None
    try:
        os.write(fd, f"{os.getpid()} {_now().isoformat()}\n".encode())
        os.close(fd)
        yield
    finally:
        path.unlink(missing_ok=True)


def closed(night, now=None):
    """True if the night ``YYYYMMDD`` is closed: its day calibrations can be in the archive."""
    start = datetime.strptime(night, "%Y%m%d").replace(tzinfo=timezone.utc) + timedelta(hours=12)
    return (now or _now()) >= start + timedelta(hours=CLOSE_HOURS)


def night_frames(ledger_path):
    """Return ``{night: [ledger rows]}`` of the instrument."""
    led = ing.Ledger(ledger_path)
    query = "select * from frames where instrument=? order by exp_start"
    rows = [dict(r) for r in led.db.execute(query, (INSTRUMENT,))]
    led.close()
    out = {}
    for r in rows:
        out.setdefault(r["night"], []).append(r)
    return out


def _reduce_arm(raw_dir, out_dir, arm, workers=None):
    """Reduce one arm of a night in this process; returns ``(arm, number of products, error text or None)``.

    ``workers`` is the number of processes for the extraction of its
    exposures (:func:`specforge.fiber.pipeline.extract_frames`); None keeps
    the environment of the process.
    """
    from ..fiber.pipeline import EXTRACT_WORKERS, reduce_night_fiber

    before = os.environ.get(EXTRACT_WORKERS)
    if workers is not None:
        os.environ[EXTRACT_WORKERS] = str(workers)
    try:
        products = reduce_night_fiber(raw_dir, out_dir, instrument="qmost", arms=[arm], verbose=False)
        return arm, len(products), None if products else "no products (see the log of the reduction)"
    except Exception as e:  # one arm must not stop the other arms of the night
        return arm, 0, f"{type(e).__name__}: {e}"
    finally:
        if workers is not None:
            if before is None:
                os.environ.pop(EXTRACT_WORKERS, None)
            else:
                os.environ[EXTRACT_WORKERS] = before


def process_plan(groups, nproc=1, cores=None):
    """Return ``[(arms at the same time, extraction processes of each arm)]`` for the groups of arms of a night.

    ``nproc`` arms run at the same time (fewer in a smaller group). With
    ``cores`` given, the arms that run together share that number of
    processes for the extraction of their exposures, so a small group gets
    more processes per arm. Without it, the second number is None: the
    environment decides (default 1).
    """
    plan = []
    for group in groups:
        at_once = max(1, min(int(nproc), len(group)))
        plan.append((at_once, None if cores is None else max(1, int(cores) // at_once)))
    return plan


def arm_phases(arms, instrument="qmost"):
    """Split the arms of a night into groups that are reduced one after the other.

    An arm that reads the products of other arms comes in a later group than
    these arms: an arm that uses the sky throughputs of partner arms
    (``FiberArm.sky_throughput_from``) or the flux scale of a reference arm
    (``FiberArm.flux_scale_from``). For 4MOST the groups are the red arms,
    the green arms and the blue arms. The arms of one group can run at the
    same time.
    """
    from ..instruments import get_instrument
    from ..instruments.base import reduction_rank

    known = get_instrument(instrument).arms
    ranks = {a: reduction_rank(known, a) for a in arms}
    return [[a for a in arms if ranks[a] == r] for r in sorted(set(ranks.values()))]


def _default_gaia_release():
    """Return ``'dr4'`` when GaiaXPy >= 3 is installed, otherwise ``'dr3'``."""
    from .gaiaxp import _is_v3

    return "dr4" if _is_v3() else "dr3"


def flux_step(root, night, reduced, out, download=True, gaia_release=None):
    """Make the sensitivity functions of the exposures of one night in ``out``; returns the entry of the report.

    The step needs the Gaia reference of the targets of the night in
    ``root/gaia/<night>`` (:mod:`specforge.ops.gaiaref`). It makes the
    reference from the public Gaia tables if ``download`` is true and the
    directory has none (defaulting to DR4 with GaiaXPy >= 3, else DR3). It
    needs GaiaXPy (the extra "fluxcal"). Without the reference or without
    GaiaXPy the step does nothing, and the entry gives the reason: the L1
    files of the night then have no sensitivity function. A failure of the
    step does not stop the night.
    """
    gaia = Path(root) / "gaia" / night
    if find_spec("gaiaxpy") is None:
        return dict(status="skipped", reason='GaiaXPy is not installed: pip install "specforge[fluxcal]"')
    try:
        if not (gaia / "targets_gaia.csv").exists():
            if not download:
                return dict(status="skipped", reason=f"no Gaia reference in {gaia}, and no download")
            from .gaiaref import build as gaia_reference

            rel = gaia_release or _default_gaia_release()
            gaia_reference([reduced], gaia, xp=True, release=rel)
        from .fluxcal import run

        summary = run([reduced], gaia, out)
    except Exception as e:
        return dict(status="failed", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
    return dict(status="complete", files=len(list(Path(out).glob("sensitivity_*.npz"))),
                rms_median={k: v["all"]["rms"].get("median") for k, v in summary.items()})


def reduce_night(root, night, nproc=1, run="run", cores=None, download=True, gaia_release=None):
    """Reduce one night into a new directory and publish it as ``reduced/<night>``; returns the report of the night.

    ``nproc`` arms run at the same time; ``cores`` is the number of
    processes that they share for the extraction (:func:`process_plan`).
    The products do not depend on the two numbers. ``download`` permits
    the download of the Gaia reference of the night (:func:`flux_step`).
    """
    from ..core.obslog import scan
    from ..instruments import SCIENCE
    from .archive import build
    from .l1 import export_night
    from .qcpages import night_pages

    root = Path(root)
    raw_dir = root / "raw" / night
    work = root / "work" / f"{night}.{run}"
    t0 = time.time()
    report = dict(night=night, status="failed", arms={}, version=__version__)
    frames = scan(raw_dir, "qmost")
    arms = sorted({f.arm for f in frames if f.kind == SCIENCE and f.arm != "unknown"})
    report["science_frames"] = sum(f.kind == SCIENCE for f in frames)
    if not arms:
        report.update(status="no_science", seconds=round(time.time() - t0, 1))
        return report
    (work / "reduced").mkdir(parents=True, exist_ok=True)
    results = []
    groups = arm_phases(arms)
    plan = process_plan(groups, nproc, cores)
    report["processes"] = [dict(arms=len(g), at_once=n, extraction=w) for g, (n, w) in zip(groups, plan)]
    for group, (at_once, workers) in zip(groups, plan):
        if at_once > 1:
            with ProcessPoolExecutor(at_once) as pool:
                results += list(pool.map(_reduce_arm, [str(raw_dir)] * len(group),
                                         [str(work / "reduced")] * len(group), group, [workers] * len(group)))
        else:
            results += [_reduce_arm(str(raw_dir), str(work / "reduced"), arm, workers) for arm in group]
    for arm, n, error in results:
        report["arms"][arm] = dict(products=n, error=error)
    report["products"] = sum(n for _, n, _ in results)
    if report["products"]:
        report["flux"] = flux_step(root, night, work / "reduced", work / "sensitivity", download,
                                   gaia_release=gaia_release)
        sensitivity = work / "sensitivity" if report["flux"].get("files") else None
        report["l1_files"] = len(export_night(work / "reduced", work / "l1", raw_dir, sensitivity))
        try:
            report["qc_pages"] = night_pages(work / "reduced", work / "qc")
        except ImportError as e:  # the QC pages need matplotlib (extra "ops")
            report["qc_pages"] = f"not written: {e}"
        for name in ("reduced", "sensitivity", "l1", "qc"):
            target = root / name / night
            if (work / name).exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                old = target.with_name(f"{night}.old")
                if target.exists():
                    target.rename(old)
                (work / name).rename(target)
                shutil.rmtree(old, ignore_errors=True)
            elif name == "sensitivity" and target.exists():  # it belonged to the products that are now replaced
                shutil.rmtree(target)
        report["database_products"] = build(sorted(str(p) for p in (root / "reduced").iterdir() if p.is_dir()),
                                            root / "spectra.sqlite")
        failed = [a for a, v in report["arms"].items() if v["error"]]
        report["status"] = "complete" if not failed else "partial"
    shutil.rmtree(work, ignore_errors=True)
    report["seconds"] = round(time.time() - t0, 1)
    return report


def cycle(root, since=None, until=None, nproc=1, connections=None, download=True, reprocess=False, where=None,
          min_free_gib=20.0, now=None, cores=None, gaia_release=None, ingest=True):
    """Run one cycle on ``root`` (module docstring); returns the report.

    ``since`` and ``until`` are evening dates (``YYYY-MM-DD``) that limit the
    nights of this cycle; the first cycle needs ``since``. ``download=False``
    uses the frames and the ledger that are in ``root``. ``ingest=False`` skips
    only the ESO ingest and keeps the download of the Gaia reference: for a
    schedule in which another job ingests. The ingest of a cycle takes every
    frame that the ledger has not verified, of all nights, not only of
    ``since`` to ``until``. ``reprocess`` reduces
    the selected nights again. ``where`` is an extra archive condition for the
    ingest. ``now`` replaces the current time (tests). ``nproc`` and
    ``cores`` are the processes of the reduction (:func:`reduce_night`).
    """
    root = Path(root)
    for name in ("raw", "runs", "reduced"):
        (root / name).mkdir(parents=True, exist_ok=True)
    stamp = (now or _now()).strftime("%Y%m%dT%H%M%S")
    report = dict(started=str(now or _now()), version=__version__, since=since, until=until, nights={},
                  status="running")
    with _lock(root):
        state_path = root / "state.json"
        state = json.loads(state_path.read_text()) if state_path.exists() else dict(nights={})
        try:
            if download and ingest:
                start = None if since is None else f"{since}T12:00:00"
                end = None if until is None else (datetime.fromisoformat(until)
                                                  + timedelta(days=2)).strftime("%Y-%m-%dT00:00:00")
                report["ingest"] = ing.ingest(INSTRUMENT, root / "raw", root / "ledger.sqlite", start, end, where,
                                              min_free_gib=min_free_gib, connections=connections)
            nights = night_frames(root / "ledger.sqlite")
            first = None if since is None else since.replace("-", "")
            last = None if until is None else until.replace("-", "")
            for night in sorted(nights):
                if (first and night < first) or (last and night > last):
                    continue
                rows = nights[night]
                waiting = [r["dp_id"] for r in rows if r["state"] != "verified"]
                entry = dict(frames=len(rows))
                if not closed(night, now):
                    entry.update(status="open")
                elif waiting:
                    entry.update(status="incomplete", not_verified=waiting[:20], n_not_verified=len(waiting))
                elif not reprocess and state["nights"].get(night, {}).get("status") in ("complete", "no_science"):
                    entry.update(status="done_before")
                else:
                    try:
                        extra = dict(gaia_release=gaia_release) if gaia_release is not None else {}
                        entry.update(reduce_night(root, night, nproc, stamp, cores, download, **extra))
                    except Exception as e:  # the other nights continue
                        entry.update(status="failed", error=f"{type(e).__name__}: {e}",
                                     traceback=traceback.format_exc())
                    if entry["status"] in ("complete", "partial", "no_science"):
                        state["nights"][night] = dict(entry, run=stamp)
                        _write(state_path, state)
                report["nights"][night] = entry
            bad = [n for n, e in report["nights"].items() if e["status"] in ("failed", "partial", "incomplete")]
            report["status"] = "complete" if not bad else "attention"
        except Exception as e:
            report.update(status="failed", error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        finally:
            report["finished"] = str(_now())
            _write(root / "runs" / f"{stamp}.json", report)
            _write(root / "last_cycle.json", report)
    return report
