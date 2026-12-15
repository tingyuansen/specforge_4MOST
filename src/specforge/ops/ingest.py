"""Incremental download of raw frames from the ESO archive, with a ledger.

``ingest`` queries the ESO table of raw frames (TAP service ``tap_obs``, table
``dbo.raw``) for one instrument and a time range. It adds new frames to the
ledger (an SQLite file), downloads the public frames that are not yet
verified, checks each file, and stores it by night:
``RAW_DIR/<night>/<dp_id>.fits``. The night is the evening date: the date of
the start of the exposure minus ``NIGHT_START_UT`` hours (17, UT), so a night
runs from solar noon to solar noon at Paranal (16:42 UT). The day calibrations
of a morning then belong to the night before them, also when they end after
12:00 UT (:func:`night_of`). ``refile`` moves the frames that an earlier
convention stored under another night. A file is verified when it has
whole FITS blocks and the ``DATASUM`` (and ``CHECKSUM``, if present) of every
HDU agrees with the data. ``dbo.raw`` has no file checksum. The portal sends
some instruments compressed (``.Z``, expanded here) and others as
tile-compressed FITS (``.fits.fz``, for example 4MOST), stored as received.

A download uses several connections, each for one byte range of the file.
A range that ends early continues from its last byte, and a failed request
is tried again (:func:`download`). On a slow link one connection to the
portal can give 10 to 30 kB/s, and connections can end early; the ranges add
up. The ESO data access policy asks for at most five concurrent downloads.
All downloads of one process together therefore use at most
``MAX_CONNECTIONS`` connections, for any number of files and ranges.

States in the ledger:

* ``listed``: in the archive listing, not yet downloaded;
* ``proprietary``: the release date is in the future; the frame becomes
  ``listed`` after the release date;
* ``verified``: downloaded and checked;
* ``failed``: the download or the check failed; the next run tries again,
  at most ``max_tries`` times.

If the archive changes the record of a verified frame (``last_mod_date``),
the frame is ``listed`` again and downloaded again. ``reconcile`` compares the
ledger with the archive listing of a time range and returns the frames that
are not verified, with their state.
"""

from __future__ import annotations

import http.client
import os
import shutil
import math
import sqlite3
import subprocess
import threading
import time
import urllib.error
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
from pathlib import Path

TAP = "http://archive.eso.org/tap_obs"
PORTAL = "https://dataportal.eso.org/dataportal_new/file/"
COLUMNS = ("dp_id", "dp_cat", "dp_type", "ins_mode", "filter_path", "object", "exposure", "exp_start",
           "access_estsize", "release_date", "last_mod_date")
SCHEMA = """create table if not exists frames (
    dp_id text primary key, instrument text, dp_cat text, dp_type text, ins_mode text, setup text, object text,
    exposure real, exp_start text, night text, est_size_kb integer, release_date text, last_mod_date text,
    state text, path text, size_bytes integer, tries integer default 0, error text, listed_at text,
    updated_at text, needs_download integer default 0)"""


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S")


NIGHT_START_UT = 17  # hour (UT) at which a night starts: the whole hour nearest to solar noon at Paranal (16:42 UT)


def night_of(exp_start):
    """Return the night of a frame (``YYYYMMDD``): the date of its start time (UT, ISO 8601) minus 17 hours.

    A night runs from 17:00 UT of its evening date to 17:00 UT of the next
    day (``NIGHT_START_UT``). With a start at 12:00 UT, day calibrations
    that end late in the morning (after 12:00 UT; night 2026-12-05) went
    to the next night, and their own night had no arc and no lamp flat.
    """
    t = datetime.fromisoformat(str(exp_start).rstrip("Z")[:19])
    return (t - timedelta(hours=NIGHT_START_UT)).strftime("%Y%m%d")


MAXREC = 1_000_000


def query_archive(instrument, start, end, where=None, tries=4):
    """Return the ``dbo.raw`` rows of one instrument with ``start <= exp_start < end`` (ISO 8601, UT) as dicts.

    ``where`` is an optional extra SQL condition, for example
    ``"dp_cat='SCIENCE'"``. A network error is tried again ``tries`` times.
    """
    import pyvo

    q = (f"select {', '.join(COLUMNS)} from dbo.raw where instrument='{instrument}' and exp_start >= '{start}' "
         f"and exp_start < '{end}'" + (f" and {where}" if where else "") + " order by exp_start")
    for k in range(tries):
        try:
            table = pyvo.dal.TAPService(TAP).search(q, maxrec=MAXREC).to_table()
            break
        except Exception:  # network errors of the TAP service: try again
            if k == tries - 1:
                raise
            time.sleep(10 * (k + 1))
    if len(table) >= MAXREC:  # the service cuts a longer listing silently
        raise OverflowError(f"The archive listing reached {MAXREC} rows; use a shorter time range")
    return [{c: (None if getattr(row[c], "mask", False) else row[c].item() if hasattr(row[c], "item")
                 else row[c]) for c in COLUMNS} for row in table]


class Ledger:
    """The frames of the archive and their state, in an SQLite file."""

    def __init__(self, path):
        self.db = sqlite3.connect(str(path))
        self.db.row_factory = sqlite3.Row
        self.db.execute(SCHEMA)
        columns = {r[1] for r in self.db.execute("pragma table_info(frames)")}
        if "needs_download" not in columns:
            self.db.execute("alter table frames add column needs_download integer default 0")
        self.db.commit()

    def add(self, rows, instrument):
        """Add the archive rows; return the numbers of new and changed frames."""
        new = changed = 0
        now = _now()
        for r in rows:
            old = self.db.execute("select state, last_mod_date from frames where dp_id=?", (r["dp_id"],)).fetchone()
            released = (r.get("release_date") or "") <= now
            if old is None:
                setup = str(r.get("filter_path") or "").split(",")[0]
                self.db.execute(
                    "insert into frames (dp_id, instrument, dp_cat, dp_type, ins_mode, setup, object, exposure,"
                    " exp_start, night, est_size_kb, release_date, last_mod_date, state, tries, listed_at,"
                    " updated_at) values (?,?,?,?,?,?,?,?,?,?,?,?,?,?,0,?,?)",
                    (r["dp_id"], instrument, r.get("dp_cat"), r.get("dp_type"), r.get("ins_mode"), setup,
                     r.get("object"), r.get("exposure"), r.get("exp_start"), night_of(r["exp_start"]),
                     r.get("access_estsize"), r.get("release_date"), r.get("last_mod_date"),
                     "listed" if released else "proprietary", now, now))
                new += 1
            elif r.get("last_mod_date") and r["last_mod_date"] != old["last_mod_date"]:
                self.db.execute("update frames set state=?, tries=0, needs_download=1, "
                                "last_mod_date=?, release_date=?, updated_at=? "
                                "where dp_id=?",
                                ("listed" if released else "proprietary", r["last_mod_date"],
                                 r.get("release_date"), now, r["dp_id"]))
                changed += 1
        self.db.commit()
        return new, changed

    def todo(self, max_tries=3):
        """Return the frames to download: listed, failed (fewer than ``max_tries`` tries), or released since."""
        now = _now()
        self.db.execute("update frames set state='listed', updated_at=? where state='proprietary' and release_date<=?",
                        (now, now))
        self.db.commit()
        return [dict(r) for r in self.db.execute(
            "select * from frames where state='listed' or (state='failed' and tries<?) order by exp_start",
            (max_tries,))]

    def set(self, dp_id, **fields):
        """Update the ledger fields of one frame and its update time."""
        fields["updated_at"] = _now()
        keys = ", ".join(f"{k}=?" for k in fields)
        self.db.execute(f"update frames set {keys} where dp_id=?", (*fields.values(), dp_id))
        self.db.commit()

    def summary(self):
        """Return the number of frames in each state."""
        return {r[0]: r[1] for r in self.db.execute("select state, count(*) from frames group by state")}

    def last_start(self, instrument=None):
        """Return the latest start time in the ledger (ISO 8601), or None; ``instrument`` limits the frames."""
        if instrument is None:
            return self.db.execute("select max(exp_start) from frames").fetchone()[0]
        return self.db.execute("select max(exp_start) from frames where instrument=?", (instrument,)).fetchone()[0]

    def close(self):
        """Close the ledger."""
        self.db.close()


RANGE_BYTES = 1 << 20  # size of one byte range of a download
MAX_CONNECTIONS = 5  # ESO asks for at most five concurrent downloads (archive.eso.org/cms/eso-data-access-policy.html)
CONNECTIONS = MAX_CONNECTIONS  # connections of one download
_PORTAL_SLOTS = threading.BoundedSemaphore(MAX_CONNECTIONS)  # each request to the portal holds one slot
NETWORK_ERRORS = (OSError, http.client.HTTPException)  # connection, TLS and incomplete-read errors


def _download_ranges(url, tmp, size, connections, tries, timeout):
    """Write the ``size`` bytes of ``url`` to ``tmp`` from byte ranges fetched over ``connections`` connections.

    A range that ends early continues from its last byte. A range gives up
    after ``tries`` attempts without any new byte; the download then fails.
    """
    spans = [(lo, min(lo + RANGE_BYTES, size) - 1) for lo in range(0, size, RANGE_BYTES)]
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC)

    def fetch(span):
        lo, hi = span
        done, failures = 0, 0
        while done < hi - lo + 1:
            try:
                request = urllib.request.Request(url, headers={"Range": f"bytes={lo + done}-{hi}"})
                with _PORTAL_SLOTS, urllib.request.urlopen(request, timeout=timeout) as r:
                    if r.status != 206:
                        raise OSError(f"range {lo + done}-{hi}: status {r.status}")
                    while done < hi - lo + 1:
                        block = r.read(min(65536, hi - lo + 1 - done))
                        if not block:
                            raise OSError(f"range {lo}-{hi} ended after {done} bytes")
                        os.pwrite(fd, block, lo + done)
                        done += len(block)
                        failures = 0
            except NETWORK_ERRORS:
                failures += 1
                if failures >= tries:
                    raise
                time.sleep(min(60, 3 * failures))

    try:
        os.ftruncate(fd, size)
        with ThreadPoolExecutor(connections) as pool:
            list(pool.map(fetch, spans))
    finally:
        os.close(fd)


def download(dp_id, path, timeout=600, connections=None, tries=8):
    """Download one frame from the ESO data portal to ``path``.

    The first request asks for one byte. If the portal answers with this byte
    range, ``connections`` connections (default ``CONNECTIONS``) fetch the
    file in ranges of ``RANGE_BYTES``; a range that ends early continues, and
    a failed request is tried again up to ``tries`` times. If the portal
    answers with the whole file, that answer is the download. A file that the
    portal compressed (``.Z`` or gzip) is expanded; a tile-compressed FITS
    file stays as it is. Each request holds one of the ``MAX_CONNECTIONS``
    slots of the process while it is open.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    connections = CONNECTIONS if connections is None else connections
    url = PORTAL + dp_id
    request = urllib.request.Request(url, headers={"Range": "bytes=0-0"} if connections > 1 else {})
    with _PORTAL_SLOTS:  # the slot of the first request; the ranges take their own slots after it
        for attempt in range(tries):
            try:
                response = urllib.request.urlopen(request, timeout=timeout)
                break
            except urllib.error.HTTPError:  # the portal refused the frame: another attempt gives the same answer
                raise
            except NETWORK_ERRORS:  # no connection: try again
                if attempt == tries - 1:
                    raise
                time.sleep(min(60, 3 * (attempt + 1)))
        with response as r:
            content_range = r.headers.get("Content-Range", "") if r.status == 206 else ""
            size = int(content_range.rsplit("/", 1)[1]) if content_range.rsplit("/", 1)[-1].isdigit() else None
            if size is None:  # the whole file in this answer
                with open(tmp, "wb") as f:
                    shutil.copyfileobj(r, f, 1 << 20)
                    expected = r.headers.get("Content-Length")
                    received = f.tell()
                if expected is not None and received != int(expected):  # the connection closed early
                    tmp.unlink()
                    raise OSError(f"{dp_id}: received {received} of {expected} bytes")
    if size is not None:
        _download_ranges(url, tmp, size, connections, tries, timeout)
    with open(tmp, "rb") as f:
        magic = f.read(2)
    if magic in (b"\x1f\x9d", b"\x1f\x8b"):  # compress (.Z) or gzip
        z = tmp.with_name(path.name + ".Z")
        tmp.rename(z)
        subprocess.run(["gzip", "-d", "-f", str(z)], check=True)
        z.with_suffix("").rename(path)
    else:
        tmp.rename(path)
    return path


def verify(path):
    """Check one FITS file; return ``(ok, message)``.

    The file must have whole FITS blocks (2880 bytes), and the ``DATASUM`` and
    ``CHECKSUM`` keywords of every HDU, where present, must agree with the data.
    """
    from astropy.io import fits

    path = Path(path)
    size = path.stat().st_size if path.exists() else 0
    if size == 0 or size % 2880:
        return False, f"size {size} bytes is not a whole number of FITS blocks"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            with fits.open(path, checksum=True) as hdul:
                for hdu in hdul:
                    _ = hdu.data
        except Exception as e:  # not a readable FITS file
            return False, f"not readable: {e}"
    bad = [str(w.message) for w in caught if "verification failed" in str(w.message).lower()]
    return (False, "; ".join(bad)) if bad else (True, "")


def ingest(instrument, raw_dir, ledger_path, start=None, end=None, where=None, nproc=4, max_tries=3,
           lookback_days=3, dry_run=False, min_free_gib=None, connections=None):
    """Bring the ledger and ``raw_dir`` up to date with the archive; return a summary dict.

    ``nproc`` files are downloaded at the same time, each over ``connections``
    connections (:func:`download`; None: its default). Together they use at
    most ``MAX_CONNECTIONS`` connections to the portal.

    Without ``start`` the query starts ``lookback_days`` before the latest
    frame in the ledger (the archive can add frames late). Without ``end`` it
    ends now. With ``dry_run`` the function only updates the ledger.
    ``min_free_gib`` reserves free space beyond a conservative download
    estimate: four times archive size, or 64 MiB per file, whichever is larger.
    """
    raw_dir = Path(raw_dir)
    led = Ledger(ledger_path)
    if start is None:
        last = led.last_start(instrument)
        if last is None:
            raise ValueError("an empty ledger needs a start date")
        start = (datetime.fromisoformat(last.rstrip("Z")[:19]) - timedelta(days=lookback_days)).strftime("%Y-%m-%d")
    end = end or _now()
    rows = query_archive(instrument, start, end, where)
    new, changed = led.add(rows, instrument)
    todo = [] if dry_run else led.todo(max_tries)
    if min_free_gib is not None:
        if not math.isfinite(min_free_gib) or min_free_gib < 0:
            led.close()
            raise ValueError("min_free_gib must be nonnegative")
        raw_dir.mkdir(parents=True, exist_ok=True)
        needed = sum(max(64 * 2**20, 4 * int(r.get("est_size_kb") or 0) * 1024) for r in todo)
        if shutil.disk_usage(raw_dir).free < min_free_gib * 2**30 + needed:
            led.close()
            raise OSError(f"Insufficient free space for {len(todo)} downloads and {min_free_gib:g} GiB reserve")

    def one(r):
        path = raw_dir / r["night"] / f"{r['dp_id']}.fits"
        try:
            if r["needs_download"] or not path.exists():
                download(r["dp_id"], path, **({} if connections is None else dict(connections=connections)))
            ok, msg = verify(path)
        except Exception as e:  # network and file errors: the frame is tried again at the next run
            ok, msg = False, str(e)[:300]
        return r, path, ok, msg

    results = []
    with ThreadPoolExecutor(nproc) as pool:
        pending = [pool.submit(one, row) for row in todo]
        for future in as_completed(pending):
            r, path, ok, msg = future.result()
            results.append((r, path, ok, msg))
            if ok:
                led.set(r["dp_id"], state="verified", path=str(path), size_bytes=path.stat().st_size,
                        error=None, needs_download=0)
            else:
                led.set(r["dp_id"], state="failed", tries=r["tries"] + 1, error=msg)
                if path.exists():
                    path.unlink()  # a damaged file must not stay in the raw directory
            for suffix in (".part", ".Z"):
                partial = path.with_name(path.name + suffix)
                if partial.exists():
                    partial.unlink()
    summary = dict(listed=len(rows), new=new, changed=changed, attempted=len(todo),
                   verified=sum(ok for _, _, ok, _ in results), states=led.summary())
    led.close()
    return summary


def refile(raw_dir, ledger_path, dry_run=False):
    """Move the frames whose night in the ledger is not :func:`night_of` of their start; return the moves.

    Use it once after a change of the night convention. For each such frame
    the file ``raw_dir/<old night>/<dp_id>.fits`` (if it exists) moves to
    the directory of the new night, and the ledger gets the new night and
    path. The return value is ``[(dp_id, old night, new night)]``; with
    ``dry_run`` nothing changes. A file that already exists at the new
    place is an error: no file is replaced.
    """
    raw_dir = Path(raw_dir)
    led = Ledger(ledger_path)
    try:
        rows = [dict(r) for r in led.db.execute("select dp_id, exp_start, night, path from frames order by exp_start")]
        moves = [(r, night_of(r["exp_start"])) for r in rows if r["exp_start"]]
        moves = [(r, night) for r, night in moves if r["night"] != night]
        if not dry_run:
            for r, night in moves:
                old = raw_dir / r["night"] / f"{r['dp_id']}.fits"
                new = raw_dir / night / f"{r['dp_id']}.fits"
                if old.exists():
                    if new.exists():
                        raise FileExistsError(f"{new} exists: {old} was not moved")
                    new.parent.mkdir(parents=True, exist_ok=True)
                    old.rename(new)
                fields = dict(night=night)
                if r["path"]:
                    fields["path"] = str(new)
                led.set(r["dp_id"], **fields)
        return [(r["dp_id"], r["night"], night) for r, night in moves]
    finally:
        led.close()


def reconcile(instrument, ledger_path, start, end, where=None, raw_dir=None):
    """Return the frames of the archive listing (``start`` to ``end``) that are not verified: ``[(dp_id, state)]``.

    The state is ``missing`` for a frame that is not in the ledger, and
    ``changed`` for a verified frame whose archive record (``last_mod_date``)
    is newer than the ledger. With ``raw_dir``, a verified frame without its
    file gives ``file_missing``. A complete ingest gives an empty list, or only
    ``proprietary`` frames.
    """
    rows = query_archive(instrument, start, end, where)
    led = Ledger(ledger_path)
    out = []
    for r in rows:
        s = led.db.execute("select state, last_mod_date, night from frames where dp_id=?", (r["dp_id"],)).fetchone()
        if s is None:
            out.append((r["dp_id"], "missing"))
        elif s[0] != "verified":
            out.append((r["dp_id"], s[0]))
        elif r.get("last_mod_date") and r["last_mod_date"] != s[1]:
            out.append((r["dp_id"], "changed"))
        elif raw_dir is not None and not (Path(raw_dir) / s[2] / f"{r['dp_id']}.fits").exists():
            out.append((r["dp_id"], "file_missing"))
    led.close()
    return out
