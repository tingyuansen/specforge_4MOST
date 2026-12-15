"""Command-line interface.

    specforge scan RAW_DIR [--instrument NAME]
    specforge reduce-fiber RAW_DIR OUT_DIR [--instrument NAME] [--arms ARM ...]
    specforge ingest INSTRUMENT RAW_DIR LEDGER [--since DATE] [--until DATE] [--where SQL] [--nproc 4]
    specforge reconcile INSTRUMENT LEDGER --since DATE --until DATE [--where SQL]
    specforge refile RAW_DIR LEDGER [--dry-run]
    specforge qc-pages PRODUCTS_DIR OUT_DIR
    specforge archive PRODUCTS_DIR [PRODUCTS_DIR ...] --db DB
    specforge compare DIR_A DIR_B OUT_JSON [--reader-a specforge|l1] [--reader-b specforge|l1]
    specforge gaia-reference PRODUCTS_DIR [PRODUCTS_DIR ...] --out GAIA_DIR [--release dr3|dr4] [--xp]
    specforge flux-calibrate PRODUCTS_DIR [PRODUCTS_DIR ...] --gaia GAIA_DIR --out OUT_DIR [--residuals]
    specforge export-l1 PRODUCTS_DIR OUT_DIR [--raw RAW_DIR] [--sensitivity DIR]
    specforge nightly ROOT [--since DATE] [--until DATE] [--nproc 1] [--cores N] [--gaia-release dr3|dr4]
                      [--no-ingest]
        [--reprocess] [--no-download]

Without ``--instrument``, the header keyword INSTRUME of the frames gives the
instrument. ``ingest`` and ``reconcile`` take the ESO instrument name:
``QMOST`` for 4MOST. ``docs/operations.md`` describes the steps.
"""

import argparse

from . import __version__


# Optional libraries of some commands, and the extra that installs them.
_EXTRAS = {"ingest": ("ops", ["pyvo"]), "reconcile": ("ops", ["pyvo"]), "nightly": ("ops", ["pyvo"]),
           "qc-pages": ("ops", ["matplotlib"]), "flux-calibrate": ("fluxcal", ["gaiaxpy"])}


def _require_extras(cmd):
    """Stop with the install command when an optional library of ``cmd`` is missing."""
    from importlib.util import find_spec

    extra, modules = _EXTRAS.get(cmd, (None, []))
    missing = [m for m in modules if find_spec(m) is None]
    if missing:
        raise SystemExit(f"specforge {cmd} needs {', '.join(missing)}: pip install \"specforge[{extra}]\"")


def main(argv=None):
    """Parse the command line and run one `specforge` command."""
    p = argparse.ArgumentParser(prog="specforge", description="Reduce 4MOST raw frames to Level 1 spectra.")
    p.add_argument("--version", action="version", version=f"specforge {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("scan", help="print the classified observing log of a directory")
    s.add_argument("raw_dir", metavar="RAW_DIR", help="directory with the raw frames")
    s.add_argument("--instrument", default=None, help="instrument (default: from the headers)")

    f = sub.add_parser("reduce-fiber", help="reduce one night of 4MOST frames")
    f.add_argument("raw_dir", metavar="RAW_DIR", help="directory with the raw frames of one night")
    f.add_argument("out_dir", metavar="OUT_DIR", help="output directory")
    f.add_argument("--instrument", default=None, help="instrument (default: from the headers)")
    f.add_argument("--arms", nargs="*", default=None, help="arms, e.g. LRA_GREEN (default: all)")

    i = sub.add_parser("ingest", help="download new raw frames from the ESO archive and check them")
    i.add_argument("archive_instrument", metavar="INSTRUMENT", help="ESO instrument name: QMOST")
    i.add_argument("raw_dir", metavar="RAW_DIR", help="raw frames go to RAW_DIR/<night>/")
    i.add_argument("ledger", metavar="LEDGER", help="SQLite ledger of the frames")
    i.add_argument("--since", default=None, help="start (UT date or ISO time; default: 3 days before the last frame)")
    i.add_argument("--until", default=None, help="end (UT date or ISO time; default: now)")
    i.add_argument("--where", default=None, help="extra SQL condition on dbo.raw, e.g. \"dp_cat='SCIENCE'\"")
    i.add_argument("--nproc", type=int, default=4, help="parallel downloads")
    i.add_argument("--connections", type=int, default=None,
                   help="connections of one download (byte ranges; default 5). All downloads together use at most 5")
    i.add_argument("--max-tries", type=int, default=3, help="downloads of a failed frame before it is skipped")
    i.add_argument("--dry-run", action="store_true", help="only update the ledger")
    i.add_argument("--min-free-gib", type=float, default=10., help="free-space reserve beyond estimated new data")

    c = sub.add_parser("reconcile", help="list the archive frames of a time range that are not verified")
    c.add_argument("archive_instrument", metavar="INSTRUMENT", help="ESO instrument name: QMOST")
    c.add_argument("ledger", metavar="LEDGER", help="SQLite ledger of the frames")
    c.add_argument("--since", required=True, help="start (UT date or ISO time)")
    c.add_argument("--until", required=True, help="end (UT date or ISO time)")
    c.add_argument("--where", default=None, help="extra SQL condition on dbo.raw")
    c.add_argument("--raw-dir", default=None, help="also report verified frames whose file is missing")

    rf = sub.add_parser("refile", help="move raw frames to the night of the present convention (after a change of it)")
    rf.add_argument("raw_dir", metavar="RAW_DIR", help="raw frames are in RAW_DIR/<night>/")
    rf.add_argument("ledger", metavar="LEDGER", help="SQLite ledger of the frames")
    rf.add_argument("--dry-run", action="store_true", help="only list the frames that would move")

    n = sub.add_parser("nightly", help="one unattended cycle: ingest, reduce the ready nights, L1, QC pages, database")
    n.add_argument("root", help="managed directory (raw/, reduced/, l1/, qc/, ledger.sqlite, spectra.sqlite)")
    n.add_argument("--since", default=None, help="first evening date (YYYY-MM-DD); needed for the first cycle")
    n.add_argument("--until", default=None, help="last evening date (YYYY-MM-DD)")
    n.add_argument("--nproc", type=int, default=1, help="arms reduced at the same time")
    n.add_argument("--cores", type=int, default=None,
                   help="processes that these arms share for the extraction of their exposures (default: 1 per arm)")
    n.add_argument("--connections", type=int, default=None, help="connections of one download")
    n.add_argument("--reprocess", action="store_true", help="reduce the selected nights again")
    n.add_argument("--no-download", action="store_true", help="use the frames and the ledger that are in ROOT")
    n.add_argument("--no-ingest", action="store_true",
                   help="skip only the ESO ingest (another job ingests); the Gaia reference is still downloaded")
    n.add_argument("--gaia-release", default=None, choices=("dr3", "dr4"),
                   help="Gaia release for flux calibration download (default: dr4 with GaiaXPy >= 3, else dr3)")

    q = sub.add_parser("qc-pages", help="write the QC pages (HTML) of the fiber products of one night")
    q.add_argument("products_dir", metavar="PRODUCTS_DIR", help="output directory of reduce-fiber")
    q.add_argument("out_dir", metavar="OUT_DIR", help="directory of the pages (index.html)")

    d = sub.add_parser("archive", help="add fiber products to the database of reduced spectra")
    d.add_argument("products_dirs", nargs="+", metavar="PRODUCTS_DIR", help="output directories of reduce-fiber")
    d.add_argument("--db", required=True, help="SQLite database file")

    m = sub.add_parser("compare", help="compare two reductions of the same fiber exposures")
    m.add_argument("dir_a", metavar="DIR_A", help="products of reduction A")
    m.add_argument("dir_b", metavar="DIR_B", help="products of reduction B")
    m.add_argument("out_json", metavar="OUT_JSON", help="per-fiber results and summary")
    for side in ("a", "b"):
        m.add_argument(f"--reader-{side}", default="specforge", choices=("specforge", "l1"),
                       help=f"format of the spectra in DIR_{side.upper()}: native products, or L1 containers "
                            "in the layout of the 4MOST User Manual")

    g = sub.add_parser("gaia-reference", help="match targets of reduced nights with Gaia DR4/DR3 (and XP spectra)")
    g.add_argument("products_dirs", nargs="+", metavar="PRODUCTS_DIR", help="output directories of reduce-fiber")
    g.add_argument("--out", required=True, help="directory of the Gaia tables")
    g.add_argument("--xp", action="store_true", help="also download the continuous XP spectra (flux calibration)")
    g.add_argument("--release", default="dr4", choices=("dr3", "dr4"), help="Gaia data release (default: dr4)")
    g.add_argument("--tap", default=None, help="synchronous TAP endpoint with the Gaia tables "
                   "(default: ARI Heidelberg, with ESA as the fallback)")

    fc = sub.add_parser("flux-calibrate", help="sensitivity functions against Gaia XP spectra, tested star by star")
    fc.add_argument("products_dirs", nargs="+", metavar="PRODUCTS_DIR", help="output directories of reduce-fiber")
    fc.add_argument("--gaia", required=True, help="directory of gaia-reference --xp")
    fc.add_argument("--out", required=True, help="directory of the sensitivity files, the star table and the summary")
    fc.add_argument("--spectrographs", nargs="*", default=None, help="LRA, LRB, HR (default: all)")
    fc.add_argument("--min-snr", type=float, default=5.0, help="smallest median S/N of a calibrator (green arm)")
    fc.add_argument("--residuals", action="store_true", help="write the residual curve of each star")

    l1 = sub.add_parser("export-l1", help="write the L1 containers (User Manual layout) of the exposures of one night")
    l1.add_argument("products_dir", metavar="PRODUCTS_DIR", help="output directory of reduce-fiber")
    l1.add_argument("out_dir", metavar="OUT_DIR", help="directory of the L1 files (<spectrograph>_<frame>_L1.fits)")
    l1.add_argument("--raw", default=None, help="raw frames of the night: fiber numbers and magnitudes for FIBINFO")
    l1.add_argument("--sensitivity", default=None,
                    help="directory with sensitivity_<spectrograph>_<frame>.npz (flux-calibrate)")

    a = p.parse_args(argv)
    _require_extras(a.cmd)
    if a.cmd in ("ingest", "reconcile", "refile", "nightly", "qc-pages", "archive", "compare", "export-l1",
                 "gaia-reference", "flux-calibrate"):
        return _operations(a)
    if a.instrument is None:
        from .instruments import detect_instrument

        a.instrument = detect_instrument(a.raw_dir)
    if a.cmd == "scan":
        from .core.obslog import scan

        print(f"{'frame':16s} {'arm':14s} {'type':10s} {'exptime':>8s} {'mjd_mid':>12s} object")
        for fr in scan(a.raw_dir, a.instrument):
            print(f"{fr.name:16s} {fr.arm:14s} {fr.kind:10s} {fr.exptime:8.1f} {fr.mjd:12.5f} {fr.object}")
    elif a.cmd == "reduce-fiber":
        from .fiber.pipeline import reduce_night_fiber

        reduce_night_fiber(a.raw_dir, a.out_dir, a.instrument, arms=a.arms)


def _operations(a):
    """The commands of the operations (``specforge.ops``)."""
    if a.cmd == "ingest":
        from .ops.ingest import ingest

        s = ingest(a.archive_instrument, a.raw_dir, a.ledger, a.since, a.until, a.where, a.nproc, a.max_tries,
                   dry_run=a.dry_run, min_free_gib=a.min_free_gib, connections=a.connections)
        print(f"listed {s['listed']}, new {s['new']}, changed {s['changed']}, attempted {s['attempted']}, "
              f"verified {s['verified']}; ledger: {s['states']}")
    elif a.cmd == "reconcile":
        from .ops.ingest import reconcile

        rows = reconcile(a.archive_instrument, a.ledger, a.since, a.until, a.where, a.raw_dir)
        for dp_id, state in rows:
            print(f"{dp_id} {state}")
        print(f"{len(rows)} frames not verified")
    elif a.cmd == "refile":
        from .ops.ingest import refile

        moves = refile(a.raw_dir, a.ledger, dry_run=a.dry_run)
        for dp_id, old, new in moves:
            print(f"{dp_id} {old} -> {new}")
        print(f"{len(moves)} frames {'would move' if a.dry_run else 'moved'}")
    elif a.cmd == "qc-pages":
        from .ops.qcpages import night_pages

        print(f"{night_pages(a.products_dir, a.out_dir)} pages in {a.out_dir}")
    elif a.cmd == "nightly":
        from .ops.nightly import cycle

        r = cycle(a.root, a.since, a.until, a.nproc, a.connections, download=not a.no_download, reprocess=a.reprocess,
                  cores=a.cores, gaia_release=a.gaia_release, ingest=not a.no_ingest)
        for night, e in r["nights"].items():
            print(f"{night}: {e['status']}" + (f", {e['products']} products" if "products" in e else ""))
        print(f"{r['status']}: report in {a.root}/last_cycle.json")
        if r["status"] != "complete":
            raise SystemExit(1)
    elif a.cmd == "gaia-reference":
        from .ops.gaiaref import TAP, build

        build(a.products_dirs, a.out, xp=a.xp, tap=a.tap or TAP, release=a.release)
    elif a.cmd == "flux-calibrate":
        from .ops.fluxcal import SPECTROGRAPHS, run

        run(a.products_dirs, a.gaia, a.out, tuple(a.spectrographs or SPECTROGRAPHS), a.min_snr, a.residuals)
    elif a.cmd == "export-l1":
        from .ops.l1 import export_night

        print(f"{len(export_night(a.products_dir, a.out_dir, a.raw, a.sensitivity))} L1 files in {a.out_dir}")
    elif a.cmd == "archive":
        from .ops.archive import build

        print(f"{build(a.products_dirs, a.db)} products read into {a.db}")
    elif a.cmd == "compare":
        from .ops.compare import READERS, compare

        s, _ = compare(a.dir_a, a.dir_b, READERS[a.reader_a], READERS[a.reader_b], out_json=a.out_json)
        v, sc, n = s["velocity_kms"]
        print(f"{s['matched']} spectra in {s['frames']} exposures; velocity B - A: median {v:+.3f} km/s, robust "
              f"scatter {sc:.3f} km/s ({n} spectra)")
        print(f"{s['disagreeing']} spectra outside the tolerances: {s['by_reason']}")


if __name__ == "__main__":
    main()
