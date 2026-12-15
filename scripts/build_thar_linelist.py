"""Build the merged ThAr line list shipped in ``specforge/data/linelists``.

Sources (all public, vacuum wavelengths):

* Lovis & Pepe (2007, A&A 468, 1115; VizieR J/A+A/468/1115) -- HARPS ThAr
  lamp lines, 3785-6915 A, peak intensities in e-.
* Redman, Nave & Sansonetti (2014, ApJS 211, 4; VizieR J/ApJS/211/4) --
  table1: FTS ThAr lamp lines 3704-11723 A (Th + Ar) with S/N;
  table6: thorium Ritz wavelengths with relative intensities.
* NIST Atomic Spectra Database -- Ar I and Ar II lines 3200-10000 A.

Merging rules: Lovis & Pepe is authoritative inside its range. Outside it we
use the Redman lamp lines (table1), Redman Ritz Th lines (table6, Int >= 50)
and NIST Ar lines with a relative intensity. Duplicates closer than 0.01 A are
collapsed onto the highest-priority source.

Usage::

    python scripts/build_thar_linelist.py <download_dir>

where ``<download_dir>`` contains (or will receive) the raw source tables.
"""

import sys
import urllib.request
from pathlib import Path

import numpy as np

CDS = "https://cdsarc.cds.unistra.fr/ftp"
SOURCES = {
    "lovis_table1.dat": f"{CDS}/J/A+A/468/1115/table1.dat.gz",
    "redman_table1.dat": f"{CDS}/J/ApJS/211/4/table1.dat",
    "redman_table6.dat": f"{CDS}/J/ApJS/211/4/table6.dat",
}
LOVIS_RANGE = (3785.0, 6915.0)
OUT = Path(__file__).resolve().parents[1] / "src/specforge/data/linelists/thar_vacuum.csv"


def fetch(dest: Path) -> None:
    import gzip

    dest.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        path = dest / name
        if path.exists():
            continue
        raw = urllib.request.urlopen(url, timeout=120).read()
        if url.endswith(".gz"):
            raw = gzip.decompress(raw)
        path.write_bytes(raw)
    for sp in ("ArI", "ArII"):
        path = dest / f"nist_{sp}.ecsv"
        if path.exists():
            continue
        import astropy.units as u
        from astroquery.nist import Nist

        tab = Nist.query(3200 * u.AA, 10000 * u.AA, linename=sp[:2] + " " + sp[2:], wavelength_type="vacuum")
        tab.write(path, overwrite=True)


def _float(s):
    try:
        return float(s)
    except ValueError:
        return np.nan


def read_lovis(path):
    rows = []
    for line in open(path):
        wave = _float(line[0:11])
        inten = _float(line[33:40])
        sp = line[54:60].strip() or "?"
        rows.append((wave, inten, sp, "LP07"))
    return rows


def read_redman_lamp(path):
    rows = []
    for line in open(path):
        wave = _float(line[20:31]) * 10.0
        sn = _float(line[45:47])
        sp = line[48:53].strip()
        rows.append((wave, sn, sp, "RNS14a"))
    return rows


def read_redman_ritz(path, min_int=50):
    rows = []
    for line in open(path):
        wave = _float(line[22:34])  # ReadMe says nm but the values are in Angstrom
        inten = _float(line[51:56])
        sp = "Th" + line[47:50].strip()
        if np.isfinite(inten) and inten >= min_int:
            rows.append((wave, inten, sp, "RNS14r"))
    return rows


def read_nist(path, species):
    from astropy.table import Table

    tab = Table.read(path)
    rows = []
    for r in tab:
        wave = r["Ritz"] if np.ma.is_masked(r["Observed"]) else r["Observed"]
        rel = "".join(c for c in str(r["Rel."]) if c.isdigit())
        if np.ma.is_masked(wave) or not rel:
            continue
        rows.append((float(wave), float(rel), species, "NIST"))
    return rows


def main(download_dir):
    d = Path(download_dir)
    fetch(d)
    lo, hi = LOVIS_RANGE
    lovis = read_lovis(d / "lovis_table1.dat")

    def outside(rows):
        return [r for r in rows if not (lo <= r[0] <= hi)]

    extra = (
        outside(read_redman_lamp(d / "redman_table1.dat"))
        + outside(read_redman_ritz(d / "redman_table6.dat"))
        + outside(read_nist(d / "nist_ArI.ecsv", "ArI"))
        + outside(read_nist(d / "nist_ArII.ecsv", "ArII"))
    )
    priority = {"LP07": 0, "RNS14a": 1, "RNS14r": 2, "NIST": 3}
    rows = [r for r in lovis + extra if np.isfinite(r[0]) and 3000 < r[0] < 11000]
    rows.sort(key=lambda r: (r[0], priority[r[3]]))
    merged = []
    for r in rows:
        if merged and abs(r[0] - merged[-1][0]) < 0.01:
            if priority[r[3]] < priority[merged[-1][3]]:
                merged[-1] = r
            continue
        merged.append(r)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as f:
        f.write("# Merged ThAr line list (vacuum wavelengths, Angstrom). Built by scripts/build_thar_linelist.py\n")
        f.write("# intensity units differ between sources; compare only within a source\n")
        f.write("wave_vac,intensity,species,source\n")
        for w, i, sp, src in merged:
            f.write(f"{w:.5f},{0 if not np.isfinite(i) else i:.0f},{sp},{src}\n")
    print(f"wrote {len(merged)} lines to {OUT}")
    for src in priority:
        print(f"  {src:7s} {sum(r[3] == src for r in merged)}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "linelist_sources")
