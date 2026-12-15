"""Build the telluric line lists shipped in ``specforge/data/linelists``.

Source: HITRAN line-by-line API (https://hitran.org/lbl/api).

* ``telluric_o2_vacuum.csv``: main O2 isotopologue (global id 36), A band
  (~7600 A) and B band (~6900 A).
* ``telluric_h2o_vacuum.csv``: main H2O isotopologue (global id 1), band "W"
  (8925-8986 A), which the 4MOST low-resolution
  red arm contain.

Line positions are corrected for the air-pressure shift (delta_air) at a
pressure of ``P_ATM`` atm, appropriate for a ~2.4 km site.  Wavelengths are in
vacuum.

Usage::

    python scripts/build_telluric_linelist.py
"""

import urllib.request
from pathlib import Path

URL = "https://hitran.org/lbl/api?iso_ids_list={iso}&numin={lo}&numax={hi}"
LINELISTS = Path(__file__).resolve().parents[1] / "src/specforge/data/linelists"
P_ATM = 0.75
# molecule: (HITRAN global isotopologue id, minimum line strength in cm/molecule, {band: (numin, numax) in cm^-1}).
# The strength limits keep the lines that are visible in a single airmass (H2O: depth of about 1% at 2.5 mm PWV).
MOLECULES = {
    "o2": (36, 1e-25, {"A": (12950.0, 13200.0), "B": (14380.0, 14600.0)}),
    "h2o": (1, 1e-24, {"W": (11110.0, 11210.0)}),
}


def fetch(iso, lo, hi):
    import http.client

    with urllib.request.urlopen(URL.format(iso=iso, lo=lo, hi=hi), timeout=120) as r:
        try:
            raw = r.read()
        except http.client.IncompleteRead as e:  # the server's Content-Length is slightly off
            raw = e.partial
    return raw.decode().splitlines()


def main():
    for molecule, (iso, s_min, bands) in MOLECULES.items():
        rows = []
        for band, (lo, hi) in bands.items():
            for line in fetch(iso, lo, hi):
                if len(line) < 70:
                    continue
                nu = float(line[3:15])
                s = float(line[15:25])
                delta = float(line[59:67])
                if s < s_min:
                    continue
                nu_obs = nu + delta * P_ATM
                rows.append((1e8 / nu_obs, s, band))
        rows.sort()
        out = LINELISTS / f"telluric_{molecule}_vacuum.csv"
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "w") as f:
            f.write(f"# Telluric {molecule.upper()} lines from HITRAN (iso {iso}), vacuum wavelengths incl. pressure "
                    f"shift at {P_ATM} atm\n")
            f.write("wave_vac,strength,band\n")
            for w, s, b in rows:
                f.write(f"{w:.5f},{s:.3e},{b}\n")
        print(f"wrote {len(rows)} lines to {out}")


if __name__ == "__main__":
    main()
