"""Build the night-sky emission line list shipped in ``specforge/data/linelists``.

Source (public): Hanuschik (2003, A&A 407, 1157; VizieR J/A+A/407/1157), the
UVES sky atlas. It gives air wavelengths, Gaussian FWHM and peak flux of the
sky emission lines, measured at a resolving power of about 43000. The script
uses tables 6-9 (4850-10430 A). Below 4850 A the sky lines are weak, and the
wavelength zero point comes from the arcs only.

The atlas wavelengths have an offset of about +0.4 km/s from the laboratory
wavelengths. The script measures the offset with two sets of reference lines:

* 10 clean atomic lines (NIST, Ritz wavelengths);
* the OH lines of the Keck/HIRES atlas of Osterbrock et al. (1996, 1997;
  VizieR III/211). Their wavelengths come from the laboratory measurements
  of Abrams et al. (1994). The two components of a Lambda doublet closer than
  0.08 A (unresolved in the UVES atlas) give one line at their mean
  wavelength. Only lines with no other line within 0.5 A in both lists are
  used.

The median offset of all reference lines matched within 0.06 A is removed
from all lines. (A smooth offset as a function of wavelength does not predict
the offsets of left-out lines better than the median; the per-line scatter is
about 0.3 km/s.) Then the script converts the wavelengths to vacuum
(``specforge.core.wavecal.air_to_vac``) and writes the line flux (peak flux x
FWHM) as the intensity. Lines that blend at a lower resolving power are
merged at run time by ``specforge.core.wavecal.linelist_for_resolution``.

Usage::

    python scripts/build_sky_linelist.py <download_dir>

where ``<download_dir>`` contains (or will receive) the source tables.
"""

import gzip
import sys
import urllib.request
from pathlib import Path

import numpy as np

from specforge.core.wavecal import air_to_vac

URL = "https://cdsarc.cds.unistra.fr/ftp/J/A+A/407/1157/table{}.dat"
OH_URL = "https://cdsarc.cds.unistra.fr/ftp/III/211/oh.dat.gz"
TABLES = (6, 7, 8, 9)
OUT = Path(__file__).resolve().parents[1] / "src/specforge/data/linelists/sky_vacuum.csv"
# NIST air wavelengths (Ritz) of single, unblended atomic sky lines.
NIST_AIR = {"[OI] 5577": 5577.3387, "NaI D2": 5889.9510, "NaI D1": 5895.9242, "[OI] 6300": 6300.3040,
            "[OI] 6363": 6363.7760, "KI 7699": 7698.9645, "OI 7772": 7771.9440, "OI 7774": 7774.1660,
            "OI 7775": 7775.3880, "OI 8446": 8446.3590}
C_KMS = 299792.458


def main(download_dir):
    dest = Path(download_dir)
    dest.mkdir(parents=True, exist_ok=True)
    rows = []
    for t in TABLES:
        path = dest / f"hanuschik_table{t}.dat"
        if not path.exists():
            path.write_bytes(urllib.request.urlopen(URL.format(t), timeout=120).read())
        if path.read_text().lstrip().startswith("<"):
            raise RuntimeError(f"{path} is not a data table (an HTML error page?); delete it and try again")
        for ln in path.read_text().splitlines():
            if ln.strip():
                rows.append((float(ln[5:15]), float(ln[16:23]), float(ln[26:34])))
    a = np.array(sorted(rows))
    dv = []
    for name, air in NIST_AIR.items():
        j = np.argmin(np.abs(a[:, 0] - air))
        if abs(a[j, 0] - air) < 0.05:
            dv.append((a[j, 0] - air) / air * C_KMS)
            print(f"  {name:10s} atlas - NIST = {dv[-1]:+.2f} km/s")
    n_atomic = len(dv)
    dv += oh_offsets(a[:, 0], dest)
    offset = float(np.median(dv))
    print(f"atlas offset: median {offset:+.3f} km/s over {n_atomic} atomic and {len(dv) - n_atomic} OH lines; removed")
    wave = air_to_vac(a[:, 0] / (1 + offset / C_KMS))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as f:
        f.write("# Night-sky emission lines (vacuum wavelengths, Angstrom). Built by scripts/build_sky_linelist.py\n")
        f.write("# from the UVES sky atlas (Hanuschik 2003), on the laboratory scale (atlas offset "
                f"{offset:+.3f} km/s from {len(dv)} NIST and OH lines removed); "
                "intensity = peak flux x FWHM (1e-16 erg/s/cm2)\n")
        f.write("wave_vac,intensity,fwhm_uves,source\n")
        for w, (_, fwhm, peak) in zip(wave, a):
            f.write(f"{w:.4f},{peak * fwhm:.5f},{fwhm:.4f},UVES03\n")
    print(f"wrote {len(a)} lines to {OUT}")


def oh_offsets(atlas_air, dest):
    """Offsets (km/s) of the atlas from the laboratory OH wavelengths (Osterbrock et al.; isolated lines only)."""
    path = dest / "osterbrock_oh.dat"
    if not path.exists():
        path.write_bytes(gzip.decompress(urllib.request.urlopen(OH_URL, timeout=120).read()))
    oh = np.array(sorted(float(ln[:9]) for ln in path.read_text().splitlines() if ln.strip()))
    groups, cur = [], [oh[0]]
    for w in oh[1:]:  # Lambda doublets closer than 0.08 A: one line at the mean wavelength
        if w - cur[-1] < 0.08:
            cur.append(w)
        else:
            groups.append(cur)
            cur = [w]
    groups.append(cur)
    lab = np.array([np.mean(g) for g in groups])
    gap = np.minimum(np.r_[np.inf, np.diff(lab)], np.r_[np.diff(lab), np.inf])
    out = []
    for w in lab[gap >= 0.5]:
        j = np.argmin(np.abs(atlas_air - w))
        others = np.sort(np.abs(atlas_air - atlas_air[j]))[1]
        if abs(atlas_air[j] - w) < 0.06 and others >= 0.5:
            out.append((atlas_air[j] - w) / w * C_KMS)
    return out


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "linelist_sources")
