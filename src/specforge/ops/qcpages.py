"""Quality-control pages of the reduced fiber exposures (HTML with PNG figures).

``night_pages(products_dir, out_dir)`` writes one page per exposure
(``<product>.html``) and an index (``index.html``) with the main QC values of
all exposures. A value outside its target (``CRITERIA``) is marked. Each
exposure page has:

* the QC values of the header (``SF <NAME>``) and the exposure data;
* the median S/N of each fiber, by fiber type;
* the sky fibers after the sky subtraction: the median of (flux / error) in
  bands of rows (0 if the sky model is right) and their reduced chi^2;
* the per-fiber sky-line shift and throughput (before the shrinkage);
* the spectra of the brightest, the median and the faintest target.
"""

from __future__ import annotations

import html
import warnings
from contextlib import contextmanager
from pathlib import Path

import numpy as np

# QC value: (lowest good, highest good). Values outside get a mark on the pages.
CRITERIA = {
    "SKY_CHI2_CV": (0.8, 1.2),
    "DRIFT_APPLIED_ERR_KMS": (0.0, 0.43),
    "SKY_SHIFT_TAU_PX": (0.0, 0.1),
    "NOISE_FLOOR": (0.0, 0.01),
}
COLORS = {"OBJECT": "#0072B2", "SKY": "#009E73", "SIMCAL": "#D55E00", "UNUSED": "0.6"}


def _fmt(v):
    if isinstance(v, float):
        return f"{v:.4g}"
    return html.escape(str(v))


@contextmanager
def _quiet():
    """Ignore the NumPy warnings of fibers without data; their values stay NaN."""
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        yield


def _flag(key, v):
    lo_hi = CRITERIA.get(key)
    if lo_hi is None or not isinstance(v, (int, float)) or not np.isfinite(v):
        return ""
    return "" if lo_hi[0] <= v <= lo_hi[1] else " class='bad'"


def exposure_page(path, out_dir):
    """Write the QC page of one product (``*_fibers.fits``) into ``out_dir``; return the main QC values."""
    import matplotlib
    from matplotlib.figure import Figure  # no pyplot: the global backend of the caller stays unchanged

    from ..core.spectrum import EchelleSpectrum
    from ..core.qc import applied_drift
    from .plotstyle import scaled

    path, out_dir = Path(path), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sp = EchelleSpectrum.read(path)
    h, t = sp.header, sp.order_table
    kind = np.asarray(t.get("type", np.full(len(sp.orders), "OBJECT")))
    with _quiet():
        snr = np.array([np.nanmedian(f / e) for f, e in zip(sp.flux, sp.err)])
    stem = path.name[: -len(".fits")]

    with matplotlib.rc_context(scaled(0.55)):  # the style of the package, for one figure only
        fig = Figure(figsize=(12, 8))
        ax = fig.subplots(2, 2)
        for k, c in COLORS.items():
            m = kind == k
            if m.any():
                ax[0, 0].plot(np.nonzero(m)[0], snr[m], "o", ms=3, color=c, label=k)
        ax[0, 0].set(xlabel="fiber (trace)", ylabel="median S/N per pixel", yscale="symlog", title="S/N")
        ax[0, 0].legend(fontsize=7)
        sky = np.nonzero(kind == "SKY")[0]
        if len(sky):
            ny = sp.flux.shape[1]
            edges = np.linspace(0, ny, 9).astype(int)
            with _quiet():
                z = np.array([[np.nanmedian(sp.flux[k, a:b] / sp.err[k, a:b]) for a, b in zip(edges[:-1], edges[1:])]
                              for k in sky])
                chi2 = np.array([np.nanmean((sp.flux[k] / sp.err[k]) ** 2) for k in sky])
            im = ax[0, 1].imshow(z, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3, origin="lower",
                                 extent=(0, ny, -0.5, len(sky) - 0.5))
            fig.colorbar(im, ax=ax[0, 1], label="median flux / error")
            ax[0, 1].set(xlabel="row", ylabel="sky fiber", title=f"Sky fibers after the subtraction (chi^2 median "
                                                                f"{np.nanmedian(chi2):.2f})")
        valid_rows = np.nonzero(np.isfinite(sp.wave).any(axis=1))[0]
        if "sky_shift" in t and len(valid_rows):
            w = sp.wave[valid_rows[0]]
            disp = np.nanmedian(np.abs(np.diff(w)))
            for k, c in COLORS.items():
                m = kind == k
                if m.any():
                    ax[1, 0].plot(np.asarray(t["sky_shift"])[m] / disp, np.asarray(t["sky_scale"])[m], "o", ms=3,
                                  color=c, label=k)
            ax[1, 0].set(xlabel="sky-line shift (px)", ylabel="sky-line throughput / lamp throughput",
                         title="Per-fiber sky lines (before shrinkage)", xlim=(-0.5, 0.5), ylim=(0.5, 1.5))
        obj = np.nonzero((kind == "OBJECT") & np.isfinite(snr))[0]
        shown = obj[snr[obj] >= 5]  # targets with a visible spectrum
        if len(shown):
            pick = shown[np.argsort(snr[shown])][[-1, len(shown) // 2, 0]]
            for j, k in enumerate(pick):
                f = sp.flux[k] / np.nanmedian(sp.flux[k])
                ax[1, 1].plot(sp.wave[k], f + 1.2 * (2 - j), lw=0.5, label=f"{t['name'][k] if 'name' in t else k} "
                                                                         f"(S/N {snr[k]:.0f})")
            ax[1, 1].set(xlabel="wavelength (A)", ylabel="flux / median + offset", ylim=(-0.2, 3.8),
                         title="Brightest, median and faintest target (S/N >= 5)")
            ax[1, 1].legend(fontsize=7, loc="lower right")
        fig.suptitle(f"{h.get('OBJECT', '')} - {h.get('SFFRAME', path.name)} ({h.get('EXPTIME', 0):.0f} s)")
        fig.tight_layout()
        fig.savefig(out_dir / f"{stem}.png", dpi=90)

    qc = {k[len("HIERARCH SF "):] if k.startswith("HIERARCH SF ") else k[3:]: h[k]
          for k in h if k.startswith(("HIERARCH SF ", "SF "))}
    drift, drift_err, drift_source = applied_drift(h)
    qc.update(DRIFT_APPLIED_KMS=drift, DRIFT_APPLIED_ERR_KMS=drift_err, DRIFT_SOURCE=drift_source)
    rows = "".join(f"<tr><td>{html.escape(k)}</td><td{_flag(k, v)}>{_fmt(v)}</td></tr>" for k, v in qc.items())
    info = {k: h.get(k) for k in ("OBJECT", "SFFRAME", "EXPTIME", "MJD-MID", "BARYCORR", "AIRMASS") if k in h}
    head = "".join(f"<tr><td>{k}</td><td>{_fmt(v)}</td></tr>" for k, v in info.items())
    counts = ", ".join(f"{k}: {int((kind == k).sum())}" for k in COLORS if (kind == k).any())
    (out_dir / f"{stem}.html").write_text(
        f"<html><head><meta charset='utf-8'><title>{html.escape(stem)}</title>{_STYLE}</head><body>"
        f"<h1>{html.escape(stem)}</h1><p><a href='index.html'>all exposures</a></p>"
        f"<table>{head}<tr><td>fibers</td><td>{counts}</td></tr></table>"
        f"<h2>QC values</h2><table>{rows}</table><h2>Figures</h2><img src='{stem}.png' width='100%'></body></html>")
    return dict(product=stem, object=str(h.get("OBJECT", "")), exptime=h.get("EXPTIME"),
                snr_median=float(np.nanmedian(snr[obj])) if len(obj) else np.nan, **qc)


def night_pages(products_dir, out_dir):
    """Write the QC pages of all single-exposure products of ``products_dir``; return the number of pages."""
    products_dir, out_dir = Path(products_dir), Path(out_dir)
    paths = sorted(p for p in products_dir.glob("*_fibers.fits") if not p.name.endswith("_stack_fibers.fits"))
    summ = [exposure_page(p, out_dir) for p in paths]
    keys = ["SKY_CHI2_CV", "DRIFT_SOURCE", "DRIFT_APPLIED_KMS", "DRIFT_APPLIED_ERR_KMS", "SKY_SHIFT_TAU_PX",
            "NOISE_FLOOR", "SATURATED_ROWS", "CR_ROWS", "CROSSTALK_APPLIED", "HALO_NEAR"]
    head = "".join(f"<th>{k}</th>" for k in ["exposure", "object", "exptime", "median S/N"] + keys)
    body = ""
    for s in summ:
        cells = (f"<td><a href='{s['product']}.html'>{html.escape(s['product'])}</a></td>"
                 f"<td>{html.escape(s['object'])}</td><td>{_fmt(s['exptime'])}</td><td>{_fmt(s['snr_median'])}</td>")
        cells += "".join(f"<td{_flag(k, s.get(k))}>{_fmt(s.get(k, ''))}</td>" for k in keys)
        body += f"<tr>{cells}</tr>"
    (out_dir / "index.html").write_text(
        f"<html><head><meta charset='utf-8'><title>QC {html.escape(products_dir.name)}</title>{_STYLE}</head><body>"
        f"<h1>QC: {html.escape(str(products_dir))}</h1><p>Marked values are outside the targets: "
        f"{html.escape(str(CRITERIA))}.</p><table><tr>{head}</tr>{body}</table></body></html>")
    return len(summ)


_STYLE = ("<style>body{font-family:sans-serif;margin:16px}table{border-collapse:collapse}"
          "td,th{border:1px solid #ccc;padding:2px 6px;font-size:13px}.bad{background:#f6c8c8}</style>")
