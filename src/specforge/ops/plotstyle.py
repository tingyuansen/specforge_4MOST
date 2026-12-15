"""Plot style of the figures of this package, and the spectral features that the figures label.

``STYLE`` holds Matplotlib rc values: a serif font, a heavy frame, and ticks
that point inward on the four sides, with minor ticks. Use it for one figure
with ``matplotlib.rc_context(STYLE)`` and a :class:`matplotlib.figure.Figure`:
library code must not change the global state of Matplotlib.
"""

# Okabe-Ito colors: they stay distinct for readers with a color vision deficiency. Black is the first spectrum.
COLORS = ("black", "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")

STYLE = {
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Bitstream Vera Serif", "Times New Roman", "Times", "serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 13,
    "axes.linewidth": 2.0,
    "axes.labelsize": 17,
    "axes.titlesize": 14,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.major.size": 9,
    "ytick.major.size": 9,
    "xtick.minor.size": 4.5,
    "ytick.minor.size": 4.5,
    "xtick.major.width": 1.8,
    "ytick.major.width": 1.8,
    "xtick.minor.width": 1.3,
    "ytick.minor.width": 1.3,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "xtick.major.pad": 6,
    "lines.linewidth": 0.8,
    "legend.frameon": False,
    "legend.fontsize": 11,
    "savefig.dpi": 150,
    "axes.prop_cycle": "cycler('color', [" + ", ".join(f"'{c.lstrip('#')}'" for c in COLORS) + "])",
}

_SIZES = ("font.size", "axes.linewidth", "axes.labelsize", "axes.titlesize", "xtick.major.size", "ytick.major.size",
          "xtick.minor.size", "ytick.minor.size", "xtick.major.width", "ytick.major.width", "xtick.minor.width",
          "ytick.minor.width", "xtick.labelsize", "ytick.labelsize", "xtick.major.pad", "legend.fontsize")


def scaled(factor):
    """Return ``STYLE`` with its fonts, ticks and frame multiplied by ``factor``: for a figure with small panels."""
    return {key: value * factor if key in _SIZES else value for key, value in STYLE.items()}

# Spectral features for the labels of a figure: (vacuum wavelength in Angstrom, label in Matplotlib math text).
# An empty label gives a line only (the second line of a pair with one label).
FEATURES = (
    (3934.78, "Ca II K, H"), (3969.59, ""), (4102.89, r"H$\delta$"), (4227.92, "Ca I"), (4341.69, r"H$\gamma$"),
    (4862.69, r"H$\beta$"), (5174.13, "Mg b"), (5894.57, "Na D"), (6564.61, r"H$\alpha$"), (6709.6, "Li I"),
    (6880.0, r"O$_2$"), (7620.0, r"O$_2$"), (8500.36, ""), (8544.44, "Ca II"), (8664.52, ""),
)


def label_features(ax, wave_range, features=FEATURES, fontsize=12):
    """Mark the features inside ``wave_range`` on ``ax``: a dotted line and a label at the top of the panel."""
    lo, hi = wave_range
    edge = 0.04 * (hi - lo)  # a label near an end of the panel stays inside the frame
    for wave, label in features:
        if lo < wave < hi:
            ax.axvline(wave, color="0.55", ls=":", lw=1.2, zorder=0)
            if not label:
                continue
            ha = "left" if wave < lo + edge else "right" if wave > hi - edge else "center"
            ax.text(wave, 0.975, label, transform=ax.get_xaxis_transform(), ha=ha, va="top",
                    fontsize=fontsize, bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.85))
