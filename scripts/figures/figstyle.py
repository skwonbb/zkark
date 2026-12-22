import matplotlib.pyplot as plt

COL, TXT = 3.5, 7.16
TICK, LABEL, PANEL, LEGEND, NOTE = 6.5, 7.0, 7.5, 6.8, 6.5
SPINE, GRID_ALPHA = 0.6, 0.25


def apply(scale=1.0):
    s = 1.0 / scale
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "font.size": LABEL * s, "axes.labelsize": LABEL * s, "xtick.labelsize": TICK * s,
        "ytick.labelsize": TICK * s, "legend.fontsize": LEGEND * s,
        "axes.linewidth": SPINE * s, "axes.edgecolor": "black",
        "xtick.major.width": SPINE * s, "ytick.major.width": SPINE * s,
        "xtick.major.size": 2.5 * s, "ytick.major.size": 2.5 * s,
        "grid.linewidth": 0.5 * s, "grid.alpha": GRID_ALPHA, "grid.color": "#b0b0b0",
        "lines.scale_dashes": False,
        "pdf.fonttype": 42,
    })
    return dict(tick=TICK * s, label=LABEL * s, panel=PANEL * s, legend=LEGEND * s, note=NOTE * s)


def frame(ax, grid="both"):
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("black")
    if grid:
        ax.grid(True, axis=grid, which="major")
    ax.set_axisbelow(True)


def panel_label(ax, text, size, y=None, gap=2.0):
    if ax.get_xlabel() and y is None:
        ax.annotate(text, xy=(0.5, 0), xycoords=ax.xaxis.label, xytext=(0, -gap), textcoords="offset points",
                    ha="center", va="top", fontsize=size, fontweight="bold")
    else:
        ax.text(0.5, -0.30 if y is None else y, text, transform=ax.transAxes, ha="center", va="top",
                fontsize=size, fontweight="bold")
