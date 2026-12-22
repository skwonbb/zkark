import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as ml
from matplotlib.patches import Patch, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans", "font.size": 7})
OUT = sys.argv[1] if len(sys.argv) > 1 else "tau_budget.pdf"
ARC, TUBE, SMP, PATH = "#0070C0", "#a9d8f5", "#c00000", "0.35"
M, TAU, RHO, BUL = 2.2, 1.7, 0.45, 0.65
x = np.linspace(-1.0, 11.0, 800)
yarc = lambda t: -0.012 * (t - 5) ** 2
Y = yarc(x)

XL, YL = (-0.3, 11.0), (-1.45, 2.2 + 0.25)
FW = 3.5; AH = FW * (YL[1] - YL[0]) / (XL[1] - XL[0]); LG = 0.2
fig = plt.figure(figsize=(FW, AH + LG)); ax = fig.add_axes([0, 0, 1, AH / (AH + LG)])
ax.fill_between(x, Y - M, Y + M, color=TUBE, alpha=0.55, lw=0, zorder=0)
for s_ in (1, -1):
    ax.plot(x, Y + s_ * M, "-", color="#5aa9dd", lw=0.6, zorder=1)
    ax.plot(x, Y + s_ * TAU, "--", color="#1560a8", lw=0.7, zorder=1)
ax.plot(x, Y, "-", color=ARC, lw=1.8, zorder=3)

xs = [1.7, 8.1]
q = [(t, yarc(t)) for t in xs]
P = [(q[0][0] + RHO, q[0][1] + RHO), (q[1][0] - RHO, q[1][1] + RHO)]
for (cx, cy) in q:
    ax.add_patch(Rectangle((cx - RHO, cy - RHO), 2 * RHO, 2 * RHO, fill=False, ls=(0, (2, 1.5)), lw=0.6,
                           ec="#8a0000", zorder=4))
    ax.plot(cx, cy, "o", ms=2.2, color=ARC, zorder=5)
(x0, y0), (x1, y1) = P
u = np.linspace(0, 1, 200)
segx, segy = x0 + (x1 - x0) * u, y0 + (y1 - y0) * u
bul = 4 * BUL * u * (1 - u)
px, py = segx, segy + bul
lx = np.linspace(-1.0, x0, 60); ly = y0 + (lx - x0) * 0.25 - 0.08 * (lx - x0) ** 2
rx = np.linspace(x1, 11.0, 60); ry = y1 + (rx - x1) * (-0.25) - 0.08 * (rx - x1) ** 2
ax.plot(np.r_[lx, px, rx], np.r_[ly, py, ry], ":", color=PATH, lw=1.4, zorder=4)
ax.plot([x0, x1], [y0, y1], "-", color="0.55", lw=0.6, zorder=4)
for (sx, sy) in P:
    ax.plot(sx, sy, "o", color=SMP, ms=4.2, mec="#8a0000", mew=0.6, zorder=6)
ax.text(x0 - 0.15, y0 + 0.35, r"$p_i$", ha="right", va="bottom", fontsize=7, color=SMP, fontweight="bold")
ax.text(x1 + 0.15, y1 + 0.35, r"$p_{i+1}$", ha="left", va="bottom", fontsize=7, color=SMP, fontweight="bold")

AR = dict(arrowstyle="<->", lw=0.7, shrinkA=0, shrinkB=0, mutation_scale=5)
ax.annotate("", P[1], q[1], arrowprops=dict(AR, color="#8a0000"), zorder=7)
ax.text(q[1][0] + 0.55, q[1][1] - 0.75, r"$\sqrt{2}\rho$", fontsize=7, color="#8a0000", ha="left", va="center")
ax.text(q[0][0], q[0][1] - RHO - 0.15, r"$\rho$ per axis", fontsize=6, color="#8a0000", ha="center", va="top")
xm = (x0 + x1) / 2; ym = (y0 + y1) / 2
ax.annotate("", (xm, ym + BUL), (xm, ym), arrowprops=dict(AR, color="0.2"), zorder=7)
ax.text(xm + 0.2, ym + BUL / 2, r"$\leq a_{\max}G_{\max}^2/8$", fontsize=6.5, color="0.15", ha="left", va="center", zorder=8,
        bbox=dict(boxstyle="square,pad=0.08", fc="#cfe9fa", ec="none"))
ax.text(xm, yarc(xm) - 0.3, r"gap $\leq G_{\max}$", fontsize=6, color="0.3", ha="center", va="top")
xr = 9.7
ax.annotate("", (xr, yarc(xr) + TAU), (xr, yarc(xr)), arrowprops=dict(AR, color="#1560a8"), zorder=7)
ax.text(xr - 0.12, yarc(xr) + TAU * 0.6, r"$\tau$", fontsize=7.5, color="#1560a8", ha="right", va="center", fontweight="bold")
xr2 = 10.3
ax.annotate("", (xr2, yarc(xr2) + M), (xr2, yarc(xr2)), arrowprops=dict(AR, color="#1a5e8a"), zorder=7)
ax.text(xr2 + 0.12, yarc(xr2) + M * 0.6, r"$m$", fontsize=7.5, color="#1a5e8a", ha="left", va="center", fontweight="bold")
ax.text(5.0, -0.92, r"$\tau=\sqrt{2}\rho+a_{\max}G_{\max}^2/8+\varepsilon_{\mathrm{fp}}\ \leq\ m$",
        fontsize=7.5, ha="center", va="top", color="#111")

ax.set_xlim(*XL); ax.set_ylim(*YL)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_visible(False)
h = [ml.Line2D([], [], color=ARC, lw=1.8, label="arc"),
     ml.Line2D([], [], ls=":", color=PATH, lw=1.4, label="flown path"),
     ml.Line2D([], [], marker="o", ls="", color=SMP, mec="#8a0000", ms=4, label="recorded sample"),
     Patch(facecolor=TUBE, alpha=0.55, edgecolor="#5aa9dd", lw=0.6, label="tube (radius $m$)"),
     ml.Line2D([], [], ls="--", color="#1560a8", lw=0.7, label=r"$\tau$ band")]
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 1.0), bbox_transform=fig.transFigure, ncol=5, fontsize=6.0, frameon=False,
          columnspacing=0.7, handlelength=1.4, handletextpad=0.3)
fig.savefig(OUT, bbox_inches="tight", pad_inches=0.02)
print("saved", OUT)
