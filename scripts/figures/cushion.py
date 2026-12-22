import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as ml
from matplotlib.patches import Patch

import sys
OUT = sys.argv[1] if len(sys.argv) > 1 else "cushion_rev.pdf"
L = 1.0
M = 0.12
TAU = 0.07
cases = [(r"(a) $\varphi$ = 90°", np.radians(90)),
         (r"(b) $\varphi$ = 180° (sharp)", np.radians(180))]
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle
_F = figstyle.apply(figstyle.COL / 7.4)
PTITLE, INLINE, LEG = _F["panel"], 12.5, 13.5

fig, axes = plt.subplots(2, 1, figsize=(7.4, 5.8), gridspec_kw={"height_ratios": [0.66, 1]})

for ax, (title, phi) in zip(axes, cases):
    R = L / phi
    sig = R * (1 - np.cos(phi / 2)); S = L * phi / 8; dsag = S - sig
    chord = 2 * R * np.sin(phi / 2)
    a = np.linspace(-np.pi / 2 - phi / 2, -np.pi / 2 + phi / 2, 400)
    X = R * np.cos(a); Y = R * np.cos(phi / 2) + R * np.sin(a)
    xw = X.max()
    yA = -sig
    yT = -(sig + M)
    yZ = -(sig + M + dsag)
    ax.axhspan(yA, 0, color="#dce9ff", alpha=0.7, zorder=0)
    ax.axhspan(yT, yA, color="#a2d2ff", alpha=0.7, zorder=0)
    ax.axhspan(yZ, yT, color="#e6d4fc", alpha=0.9, zorder=0)
    ax.axhline(yZ, color="#c1121f", lw=1.6, zorder=2)
    ax.plot([X[0], X[-1]], [0, 0], "--", color="0.45", lw=1.3, zorder=3)
    ax.plot(X, Y, "-", color="#2d9bff", lw=3, zorder=5)
    gt = Y - TAU * np.exp(-((X) / (xw * 0.6)) ** 2)
    ax.plot(X, gt, "-", color="0.4", lw=2.2, zorder=4)
    ax.plot([X[0], X[-1]], [0, 0], "o", color="#c00000", ms=9, mec="#8a0000", mew=0.9, zorder=6)
    ax.text(0, 0.02, f"chord = {chord:.2f}", ha="center", va="bottom", fontsize=INLINE, color="#1a6b1a", fontweight="700")
    ax.annotate("", (0, -(sig + TAU)), (0, yA), arrowprops=dict(arrowstyle="<->", color="#333", lw=1.6), zorder=7)
    ax.text(0.02, -(sig + TAU / 2), r"$\tau\leq m$", fontsize=INLINE - 1, color="#222", fontweight="700",
            va="center", ha="left", zorder=7,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    xE = xw + 0.03; xLab = xw + 0.1
    def rlab(y0, y1, txt, c, ytext=None):
        ym = (y0 + y1) / 2
        yt = ym if ytext is None else ytext
        ax.plot([xE, xLab], [ym, yt], "-", color=c, lw=0.8, alpha=0.6, zorder=6, clip_on=False)
        ax.text(xLab + 0.02, yt, txt, fontsize=INLINE - 1, color=c, fontweight="700", va="center", ha="left", clip_on=False)
    rlab(0, yA, f"σ = {sig:.2f}", "#1560a8")
    rlab(yA, yT, f"m = {M:.2f}  (tube)", "#1a6bb0")
    rlab(yT, yZ, f"S − σ = {dsag:.2f}", "#7c3aed", ytext=(yZ - 0.09 if dsag < 0.03 else None))
    xC = xw + 0.58
    ax.annotate("", (xC, 0), (xC, yZ), arrowprops=dict(arrowstyle="<->", color="#c92a2a", lw=2), zorder=6, clip_on=False)
    ax.text(xC + 0.03, yZ / 2, f"clearance\nS+m = {S + M:.2f}", fontsize=INLINE - 1, color="#c92a2a", fontweight="700", va="center", clip_on=False)
    xL = -xw - 0.07
    ax.plot([xL, xL], [0, yA], "-", color="#333", lw=4, zorder=6, clip_on=False)
    ax.plot([xL, xL], [yT, yZ], "-", color="#333", lw=4, zorder=6, clip_on=False)
    for yt in (0, yA, yT, yZ):
        ax.plot([xL - 0.022, xL + 0.022], [yt, yt], "-", color="#333", lw=1.2, zorder=6, clip_on=False)
    ax.text(xL - 0.055, yZ / 2, f"S = {S:.2f}", rotation=90, va="center", ha="center", fontsize=INLINE, fontweight="700", color="#333", clip_on=False)
    ax.set_aspect("equal")
    ax.set_xlim(-xw - 0.42, xw + 1.12); ax.set_ylim(yZ - 0.05, 0.1)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=PTITLE, fontweight="bold")

h = [ml.Line2D([], [], color="#2d9bff", lw=2.6, label="arc"),
     ml.Line2D([], [], color="0.4", lw=2, label="flown path"),
     Patch(facecolor="#a2d2ff", alpha=0.8, label="reconstruction tube (radius $m$)"),
     ml.Line2D([], [], ls="--", color="0.45", label="chord"),
     ml.Line2D([], [], marker="o", color="w", mfc="#c00000", mec="#8a0000", ms=8, label="arc endpoints (samples)"),
     ml.Line2D([], [], color="#c1121f", lw=2.2, label="geofence boundary")]
fig.legend(handles=h, loc="lower center", ncol=3, fontsize=LEG, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=[0, 0.02, 1, 1])
fig.savefig(OUT, bbox_inches="tight", pad_inches=0.02)
print("saved", OUT)
