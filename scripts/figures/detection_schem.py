import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as PPoly, Rectangle

INK, PATH, ZONE, ZEDGE, LIN = "#191919", "#1f5fa8", "#f3c9c3", "#b2382f", "#c96f3b"


def path_xy(n=200):
    x = np.linspace(0, 10, n)
    return x, 1.0 + 0.35 * np.sin(x / 10 * np.pi * 1.2)


def dim(ax, p, q, lab, off, col=INK):
    ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="|-|,widthA=0.18,widthB=0.18", lw=0.6, color=col,
                                                    shrinkA=0, shrinkB=0), zorder=5)
    mid = (np.asarray(p, float) + np.asarray(q, float)) / 2 + np.asarray(off, float)
    ax.text(*mid, lab, fontsize=7, color=col, ha="center", va="center", zorder=5)


def base(ax, title=None):
    x, y = path_xy()
    ax.plot(x, y, color=PATH, lw=1.7, zorder=3)
    xs = np.arange(1.0, 10, 2.0)
    ax.plot(xs, 1.0 + 0.35 * np.sin(xs / 10 * np.pi * 1.2), "o", color=INK, ms=3.4, mec="white", mew=0.5, zorder=4)
    ax.set_xlim(2.6, 9.6)
    ax.set_ylim(-0.2, 3.05)
    ax.set_aspect("equal")
    ax.set_xticks([]), ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("black"), sp.set_linewidth(0.6)
    if title:
        ax.text(0.5, -0.06, title, transform=ax.transAxes, ha="center", va="top", fontsize=8.5, color=INK)
    return xs


def bar(ax, c, ang, ln, w):
    d = np.array([np.cos(ang), np.sin(ang)])
    n = np.array([-d[1], d[0]])
    v = np.array([c + d * ln / 2 + n * w / 2, c - d * ln / 2 + n * w / 2,
                  c - d * ln / 2 - n * w / 2, c + d * ln / 2 - n * w / 2])
    ax.add_patch(PPoly(v, fc=ZONE, ec=ZEDGE, lw=1.0, zorder=2))
    return v


def draw(axs, titles=True):
    x, y = path_xy()
    yc = lambda t: 1.0 + 0.35 * np.sin(t / 10 * np.pi * 1.2)
    T = ["(a) Oblique barrier", "(b) Axis-aligned barrier", "(c) Intruding zone", "(d) Non-violating zone"]
    T = T if titles else [None] * 4

    base(axs[0], T[0])
    ang, ln, w = np.deg2rad(55), 2.6, 0.55
    c = np.array([6.0, yc(6.0)])
    v = bar(axs[0], c, ang, ln, w)
    lo, hi = v.min(0), v.max(0)
    axs[0].add_patch(Rectangle(lo, *(hi - lo), fill=False, ec=LIN, lw=0.8, ls=(0, (3, 2)), zorder=1))
    u = np.array([np.cos(ang), np.sin(ang)])
    n = np.array([-u[1], u[0]])
    e = c + u * (ln / 2 + 0.3)
    dim(axs[0], e + n * w / 2, e - n * w / 2, "$w$", u * 0.05 + np.array([0.5, 0.0]))

    base(axs[1], T[1])
    c = np.array([6.0, yc(6.0)])
    bar(axs[1], c, np.pi / 2, 2.2, w)
    e = c + np.array([0, 1.1 + 0.25])
    dim(axs[1], e - np.array([w / 2, 0]), e + np.array([w / 2, 0]), "$w$", (0.7, 0.0))

    base(axs[2], T[2])
    tx, d = 6.0, 0.8
    tip = np.array([tx, yc(tx) - d])
    poly = np.array([tip, [tx + 1.6, yc(tx) + 0.9], [tx + 0.7, yc(tx) + 1.4], [tx - 1.5, yc(tx) + 1.2],
                     [tx - 0.6, yc(tx) + 0.35]])
    axs[2].add_patch(PPoly(poly, fc=ZONE, ec=ZEDGE, lw=1.0, zorder=2))
    axs[2].plot([tx - 0.65, tx + 0.05], [tip[1]] * 2, color=INK, lw=0.4, zorder=4)
    dim(axs[2], (tx - 0.55, yc(tx - 0.55)), (tx - 0.55, tip[1]), "$d$", (-0.35, -0.15))

    base(axs[3], T[3])
    m, C = 0.5, 0.9
    axs[3].fill_between(x, y - m, y + m, color=PATH, alpha=0.13, lw=0, zorder=1)
    tx = 6.0
    top = np.array([tx, yc(tx) + C])
    poly = np.array([top, [tx + 1.9, yc(tx) + 1.2], [tx + 0.6, yc(tx) + 1.5], [tx - 1.6, yc(tx) + 1.4],
                     [tx - 1.5, yc(tx) + 1.05]])
    axs[3].add_patch(PPoly(poly, fc=ZONE, ec=ZEDGE, lw=1.0, zorder=2))
    dim(axs[3], (tx, yc(tx)), top, "$C$", (0.38, 0.0))


def main(out):
    fig, axs = plt.subplots(1, 4, figsize=(7.16, 1.15))
    plt.subplots_adjust(left=0.01, right=0.99, bottom=0.16, top=1.0, wspace=0.08)
    draw(axs)
    fig.savefig(out, dpi=300)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
