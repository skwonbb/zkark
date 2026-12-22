import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
S = {"arc": ("zkArc (arc)", "#1f5fa8", "o"), "chord": ("Chord", "#8a8a8a", "s")}


def main(out, csv="data/results/tau_k.csv", m=1.0):
    m = float(m)
    t = pd.read_csv(csv)
    ks = [k for k in sorted(t.k.unique()) if k <= 28]
    F = figstyle.apply(1.0)
    fig, ax = plt.subplots(figsize=(figstyle.COL, 1.85))
    plt.subplots_adjust(left=0.14, right=0.97, bottom=0.17, top=0.83)
    for key, col in [("arc", "tau_bound"), ("chord", "tau_chord")]:
        name, c, mk = S[key]
        p = t.pivot(index="k", columns="flight", values=col).loc[ks]
        ax.fill_between(ks, p.min(1), p.max(1), color=c, alpha=0.15, lw=0)
        ax.plot(ks, p.max(1), color=c, lw=1.5, marker=mk, ms=3.2, mec="white", mew=0.5, label=f"{name}, worst flight")
    ax.axhline(m, color=INK, lw=0.8, ls=(0, (4, 2)), label=f"Margin $m$ = {m:g} m")
    ax.axvline(8, color=INK2, lw=0.6, ls=":", label="$k$ = 8 (used)")
    ax.set_yscale("log")
    ax.set_xticks([2] + list(range(4, 29, 4)))
    ax.set_xlim(1, 29)
    ax.set_ylim(0.06, 20)
    ax.set_yticks([0.1, 0.3, 1, 3, 10])
    ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"])
    ax.minorticks_off()
    ax.set_xlabel("Samples per arc (block size $k$)")
    ax.set_ylabel(r"Tolerance $\tau$ (m)")
    figstyle.frame(ax)
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, frameon=False, handlelength=2.2, columnspacing=1.2)
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
