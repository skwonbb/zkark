import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle

SCALE = 1 << 16
N = 1024
CELL_F = 402
HALF_F = 201

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
MM_INT, MM_SLOPE = 2.25e-5, 2.717e-3


def lookup_slope():
    sc, pi_f, ulp = SCALE, 205887, 1.0 / SCALE
    th = np.arange(-pi_f, pi_f + 1)
    it = ((th + HALF_F) // CELL_F) % N
    c = np.round(np.cos(2 * np.pi * it / N) * sc); s = np.round(np.sin(2 * np.pi * it / N) * sc)
    e_cs = np.max(np.hypot(c / sc - np.cos(th / sc), s / sc - np.sin(th / sc)))
    ip = (th + HALF_F) // CELL_F
    p, x = ip * CELL_F / sc, th / sc
    with np.errstate(all="ignore"):
        a = np.round(np.where(ip == 0, 1.0, np.sin(p) / p) * sc); b = np.round(np.where(ip == 0, 0.0, (1 - np.cos(p)) / p) * sc)
        ae = np.where(x == 0, 1.0, np.sin(x) / x); be = np.where(x == 0, 0.0, (1 - np.cos(x)) / x)
    e_ab = np.max(np.hypot(a / sc - ae, b / sc - be)); n_ab = np.max(np.hypot(a, b) / sc)
    e_v = np.sqrt(2) * ulp + e_cs * n_ab + e_ab
    print(f"lookup: E_cs {e_cs:.3e} E_ab {e_ab:.3e} N_ab {n_ab:.6f} slope {2 * e_v:.3e} (x{2 * e_v / MM_SLOPE:.2f} minimax)")
    return 2 * e_v


def main(out, csv="data/results/tau_k.csv"):
    t = pd.read_csv(csv)
    t["L"] = (t.eps_bound - MM_INT) / MM_SLOPE
    t["eps_lk"] = MM_INT + lookup_slope() * t.L
    ks = [k for k in sorted(t.k.unique()) if k <= 28]
    F = figstyle.apply(0.9)
    fig, ax = plt.subplots(figsize=(figstyle.COL, 2.05))
    plt.subplots_adjust(left=0.15, right=0.97, bottom=0.22, top=0.84)
    for col, name, c, mk in [("eps_lk", "Lookup (0.35° grid)", "#c0392b", "s"),
                             ("eps_bound", "Minimax (zkArc)", "#1f5fa8", "o")]:
        p = t.pivot(index="k", columns="flight", values=col).loc[ks] * 100
        ax.fill_between(ks, p.min(axis=1), p.max(axis=1), color=c, alpha=0.15, lw=0)
        ax.plot(ks, p.max(axis=1), color=c, lw=1.5, marker=mk, ms=3.2, mec="white", mew=0.5, label=name)
    ax.axvline(8, color=INK2, lw=0.6, ls=":", label="$k$ = 8 (used)")
    ax.set_yscale("log")
    ax.set_xticks([2] + list(range(4, 29, 4)))
    ax.set_xlim(1, 29)
    ax.set_ylim(0.5, 100)
    ax.set_yticks([1, 10, 100])
    ax.set_yticklabels(["1", "10", "100"])
    ax.minorticks_off()
    ax.set_xlabel("Samples per arc (block size $k$)")
    ax.set_ylabel(r"Worst-case error $\varepsilon_{\mathrm{fp}}$ (cm)")
    figstyle.frame(ax)
    h, l = ax.get_legend_handles_labels()
    ax.legend([h[1], h[0], h[2]], [l[1], l[0], l[2]], loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, frameon=False,
              handlelength=1.6, handletextpad=0.4, columnspacing=0.8)
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
