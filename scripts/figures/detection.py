import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely import STRtree, points
from shapely.geometry import LineString, Polygon, box

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "experiments"))
from policies import SC, largest_session
from rq3_summary import FL
from detection_schem import draw as draw_schem
import figstyle

S = {"arc": ("zkArc (arc)", "#1f5fa8", "o", 1.3),
     "chord": ("Chord", "#8a8a8a", "s", 1.1),
     "point": ("Point-wise / Bogdanov", "#2f9a6a", "^", 1.1),
     "lin": ("Lin (AABB)", "#c96f3b", "D", 1.1)}
DODGE = {"point": -0.22, "lin": 0.0, "arc": 0.22}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def load_rq3(d):
    fr = []
    for _, f in FL:
        x = pd.read_csv(os.path.join(d, f"{f}_rq3.csv"))
        y = pd.read_csv(os.path.join(d, f"{f}_rq3_arc.csv"))
        assert (x.kind.values == y.kind.values).all()
        x["arc"] = (y.n_fail > 0).astype(int)
        fr.append(x)
    return pd.concat(fr)


def load_fr(d, m=1.0):
    out = []
    for _, f in FL:
        doc = json.load(open(f"data/sessions/{f}_k8.json"))
        _, pts = largest_session(doc)
        k = doc["k"]
        ends = list(range(k, len(pts) - 1, k)) + [len(pts) - 1]
        starts = [0] + ends[:-1]
        ptree = STRtree(points(pts))
        ctree = STRtree([LineString([pts[a], pts[b]]) for a, b in zip(starts, ends)])
        sw = json.load(open(os.path.join(d, f"{f}_sweep.json")))
        arc = pd.read_csv(os.path.join(d, f"{f}_sweep.csv"))
        for z, nf in zip(sw["zones"], arc.n_fail.values):
            v = np.array(z["verts"], float) / SC
            g = LineString(v) if len(v) == 2 else Polygon(v)
            out.append(dict(C=z["C_target_m"], point=0,
                            lin=int(len(ptree.query(box(*g.bounds), predicate="intersects")) > 0),
                            chord=int(len(ctree.query(g, predicate="dwithin", distance=m)) > 0),
                            arc=int(nf > 0)))
    return pd.DataFrame(out)


def panel(ax, tab, xs, xlabel, ylabel, title, order, labels=None):
    pos = np.arange(len(xs))
    for key in order:
        name, col, mk, lw = S[key]
        ax.plot(pos + DODGE[key], tab[key].values * 100, color=col, lw=lw, marker=mk, ms=3.4, mfc=col, mec="white",
                mew=0.6, label=name, zorder=4 if key == "arc" else 3, clip_on=False)
    ax.set_xticks(pos)
    ax.set_xticklabels(labels or [f"{x:g}" for x in xs])
    ax.set_xlim(-0.45, len(xs) - 0.55)
    ax.set_ylim(-3, 103)
    ax.set_yticks([0, 25, 50, 75, 100])
    figstyle.frame(ax)
    ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    figstyle.panel_label(ax, title, figstyle.PANEL)


def main(out, d="data/rq3", dsw="data/policies/sweep"):
    df = load_rq3(d)
    fr = load_fr(dsw)
    M = ["point", "lin", "chord", "arc"]
    figstyle.apply(1.0)
    fig, ax2 = plt.subplots(2, 4, figsize=(7.16, 2.45), gridspec_kw=dict(height_ratios=[0.72, 0.78]))
    plt.subplots_adjust(left=0.06, right=0.975, bottom=0.265, top=0.89, wspace=0.55, hspace=0.05)
    draw_schem(ax2[0], titles=False)
    axs = ax2[1]
    order = ["point", "lin", "arc"]
    for ax, typ, ttl in [(axs[0], "bar", "(a) Oblique barrier"), (axs[1], "axb", "(b) Axis-aligned barrier")]:
        t = df[df.type == typ].groupby("param")[M].mean()
        panel(ax, t, t.index.values, "Barrier width $w$ (m)", "Rejected zones (%)", ttl, order,
              labels=[("" if x in (0.25, 10) else f"{x:g}".replace("0.", ".") if x < 1 else f"{x:g}")
                      for x in t.index.values])
    t = df[df.type == "int"].groupby("param")[M].mean()
    panel(axs[2], t, t.index.values, "Intrusion depth $d$ (m)", "Rejected zones (%)", "(c) Intruding zone", order,
          labels=[f"{x:g}".replace("0.", ".") if x < 1 else f"{x:g}" for x in t.index.values])
    keep = [0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 4.0, 5.0]
    t = fr[fr.C.isin(keep)].groupby("C")[M].mean()
    panel(axs[3], t, t.index.values, "Clearance $C$ (m)", "Rejected zones (%)", "(d) Non-violating zone", order,
          labels=[f"{x:g}" if x in (0.5, 1.0, 1.5, 2.0, 3.0, 5.0) else "" for x in t.index.values])
    mi = list(t.index.values).index(1.0)
    axs[3].axvline(mi, color="#b2382f", lw=1.0, ls=(0, (4, 2)), zorder=2, label="Margin $m$ = 1 m")
    h, l = axs[0].get_legend_handles_labels()
    h3, l3 = axs[3].get_legend_handles_labels()
    h, l = h + [h3[l3.index("Margin $m$ = 1 m")]], l + ["Margin $m$ = 1 m"]
    fig.legend(h[-2::-1] + h[-1:], l[-2::-1] + l[-1:], loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.53, 1.0), handlelength=2.2, columnspacing=2.4)
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
