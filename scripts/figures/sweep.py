import csv, os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
plt.rcParams["lines.scale_dashes"] = False
from matplotlib.lines import Line2D
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join("data", "results", "timing")
OUT = sys.argv[1]
RAM_MB = 32 * 1024

STYLE = {
    "groth16":     dict(c="#e6194B", ls=(0, (9, 3)), nofold=True,  lw=3.0, z=1, lbl="Groth16 (monolithic)"),
    "mono_ipa_zk": dict(c="#f58231", ls=(0, (8, 3, 2, 3)), nofold=True,  lw=1.2, z=3, lbl="Spartan-IPA (monolithic)"),
    "mono_kzg_zk": dict(c="#9A6324", ls=(0, (2.5, 2.5)), nofold=True,  lw=2.0, z=2, lbl="Spartan-KZG (monolithic)"),
    "fold_kzg":    dict(c="#2d9bff", ls="-",  nofold=False, lw=4.4, z=2, lbl="Spartan-KZG (folding)"),
    "fold_ipa":    dict(c="#3cb44b", ls="-",  nofold=False, lw=1.9, z=4, lbl="Spartan-IPA (folding)"),
}
ORDER = ["groth16", "mono_ipa_zk", "mono_kzg_zk", "fold_ipa", "fold_kzg"]

pts = {k: {} for k in STYLE}
other = {k: {} for k in STYLE}
LINE_FLIGHT = "fw_63min_52bdbc.ulg"
for r in csv.reader(open(os.path.join(D, "runs.csv"))):
    be = r[1]
    if be.startswith("fold"):
        if r[0] in ("M4", "M6"):
            continue
        (pts if r[2] == LINE_FLIGHT else other)[be][int(r[3])] = dict(mem=float(r[16]), prove=(int(r[9]) + int(r[10])) / 1e3,
                                  ver=float(r[11]), proof=int(r[12]), setup=int(r[8]) / 1e3,
                                  pk=int(r[13]) / 1e6, vk=int(r[15]) / 1e3, cons=int(r[6]))
    elif be in STYLE:
        pts[be][int(r[4])] = dict(mem=float(r[11]), prove=int(r[7]) / 1e3, ver=float(r[9]), proof=int(r[10]),
                                  setup=int(r[6]) / 1e3, cons=int(r[5]))
for r in csv.reader(open(os.path.join(D, "mono_keys.csv"))):
    pts[r[1]][int(r[4])].update(pk=int(r[7]) / 1e6, vk=int(r[8]) / 1e3)
for line in open(os.path.join(D, "groth16.txt")):
    g = lambda p: float(re.search(p, line).group(1))
    pts["groth16"][int(g(r"N=(\d+)"))] = dict(mem=g(r"peak (\d+) MB"), prove=g(r"prove (\d+) ms") / 1e3,
                                              ver=g(r"verify ([\d.]+) ms"), proof=g(r"proof (\d+) B"),
                                              setup=g(r"setup (\d+) ms") / 1e3, pk=g(r"pk ([\d.]+) MB"),
                                              vk=g(r"vk (\d+) B") / 1e3, cons=g(r"constraints=(\d+)"))

_F = figstyle.apply(figstyle.TXT / 15.6)
TITLE, TICK, LAB, LEG = _F["panel"], _F["tick"], _F["label"], _F["legend"]

def panel(a, col, tag, ylabel, hline=None, hlabel=None):
    for mode in ORDER:
        s = STYLE[mode]
        xs = sorted(pts[mode])
        ys = [pts[mode][n][col] for n in xs]
        a.plot(xs, ys, color=s["c"], ls=s["ls"], lw=s["lw"], zorder=s["z"], label=s["lbl"])
        if s["nofold"]:
            a.plot([xs[-1]], [ys[-1]], marker="x", color=s["c"], ms=10, mew=2.6, ls="none",
                   zorder=5 + s["z"])
    if hline:
        a.axhline(hline, color="red", ls=":", lw=1.8)
        a.axhspan(hline, 1e12, color="red", alpha=0.06)
        a.text(0.03, hline * 1.4, hlabel, transform=a.get_yaxis_transform(),
               ha="left", va="bottom", color="red", fontsize=TICK, fontweight="700")
    a.set_xscale("log", base=2)
    a.set_yscale("log")
    a.set_xticks([2**5, 2**7, 2**9, 2**11, 2**13, 2**15])
    a.set_xlabel("Number of samples $N$", fontsize=LAB)
    a.set_ylabel(ylabel, fontsize=LAB, labelpad=1)
    figstyle.frame(a)
    a.tick_params(labelsize=TICK)
    a.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=20))
    a.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    figstyle.panel_label(a, tag, TITLE, gap=3)

fig, ax = plt.subplots(2, 4, figsize=(15.6, 7.0))
panel(ax[0, 0], "mem",   "(a) Peak memory (MB)",    "MB", hline=RAM_MB, hlabel="32 GB RAM")
ax[0, 0].set_ylim(60, 3e5)
panel(ax[0, 1], "prove", "(b) Prove time (s)",      "s")
panel(ax[0, 2], "ver",   "(c) Verify time (ms)",    "ms")
panel(ax[0, 3], "proof", "(d) Proof size (bytes)",  "bytes")
ax[0, 3].set_ylim(60, 3e4)
panel(ax[1, 0], "setup", "(e) Setup time (s)",      "s")
panel(ax[1, 1], "pk",    "(f) Proving key (MB)",    "MB")
ax[1, 1].set_ylim(8, 3e3)
panel(ax[1, 2], "vk",    "(g) Verifying key (KB)",  "KB")
ax[1, 2].set_yticks([1e0, 1e2, 1e4, 1e6])
panel(ax[1, 3], "cons",  "(h) Constraints",         "constraints")
ax[1, 3].set_ylim(8e3, 1.2e7)

handles = [Line2D([], [], color=STYLE[m]["c"], ls=STYLE[m]["ls"],
                  lw=min(STYLE[m]["lw"], 4.0), label=STYLE[m]["lbl"])
           for m in ORDER]
fig.tight_layout(rect=[0, 0.06, 1, 1], h_pad=0.8, w_pad=0.1)
fig.legend(handles=handles, loc="lower center", ncol=5, handlelength=2.6, columnspacing=1.2, fontsize=LEG, frameon=False,
           bbox_to_anchor=(0.5, 0.0))
fig.savefig(OUT, bbox_inches="tight", pad_inches=0.03)
print("saved", OUT)
