import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import figstyle

OUT = sys.argv[1]
K = 8
D = os.path.join("data", "results", "timing")
STEP_PRIMARY = {int(r[6]) for r in csv.reader(open(os.path.join(D, "runs.csv")))
                if r[1] == "fold_ipa" and r[4] == "8" and r[0] in ("M1", "M2", "M3")}
assert len(STEP_PRIMARY) == 1, STEP_PRIMARY
rows = {}
for line in open(os.path.join(D, "step_breakdown.txt")):
    if line.startswith("BREAKDOWN"):
        _, name, n, tot, b, g, a = line.strip().split(",")
        per = K if name == "fold_step" else int(n)
        rows[name] = dict(arc=int(a) / per, geo=int(g) / per, bind=int(b) / per)
        if name == "fold_step": fs_tot = int(tot)
fs = rows["fold_step"]
AUG_STEP = STEP_PRIMARY.pop() - fs_tot
BARS = [("Groth16\n(monolithic)", rows["groth16"], 0),
        ("Spartan\n(monolithic)", fs, 0),
        ("Spartan\n(folding)", fs, AUG_STEP / K)]
ARC, GEO, BIND, AUG = "#a2d2ff", "#b9e4b0", "#ffafcc", "#ffd6a5"
F = figstyle.apply(1.0)
fig, ax = plt.subplots(figsize=(figstyle.COL, 1.4))
for i, (lbl, r, aug) in enumerate(BARS):
    y = len(BARS) - 1 - i
    x = 0
    for v, c in [(r["arc"], ARC), (r["geo"], GEO), (r["bind"], BIND), (aug, AUG)]:
        if v:
            ax.barh(y, v, left=x, color=c, height=0.66, edgecolor="white", lw=0.8)
        x += v
    ax.text(x + 50, y, f"{x:,.0f}", va="center", fontsize=F["tick"], color="#333")
ax.set_yticks(range(len(BARS)))
ax.set_yticklabels([b[0] for b in BARS][::-1])
ax.set_xlabel("Constraints per sample ($k = 8$, four zones)")
ax.set_xlim(0, 4700)
ax.set_ylim(-0.6, len(BARS) - 0.4)
figstyle.frame(ax, grid="x")
ax.legend(handles=[Patch(color=c, label=l) for c, l in
                   [(ARC, "arc relation"), (GEO, "geofence"), (BIND, "Poseidon binding"), (AUG, "Nova augmentation")]],
          loc="upper center", bbox_to_anchor=(0.36, -0.34), ncol=4, frameon=False, handlelength=1.0,
          handletextpad=0.4, columnspacing=0.8)
fig.savefig(OUT, bbox_inches="tight", pad_inches=0.02)
for k, r in rows.items(): print(k, {a: round(b) for a, b in r.items()})
print("aug/sample", AUG_STEP / K)
