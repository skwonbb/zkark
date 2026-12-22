import json
import sys

import numpy as np
from shapely import STRtree, points
from shapely.geometry import LineString, Polygon, box

from policies import SC, irregular, largest_session, local_dir, place_trace

W_LIST = [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]
D_LIST = [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]
BAR_LEN = 60.0


def rect(c, d, ln, w):
    n = np.array([-d[1], d[0]])
    if w == 0:
        return np.array([c - d * ln / 2, c + d * ln / 2])
    return np.array([c - d * ln / 2 - n * w / 2, c + d * ln / 2 - n * w / 2, c + d * ln / 2 + n * w / 2, c - d * ln / 2 + n * w / 2])


def main(src, out_json, out_csv, seed=1, nplace=300, m=1.0):
    seed, nplace, m = int(seed), int(nplace), float(m)
    doc = json.load(open(src))
    si, pts = largest_session(doc)
    k = doc["k"]
    path = LineString(pts)
    D = float(np.hypot(*(pts.max(0) - pts.min(0))))
    cum = np.r_[0, np.cumsum(np.hypot(*np.diff(pts, axis=0).T))]
    rng = np.random.default_rng(seed)
    ptree = STRtree(points(pts))
    ends = list(range(k, len(pts) - 1, k)) + [len(pts) - 1]
    starts = [0] + ends[:-1]
    chords = [LineString([pts[a], pts[b]]) for a, b in zip(starts, ends)]
    ctree = STRtree(chords)
    hit = lambda geom: len(ptree.query(geom, predicate="intersects")) > 0

    def on_path(s):
        i = int(np.clip(np.searchsorted(cum, s) - 1, 0, len(pts) - 2))
        t = (s - cum[i]) / max(cum[i + 1] - cum[i], 1e-12)
        return pts[i] + t * (pts[i + 1] - pts[i]), i

    zones, rows, redraw = [], [], [0]

    def judge(kind, typ, param, v):
        g = LineString(v) if len(v) == 2 else Polygon(v)
        assert path.intersects(g), kind
        point = hit(g)
        lin = hit(box(*g.bounds))
        tris = [Polygon([v[0], v[j], v[j + 1]]) for j in range(1, len(v) - 1)] if len(v) > 2 else [g]
        bog = any(hit(t) for t in tris)
        chord = len(ctree.query(g, predicate="dwithin", distance=m)) > 0
        vq = [[int(round(x * SC)), int(round(y * SC))] for x, y in v]
        zones.append({"kind": kind, "verts": vq})
        rows.append(f"{kind},{typ},{param},{int(point)},{int(lin)},{int(bog)},{int(chord)}")

    for pi in range(nplace):
        while True:
            c, i = on_path(rng.uniform(0, cum[-1]))
            u = local_dir(pts, i)
            if u is not None:
                break
        ang = np.radians(rng.uniform(20, 160)) * (1 if rng.random() < 0.5 else -1)
        d = np.array([u[0] * np.cos(ang) - u[1] * np.sin(ang), u[0] * np.sin(ang) + u[1] * np.cos(ang)])
        da = np.array([1.0, 0.0]) if abs(u[0]) < abs(u[1]) else np.array([0.0, 1.0])
        for w in W_LIST:
            judge(f"bar{pi:03d}_w{w}", "bar", w, rect(c, d, BAR_LEN, w))
            judge(f"axb{pi:03d}_w{w}", "axb", w, rect(c, da, BAR_LEN, w))
        while True:
            while True:
                c2, i2 = on_path(rng.uniform(0, cum[-1]))
                u2 = local_dir(pts, i2)
                if u2 is not None:
                    break
            nrm = np.array([-u2[1], u2[0]]) * (1 if rng.random() < 0.5 else -1)
            shp = irregular(rng, int(rng.integers(4, 9)), float(rng.uniform(30, 150)), rng.uniform(0.5, 1.0))
            shp[:, 0] -= shp[np.argmin(shp[:, 1]), 0]
            v0 = place_trace(path, shp, c2, u2, nrm, 0.0, D)
            if all(path.intersects(Polygon(v0 - nrm * dd)) for dd in D_LIST):
                break
            redraw[0] += 1
        for dd in D_LIST:
            judge(f"int{pi:03d}_d{dd}", "int", dd, v0 - nrm * dd)
        if pi % 50 == 49:
            print(f"  {doc['flight']}: {pi + 1}/{nplace}", flush=True)
    json.dump({"flight": doc["flight"], "session": si, "policy": "rq3", "seed": seed, "zones": zones}, open(out_json, "w"))
    with open(out_csv, "w") as f:
        f.write("kind,type,param,point,lin,bogdanov,chord\n" + "\n".join(rows) + "\n")
    print(f"{doc['flight']}: {len(zones)} zones (all violations of the recorded path), int redraws {redraw[0]}")


if __name__ == "__main__":
    main(*sys.argv[1:])
