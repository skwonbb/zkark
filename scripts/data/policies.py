import json
import sys

import numpy as np
from shapely.geometry import LineString, Polygon

SC = 65536.0


def largest_session(doc):
    s = max(doc["sessions"], key=lambda s: len(s["rest"]))
    pts = np.array([[s["s0"][1], s["s0"][2]]] + [[r[1], r[2]] for r in s["rest"]], float) / SC
    return doc["sessions"].index(s), pts


def local_dir(pts, i, w=10):
    n = len(pts)
    while w < n:
        a, b = pts[max(0, i - w)], pts[min(n - 1, i + w)]
        d = b - a
        if np.hypot(*d) >= 2.0:
            return d / np.hypot(*d)
        w *= 2
    return None


def place(path, local, anchor, u, nrm, C):
    world = lambda off: anchor + np.outer(local[:, 0], u) + np.outer(local[:, 1] + off, nrm)
    geom = (lambda v: LineString(v)) if len(local) == 2 else (lambda v: Polygon(v))
    dist = lambda off: path.distance(geom(world(off)))
    D = path.length
    hi = 1.0
    while dist(hi) <= C:
        hi *= 2.0
        if hi > 1e6:
            raise RuntimeError("cannot clear the path")
    step = max(hi / 400.0, 0.5)
    lo = hi
    while lo > -D and dist(lo) > C:
        hi, lo = lo, lo - step
    for _ in range(60):
        mid = (lo + hi) / 2
        if dist(mid) > C:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-3:
            break
    v = world(hi)
    return v, dist(hi)


def irregular(rng, n, size, aspect):
    while True:
        ang = np.sort(rng.uniform(0, 2 * np.pi, n))
        if np.min(np.diff(np.r_[ang, ang[0] + 2 * np.pi])) < 0.5 * np.pi / n:
            continue
        r = rng.uniform(0.85, 1.0, n)
        v = np.c_[np.cos(ang) * r * size / 2, np.sin(ang) * r * size * aspect / 2]
        hull = Polygon(v).convex_hull
        hv = np.array(hull.exterior.coords)[:-1]
        if len(hv) == n:
            hv[:, 1] -= hv[:, 1].min()
            return hv


def pol_policy(src, out, seed):
    doc = json.load(open(src))
    si, pts = largest_session(doc)
    path = LineString(pts)
    D = float(np.hypot(*(pts.max(0) - pts.min(0))))
    rng = np.random.default_rng(seed)
    zones, placed = [], []
    for zi, (n, C) in enumerate([(5, 5.0), (6, 10.0), (7, 20.0), (8, 50.0)]):
        for _ in range(2000):
            size = float(max(150.0, rng.uniform(0.5, 1.2) * D))
            shp = irregular(rng, n, size, rng.uniform(0.5, 1.0))
            i = int(rng.integers(len(pts)))
            u = local_dir(pts, i)
            if u is None:
                continue
            nrm = np.array([-u[1], u[0]]) if zi % 2 == 0 else np.array([u[1], -u[0]])
            try:
                v, d = place(path, shp, pts[i], u, nrm, C)
            except RuntimeError:
                continue
            g = Polygon(v)
            if all(g.distance(h) >= 30.0 for h in placed):
                break
        else:
            raise RuntimeError(f"could not place zone {zi}")
        placed.append(g)
        vq = [[int(round(x * SC)), int(round(y * SC))] for x, y in v]
        gq = Polygon(np.array(vq) / SC)
        assert gq.is_valid and abs(gq.convex_hull.area - gq.area) < 1e-6 * gq.area
        zones.append({"kind": f"Z{zi + 1}", "anchor_sample": i, "n_verts": len(vq), "verts": vq,
                      "size_m": [float(np.ptp(shp[:, 0])), float(np.ptp(shp[:, 1]))],
                      "C_target_m": C, "clearance_m": path.distance(gq), "area_m2": gq.area})
    res = {"flight": doc["flight"], "session": si, "policy": "pol", "seed": seed, "bbox_diag_m": D, "zones": zones}
    json.dump(res, open(out, "w"), indent=1)
    print(f"{doc['flight']} sess{si} D={D:.0f} m:", ", ".join(
        f"{z['kind']} {z['n_verts']}v {z['size_m'][0]:.0f}x{z['size_m'][1]:.0f} m C={z['clearance_m']:.3f}" for z in zones))


SWEEP_C = [0.25, 0.5, 0.6, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.1, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 5.0]


def place_trace(path, local, anchor, u, nrm, C, D):
    world = lambda off: anchor + np.outer(local[:, 0], u) + np.outer(local[:, 1] + off, nrm)
    geom = (lambda v: LineString(v)) if len(local) == 2 else (lambda v: Polygon(v))
    off = D + C + 1.0
    for _ in range(500):
        d = path.distance(geom(world(off)))
        if d - C < 1e-4:
            break
        off -= d - C
        if off < -2.0 * D - 1e4:
            raise RuntimeError("shape misses the path")
    else:
        raise RuntimeError("no convergence")
    return world(off)


def sweep_policy(src, out, seed, nplace):
    doc = json.load(open(src))
    si, pts = largest_session(doc)
    path = LineString(pts)
    D = float(np.hypot(*(pts.max(0) - pts.min(0))))
    cum = np.r_[0, np.cumsum(np.hypot(*np.diff(pts, axis=0).T))]
    rng = np.random.default_rng(seed)
    zones = []
    for pi in range(nplace):
        for typ in ["poly", "line"]:
            while True:
                while True:
                    i = int(np.clip(np.searchsorted(cum, rng.uniform(0, cum[-1])), 0, len(pts) - 1))
                    u = local_dir(pts, i)
                    if u is not None:
                        break
                nrm = np.array([-u[1], u[0]]) * (1 if rng.random() < 0.5 else -1)
                if typ == "poly":
                    size = float(max(30.0, rng.uniform(0.2, 1.0) * D))
                    shp = irregular(rng, int(rng.integers(4, 9)), size, rng.uniform(0.5, 1.0))
                    shp[:, 0] -= shp[np.argmin(shp[:, 1]), 0]
                else:
                    ln = float(max(30.0, rng.uniform(0.2, 0.6) * D))
                    shp = np.array([[-ln / 2, 0.0], [ln / 2, 0.0]])
                try:
                    vs = [place_trace(path, shp, pts[i], u, nrm, C, D) for C in SWEEP_C]
                    break
                except RuntimeError as ex:
                    print(f"  redraw ({ex})", flush=True)
            for C, v in zip(SWEEP_C, vs):
                vq = [[int(round(x * SC)), int(round(y * SC))] for x, y in v]
                g = LineString(np.array(vq) / SC) if len(vq) == 2 else Polygon(np.array(vq) / SC)
                zones.append({"kind": f"{typ}{pi:03d}_C{C}", "type": typ, "place": pi, "anchor_sample": i,
                              "C_target_m": C, "n_verts": len(vq), "verts": vq, "clearance_m": path.distance(g)})
        if pi % 10 == 9:
            print(f"  {doc['flight']}: {pi + 1}/{nplace}", flush=True)
    res = {"flight": doc["flight"], "session": si, "policy": "sweep", "seed": seed, "bbox_diag_m": D,
           "C_grid": SWEEP_C, "zones": zones}
    json.dump(res, open(out, "w"))
    cl = np.array([z["clearance_m"] - z["C_target_m"] for z in zones])
    print(f"{doc['flight']}: {len(zones)} zones, clearance error max {np.abs(cl).max() * 1000:.3f} mm")


def main():
    src, out, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    if mode == "pol":
        pol_policy(src, out, seed)
    elif mode == "sweep":
        sweep_policy(src, out, seed, int(sys.argv[5]) if len(sys.argv) > 5 else 100)


if __name__ == "__main__":
    main()
