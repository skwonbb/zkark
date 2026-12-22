import json, os, re, subprocess, sys
import numpy as np
import pandas as pd
from shapely.geometry import LineString, Point

SC = 65536.0
FL = [("FW1", "fw_63min_52bdbc", 40), ("FW2", "fw_20min_a2a9d9", 70), ("FW3", "p_f4b8f781", 50),
      ("MC1", "mc_4min_e021c8", 20), ("MC2", "mc_3min_abf090", 20), ("MC3", "f_49c36b77", 10)]
G = 0.25


def arc_pts(q0, th, ph, L, sig):
    sg = np.asarray(sig, float)
    x = ph * sg / L if L else 0 * sg
    A = np.where(abs(x) < 1e-12, 1.0, np.sin(x) / np.where(x == 0, 1, x))
    B = np.where(abs(x) < 1e-12, x / 2, (1 - np.cos(x)) / np.where(x == 0, 1, x))
    return q0 + np.c_[sg * (np.cos(th) * A - np.sin(th) * B), sg * (np.sin(th) * A + np.cos(th) * B)]


def one(path):
    d = json.load(open(path))
    s = max(d["sessions"], key=lambda s: len(s["rest"]))
    k = d["k"]
    R = np.array(s["rest"], float)[:, 1:3]
    q0 = np.array(s["s0"][1:3], float)
    rax, rch = 0.0, 0.0
    for j, (th, ph, L, sig) in enumerate(s["arcs"]):
        blk = R[j * k:(j + 1) * k]
        Q = arc_pts(q0, th / SC, ph / SC, L, sig[:len(blk)])
        rax = max(rax, float(np.abs(blk - Q).max()))
        ch = LineString([q0 / SC, blk[-1] / SC]) if np.any(blk[-1] != q0) else None
        if ch is not None:
            rch = max(rch, max(ch.distance(Point(p / SC)) for p in blk))
        q0 = blk[-1]
    return k, len(s["arcs"]), (rax + 1) / SC, rch


EPS_BIN = os.path.join("nova", "target", "release", "examples", "eps_fp")
BND_BIN = os.path.join("nova", "target", "release", "examples", "eps_bound")
RE_BND = re.compile(r"eps_bound ([0-9.e-]+) m")
KS = "2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,20,24,28,32"
RE_RHO = re.compile(r"^rho_fp (\d+)")
RE_EPS = re.compile(r"pt_dense ([0-9.e-]+) m \| end ([0-9.e-]+) m \| s_def ([0-9.e-]+) m")


def eps_fp(path, grid):
    out = subprocess.run([EPS_BIN, path, str(grid)], capture_output=True, text=True, check=True)
    lines = (out.stdout + out.stderr).strip().splitlines()
    rho = int(RE_RHO.match(lines[0]).group(1))
    pt, end, sdef = map(float, RE_EPS.search(lines[-1]).groups())
    return rho, pt + end + sdef


def eps_bound(path):
    out = subprocess.run([BND_BIN, path], capture_output=True, text=True, check=True).stdout
    return float(RE_BND.search(out.strip().splitlines()[-1]).group(1))


def main(out="data/results/tau_k.csv", ks=KS, grid="256", d="data/sessions"):
    rows = []
    for name, f, a in FL:
        for k in map(int, ks.split(",")):
            p = os.path.join(d, f"{f}_k{k}.json")
            kk, nb, _, rc = one(p)
            assert kk == k
            rho_fp, eps = eps_fp(p, grid)
            it = a * G * G / 8
            ra = (rho_fp + 1) / SC
            eb = eps_bound(p)
            rows.append(dict(flight=name, k=k, blocks=nb, rho_arc=ra, rho_chord=rc, tau_chord=rc + it,
                             eps=eps, tau_arc=np.sqrt(2) * ra + it + eps,
                             eps_bound=eb, tau_bound=np.sqrt(2) * ra + it + eb))
            print(f"{name} k={k}", flush=True)
    t = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    t.to_csv(out, index=False, float_format="%.4f")
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
