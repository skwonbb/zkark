import json
import sys
import numpy as np
from pyulog import ULog

SC = 65536.0


def arc_dist(q, d, phi):
    s = np.sign(phi)
    s = np.where(s == 0, 1.0, s)
    qx, qy = q[..., 0], q[..., 1] * s
    a = np.abs(phi)
    half = d / 2
    small = a < 1e-9
    a_ = np.where(small, 1.0, a)
    R = half / np.sin(a_ / 2)
    cy = R * np.cos(a_ / 2)
    ang = np.arctan2(qy - cy, qx)
    inside = np.abs(np.angle(np.exp(1j * (ang + np.pi / 2)))) <= a_ / 2
    d_circ = np.abs(np.hypot(qx, qy - cy) - R)
    dA = np.hypot(qx + half, qy)
    dB = np.hypot(qx - half, qy)
    d_arc = np.where(inside, d_circ, np.minimum(dA, dB))
    cx = np.clip(qx, -half, half)
    d_seg = np.hypot(qx - cx, qy)
    return np.where(small, d_seg, d_arc)


def q(v):
    return int(round(v * SC))


def sessions_of(path, g_max):
    lp = ULog(path, ["vehicle_local_position"]).data_list[0].data
    t = lp["timestamp"].astype(np.int64)
    x, y = lp["x"].astype(float), lp["y"].astype(float)
    valid = lp["xy_valid"].astype(bool)
    rc = lp["xy_reset_counter"]
    out, cur = [], []
    reasons = {"reset": 0, "invalid": 0, "gap": 0}
    for i in range(len(t)):
        if not valid[i]:
            if cur:
                reasons["invalid"] += 1
            out.append(cur); cur = []
            continue
        if cur:
            j = cur[-1]
            if rc[i] != rc[j]:
                reasons["reset"] += 1; out.append(cur); cur = []
            elif (t[i] - t[j]) > g_max * 1e6:
                reasons["gap"] += 1; out.append(cur); cur = []
        cur.append(i)
    out.append(cur)
    out = [s for s in out if len(s) >= 2]
    return t, x, y, out, reasons


def fit_block(P):
    A, B = P[0], P[-1]
    c = B - A
    d = float(np.hypot(*c))
    m = len(P) - 1
    if d < 1e-6:
        return 0.0, 0.0, 0.0, np.zeros(m)
    u = c / d
    v = np.array([-u[1], u[0]])
    rel = P - (A + B) / 2
    Q = np.stack([rel @ u, rel @ v], -1)
    inner = Q[1:-1]
    if len(inner) == 0:
        phi = 0.0
    else:
        G = np.linspace(-np.pi, np.pi, 721)
        D = arc_dist(inner[None, :, :], d, G[:, None]).max(-1)
        phi = G[D.argmin()]
        step = G[1] - G[0]
        for _ in range(3):
            loc = np.clip(phi + np.linspace(-step, step, 41), -np.pi, np.pi)
            D = arc_dist(inner[None, :, :], d, loc[:, None]).max(-1)
            phi = loc[D.argmin()]
            step /= 20
    chord_ang = np.arctan2(c[1], c[0])
    theta = chord_ang - phi / 2
    a = abs(phi)
    if a < 1e-9:
        L = d
        sig = np.clip(Q[1:, 0] + d / 2, 0, L)
    else:
        R = (d / 2) / np.sin(a / 2)
        L = R * a
        s = 1.0 if phi > 0 else -1.0
        qx, qy = Q[1:, 0], Q[1:, 1] * s
        cy = R * np.cos(a / 2)
        ang = np.arctan2(qy - cy, qx)
        ang0 = np.arctan2(-cy, -d / 2)
        dl = np.mod(ang - ang0, 2 * np.pi)
        span = a
        far = dl > (span + 2 * np.pi) / 2
        dl = np.where(far, 0.0, np.minimum(dl, span))
        sig = R * dl
    sig = np.maximum.accumulate(sig)
    sig[-1] = L
    return float(theta), float(phi), float(L), sig


def main(path, k, out, g_max=0.25):
    k = int(k); g_max = float(g_max)
    t, x, y, sess, reasons = sessions_of(path, g_max)
    res = {"flight": path.replace("\\", "/").split("/")[-1], "k": k, "g_max_us": int(g_max * 1e6),
           "breaks": reasons, "sessions": []}
    for idx in sess:
        idx = np.asarray(idx)
        P = np.stack([x[idx], y[idx]], -1)
        arcs = []
        n = len(idx) - 1
        for b0 in range(0, n, k):
            b1 = min(b0 + k, n)
            th, ph, L, sig = fit_block(P[b0:b1 + 1])
            arcs.append([q(th), q(ph), q(L), [q(s) for s in sig]])
        res["sessions"].append({
            "s0": [int(t[idx[0]]), q(x[idx[0]]), q(y[idx[0]])],
            "rest": [[int(t[i]), q(x[i]), q(y[i])] for i in idx[1:]],
            "arcs": arcs,
        })
    res["bbox"] = [q(x.min()), q(x.max()), q(y.min()), q(y.max())]
    with open(out, "w") as f:
        json.dump(res, f)
    lens = [len(s) for s in sess]
    print(f"{res['flight']}: sessions={len(sess)} breaks={reasons} samples/session max={max(lens)} total={sum(lens)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
