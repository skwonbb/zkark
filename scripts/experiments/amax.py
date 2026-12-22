import json
import os
import sys

import numpy as np
from pyulog import ULog

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
from sessions import sessions_of

G = 9.80665


def qrot(q, v):
    w, x, y, z = q.T
    R = np.empty((len(q), 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - w * z); R[:, 0, 2] = 2 * (x * z + w * y)
    R[:, 1, 0] = 2 * (x * y + w * z); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - w * x)
    R[:, 2, 0] = 2 * (x * z - w * y); R[:, 2, 1] = 2 * (y * z + w * x); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return np.einsum("nij,nj->ni", R, v)


def stats(a):
    return {"max": float(np.max(a)), "p999": float(np.percentile(a, 99.9)), "p99": float(np.percentile(a, 99)), "n": int(len(a))}


def main(path, g_max=0.25):
    g_max = float(g_max)
    t, x, y, sess, _ = sessions_of(path, g_max)
    big = max(sess, key=len)
    spans = [(int(t[big[0]]), int(t[big[-1]]))]
    sel = lambda tt: np.any([(tt >= a) & (tt <= b) for a, b in spans], axis=0)
    u = ULog(path, ["vehicle_local_position", "sensor_combined", "vehicle_attitude"])
    d = {m.name: m.data for m in u.data_list if m.multi_id == 0}
    p = u.initial_parameters
    fw = int(p.get("MAV_TYPE", 0)) == 1
    spec = G * np.tan(np.radians(p["FW_R_LIM"] if fw else p["MPC_TILTMAX_AIR"]))

    lp = d["vehicle_local_position"]
    m = sel(lp["timestamp"])
    est = np.hypot(lp["ax"][m], lp["ay"][m])
    est = est[np.isfinite(est)]
    bi = np.asarray(big)
    tt = lp["timestamp"][bi] / 1e6
    vel = np.hypot(np.diff(lp["vx"][bi]), np.diff(lp["vy"][bi])) / np.diff(tt)
    vel = vel[np.isfinite(vel)]
    interp = (np.diff(tt) ** 2 / 8 * np.hypot(np.diff(lp["vx"][bi]), np.diff(lp["vy"][bi])) / np.diff(tt))

    sc, at = d["sensor_combined"], d["vehicle_attitude"]
    ts = sc["timestamp"]
    ab = np.c_[sc["accelerometer_m_s2[0]"], sc["accelerometer_m_s2[1]"], sc["accelerometer_m_s2[2]"]]
    qa = np.c_[at["q[0]"], at["q[1]"], at["q[2]"], at["q[3]"]]
    k = np.clip(np.searchsorted(at["timestamp"], ts), 0, len(qa) - 1)
    an = qrot(qa[k], ab)
    an[:, 2] += G
    w = (ts // 100_000).astype(np.int64)
    keep = sel(ts)
    w, axh, ayh = w[keep], an[keep, 0], an[keep, 1]
    uw, inv, cnt = np.unique(w, return_inverse=True, return_counts=True)
    mx = np.bincount(inv, axh) / cnt
    my = np.bincount(inv, ayh) / cnt
    imu = np.hypot(mx, my)[cnt >= 3]

    res = {"flight": path.replace("\\", "/").split("/")[-1], "class": "FW" if fw else "MC",
           "limit_param": ("FW_R_LIM" if fw else "MPC_TILTMAX_AIR"),
           "limit_deg": float(p["FW_R_LIM"] if fw else p["MPC_TILTMAX_AIR"]), "spec": float(spec),
           "vel": stats(vel), "imu": stats(imu), "est": stats(est),
           "interp_max_m": float(np.nanmax(interp)), "dt_max_s": float(np.max(np.diff(tt))), "g_max": g_max,
           "session_s": float(sum(b - a for a, b in spans) / 1e6)}
    print(json.dumps(res))


if __name__ == "__main__":
    main(*sys.argv[1:])
