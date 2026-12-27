"""Stoeckicht 1948: an equal share between planets has to be built in, accuracy will not give it. Here: how big is the error allowed to be on our stage two?
Each planet is a spring in line with its own error; the sun floats or it does not. 20,000 random gears per case."""
from common import *
import numpy as np
d, s = design(), spec(); g = d["gear"]["stage2"]; a = g["centre_mm"]; T = s["peak_torque_Nm"] * 1e3
k_mesh = 20.0 * g["face_mm"]        # N/um, ISO 6336 mean mesh stiffness, 20 N/(mm um)
k_pin = 150.0                       # N/um, needles and pin, assumed
k = 1 / (1 / (2 * k_mesh) + 1 / k_pin)
rng = np.random.default_rng(3)
def shares(n, err_um, floats, trials=20000):
    ph = 2 * np.pi * np.arange(n) / n; e = rng.normal(0, err_um, (trials, n)); C = np.stack([np.ones(n), np.cos(ph), np.sin(ph)]) if floats else np.ones((1, n))
    P = T / a / n; F = np.zeros((trials, n)); on = np.ones((trials, n), bool)
    for _ in range(6):                          # planets that would pull are let go
        for i in range(trials) if False else [None]:
            w = on.astype(float); M = np.einsum('ai,ti,bi->tab', C, w, C) + 1e-9 * np.eye(len(C)); rhs = np.zeros((trials, len(C))); rhs[:, 0] = T / a / k
            rhs += np.einsum('ai,ti,ti->ta', C, w, e); q = np.linalg.solve(M, rhs[..., None])[..., 0]; F = k * (q @ C - e) * w
        new = on & (F > 0)
        if (new == on).all(): break
        on = new
    return F.max(1) / P
rows = []
for n in (3, 4, 5):
    for fl in (True, False):
        rows.append(dict(planets=n, sun="floats" if fl else "held", **{f"error {e} um": round(float(np.percentile(shares(n, e, fl), 95)), 2) for e in (2, 5, 10, 20)}))
out("planet_share", dict(design_planets=g["planets"], load_per_planet_N=round(T / a / g["planets"]), planet_path_stiffness_N_per_um=round(k), give_at_full_load_um=round(T / a / g["planets"] / k, 1),
    stoeckicht_total_error_um=round(5.6e-3 * 25.4e3), worst_planet_over_equal_share_95th_percentile=rows,
    kind="computed; mesh stiffness from the ISO mean value, needle and pin stiffness assumed; error is one standard deviation, all sources lumped per planet; ring taken as stiff"))
