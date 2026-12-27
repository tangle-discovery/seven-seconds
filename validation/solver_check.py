#!/usr/bin/env python3
"""Checks of the solver itself, no motor data involved. Writes solver_check.json.   python validation/solver_check.py
1 Smooth bore, ideal iron, radial magnets: gap field harmonics against the closed form of Zhu & Howe (IEEE Trans. Magn. 29(1), 1993, internal rotor, no slots).
2 Slot openings against Carter's coefficient (1901) for the loss of flux.
3 Torque and flux against mesh density. 4 Two torques (gap stress, flux linkage) averaged over a ripple period. 5 Cogging against mesh density."""
import json, math, os, pathlib, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent))
import numpy as np
from knee import em
base = dict(type="in", slots=18, poles=20, stator_od_mm=77, stator_id_mm=54, rotor_od_mm=53, rotor_id_mm=45, gap_mm=.5, magnet_t_mm=2.2, magnet_arc=.85, magnet_shape="radial", magnet_grade="N45SH", tooth_w_mm=4.0, yoke_t_mm=2.4, slot_open_mm=1.8, tip_h_mm=.8, tip_taper_mm=.7, stack_mm=18, turns=14, parallel=1, fill=.42, lam="NO20", slot_liner_mm=.2)
out = {}
def zhu_howe(Br, mur, Rs, Rm, Rr, p, ap, r, th, nmax=60):
    B = np.zeros_like(th); H_ = {}
    for n in range(1, nmax, 2):
        k = n * p; Mn = 2 * Br * ap * math.sin(n * math.pi * ap / 2) / (n * math.pi * ap / 2)
        a, b = (Rr / Rm), (Rm / Rs); num = (k - 1) + 2 * a ** (k + 1) - (k + 1) * a ** (2 * k); den = (mur + 1) / mur * (1 - (Rr / Rs) ** (2 * k)) - (mur - 1) / mur * (b ** (2 * k) - a ** (2 * k))
        K = Mn / mur * k / (k * k - 1) * num / den * ((r / Rs) ** (k - 1) * b ** (k + 1) + (Rm / r) ** (k + 1)); H_[n] = K; B += K * np.cos(k * th)
    return B, H_
def gap_harm(s, p, ns):
    M = s.mesh; sl = M.iband; th = M.thc[sl]; B = s.B[sl]; r = M.rc[sl]; br = (B[:, 0] * M.xc[sl] + B[:, 1] * M.yc[sl]) / r; w = M.A2[sl]; c = math.pi / M.P                # magnet 0 centred at half a pole
    return {n: float(2 * (br * np.cos(n * p * (th - c)) * w).sum() / w.sum()) for n in ns}
# 1
ideal = dict(base, slot_open_mm=.01, tip_h_mm=1.4, tip_taper_mm=.3, lam="IDEAL", back_iron_lam="IDEAL", stack_factor=1.0, tooth_w_mm=6.0, br_T=.3); rows = []      # weak magnet: the table ends at 3 T and tooth corners must stay under it
for q in (.75, 1, 2):
    s = em.Section(ideal, 20., q); s.solve(0, 0); M = s.mesh; r = (M.rA + M.rB) / 2; f = gap_harm(s, 10, (1, 3, 5, 7)); _, h = zhu_howe(s.Br, em.MU_REC, M.rs, M.rm, M.ri, 10, .85, r, np.zeros(1))
    rows.append({"q": q, "unknowns": M.nf, "harmonics_T": {n: {"FE": round(f[n], 5), "analytic": round(h[n], 5), "error_pct": round((f[n] / h[n] - 1) * 100, 2)} for n in f}})
out["zhu_howe_smooth_bore"] = rows; print(json.dumps(rows, indent=0))
# 2
c = []
smooth = em.Section(ideal, 20., 1.5); smooth.solve(0, 0); f0 = gap_harm(smooth, 10, (1,))[1]
for so in (1.0, 2.0, 3.0):
    s = em.Section(dict(ideal, slot_open_mm=so, tooth_w_mm=5.), 20., 1.5); s.solve(0, 0); f1 = gap_harm(s, 10, (1,))[1]
    ge = .5 + 2.2 / em.MU_REC; x = so / 2 / ge; gam = 4 / math.pi * (x * math.atan(x) - math.log(math.sqrt(1 + x * x))); ts = math.pi * 54 / 18; kc = ts / (ts - gam * ge); g_eff = .5 + (kc - 1) * ge
    r2 = em.Section(dict(ideal, gap_mm=g_eff, stator_id_mm=53 + 2 * g_eff), 20., 1.5); r2.solve(0, 0); c.append({"slot_open_mm": so, "carter": round(kc, 4), "flux_ratio_FE": round(f1 / f0, 4), "flux_ratio_carter": round(gap_harm(r2, 10, (1,))[1] / f0, 4)})
out["carter"] = c; print(c)
# 3, 4, 5
conv = []
for q in (.75, 1, 1.5, 2, 3):
    t0 = time.process_time(); s = em.Section(base, 80., q); M = s.mesh; k30 = int(round(math.pi / 6 / 10 / M.dth)); row = {"q": q, "unknowns": M.nf}
    for NI in (150., 500., 1000.):
        T = [];
        for r in (0, k30): s.solve(NI, r); T.append((s.Tdq, s.Tark))
        T = np.mean(T, 0) * .018; row[f"T_flux_{NI:.0f}AT"], row[f"T_stress_{NI:.0f}AT"] = round(float(T[0]), 4), round(float(T[1]), 4)
    s.solve(0, 0); row["psi_m"] = round(s.pd * 1e3, 4); n = M.cog_steps; st = max(1, n // 6); w = []
    if q <= 2:
        for i in range(0, n, st): s.solve(0, i); w.append(s.Tark * .018 * 1e3)
        row["cogging_pp_mNm"] = round(float(np.ptp(w)), 2)
    row["cpu_s"] = round(time.process_time() - t0, 2); conv.append(row); print(row, flush=True)
out["mesh_convergence"] = conv
s = em.Section(base, 80., 1.); M = s.mesh; per = int(round(math.pi / 3 / 10 / M.dth)); rip = []
for i in np.linspace(0, per, 13)[:-1].round().astype(int): s.solve(800., int(i)); rip.append((s.Tdq * .018, s.Tark * .018))
rip = np.array(rip); out["ripple_800AT"] = {"mean_flux_Nm": round(float(rip[:, 0].mean()), 4), "mean_stress_Nm": round(float(rip[:, 1].mean()), 4), "pp_stress_Nm": round(float(np.ptp(rip[:, 1])), 4), "gap_pct": round(float((rip[:, 1].mean() / rip[:, 0].mean() - 1) * 100), 2)}; print(out["ripple_800AT"])
json.dump(out, open(H / "solver_check.json", "w"), indent=1)
