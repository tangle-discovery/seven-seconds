#!/usr/bin/env python3
"""Predict every motor in motors.json with knee/em.py and write errors.csv and predictions/NAME.json.   python validation/run.py [FE draws, default 8] [shard i/n, or name:RI50,GL80], then  python validation/run.py collect
Order of work per motor: 2-D FE of the cross-section at 20 C magnets -> kM (no turns needed) -> turns, spent on kT where turns are not published -> R, L, torque at peak
current, inertia, active mass, cogging, continuous torque. The band is the 5 to 95 % range over random draws of the input errors in motors.json (seeded)."""
import csv, hashlib, json, math, os, pathlib, sys, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1"); H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent))
import numpy as np
from knee import em
LEV = (4., 20., 45., 75., 110., 160., 230.)
LIM = {"tooth_w_mm": (.8, 99), "gap_mm": (.12, 9), "magnet_arc": (.4, 1.), "fill": (.12, .7), "slot_open_mm": (.3, 9), "tip_h_mm": (.15, 9), "yoke_t_mm": (.8, 99)}
def inputs(M, rng=None):
    m = {"type": M["type"], "turns": 1, "parallel": 1, "slot_liner_mm": .25}; z = 0. if rng is None else 1.
    for k, v in M["model"].items():
        if k == "wire": continue
        x, s = v[0], v[1]
        if isinstance(x, (int, float)) and s and k not in ("slots", "poles"): x = x + z * s * (rng.uniform(-1.2, 1.2) if z else 0); lo, hi = LIM.get(k, (-9e9, 9e9)); x = min(max(x, lo), hi)
        m[k] = x
    d = 1 if M["type"] == "in" else -1                                         # keep the hard dimension (stator surface), let the gap error move the magnet face
    if M["type"] == "in": m["rotor_od_mm"] = m["stator_id_mm"] - 2 * m["gap_mm"]
    else: m["rotor_id_mm"] = m["stator_od_mm"] + 2 * m["gap_mm"]; 
    if "back_iron_mm" not in m: m["back_iron_mm"] = (m["rotor_od_mm"] - m["rotor_id_mm"]) / 2 - m["magnet_t_mm"]
    m["_end"] = z * (rng.uniform(-.6, .6) if z else 0); m["_et"] = 1 + z * (rng.uniform(-.18, .18) if z else 0); return m
def T_of_I(r, I): return float(np.interp(I, np.r_[0, r["curve_I_A"]], np.r_[0, r["curve_T80_Nm"]]))
def fe(m, q=1.0):
    """Field solves of one cross-section. With EMCACHE set to a folder, results are kept there and reused."""
    c = os.environ.get("EMCACHE"); f = c and pathlib.Path(c) / (hashlib.md5(repr((em.section_key(m), q, LEV)).encode()).hexdigest() + ".json")
    if f and f.exists(): return json.loads(f.read_text())
    r = em.section_map(m, q, magnet_hot=20., levels=LEV, npos=6 if q >= 1 else 3, cold=False)
    if f: f.parent.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(r, default=float))
    return r
def predict(M, m, sm, fixed_turns=None):
    t = M["targets"]; m = dict(m); end, et = m.pop("_end"), m.pop("_et"); m["end_effect_mm"] = em.end_effect_mm(m) + end or 1e-6
    if "wire" in M["model"]: n_, d_ = M["model"]["wire"][:2]; m["fill"] = 2 * m["turns"] * n_ * math.pi / 4 * d_ ** 2 / sm["slot_area_mm2"] * (1 + (M["model"]["fill"][1] and (m["fill"] / M["model"]["fill"][0] - 1)))
    old = em.end_turn; em.end_turn = lambda a, b: (old(a, b)[0] * et,) + old(a, b)[1:]
    try:
        r1 = em.scale_map(dict(m, turns=1), sm)
        N = fixed_turns or (m["turns"] if M["spend"] == "none" or "turns" in M["model"] else max(1, t["kT"][0] * (math.sqrt(3) if M.get("connection") == "delta" else 1) / r1["kT_NmA"]))
        r = em.scale_map(dict(m, turns=N), sm)
    finally: em.end_turn = old
    o = {"kM": r["kM20"], "kT": r["kT_NmA"], "turns_eff": N, "R_LL": 2 * r["R20_ohm"], "L_LL": 2 * r["Lq_H"], "J_kgcm2": r["J_rotor_kgm2"] * 1e4, "mass_g": sum(r["mass_g"].values()), "cogging_pp": r["cogging_pp_Nm"], "B_tooth": r["B_tooth_T"], "copper_g": r["mass_g"]["copper"], "magnet_g": r["mass_g"]["magnets"], "_r": r, "_m": dict(m, turns=N)}
    if M.get("connection") == "delta": o["kT"] /= math.sqrt(3); o["R_LL"] /= 3; o["L_LL"] /= 3                       # star equivalent of a delta winding: what a drive sees
    if "I_pk" in t: c = math.sqrt(3) if M.get("connection") == "delta" else 1.; o["T_at_Ipk"] = T_of_I(r, t["I_pk"][0] / c); o["sat_ratio"] = o["T_at_Ipk"] / (r["kT_NmA"] * t["I_pk"][0] / c)
    if "TI_I" in t: o["TI_T"] = [T_of_I(r, i) for i in t["TI_I"]]
    if "T_motor_at_120Nm" in t: T = t["T_motor_at_120Nm"][0]; o["loss_at_120Nm_20C_W"] = float(np.interp(T, r["curve_T80_Nm"], r["curve_Pcu20_W"]))
    if "mount" in t and "Tcont" in t:
        try:
            if t["mount"]["kind"] == "total": P = (t["Tcont_winding_C"] - 25) / t["mount"]["K_per_W"] / (1 + .00393 * (t["Tcont_winding_C"] - 20)); o["Tcont"] = float(np.interp(P, r["curve_Pcu20_W"], r["curve_T80_Nm"]))
            else:
                from knee import thermal
                b = thermal.bare_motor(o["_m"], r, t["mount"], winding_C=float(t["Tcont_winding_C"]), ambient_C=25.); o["Tcont"] = float(b["torque_Nm"]); o["Rth_wa"] = float(b["R_winding_ambient"]); 
                if "Tcont_60" in t: o["Tcont_60"] = float(thermal.bare_motor(o["_m"], r, t["mount"], winding_C=85., ambient_C=25.)["torque_Nm"])
        except Exception as e: o["thermal_error"] = repr(e)[:200]
    return o
SCORED = ["kM", "kT", "R_LL", "L_LL", "T_at_Ipk", "J_kgcm2", "mass_g", "Tcont", "Tcont_60", "Rth_wa", "cogging_pp"]
def main(ns=16, only=None):
    D = json.loads((H / "motors.json").read_text()); names = only[5:].split(",") if only and only.startswith("name:") else None; i, n = map(int, only.split("/")) if only and not names else (0, 1); out = H / "predictions"; out.mkdir(exist_ok=True)
    for name, M in list(D["motors"].items())[i::n]:
        if names and name not in names: continue
        t0 = time.time(); t = M["targets"]; m0 = inputs(M); base = predict(M, m0, fe(m0)); rng = np.random.default_rng(zlib.crc32(name.encode())); S = []
        for _ in range(ns):                                                              # each FE draw carries four draws of what needs no FE (fill, end turns, end effect, stack)
            m1 = inputs(M, rng); sm = fe(m1, .75)
            for _ in range(4):
                m2 = inputs(M, rng); S.append(predict(M, dict(m1, **{k: m2[k] for k in ("fill", "_end", "_et", "stack_mm", "magnet_len_mm") if k in m2}), sm))
        spent = "kT" if M["spend"] == "kT" else ""; res = {}
        for k in SCORED + ["sat_ratio", "turns_eff", "B_tooth", "copper_g", "magnet_g", "loss_at_120Nm_20C_W"]:
            if k not in base: continue
            v = [s[k] for s in S if k in s and np.isfinite(s[k])]; lo, hi = (np.percentile(v, [5, 95]) if len(v) > 4 else (np.nan, np.nan)); tv, kind = (t[k][0], t[k][1]) if k in t else (None, "")
            res[k] = {"predicted": base[k], "low": float(lo), "high": float(hi), "target": tv, "target_kind": kind, "spent": k == spent}
        if "TI_T" in base: res["TI"] = {"I_A": t["TI_I"], "outside_Nm": t["TI_T"], "ours_Nm": base["TI_T"]}
        rec = {"group": M["group"], "results": res, "note": M.get("note", ""), "thermal_error": base.get("thermal_error"), "seconds": round(time.time() - t0, 1)}
        print(f"{name:18s} {time.time()-t0:5.1f}s " + "  ".join(f"{k}={res[k]['predicted']:.3g}/{res[k]['target']:.3g} ({(res[k]['predicted']/res[k]['target']-1)*100:+.0f}%)" for k in SCORED if k in res and res[k]["target"]), base.get("thermal_error") or "", flush=True)
        json.dump(rec, open(out / (name.replace(" ", "_") + ".json"), "w"), indent=1)
    collect()
def collect():
    D = json.loads((H / "motors.json").read_text())["motors"]; f = {k: H / "predictions" / (k.replace(" ", "_") + ".json") for k in D}; full = {k: json.loads(p.read_text()) for k, p in f.items() if p.exists()}
    write_csv(full); print(len(full), "of", len(D), "motors in errors.csv")
def write_csv(full):
    with open(H / "errors.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["motor", "group", "quantity", "predicted", "band_low", "band_high", "outside_value", "outside_kind", "error_pct", "inside_band", "datum_spent"])
        for n, x in full.items():
            for k in SCORED:
                r = x["results"].get(k)
                if not r or r["target"] is None: continue
                w.writerow([n, x["group"], k, f"{r['predicted']:.5g}", f"{r['low']:.5g}", f"{r['high']:.5g}", f"{r['target']:.5g}", r["target_kind"], f"{(r['predicted']/r['target']-1)*100:.1f}", "spent" if r["spent"] else ("yes" if r["low"] <= r["target"] <= r["high"] else "no"), "yes" if r["spent"] else ""])
if __name__ == "__main__":
    if sys.argv[1:] == ["collect"]: collect()
    else: main(int(sys.argv[1]) if len(sys.argv) > 1 else 8, sys.argv[2] if len(sys.argv) > 2 else None)
