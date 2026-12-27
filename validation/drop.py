#!/usr/bin/env python3
"""What closes the TQ misses, fitted on three motors and tested on five others.   python validation/drop.py
Three unknown numbers of TQ's making are fitted: tooth width (share of the slot pitch, from the bend of the torque curve), bare copper fill and end-turn length (from resistance).
FIT: ILM50x14, ILM85x04, ILM85x13.  HELD OUT: ILM50x08, ILM70x10, ILM70x18, ILM85x23, ILM85x26. Then the same numbers are tried on other makers, where they should NOT work if fill is
a maker's craft. Writes drop.json."""
import copy, json, math, os, pathlib, sys
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.path.insert(0, str(H.parent))
from knee import em
import numpy as np, run
D = json.loads((H / "motors.json").read_text())["motors"]; FIT = ["ILM50x14", "ILM85x04", "ILM85x13"]; TEST = ["ILM50x08", "ILM70x10", "ILM70x18", "ILM85x23", "ILM85x26"]; OTHER = ["TBM2G-08508", "TBM2G-08513", "TBM2G-08526", "RI50"]
maps = {}
def go(name, tw=None, fill=.40, et=1.):
    M = copy.deepcopy(D[name]); pitch = math.pi * M["model"]["stator_id_mm"][0] / M["model"]["slots"][0]
    if tw: M["model"]["tooth_w_mm"][0] = tw * pitch; M["model"]["yoke_t_mm"][0] = min(M["model"]["yoke_t_mm"][0], .75 * .43 * pitch)
    M["model"]["fill"][0] = fill; m = run.inputs(M); k = (name, tw)
    if k not in maps: maps[k] = run.fe({a: b for a, b in m.items() if a[0] != "_"}, .75)
    m["_et"] = et; o = run.predict(M, m, maps[k]); t = M["targets"]; e = {q: (o[q] / t[q][0] - 1) * 100 for q in ("kM", "R_LL", "L_LL", "T_at_Ipk", "J_kgcm2", "mass_g") if q in t and q in o}
    if "TI_T" in o: r = np.array(o["TI_T"]) / np.array(t["TI_T"]); e["curve_rms_pct"] = float(np.sqrt(np.mean((r[len(r) // 2:] - 1) ** 2)) * 100)
    return e, o
rows = []; grid = [.27, .30, .33, .36, .39, .43]
for tw in grid:
    e = [go(n, tw)[0]["curve_rms_pct"] for n in FIT]; rows.append((tw, float(np.mean(e)))); print("tooth share", tw, "curve error % on fit motors", [round(x, 1) for x in e], flush=True)
tw = min(rows, key=lambda r: r[1])[0]
best = None
for et in np.arange(.8, 2.01, .1):
    for fill in np.arange(.36, .74, .01):
        v = []
        for n in FIT:
            _, o = go(n, tw, float(fill), float(et)); v.append(o["R_LL"] / D[n]["targets"]["R_LL"][0] - 1)
        s = float(np.sqrt(np.mean(np.square(v))))
        if best is None or s < best[0]: best = (s, float(fill), float(et))
s, fill, et = best; print("fitted: tooth share %.2f, fill %.2f, end turn x %.1f, resistance residual on fit motors %.1f %%" % (tw, fill, et, s * 100))
out = {"fitted": {"tooth_share_of_pitch": tw, "bare_copper_fill": round(fill, 3), "end_turn_factor": round(et, 2)}, "tooth_scan": rows, "fit_motors": FIT, "held_out": TEST, "before": {}, "after": {}}
for n in FIT + TEST + OTHER: out["before"][n] = go(n)[0]; out["after"][n] = go(n, tw if n not in OTHER else None, fill, et)[0]
def rms(which, names, q): v = [out[which][n][q] for n in names if q in out[which][n]]; return round(float(np.sqrt(np.mean(np.square(v)))), 1) if v else None
out["rms_error_pct"] = {g: {q: {"before": rms("before", N, q), "after": rms("after", N, q)} for q in ("kM", "R_LL", "L_LL", "T_at_Ipk", "mass_g")} for g, N in (("fitted TQ", FIT), ("held-out TQ", TEST), ("other makers with TQ's numbers", OTHER))}
# torque at peak current, after the 3-D end loss of em.py: is a further penalty worth having? Fitted on four motors of four makers, tested on the rest (TQ taken with the fitted tooth width, held-out motors only)
import glob
P = {pathlib.Path(f).stem: json.loads(open(f).read())["results"] for f in glob.glob(str(H / "predictions/*.json"))}; e = {k: (v["T_at_Ipk"]["predicted"] / v["T_at_Ipk"]["target"] - 1) * 100 for k, v in P.items() if "T_at_Ipk" in v and not k.startswith("ILM")}
e.update({n: out["after"][n]["T_at_Ipk"] for n in TEST}); skip = ["RI80", "RI100", "GL80"]; A = ["Quadruped_36s32p", "TBM2G-08513", "Drone_B", "RI50"]; B = [k for k in e if k not in A + skip]
c = float(np.mean([e[k] for k in A])); USED = 0.0; r = lambda K, c: round(float(np.sqrt(np.mean([((1 + e[k] / 100) * (1 - c / 100) - 1) ** 2 for k in K])) * 100), 1)
out["saturation_penalty"] = {"error_at_peak_current_pct": {k: round(v, 1) for k, v in e.items()}, "fit_on": A, "fitted_pct": round(c, 1), "used_pct": USED, "test_on": B, "test_rms_pct": {"without": r(B, 0), "with_used": r(B, USED)}, "left_out": {k: "sheet contradicts itself: stated peak torque is above its own kT (from Kv) times its peak current" for k in skip if k != "GL80"} | {"GL80": "its torque curve is another 2-D FE, which has no ends"}}
print(json.dumps(out["saturation_penalty"], indent=1)); print(json.dumps(out["rms_error_pct"], indent=1)); json.dump(out, open(H / "drop.json", "w"), indent=1)
