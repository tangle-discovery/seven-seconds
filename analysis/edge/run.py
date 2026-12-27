#!/usr/bin/env python3
"""The edge question, run: what is one second of peak torque worth in grams, and which improvement buys how many?   python analysis/edge/run.py [--first N] [--keep N]
Every lever changes ONE input, then the whole machine is chosen again (cross-section, stack, gear ratio, teeth), so the lightest design may move. Drawn gear layout only (nested two-stage planetary).
Writes seconds.csv (least mass for each hold time), levers.csv (grams bought), front.json. The predictions were frozen in edge.md before this file existed."""
import argparse, collections, csv, json, math, os, pathlib, sys, time
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(v, "1")
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); HERE = pathlib.Path(__file__).resolve().parent
import numpy as np
from knee import em, gear, thermal, actuator, compose_all as C
HOLDS = (.5, 1, 2, 5, 10, 20, 60, 300); RATIOS = (15., 18., 21., 24.5, 28., 32., 36., 40.); STACKS = np.geomspace(3.5, 34, 13); KIND = "planetary2"

def machines(recs, spec, ratios=RATIOS, stacks=STACKS):
    """Every machine of these cross-sections, with mass, still hold and the reason it is refused ('' = works)."""
    rows = []
    for rec in recs:
        for i in ratios:
            for st in stacks:
                o = C.gears(KIND, i, rec["m"], st, spec, 1, True)
                if not o: continue
                a = C.row_of(rec, KIND, o[0], st, "hand", 0, spec); a["i"] = i
                if a["c"]["length_mm"] <= spec["length_mm"]: rows.append(a)
    for a, d in zip(rows, C.finish(rows, spec)): a["why"] = "" if d["ok"] else d["limit"]; a["hold"] = float(d["still_s"]); a["shift_C"] = float(d["T_shift_C"]); a["N"] = d["turns"]
    return rows

def least(rows, t, shift_C=None):
    """Lightest working machine that holds t seconds. Between two stacks of the same section and gear ratio the mass is read off the line, so the answer does not jump with the grid."""
    found = []; best = (1e9, None); by = collections.defaultdict(list)
    for a in rows: by[(a["rec"]["round"], a["rec"]["i"], a["i"])].append(a)
    for L in by.values():
        L.sort(key=lambda a: a["m"]["stack_mm"]); prev = None
        for a in L:
            good = not a["why"] and a["hold"] >= t and (shift_C is None or a["shift_C"] <= shift_C)
            if good:
                f, p = 1., a
                if prev is not None and not prev["why"] and prev["hold"] > 0 and prev["hold"] < t and shift_C is None: f, p = math.log(t / prev["hold"]) / math.log(a["hold"] / prev["hold"]), prev
                c = {k: p["c"][k] + f * (a["c"][k] - p["c"][k]) for k in ("mass_g", "mass_motor_g", "mass_gear_g", "mass_other_g")}      # every gram off the same line, so the parts add up
                found.append((c["mass_g"], {**a, "on_line": {**c, "stack_mm": p["m"]["stack_mm"] + f * (a["m"]["stack_mm"] - p["m"]["stack_mm"])}}))
                break
            prev = a
    for m, a in sorted(found, key=lambda x: x[0])[:500]:
        if draws(a): return (m, a)
    return best

_d = {}
def draws(a):
    """Can cad/layout.py close this machine, with a bearing, lugs, walls and screws?"""
    k = json.dumps([{q: v for q, v in a["m"].items() if q not in ("stack_mm", "magnet_len_mm")}, a["g"].get("stage1"), a["g"].get("stage2")], sort_keys=True, default=float)
    if k not in _d: _d[k] = not C.drawable(a["m"], a["g"], C.SPEC)
    return _d[k]

class lever:
    """Changes one input for the time of a with block, and forgets every cached gear."""
    def __init__(s, **k): s.k = k
    def __enter__(s):
        s.src = C._src; s.old = (dict(thermal.INPUTS), {n: dict(m) for n, m in gear.MATERIALS.items()}, actuator.overhead, dict(C.V["fills"])); k = s.k; C._g.clear()
        for f in vars(gear).values():
            if hasattr(f, "cache_clear"): f.cache_clear()
        for n, x in k.get("heat", {}).items(): v = thermal.INPUTS[n]; thermal.INPUTS[n] = (v[0] * x,) + tuple(v[1:])
        if "teeth" in k:
            C._src += f"teeth {k['teeth']}"                                                   # the gear rows kept on disk are named after the source; a changed steel needs its own
            for m in gear.MATERIALS.values(): m["sFlim"] *= k["teeth"]; m["sHlim"] *= k["teeth"]
        if "dead" in k: base = actuator.overhead; actuator.overhead = lambda *a: {n: v * k["dead"] for n, v in base(*a).items()}
        if "fill" in k: C.V["fills"]["hand"] *= k["fill"]
        s.skin = (thermal.h_outside, thermal.h_plate)
        if "skin" in k: thermal.h_outside = lambda *a: k["skin"] * s.skin[0](*a); thermal.h_plate = lambda *a: k["skin"] * s.skin[1](*a)
    def __exit__(s, *_):
        C._src = s.src
        thermal.h_outside, thermal.h_plate = s.skin
        thermal.INPUTS.clear(); thermal.INPUTS.update(s.old[0]); gear.MATERIALS.clear(); gear.MATERIALS.update(s.old[1]); actuator.overhead = s.old[2]; C.V["fills"].clear(); C.V["fills"].update(s.old[3]); C._g.clear()
        for f in vars(gear).values():
            if hasattr(f, "cache_clear"): f.cache_clear()

def again(recs, br=1.0, lam=None):
    """The same cross-sections with a stronger magnet or another sheet: their fields are solved again."""
    old = dict(em.MAGNET); em.MAGNET.update({k: (v[0] * br, *v[1:]) for k, v in old.items()}); out = []
    try:
        for r in recs:
            m = dict(r["m"], **({"lam": lam, "lam_t_mm": .2} if lam else {})); em._cache.clear()
            try: out.append({**r, "m": m, "map": em.section_map(m, .75, npos=3)})
            except Exception as e: print("  not solved", r["i"], repr(e)[:80])
    finally: em.MAGNET.clear(); em.MAGNET.update(old); em._cache.clear()
    return out

def main():
    p = argparse.ArgumentParser(); p.add_argument("--first", type=int, default=100000, help="cross-sections looked at in the first pass"); p.add_argument("--keep", type=int, default=90, help="cross-sections every lever is tried on"); a = p.parse_args()
    t0 = time.time(); recs, bad = C.sections(); recs = recs[: a.first]; spec = C.SPEC; say = lambda *x: print(f"[{time.time() - t0:5.0f} s]", *x, flush=True); say(len(recs), "cross-sections")
    rough = machines(recs, spec, (18., 24.5, 32.), np.geomspace(5, 30, 6)); say(len(rough), "machines in the first pass"); keep = {}
    for t in HOLDS:                                                                         # the best cross-sections at every hold time, plus some that were not
        s = {}
        for r in rough:
            if not r["why"] and r["hold"] >= t: k = (r["rec"]["round"], r["rec"]["i"]); s[k] = min(s.get(k, 9e9), r["c"]["mass_g"])
        for k in sorted(s, key=s.get)[: max(4, a.keep // 7)]: keep[k] = 1
    by = {(r["round"], r["i"]): r for r in recs}; g = np.random.default_rng(3); others = [k for k in by if k not in keep]; sub = [by[k] for k in keep] + [by[others[i]] for i in g.permutation(len(others))[: a.keep // 6]]; say(len(sub), "cross-sections kept for the levers")
    def table(rows): return {t: least(rows, t) for t in HOLDS} | {"shift": least(rows, 2, 120.)}
    base = machines(sub, spec); T = {"as it is": table(base)}; say("baseline", {k: round(v[0]) for k, v in T["as it is"].items()})
    R = {"magnet 10 % stronger": (dict(), dict(br=1.1)), "cobalt iron sheet": (dict(), dict(lam="VACODUR49")), "copper fill 0.45 to 0.54": (dict(fill=1.2), None), "teeth 20 % stronger": (dict(teeth=1.2), None), "teeth 10 % stronger": (dict(teeth=1.1), None),
         "housing, board, bearings 20 % lighter": (dict(dead=.8), None), "winding to housing 10 % better": (dict(heat={"k_slot_fill": 1.1, "k_liner": 1.1, "k_fit": 1.1}), None), "winding to housing twice as good": (dict(heat={"k_slot_fill": 2., "k_liner": 2., "k_fit": 2.}), None),
         "housing to air and leg twice as good": (dict(skin=2.), None)}
    gain = lambda h, n: round(float(T["as it is"][h][0] - T[n][h][0]), 1) if T["as it is"][h][1] and T[n][h][1] else None      # grams saved; nothing when either has no machine
    for n, (k, f) in R.items():
        recs2 = again(sub, **f) if f else sub
        with lever(**k): T[n] = table(machines(recs2, spec))
        say(n, {h: gain(h, n) for h in T[n]})
    # how much of the front changes hands
    def members(t, n=100):
        L = sorted((r for r in base if not r["why"] and r["hold"] >= t), key=lambda r: r["c"]["mass_g"])[:n]; return {(r["rec"]["round"], r["rec"]["i"], r["i"], r["m"]["stack_mm"]) for r in L}
    share = len(members(1) & members(60)); secs = {t: T["as it is"][t][0] for t in HOLDS}; slope = lambda x, y: math.log(secs[y] / secs[x]) / math.log(y / x)
    W = lambda v: None if v[1] is None else dict(mass_g=round(v[0], 1), Nm_per_kg=round(spec["peak_torque_Nm"] / v[0] * 1e3, 1), section=[v[1]["rec"]["round"], v[1]["rec"]["i"]], slots=v[1]["m"]["slots"], poles=v[1]["m"]["poles"], shape=v[1]["m"]["magnet_shape"], lam=v[1]["m"]["lam"], asked_ratio=v[1]["i"], stack_mm=round(v[1]["on_line"]["stack_mm"], 2), ratio=round(v[1]["g"]["ratio"], 2), motor_g=round(v[1]["on_line"]["mass_motor_g"]), gear_g=round(v[1]["on_line"]["mass_gear_g"]), rest_g=round(v[1]["on_line"]["mass_other_g"]), saturation_NI=round(v[1]["NI"]))
    out = {"_what": "analysis/edge/run.py", "kind": "computed", "sections": len(recs), "sections_for_levers": len(sub), "spec": {k: spec[k] for k in ("peak_torque_Nm", "od_mm", "length_mm", "bus_V")}, "hold": "140 N·m dead still, one phase hot, from its own walking temperature to 140 C",
           "seconds": {str(t): W(T["as it is"][t]) for t in HOLDS}, "with_the_shift": W(T["as it is"]["shift"]), "slope_2_to_20": round(slope(2, 20), 3), "grams_2_to_1": round(secs[2] - secs[1], 1), "shared_of_100_at_1_and_60": share, "levers_g": {n: {str(h): gain(h, n) for h in v} for n, v in T.items() if n != "as it is"}}
    (HERE / "front.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    with open(HERE / "seconds.csv", "w", newline="") as f: w = csv.writer(f); w.writerow(["hold_s", "mass_g", "Nm_per_kg", "motor_g", "gear_g", "rest_g", "ratio", "slots", "poles"]); [w.writerow([t] + [x[k] for k in ("mass_g", "Nm_per_kg", "motor_g", "gear_g", "rest_g", "ratio", "slots", "poles")]) for t, x in out["seconds"].items() if x]
    with open(HERE / "levers.csv", "w", newline="") as f: w = csv.writer(f); w.writerow(["lever"] + [f"grams saved at {h} s" if h != "shift" else "grams saved with the two hour shift" for h in list(HOLDS) + ["shift"]]); [w.writerow([n] + list(v.values())) for n, v in out["levers_g"].items()]
    say("slope 2 to 20 s", out["slope_2_to_20"], "| 2 to 1 s saves", out["grams_2_to_1"], "g | shared", share)
if __name__ == "__main__": main()
