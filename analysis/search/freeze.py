#!/usr/bin/env python3
"""From the leading plain cross-section of the search (round 2, number 353) to the machine that is built. Two changes decided on 2026-12-24: magnetic gap 0.40 mm instead of 0.30, and three planets in
stage two instead of four. The section is tuned again round its parent with the gap fixed, every three-planet train of 24 to 29:1 that closes in the drawing with a gear factor of at least 1.2 is tried, and the
stack is set to the hold asked on the time-stepped heat network.   python analysis/search/freeze.py sweep | pick | write | stack | turns | real     writes freeze.json; `write` put version 2 in design/knee.json, `stack` made version 3 of it, `turns` version 4, `real` version 6 (5 is the gears' ring)"""
import json, math, os, pathlib, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); HERE = ROOT / "analysis/search"; F = HERE / "freeze.json"
import numpy as np
GAP, PARENT, HOLD, SEED = .40, (2, 353), 4.3, 353
def parent():
    from knee import compose_all as C
    return next(r["m"] for r in C.sections()[0] if (r["round"], r["i"]) == PARENT)
def tries(n=72):
    """Number 0: rotor kept, bore moved out by the added gap. Number 1: bore kept, rotor smaller. The rest: small seeded steps round number 0."""
    from knee import search as S
    p = parent(); L = []
    for i in range(n):
        g = np.random.default_rng([SEED, i]); m = dict(p, gap_mm=GAP)
        if i != 1: m["stator_id_mm"] += 2 * (GAP - p["gap_mm"])
        if i > 1:
            for k, s in (("magnet_t_mm", .25), ("magnet_arc", .03), ("tooth_w_mm", .2), ("yoke_t_mm", .15), ("back_iron_mm", .2), ("slot_open_mm", .4), ("tip_h_mm", .1), ("tip_taper_mm", .1), ("stator_id_mm", 1.2)): m[k] += g.normal(0, s) * (g.random() < .6)
            m["stator_od_mm"], m["gap_mm"], m["tip_h_mm"], m["tip_taper_mm"], m["slot_open_mm"], m["magnet_arc"] = min(m["stator_od_mm"], 77.3), GAP, max(.45, m["tip_h_mm"]), max(.25, m["tip_taper_mm"]), min(3., max(1.6, m["slot_open_mm"])), min(.95, m["magnet_arc"])
        m = S.finish(m)
        if m: L.append((i, m))
    return L
def field(job):
    from knee import em
    i, m, q, npos = job; r = em.section_map(dict(m), q, npos=npos); r.pop("cog_wave", None); return i, m, json.loads(json.dumps(r, default=float))
def trains(m, room, lo=24., hi=29.):
    """Every light two-stage train with three planets in stage two; the gear search itself is not touched, only its table is asked for three planets."""
    from knee import gear as G, compose_all as C
    full = G._stage_table; G._best_stages.cache_clear(); G._options.cache_clear()
    G._stage_table = lambda od, *a, **k: full(od, *a, **{**k, "n_planets": (3,)}) if od > 60 else full(od, *a, **k)
    out = {}
    try:
        for i in np.arange(lo, hi + .1, .75):
            for g in G.options("planetary2", float(i), peak_torque_Nm=140.0, od_limit_mm=C.LAY.ring2_limit(80.0), inner_od_limit_mm=C.LAY.ring1_limit(m["rotor_id_mm"]), sun_bore_min_mm=6.5, ratio_tol=.04, n=24, stack_mm=5 + min(14, math.floor(room + 1e-6))):
                if g["sf_min"] >= 1.2 and lo <= g["ratio"] <= hi and g["stage2"]["planets"] == 3: out[json.dumps([g["stage1"], g["stage2"]], sort_keys=True)] = g
    finally: G._stage_table = full; G._best_stages.cache_clear(); G._options.cache_clear()
    return sorted(out.values(), key=lambda g: g["mass_total_g"])
def sweep():
    import multiprocessing as mp
    t0 = time.time(); L = tries(); D = json.loads(F.read_text()) if F.exists() else {}
    with mp.get_context("spawn").Pool(3) as P: maps = P.map(field, [(i, m, .75, 3) for i, m in L], chunksize=2)
    D["sections"] = [{"i": i, "m": m, "map": r} for i, m, r in maps]; F.write_text(json.dumps(D)); print(len(maps), "sections", round(time.time() - t0), "s")
def pick(top=3):
    import multiprocessing as mp
    from knee import compose_all as C, motion
    W = motion.duty("bent"); D = json.loads(F.read_text()); spec = C.SPEC; t0 = time.time(); m0 = D["sections"][0]["m"]; T = trains(m0, 5.0); print(len(T), "trains", [(round(g["ratio"], 2), round(g["mass_total_g"], 1), round(g["sf_min"], 2), g["stage1"]["face_mm"], g["stage2"]["face_mm"]) for g in T[:8]], round(time.time() - t0), "s", flush=True)
    def best(secs, trains_, h=HOLD):
        rows, todo = [], []
        for s in secs:
            rec = {"round": 0, "i": s["i"], "m": s["m"], "map": s["map"]}
            for j, g in enumerate(trains_):
                if C.LAY.ring1_limit(s["m"]["rotor_id_mm"]) < g["stage1"]["od_mm"]: continue
                lo = max(4.5, g["stage1"]["face_mm"] - C.stage1_room(s["m"], 0.)); st = np.geomspace(math.ceil(lo * 20) / 20, 24., 4); todo.append((rec, g, len(rows))); rows += [C.row_of(rec, "planetary2", g, x, "hand", h, spec) for x in st]
        hold = C._holds(rows); X = []
        for rec, g, a in todo:
            hh = np.maximum.accumulate(np.maximum(hold[a:a + 4], 1e-3)); st = [r["m"]["stack_mm"] for r in rows[a:a + 4]]
            X.append(C.row_of(rec, "planetary2", g, st[0] if hh[0] >= h else float(np.exp(np.interp(math.log(h), np.log(hh), np.log(st)))), "hand", h, spec))
        Y = C.finish(X, spec); return sorted(((y["mass_kg"] * 1e3, x, y) for x, y in zip(X, Y) if y["still_s"] >= h * .96), key=lambda z: z[0])
    R = best(D["sections"], T[:6]); print("wide", [(z[1]["rec"]["i"], round(z[0], 1), z[2]["limit"], round(z[2]["still_s"], 1), round(z[2]["P_iron_rival"], 1)) for z in R[:12]], round(time.time() - t0), "s", flush=True); lead = [i for i in dict.fromkeys(z[1]["rec"]["i"] for z in R if z[2]["ok"])][:top]
    if 0 not in lead: lead.append(0)
    by = {s["i"]: s for s in D["sections"]}
    with mp.get_context("spawn").Pool(3) as P: fine = P.map(field, [(i, by[i]["m"], 1.5, 6) for i in lead], chunksize=1)
    fine = [{"i": i, "m": m, "map": r} for i, m, r in fine]; print("fine", lead, round(time.time() - t0), "s", flush=True); out = []
    for s in fine:
        n = 0
        for mass, x, y in best([s], T[:14]):
            no = C.drawable(C.wound(x), x["g"], spec)
            if no or not y["ok"]: print("   no:", s["i"], round(x["g"]["ratio"], 2), y["limit"], no[-170:], flush=True); continue
            x = C.to_goal(x, HOLD, spec, W) if y["still_s"] < HOLD * 1.1 else x; lo = x["g"]["stage1"]["face_mm"] - C.stage1_room(s["m"], 0.)
            if x["m"]["stack_mm"] < lo: x = C.row_of(x["rec"], "planetary2", x["g"], math.ceil(lo * 20) / 20, "hand", HOLD, spec)
            y = C.finish([x], spec)[0]; o = C.detail(x, y, HOLD, spec, W); o["rival_case"] = C.rival_case(x, spec); out.append(o); n += 1; m = o["motor"]; g = x["g"]
            print(f"{o['mass_g']:.1f} g  try {s['i']} stack {m['stack_mm']} i {g['ratio']:.2f} {[g['stage1'][k] for k in ('z_sun', 'z_planet', 'z_ring', 'planets', 'm_mm', 'face_mm')]} {[g['stage2'][k] for k in ('z_sun', 'z_planet', 'z_ring', 'planets', 'm_mm', 'face_mm')]} sf {o['gear_sf']} N{m['turns']}/{m['parallel']} still {o['still_copper_s']} low flux {o['still_copper_s_flux_low']} .35 {o['fill']['0.35']['same_stack']} demag {o['demag_margin_80C']} V {o['V_ph_pk']}/{o['V_ph_noload']} of {o['V_ph_limit_42V']} I {o['I_phase_pk']} rival_case {o['rival_case']['heat_W']} {y['limit']} {o['mass_groups_g']} L {o['length_mm']} {round(time.time() - t0)} s", flush=True)
            if n == 2: break
    D["designs"] = sorted(out, key=lambda o: o["mass_g"]); D["fine"] = fine; F.write_text(json.dumps(D, default=float))
def write():
    """The lightest design of `pick` into design/knee.json. The mech block stays as drawn; only what cad/layout.mech_for says must change is changed, and it is printed."""
    from knee import compose_all as C
    o = json.loads(F.read_text())["designs"][0]; P = ROOT / "design/knee.json"; k = json.loads(P.read_text()); mech = dict(k["mech"]); new = C.LAY.mech_for(C.SPEC, o["motor"], o["gear"])
    try: C.LAY.Layout(dict(motor=o["motor"], gear=o["gear"], mech=dict(mech, wall_barrel_mm=new["wall_barrel_mm"])), C.SPEC); change = {"wall_barrel_mm": new["wall_barrel_mm"]}
    except ValueError as e: print("the present mech block does not close:", e); change = {q: v for q, v in new.items() if v != mech.get(q)}
    change = {q: v for q, v in change.items() if v != mech.get(q)}; print("mech changed:", {q: (mech.get(q), v) for q, v in change.items()}); mech.update(change); g = {q: o["gear"][q] for q in ("kind", "ratio", "material", "sun_bore_mm", "stage1", "stage2")}; g["ratio"] = round(g["ratio"], 4)
    d = {"version": 2, "name": "the knee", "_kind": "chosen by the search, computed, not built. Every CAD dimension follows from this file and design/spec.json; nothing else holds a size.",
         "_source": f"analysis/search/freeze.py: search round {PARENT[0]} section {PARENT[1]}, then gap set to {GAP:.2f} mm and tuned again (try {o['sec']} of 72), stage two with three planets, stack set for {HOLD} s of 140 N·m standing dead still at copper fill 0.45", "motor": o["motor"], "gear": g, "mech": mech}
    P.write_text(json.dumps(d, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(d["motor"])); print(json.dumps(d["gear"]))
LOWER = .96      # the second code gives 5.9 and 5.0 % less torque than ours on this section, about 4 % after its magnets are given our shape (lead, 2026-12-24); the rest is not explained
def at(m, g, stack, sm, spec, **kw):
    from knee import compose_all as C, search as S
    return C.row_of({"round": 0, "i": 0, "m": {q: m[q] for q in S.KEYS}, "map": sm}, "planetary2", g, stack, "hand", 0, spec, **{"fill": m["fill"], "turns": m["turns"], "parallel": m["parallel"], **kw})
def hold(x, spec, W, torque=1.):
    """Dead-still hold with every torque of the motor times `torque`: motor constant and saturation torque both go down."""
    from knee import compose_all as C
    return C.full_hold(C.wound(x), dict(x["r"], kM20=x["r"]["kM20"] * torque, sat_T=x["r"]["sat_T"] * torque), x["g"], x["c"], spec, W)
def stack(goal=4.0):
    """Version 3: only the stack and the magnets on it move, until the still hold is at least `goal` seconds with the lower code's torque."""
    from knee import compose_all as C, gear as G, motion, em
    spec = C.SPEC; W = motion.duty("bent"); P = ROOT / "design/knee.json"; k = json.loads(P.read_text()); m = k["motor"]; ev = G.evaluate(k["gear"], 140.0); g = dict(k["gear"], **G._summary(k["gear"], ev)); D = json.loads(F.read_text()); sm = next(s["map"] for s in D["fine"] if em.section_key(s["m"]) == em.section_key(m)); t = m["stack_mm"] - .5; v2 = m["stack_mm"]
    while hold(at(m, g, t, sm, spec), spec, W, LOWER)["still_copper_s"] < goal: t = round(t + .05, 2)
    R = {}
    for name, st, kw in (("version 2", v2, {}), ("version 3", t, {}), ("version 3, fill 0.40", t, {"fill": .40}), ("version 3, fill 0.35", t, {"fill": .35}), ("version 3, fill 0.55", t, {"fill": .55}), ("version 3, 14 turns", t, {"turns": 14})):
        x = at(m, g, st, sm, spec, **kw); y = C.finish([x], spec)[0]; R[name] = {"stack_mm": st, "mass_g": round(x["c"]["mass_g"], 1), "still_s_ours": round(float(hold(x, spec, W)["still_copper_s"]), 2), "still_s_lower_code": round(float(hold(x, spec, W, LOWER)["still_copper_s"]), 2), "length_model_mm": round(x["c"]["length_mm"], 2), "V_ph_pk": round(x["w"][2], 2), "V_ph_noload": round(x["w"][3], 2), "I_phase_pk": round(x["w"][4], 1), "I_fw": round(x["w"][5], 1), "demag_factor_80C": round(y["T_demag_Nm"] / 140, 2), "limit": y["limit"], "P_walk_W": round(float(y["P_walk_W"]), 2)}; print(name, R[name], flush=True)
    m["stack_mm"], m["magnet_len_mm"] = t, round(t + 1.0, 2); k["version"] = 3; k["_source"] = k["_source"].split("; version 3")[0] + f"; version 3: stack {v2} to {t} mm so that the hold is {goal} s with the lower field code's torque ({LOWER} of ours)"; no = C.drawable(m, k["gear"]); print("drawable:", repr(no)); L = C.LAY.Layout(k, spec); print("length by the drawing", round(L.length, 2)); D["stack"] = {"torque_factor": LOWER, "goal_s": goal, "rows": R}; F.write_text(json.dumps(D, default=float)); P.write_text(json.dumps(k, indent=1, ensure_ascii=False) + "\n")
def turns(n=14, strands=3):
    """Version 4: turns per tooth only, same copper in the slot, so the wire gets thicker."""
    from knee import compose_all as C, em
    P = ROOT / "design/knee.json"; k = json.loads(P.read_text()); m = k["motor"]; old = m["turns"]; A = em.motor_map(m)["slot_area_mm2"]; m["turns"], m["strands"] = n, strands; m["strand_mm"] = round(math.sqrt(m["fill"] * A / 2 / n / strands * 4 / math.pi), 3)
    print("slot", round(A, 2), "mm2, wire", strands, "x", m["strand_mm"], "side by side with 12 % enamel", round(strands * m["strand_mm"] * 1.12, 2), "mm, opening", m["slot_open_mm"], "less two liners", round(m["slot_open_mm"] - 2 * m["slot_liner_mm"], 2))
    k["version"] = 4; k["_source"] = k["_source"].split("; version 4")[0] + f"; version 4: {old} to {n} turns, because 42 V at 20 rad/s asked for too much field weakening"; print("drawable:", repr(C.drawable(m, k["gear"]))); P.write_text(json.dumps(k, indent=1, ensure_ascii=False) + "\n")
def real(joint=.02, fill=.445, strand=.511, st=15.55):
    """Version 6: the maker's stator of 24 loose teeth (air of the yoke joints as motor key yoke_joint_mm) and the wire a shop has on the shelf, 24 AWG heavy build; stack longer to hold 4 s again. Motor block only."""
    from knee import compose_all as C, em
    P = ROOT / "design/knee.json"; k = json.loads(P.read_text()); m = k["motor"]; old = m["stack_mm"]; m.update(fill=fill, strands=3, strand_mm=strand, yoke_joint_mm=joint, stack_mm=st, magnet_len_mm=round(st + 1.0, 2)); D = json.loads(F.read_text()); D["fine"] = [s for s in D["fine"] if em.section_key(s["m"]) != em.section_key(m)]
    _, mm, sm = field((0, {q_: m[q_] for q_ in m if q_ in em.SECTION_KEYS + ("lam_t_mm", "yoke_joint_mm")}, 1.5, 6)); D["fine"].append({"i": 0, "m": mm, "map": sm}); F.write_text(json.dumps(D, default=float))
    k["version"] = 6; k["_source"] = k["_source"].split("; version 6")[0] + f"; version 6: 24 loose teeth with {joint} mm of air in each yoke joint, 24 AWG wire (fill {fill}), stack {old} to {st} mm"; print("drawable:", repr(C.drawable(m, k["gear"]))); P.write_text(json.dumps(k, indent=1, ensure_ascii=False) + "\n")
    A = em.scale_map(m, sm)["slot_area_mm2"]; print("fill from the wire", round(2 * m["turns"] * 3 * math.pi / 4 * strand**2 / A, 4)); print([C.chosen_hold(u) for u in (C.LOWER, 1.0)])
if __name__ == "__main__": {"sweep": sweep, "pick": pick, "write": write, "stack": stack, "turns": turns, "real": real}[sys.argv[1]]()
