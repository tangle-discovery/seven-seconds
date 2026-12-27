"""Second half of the search: turns field maps of cross-sections into whole actuators. No fields are solved here.
Run through  python -m knee.search compose   and   python -m knee.search refine.

For every cross-section: DRAWS random designs (gear kind, ratio, stack, winding craft) and TUNED designs, whose stack is solved so that 140 N·m can be held for a set number of seconds with the
lightest gear of two kinds. All of them are kept, good or bad, with the reason they fail."""
import csv, functools, gzip, hashlib, importlib.util, json, math, os, pathlib, sys, time
import numpy as np
from . import em, gear, actuator, thermal, motion, cost
from . import search as S
ROOT, OUT, SEC = S.ROOT, S.OUT, S.SEC
SPEC = json.loads((ROOT / "design/spec.json").read_text())
_l = importlib.util.spec_from_file_location("knee_layout", ROOT / "cad/layout.py"); LAY = importlib.util.module_from_spec(_l); _l.loader.exec_module(LAY)      # the drawing says how large each ring gear may be
IN = {  # every assumption of this step
 "volts": (48.0, "V", "chosen, design/spec.json"), "volts_low": (42.0, "V", "assumed: 13 lithium cells at 3.23 V"), "modulation": (.95, "-", "assumed share of bus/sqrt(3) a real drive reaches"),
 "I_phase_max_A": (120.0, "A peak", "assumed for a 60 mm drive board; settled by the board design"), "copper_hot_C": (140.0, "C", "spec"), "magnet_overhang_mm": (1.0, "mm", "chosen: magnets longer than the stack, both ends together"),
 "fills": ({"needle": .35, "hand": .45, "segment": .55}, "-", "bare copper over whole slot. Outside motors: exoskeleton 0.26 (one round wire, published), CubeMars and Kollmorgen 0.13 to 0.27 by their resistance, TQ segments 0.6 to 0.7 by theirs"),
 "rotor_rpm_max": (12000.0, "rpm", "assumed: greased planetary sun and bonded magnets at 20 rad/s output; strain waves use their catalogue input speed"), "f_elec_max_Hz": (2000.0, "Hz", "assumed: 20 current samples per turn at 40 kHz"),
 "fw_share": (.25, "-", "chosen: at 20 rad/s with no load the drive may weaken the field with up to this share of the peak ampere-turns; without it every design needs about 100 A at 140 N·m whatever its ratio"),
 "hold_cap_s": (7200.0, "s", "longer than this is written as this"),
 "strand_max_mm": (.5, "mm", "chosen, skin and bending"), "gear_fail_sf": (1.0, "-", "static or fatigue margin of knee/gear.py")}
V = {k: v[0] for k, v in IN.items()}
KINDS = {"planetary2": (.30, [13, 16, 19, 22, 24.5, 27, 30, 35, 40, 48, 60]), "stepped": (.22, [8, 10, 12, 13.5, 15, 17, 20, 24]), "planetary1": (.12, [6, 7, 8, 9, 10, 11]), "wolfrom": (.12, [16, 22, 30, 41, 55, 75, 100, 120]), "cycloid": (.12, [10, 14, 18, 25, 33, 45, 60]), "strain": (.12, [80, 100, 120])}
PAGE = {"planetary2": "planet2", "planetary1": "planet1", "stepped": "compound", "wolfrom": "wolfrom", "cycloid": "cyclo", "strain": "strain"}
DRAWS, HOLDS = 8, (1.5, 4., 12.)
W3K = 3000 * math.pi / 30

def sections():
    """Every solved cross-section, unique by its dimensions, failures counted."""
    seen, out, bad = set(), [], 0
    for p in sorted(SEC.glob("r*_*.jsonl.gz")):
        for r in S.records(p):
            k = (r["round"], r["i"])
            if k in seen: continue
            seen.add(k)
            if "failed" in r or not np.all(np.isfinite(r["map"]["T_hot"])): bad += 1; continue
            out.append(r)
    return out, bad

_inner = []
def end_drawn(m):
    """End turn height of cad/layout.py (same construction: half a slot at the yoke, less liner and split)."""
    c, th, li = LAY.C, math.pi / m["slots"], m.get("slot_liner_mm", .25) + .03; y0 = m["tooth_w_mm"] / 2 + li; y = y0; r = m["stator_od_mm"] / 2 - m["yoke_t_mm"] - li
    for _ in range(30): y = math.sqrt(max(r * r - y * y, 0.)) * math.tan(th) - c["coil_split"] / math.cos(th)
    return c["coil_base"] + y - y0
def stage1_room(m, stack):
    """Longest first stage the drawing accepts: stack plus both end turns less a fixed length (bearings, web, carriers), which is read off the drawing once by asking for a stage far too long."""
    if not _inner:
        k = json.loads((ROOT / "design/knee.json").read_text()); k["gear"]["stage1"]["face_mm"] += 10; g_, LAY.Layout.guard = LAY.Layout.guard, lambda s: None
        try: q = LAY.Layout(k, SPEC); _inner.append(q.H + 2 * q.he - q.g1["face_mm"] - (q.z_rim1 - q.z_ring1f - .5))
        finally: LAY.Layout.guard = g_
    return stack + 2 * end_drawn(m) - _inner[0]

def grid(m, kind, hi=30., n=6):
    """Stacks to try, from the shortest that still covers the narrowest first stage."""
    lo = 4.5 if kind != "planetary2" or m["type"] != "in" else max(4.5, math.ceil((4.0 - stage1_room(m, 0.)) * 20 + .01) / 20); return np.geomspace(lo, max(hi, lo + 4), n)

_g = {}
def gears(kind, i, m, stack, spec=SPEC, n=3, fine=False):
    """Cached gear rows. Only the nested two-stage gear cares about the rotor's bore and length; the bore is rounded down, to 2 mm in the wide search and to 1 mm when fine.
    With GEARCACHE set to a folder the rows are kept there under a hash of knee/gear.py and the sizes, so a second run does not search again."""
    bore, st, od = 0., None, spec["od_mm"] - 4
    if kind == "planetary2":
        b = LAY.ring1_limit(m["rotor_id_mm"]) if m["type"] == "in" else m["stator_id_mm"] - 6.0; step = 1 if fine else 2; bore = step * math.floor(b / step); room = stage1_room(m, stack) if m["type"] == "in" else max(stack - 5, 4); od = LAY.ring2_limit(spec["od_mm"])
        if bore < 22 or room < 4: return []                                       # 4 mm is the narrowest gear face
        st = 5 + min(14, math.floor(room + 1e-6))
    k = (kind, i, bore, st, spec["peak_torque_Nm"], od, n)
    if k not in _g:
        c = os.environ.get("GEARCACHE"); f = c and pathlib.Path(c) / (hashlib.md5((_src + repr(k)).encode()).hexdigest() + ".json")
        if f and f.exists(): _g[k] = json.loads(f.read_text()); return _g[k]
        try: _g[k] = gear.options(kind, i, peak_torque_Nm=spec["peak_torque_Nm"], od_limit_mm=od, inner_od_limit_mm=max(bore, 10), sun_bore_min_mm=6.5, ratio_tol=.12, n=n, stack_mm=st)
        except Exception as e: _g[k] = []; print("gear failed", k, repr(e)[:100], flush=True)
        if f: f.parent.mkdir(parents=True, exist_ok=True); t = f.with_suffix(f".{os.getpid()}"); t.write_text(json.dumps(_g[k], default=float)); t.replace(f)
    return _g[k]
_src = (ROOT / "knee/gear.py").read_text()

def winding(m, r1, NI, w_m, spec=SPEC, turns=None, parallel=1):
    """Largest whole number of turns whose voltage fits, at 140 N·m and 8 rad/s with hot copper and at no load with cold magnets. r1 = scale_map at one turn."""
    p = m["poles"] / 2; we = p * w_m; q = lambda k: float(np.interp(NI, r1["curve_NI"], r1[k])); end = (r1["Lq_H"] - r1["curve_pq"][0] / r1["curve_NI"][0]) * NI
    Rh = r1["R20_ohm"] * (1 + .00393 * (V["copper_hot_C"] - 20)); v_pk = math.hypot(we * (q("curve_pq") + end), we * q("curve_pd") + Rh * NI)
    v_nl = p * w_m * spec["speed_no_load_rad_s"] / spec["speed_at_peak_rad_s"] * max(r1["psi_m_Vs"] - V["fw_share"] * NI * r1["Lq_H"], .3 * r1["psi_m_Vs"]); lim = lambda u: V["modulation"] * u / math.sqrt(3); best = None
    G = math.gcd(m["slots"], m["poles"]); G = [a for a in (1, 2, 3, 4, 6) if G % a == 0 and (m["slots"] // 3) % a == 0]
    low = V["volts_low"] * spec["bus_V"] / V["volts"]
    for par in G if turns is None else []:
        n = math.floor(lim(low) / max(v_pk, v_nl) * par)
        if n >= 1 and (best is None or n / par > best[0] / best[1] + 1e-9 or best[0] < 4): best = (min(n, 80), par)
    if turns is not None: best = (int(turns), int(parallel))
    if best is None: best = (1, G[-1])
    n, par = best; e = n / par; w0 = p * w_m * spec["speed_no_load_rad_s"] / spec["speed_at_peak_rad_s"]; at = max(0., r1["psi_m_Vs"] - lim(low) / (e * w0)) / r1["Lq_H"]; return n, par, e * v_pk, e * v_nl, NI / e, at / e

def row_of(rec, kind, g, stack, craft, tuned, spec=SPEC, fill=None, turns=None, parallel=1):
    """One actuator before heat: masses, length, electrical point at 140 N·m."""
    m = dict(rec["m"], stack_mm=round(float(stack), 2), magnet_len_mm=round(float(stack) + V["magnet_overhang_mm"], 2), fill=fill or V["fills"][craft], turns=1, parallel=1, slot_liner_mm=.25); r = em.scale_map(m, rec["map"]); c = actuator.compose(m, r, g, spec)
    w = spec["speed_at_peak_rad_s"]; Tm = float(gear.motor_torque(g, float(spec["peak_torque_Nm"]), w)); wm = w * g["ratio"]; Tmax = r["curve_T80_Nm"][-1]; NI = float(np.interp(Tm, r["curve_T80_Nm"], r["curve_NI"])) if Tm < Tmax else r["curve_NI"][-1] * Tm / Tmax
    return {"rec": rec, "m": m, "r": r, "g": g, "c": c, "kind": kind, "craft": craft, "Tm": Tm, "wm": wm, "NI": NI, "sat": Tm > Tmax, "tuned": tuned, "w": winding(m, r, NI, wm, spec, turns, parallel)}

def heat(rows, shift=False, spec=SPEC):
    """motion's fast thermal network over all rows at once."""
    M = lambda k: np.array([a["m"][k] for a in rows], float); R = lambda k: np.array([a["r"][k] for a in rows], float); keys = ("slots", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "tooth_w_mm", "yoke_t_mm", "tip_h_mm", "stack_mm", "fill", "slot_liner_mm")
    c = {k: M(k) for k in keys}; c.update(inner=np.array([a["m"]["type"] == "in" for a in rows]), kM20=R("kM20"), sat_T=R("sat_T"), sat_n=R("sat_n"), fe_h=R("fe_h"), fe_e=R("fe_e"), J_rotor_kgm2=R("J_rotor_kgm2"), J_rotor=R("J_rotor_kgm2"), ratio=np.array([a["g"]["ratio"] for a in rows]), eta=np.array([1 / (1 + a["g"]["loss_coeff"]) for a in rows]), drag_Nm=np.array([a["g"]["drag_out_Nm"] for a in rows]), turns=np.array([float(a["w"][0]) for a in rows]), parallel=np.array([float(a["w"][1]) for a in rows]),
             gear_g=np.array([a["c"]["mass_gear_g"] for a in rows]), housing_g=np.array([a["c"]["parts_g"].get("motor_housing", 0) + a["c"]["parts_g"].get("front_housing", 0) + a["c"]["parts_g"].get("rear_cover", 0) for a in rows]), board_g=np.array([a["c"]["parts_g"].get("board", 34) for a in rows]), od_mm=np.full(len(rows), float(spec["od_mm"])), length_mm=np.array([a["c"]["length_mm"] for a in rows]))
    out = []
    for i in range(0, len(rows), 6000):
        s = {k: v[i:i + 6000] for k, v in c.items()}; f = thermal.fast(s, motion.duty("bent"), peak_Nm=float(spec["peak_torque_Nm"]), ambient_C=float(spec["ambient_C"])); f = {k: np.broadcast_to(v, (len(s["ratio"]),)) for k, v in f.items() if np.ndim(v) <= 1}
        if shift: f["T_shift_peak_C"] = thermal.fast(s, motion.duty("shift"), peak_Nm=float(spec["peak_torque_Nm"]), ambient_C=float(spec["ambient_C"]))["T_shift_peak_C"]
        out.append(f)
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]}

def draw(recs):
    """Random designs."""
    names = list(KINDS); pr = np.array([KINDS[k][0] for k in names]); pr /= pr.sum(); rows = []
    for rec in recs:
        if rec["round"] > 1: continue
        g = np.random.default_rng([S.SEED, 77, rec["round"], rec["i"]])
        for _ in range(DRAWS):
            for _try in range(6):
                k = str(g.choice(names, p=pr)); i = float(g.choice(KINDS[k][1])); st = float(np.exp(g.uniform(math.log(4), math.log(34)))); o = gears(k, i, rec["m"], st)
                if o: rows.append(row_of(rec, k, o[0], st, str(g.choice(list(V["fills"]), p=[.25, .5, .25])), 0)); break
    return rows

def _holds(rows):
    h = np.nan_to_num(heat(rows)["hold_still_s"]); return np.where([a["sat"] for a in rows], 0., np.minimum(h, V["hold_cap_s"]))

def tune(recs):
    """Two nested planetaries and one stepped gear per cross-section (from round 2 on four nested planetaries, the layout of the drawing), hand-wound. A grid of stacks gives the still hold time, and the stacks that hold for HOLDS seconds are read off it and evaluated too. The grid rows stay in the list."""
    rows, todo = [], []
    for rec in recs:
        n = rec["i"]
        for k, i in (("planetary2", [19, 22, 24.5, 27][n % 4]), ("planetary2", [27, 30, 35, 22][n % 4]), ("stepped", [12, 13.5, 15, 17][n % 4])) if rec["round"] == 1 else (("planetary2", 24.5), ("planetary2", 27), ("planetary2", 28.5), ("planetary2", 30)):
            L = [(st, gears(k, i, rec["m"], st)) for st in grid(rec["m"], k)]; L = [(st, o[0]) for st, o in L if o]
            if len(L) > 1: todo.append((rec, k, i, len(rows), len(L))); rows += [row_of(rec, k, o, st, "hand", 0) for st, o in L]
    if not rows: return []
    return rows + stacks_for(rows, _holds(rows), todo, HOLDS)

def stacks_for(rows, hold, todo, goals, fine=False):
    more = []
    for rec, k, i, a, n, *j in todo:
        j_ = j[0] if j else 0
        h = np.maximum.accumulate(np.maximum(hold[a:a + n], 1e-3)); st = np.array([r["m"]["stack_mm"] for r in rows[a:a + n]])
        for goal in goals:
            if h[-1] < goal or h[0] >= goal: continue
            j = int(np.argmax(h >= goal)); x = math.log(goal * 1.02 / h[j - 1]) / math.log(h[j] / h[j - 1]); s1 = float(st[j - 1] * (st[j] / st[j - 1]) ** min(x, 1.)); o = gears(k, i, rec["m"], s1, fine=fine)
            if len(o) > j_: more.append(row_of(rec, k, o[j_], s1, "hand", goal))
    return more

AIMS = (1., 1.5, 2., 2.5, 3., 4., 6., 8., 10., 15.)
def leaders(L, per=10, goals=AIMS):
    """Cross-sections of the lightest designs in the drawing's layout at each hold time."""
    good = sorted((d for d in L if d["ok"] and d["mass_drawn"]), key=lambda d: d["mass_kg"]); keep = []
    for h in goals:
        lead = []
        for d in good:
            q = (d["round"], d["sec"])
            if d["still_s"] >= h and q not in lead: lead.append(q)
            if len(lead) == per: break
        keep += [q for q in lead if q not in keep]
    return keep

def polish(recs, L, goals=AIMS, keep=None, ranks=1):
    """The cross-sections that lead at each hold time get every ratio and every goal, nested planetary only: that is the layout the drawing knows."""
    by = {(r["round"], r["i"]): r for r in recs}; keep = list(keep) if keep is not None else leaders(L, goals=goals)
    rows, todo = [], []
    for q in keep:
        rec = by[q]
        for i in (17, 19, 20.5, 22, 23, 24.5, 26, 27, 28.5, 30, 32.5, 35):
            for j in range(ranks):
                G = [(st, gears("planetary2", i, rec["m"], st, fine=True)) for st in grid(rec["m"], "planetary2", 24., 5)]; G = [(st, o[j]) for st, o in G if len(o) > j]
                if len(G) > 1: todo.append((rec, "planetary2", i, len(rows), len(G), j)); rows += [row_of(rec, "planetary2", o, st, "hand", 0) for st, o in G]
    print(len(keep), "leading cross-sections,", len(rows), "grid rows", flush=True); return rows + stacks_for(rows, _holds(rows), todo, goals, True) if rows else []

COLS = [  # name, what it is
 ("id", "design number"), ("round", "1 = wide draw, 2 = bred from the front"), ("sec", "cross-section number inside its round"), ("tuned_s", "0 = random draw; else stack was solved for this many seconds of hold"),
 ("runner", "in = rotor inside, out = rotor outside"), ("slots", ""), ("poles", ""), ("r_so", "stator outer radius mm"), ("r_si", "stator inner radius mm"), ("r_ro", "rotor outer radius mm"), ("r_ri", "rotor inner radius mm, back iron included"), ("gap", "magnetic gap mm"), ("h_mag", "magnet thickness mm"), ("mag_arc", "magnet width, share of a pole pitch"), ("mag_kind", "radial, parallel, bread, flat, halbach"), ("grade", "magnet grade"), ("w_tooth", "tooth width mm"), ("h_yoke", "stator yoke mm"), ("h_back", "rotor back iron mm"), ("w_slot_open", "slot opening mm"), ("tip_h", "straight part of the tooth tip mm"), ("tip_taper", "sloped part mm"), ("lam", "stator sheet"), ("l_stack", "stack length mm"), ("fill", "bare copper over whole slot"),
 ("turns", "turns per tooth"), ("paths", "parallel paths"), ("strands", "wires in hand"), ("strand_mm", "bare wire diameter mm"),
 ("gear", "planet1, planet2, compound, wolfrom, cyclo, strain"), ("nested", "1 = first stage sits in the motor's bore"), ("ratio", "")] + [(f"s{a}_{b}", "teeth, planets, module mm of stage " + str(a)) for a in (1, 2) for b in ("zs", "zp", "zr", "n", "m")] + [("gear_sf", "lowest margin of the gear"), ("gear_eta", "gear efficiency at peak"),
 ("r_house", "housing outer radius mm"), ("len_total", "whole length mm"), ("mass_kg", "everything counted, knee/actuator.py"), ("m_motor_g", ""), ("m_gear_g", ""), ("m_other_g", ""), ("T_peak", "output torque asked, N·m"), ("Nm_per_kg", ""), ("peak_s", "seconds at that torque from walking-warm to 140 C at the hottest copper"), ("still_s", "same with the joint perfectly still: one phase carries two thirds of the heat"), ("first_s", "the shortest of moving copper, still copper and bridge switches"), ("P_walk_W", "copper loss walking, bent-knee robot walk"), ("T_walk_C", "hottest copper walking"), ("T_house_walk_C", ""), ("T_shift_C", "hottest copper in the hard shift (edge.md demand B)"), ("cont_Nm", "output torque held for ever, still 25 C air, copper limit"), ("cost", "USD at 10,000, knee/cost.py"), ("cost_100", "USD each at 100 pieces, knee/cost.py"),
 ("k_cu", "copper loss W per (N·m output)^2 at 20 C, low torque"), ("T_sat", "output N·m of the saturation law"), ("n_sat", ""), ("P_other_stand_W", "board and iron, standing"), ("C_w", "J/K winding"), ("C_h", "J/K body"), ("R_wh", "K/W winding to body"), ("R_ha", "K/W body to still air"), ("beta", "K/W hot spot over mean winding"),
 ("R_wh_still", "K/W, joint still"), ("beta_still", "K/W, joint still"), ("fe_h", "iron loss W per rad/s of rotor"), ("fe_e", "iron and magnet eddy loss W per (rad/s)^2"), ("gear_loss_coeff", "gear loss torque over output torque"), ("gear_drag_Nm", "gear drag at the output"), ("P_iron_rival", "iron W at 3,000 motor rpm"), ("P_gear_rival", "gear W at 17.5 N·m, 3,000 motor rpm"), ("kM", "N·m/sqrt(W) motor alone, 20 C"), ("T_motor", "motor torque at peak, N·m"), ("I_phase_pk", "A peak at 140 N·m"), ("I_fw", "A peak of field weakening needed at 20 rad/s no load on 42 V"), ("mass_drawn", "1 = the housing mass model of this layout is fitted to our own drawing; 0 = not checked by a drawing (outer runners, other gears)"), ("switch_still_s", "seconds until the bridge switches are too hot, joint still"), ("I_bus", "A at 140 N·m and 8 rad/s"), ("V_ph_pk", "V peak per phase at 140 N·m, 8 rad/s, hot copper"), ("V_ph_noload", "V peak per phase at 20 rad/s, cold magnets, field weakened by at most a quarter of the peak ampere-turns"), ("ok_48V", "both fit 48 V"), ("ok_42V", "both fit 42 V"), ("J_rotor", "kg m2"), ("J_reflected", "kg m2 at the knee"), ("T_landing", "N·m through the gear when a foot lands, knee.motion.impact"), ("rpm_noload", "rotor rpm at the no-load speed asked"), ("f_elec_Hz", "electrical frequency there"), ("B_tooth", "T, no load"), ("lobes", "gcd(slots, poles): lobes of the radial pull"), ("f_ring_Hz", "ring mode with that many lobes, 0 above 6"), ("knee_rad_s_ring", "knee speed at which twice the electrical frequency meets it"),
 ("T_demag_Nm", "output torque at which 1 % of the magnet reaches its knee at 80 C"), ("limit", "what stops it first"), ("ok", "1 = fits, holds torque, volts, gear, demagnetisation"), ("front", "1 = no design that works is both lighter and longer lasting (still_s)"), ("front_drawn", "the same among designs with mass_drawn = 1: the winner comes from these"), ("chosen", "1 = the machine in design/knee.json, the one that is drawn; its section was tuned after the search (analysis/search/freeze.py)")]

_land = []
def landing(Jr):
    """Peak gear torque of a landing against reflected inertia, from knee.motion.impact at seven points."""
    if not _land: x = [.005, .015, .03, .06, .12, .25, .6]; _land.extend([x, [max(motion.impact(J_rotor=j / 625, ratio=25., case=k)["torque_Nm"] for k in ("landing", "stop")) for j in x]])
    return float(np.interp(Jr, *_land))

def ring_mode(m, lobes):
    """Free thin-ring bending mode (Hoppe) of yoke plus 1.2 mm aluminium, teeth and copper as dead mass."""
    if lobes < 2 or lobes > 6: return 0.
    R = (m["stator_od_mm"] / 2 - m["yoke_t_mm"] / 2 if m["type"] == "in" else m["stator_id_mm"] / 2 + m["yoke_t_mm"] / 2) * 1e-3; h = m["yoke_t_mm"] * 1e-3; EI = 1.9e11 * h**3 / 12 + 7e10 * .0012 * (h / 2 + .0006) ** 2; mass = 7650 * h + 2700 * .0012 + 5500 * (abs(m["stator_od_mm"] - m["stator_id_mm"]) / 2 - m["yoke_t_mm"]) * 1e-3
    return lobes * (lobes**2 - 1) / math.sqrt(lobes**2 + 1) * math.sqrt(EI / (mass * R**4)) / 2 / math.pi

def stage_cols(g):
    z = {f"s{a}_{b}": 0 for a in (1, 2) for b in ("zs", "zp", "zr", "n", "m")}; f = lambda a, s: z.update({f"s{a}_zs": s["z_sun"], f"s{a}_zp": s["z_planet"], f"s{a}_zr": s["z_ring"], f"s{a}_n": s["planets"], f"s{a}_m": s["m_mm"]}); k = g["kind"]
    if k == "planetary2": f(1, g["stage1"]); f(2, g["stage2"])
    elif k == "planetary1": f(2, g["stage2"])
    elif k == "stepped": z.update(s1_zs=g["z_sun"], s1_zp=g["z_p1"], s1_n=g["planets"], s1_m=g["m1_mm"], s2_zp=g["z_p2"], s2_zr=g["z_ring"], s2_n=g["planets"], s2_m=g["m2_mm"])
    elif k == "wolfrom": z.update(s1_zs=g["z_sun"], s1_zp=g["z_p1"], s1_zr=g["z_ring1"], s1_n=g["planets"], s1_m=g["m_mm"], s2_zp=g["z_p2"], s2_zr=g["z_ring2"], s2_n=g["planets"], s2_m=g["m_mm"])
    elif k == "cycloid": z.update(s1_zs=g["lobes"], s1_zr=g["pins"], s1_n=g["discs"], s1_m=round(g["ecc_mm"], 3))
    else: r = g.get("row", {}); z.update(s1_zs=int(round(2 * g["ratio"])), s1_zr=int(round(2 * g["ratio"])) + 2, s1_n=1)
    return z

def finish(rows, spec=SPEC):
    f = heat(rows, shift=True, spec=spec); usd, usd100 = (cost.many([({"motor": a["m"], "gear": a["g"]}, a["c"]["parts_g"]) for a in rows], qty=q) for q in (10000, 100)); L = []
    for n, a in enumerate(rows):
        m, r, g, c = a["m"], a["r"], a["g"], a["c"]; N, par, vpk, vnl, I, Ifw = a["w"]; lim = lambda u: V["modulation"] * u / math.sqrt(3); At = m["fill"] * r["slot_area_mm2"] / 2 / N; ns = max(1, math.ceil(At / (math.pi / 4 * V["strand_max_mm"] ** 2))); hold = min(float(np.nan_to_num(f["hold_peak_s"][n])), V["hold_cap_s"]); lob = math.gcd(m["slots"], m["poles"]); fr = ring_mode(m, lob); ratio = g["ratio"]
        cu = r["cop_W_per_AT2"] * a["NI"] ** 2 * (1 + .00393 * 120); low = V["volts_low"] * spec["bus_V"] / V["volts"]; volts = max(vpk, vnl) <= lim(low) * 1.0001; w0 = spec["speed_no_load_rad_s"] * ratio; rpm = w0 * 30 / math.pi; fe = w0 * m["poles"] / 4 / math.pi; Jr = (r["J_rotor_kgm2"] + g["inertia_kgm2_at_motor"]) * ratio**2; land = landing(Jr) * spec["peak_torque_Nm"] / SPEC["peak_torque_Nm"]; rmax = g.get("row", {}).get("max_input_rpm", V["rotor_rpm_max"]); demag = a["Tm"] > r["T_max_demag_Nm"] and r["T_max_demag_Nm"] < r["curve_T80_Nm"][-1]
        why = "length" if c["length_mm"] > spec["length_mm"] else "speed" if rpm > rmax or fe > V["f_elec_max_Hz"] else "saturation" if a["sat"] else "gear" if g["sf_min"] < V["gear_fail_sf"] else "impact" if land > gear.OVERLOAD * spec["peak_torque_Nm"] else "demag" if demag else "volts" if (not volts or I > V["I_phase_max_A"]) else "heat"; ok = int(why == "heat")
        d = {"round": a["rec"]["round"], "sec": a["rec"]["i"], "tuned_s": a["tuned"], "runner": m["type"], "slots": m["slots"], "poles": m["poles"], "r_so": m["stator_od_mm"] / 2, "r_si": m["stator_id_mm"] / 2, "r_ro": m["rotor_od_mm"] / 2, "r_ri": m["rotor_id_mm"] / 2, "gap": m["gap_mm"], "h_mag": m["magnet_t_mm"], "mag_arc": m["magnet_arc"], "mag_kind": m["magnet_shape"], "grade": m["magnet_grade"], "w_tooth": m["tooth_w_mm"], "h_yoke": m["yoke_t_mm"], "h_back": m["back_iron_mm"], "w_slot_open": m["slot_open_mm"], "tip_h": m["tip_h_mm"], "tip_taper": m["tip_taper_mm"], "lam": m["lam"], "l_stack": m["stack_mm"], "fill": m["fill"], "turns": N, "paths": par, "strands": ns, "strand_mm": math.sqrt(At / ns * 4 / math.pi),
             "gear": PAGE[a["kind"]], "nested": int(a["kind"] == "planetary2"), "ratio": ratio, **stage_cols(g), "gear_sf": g["sf_min"], "gear_eta": g["efficiency"], "r_house": spec["od_mm"] / 2, "len_total": c["length_mm"], "mass_kg": c["mass_g"] / 1e3, "m_motor_g": c["mass_motor_g"], "m_gear_g": c["mass_gear_g"], "m_other_g": c["mass_other_g"], "T_peak": spec["peak_torque_Nm"], "Nm_per_kg": spec["peak_torque_Nm"] / c["mass_g"] * 1e3, "peak_s": 0. if a["sat"] else hold, "first_s": 0. if a["sat"] else min(float(np.nan_to_num(f["hold_first_s"][n])), V["hold_cap_s"]), "still_s": 0. if a["sat"] else min(float(np.nan_to_num(f["hold_still_s"][n])), V["hold_cap_s"]), "P_walk_W": f["P_walk_W"][n], "T_walk_C": f["T_walk_hot_C"][n], "T_house_walk_C": f["T_walk_house_C"][n], "T_shift_C": f["T_shift_peak_C"][n], "cont_Nm": f["continuous_Nm"][n], "cost": float(usd[n]), "cost_100": float(usd100[n]),
             "k_cu": f["loss_per_Nm2"][n], "T_sat": f["tau_sat"][n], "n_sat": f["sat_n"][n], "P_other_stand_W": f["P_board"][n], "C_w": f["C_w"][n], "C_h": f["C_h"][n], "R_wh": f["R_wh"][n], "R_ha": f["R_ha_still"][n], "beta": f["beta"][n], "fe_h": r["fe_h"], "fe_e": r["fe_e"], "gear_loss_coeff": g["loss_coeff"], "gear_drag_Nm": g["drag_out_Nm"], "P_iron_rival": r["fe_h"] * W3K + r["fe_e"] * W3K**2, "P_gear_rival": (g["drag_out_Nm"] + g["loss_coeff"] * 17.5) * W3K / ratio, "R_wh_still": f["R_wh_still"][n], "beta_still": f["beta_still"][n], "kM": r["kM20"], "T_motor": a["Tm"], "I_phase_pk": I, "I_fw": Ifw, "mass_drawn": int(m["type"] == "in" and a["kind"] == "planetary2"), "switch_still_s": min(float(np.nan_to_num(f["switch_still_s"][n])), V["hold_cap_s"]), "I_bus": (a["Tm"] * a["wm"] + cu) / spec["bus_V"], "V_ph_pk": vpk, "V_ph_noload": vnl, "ok_48V": int(max(vpk, vnl) <= lim(spec["bus_V"]) * 1.0001), "ok_42V": int(volts), "J_rotor": r["J_rotor_kgm2"] + g["inertia_kgm2_at_motor"], "J_reflected": Jr, "T_landing": land, "rpm_noload": rpm, "f_elec_Hz": fe, "B_tooth": r["B_tooth_T"], "lobes": lob, "f_ring_Hz": fr, "knee_rad_s_ring": fr * 2 * math.pi / m["poles"] / ratio if fr else 0., "T_demag_Nm": r["T_max_demag_Nm"] * ratio * g["efficiency"], "limit": why, "ok": ok, "front": 0, "front_drawn": 0, "chosen": 0}
        L.append(d)
    return L

def front(L, col="front"):
    """Lightest design for each hold time: no other ok design is both lighter and longer lasting."""
    o = sorted((i for i, d in enumerate(L) if d["ok"] and (col == "front" or d["mass_drawn"])), key=lambda i: (L[i]["mass_kg"], -L[i]["still_s"])); best = 0.; F = []
    for i in o:
        if L[i]["still_s"] > best * 1.0001: best = L[i]["still_s"]; L[i][col] = 1; F.append(i)
    return F

def chosen_row(spec=SPEC):
    """The machine of design/knee.json as one more row, from its own field map."""
    k = json.loads((ROOT / "design/knee.json").read_text()); m = k["motor"]; T = float(spec["peak_torque_Nm"]); ev = gear.evaluate(k["gear"], T); g = dict(k["gear"], **gear._summary(k["gear"], ev)); f = OUT / "freeze.json"; D = json.loads(f.read_text()) if f.exists() else {}
    sm = next((s["map"] for s in D.get("fine", []) if em.section_key(s["m"]) == em.section_key(m)), None) or em.section_map(dict(m), 1.5, npos=6)
    a = row_of({"round": 0, "i": 0, "m": {q: m[q] for q in S.KEYS + ["yoke_joint_mm"] if q in m}, "map": sm}, "planetary2", g, m["stack_mm"], "hand", 0, spec, m["fill"], m["turns"], m["parallel"]); d = finish([a], spec)[0]; d["chosen"] = 1; d["strands"], d["strand_mm"] = m["strands"], m["strand_mm"]; return d

def rechoose():
    """design/knee.json changed: puts its new row in place of the old one in designs.csv.gz and sheet.csv, nothing else is worked again."""
    d = chosen_row()
    for f in (OUT / "designs.csv.gz", OUT / "sheet.csv"):
        op = lambda mode: gzip.open(f, mode + "t", newline="", compresslevel=6) if f.suffix == ".gz" else open(f, mode, newline="")
        with op("r") as h: R = list(csv.reader(h))
        c = R[0].index("chosen"); i = next(n for n, r in enumerate(R) if n and r[c] == "1"); d["id"] = int(R[i][0]); R[i] = [str(SIG(d[k])) for k in R[0]]
        with op("w") as h: csv.writer(h).writerows(R)
    print("chosen row", d["id"], round(d["mass_kg"] * 1e3, 1), "g", d["turns"], "turns, limit", d["limit"])

def _lower(): r = json.loads((ROOT / "analysis/second/final2d_check.json").read_text())["rows"][-1]; return min(1., 1.014 * r["second_2d_Nm"] / r["ours_2d_Nm"])
LOWER = _lower()     # the second field code's torque over ours at the peak, with its magnets given our shape (+1.4 %): the same rule as second_code() in knee/headline.py. About 3 % of it is not explained
def chosen_hold(torque=LOWER, fill=None, design=None, spec=SPEC):
    """Seconds the machine of design/knee.json holds its peak torque dead still from the G1 walk, copper to 140 C, on the time-stepped heat network. torque = share of our own field torque (1 = ours, LOWER = the
    second code's); fill = bare copper over the slot, None = the design's. Returns {still_s, by, torque_share, fill, mass_g, kM}. About a second, no field is solved while freeze.json holds the section's map."""
    k = design or json.loads((ROOT / "design/knee.json").read_text()); m = dict(k["motor"]); f = OUT / "freeze.json"; D = json.loads(f.read_text()) if f.exists() else {}; ev = gear.evaluate(k["gear"], float(spec["peak_torque_Nm"])); g = dict(k["gear"], **gear._summary(k["gear"], ev))
    sm = next((s["map"] for s in D.get("fine", []) if em.section_key(s["m"]) == em.section_key(m)), None) or em.section_map(dict(m), 1.5, npos=6); fill = fill or m["fill"]
    x = row_of({"round": 0, "i": 0, "m": {q: m[q] for q in S.KEYS + ["yoke_joint_mm"] if q in m}, "map": sm}, "planetary2", g, m["stack_mm"], "hand", 0, spec, fill, m["turns"], m["parallel"]); e = full_hold(wound(x), dict(x["r"], kM20=x["r"]["kM20"] * torque, sat_T=x["r"]["sat_T"] * torque), g, x["c"], spec)
    return {"still_s": round(float(min(e["still_copper_s"], e["still_switch_s"])), 2), "by": "copper" if e["still_copper_s"] <= e["still_switch_s"] else "switches", "torque_share": torque, "fill": fill, "mass_g": round(x["c"]["mass_g"], 1), "kM": round(float(x["r"]["kM20"]) * torque, 4)}

def _keep(f):
    """Remembers the answers of a gear formula asked for single teeth: the gear search asks the same few hundred thousands of times."""
    c = functools.lru_cache(300000)(f)
    def g(*a, **k):
        try: return c(*a, **k)
        except TypeError: return f(*a, **k)                                      # arrays cannot be remembered
    return g
def _start(): gear._form, gear._eps = _keep(gear._form), _keep(gear._eps)
def _wide(recs): rows = draw(recs); n = len(rows); rows += tune(recs); L = finish(rows) if rows else []; return L[:n], [d for d in L[n:] if not d["tuned_s"]], [d for d in L[n:] if d["tuned_s"]]
def _lead(recs): rows = polish(recs, [], keep=[(r["round"], r["i"]) for r in recs]); L = finish(rows) if rows else []; return [d for d in L if not d["tuned_s"]], [d for d in L if d["tuned_s"]]

def compose(workers=3):
    """Everything again from the kept field maps, in a few processes. Every step works one cross-section at a time and the parts are put back in the order of one process, so the number of workers does not change the result."""
    import multiprocessing as mp
    t0 = time.time(); say = lambda *a: print(*a, round(time.time() - t0), "s", flush=True); recs, bad = sections(); say(len(recs), "cross-sections,", bad, "failed"); cut = lambda R, n: [R[i:i + n] for i in range(0, len(R), n)]; L = []
    with mp.get_context("spawn").Pool(workers, _start) as P:
        parts = []
        for x in P.imap(_wide, cut(recs, 50)): parts.append(x); say(50 * len(parts), "sections") if len(parts) % 6 == 0 else None
        for k in range(3): L += [d for x in parts for d in x[k]]
        say(len(L), "designs, random and tuned"); by = {(r["round"], r["i"]): r for r in recs}; keep = leaders(L); say(len(keep), "leading cross-sections"); parts = P.map(_lead, cut([by[q] for q in keep], 3), 1)
        for k in range(2): L += [d for x in parts for d in x[k]]
    say(len(L), "with the leaders worked out"); L.append(chosen_row())
    for i, d in enumerate(L): d["id"] = i + 1
    F = front(L); FD = front(L, "front_drawn"); write(OUT / "designs.csv.gz", L); sheet(len(recs), bad); show(L, F); print("--- layout of the drawing only"); show(L, FD, 20); say("done"); return L

def sheet(n_sections=None, bad=0, rows=12500):
    """sheet.csv, its notes and the column list from designs.csv.gz: both fronts, the chosen machine, the lightest 5 % that work and a seeded random draw of the rest, failures included."""
    with gzip.open(OUT / "designs.csv.gz", "rt", newline="") as f: R = list(csv.reader(f))
    c = {k: i for i, k in enumerate(R[0])}; D = R[1:]; ok = [float(r[c["mass_kg"]]) for r in D if r[c["ok"]] == "1"]; cut = float(np.quantile(ok, .05)) if ok else 0.; must = {i for i, r in enumerate(D) if "1" in (r[c["front"]], r[c["front_drawn"]], r[c["chosen"]]) or (r[c["ok"]] == "1" and float(r[c["mass_kg"]]) < cut)}
    rest = [i for i in range(len(D)) if i not in must]; pick_ = sorted(must | set(np.random.default_rng(1).choice(rest, max(0, min(len(rest), rows - len(must))), replace=False).tolist()))
    with open(OUT / "sheet.csv", "w", newline="") as f: csv.writer(f).writerows([R[0]] + [D[i] for i in pick_])
    lim = {}; [lim.__setitem__(r[c["limit"]], lim.get(r[c["limit"]], 0) + 1) for r in D]; secs = {(r[c["round"]], r[c["sec"]]) for r in D}
    meta = {"designs": len(D), "cross_sections": n_sections or len(sections()[0]), "cross_sections_with_a_design": len(secs - {("0", "0")}), "sections_failed": bad, "sheet_rows": len(pick_), "ok": len(ok), "limits": lim, "assumptions": {k: {"value": v[0], "unit": v[1], "kind": v[2]} for k, v in IN.items()}, "end_loss_under_load_mm": em.END_SAT_MM, "loss_law": "P = k_cu T^2 (1 + (T/T_sat)^n_sat)^2 (1 + 0.00393 (Tw - 20)); T output N·m; hot spot = Tw + beta/R_wh (Tw - Th)", "columns": dict(COLS), "sheet_choice": "all designs on both fronts, the chosen machine, the lightest 5 % that work, and a seeded random draw of the rest, failures included", "torque_basis": "our own field code; the second code gives about 4 % less on the chosen section (compose_all.LOWER), which takes about an eighth off its hold", "seed": S.SEED}
    (OUT / "sheet.meta.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False)); (OUT / "columns.md").write_text("# Columns of designs.csv.gz and sheet.csv\n\nWritten by knee/compose_all.py. One row is one whole actuator. Lengths mm, otherwise SI unless said.\n\n" + "\n".join(f"- `{c_}` {t}" for c_, t in COLS) + "\n")
    print(json.dumps({k: meta[k] for k in ("designs", "cross_sections", "ok", "limits", "sheet_rows")}), flush=True)

SIG = lambda v: v if isinstance(v, (int, str)) else ("0" if v == 0 or not np.isfinite(v) else f"{float(v):.4g}")
def write(path, L):
    names = [c for c, _ in COLS]
    with (gzip.open(path, "wt", newline="", compresslevel=6) if str(path).endswith("gz") else open(path, "w", newline="")) as f: w = csv.writer(f); w.writerow(names); w.writerows([SIG(d[c]) for c in names] for d in L)

def show(L, F, n=14):
    for i in F[:: max(1, len(F) // n)]: d = L[i]; print(f"{d['mass_kg']*1e3:6.0f} g {d['Nm_per_kg']:5.0f} N·m/kg still {d['still_s']:6.1f} s, moving {d['peak_s']:6.1f}, switches {d['switch_still_s']:5.1f}  {d['runner']:3s} {d['slots']}/{d['poles']} {d['mag_kind']:8s} {d['grade']:5s} {d['lam']:9s} stack {d['l_stack']:4.1f} fill {d['fill']} {d['gear']:8s} {d['ratio']:5.1f} L {d['len_total']:4.1f} walk {d['P_walk_W']:4.1f} W {d['T_walk_C']:3.0f} C  N {d['turns']}/{d['paths']} I {d['I_phase_pk']:3.0f} A  {d['cost']:.0f} $")

def evaluate(section_map_record, stack, fill, turns, gear_row, spec=SPEC, parallel=1, check_exact=False):
    """One design, everything: the same columns as designs.csv.gz as numbers, plus "motor" and "map" for CAD and the checks. turns=None lets the code choose. check_exact also runs the full thermal network."""
    a = row_of(section_map_record, gear_row["kind"], gear_row, stack, "hand", 0, spec, fill, turns, parallel); d = finish([a], spec)[0]; d["id"] = 0; m = dict(a["m"], turns=d["turns"], parallel=d["paths"], strands=d["strands"], strand_mm=round(d["strand_mm"], 3), connection="star"); d["motor"] = m; d["map"] = em.scale_map(m, section_map_record["map"]); d["parts_g"] = a["c"]["parts_g"]
    if check_exact: d["peak_s_exact"] = float(thermal.hold_time({"motor": m, "em": d["map"], "gear": gear_row}, float(spec["peak_torque_Nm"])))
    return d

def scaled(rec, od_mm):
    """The same cross-section at another housing diameter. In 2-D the field is unchanged when every size and the ampere-turns grow by s: torque, areas and iron loss per metre go with s^2, inertia and
    magnet eddy loss with s^4, flux per turn with s. None when the gap or tooth gets too small to make."""
    s = od_mm / 80.0
    if abs(s - 1) < 1e-6: return rec
    m = {k: (round(v * s, 3) if k.endswith("_mm") and k != "lam_t_mm" else v) for k, v in rec["m"].items()}; q = dict(rec["map"]); f = lambda k, n: q.__setitem__(k, [x * s**n for x in q[k]] if isinstance(q[k], list) else q[k] * s**n)
    for k, n in (("NI", 1), ("T_hot", 2), ("T_ark", 2), ("T_cold_low", 2), ("pd", 1), ("pq", 1), ("psi_hot", 1), ("psi_cold", 1), ("slot_area_mm2", 2), ("fe_h", 2), ("fe_e", 2), ("mag_e", 4), ("cogging_pp", 2), ("J_per_m", 4)): f(k, n)
    m["end_sat_mm"] = em.END_SAT_MM * s; q["area_mm2"] = {k: v * s * s for k, v in q["area_mm2"].items()}; return None if m["gap_mm"] < .3 or m["tooth_w_mm"] < 1.3 else {**rec, "m": m, "map": q}

def pick(spec=SPEC, records=None, wants=None):
    """Best designs for another specification from cross-sections already solved. wants: hold_s (default spec peak_hold_s_min), n, kinds, fill, sections (how many cross-sections to try, default 400).
    Returns whole designs like evaluate(), lightest first; [] when nothing fits, and pick.last says what stopped them."""
    w = {"hold_s": spec.get("peak_hold_s_min", 2.0), "n": 5, "kinds": ("planetary2", "stepped"), "fill": None, "sections": 400, "hold": "hold_still_s", **(wants or {})}; recs = records or sections()[0]; f = OUT / "designs.csv.gz"
    if f.exists() and len(recs) > w["sections"]:                                   # start with the cross-sections that did best in the big search
        best = {}
        for d in csv.DictReader(gzip.open(f, "rt")):
            if d["ok"] == "1": k = (int(d["round"]), int(d["sec"])); best[k] = min(best.get(k, 9e9), float(d["mass_kg"]) / max(1e-3, min(float(d["peak_s"]), 4 * w["hold_s"])) ** .12)
        recs = sorted(recs, key=lambda r: best.get((r["round"], r["i"]), 9e9))
    recs = [r for r in (scaled(r, spec["od_mm"]) for r in recs) if r][:w["sections"]]; rows, why = [], {}      # scaled first: a small motor drops the sections whose teeth get too thin to make
    for st in np.geomspace(4, max(6., spec["length_mm"] - 34), 9):
        for rec in recs:
            for k in w["kinds"]:
                for i in KINDS[k][1][1:-2:2]:
                    o = gears(k, i, rec["m"], st, spec, 1)
                    if o: a = row_of(rec, k, o[0], st, "hand", 0, spec, w["fill"]); (rows.append(a) if a["c"]["length_mm"] <= spec["length_mm"] and not a["sat"] else why.__setitem__("length or saturation", why.get("length or saturation", 0) + 1))
    if not rows: pick.last = why; return []
    h = heat(rows, spec=spec)[w["hold"]]; good = sorted((a for a, x in zip(rows, h) if np.nan_to_num(x) >= w["hold_s"]), key=lambda a: a["c"]["mass_g"]); out = []
    for a in good[: 40 * w["n"]]:
        d = evaluate(a["rec"], a["m"]["stack_mm"], a["m"]["fill"], None, a["g"], spec); d["gear_row"] = a["g"]
        if d["ok"]: out.append(d)
        else: why[d["limit"]] = why.get(d["limit"], 0) + 1
        if len(out) >= w["n"]: break
    pick.last = {"tried": len(rows), "held": len(good), "refused": why}; return out
pick.last = {}

def drawable(m, g, spec=SPEC):
    """Empty when cad/layout.py closes around this motor and gear, else its reason."""
    try:
        for k in ("gear", "bearing"): sys.modules.setdefault(k, __import__("knee." + k, fromlist=["x"]))
        LAY.Layout(dict(motor=m, gear=g, mech=LAY.mech_for(spec, m, g)), spec); return ""
    except Exception as e: return f"{e}".replace("this machine does not close:", "").strip().replace("\n ", ";")[:300]

def full_hold(m, r, g, c, spec=SPEC, walk=None):
    """The time-stepped thermal network at the peak from this design's own walking heat: dead still (one phase hot) and moving at 8 rad/s."""
    W = walk or motion.duty("bent"); T0 = float(spec["peak_torque_Nm"]); P = c["parts_g"]
    d = {"motor": m, "em": {k: r[k] for k in ("kM20", "sat_T", "sat_n", "fe_h", "fe_e", "J_rotor_kgm2")}, "gear": dict(g, eta=1 / (1 + g["loss_coeff"]), drag_Nm=g["drag_out_Nm"]), "gear_g": c["mass_gear_g"], "housing_g": sum(P.get(k, 0) for k in ("motor_housing", "front_housing", "rear_cover")), "board_g": P["board"], "od_mm": spec["od_mm"], "length_mm": c["length_mm"], "_from": {"em": "compose_all"}}
    q = thermal.columns([d]); Tm, wm, pg = thermal.joint_to_loss(q, W["torque_Nm"], W["speed_rad_s"], W["acc_rad_s2"]); T, _ = thermal.steady(q, thermal.copper20(q, Tm).mean(1), thermal.iron(q, wm).mean(1), pg.mean(1), float(spec["ambient_C"]), float(wm.mean()), W["v_air"])
    s = thermal.hold_time(q, T0, T[0], float(spec["ambient_C"]), phases=thermal.STILL, detail=True); v = thermal.hold_time(q, T0, T[0], float(spec["ambient_C"]), speed_rad_s=float(spec["speed_at_peak_rad_s"]), detail=True)
    return {"still_copper_s": s["copper_s"], "still_switch_s": s["switch_s"], "moving_copper_s": v["copper_s"], "moving_switch_s": v["switch_s"], "walk_hot_C": float(thermal.hottest(T)[0])}

def wound(x): return dict(x["m"], turns=x["w"][0], parallel=x["w"][1])

def to_goal(x, h, spec, W, flux=1.):
    """The same section, gear and fill with the stack that holds exactly h seconds, dead still, on the time-stepped network."""
    at = lambda st: row_of(x["rec"], "planetary2", x["g"], st, "hand", h, spec, x["m"]["fill"]); st = x["m"]["stack_mm"]
    for _ in range(8):
        y = at(st); s_ = full_hold(wound(y), dict(y["r"], kM20=y["r"]["kM20"] * flux), y["g"], y["c"], spec, W)["still_copper_s"]
        if abs(s_ / h - 1) < .004: break
        st = min(40., st * (h / max(s_, .05)) ** .16)
    return at(math.ceil(st * 20) / 20)

def detail(x, y, h, spec, W, flux=.935):
    """Everything asked about one design. x = row_of(), y = its finish() row."""
    H = lambda q, u=1.: full_hold(wound(q), dict(q["r"], kM20=q["r"]["kM20"] * u), q["g"], q["c"], spec, W); e, weak = H(x), H(x, flux); r, g, c = x["r"], x["g"], x["c"]; m = dict(wound(x), strands=y["strands"], strand_mm=round(y["strand_mm"], 3), connection="star"); fills = {}
    for f in (.35, .55):
        a = row_of(x["rec"], "planetary2", g, x["m"]["stack_mm"], "hand", h, spec, f); b = to_goal(a, h, spec, W); fills[f"{f:.2f}"] = {"same_stack": {"mass_g": round(a["c"]["mass_g"], 1), "still_s": round(float(H(a)["still_copper_s"]), 2)}, "same_hold": {"mass_g": round(b["c"]["mass_g"], 1), "stack_mm": b["m"]["stack_mm"], "length_mm": round(b["c"]["length_mm"], 1), "saturated": bool(b["sat"])}}
    return {"goal_s": h, "round": x["rec"]["round"], "sec": x["rec"]["i"], "mass_g": round(c["mass_g"], 1), "Nm_per_kg": round(spec["peak_torque_Nm"] / c["mass_g"] * 1e3, 1), "length_mm": round(c["length_mm"], 2), **{k: (round(float(v), 2) if np.isfinite(v) else None) for k, v in e.items()}, "still_copper_s_flux_low": round(float(weak["still_copper_s"]), 2), "fill": fills,
        "kM": round(r["kM20"], 4), "kT_NmA": round(r["kT_NmA"] * x["w"][0] / x["w"][1], 5), "V_ph_pk": round(x["w"][2], 2), "V_ph_noload": round(x["w"][3], 2), "V_ph_limit_42V": round(V["modulation"] * V["volts_low"] * spec["bus_V"] / V["volts"] / math.sqrt(3), 2), "I_phase_pk": round(x["w"][4], 1), "I_fw": round(x["w"][5], 1), "T_motor": round(x["Tm"], 2), "T_demag_Nm": round(y["T_demag_Nm"], 0), "demag_margin_80C": round(y["T_demag_Nm"] / spec["peak_torque_Nm"], 2), "lobes": y["lobes"], "lcm": math.lcm(m["slots"], m["poles"]), "f_ring_Hz": round(y["f_ring_Hz"], 0), "knee_rad_s_ring": round(y["knee_rad_s_ring"], 1), "f_elec_Hz": round(y["f_elec_Hz"], 0), "T_landing": round(y["T_landing"], 0), "gear_sf": round(g["sf_min"], 2), "gear_sf_name": g["sf_min_name"], "P_walk_W": round(float(y["P_walk_W"]), 2), "P_iron_3000rpm_W": round(float(y["P_iron_rival"]), 2), "P_gear_3000rpm_W": round(float(y["P_gear_rival"]), 2), "cont_Nm": round(float(y["cont_Nm"]), 1), "T_shift_C": round(float(y["T_shift_C"]), 0), "cost": round(y["cost"], 0),
        "mass_groups_g": {"motor": round(c["mass_motor_g"], 1), "gear": round(c["mass_gear_g"], 1), "other": round(c["mass_other_g"], 1)}, "mass_split_g": {k: round(v, 1) for k, v in c["parts_g"].items()}, "motor": m, "gear": g}

GOALS = (2., 2.5, 3., 4., 6., 8., 10.)
def finalists(top=4, q=1.5, flux=.935, spec=SPEC, quick=True):
    """The lightest drawable designs at each still hold time. The leading cross-sections get a finer field mesh, every ratio and three gear rows; the lightest few at each goal then have their
    stack set (steps of 0.05 mm) so that the time-stepped heat network holds exactly that long; the drawing's own rules are asked; and the hold is worked again with the flux of a motor off a
    real bench (validation/flux_drop.json) and with less copper. Writes analysis/search/finalists.json. quick: compose the sections of later rounds here instead of waiting for compose()."""
    recs, _ = sections(); by = {(r["round"], r["i"]): r for r in recs}; W = motion.duty("bent"); f = OUT / "finalists.json"; old = json.loads(f.read_text()).get("fine_maps", {}) if f.exists() else {}; t0 = time.time()
    L = [{"round": int(d["round"]), "sec": int(d["sec"]), "mass_kg": float(d["mass_kg"]), "still_s": float(d["still_s"])} for d in csv.DictReader(gzip.open(OUT / "designs.csv.gz", "rt")) if d["ok"] == "1" and d["mass_drawn"] == "1"]; known = {(d["round"], d["sec"]) for d in L}
    new = [r for r in recs if r["round"] > 1 and r["m"]["type"] == "in" and (r["round"], r["i"]) not in known] if quick else []
    if new: L += [d for d in finish(tune(new), spec) if d["ok"] and d["mass_drawn"]]
    L.sort(key=lambda d: d["mass_kg"]); keep = []; print(len(new), "new cross-sections,", len(L), "drawable designs,", round(time.time() - t0), "s", flush=True)
    for h in GOALS:
        lead = list(dict.fromkeys((d["round"], d["sec"]) for d in L if d["still_s"] >= h))[:top]; keep += [k for k in lead if k not in keep]
    maps, fine = {}, []
    for k in keep:
        key = f"{k[0]}/{k[1]}/{em.section_key(by[k]['m'])}/{q}"; maps[key] = old.get(key) or json.loads(json.dumps({a: v for a, v in em.section_map(dict(by[k]["m"]), q, npos=6).items() if a != "cog_wave"}, default=float)); fine.append(dict(by[k], map=maps[key]))
    print(len(fine), "cross-sections on the finer mesh", round(time.time() - t0), "s", flush=True); rows = polish(fine, [], goals=GOALS, keep=keep); D = finish(rows, spec); out = []
    order = sorted(range(len(D)), key=lambda i: D[i]["mass_kg"])
    for h in GOALS:
        n = 0
        for i in order:
            if n == top: break
            a, z = rows[i], D[i]
            if not z["ok"] or not h * .97 <= z["still_s"] <= h * 1.12: continue
            at = lambda st, **kw: row_of(a["rec"], "planetary2", a["g"], st, "hand", h, spec, **kw); wound = lambda x: dict(x["m"], turns=x["w"][0], parallel=x["w"][1]); hold = lambda x, u=1.: full_hold(wound(x), dict(x["r"], kM20=x["r"]["kM20"] * u), x["g"], x["c"], spec, W); st = a["m"]["stack_mm"]
            for _ in range(6):                                                        # secant steps in log time over log stack; the hold grows about with the 5th power of the stack here
                s_ = hold(at(st))["still_copper_s"]
                if abs(s_ / h - 1) < .004: break
                st *= (h / max(s_, .05)) ** .16
            st = math.ceil(st * 20) / 20; x = at(st); no = drawable(wound(x), x["g"], spec); y = finish([x], spec)[0]
            if no or not y["ok"]: print("  refused", a["rec"]["round"], a["rec"]["i"], y["limit"], no[:200], flush=True); continue
            n += 1; out.append(detail(x, y, h, spec, W, flux)); m = out[-1]["motor"]
            o = out[-1]; print(f"{h:4.1f} s: {o['mass_g']:.1f} g {o['round']}/{o['sec']} {m['slots']}/{m['poles']} {m['magnet_shape']} {m['magnet_grade']} {m['lam']} stack {st} i {x['g']['ratio']:.2f} N{m['turns']}/{m['parallel']} kM {o['kM']} still {o['still_copper_s']} flux low {o['still_copper_s_flux_low']} fill .35 {o['fill']['0.35']['same_stack']['still_s']} switch {o['still_switch_s']} I {o['I_phase_pk']} L {o['length_mm']} {o['cost']:.0f} $", flush=True)
        f.write_text(json.dumps({"about": f"lightest drawable designs at each still hold time: field mesh fineness {q}, six rotor positions, time-stepped heat network. Hold = {spec['peak_torque_Nm']:.0f} N·m, joint dead still, from the G1 walk, copper to 140 C. flux_low = flux times {flux}, fill = the same with bare copper 0.35 and 0.55 of the slot instead of the 0.45 assumed. A null time = not reached within five times the other one", "designs": out, "fine_maps": maps}, default=float, indent=1))
    print(round(time.time() - t0), "s"); return out

def _fine(job):
    """Two field maps of one cross-section: magnets at 80 C on a finer mesh, and at 100 C for the demagnetisation margin."""
    m, q = job; clean = lambda r: json.loads(json.dumps({a: v for a, v in r.items() if a != "cog_wave"}, default=float)); return clean(em.section_map(dict(m), q, npos=6)), clean(em.section_map(dict(m), .75, magnet_hot=100., npos=1, cold=False))

def rival_case(x, spec):
    """The stated case of analysis/thermal/rival_case.py: 17.5 N·m at the output, motor at 3,000 rpm, 40 C still air, 0.32 W/K to the leg."""
    P, r, g = x["c"]["parts_g"], x["r"], x["g"]; k = importlib.util.spec_from_file_location("rival_case", ROOT / "analysis/thermal/rival_case.py"); G = importlib.util.module_from_spec(k); k.loader.exec_module(G)
    d = {"motor": wound(x), "em": {n: r[n] for n in ("kM20", "sat_T", "sat_n", "fe_h", "fe_e", "J_rotor_kgm2")}, "gear": dict(g, eta=1 / (1 + g["loss_coeff"]), drag_Nm=g["drag_out_Nm"]), "gear_g": x["c"]["mass_gear_g"], "housing_g": sum(P.get(n, 0) for n in ("motor_housing", "front_housing", "rear_cover", "output_flange")), "board_g": P["board"], "od_mm": spec["od_mm"], "length_mm": x["c"]["length_mm"], "_from": {"em": "compose_all"}}
    z = G.case(d); z["heat_total_W"] = round(sum(z["heat_W"].values()), 1); return z

PLAIN = lambda m: m["magnet_shape"] != "halbach" and m["lam"] != "VACODUR49"
def candidates(h=4.3, plain=5, rival=3, q=1.5, spec=SPEC, workers=2):
    """The three designs put before the choice of the winner. The rule: hold h seconds dead still (at least 3.5 s with 6.5 % less flux), four lobes or more, closes in the drawing, demag margin
    1.2 at 80 C and 1.0 at 100 C, 42 V. Plain = no Halbach array, no cobalt steel. Writes candidates.json, every design worked out, refusals included."""
    import multiprocessing as mp
    t0 = time.time(); recs = [r for r in sections()[0] if r["m"]["type"] == "in" and math.gcd(r["m"]["slots"], r["m"]["poles"]) >= 4]; by = {(r["round"], r["i"]): r for r in recs}; W = motion.duty("bent"); rows, todo = [], []; f = OUT / "candidates.json"; old = json.loads(f.read_text()).get("fine_maps", {}) if f.exists() else {}
    for rec in recs:
        for i in (27, 28.5, 30):
            G = [(st, gears("planetary2", i, rec["m"], st)) for st in grid(rec["m"], "planetary2", 22., 3)]; G = [(st, o[0]) for st, o in G if o]
            if len(G) > 1: todo.append((rec, "planetary2", i, len(rows), len(G))); rows += [row_of(rec, "planetary2", o, st, "hand", 0) for st, o in G]
    held = _holds(rows); more = [a for a, x in zip(rows, held) if x >= h] + stacks_for(rows, held, todo, (h,)); D = finish(more, spec); L = sorted((d for d in D if d["ok"]), key=lambda d: d["mass_kg"]); print(len(recs), "cross-sections with four lobes or more,", len(L), "designs hold", h, "s", round(time.time() - t0), "s", flush=True); keep = []
    for want, n in ((True, plain), (False, rival)):
        lead = list(dict.fromkeys((d["round"], d["sec"]) for d in L if PLAIN(by[(d["round"], d["sec"])]["m"]) == want)); print("plain" if want else "rival", [(k, round(next(d["mass_kg"] for d in L if (d["round"], d["sec"]) == k) * 1e3, 1)) for k in lead[:12]], flush=True); keep += lead[:n]
    jobs = [k for k in keep if f"{k[0]}/{k[1]}/{q}" not in old]
    with mp.get_context("spawn").Pool(workers) as P:
        for k, (a, b) in zip(jobs, P.imap(_fine, [(by[k]["m"], q) for k in jobs])): old[f"{k[0]}/{k[1]}/{q}"] = [a, b]; print("fine", k, round(time.time() - t0), "s", flush=True); f.write_text(json.dumps({"fine_maps": old}))
    out = []
    for k in keep:
        a, b = old[f"{k[0]}/{k[1]}/{q}"]; rec = dict(by[k], map=a); rows = polish([rec], [], goals=(h,), keep=[k], ranks=3)[0:]; D = finish(rows, spec); n = 0; no_fit = {}
        for i in sorted((i for i in range(len(D)) if D[i]["ok"] and D[i]["still_s"] >= h * .9), key=lambda i: D[i]["mass_kg"]):
            no = drawable(wound(rows[i]), rows[i]["g"], spec)
            if no: no_fit[no[-150:]] = no_fit.get(no[-150:], 0) + 1; continue
            x = to_goal(rows[i], h, spec, W) if D[i]["still_s"] <= h * 1.15 else rows[i]; y = finish([x], spec)[0]; no = drawable(wound(x), x["g"], spec)
            if no or not y["ok"]: out.append({"refused": no or y["limit"], "round": k[0], "sec": k[1], "mass_g": round(x["c"]["mass_g"], 1), "ratio": x["g"]["ratio"]}); print("  refused", k, y["limit"], no[:160], flush=True); continue
            o = detail(x, y, h, spec, W); o["demag_margin_100C"] = round(em.scale_map(x["m"], b)["T_max_demag_Nm"] / x["Tm"], 2); o["plain"] = PLAIN(x["m"]); o["rival_case"] = rival_case(x, spec); out.append(o); m = o["motor"]
            print(f"{o['mass_g']:.1f} g {k} {m['slots']}/{m['poles']} {m['magnet_shape']} {m['magnet_grade']} {m['lam']} stack {m['stack_mm']} i {x['g']['ratio']:.2f} N{m['turns']}/{m['parallel']} still {o['still_copper_s']} low flux {o['still_copper_s_flux_low']} demag {o['demag_margin_80C']} / {o['demag_margin_100C']} fill .35 {o['fill']['0.35']} .55 {o['fill']['0.55']} rival_case {o['rival_case']['heat_W']} {o['rival_case']['continuous_Nm']} walk {o['P_walk_W']} L {o['length_mm']} {o['cost']:.0f} $ {round(time.time() - t0)} s", flush=True); n += 1
            if n == 2: break
        if no_fit: print("  does not close in the drawing:", k, no_fit, flush=True)
        f.write_text(json.dumps({"about": f"Hold = {spec['peak_torque_Nm']:.0f} N·m, joint dead still, from the G1 walk, copper to 140 C, time-stepped heat network, field mesh fineness {q}. fill: the same design with bare copper 0.35 and 0.55 of the slot instead of the 0.45 assumed", "designs": out, "fine_maps": old}, default=float, indent=1))
    return out

def refine(per=8, to=2):
    """Parents of the next round: the lightest working cross-sections at each of eight hold times, first in the layout of the drawing, then three more of any layout. No section twice."""
    L = list(csv.DictReader(gzip.open(OUT / "designs.csv.gz", "rt"))); recs, _ = sections(); by = {(r["round"], r["i"]): r["m"] for r in recs}; seen, par = set(), []; L = sorted((d for d in L if d["ok"] == "1"), key=lambda d: float(d["mass_kg"]))
    for n, drawn in ((per, True), (3, False)):
        for h in (1.5, 2, 2.5, 3, 4, 6, 8, 12):
            k = 0
            for d in L:
                s = (int(d["round"]), int(d["sec"]))
                if float(d["still_s"]) < h or s in seen or (drawn and d["mass_drawn"] != "1"): continue
                seen.add(s); par.append(by[s]); k += 1
                if k == n: break
    (OUT / f"parents_r{to}.json").write_text(json.dumps(par)); print(len(par), "parents for round", to)
