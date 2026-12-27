#!/usr/bin/env python3
"""Everything thermal about the design in design/knee.json: page/data/thermal.json and analysis/thermal/results.json, results.md.
run: python3 analysis/thermal/build.py [design.json]     under a minute. Rerun after any change of design/knee.json.
Needs design/, knee/ and this folder only: rival_case.json, rocking.json and the error tables are copied in when they are there, page/data is written when it exists."""
import json, math, pathlib, sys, time
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import motion, thermal as t
OUT = ROOT / "analysis/thermal"; t0 = time.time(); say = lambda *a: print(f"[{time.time() - t0:5.0f} s]", *a, flush=True)
d = t.load(sys.argv[1] if len(sys.argv) > 1 else None); c = t.columns([d]); sp = motion.spec(); Ta = sp["ambient_C"]; peak = sp["peak_torque_Nm"]; lim = sp["copper_limit_C"]; say("design", d.get("name"), d["_from"])
R = lambda x, n=2: (None if not np.isfinite(x) else round(float(x), n)) if np.ndim(x) == 0 else [R(v, n) for v in x]
rms = lambda x: float(np.sqrt(np.mean(np.square(x))))
if any("fallback" in v for v in d["_from"].values()): sys.exit(f"placeholder numbers, nothing written: {d['_from']}")
res = dict(design=d.get("name"), version=d.get("version"), inputs_from=d["_from"], em=d.get("em"), gear={k: d["gear"].get(k) for k in ("ratio", "eta", "drag_Nm")}, kind="computed: analysis/thermal/build.py")

# ---- cycles, two hours each
NAMES = dict(walk_robot=("bent", "a Unitree G1's own walk, measured on the robot, scaled to ours"), walk=("walk", "people's walk, scaled"), walk_crouch=("crouch", "level hips, knees bent 45 deg"), squat=("squat", "squats to level thighs, 2 s down 2 s up, no load, no pause"), shift=("shift", "robot walk with a 20 kg squat once a minute"))
cyc, warm, ends = {}, None, {}
for k, (kind, what) in NAMES.items():
    y = motion.duty(kind); r = t.run(c, y, Ta, 2., dt=2. if kind == "shift" else 4., record=60); f = t.fast(c, y); end = {n: R(r["peak" if kind == "shift" else "end"][n] if kind == "shift" else r["end"][i], 1) for i, n in enumerate(t.NODES)}
    cyc[k] = dict(what=what, torque_rms_Nm=R(rms(y["torque_Nm"])), speed_m_s=R(y["v_air"]), heat_W={**{q: R(v) for q, v in r["loss_W"].items()}, "copper_hot": R(f["P_walk_W"][0])}, after_2h_C=end, hottest_copper_C=R(max(end["hot"], end["ends"]), 1),
                  t_min=R(r["t_s"] / 60, 1), copper_C=R(r["hottest_copper"], 1), magnets_C=R(r["rotor"], 1), gears_C=R(r["gears"], 1), housing_C=R(r["housing"], 1), two_node_says_C=R(f.get("T_shift_peak_C", f["T_walk_hot_C"])[0], 1))
    ends[k] = r["end"]
    if k == "walk_robot": warm = r["end"]
    say(k, cyc[k]["torque_rms_Nm"], "N·m rms", cyc[k]["heat_W"], cyc[k]["hottest_copper_C"])
res["cycles"] = cyc

# ---- how long at what torque
T = [20, 30, 40, 50, 60, 80, 100, 120, 140, 160, 180]; W = np.array(warm); C0 = np.full(t.N, float(Ta))
hot = t.run(c, motion.duty("shift"), 40., 2., dt=2., record=20); SLOW = 1e-3      # SLOW: creeping, so the phases share the heat but the speed costs nothing
H = lambda x, st, v=0., Tair=Ta: (lambda q: {"s": R(q["s"]), "stopped_by": q["by"]})(t.hold_time(c, x, st, Tair, speed_rad_s=v, detail=True)); at = lambda st: R(max(st[0], st[2]), 1)
hold = dict(torque_Nm=T, still_from_walking_warm=[H(x, W) for x in T], creeping_from_walking_warm=[H(x, W, SLOW) for x in T],
            note="still: the joint does not move at all, one phase carries two thirds of the copper heat (worst rotor angle; the best angle gives half). creeping: the motor turns through at least one electrical turn every second or so and the three phases share it.",
            peak={n: dict(start_C=at(st), air_C=Tair, still=H(peak, st, 0., Tair), creeping=H(peak, st, SLOW, Tair), moving_at_8_rad_s=H(peak, st, sp["speed_at_peak_rad_s"], Tair)) for n, st, Tair in (("cold", C0, Ta), ("after two hours of the robot's walk", W, Ta), ("after two hours of the hard shift on a 40 C day", hot["end"], 40.), ("after two hours of bent-knee walking at 45 deg", ends["walk_crouch"], Ta))},
            one_electrical_turn_deg_of_knee=R(360 / (float(d["motor"]["poles"]) / 2 * float(c["ratio"][0]))), bridge_W_at_peak=R(float((c["R_phase_fet_frac"] * t.copper20(c, np.array([[peak / float(c["ratio"][0])]]))[:, 0])[0]), 1),
            outside_error="four hold times on two outside actuators, heated in the model the way their papers heated them: -2 and -4 % (Urs, after the test method was read again), +11 and +63 % (RAIPAL, motor section guessed; its paper does not say whether the joint moved, and if it stood still the +11 is -42 %). Before that reading the first two stood at +42 and +37 %.")
Ws = hold["peak"]["after two hours of the robot's walk"]; hold["peak_s"] = Ws["still"]["s"]; hold["peak_moving_s"] = Ws["moving_at_8_rad_s"]["s"]
ct, who = t.continuous_torque(c, Ta); ct2, who2 = t.continuous_torque(c, Ta, limits=dict(magnet=1e3, gear=1e3, board=1e3, switch=1e3)); c40, w40 = t.continuous_torque(c, 40.)
res["hold"] = hold; res["continuous"] = dict(torque_Nm=R(ct), limited_by=who, copper_only_Nm=R(ct2), still_air_C=Ta, at_40C_Nm=R(c40), at_40C_limited_by=w40, note="standing perfectly still; at 3,000 rpm and 40 C see rival_case"); say("peak", json.dumps(hold["peak"]), "continuous", ct, who, ct2, c40, w40)

read = lambda n: (OUT / n).read_text() if (OUT / n).exists() else None
# ---- how much hangs on the winding and on the magnets: dead still at the peak, from this machine's own walk each time
def variant(fill=None, flux=1., old=False, more=None):
    x = {k: v for k, v in raw.items()}; x["motor"] = dict(raw["motor"], fill=fill or raw["motor"]["fill"]); f0 = raw["motor"]["fill"]; x = dict(d, motor=x["motor"], em=dict(d["em"], kM20=d["em"]["kM20"] * flux * (x["motor"]["fill"] / f0) ** .5, sat_T=d["em"]["sat_T"] * flux), thermal=dict(x.get("thermal") or {}, **(t.SIX_SWITCHES if old else {}), **(more or {})))
    k = t.columns([x]); s_ = t.run(k, motion.duty("bent"), Ta, 2., dt=4., record=5)["end"]; q, m = t.hold_time(k, peak, s_, Ta, detail=True), t.hold_time(k, peak, s_, Ta, speed_rad_s=SLOW, detail=True); return dict(still_s=R(q["s"]), stopped_by=q["by"], shared_s=R(m["s"]), start_C=at(s_), motor_constant_kM20=R(float(k["kM20"][0]), 4))
raw = json.loads(pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "design/knee.json").read_text())
low = t.lower_field_code(); LOW = f"lower field code, {low:.3f} of our torque"
hold["variants"] = {"as designed": variant(), "first drawn board, six switches": variant(old=True), **{f"copper fill {x:.2f}": variant(fill=x) for x in (.35, .45, .55)}, "6.5 % less magnet flux": variant(flux=.935), LOW: variant(flux=low), "lower field code and copper fill 0.40": variant(fill=.40, flux=low), "lower field code and copper fill 0.35": variant(fill=.35, flux=low), "copper fill 0.35 and 6.5 % less flux": variant(fill=.35, flux=.935)}; hold["printed"] = dict(what="the headline: network, lower field code, the resin of the design", **variant(flux=low))
hold["resin"] = {k: dict(our_field_code=variant(more=v), lower_field_code=variant(flux=low, more=v)) for k, v in {f"EP-2000, {100 * t.INPUTS['resin_filled'][0]:.0f} % filled": {}, "EP-2000, 95 % filled": dict(resin_filled=.95), "plain unfilled epoxy": t.PLAIN_EPOXY, "a coat of varnish": t.COAT}.items()}; hold["resin_note"] = "The filler's grain size is not on the sheet. If it does not pass between the wires, the plain epoxy line holds (analysis/assembly/resin.json)."; say("resin", json.dumps(hold["resin"]))
c_ = dict(c, kM20=c["kM20"] * low, sat_T=c["sat_T"] * low); s_ = t.run(c_, motion.duty("bent"), Ta, 2., dt=4., record=5)["end"]
def trace(c, T0, seconds=6., n=360):
    """Three phases at the peak torque, dead still at the worst rotor angle: the same linear step as hold_time, written out over time. No switch or copper limit stops it."""
    Tm, wm, pg = t.joint_to_loss(c, np.array([[peak]]), np.array([[0.]])); P = t.copper20(c, Tm)[:, 0]; T = np.array(T0, float).reshape(1, t.N).copy(); h = seconds / n; out = [T[0].copy()]
    for _ in range(n):
        G, Ga, C, g = t.assemble(c, T, Ta, 0., 0., t.STILL[0]); q0, q1 = t.heat(c, g, P, 0 * P, 0 * P, t.STILL); A, b = t._split(q1, G, Ga, q0, Ta, 1 / (1 + t.ALPHA_BR * (T[:, 5] - 20)) ** 2); i = np.arange(t.N); A[:, i, i] += C / h; T = np.linalg.solve(A, (b + C / h * T)[..., None])[..., 0]; out.append(T[0].copy())
    return np.arange(n + 1) * h, np.array(out)
ts, X = trace(c_, s_, max(6., math.ceil(hold["printed"]["still_s"] or 6.) + 2.)); ix = t.IX; X_ = X[:, [ix[k] for k in ("hot", "ends", "hotB", "endsB")]]; x_ = float(np.interp(140., np.maximum.accumulate(X_[:, 0]), ts)); pick_ = range(0, len(ts), 10); ser = lambda k: [R(v, 1) for v in X_[list(pick_), k]]
hold["still_trace"] = dict(what="140 N·m dead still after two hours of the G1's walk, on the lower field code (the printed one): the winding of each phase against time", t_s=[R(ts[i], 2) for i in pick_], phases=[dict(name="the phase at its peak current", heat_share=.667, slot_C=ser(0), end_turns_C=ser(1)), dict(name="second phase", heat_share=.167, slot_C=ser(2), end_turns_C=ser(3)), dict(name="third phase", heat_share=.167, slot_C=ser(2), end_turns_C=ser(3))], limit_C=140, reaches_limit_s=R(x_), kind="computed: analysis/thermal/build.py on knee.thermal's network",
    note="slot_C is the hottest copper in the slot, end_turns_C the mean of the end turns, where the temperature beads sit. The second and third phase carry the same current at this rotor angle. A bead in resin lags behind the copper; by how much is not on file. The curve runs on past the limit to show the slope: the drive has to stop at 140 C.")
hold["limit_note"] = "The 140 C limit needs somebody to watch it. Three beads between the end turns do that slowly. An estimate per phase from the measured current is needed too, and that program is not written (maker)."; say("trace", hold["still_trace"]["reaches_limit_s"], hold["variants"][LOW]); hold["variants_note"] = "fill changes the resistance (motor constant with its square root, the same as knee.em gives) and the heat the copper can take; less flux is written as 6.5 % less motor constant and saturation torque; no new field solve for either. Lower field code: the second field program gives less torque than knee.em on this section (analysis/second/final2d_check.json), written the same way"; say("variants", json.dumps(hold["variants"]))

# ---- the drawing against the sizes the network takes from the dials
if read("../../cad/out/layout.json") and d["motor"]["type"] == "in":
    q = json.loads(read("../../cad/out/layout.json")); w_ = (d["od_mm"] - d["motor"]["stator_od_mm"]) / 2
    if abs(2 * q["rso"] - d["motor"]["stator_od_mm"]) < .01 and abs(q["H"] - d["motor"]["stack_mm"]) < .01: k = t.columns([dict(d, length_mm=q["length"], thermal=dict(d.get("thermal") or {}, barrel_wall_mm=w_))]); s_ = t.run(k, motion.duty("bent"), Ta, 2., dt=4., record=5)["end"]; hold["as_drawn"] = dict(length_mm=R(q["length"]), barrel_wall_mm=R(w_), start_C=at(s_), still_s=R(t.hold_time(k, peak, s_, Ta)), note="the numbers above use the full envelope length and a 2 mm wall; this line uses the finished drawing"); say("as drawn", hold["as_drawn"])

# ---- the switches: the board we chose against the one first drawn
def board(n, old): x = t.columns([dict(d, motor=dict(d["motor"], turns=n), thermal=dict(d.get("thermal") or {}, **(t.SIX_SWITCHES if old else {})))]); q = t.hold_time(x, peak, W, Ta, detail=True); P = float((x["R_phase_fet_frac"] * t.copper20(x, np.array([[peak / float(x["ratio"][0])]]))[:, 0])[0]); return dict(bridge_W=R(P, 1), hold_s=R(q["s"]), stopped_by=q["by"], switches_alone_s=R(q["switch_s"]))
n0 = int(d["motor"].get("turns", 10)); res["what_six_switches_would_have_cost"] = dict(what="140 N·m dead still from walking-warm with twelve switches cooled through vias (maker's numbers, analysis/assembly/switches.py) and with the six first drawn, for this motor and for fewer turns", design_turns=n0, parallel_paths=int(d["motor"].get("parallel", 1)), by_turns={str(n): dict(twelve=board(n, False), six=board(n, True)) for n in [n0 - i for i in range(5)] if n0 > 5})
say("switches", json.dumps(res["what_six_switches_would_have_cost"]["by_turns"]))

# ---- holding a squat: depth and push
hs, ps = [.70, .62, .54, .46, round(motion.level_height(), 4), .32], [0, 20, 40, 80, 120, 160, 200]
grid = [[(lambda tau: "gives way" if tau > peak else R(t.hold_time(c, tau, W, Ta), 1))(float(motion.squat_pose(h, P)["knee_torque"])) for h in hs] for P in ps]; res["squat_hold"] = dict(hip_height_m=hs, payload_kg=ps, seconds=grid, torque_Nm=[[R(float(motion.squat_pose(h, P)["knee_torque"]), 1) for h in hs] for P in ps], note="holding perfectly still, from walking-warm. null = for ever (two hours); 'gives way' = more than the peak torque")
ex = {}
for P in (0, 20, 40, 80):
    y = motion.duty("squat", payload_kg=float(P)); r = t.run(c, y, Ta, 2., start=W, dt=4., stop_C=lim); n = r["t_s"][-1] / y["period_s"]; hot = r["hottest_copper"][-1] >= lim; ex[str(P)] = dict(squats=int(n) if hot else None, minutes=R(r["t_s"][-1] / 60, 1) if hot else None, copper_C=R(r["hottest_copper"][-1], 1), magnets_C=R(r["rotor"][-1], 1)); 
res["squats_to_exhaustion"] = dict(what="one squat every 4 s from walking-warm, load on the shoulders in kg; null squats = settles below the limit in two hours", by_load=ex); say("exhaustion", ex)

# ---- against the rival's stated case: made by rival_case.py, run that first
tag = f"{d.get('name')} v{d.get('version', 0)}"  # a result made for another design is left out, not copied
if read("rival_case.json") and json.loads(read("rival_case.json")).get("design") == tag: res["rival_case"] = json.loads(read("rival_case.json"))
if read("slice.json") and json.loads(read("slice.json")).get("design") == tag: k_ = json.loads(read("slice.json")); res["second_code"] = {q: k_[q] for q in ("still_s", "still_s_same_footing", "network_s", "still_s_epoxy_heat_left_out", "network_s_epoxy_heat_left_out", "walk_rise_K", "network_walk_rise_K", "why", "keys", "by_resin", "our_own_field_code", "what", "kind", "resin", "end_turns", "own_loads", "checks") if q in k_}
if read("rocking.json") and json.loads(read("rocking.json")).get("design") == tag: k_ = json.loads(read("rocking.json")); res["rocking"] = {q: k_[q] for q in ("definition", "dead_still_s", "even_s", "smallest_even_swing_deg", "second_even_swing_deg", "recommended", "source_before_us", "design") if q in k_}

# ---- does the answer move with step and nodes
y = motion.duty("bent"); conv = {}; 
for h in (16., 8., 4.): conv[f"walk 2 h, step {h:g} s"] = R(t.run(c, y, Ta, 2., dt=h)["hottest_copper"][-1], 3)
for n in (50, 100, 200, 400, 800): conv[f"still hold at {peak} N·m, {n} steps"] = R(t.hold_time(c, peak, W, Ta, n=n), 4)
def slot_fd(a, h, m):
    """The slot copper as a plate of m by m cells, one side and the bottom cold: mean and peak rise times k/(q a^2). Second, independent route to slot_block."""
    import scipy.sparse as S, scipy.sparse.linalg as L
    dx, dy = a / m, h / m; e = np.ones(m); D = lambda s, cold: S.diags([-e[1:], np.r_[(3 if cold else 1), 2 * e[1:-1], 1], -e[1:]], [-1, 0, 1]) / s**2; A = S.kron(S.eye(m), D(dx, 1)) + S.kron(D(dy, 1), S.eye(m)); u = L.spsolve(A.tocsc(), np.ones(m * m)); return u.mean() / a**2, u.max() / a**2
G = t.geometry(c); a, h = float(G["a"][0]), float(G["hs"][0]); s = [float(x[0]) for x in t.slot_block(G["a"], G["hs"])]; conv["slot shape (mean, peak), series"] = R(s, 5)
for m in (8, 16, 32, 64): conv[f"slot shape, {m} x {m} cells"] = R(slot_fd(a, h, m), 5)
res["convergence"] = conv; say("convergence", conv)

# ---- by hand, no network
N0, e0, km = float(c["ratio"][0]), float(c["eta"][0]), float(c["kM20"][0]); th = motion.robot(); q = cyc["walk_robot"]["torque_rms_Nm"]; P = (q / (N0 * km)) ** 2; mcu = float((G["m_slot"] + G["m_end"])[0]); area = math.pi * .08 * .068 * .85 + math.pi / 4 * .08**2 * .8; UA = 18 * area + .5 / (1 + .5 / 1.7); Ph = (peak / (N0 * km)) ** 2 * (1 + (peak / N0 / float(c["sat_T"][0])) ** float(c["sat_n"][0])) ** 2
Tw = cyc["walk_robot"]["hottest_copper_C"]; dT = lim - Tw; al = .00393; k1 = Ph * al / (mcu * 385); by = math.log(1 + al * dT / (1 + al * (Tw - 20))) / k1
full_ = float(t.resin_heat(c, t.geometry(c))[0]); res["by_hand"] = dict(walk_copper_W=dict(hand=R(P), says="(rms torque / (ratio x kM))^2 at 20 C, no gear loss", network=cyc["walk_robot"]["heat_W"]["copper20"]), walk_rise_K=dict(hand=R((P * 1.08 + 2.5 + sum(cyc["walk_robot"]["heat_W"][k] for k in ("iron", "gear"))) / UA + P * .3, 1), says="all heat through 18 W/m2/K on the case and a 0.5 W/K thigh fin, plus 0.3 K/W inside", network=R(Tw - Ta, 1)),
    peak_hold_s=dict(hand=R(by), moving_or_creeping=Ws["creeping"]["s"], hand_still=R(by / 2), hand_still_with_resin=R(by / 2 * (1 + full_ / (mcu * 385))), network_still=Ws["still"]["s"], says="copper alone, no heat leaves it, half of that when one phase takes twice its part, and longer by the heat the resin takes up: ln((1 + a(T2-20))/(1 + a(T1-20))) m c / (P20 a)", copper_g=R(mcu * 1e3, 1), P20_W=R(Ph, 0), network=Ws["creeping"]["s"])); say("by hand", res["by_hand"])

# ---- the registered sentence
B = cyc["walk_robot"]["hottest_copper_C"]; em = d.get("em") or {}; dm = em.get("T_max_demag_Nm"); Tpk = peak / N0 / e0
res["registered_prediction"] = dict(sentence="Heat in a real walking and squatting cycle, not magnetics, sets the honest limit.", walking_copper_C=B, margin_walking_K=R(lim - B, 1), continuous_over_walking=R(ct / q), peak_seconds=hold["peak_s"], motor_torque_at_peak_Nm=R(Tpk), motor_torque_where_magnets_demagnetise_at_80C_Nm=R(dm) if dm else None, saturation_extra_copper_at_peak=R((1 + (Tpk / float(c["sat_T"][0])) ** float(c["sat_n"][0])) ** 2))
json.dump(res, open(OUT / "results.json", "w"), indent=1, default=float)

# ---- the page
f = t.fast(c, motion.duty("bent")); par = {k: float(f"{float(np.ravel(f[k])[0]):.6g}") for k in ("loss_per_Nm2", "tau_sat", "sat_n", "R_wh", "R_ha", "R_ha_still", "C_w", "C_h", "beta", "P_other_walk_W", "P_board", "R_wh_still", "C_w_still", "C_h_still", "beta_still", "C_d")}; par["elec_per_knee"] = float(c["ratio"][0] * c["poles"][0] / 2)
JS = dict(loss="(p,tau,Tw,Th)=>{const a=Math.abs(tau),s=1+Math.pow(a/p.tau_sat,p.sat_n),b=1-0.0011*(Th-20);return p.loss_per_Nm2*a*a*s*s*(1+0.00393*(Tw-20))/(b*b)}",
    step="(p,tau,s,dt,Ta,Pother)=>{const P=JSloss(p,tau,s.Tw,s.Th),x=Math.exp(-dt/(p.R_wh*p.C_w)),T1=s.Th+p.R_wh*P,q=(P*dt-p.C_w*((T1+(s.Tw-T1)*x)-s.Tw));s.Tw=T1+(s.Tw-T1)*x;s.Th+=(q+(Pother-(s.Th-Ta)/p.R_ha)*dt)/p.C_h;s.hot=s.Tw+p.beta/p.R_wh*(s.Tw-s.Th);return s}",
    hold="(p,tau,s,limit,Ta)=>{let z={Tw:s.Tw,Th:s.Th},t=0,dt=.02;while(t<7200){JSstep(p,tau,z,dt,Ta,p.P_board);t+=dt;if(z.hot>=limit)return t;dt=Math.min(5,dt*1.03)}return Infinity}")
res["two_node"] = par; json.dump(res, open(OUT / "results.json", "w"), indent=1, default=float)
page = dict(format="thermal/1", made_by="analysis/thermal/build.py", status="final" if d.get("frozen") else f"design version {d.get('version', 0)}, {d.get('name')}; not frozen, may still move", equations=t.FAST_EQUATIONS, js=JS, js_note="JSloss and JSstep are the first two functions under those names. Temperatures C, torque N·m at the joint, seconds. Per motor: the names in `design` are columns of the search file. A robot that stands and holds: put R_wh_still, R_ha_still, C_w_still, C_h_still, beta_still in the places of R_wh, R_ha, C_w, C_h, beta (the hottest phase alone). A robot that moves: the plain ones.", design=par, limits_C=dict(copper=lim, magnets=100, gears=100, board=100), air_C=Ta,
    start_warm=dict(Tw=R(f["T_walk_cu_C"][0], 2), Th=R(f["T_walk_house_C"][0], 2)), cycles=cyc, headline_walk="walk_robot", hold=hold, six_switches=res["what_six_switches_would_have_cost"], continuous=res["continuous"], squat_hold=res["squat_hold"], squats_to_exhaustion=res["squats_to_exhaustion"], rival_case=res.get("rival_case"), rocking=res.get("rocking"), accuracy=read("fast_error.csv"), outside=read("outside_check.csv"), outside_blind=read("outside_check_blind.csv"),
    push_words=[[0, "nobody"], [20, "a child of six"], [40, "a sack of cement and a half"], [75, "a grown person"], [150, "two grown people"], [200, "a motorbike"]], push_words_kind="assumed: everyday weights, rounded")
if (ROOT / "page/data").is_dir(): json.dump(page, open(ROOT / "page/data/thermal.json", "w"), separators=(",", ":"), default=float)
say("written")
