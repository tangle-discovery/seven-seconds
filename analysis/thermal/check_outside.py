#!/usr/bin/env python3
"""The stator network of knee.thermal against motors we did not design. Nothing in knee/thermal.py was changed to make these agree.
Cross-sections and mounts: validation/motors.json (each number with its kind there). Published thermal numbers:
 Kollmorgen TBM2G selection guide SG_00396 RevB, 85 mm frame: Rth winding to ambient on a 7.5 x 7 x 0.375 inch plate, winding 155 C
 maxon EC frameless DT 85 M catalogue page 2026: Rth winding to housing 0.3 K/W, winding time constant 21 s, motor time constant 810 s
 Katz, MIT MSc thesis 2018, section 2.5.3: 1.23 K/W winding to air, 32 J/K, still air; 0.34 K/W with a small fan
 Urs et al. 2022, arXiv 2202.12395, tables 1 to 3: printed 7.5:1 actuator round a T-motor RI50, 482 g, measured two-node model with and without fans, 100 C limit.
   Its 2 s and 20 s torques come from its own fitted model, so agreement there is model against model fitted to a heating test.
 RAIPAL arm 2026, arXiv 2611.04334, tables II and IV: 100 x 83 mm, 1.50 kg, 22:1, 80 C limit in 20 C air, heating measured for an hour per axis.
   Its motor is not described. Its own loss law follows from the four rows of table IV (P = a + k T^2); section and stack are OUR guess from the case size and that k.
   Both papers' heating tests, read again AFTER the blind comparison of 02:33Z: Urs and Lee pass direct current through two of the three phases and read the
   winding temperature from the resistance of those two. The first comparison spread the heat over all three; since 03:00Z the model heats two, as they
   did (phases = TWO_PHASE_DC). No input was changed for it. The first, blind table is kept as outside_check_blind.csv.
 Lee, Pan, Rouse, IROS 2019 (par.nsf.gov/servlets/purl/10297861), table I: T-motor U8 0.5 K/W winding to housing, 12.9 s; Dephy actuator 1.1 K/W, 65 s
Writes analysis/thermal/outside_check.csv        run: python3 analysis/thermal/check_outside.py"""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
import numpy as np
from knee import thermal as t
M = json.loads((ROOT / "validation/motors.json").read_text())["motors"]; rows = []
def sec(k): m = {q: v[0] for q, v in M[k]["model"].items()}; m.update(type=M[k]["type"], slot_liner_mm=.25); return m
def add(what, unit, pub, ours, src, note=""): lo, mid, hi = ours; rows.append((what, unit, pub, round(lo, 3), round(mid, 3), round(hi, 3), f"{(mid / pub - 1) * 100:+.0f}%", "inside" if min(lo, hi) <= pub <= max(lo, hi) else "OUTSIDE", src, note))
OPEN = [dict(k_slot_fill=.7, fit_gap_mm=.01, liner_air_mm=.0), {}, dict(k_slot_fill=.2, fit_gap_mm=.05, liner_air_mm=.1)]       # best, nominal, worst build we would believe
for k in ("TBM2G-08508", "TBM2G-08513", "TBM2G-08526"):
    x = M[k]["targets"]; v = lambda f: f[0] if isinstance(f, list) else f; out, tq = [], []
    for th, em in zip(OPEN, (.8, .4, .1)):
        r = t.bare_motor(sec(k), dict(kM20=v(x["kM"]), sat_T=1e3, fe_h=0., fe_e=0.), dict(v(x["mount"]) if not isinstance(x["mount"], dict) else x["mount"], emissivity=em), 155., 25., thermal=th); out.append(r["R_winding_ambient"]); tq.append(r["torque_Nm"])
    add(f"{k} winding to air on its plate", "K/W", v(x["Rth_wa"]), out, "Kollmorgen SG_00396", "range: slot resin 0.7 to 0.2, plate emissivity 0.8 to 0.1 (finish not stated)"); add(f"{k} stall torque for ever, winding 155 C, with ITS motor constant", "N·m", v(x["Tcont"]), tq, "Kollmorgen SG_00396")
def rwh(k, th, ph=t.EVEN): r = t.bare_motor(sec(k), dict(kM20=.3, sat_T=1e3, fe_h=0., fe_e=0.), dict(kind="fixed", case_C=60.), 100., 25., thermal=th, phases=ph); return r["R_winding_case"], r["C_winding_J_per_K"]
R = [rwh("DT85M", th) for th in OPEN]; add("DT 85 M winding to housing", "K/W", .3, [r[0] for r in R], "maxon catalogue", "slot count assumed"); add("DT 85 M winding time constant", "s", 21., [r[0] * r[1] for r in R], "maxon catalogue", "ours = R x copper only"); add("DT 85 M whole-motor heat capacity", "J/K", 810 / 2.35, [741 * c for c in (.42, .45, .47)], "maxon: 810 s over 2.35 K/W", "ours = 741 g times the specific heat of steel, copper, magnet mix")
R = [rwh("U8", th, t.TWO_PHASE_DC) for th in OPEN]; add("T-motor U8 winding to its base", "K/W", .5, [r[0] for r in R], "Lee 2019 table I, measured", "two phases heated, as they did; cross-section borrowed from a sister motor"); add("T-motor U8 winding time constant", "s", 12.9, [r[0] * r[1] for r in R], "Lee 2019 table I, measured")
add("Mini Cheetah winding heat capacity", "J/K", 32., [rwh("Mini Cheetah", {})[1] * f for f in (.85, 1., 1.15)], "Katz 2018", "his thermal mass may hold some iron")
# ---- hold time against torque, blind
def urs(th):
    m = sec("RI50"); return dict(motor=m, em=dict(kM20=.118, sat_T=1e3, sat_n=1., fe_h=0., fe_e=0., J_rotor_kgm2=9e-6), gear=dict(ratio=7.5, eta=1., drag_Nm=0.), gear_g=60., housing_g=100., board_g=30., od_mm=90., length_mm=70., thermal=dict(t.COAT, **th, case_W_per_K=1 / 1.44, board_W=0., R_phase_fet_frac=0., copper_limit_C=100.), _from="published sizes")
def holds(mk, tq, lim, Ta, kind, ph=t.EVEN):
    out = []
    for th in OPEN:
        d = mk(th); c = t.columns([d]); out.append(t.hold_time(c, tq, None, Ta, lim, phases=ph, switch_limit_C=1e9) if kind == "hold" else t.continuous_torque(c, Ta, limits=dict(copper=lim, magnet=1e3, gear=1e3, board=1e3, switch=1e9), phases=ph)[0])
    return out
R = [(lambda r: (r[0], r[1]))(rwh("RI50", th, t.TWO_PHASE_DC)) for th in OPEN]; S = "Urs 2022"
add("Urs RI50 winding to housing", "K/W", .828, [r[0] for r in R], S + " table 3, measured with fan", "1.09 without the fan"); add("Urs RI50 winding heat capacity", "J/K", 15.9, [R[1][1] * f for f in (1.15, 1., .85)], S + " table 3, measured", "18.4 without the fan")
for tq, s0 in ((19.1, 2.), (7.5, 20.)): add(f"Urs hold at {tq} N·m from cold to 100 C", "s", s0, holds(urs, tq, 100., 25., "hold", t.TWO_PHASE_DC), S + " table 2", "their fan-cooled case to air (1.44 K/W) given; winding side ours")
add("Urs continuous torque", "N·m", 4.4, holds(urs, 0, 100., 25., "cont", t.TWO_PHASE_DC), S + " table 2")
T4 = np.array([[43.46, 64.49], [28.35, 48.07], [27.60, 47.11], [35.00, 55.90]]); A = np.stack([np.ones(4), T4[:, 1] ** 2], 1); (a0, k0), *_ = np.linalg.lstsq(A, T4[:, 0], rcond=None); print("RAIPAL loss law P = %.2f + %.5f T^2, worst misfit %.2f W" % (a0, k0, np.abs(A @ [a0, k0] - T4[:, 0]).max()))
def raipal(th):
    m = dict(sec("TBM2G-08526"), stator_od_mm=94., stator_id_mm=61., rotor_od_mm=60.4, rotor_id_mm=48., tooth_w_mm=4.6, yoke_t_mm=4., stack_mm=26.); kM = 1 / (22 * np.sqrt(k0)) * np.sqrt(1 + t.ALPHA_CU * 50)      # k at about 70 C winding
    return dict(motor=m, em=dict(kM20=kM, sat_T=1e3, sat_n=1., fe_h=0., fe_e=0., J_rotor_kgm2=1.2e-4), gear=dict(ratio=22., eta=1., drag_Nm=0.), gear_g=450., housing_g=350., board_g=60., od_mm=100., length_mm=83., thermal=dict(t.COAT, **th, board_W=a0, R_phase_fet_frac=0.), _from="size published, section guessed")
S = "RAIPAL 2026"; hot = [t.steady(t.columns([raipal(th)]), np.array([25.]), np.array([0.]), np.array([0.]), 20., 0.1, 0.)[0][0] for th in OPEN]
add("RAIPAL case to air", "K/W", 1.33, [(x[7] - 20) / (25 * (1 + t.ALPHA_CU * (x[0] - 20)) + a0) for x in hot], S + " table IV, measured, middle of 1.09 to 1.58", "ours has our thigh link on it, theirs an arm")
add("RAIPAL whole heat capacity", "J/K", 742., [t.assemble(t.columns([raipal(th)]))[2].sum() for th in OPEN], S + " table IV, measured, middle of 672 to 965"); add("RAIPAL continuous torque", "N·m", 52., holds(raipal, 0, 80., 20., "cont"), S + " table IV, middle of 47.1 to 64.5")
for tq, s0 in ((180., 26.), (56., 1800.)): add(f"RAIPAL hold at {tq:.0f} N·m from 20 C to 80 C copper", "s", s0, holds(raipal, tq, 80., 20., "hold"), S + " table II", "motor section guessed; which spot reached 80 C is not stated")
add("RAIPAL hold at 180 N·m, if the joint stood perfectly still", "s", 26., holds(raipal, 180., 80., 20., "hold", t.STILL), S + " table II", "the paper says constant current, not whether the joint moved")
text = "quantity,unit,published,ours_best_build,ours_nominal,ours_worst_build,nominal_error,published_in_our_range,source,note\n" + "\n".join(",".join('"%s"' % x if "," in str(x) else str(x) for x in r) for r in rows)
print(text); (ROOT / "analysis/thermal/outside_check.csv").write_text(text + "\n")
