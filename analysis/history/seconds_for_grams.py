"""Hand sketch behind the question we push: what is one second of peak worth in grams?
A motor whose cross-section is fixed (design/knee.json) and whose stack length is free, a gear and shell that do not care about time.
Copper heats with no way out (true for a few seconds), so the current density allowed falls as 1/sqrt(t) and the stack grows as sqrt(t).
Two things bend that line: iron and magnets give up at short times, the skin of the joint lets heat out at long ones.
This is the prediction's arithmetic, written before the map was run. The map (knee/search.py) is the test."""
from common import *
d, s = design(), spec(); m = d["motor"]; N = d["gear"]["ratio"]
# left out: a shorter stack also walks hotter, so it starts its peak hotter; the map carries that, this sheet does not
A = dict(gear_efficiency=.945, T_start_C=70., B1_peak_T=1.10, winding_factor=.93, rho_cu=2.3e-8, cv_cu=3.45e6, end_turn_mm=9., grams_that_do_not_grow=500., walking_rise_K=45.)     # assumed, each
r_y = m["stator_od_mm"] / 2 - m["yoke_t_mm"]; r_b = m["stator_id_mm"] / 2 + m["tip_h_mm"] + m["tip_taper_mm"]
A_cu = (math.pi * (r_y ** 2 - r_b ** 2) - m["slots"] * m["tooth_w_mm"] * (r_y - r_b)) * m["fill"]                    # mm2, all copper in the section
A_fe = math.pi / 4 * (m["stator_od_mm"] ** 2 - (2 * r_y) ** 2) + m["slots"] * m["tooth_w_mm"] * (r_y - r_b) + math.pi * (r_b ** 2 - (m["stator_id_mm"] / 2) ** 2) * .85
A_mag = math.pi / 4 * (m["rotor_od_mm"] ** 2 - (m["rotor_od_mm"] - 2 * m["magnet_t_mm"]) ** 2) * m["magnet_arc"]; A_bi = math.pi / 4 * ((m["rotor_od_mm"] - 2 * m["magnet_t_mm"]) ** 2 - m["rotor_id_mm"] ** 2)
g_per_mm = (A_cu * 8.9 + A_fe * 7.65 + A_mag * 7.55 + A_bi * 7.85) * 1e-3
Tm = s["peak_torque_Nm"] / N / A["gear_efficiency"]; r = m["rotor_od_mm"] / 2 * 1e-3
def stack(t, B=1., fill=1., cool=1.):
    dT = s["copper_limit_C"] - s["ambient_C"] - A["walking_rise_K"] * cool / fill / B ** 2
    J = math.sqrt(dT * A["cv_cu"] / (A["rho_cu"] * t)); return Tm * math.sqrt(2) / (r * A["winding_factor"] * A["B1_peak_T"] * B * J * A_cu * fill * 1e-6) * 1e3, J * 1e-6
rows = []
for t in (.5, 1, 2, 5, 10, 20):
    L, J = stack(t); mm = g_per_mm * L + A_cu * A["end_turn_mm"] * 8.9e-3; tot = mm + A["grams_that_do_not_grow"]
    load = J * A_cu / (2 * math.pi * r * 1e3)
    price = {k: round(g_per_mm * (L - stack(t, **v)[0]), 1) for k, v in dict(magnet=dict(B=1.1), copper_fill=dict(fill=1.1), cooling=dict(cool=.9)).items()}
    rows.append(dict(hold_s=t, stack_mm=round(L, 1), J_rms_A_mm2=round(J, 1), loading_kA_m=round(load, 1), motor_g=round(mm), actuator_g=round(tot), Nm_per_kg=round(140 / tot * 1e3), slope_dlnm_dlnt=round(.5 * g_per_mm * L / tot, 3), grams_saved_by_10_percent_better=price))
out("seconds_for_grams", dict(assumed=A, copper_mm2=round(A_cu), grams_per_mm_of_stack=round(g_per_mm, 1), rows=rows,
    reading="With no saturation the same engineering gains about 45 percent in torque per kilogram by quoting a 1 second peak in place of a 10 second one. Below about 2 s the loading passes what thin teeth and magnets carry, so the real curve must flatten there: that corner is the thing to find.",
    kind="computed by hand formula from assumed inputs; a sketch, not a result"))
