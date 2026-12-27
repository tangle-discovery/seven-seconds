#!/usr/bin/env python3
"""Falls, landings and end stops for the machine of design/knee.json: peak torque through the gear because the leg stops and the rotor does not.
  python3 analysis/motion/impact.py      about ten seconds; writes impact.json and page/data/motion.json (with these results in it)
Model and hand formulas: knee.motion.impact. Computed, nothing was dropped."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import gear, motion, thermal
OUT = pathlib.Path(__file__).resolve().parent; R = lambda x, n=0: None if x is None else [round(float(q), n) for q in x] if isinstance(x, (list, tuple)) else round(float(x), n)

d = thermal.load(); sp = json.loads((ROOT / "design/spec.json").read_text()); peak = float(sp["peak_torque_Nm"]); ev = gear.evaluate({k: v for k, v in json.loads((ROOT / "design/knee.json").read_text())["gear"].items()}, peak); N = float(d["gear"]["ratio"]); K = float(ev["stiffness_Nm_per_rad"])
Jm, Jg = float(d["em"]["J_rotor_kgm2"]), float(ev["inertia_kgm2"]); J = Jm + Jg; base = dict(J_rotor=J, ratio=N, k_gear=K, peak_Nm=peak)
def case(name, **kw): r = motion.impact(**{**base, **kw}); return dict(case=name, torque_Nm=R(r["torque_Nm"]), by_hand_Nm=R(r["by_hand_Nm"]), foot_force_N=R(r["foot_force_N"]), body_weights=R(r["body_weights"], 1), knee_force_N=R(r["knee_force_N"]), knee_rate_rad_s=R(r["knee_rate_rad_s"], 1))
rows = [case(f"one foot, step down of {100 * h:.0f} cm", case="landing", drop_m=h) for h in (.05, .10, .20, .30)] + [case("both feet, jump from 30 cm", case="jump"), case("foot catches a kerb in mid swing", case="stumble"), case("rubber end stop", case="stop")]
stop = motion.impact(**{**base, "case": "stop"}); steel = motion.impact(**{**base, "case": "stop", "k_stop": 3e5}); w = max(rows, key=lambda q: q["torque_Nm"])
sweep = dict(what="landing on one foot from 10 cm, one assumption moved at a time", rows=[dict(change=n, **{k: v for k, v in case(n, case="landing", **kw).items() if k in ("torque_Nm", "foot_force_N")}) for n, kw in (("soft sole, 30 kN/m", dict(k_contact=3e4)), ("hard sole, 300 kN/m", dict(k_contact=3e5)), ("rotor twice as heavy", dict(J_rotor=2 * J)), ("ratio 10, rotor as here", dict(ratio=10.)), ("motor switched off on touch-down", dict(hold=False, motor_ff_Nm=0.)))])
H = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30]; at = lambda h, **kw: R(motion.impact(**{**base, "case": "landing", "drop_m": h / 100, **kw})["torque_Nm"])
curve = dict(what="torque through the gear against the height of a step down onto one foot, knee slightly bent, motor holding the pose", drop_cm=H, torque_Nm=[at(h) for h in H], soft_sole_Nm=[at(h, k_contact=3e4) for h in H], hard_sole_Nm=[at(h, k_contact=3e5) for h in H], peak_torque_Nm=peak, soles="10 mm rubber 100 kN/m; soft 30, hard 300 kN/m, all assumed", kind="computed: knee.motion.impact")
steps = {f"{dt * 1e6:g} us": R(motion.impact(**base, case="landing", dt=dt)["torque_Nm"], 3) for dt in (4e-6, 2e-6, 1e-6)}
side = json.loads((OUT / "sideways_line.json").read_text()) if (OUT / "sideways_line.json").exists() else None
res = dict(kind="computed: analysis/motion/impact.py, knee.motion.impact", design=f"{d.get('name')} v{d.get('version', 0)}", inputs=dict(rotor_inertia_kgm2=dict(value=J, of_it_gears=Jg, kind="computed: knee.em and knee.gear"), at_the_joint_kgm2=R(J * N * N, 4), ratio=N, gear_stiffness_Nm_per_rad=dict(value=R(K), kind="computed: knee.gear"), sole_N_per_m=dict(value=1e5, kind="assumed: 10 mm rubber; a press test of one sole settles it"), end_stop_Nm_per_rad=dict(value=3e3, kind="assumed: rubber")),
    rows=rows, worst=w, over_peak=R(w["torque_Nm"] / peak, 2), steel_end_stop=dict(torque_Nm=R(steel["torque_Nm"]), by_hand_if_the_leg_stays_put_Nm=R(steel["hard_stop_Nm"]), says="a bare steel stop is not allowed: it needs rubber"), curve=curve, sweep=sweep, time_step=steps)
(OUT / "impact.json").write_text(json.dumps(res, indent=1, ensure_ascii=False)); motion.export("final motion; impact for " + res["design"], dict(impact={k: res[k] for k in ("kind", "design", "rows", "worst", "over_peak", "steel_end_stop", "curve")}))
print(json.dumps(res, ensure_ascii=False))
