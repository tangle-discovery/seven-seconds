#!/usr/bin/env python3
"""Which guess matters? Every uncertain input of knee/thermal.py at its worst and best believable value, one at a time, then all the bad ones together.
Three answers are watched: the hottest copper after the G1's own walk (steady, 25 C air), how long 140 N·m is held dead still from there, and the
torque held for ever dead still. Ranges are our judgement (assumed) unless INPUTS names a source.
Writes sensitivity.csv and .json.      run: python3 analysis/thermal/sensitivity.py"""
import copy, json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); OUT = ROOT / "analysis/thermal"
from knee import motion, thermal as t
D = t.load(); Y = motion.duty("bent"); peak = motion.spec()["peak_torque_Nm"]
#   name, worst, best    (dict of thermal inputs, or a function of the design and the duty)
th = lambda **k: lambda d, y: (d.setdefault("thermal", {}).update(k), y)[1]
def em(k, f): return lambda d, y: (d["em"].update({k: d["em"][k] * f}), y)[1]
def gear(loss): return lambda d, y: (d["gear"].update(eta=1 / (1 + (1 / d["gear"]["eta"] - 1) * loss), drag_Nm=d["gear"]["drag_Nm"] * loss), y)[1]
def torque(f): return lambda d, y: dict(y, torque_Nm=y["torque_Nm"] * f)
L = [("resin in the winding: a coat of varnish, or every gap filled", th(**t.COAT), th(resin_filled=1.)), ("gap beside the slot liner (0.10 to 0 mm)", th(liner_air_mm=.10), th(liner_air_mm=0.)), ("bond line stator to housing (0.08 to 0.01 mm)", th(fit_gap_mm=.08), th(fit_gap_mm=.01)),
     ("end turns: in air, or potted at 1 W/m/K", th(), th(end_fill_k=1.)), ("heat out of the gears (half to double)", th(gear_to_housing=.3, stage1_to_housing=.2), th(gear_to_housing=1.2, stage1_to_housing=.8)),
     ("thigh link: a plastic or covered one takes nothing, a big one double", th(thigh_perim_m=.002), th(thigh_perim_m=.4)), ("bolted joint to the thigh (a quarter to double)", th(joint_h=750.), th(joint_h=6000.)), ("knee inside a shell: still air, bare metal inside", th(v_air_m_s=0., emissivity=.2), th(v_air_m_s=1.5, emissivity=.9)),
     ("motor constant, 10 % off", em("kM20", .9), em("kM20", 1.1)), ("iron loss, double to half", lambda d, y: (d["em"].update(fe_h=d["em"]["fe_h"] * 2, fe_e=d["em"]["fe_e"] * 2), y)[1], lambda d, y: (d["em"].update(fe_h=d["em"]["fe_h"] / 2, fe_e=d["em"]["fe_e"] / 2), y)[1]), ("gear loss, 1.5 times to 0.7", gear(1.5), gear(.7)),
     ("walking torque read from the G1 figure, 20 % off", torque(1.2), torque(.8)), ("copper heat capacity, 10 % less fill to 10 % more", lambda d, y: (d["motor"].update(fill=d["motor"]["fill"] * .9), y)[1], lambda d, y: (d["motor"].update(fill=d["motor"]["fill"] * 1.1), y)[1])]

def answer(changes, Ta=25., y=Y):
    d = copy.deepcopy(D)
    for f in changes: y = f(d, y)
    c = t.columns([d]); Tm, wm, pg = t.joint_to_loss(c, y["torque_Nm"], y["speed_rad_s"], y["acc_rad_s2"]); v = min(float(c["v_air_m_s"][0]), 1.5)
    T, _ = t.steady(c, t.copper20(c, Tm).mean(1), t.iron(c, wm).mean(1), pg.mean(1), Ta, float(wm.mean()), v); h = t.hold_time(c, peak, T[0], Ta); ct, who = t.continuous_torque(c, Ta)
    return dict(walk_copper_C=round(float(t.hottest(T)[0]), 1), hold_still_s=round(float(h), 2) if math.isfinite(h) else None, continuous_still_Nm=round(ct, 1), stopped_by=who)

base = answer([]); print("as designed", base); rows = []
for n, lo, hi in L: rows.append(dict(what=n, worst=answer([lo]), best=answer([hi]))); print(n, rows[-1]["worst"], rows[-1]["best"], flush=True)
pick = lambda *w: [l[1] for l in L if any(x in l[0] for x in w)]; pairs = {}      # what a real robot could well have at once: nowhere to put the heat
for n, w, Ta in (("plastic or covered thigh and knee in a shell", ("thigh link:", "inside a shell"), 25.), ("the same on a 40 C day", ("thigh link:", "inside a shell"), 40.), ("the same, walking torque 20 % up", ("thigh link:", "inside a shell", "walking torque"), 25.), ("the same, walking torque 20 % up, 40 C day", ("thigh link:", "inside a shell", "walking torque"), 40.)): pairs[n] = answer(pick(*w), Ta); print(n, pairs[n], flush=True)
bad = [l[1] for l in L]; res = dict(kind="computed: analysis/thermal/sensitivity.py", design=f"{D.get('name')} v{D.get('version', 0)}", as_designed=base, one_at_a_time=rows, no_way_out_for_the_heat=pairs, all_bad_together=answer(bad), all_bad_on_a_40C_day=answer(bad, 40.), all_good_together=answer([l[2] for l in L]))
for k in ("all_bad_together", "all_bad_on_a_40C_day", "all_good_together"): print(k, res[k])
(OUT / "sensitivity.json").write_text(json.dumps(res, indent=1)); q = lambda a: ",".join(str(a[k]) for k in ("walk_copper_C", "hold_still_s", "continuous_still_Nm"))
(OUT / "sensitivity.csv").write_text("input,walk_C_worst,hold_s_worst,continuous_Nm_worst,walk_C_best,hold_s_best,continuous_Nm_best\n" + f"as designed,{q(base)},{q(base)}\n" + "\n".join(f"\"{r['what']}\",{q(r['worst'])},{q(r['best'])}" for r in rows) + f"\nall together,{q(res['all_bad_together'])},{q(res['all_good_together'])}\n")
