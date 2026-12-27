#!/usr/bin/env python3
"""The rival design's stated case, ours beside a G1-like knee: 17.5 N·m at the output, motor at 3,000 rpm, 40 C still air, 0.32 W/K to the leg, his limits
(windings 120, housing 80, gears 90, rotor 90 C). His own walking cycle is NOT on file, so his 22 W, 30 W and 37 W while walking are not compared.
G1-like motor: cross-section from validation/motors.json "Unitree G1 knee" (part published, part measured on photographs, part assumed), solved
once by knee.em.motor_map and kept in em_cache.json. Ratio 22.5 = 120 N·m / (5.614 N·m x 0.95) as that file has it. Same thermal build as ours, so the
difference shown is the motor, not the housing.          run: python3 analysis/thermal/rival_case.py"""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "validation")]
from knee import thermal as t
OUT = ROOT / "analysis/thermal"; KEY = "g1_like_" + t.em_key("Unitree G1 knee, validation/motors.json, q 0.75"); LIM = dict(windings=120., housing=80., gears=90., rotor=90.)

def g1():
    f = OUT / "em_cache.json"; c = json.loads(f.read_text())
    if KEY not in c:
        from knee import em; import run
        M = json.loads((ROOT / "validation/motors.json").read_text())["motors"]["Unitree G1 knee"]; m = run.inputs(M); m = {k: v for k, v in m.items() if k[0] != "_"}; r = em.motor_map(m, .75)
        c = json.loads(f.read_text()); c[KEY] = {k: float(r[k]) for k in t.EM_KEYS if k in r} | {"motor": m}; f.write_text(json.dumps(c, indent=0, default=float))
    e = c[KEY]; return dict(name="G1-like", motor=e["motor"], em={k: v for k, v in e.items() if k != "motor"}, od_mm=80., length_mm=68.)

def walk(d, y, Ta=40.):
    """The same build walking a measured gait at 40 C, leg held at air temperature through 0.32 W/K."""
    d = dict(d, thermal=dict(d.get("thermal") or {}, leg_W_per_K=.32)); c = t.columns([d]); Tm, wm, pg = t.joint_to_loss(c, y["torque_Nm"], y["speed_rad_s"], y["acc_rad_s2"]); cu, fe, pg = t.copper20(c, Tm).mean(1), t.iron(c, wm).mean(1), pg.mean(1); T, _ = t.steady(c, cu, fe, pg, Ta, float(wm.mean()), 0.); T = T[0]
    return dict(torque_rms_Nm=round(float(np.sqrt(np.mean(y["torque_Nm"] ** 2))), 2), mean_motor_rpm=round(float(wm.mean()) * 30 / math.pi), C=dict(windings=round(float(max(T[0], T[2])), 1), housing=round(float(T[7]), 1), gears=round(float(max(T[6], T[10])), 1), rotor=round(float(T[5]), 1)), heat_W=dict(copper_20C=round(float(cu[0]), 2), iron=round(float(fe[0]), 2), gear=round(float(pg[0]), 2)))

def win(ours):
    """What it would take to reach his 8.7 N·m: one lever at a time, then together. Coefficients scaled, no new motor solved."""
    out = {}; e, g = ours["em"], ours["gear"]; v = lambda fe=1., drag=1., loss=1., km=1.: dict(ours, em=dict(e, fe_h=e["fe_h"] * fe, fe_e=e["fe_e"] * fe, kM20=e["kM20"] * km), gear=dict(g, drag_Nm=g["drag_Nm"] * drag, eta=1 / (1 + (1 / g["eta"] - 1) * loss)))
    for n, k in (("as is", {}), ("iron loss halved", dict(fe=.5)), ("gear drag halved", dict(drag=.5)), ("gear friction down a quarter", dict(loss=.75)), ("motor constant up 10 %", dict(km=1.1)), ("iron and drag halved", dict(fe=.5, drag=.5)), ("iron and drag halved, friction down a quarter", dict(fe=.5, drag=.5, loss=.75))): out[n] = case(v(**k))["continuous_Nm"]
    return out

def case(d, tau=17.5, rpm=3000., Ta=40.):
    d = dict(d, thermal=dict(d.get("thermal") or {}, leg_W_per_K=.32)); c = t.columns([d]); wj = rpm * 2 * math.pi / 60 / float(c["ratio"][0])
    def at(x):
        Tm, wm, pg = t.joint_to_loss(c, np.array([x]), np.array([-wj])); cu, fe = t.copper20(c, Tm)[:, 0], t.iron(c, wm)[:, 0]; T, _ = t.steady(c, cu, fe, pg[:, 0], Ta, float(wm.mean()), 0.); T = T[0]
        return dict(windings=float(max(T[0], T[2])), housing=float(T[7]), gears=float(max(T[6], T[10])), rotor=float(T[5])), dict(copper_20C=float(cu[0]), iron=float(fe[0]), gear=float(pg[0, 0]))
    lo, hi = 0., 200.
    for _ in range(26): x = (lo + hi) / 2; T, _ = at(x); lo, hi = (x, hi) if all(T[k] <= LIM[k] for k in LIM) else (lo, x)
    T, P = at(tau); Tc, _ = at(lo); who = min(LIM, key=lambda k: LIM[k] - Tc[k]); r = lambda q: {k: round(v, 1) for k, v in q.items()}
    return dict(joint_speed_rad_s=round(wj, 2), C=r(T), heat_W=r(P), continuous_Nm=round(lo, 2), limited_by=who)

if __name__ == "__main__":
    from knee import motion
    ours = t.load(); b = g1(); b.update(gear=dict(ours["gear"], ratio=22.5, eta=.95), gear_g=ours.get("gear_g"), housing_g=ours.get("housing_g"), board_g=ours.get("board_g")); b["thermal"] = dict(t.COAT, R_phase_fet_frac=float(t.columns([ours])["R_phase_fet_frac"][0]))      # its turns are not on file: same bridge share as ours
    same = dict(b, gear=dict(ours["gear"], ratio=22.5))
    res = dict(case=__doc__.split("\n")[0], kind="computed", design=f"{ours.get('name')} v{ours.get('version', 0)}", ours=case(ours), g1_like=case(b), g1_like_with_our_gear_loss=case(same), his_page=dict(continuous_Nm=8.7, kind="published", source="https://grantgao.net/g1-actuator/", note="his calculation, 95 % per stage"), g1_like_em=b["em"], g1_hardware_walk=dict(ours=walk(ours, motion.duty("bent")), g1_like=walk(b, motion.duty("bent")), note="a real G1's measured knee torque and speed, scaled to 45 kg, in the same 40 C air and mounting"), what_it_would_take_Nm=win(ours))
    print(json.dumps(res, indent=1)); (OUT / "rival_case.json").write_text(json.dumps(res, indent=1))
