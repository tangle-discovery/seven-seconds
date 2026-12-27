#!/usr/bin/env python3
"""The machine's own motor at its peak point, in the second field code (NGSolve: own mesh, own elements, own steel curves, written by somebody who never opened knee/em.py), beside ours.
  python analysis/second/check_final.py            6 rotor positions, about a minute; writes final2d_check.json; exit 1 if the two differ by more than 10 %
Both are plain 2-D here (end loss and the joints between the loose teeth left out on both sides), magnets at 80 C. The second code draws a straight tooth tip, so our tapered one is given its mean height."""
import json, os, pathlib, sys, time
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(v, "1")
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path[:0] = [str(HERE), str(ROOT)]
try: import ngsolve
except ImportError: print("ngsolve is not installed: skipped"); sys.exit(77)
import numpy as np, motorlib, solve2d
from knee import em, gear
d = json.loads((ROOT / "design/knee.json").read_text()); s = json.loads((ROOT / "design/spec.json").read_text()); m = {k: v for k, v in d["motor"].items() if k != "yoke_joint_mm"}; t0 = time.time()
if m["magnet_shape"] == "halbach": print("the second code has no Halbach magnets: skipped"); sys.exit(77)
Br, HcJ = em.MAGNET[m["magnet_grade"]][:2]; motorlib.MAG.update(Br20=Br, HcJ=HcJ * 1e3, HcB=Br / (motorlib.MU0 * em.MU_REC)); solve2d.MAG = motorlib.MAG
b = {k: m[k] for k in ("type", "slots", "poles", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "magnet_arc", "tooth_w_mm", "yoke_t_mm", "slot_open_mm", "stack_mm", "fill")} | dict(tip_h_mm=m["tip_h_mm"] + m["tip_taper_mm"] / 2, turns_per_coil=m["turns"], parallel_paths=m["parallel"])
M = motorlib.Motor({"motor": b}); one = em.motor_map(dict(m, turns=1, parallel=1)); ev = gear.evaluate(d["gear"], s["peak_torque_Nm"]); Tm = float(gear.motor_torque(ev, s["peak_torque_Nm"], s["speed_at_peak_rad_s"])); NI = float(np.interp(Tm, one["curve_T80_Nm"], one["curve_NI"])); iq = NI / m["turns"] * m["parallel"]
rows = []
for f in (.5, 1.):
    R = [solve2d.solve(M, th, (0., iq * f), 80., h=2., order=3) for th in solve2d.positions(M, 6)]; second = float(np.mean([r["T_arkkio"] for r in R])); per = 360 / m["slots"] / (m["poles"] / 2)
    ours = sum(em.solve(m, NI * f, angle=per * i / 6, temps={"magnet": 80.}, q=1.)["torque_Nm"] for i in range(6)) / 6; rows.append(dict(ampere_turns=round(NI * f, 1), phase_A=round(iq * f, 2), ours_2d_Nm=round(ours, 3), second_2d_Nm=round(second, 3), gap_pct=round(100 * (ours / second - 1), 2)))
    print(f"{NI * f:6.0f} ampere-turns: ours {ours:.3f} N·m, second code {second:.3f}, {100 * (ours / second - 1):+.1f} %", flush=True)
out = {"_what": "analysis/second/check_final.py", "kind": "computed", "design": d.get("name"), "rows": rows, "motor_torque_needed_Nm": round(Tm, 3), "dofs": int(R[0]["dofs"]), "seconds": round(time.time() - t0)}; (HERE / "final2d_check.json").write_text(json.dumps(out, indent=1)); sys.exit(1 if max(abs(r["gap_pct"]) for r in rows) > 10 else 0)
