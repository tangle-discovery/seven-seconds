#!/usr/bin/env python3
"""Would our mass model have called a machine that exists? The Unitree G1 knee, weighed by somebody else, put through the same model that says ours is light.
  python analysis/mass/g1.py  -> analysis/mass/g1.json, g1.md
Known (published or read off photos, validation/motors.json): the motor's cross-section, tooth counts 16/20/56 and 12/18/48, 120 N·m, 80 x 64 mm, 1,085.1 g with its cable.
Not on file: tooth width, copper fill, gear face widths and modules. The gear is therefore the lightest pair our own rules allow at that ratio, so a real one is heavier."""
import json, os, pathlib, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "validation")]
from knee import em, gear, actuator
M = json.loads((ROOT / "validation/motors.json").read_text()); M = M.get("motors", M); g1 = M["Unitree G1 knee"]; spec = json.loads((ROOT / "design/spec.json").read_text()); import run; m = {k: v for k, v in run.inputs(g1).items() if k[0] != "_"}; r = em.motor_map(m, q=.75)
s = {**spec, "peak_torque_Nm": 120, "od_mm": 80, "length_mm": 64}; o = gear.options("planetary2", 22.5, peak_torque_Nm=120., od_limit_mm=67.2, inner_od_limit_mm=m["rotor_id_mm"] - 2.4, sun_bore_min_mm=6.5, ratio_tol=.1, n=1, stack_mm=m["stack_mm"])[0]
c = actuator.compose(m, r, o, s); weighed, cable = 1085.1, 85.0; bare = weighed - cable
out = {"kind": "computed", "model_g": round(c["mass_g"], 1), "weighed_with_cable_g": weighed, "without_cable_g": bare, "cable_kind": "published as an estimate: 'about 1,000 g without'", "error_pct": round(100 * (c["mass_g"] / bare - 1), 1), "motor_g": round(c["mass_motor_g"], 1), "gear_g": round(c["mass_gear_g"], 1), "rest_g": round(c["mass_other_g"], 1), "length_mm": round(c["length_mm"], 1), "length_real_mm": 64, "motor_parts_g": {k: round(float(v), 1) for k, v in r["mass_g"].items()}, "fill_assumed": m.get("fill"), "gear": {k: o[k] for k in ("ratio", "sf_min")}}
(ROOT / "analysis/mass/g1.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1)); print({k: round(v, 1) for k, v in c["parts_g"].items()})
