#!/usr/bin/env python3
"""python dense/weigh.py    weighs the knee twice: the drawing (cad/out/masses.json, which the headline uses) and the pieces one by one (dense/out). Writes dense/mass.md. Mass is volume times density in both; nothing here was put on a scale."""
import collections, json, pathlib
R = pathlib.Path(__file__).resolve().parent.parent; C = json.loads((R / "cad/out/masses.json").read_text()); P = C["parts"]; T_ = json.loads((R / "design/headline.json").read_text())["numbers"]["peak_Nm"]["value"]
INSIDE = ("wire_tube", "tube_liner", "target_", "gauge", "grommet", "tube_guide")                          # of the wiring file, what belongs to the knee itself; its other pieces are the robot's own cables, plugs and clips
W = {"stator core": (["stator_core"], ["stator_core", "stator_insulation"]), "winding and resin": (["winding"], ["coil", "star_ring", "jumper_u", "jumper_v", "jumper_w", "phase_lead", "winding_sensor_1", "winding_sensor_2", "winding_sensor_3", "varnish", "solder"]),
     "rotor": (["rotor"], ["group:rotor"]), "gears, stage one": (["stage_one"], ["group:gears1", "-sun2"]), "gears, stage two": (["stage_two"], ["group:gears2", "sun2", "-torque_gauge", "-gauge_leads"]), "output bearing and flange": (["output"], ["group:output"]), "gear housing": (["gear_housing"], ["group:housing"]),
     "motor housing and cover": (["motor_housing"], ["motor_housing", "rear_cover", "cover_screw"]), "board": (["board"], ["group:rear", "-rear_cover", "-cover_screw", "-encoder_target"]), "tube, gauges, angle target": (["wiring"], ["group:wires", "torque_gauge", "gauge_leads", "encoder_target"])}
def drawn(names):
    s = set()
    for n in names: s |= {k for k, v in P.items() if v["group"] == n[6:]} if n.startswith("group:") else set() if n[0] == "-" else {n}
    return s - {n[1:] for n in names if n[0] == "-"}
rows, used, out = [], set(), 0.0
for what, (subs, names) in W.items():
    d = 0.0
    for s in subs:
        for r in json.loads((R / "dense/out" / s / "manifest.json").read_text())["parts"]:
            m = r["mass_g"] * len(r["places"])
            if s == "wiring" and not any(r["kind"].startswith(x) for x in INSIDE): out += m
            else: d += m
    k = {n for n in drawn(names) if n in P}; used |= k; rows.append((what, sum(P[n]["total_g"] for n in k), d))
rest = sum(v["total_g"] for k, v in P.items() if k not in used); rows.append(("grease, glue, sleeves", rest, 0.0)); a, b = sum(r[1] for r in rows), sum(r[2] for r in rows)
low = [r for r in rows if r[2] < r[1]]; worst = b + sum(r[1] - r[2] for r in low)
T = ["# The same knee weighed twice", "", "Computed by `dense/weigh.py`: volume times density in both columns. Nothing was put on a scale.", "", "| | drawing, g | piece by piece, g | difference |", "|---|---|---|---|"] + [f"| {n} | {x:.1f} | {y:.1f} | {y - x:+.1f} |" for n, x, y in rows] + [f"| **knee** | **{a:.1f}** | **{b:.1f}** | {b - a:+.1f} |", "",
     f"The robot's own cables, plugs and clips that the pieces also show ({out:.1f} g) are not the knee and stand in no column.", f"If in every line the heavier of the two is right, the knee weighs {worst:.0f} g and gives {T_ / worst * 1000:.0f} N·m/kg instead of {T_ / C['total_g'] * 1000:.0f}." ]
(R / "dense/mass.md").write_text("\n".join(T) + "\n"); (R / "dense/mass.json").write_text(json.dumps(dict(drawing_g=round(a, 1), pieces_g=round(b, 1), robot_cables_g=round(out, 1), heavier_of_two_g=round(worst, 1), status="computed", made_by="dense/weigh.py"), indent=1)); print("\n".join(T))
