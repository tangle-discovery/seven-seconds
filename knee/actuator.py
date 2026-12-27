"""One whole actuator from its parts: motor map + gear option + everything else that has mass.
The search, the remix and the checks all compose an actuator here and nowhere else.

compose(motor, mmap, gear, spec) -> dict   scalar, about 50 microseconds, no files read
  motor : cross-section dict (keys in knee/em.py)
  mmap  : knee.em.motor_map(motor)
  gear  : one row from knee.gear.options(...)
OVERHEAD holds the mass model for what is neither motor nor gear. Each entry is a formula and a kind.
Entries marked assumed are replaced by fits to our own CAD (knee/overhead_fit.json) as soon as cad/ has run, and the
gap between the two is printed by overhead_check()."""
import json, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
RHO = {"al": 2.80e-3, "steel": 7.85e-3, "ti": 4.43e-3, "mg": 1.80e-3, "peek": 1.32e-3}   # g/mm3, published densities
PI = math.pi

def ring(od, id_, length, mat):
    return PI / 4 * (od ** 2 - id_ ** 2) * length * RHO[mat]

def end_turn_mm(motor):
    """How far the winding stands out past the stack at each end: half a slot of copper, insulation and a bend."""
    r_s = (motor["stator_id_mm"] if motor["type"] == "in" else motor["stator_od_mm"]) / 2
    r_b = (motor["stator_od_mm"] if motor["type"] == "in" else motor["stator_id_mm"]) / 2
    r_mid = (r_s + r_b) / 2
    coil = (2 * PI * r_mid / motor["slots"] - motor["tooth_w_mm"]) / 2
    return max(1.8, coil + 0.8)            # 0.8 = liner, bobbin and varnish, assumed; settle on the first wound tooth

def resin_room_mm3(motor):
    """Room beside and between the wires, slots and end turns: what copper leaves free of the slot, over the stack and both windings' overhang."""
    a, b = motor["stator_id_mm"] / 2, motor["stator_od_mm"] / 2; d = b - a - motor["yoke_t_mm"] - motor["tip_h_mm"]
    lo = a + motor["tip_h_mm"] if motor["type"] == "in" else a + motor["yoke_t_mm"]; area = PI * ((lo + d) ** 2 - lo ** 2) - motor["slots"] * motor["tooth_w_mm"] * d
    return max(area, 0.) * (1 - motor["fill"]) * (motor["stack_mm"] + 2 * end_turn_mm(motor))

FIT = {}
_f = HERE / "overhead_fit.json"
if _f.exists():
    FIT = json.loads(_f.read_text())

def overhead(motor, gear, spec):
    """Grams of every part that is neither active motor nor gear train. The shape of each formula says how the part grows; its size is
    set by the drawing: fit() divides each part's drawn mass by the formula and writes the ratio to knee/overhead_fit.json."""
    od, k = spec["od_mm"], FIT.get("scale", {})
    he = end_turn_mm(motor)
    L_motor = motor["stack_mm"] + 2 * he + 1.0
    s, t = (od / 80.0) ** 2, spec["peak_torque_Nm"] / 140.0
    g = {}
    if motor["type"] == "in":
        g["motor_housing"] = ring(od, motor["stator_od_mm"], L_motor + 8, "al")          # sleeve runs over the board bay
        g["rotor_web"] = ring(motor["rotor_id_mm"] + 1, 12, 1.2, "steel") * 0.75
    else:                                                                                # not drawn: outside the fit, assumed
        g["motor_housing"] = ring(od, od - 2.0, L_motor + 8, "al")                       # still shroud round a turning can
        g["stator_hub"] = ring(motor["stator_id_mm"], motor["stator_id_mm"] - 4, L_motor, "al") + ring(motor["stator_id_mm"], 14, 2.0, "al")
        g["rotor_web"] = ring(motor["rotor_od_mm"], 12, 1.5, "al")
    g["winding_parts"] = 9.0 * s * (0.5 + 0.5 * motor["stack_mm"] / 18.0)               # slot paper, jumpers, star ring, leads
    g["front_housing"] = 54 * s * (0.5 + 0.5 * t)
    g["rear_cover"] = 13 * s
    g["output_flange"] = 17 * s * (0.4 + 0.6 * t)                                        # loose flange, its shim, screws and dowels; the hub is in the gear's mass
    g["output_bearing"] = 32 * (od / 80.0)
    g["bearing_keeper"] = 8 * s
    g["rotor_bearings"] = 4.5
    g["board"] = 23 * s
    g["encoders_magnets"] = 2.5
    g["connectors_leads"] = 3.6
    g["wire_tube"] = 1.4
    g["screws_pins"] = 4 * (0.6 + 0.4 * t)
    g["sensing_seal"] = 1.5
    g["glue_varnish"] = 3 * s
    g["resin"] = resin_room_mm3(motor) * 1e-3 * 2.73 * .95                               # winding filled with CoolTherm EP-2000, 2.73 g/cm3 published; share filled assumed (analysis/assembly/resin.json)
    return {n: v * k.get(n, 1.0) for n, v in g.items()}

DRAWN = {  # which drawn parts (cad/out/masses.json) each line above stands for
 "motor_housing": ["motor_housing"], "rotor_web": ["rotor_cup"], "winding_parts": ["stator_insulation", "jumper_u", "jumper_v", "jumper_w", "star_ring", "phase_lead", "winding_sensor_1", "winding_sensor_2"],
 "front_housing": ["gear_housing"], "rear_cover": ["rear_cover", "cover_screw", "plug_gasket", "vent", "tube_guide"], "output_flange": ["output_flange", "flange_shim", "flange_screw", "shank_dowel"],
 "output_bearing": ["output_bearing_outer", "output_bearing_inner", "output_bearing_rollers"], "bearing_keeper": ["bearing_keeper", "keeper_screw"],
 "rotor_bearings": ["rotor_bearing_rear", "rotor_bearing_front", "shaft_circlip", "preload_spring"],
 "board": ["board", "capacitor", "bus_plug", "bus_plug_pins", "mosfet", "gap_pad", "small_parts", "inductor", "gate_driver", "shunt", "microcontroller", "can_transceiver", "encoder_chip_motor", "encoder_chip_output", "board_screw"],
 "encoders_magnets": ["encoder_magnet_motor", "encoder_target"], "wire_tube": ["wire_tube", "grommet"], "connectors_leads": ["wire_power_plus", "wire_power_minus", "wire_can_high", "wire_can_low"],
 "screws_pins": ["thigh_dowel", "joint_screw", "ring1_screw"], "sensing_seal": ["torque_gauge", "gauge_leads", "output_seal"], "resin": ["varnish"], "glue_varnish": ["adhesive", "solder", "sensors_sleeves_sealant", "hard_anodise"]}

def fit(design=None, spec=None, masses=None, write=True):
    """Sets the overhead model on the drawing. Returns the table and the parts nobody claims, so nothing drawn can stay uncounted."""
    from . import em, gear as G
    root = HERE.parent
    d = design or json.loads((root / "design/knee.json").read_text()); spec = spec or json.loads((root / "design/spec.json").read_text()); M = masses or json.loads((root / "cad/out/masses.json").read_text())
    drawn = {k: v["total_g"] for k, v in M["parts"].items()}; m = d["motor"]; r = em.motor_map(m); ev = G.evaluate(d["gear"], spec["peak_torque_Nm"])
    FIT.clear(); base = overhead(m, ev, spec); back = r["mass_g"].get("back_iron", 0.0); scale, rows = {}, []
    for n, names in DRAWN.items():
        got = sum(drawn.pop(x, 0.0) for x in names) - (back if n == "rotor_web" else 0.0)
        scale[n] = round(got / base[n], 4); rows.append((n, base[n], got))
    active = {"iron": ("stator_core",), "copper": ("coil",), "magnet": ("magnet",)}
    for n, names in active.items(): rows.append((n + " (solver)", next((v for k, v in r["mass_g"].items() if n in k and "back" not in k), 0.0), sum(drawn.pop(x, 0.0) for x in names)))
    gear_drawn = sum(drawn.values()); rows.append(("gear train", ev["mass_total_g"], gear_drawn))
    ev["front_length_mm"] = ev["length_front_mm"]; fixed = M["length_mm"] - m["stack_mm"] - 2 * end_turn_mm(m) - ev["front_length_mm"]
    out = {"_what": "python -m knee.actuator: drawn mass over formula, part by part, on " + d.get("name", "?"), "scale": scale, "length_fixed_mm": round(fixed, 2), "gear_parts": sorted(drawn), "drawn_total_g": M["total_g"]}
    if write: _f.write_text(json.dumps(out, indent=1))
    FIT.update(out); c = compose(m, r, ev, spec); rows.append(("whole actuator, model after the fit", c["mass_g"], M["total_g"])); rows.append(("length mm", c["length_mm"], M["length_mm"]))
    return rows, out

def length_mm(motor, gear, spec):
    he = end_turn_mm(motor)
    fixed = FIT.get("length_fixed_mm", 17.5)        # rear cover 2, board bay 8, front wall 2.5, output flange and keeper 5
    return fixed + motor["stack_mm"] + 2 * he + gear["front_length_mm"]

def compose(motor, mmap, gear, spec):
    """Mass and size only; heat and time come from knee.thermal, strength from knee.gear, cost from knee.cost."""
    o = overhead(motor, gear, spec)
    motor_g = {k: mmap["mass_g"][k] for k in mmap["mass_g"]}
    gear_g = dict(gear["mass_g"]) if isinstance(gear["mass_g"], dict) else {"gear": gear["mass_g"]}
    total = sum(o.values()) + sum(motor_g.values()) + sum(gear_g.values())
    L = length_mm(motor, gear, spec)
    return {"mass_g": total, "mass_motor_g": sum(motor_g.values()), "mass_gear_g": sum(gear_g.values()), "mass_other_g": sum(o.values()),
            "parts_g": {**motor_g, **gear_g, **o}, "length_mm": L, "fits": L <= spec["length_mm"],
            "Nm_per_kg": spec["peak_torque_Nm"] / total * 1e3}

if __name__ == "__main__":
    rows, out = fit()
    for n, a, b in rows: print(f"{n:38s} formula {a:7.1f}   drawn {b:7.1f}")
    print("counted as gear train:", ", ".join(out["gear_parts"]))
