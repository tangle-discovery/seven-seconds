"""The parts list with every gram and every dollar. Writes parts.csv at the top of the repository.
    python analysis/cost/parts.py            from cad/out/masses.json and parts.json, design/knee.json, knee/cost.py, analysis/buyable.json
    python analysis/cost/parts.py --check    reads parts.csv back and compares it with the CAD: fails on any part missing, extra, or a gram off
Mass comes from the CAD alone. Cost comes from knee/cost.py alone: each line of that model is shared over the parts it pays for.
The last rows are work and losses: no mass, but without them the cost columns would not add up."""
import csv, json, pathlib, re, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import cost
COLS = "id,name,count,material,process,supplier part,link,mass_g,mass_kind,cost_1,cost_100,cost_10000,located_by,held_by,reached_by,why it exists".split(",")
K = json.loads((ROOT / "design/knee.json").read_text()); CADM = ROOT / "cad/out/masses.json"; M = json.loads(CADM.read_text()); P = json.loads((ROOT / "cad/out/parts.json").read_text())
BUY = {i["id"]: i for i in json.loads((ROOT / "analysis/buyable.json").read_text())["items"]}
OB, RB, PLUG = (K["mech"][k]["id"] for k in ("output_bearing", "rotor_bearing", "bus_plug")); NOF = "not on file"
# name: (buyable id or "", cost line, weight inside the line (None = by mass), why)
W = {
    "motor_housing": ("", "housing_barrel", 1, "Holds the stator and both rotor bearings on one axis, and carries heat out to the air and the thigh."),
    "stator_core": ("NO20", "laminations", 1, "Turns current into pull. Thin sheet keeps iron loss down at several hundred cycles a second."),
    "stator_insulation": ("Nomex410-5", "winding", 0.05, "Keeps 48 V copper off the iron."),
    "coil": ("MW24H200", "winding", 0.85, "The copper that makes the torque, and the part that gets hot first."),
    "jumper_u": ("", "winding", 0.02, "Joins the coils of phase U."), "jumper_v": ("", "winding", 0.02, "Joins the coils of phase V."), "jumper_w": ("", "winding", 0.02, "Joins the coils of phase W."),
    "star_ring": ("", "winding", 0.02, "Ties the three phases together at one end."), "phase_lead": ("", "winding", 0.02, "Winding ends straight to the board: no plug, no lug, no loss."),
    "rotor_bearing_rear": (RB, "ball_bearings", 1, "One of two that hold the rotor in the middle of a gap as thin as four sheets of paper."), "rotor_bearing_front": (RB, "ball_bearings", 1, "The other one, spaced apart so the rotor cannot tip."),
    "preload_spring": ("CM15-L1", "screws_seals_clips", None, "Takes the play out of both rotor bearings, so they last and do not rattle."), "shaft_circlip": ("DIN471-10", "screws_seals_clips", None, "Stops the rotor walking forward out of its rear bearing."),
    "circlip_washer": ("", "screws_seals_clips", 0.005, "Holds the circlip's turning ears off the bearing's standing outer ring."),
    "rotor_cup": ("", "rotor_ring_and_hub", 1, "Carries the magnets, closes their flux, and leaves its inside free for the first gear stage."), "magnet": (K["motor"]["magnet_grade"], "magnets", 1, "The field the copper pushes against."),
    "sun1": ("", "stage1_sun", 1, "First sun: a plain pinion a grinding wheel can run through, glued into the rotor by its tail."), "encoder_magnet_motor": ("mag_ring_side", "encoder_magnets", 0.4, "Tells the board where the rotor is, so current goes in at the right angle."),
    "tube_guide": ("", "keeper_tube_small", 0.1, "Keeps the ankle wires off the turning shaft."), "encoder_target": ("", "encoder_magnets", 0.6, "Turns with the shank; the board reads it, so the robot knows its knee angle after a power cut."), "winding_sensor_1": ("NTC250", "drive_board", 0.01, "Tells the drive how hot one phase is. Standing still, one phase can be the only hot one."), "winding_sensor_2": ("NTC250", "drive_board", 0.01, "The same for the next phase."), "winding_sensor_3": ("NTC250", "drive_board", 0.01, "The same for the last phase."),
    "brake_switch": ("BSZ075N08NS5", "drive_board", 0.03, "Three switches that join the motor wires when the battery is gone, so the robot sinks and does not drop."),
    "board": ("", "drive_board", 0.35, "Switches the bus into three phases and talks to the robot."), "mosfet": ("ISC016N08NM8" if M["parts"]["mosfet"]["total_g"] > 1.0 else "BSC030N08NS5", "drive_board", 0.16, "Bridge switches: turn the battery into three phases. Two share each place, so a still hold does not cook them."), "shunt": ("CSS2H-2512", "drive_board", 0.05, "Measures phase current, which is how torque is known."),
    "capacitor": ("GRM32", "drive_board", 0.13, "Feeds the switches between pulses."), "gate_driver": ("DRV8353RS", "drive_board", 0.10, "Drives the six gates and guards them."), "torque_chip": ("ADS1220", "drive_board", 0.03, "Reads the torque bridge, a signal of a few millivolts."), "microcontroller": ("STM32G431", "drive_board", 0.06, "Runs the current loop."),
    "can_transceiver": ("TCAN3414", "drive_board", 0.02, "Two wires to the rest of the robot."), "encoder_chip_motor": ("MA732", "drive_board", 0.04, "Reads the motor ring."), "encoder_chip_output": ("IPS2550", "drive_board", 0.04, "Reads the half-moon on the wire tube through coils on the board: the knee's own angle after a power cut."),
    "inductor": ("", "drive_board", 0.01, "Makes 5 V from 48 V."), "small_parts": ("", "drive_board", 0.02, "Resistors, small capacitors, surge clamp."),
    "gap_pad": ("", "grease_and_adhesive", 0.05, "Takes the heat of the switches into the housing."), "bus_plug": (PLUG, "drive_board", 0.02, "Power and signal: one plug in, one out to the ankle."), "bus_plug_pins": (PLUG, "", 0, "Drawn apart from the plug for the page; weighed and paid inside it."),
    "plug_gasket": ("", "screws_seals_clips", 0.01, "Closes the gap round the plugs."), "rear_cover": ("", "rear_cover", 1, "Closes the board in."), "vent": ("", "screws_seals_clips", 0.01, "Lets the air breathe as it warms, so water is not sucked past the lip."),
    "board_screw": ("ISO4762-M2", "screws_seals_clips", None, "Holds the board and squeezes the gap pad."), "cover_screw": ("ISO14581-M2", "screws_seals_clips", None, "Holds the cover."), "joint_screw": ("ISO14581-M2", "screws_seals_clips", None, "Holds motor and gear unit together. Carries motor torque only, never the knee's."),
    "gear_housing": ("", "front_housing", 1, "Carries ring gear, output bearing and thigh bolts: the whole knee torque goes through it."), "ring2": ("", "stage2_ring", 1, "Last ring gear; takes most of the knee torque into the housing."), "ring1": ("", "stage1_ring", 1, "First ring gear, inside the rotor. Steel, for the teeth."), "ring1_cup": ("", "keeper_tube_small", 0.25, "Holds the first ring gear from the housing, in aluminium, for weight."),
    "torque_gauge": ("SGT-1D", "torque_sensing", 0.9, "Feels the twist of the ring gear: the knee torque after friction, which current cannot see."), "gauge_leads": ("", "torque_sensing", 0.1, "Bridge wires to the board."),
    "ring1_screw": ("ISO14581-M2", "screws_seals_clips", None, "Holds the first ring gear's cup in the housing."), "grease_shield": ("", "keeper_tube_small", 0.1, "Keeps grease in the gears and out of the air gap."),
    "planet1": ("", "stage1_planets", 1, "Shares the first stage's load three ways."), "needles1": ("NRB1.5x3.8", "planet_needles", 1, "Lets the planet turn on its pin with little loss."), "washer1": ("", "planet_needles", 0.1, "Keeps the planet off the carrier."), "pin1": ("", "stage1_carrier", 0.1, "Axle of a first planet; hollow, for weight."),
    "planet2": ("", "stage2_planets", 1, "Shares the output stage's load three ways."), "needles2": ("NRB1.5x7.8", "planet_needles", 1, "Carries the largest force in the machine in the least room."), "washer2": ("", "planet_needles", 0.1, "Keeps the planet off the carrier."), "pin2": ("", "stage2_carrier", 0.12, "Axle of an output planet; hollow, for weight."),
    "carrier1_front": ("", "stage1_carrier", 0.65, "Carries the first planets and drives the second sun."), "sun2": ("", "stage2_sun", 1, "Second sun: a plain pinion plugged into the carrier plate, so its teeth can be ground."), "carrier1_rear": ("", "stage1_carrier", 0.25, "Holds the first pins from behind."), "thrust_ring": ("", "keeper_tube_small", 0.03, "Keeps the two carriers from rubbing."),
    "carrier2": ("", "stage2_carrier", 0.88, "Output carrier: takes the torque of three planets to the shank."), "output_bearing_inner": (OB, "output_bearing", None, "Inner ring: turns with the shank."), "output_bearing_outer": (OB, "output_bearing", None, "Outer ring: sits in the thigh side."), "output_bearing_rollers": (OB, "output_bearing", None, "Crossed rollers: one 5 mm row takes push, pull and tipping."),
    "bearing_keeper": ("", "keeper_tube_small", 0.62, "Clamps the outer ring and the seal."), "output_seal": ("", "screws_seals_clips", 0.15, "Keeps grease in and dirt out."), "output_flange": ("", "flange", 1, "Clamps the inner ring and gives the shank its face."),
    "keeper_screw": ("ISO14581-M2", "screws_seals_clips", None, "Holds the keeper against the knee's tipping moment."), "flange_screw": ("ISO14581-M2.5", "screws_seals_clips", None, "Holds the flange until the shank is on."), "flange_shim": ("", "screws_seals_clips", 0.03, "Fills the last tenth between flange and hub, so the bearing's inner ring is really clamped."), "thigh_dowel": ("DP3x8", "screws_seals_clips", None, "Four pins carry the knee's torque into the thigh; the screws only clamp."), "grommet": ("", "screws_seals_clips", 0.01, "Closes the wire tube at the ankle end."),
    "shank_dowel": ("DP4x10", "screws_seals_clips", None, "Takes torque in shear, so the shank screws only clamp."),
    "wire_tube": ("", "keeper_tube_small", 0.15, "Leads the ankle wires through the middle, turning with the shank."), "wire_power_plus": ("", "screws_seals_clips", 0.02, "Bus to the ankle."), "wire_power_minus": ("", "screws_seals_clips", 0.02, "Bus return."), "wire_can_high": ("", "screws_seals_clips", 0.01, "Signal to the ankle."), "wire_can_low": ("", "screws_seals_clips", 0.01, "Signal to the ankle."),
    "varnish": ("EP2000", "potting", 1, "Fills the winding: carries heat out of the copper, stops wires rubbing through and makes one ring of the loose teeth."), "grease": ("BEM34", "grease_and_adhesive", 0.5, "Without it the teeth and needles weld."), "adhesive": ("L648", "grease_and_adhesive", 0.45, "Stator bond, magnet bond, retainers, thread lock, sealant."), "sensors_sleeves_sealant": ("", "grease_and_adhesive", 0.05, "Sleeves on the leads, sealant beads, board coating, lacing, label."), "solder": ("", "drive_board", 0.001, "Joins parts, leads and wires to the board."),
    "hard_anodise": ("", "", 0, "Hard skin where aluminium rubs or clamps; grown from the part, so its gram is already counted there."),
}
# what locates and holds it, where the CAD list leaves the field empty
HELD = {"sensors_sleeves_sealant": ("leads, joints, board", "their own cure"), "winding_sensor": ("the hottest end turn", ""), "torque_chip": ("solder pads", "solder"), "gauge_leads": ("lug slot and stator groove", ""), "screw": ("its own hole", ""), "board": ("solder pads", "solder"), "wire": ("pads on the board, saddle at the bulkhead", ""), "jumper": ("the groove over the yoke, beside the end turns", ""), "star_ring": ("the groove over the yoke, beside the end turns", ""), "phase_lead": ("windows in the bulkhead, holes in the board", ""),
        "output_bearing_rollers": ("the two races", "the two rings"), "bus_plug_pins": ("the plug body", "moulded in"), "varnish": ("slots and end turns", "its own cure"), "grease": ("teeth, needles, rollers", "lip seal and grease shield"), "adhesive": ("the joints named in build.json", "its own cure"), "solder": ("pads", "itself"), "hard_anodise": ("the aluminium parts", "grown from the metal")}
# how it is made, where the choice is ours and not the drawing's: analysis/assembly/stator_split.json
SPL = json.loads((ROOT / "analysis/assembly/stator_split.json").read_text()); Z = K["motor"]["slots"]
MADE = {"stator_core": f"{Z} single teeth: 0.2 mm sheet bonded into a block and wire cut; stamped tooth by tooth from 1,000 machines up; faces 0 to -0.01 mm", "stator_insulation": f"one liner and two end caps a tooth, {Z} sets; caps printed at 1 and 100, moulded at 10,000",
        "coil": f"wound on the loose tooth, {K['motor']['turns']} turns of {SPL['wire']['strands']} wires in rows, neighbours of one phase in one go; by machine from 1,000 up"}
MADE["varnish"] = "drawn in from below under vacuum at 60 C, baked 2 h each at 120, 150, 180 and 210 C"
if "carburised" in K["gear"].get("stage2", {}).get("ring_treatment", ""): MADE["ring2"] = P["ring2"]["make"] + "; or the gaps ground last (build.json, hard_ring_route)"
WHERE = {"stator_core": ("each other's faces round a mandrel, then housing bore and rear ledge", "band until the resin sets, then shrink fit plus Loctite 648")}
def held(n, p, group):
    if n in WHERE: return WHERE[n]
    a, b = p.get("locate", ""), p.get("hold", "")
    for k, (x, y) in HELD.items():
        if (k == "board" and group == "rear" and b == "soldered") or n == k or n.startswith(k + "_") or (k == "screw" and n.endswith("_screw")): return a or x, b or y
    return a, b
STEPS = json.loads((ROOT / "build.json").read_text())["steps"]; WAY = {"rear": "from the rear", "front": "from the front", "bench": "on the bench", "": "on the bench"}
FLUID = {"varnish": "vacuum pot, two cups, oven and scale, on the bench (step S5)", "grease": "syringe, scale under it (steps G2, G10, G11)", "adhesive": "bottle tip or needle at each joint (every step that names it)", "solder": "oven for the board, iron for the leads (steps B1, J3, J4)", "sensors_sleeves_sealant": "iron, cord, sealant gun (steps S3, J1, J6)", "hard_anodise": "tank at the plating shop, seats masked"}
def reached(n):
    """The tool and the side for the step of build.json where the part goes in, so that the two files cannot disagree."""
    if n in FLUID: return FLUID[n]
    for s in STEPS:
        if n in s["parts"]: return f"{s['tools'] or 'hands'}, {WAY.get(s['way_in'], s['way_in'])} (step {s['id']})"
    return ""


WORK = [("assembly", "Hands on parts: build.json."), ("test_and_calibrate", "Encoder map, torque per amp, leak."), ("scrap_and_rework", "Parts and joints that fail on the way."), ("factory_overhead", "Rent, planning, tools, people not at the bench.")]
SPLIT = {}


def cost_masses():
    g = lambda *n: sum(M["parts"][x]["total_g"] for x in n if x in M["parts"])
    return dict(stator_iron=g("stator_core"), copper=g("coil", "jumper_u", "jumper_v", "jumper_w", "star_ring", "phase_lead"), glue_varnish=g("varnish"), magnets=g("magnet"), rotor_web=g("rotor_cup"), carrier1=g("carrier1_front", "carrier1_rear"), carrier2=g("carrier2"), output_flange=g("output_flange"), motor_housing=g("motor_housing"),
                front_housing=g("gear_housing"), rear_cover=g("rear_cover"), bearing_keeper=g("bearing_keeper"))


EACH = {"mosfet": "ISC016N08NM8", "brake_switch": "BSZ075N08NS5", "shunt": "CSS2H-2512", "capacitor": "GRM32"}      # drawn as one body in the CAD: the pieces are its mass over the mass of one


def pieces(n):
    """How many of a part go into one knee. The CAD melts equal board parts into one body and counts it as one."""
    m = M["parts"][n]; return round(m["total_g"] / BUY[EACH[n]]["mass"]["value"]) if n in EACH and m["count"] == 1 else m["count"]


def rows():
    parts = M["parts"]; miss = sorted(set(parts) - set(W)); gone = sorted(set(W) - set(parts))
    if miss: raise SystemExit(f"no text for CAD parts {miss}: add them to W")
    for n in gone: W.pop(n)
    design = json.loads(json.dumps(K)); design["mech"]["ball_bearings"] = sum(1 for n in W if n.startswith("rotor_bearing")); cm = cost_masses(); price = {}
    for q in (1, 100, 10000):
        d = {}; r = cost.actuator(design, cm, q, detail=d); lines = {k: float(v) for k, v in r["lines"].items()}; d = {k: float(v) for k, v in d.items()}
        for k in ("gears", "carriers_and_output_flange"): lines.pop(k)
        lines.update(d); share = {}
        for n, (_, ln, w, _) in W.items():
            for one in SPLIT.get(ln, (ln,)):
                if not one: continue
                ww = 1.0 if one == "stage2_sun" else w
                share.setdefault(one, {})[n] = ww if ww is not None else -parts[n]["total_g"]
        chips = [n for n, w in W.items() if w[1] == "drive_board" and w[0] and cost.bought(w[0], 1) is not None]; pcs = {n: pieces(n) for n in EACH if n in M["parts"]}
        paid_each = {n: float(cost.bought(W[n][0], q * pcs.get(n, 1))) * pcs.get(n, 1) * (float(cost.INPUTS["ic_volume_cn"][0]) if q >= 1000 else 1.0) for n in chips}
        share["drive_board"] = {**{n: v / lines["drive_board"] for n, v in paid_each.items()}, **{n: 0.01 for n in ("inductor", "small_parts", "solder", "bus_plug") if n in W and n not in chips}}
        if sum(share["drive_board"].values()) >= 1: raise SystemExit("board parts cost more than the board line")
        share["drive_board"]["board"] = 1 - sum(share["drive_board"].values())
        out = {n: 0.0 for n in W}
        for ln, s in share.items():
            fixed = {n: v for n, v in s.items() if v >= 0}; bym = {n: -v for n, v in s.items() if v < 0}
            if bym:                                              # weights given as shares first, the rest by mass
                left = 1 - sum(fixed.values()); t = sum(bym.values()); s = {**fixed, **{n: left * v / t for n, v in bym.items()}}
            t = sum(s.values())
            for n, v in s.items(): out[n] += lines[ln] * v / t
        paid = set(share) | {w for w, _ in WORK}
        if set(lines) - paid: raise SystemExit(f"cost lines nobody pays: {sorted(set(lines) - paid)}")
        price[q] = {**out, **{w: lines[w] for w, _ in WORK}}; price[q]["_total"] = float(r["unit_cost"])
        if abs(sum(v for k, v in price[q].items() if k != "_total") - price[q]["_total"]) > 0.01 * price[q]["_total"] ** 0.5: raise SystemExit(f"cost at {q} does not add up")
    out = []
    order = ["motor", "rotor", "gears1", "gears2", "housing", "output", "rear", "wires", "fluids"]
    for i, n in enumerate(sorted(W, key=lambda n: (order.index(parts[n]["group"]), list(W).index(n)))):
        b, _, _, why = W[n]; m, p, it = parts[n], P.get(n, {}), BUY.get(b, {})
        out.append([f"K{i + 1:02d}", n, pieces(n), m["material"], MADE.get(n) or p.get("make", "") or ("bought" if b else "applied by hand"), it.get("part", NOF if not p.get("make") else "made to drawing"), it.get("link", f"cad/out/parts/{n}.step" if (ROOT / f"cad/out/parts/{n}.step").exists() else NOF), round(m["total_g"], 3), m["how"].split(":")[0],
                    round(price[1][n], 2), round(price[100][n], 3), round(price[10000][n], 4), *held(n, p, m["group"]), reached(n), why])
    for w, why in WORK: out.append([f"W{len(out) + 1 - len(W):02d}", w, 1, "none", "work", "none", "build.json" if w in ("assembly", "test_and_calibrate") else "knee/cost.py", 0, "counted as zero", round(price[1][w], 2), round(price[100][w], 3), round(price[10000][w], 4), "not a part", "not a part", "not a part", why])
    return out, {q: price[q]["_total"] for q in price}


def left_out():
    """What bolts the knee to the robot and is not in our mass. By volume, screw lengths assumed. Writes analysis/cost/left_out.json."""
    pi = 3.14159; head = {"M2.5": (4.5, 2.5, 2.0), "M3": (5.5, 3.0, 2.5), "M4": (7.0, 4.0, 3.0), "M5": (8.5, 5.0, 4.0)}; core = {"M2.5": 2.2, "M3": 2.65, "M4": 3.5, "M5": 4.4}; L = {"M2.5": 10, "M3": 10, "M4": 12, "M5": 14}; I = []
    for what, k in (("thigh bracket to gear housing", "thigh_screws"), ("shank to output flange", "shank_screws")):
        x = K["mech"].get(k); sz = x["size"]; d, h, key = head[sz]; g = (pi / 4 * d * d * h - .866 * key * key * h / 2 + pi / 4 * core[sz] ** 2 * L[sz]) * 7.85e-3; I.append(dict(what=what, screw=f"ISO 4762 {sz} x {L[sz]}", count=x["count"], each_g=round(g, 2), all_g=round(g * x["count"], 1)))
    t = round(sum(i["all_g"] for i in I), 1); say = f"Not in the {M['total_g']:.0f} g: the {' and '.join(str(i['count']) + ' ' + i['screw'].split()[2] for i in I)} screws that bolt it to thigh and shank, about {t:.0f} g, and the cable halves of the plugs."
    (ROOT / "analysis/cost/left_out.json").write_text(json.dumps(dict(_about="Screws and cables that belong to the robot's legs. Script: analysis/cost/parts.py", items=I, screws_g=t, cable_plug_halves="not weighed", kind="computed from head and shank volume at 7.85 g/cm3; lengths assumed, the thickness of thigh bracket and shank decides them", say=say), indent=1)); return say


def old_words(have):
    """Every material in the list, in order.md and in build.json against the drawing and design/knee.json, so that a change of steel cannot leave the old one behind."""
    from knee import gear
    g, mo, bad = K["gear"], K["motor"], []; s1, s2 = g.get("stage1", {}), g.get("stage2", {})
    want = {n: [g["material"]] for n in ("sun1", "sun2", "planet1", "planet2")} | {"ring1": [s1.get("ring_material", gear.RING_MATERIAL).split()[0]], "ring2": [s2.get("ring_material", gear.RING_GUIDED_MATERIAL).split()[0]], "magnet": [mo["magnet_grade"]], "stator_core": [mo["lam"]]}
    skin = {"ring1": s1.get("ring_treatment", gear.RING_MATERIAL), "ring2": s2.get("ring_treatment", "")}
    for n, w in want.items():
        if n in have: bad += [f"{n}: the design says {x}, the list says {have[n]['material']}" for x in w if x not in have[n]["material"]]
    for n, t in skin.items():
        for a, b in (("carburis", "nitrid"), ("nitrid", "carburis")):
            if a in t and n in have and (b in have[n]["material"] + have[n]["process"] or a not in have[n]["material"] + have[n]["process"]): bad.append(f"{n}: the design says '{t}', the list says '{have[n]['material']}; {have[n]['process']}'")
    case = lambda x: re.findall(r"case (\d\.\d+) to (\d\.\d+)", x)
    for n, t in skin.items():
        if n in have and case(t) and set(case(have[n]["material"] + "; " + have[n]["process"])) != set(case(t)): bad.append(f"{n}: the design asks a case of {' to '.join(case(t)[0])} mm, the list, from the drawing, says '{have[n]['material']}'")
    bad += [f"{n}: the drawing says {m['material']}, the list says {have[n]['material']}" for n, m in M["parts"].items() if n in have and have[n]["material"] != m["material"]]
    f = ROOT / "analysis/assembly/order.md"; t = f.read_text() if f.exists() else ""
    if t:
        if f"Design version {K['version']}." not in t: bad.append(f"order.md is not of design version {K['version']}: run analysis/assembly/order.py")
        lines = [z for z in t.split("\n") if z.startswith("| ")]
        bad += [f"order.md does not order {n} in {have[n]['material']}" for n in ("sun1", "planet1", "ring1", "sun2", "planet2", "ring2") if n in have and not any(z.startswith(f"| {n} |") and have[n]["material"] in z for z in lines)]
    b = json.loads((ROOT / "build.json").read_text())
    if b["design_version"] != K["version"]: bad.append(f"build.json is of design version {b['design_version']}, the design is {K['version']}: run analysis/assembly/build.py")
    return bad


def check():
    R = list(csv.DictReader((ROOT / "parts.csv").open())); bad = []; have = {r["name"]: r for r in R if r["id"][0] == "K"}
    for n, m in M["parts"].items():
        if n not in have: bad.append(f"{n} is in the CAD and not in parts.csv")
        elif abs(float(have[n]["mass_g"]) - m["total_g"]) > 0.005 or int(have[n]["count"]) != pieces(n): bad.append(f"{n}: list {have[n]['mass_g']} g x {have[n]['count']}, CAD {m['total_g']} g x {pieces(n)}")
    bad += [f"{n} is in parts.csv and not in the CAD" for n in have if n not in M["parts"]]; s = sum(float(r["mass_g"]) for r in R)
    if abs(s - M["total_g"]) > 0.1: bad.append(f"list adds to {s:.2f} g, headline is {M['total_g']} g")
    bad += old_words(have)
    blank = [f"{r['name']} has no {c}" for r in R for c in COLS if not r[c].strip()]
    print(f"{len(have)} parts, {sum(int(r['count']) for r in have.values())} pieces, {s:.1f} g against {M['total_g']} g in the CAD; cost {sum(float(r['cost_1']) for r in R):.0f} / {sum(float(r['cost_100']) for r in R):.0f} / {sum(float(r['cost_10000']) for r in R):.0f} USD")
    print("\n".join(bad) or "every part and every gram agrees"); print("still blank:", len(blank)); [print("  ", b) for b in blank]
    return 1 if bad else 0


if __name__ == "__main__":
    if "--check" not in sys.argv:
        R, T = rows()
        with (ROOT / "parts.csv").open("w", newline="") as f: w = csv.writer(f); w.writerow(COLS); w.writerows(R)
        print(left_out())
    sys.exit(check())
