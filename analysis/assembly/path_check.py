"""Does it go together? Every part or sub-unit is backed out of its place along the way it came in, against everything already there.
    python analysis/assembly/path_check.py       reads cad/out/knee.glb and cad/layout.py, writes analysis/assembly/path_check.json
Then every screw gets a driver: a straight rod on its axis, against everything that is there when it is turned.
Contact in the final place (press fits, threads, the glue line) is taken off first: only what gets worse on the way counts.
Not seen by this check: things that bend (wires, rings that spring open, the lip) and fingers. The circlip is stood in for by its opened size."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "cad"))
import numpy as np, manifold3d as mf
import look, layout, parts as P
from layout import Layout, SCREW
L = Layout(); DEPTH = 0.06                                     # mm: chord error of the page mesh is 0.05
nodes = {}
for name, ex, col, v, t, mat in look.load(): nodes[name] = look.solid(v, t)
base = lambda n: n.rsplit("_", 1)[0] if n.rsplit("_", 1)[-1].isdigit() else n
def group(*names):
    """All solids whose name, without its running number, is in the list."""
    out = [n for n in nodes if n in names or base(n) in names or n.replace("board_", "", 1) in names]
    miss = [x for x in names if not any(x in (n, base(n), n.replace("board_", "", 1)) for n in nodes)]
    if miss: raise KeyError(f"not in the CAD: {miss}")
    return out
def depth(a, b):
    x = a ^ b; v = x.volume()
    return (2 * v / max(x.surface_area(), 1e-9) if v > 0.02 else 0.0), v


def back_out(moving, fixed, way, reach, stop=None):
    """way: unit vector the part leaves along. Returns the worst new overlap depth, where, and with what."""
    worst = (0.0, 0.0, "", ""); mv = [(n, nodes[n] if isinstance(n, str) else n[1]) for n in moving]; mv = [(n if isinstance(n, str) else n[0], m) for n, m in mv]
    fx = [(n, nodes[n], np.array(nodes[n].bounding_box()).reshape(2, 3)) for n in fixed]; steps = np.unique(np.concatenate([np.arange(0, min(6, reach), 0.4), np.arange(6, reach + 1, 1.2)]))
    for nm, m in mv:
        bb = np.array(m.bounding_box()).reshape(2, 3)
        for fn, f, fb in fx:
            sweep = np.array([np.minimum(bb[0], bb[0] + way * reach), np.maximum(bb[1], bb[1] + way * reach)])
            if (sweep[0] > fb[1]).any() or (sweep[1] < fb[0]).any(): continue
            d0, v0 = depth(m, f)
            for s in steps[1:]:
                b2 = bb + way * s
                if (b2[0] > fb[1]).any() or (b2[1] < fb[0]).any(): continue
                d, v = depth(m.translate(way * s), f)
                if d > max(d0, 0) + DEPTH and v > v0 + 0.05 and d > worst[0]: worst = (round(float(d), 3), round(float(s), 1), nm, fn)
    return worst


F, B = np.array([0, 0, 1.0]), np.array([0, 0, -1.0]); rad = lambda a: np.array([math.cos(a), math.sin(a), 0.0])
stator = ("stator_core", "stator_insulation", "coil", "jumper_u", "jumper_v", "jumper_w", "star_ring", "phase_leads", "winding_sensor"); rotor = ("sun1", "rotor_cup", "magnet", "rotor_bearing_front")
c2 = ("carrier2", "planet2", "needles2", "washer2", "pin2"); c1 = ("carrier1_front", "sun2", "carrier1_rear", "planet1", "needles1", "washer1", "pin1", "thrust_ring"); brg = ("output_bearing_inner", "output_bearing_outer", "output_bearing_rollers")
out3 = ("flange_shim", "output_flange", "flange_screw", "output_seal", "bearing_keeper", "keeper_screw"); r1 = ("ring1", "ring1_cup", "grease_shield"); gh = ("gear_housing", "thigh_dowel", "ring2", "torque_gauge")
gear_unit = gh + brg + c2 + out3 + c1 + r1 + ("ring1_screw",)
motor_unit = ("motor_housing",) + stator + ("preload_spring",) + rotor + ("rotor_bearing_rear", "shaft_circlip", "encoder_magnet_motor", "tube_guide")
bd = ("board", "mosfet", "brake_switch", "torque_chip", "shunt", "capacitor", "gate_driver", "microcontroller", "can_transceiver", "encoder_chip_motor", "encoder_chip_output", "inductor", "small_parts", "bus_plug", "bus_plug_pins"); wires = ("wire_power_plus", "wire_power_minus", "wire_can_high", "wire_can_low")
zc = (L.z_clip0 + L.z_brA0) / 2; opened = mf.Manifold.cylinder(0.9, 17.0 / 2, 17.0 / 2, 64).translate((0, 0, zc - 0.45)) - mf.Manifold.cylinder(3, 5.06, 5.06, 64).translate((0, 0, zc - 1.5))
tgt = ("wire_tube", "encoder_target")
RUN = [("H1", stator, ("motor_housing",), F, 45), ("H3", ("preload_spring",), ("motor_housing",) + stator, F, 45), ("M2", rotor, ("motor_housing", "preload_spring") + stator, F, 48), ("M3", ("rotor_bearing_rear",), ("motor_housing", "preload_spring") + stator + rotor, B, 16),
       ("M5 ring opened to 17 mm", (("opened circlip", opened),), ("motor_housing", "rotor_bearing_rear") + stator + rotor, B, 14), ("M7 encoder ring", ("encoder_magnet_motor",), ("motor_housing", "rotor_bearing_rear", "shaft_circlip") + rotor, B, 14),
       ("M7 tube guide", ("tube_guide",), motor_unit[:-1], B, 16), ("R1 sun into the journal", ("sun1",), ("rotor_cup",), F, 20), ("R5 front bearing", ("rotor_bearing_front",), ("rotor_cup", "sun1", "magnet"), B, 24), ("G1", ("ring2", "torque_gauge"), ("gear_housing",), B, 26), ("G3", brg, gh, F, 14), ("G4", c2, gh + brg, B, 36),
       ("G5", ("flange_shim", "output_flange"), gh + brg + c2, F, 12), ("G6 seal", ("output_seal",), gh + brg + c2 + ("flange_shim", "output_flange", "flange_screw"), F, 10), ("G6 keeper", ("bearing_keeper",), ("gear_housing",) + brg + c2 + ("output_flange", "flange_screw", "output_seal"), F, 10),
       ("G7s", ("sun2",), ("carrier1_front",), F, 16), ("G7 planets and pins", ("planet1", "needles1", "washer1", "pin1"), ("carrier1_front", "sun2"), B, 16), ("G7 rear plate", ("carrier1_rear",), ("carrier1_front", "sun2", "planet1", "needles1", "washer1", "pin1"), B, 10), ("G10", c1, gh + brg + c2 + out3, B, 36),
       ("G9 ring one into its cup", ("ring1", "grease_shield"), ("ring1_cup",), B, 16), ("G11", r1, gh + brg + c2 + out3 + c1, B, 24), ("J1", gear_unit, motor_unit, F, 40), ("J2 tube", ("wire_tube",), gear_unit + ("joint_screw",) + motor_unit, F, 62), ("J3 pad", ("gap_pad",), motor_unit + ("wire_tube",), B, 14), ("J3 board, straight in", bd, motor_unit + ("wire_tube", "gap_pad"), B, 14),
       ("J3t encoder target", ("encoder_target",), motor_unit + bd + ("board_screw", "wire_tube"), B, 12), ("J6 cover", ("rear_cover",), motor_unit + bd + wires + tgt + ("board_screw",), B, 16), ("J7", ("shank_dowel",), gear_unit, F, 14)]


def drivers():
    """Shaft of the driver: T6 and T8 blade 3 mm (PB Swiss PB 6400.6-50, https://hausoftools.com/products/pb-swiss-tools-pb-6400-6-50-multicraft-screwdrivers-torx-6-mm; a Wiha is 3.5), hex key blade as wide as the key, handle of 20 mm starting 45 mm out."""
    J = [("cover_screw", P.cover_joint(L), "csk", motor_unit + bd + ("rear_cover", "board_screw")), ("joint_screw", P.front_joint(L), "csk", motor_unit + gear_unit), ("keeper_screw", [P.Pos(*P.pol(P.keeper_r(L), a), L.z_ob1 + L.c["keeper_t"]) for a in P.keeper_angles(L)], "csk", ("gear_housing",) + brg + c2 + ("output_flange", "flange_screw", "output_seal", "bearing_keeper")),
         ("flange_screw", [P.Pos(*P.pol(P.shank_r(L), a), L.z_front) for a in L.flange_screw_angles], "csk", ("gear_housing", "output_flange") + brg + c2), ("board_screw", [P.Pos(*P.pol(L.r_board_screw, a), L.z_pcb0) * P.Rot(180, 0, 0) for a in P.board_bosses(L)], "cap", motor_unit + bd + ("wire_tube",)),
         ("ring1_screw", [P.Pos(*P.pol(L.r_lug, a), L.z_rim0) * P.Rot(180, 0, 0) for a in P.disc_angles(L)], "csk", gh + brg + c2 + out3 + c1 + r1)]
    rows = []
    for name, locs, kind, fixed in J:
        size = {"flange_screw": L.me.get("flange_screws", {}).get("size", "M2.5")}.get(name, "M2"); r = 1.5 if kind == "csk" else SCREW[size]["key"] / 2 / math.cos(math.pi / 6); z0 = 0.05 if kind == "csk" else SCREW[size]["hh"] + 0.05
        tool = mf.Manifold.cylinder(45, r, r, 24).translate((0, 0, z0)) + mf.Manifold.cylinder(60, 10, 10, 32).translate((0, 0, z0 + 45)); worst = (0.0, "")
        for l in locs:
            T = l.wrapped.Transformation(); t = tool.transform(np.array([[T.Value(i + 1, j + 1) for j in range(4)] for i in range(3)])); bb = np.array(t.bounding_box()).reshape(2, 3)
            for n in group(*fixed):
                fb = np.array(nodes[n].bounding_box()).reshape(2, 3)
                if (bb[0] > fb[1]).any() or (bb[1] < fb[0]).any(): continue
                d, v = depth(t, nodes[n])
                if d > max(DEPTH, worst[0]): worst = (round(float(d), 2), n)
        rows.append(dict(screw=name, count=len(locs), driver_mm=round(2 * r, 1), reaches=worst[0] == 0, blocked_by=worst[1], depth_mm=worst[0]))
    return rows


if __name__ == "__main__":
    rows = []
    for id, mv, fx, way, reach in RUN:
        mv = [n if not isinstance(n, str) else n for n in mv]; names = group(*[n for n in mv if isinstance(n, str)]) + [n for n in mv if not isinstance(n, str)]
        d, s, a, b = back_out(names, group(*fx), way, reach); rows.append(dict(step=id, out="front" if way[2] > 0 else "rear", free=d == 0, worst_overlap_mm=d, after_moving_mm=s, part=a, against=b)); print(rows[-1], flush=True)
    for i, a in enumerate(L.ph2):                               # second-stage planets go in sideways through the carrier windows
        pl = [f"{n}_{i + 1}" for n in ("planet2", "needles2")]; d, s, x, y = back_out(pl, group("carrier2"), rad(a), 34); rows.append(dict(step=f"G2 planet {i + 1}", out="sideways", free=d == 0, worst_overlap_mm=d, after_moving_mm=s, part=x, against=y)); print(rows[-1], flush=True)
    ctl = []                                                    # three moves that must fail: if one passes, the check is blind
    for what, mv, fx, way, reach in (("rear bearing out through the bearing shoulder", "rotor_bearing_rear", "motor_housing", F, 16), ("rotor cup out through the bulkhead", "rotor_cup", "motor_housing", B, 16), ("board forward into the bulkhead", "board", "motor_housing", F, 6)):
        d, z, x, y = back_out(group(mv), group(fx), way, reach); ctl.append(dict(move=what, blocked=d > 0, overlap_mm=d, after_moving_mm=z)); print(ctl[-1], flush=True)
    if not all(c["blocked"] for c in ctl): raise SystemExit("the check is blind: a move that cannot work came out free")
    dr = drivers(); [print(r) for r in dr]
    (ROOT / "analysis/assembly/path_check.json").write_text(json.dumps(dict(_about="Each part backed out the way it came in, against what is there at that moment; then a driver on every screw. analysis/assembly/path_check.py, on cad/out/knee.glb.", design_version=L.k["version"], kind="computed", limit_mm=DEPTH, not_seen="wires, springing rings, the seal lip, fingers", moves=rows, must_fail=ctl, drivers=dr, blocked=[r["step"] for r in rows if not r["free"]] + [r["screw"] for r in dr if not r["reaches"]]), indent=1))
