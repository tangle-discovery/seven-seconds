"""The tool that puts the rotor in and takes it out: solid model from cad/layout.py, and a run along the whole stroke.
    python analysis/assembly/tool.py       writes analysis/assembly/tool.glb and tool.json
Pieces: rear plate in the cover rim on three feet, punch, centring sleeve, forked block, rod through the sun, front bridge on the barrel face, puller with four bayonet feet through the web holes,
hand nut on the puller's thread, four plastic strips in the gap. Rotor and puller move; everything else stands still."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT / "cad"), str(ROOT / "analysis/assembly")]
import numpy as np
import assembly, export, look, parts as P
from parts import rev, ring, cyl, pol, at, cut, around, Pos, Box, sector
from layout import Layout, pi, cos, sin, rad
L = Layout(); m = L.m
STROKE = L.H + (m["magnet_len_mm"] - L.H) / 2 + 1.0            # rotor out until the magnets are clear of the iron
ROD = 2 * L.bore - 0.1; SHIM = round(0.7 * m["gap_mm"], 2)
MAT = {"tool_al": (2.70, (0.80, 0.55, 0.20), 1.0, 0.45, "EN AW-6082"), "tool_steel": (7.98, (0.66, 0.68, 0.72), 1.0, 0.25, "316 stainless, ground"), "brass": (8.5, (0.80, 0.62, 0.25), 1.0, 0.35, "brass, so it cannot stick to a magnet"), "pet": (1.38, (0.55, 0.80, 0.95), 0.0, 0.3, "PET film")}
HOLES, FEET = 8, 4; rw = (L.r_hub + L.rri) / 2 + 0.4; rh = min((L.rri - L.r_hub) / 2 - 2.0, rw * sin(pi / HOLES) - 0.9)      # the web holes, same line as cad/parts.py rotor_cup
sk = L.R - 1.3; ztip = max(L.z_p11, L.z_rot1) + 0.75          # puller's plate stands on the front of the sun's teeth
z_top = ztip + 9.0 + STROKE + 1.0                             # underside of the bridge plate: the puller's shoulder must stay below it with the rotor out
PUNCH = 8.75; HOLE = PUNCH + 0.03; Z_BENCH = L.z_brA0 - 28.0; PUSH = 14.0     # the punch passes the rear bore of the housing (8.8) and lets circlip pliers in (17 mm, DIN 471); it stands on the bench beside the plate's feet
SPAN = (z_top + 4.5) - (L.z_cov0 - 3.5)                       # middle of the rear plate to middle of the bridge plate
LEG = 2.4; FOOT = rh - 0.45; ECC = rh - LEG - 0.2; TURN = 2 * ECC / rw                     # bayonet: a round foot off centre on a round leg; turned by TURN it hooks behind the spoke


def rear_plate():
    """Spigot in the cover rim, held by the cover's own six screws; the punch slides in its middle. Three feet as long as the punch stands out below."""
    z0 = L.z_cov0 - 7.0
    b = rev([(HOLE, z0), (L.R + 2, z0), (L.R + 2, L.z_cov0 - 0.05), (sk - 0.03, L.z_cov0 - 0.05), (sk - 0.03, L.z_cov1 + 3.0), (sk - 6, L.z_cov1 + 3.0), (sk - 6, L.z_cov0 - 0.05), (HOLE, L.z_cov0 - 0.05)])
    return cut(b + [sector(L.R - 7, L.R + 2, a - 0.2, a + 0.2, Z_BENCH, z0 + 0.5) for a in around(3, pi / 6)], [q * cyl(0.8, -7.0, 0.5) for q in P.cover_joint(L)])


def punch():
    """Tube round the rod. The rear bearing rests on its nose, which pushes both rings at once."""
    z1 = L.z_brA0 - 14.0; ri = ROD / 2 + 0.015
    return rev([(ri, z1 - 14), (PUNCH, z1 - 14), (PUNCH, z1 - 1.0), (L.rbD - 0.15, z1 - 1.0), (L.rbD - 0.15, z1), (L.rbd + 0.1, z1), (L.rbd + 0.1, z1 - 8.0), (ri, z1 - 8.0)])


def sleeve():
    """Plastic: keeps the waiting bearing in the middle of the rod. The shaft's end pushes it back into the punch."""
    z = L.z_brA0 - PUSH; return ring(ROD / 2 + 0.02, L.rbd - 0.03, z + 0.3, z + 3.7)


def fork():
    """Goes under the punch when the rotor is home: press the housing down on it and the bearing is home."""
    z = Z_BENCH - PUSH; return cut(cyl(14, z, z + PUSH), [Pos(10, 0, z + PUSH / 2) * Box(20 + ROD + 0.6, ROD + 0.6, PUSH + 1)])


def rod(): return cyl(ROD / 2, Z_BENCH, z_top + 26.0) - Pos(0, 0, 0) * cyl(0.01, -1e3, -999)


def bridge():
    """Ring on the barrel face with a 3 mm spigot in the 77 mm bore, three legs, a plate with a 12 mm bore."""
    zj = L.z_joint; foot = rev([(L.r_sp_i + 0.4, zj - 3.0), (L.rso - 0.03, zj - 3.0), (L.rso - 0.03, zj + 0.03), (L.R + 2, zj + 0.03), (L.R + 2, zj + 5), (L.r_sp_i + 0.4, zj + 5)])
    legs = [sector(L.r_sp_i + 0.4, L.R + 2, a - 0.22, a + 0.22, zj + 4, z_top + 1) for a in around(3, pi / 6)]
    plate = ring(6.03, L.R + 2, z_top, z_top + 9)
    win = [cyl(6.5, z_top - 1, z_top + 10, *pol(17, a)) for a in around(3, pi / 6)] + [sector(L.rsi - 1.4, L.rsi + 1.0, b - 0.19, b + 0.19, z_top - 1, z_top + 10) for b in around(4, pi / 4)]
    return cut(foot + legs + plate, win)


def puller():
    """Drawn with the rotor home and hooked. Tube on the rod, plate in front of the rotor, four legs whose off-centre feet pass the web holes and then hook behind the spokes."""
    ri = ROD / 2 + 0.03
    body = rev([(ri, ztip), (rw + 4, ztip), (rw + 4, ztip + 6), (9.0, ztip + 6), (6.0, ztip + 9), (6.0, z_top + 22), (ri, z_top + 22)])
    legs = []
    for a in around(FEET, 0.0):
        legs.append(cyl(LEG, L.z_web0 - 2.5, ztip + 1, *pol(rw, a + ECC / rw)))
        legs.append(cyl(FOOT, L.z_web0 - 2.5, L.z_web0 - 0.2, *pol(rw, a + 2 * ECC / rw)))
    return body + legs


def nut(): return ring(6.02, 16, z_top + 9.05, z_top + 17) - [cyl(2.5, z_top, z_top + 30, *pol(17, a)) for a in around(8)]


def strips():
    a = 8.0 / L.rsi / 2
    return [sector(L.rsi - SHIM - 0.01, L.rsi - 0.01, b - a, b + a, L.z_st0 - 0.5, L.z_joint + 12) for b in around(4, pi / 4)]


def turned(shape, ang): return P.Rot(0, 0, ang) * shape


if __name__ == "__main__":
    import path_check as pc
    cup = np.array(pc.nodes["rotor_cup"].bounding_box()).reshape(2, 3)                # the model on disk must be the same drawing as cad/layout.py now
    if abs(cup[1, 2] - max(L.z_rot1, L.z_hub1)) > 0.06: raise SystemExit(f"cad/out/knee.glb is not this drawing: rotor ends at {cup[1, 2]:.2f}, layout says {max(L.z_rot1, L.z_hub1):.2f}. Run the CAD first.")
    free = P.cyl(0.4, L.z_web0 - 1, L.z_web1 + 1)             # every foot must stand at a hole of the drawn web
    for a in around(FEET, 0.0):
        c = pc.nodes["rotor_cup"] ^ look.solid(*(lambda v, n, t: (v, t))(*export.mesh(at(rw, a) * free, 0.02, 0.2)))
        if c.volume() > 0.01: raise SystemExit("a foot of the puller stands at a spoke: count the holes in the web again")
    I = lambda n, s, mt, **k: assembly.Item(n, s, mt, "tool", **k)
    st = strips(); items = [I("tool_rear_plate", rear_plate(), "tool_al"), I("tool_punch", punch(), "brass"), I("tool_sleeve", sleeve(), "pet"), I("tool_fork", fork(), "tool_al"), I("tool_rod", rod(), "tool_steel"), I("tool_bridge", bridge(), "tool_al"), I("tool_puller", puller(), "brass"), I("tool_nut", nut(), "tool_al")] + [I(f"tool_strip_{i + 1}", s, "pet") for i, s in enumerate(st)]
    for it in items:
        if not it.shape.is_valid: raise SystemExit(f"{it.name} is not a clean solid")
    export.write_glb(ROOT / "analysis/assembly/tool.glb", items, MAT, cuts=False)
    export.write_step(ROOT / "analysis/assembly/tool.step", items, MAT)
    S = {it.name: look.solid(*(lambda v, n, t: (v, t))(*export.mesh(it.shape, 0.02, 0.2))) for it in items}; pc.nodes.update(S)
    still = ["tool_rear_plate", "tool_punch", "tool_sleeve", "tool_rod", "tool_bridge"] + [f"tool_strip_{i + 1}" for i in range(4)] + pc.group("motor_housing", *pc.stator, "preload_spring")
    pc.nodes["tool_bearing_waiting"] = pc.nodes["rotor_bearing_rear"].translate((0, 0, -PUSH))
    rod_in = [n for n in pc.group("sun1", "rotor_cup", "rotor_bearing_front") if pc.depth(S["tool_rod"], pc.nodes[n])[1] > 0.02]
    if rod_in: raise SystemExit(f"the rod does not pass {rod_in}")
    rows = []
    def test(what, moving, fixed, way, reach, must=True):
        d, s, a, b = pc.back_out(moving, fixed, way, reach); rows.append(dict(test=what, free=d == 0, wanted=must, worst_overlap_mm=d, after_moving_mm=s, part=a, against=b)); print(rows[-1], flush=True)
    test(f"rotor with puller out over {STROKE:.1f} mm, against bridge, rod, strips, stator, housing", pc.group(*pc.rotor) + ["tool_puller"], still, pc.F, STROKE)
    test("puller drawn off the rotor without turning: the feet must hold", ["tool_puller"], pc.group("rotor_cup"), pc.F, 8, must=False)
    pc.nodes["tool_puller_turned"] = look.solid(*(lambda v, n, t: (v, t))(*export.mesh(turned(puller(), -math.degrees(TURN)), 0.02, 0.2)))
    test("puller turned back and drawn off: the feet must pass the web holes", ["tool_puller_turned"], pc.group("rotor_cup", "sun1"), pc.F, 24)
    test("four strips drawn out to the front through the bridge's slots, rotor home", [f"tool_strip_{i + 1}" for i in range(4)], pc.group(*pc.rotor, *pc.stator) + ["tool_bridge", "tool_puller"], pc.F, 20)
    test("bridge lifted off", ["tool_bridge"], pc.group("motor_housing", *pc.stator, *pc.rotor) + ["tool_rod", "tool_puller"], pc.F, 45)
    test("the rear bearing waits on the punch's nose and does not fall through", ["tool_bearing_waiting"], ["tool_punch"], pc.B, 3, must=False)
    pc.nodes["tool_punch_home"] = S["tool_punch"].translate((0, 0, PUSH)); pc.nodes["tool_sleeve_home"] = S["tool_sleeve"].translate((0, 0, PUSH - 8.25))
    test(f"rear bearing driven home by the punch, {PUSH:.0f} mm, over the shaft's end", ["tool_punch_home", "rotor_bearing_rear"], pc.group("motor_housing", "rotor_cup", "sun1") + ["tool_rear_plate", "tool_rod"], pc.B, PUSH)
    if pc.depth(pc.nodes["tool_sleeve_home"], pc.nodes["rotor_cup"])[1] + pc.depth(pc.nodes["tool_sleeve_home"], pc.nodes["tool_punch_home"])[1] > 0.02: raise SystemExit("no room for the sleeve between punch and shaft end")
    test("sleeve pushed back into the punch: room for the shaft's end", ["tool_sleeve_home"], pc.group("rotor_cup", "sun1") + ["tool_punch_home", "tool_rod"], pc.B, 0.1)
    pc.nodes["opened circlip"] = pc.opened
    test("circlip, opened to 17 mm by its pliers, through the rear plate with the rod still in", ["opened circlip"], pc.group("motor_housing", "rotor_bearing_rear", *pc.rotor) + ["tool_rear_plate", "tool_rod"], pc.B, 30)
    # the feet's grip: overlap of foot and web behind the hole
    bad = [r["test"] for r in rows if r["free"] != r["wanted"]]; mass = {it.name: round(sum(s.volume for s in it.shape.solids()) * MAT[it.mat][0] / 1000, 1) for it in items}
    (ROOT / "analysis/assembly/tool.json").write_text(json.dumps(dict(_about="Rotor insertion tool, analysis/assembly/tool.py from cad/layout.py. A drawing, not a made thing.", kind="computed", design_version=L.k["version"], stroke_mm=round(STROKE, 1), rod_mm=round(ROD, 2), rod_play_a_side_mm=round(L.bore - ROD / 2, 3), punch_mm=round(2 * PUNCH, 2), plate_hole_mm=round(2 * HOLE, 2), push_home_mm=PUSH, span_mm=round(SPAN, 1), strip_mm=SHIM, turn_deg=round(math.degrees(TURN), 1), web_hole_mm=round(2 * rh, 1), mass_g=mass, tests=rows, failed=bad), indent=1))
    print("failed:", bad)
