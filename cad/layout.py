"""Every size of the machine, worked out from design/knee.json and design/spec.json and nothing else.

z runs along the axis in mm: 0 is the rear face (board side, thigh hidden side), positive goes to the output flange.
Read it like a chain: each plane is the last one plus a thickness or a named clearance. When a chain meets another
(motor length against gear length) the longer one wins, so a different stack, ratio or tooth count still closes.
Clearances and wall thicknesses are choices of the designer and live in C below, one line each with the reason."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
rad, sin, cos, tan, pi, sqrt = math.radians, math.sin, math.cos, math.tan, math.pi, math.sqrt

C = dict(
    cover_t=0.8,            # rear cover skin, 7075 sheet-like turning; stiffened by its own rim
    dome=1.0,               # centre of the cover bulges to let the ankle wires turn out of the tube
    dome_r=16.0,
    plug_air=0.4,           # plug body to cover
    pad_t=0.5,              # gap pad between the bare copper on the front of the board and the bulkhead; the transistors sit on the other face
    bulkhead_t=1.3,         # rear bulkhead of the motor housing, carries the rotor bearings
    coil_air=0.35,          # end turns to any metal (0.15 of resin skin, 0.20 of air, 48 V)
    coil_base=0.45,         # end insulator between iron and end turn
    coil_split=0.12,        # each coil to the middle of its slot
    rotor_over=0.3,         # rotor rim past the magnets each end
    magnet_to_steel=1.6,    # magnet end to the still steel disc of ring 1: less costs drag and pull
    lug_t=2.2, lug_reach=2.25,   # ring-2 lugs, axial and past the ring: a longer lug works as a lever on the thin sleeve (analysis/structure)
    gauge_w=7.0, gauge_h=5.1, relief=0.15,   # strain gauge carrier (SGT-1D, analysis/buyable.json) lies over the sleeve and 1.1 mm of ring each side, all turned to one radius
    neck_l=3.0, neck_t=1.0, neck_open=0.5,   # slotted sleeve between ring-2 teeth and lugs: the torque sensor (length, wall, open share)
    web_t=1.0,              # rotor cup web
    air_axial=0.4,          # turning part to still part, axial
    air_radial=0.6,         # rotor bore to ring-1 cup, radial
    ring1_lip=0.6,          # shoulder of that disc in front of ring 1
    ring1_disc_t=1.2,       # 7075 disc that holds ring 1; as thick as an M2 countersunk head is tall
    cup_wall=1.2,           # 7075 cup round ring 1, thinner when the rotor bore is tight
    shield_t=0.8,           # plastic grease shield and thrust plate behind stage one
    c1_plate_f=2.0, c1_plate_r=1.4,   # carrier-1 plates, steel
    w1=0.3, w2=0.3,         # planet thrust washers
    thrust=0.4,             # plastic thrust washer between carrier 1 and carrier 2
    c2_plate_r=2.6, c2_plate_f=3.0,   # carrier-2 plates, 7075
    post_wall1=1.2, post_wall2=1.5,   # wall left round the slots that hollow the carrier posts
    flange_t=2.4,           # output flange over the crossed roller inner ring
    proud=0.15,             # both bearing rings stand this far out of their seats, so keeper and flange land on the rings (THK width 5 +0/-0.12)
    shield_collar=1.2,      # length added to the running gap behind the grease shield, with a return groove
    target_t=0.5, target_gap=1.3, target_r=13.5,   # inductive target of the output encoder: thickness, gap to the board coils, radius
    keeper_t=1.6,           # outer ring keeper
    lip_t=2.2,              # housing shoulder in front of ring 2, seats the crossed roller outer ring
    gear_wall=1.7,          # housing wall outside ring 2
    gear_wall_min=1.45,     # the same where a large ring 2 needs the room and the thigh screws need theirs
    thigh_t=5.2,            # thigh flange thickness; leaves 4.6 mm of M3 thread in 7075, 1.5 diameters
    joint_past=1.5,         # barrel runs this far past the ring-1 disc, so the joint screw heads keep 1 mm of metal to the edge
    spigot_wall=2.1,        # joint spigot that enters the stator bore of the barrel
    brg_lip=1.0,            # shoulder between the two rotor bearings
    spring_h=2.6,           # stock wave spring CM15-L1 at 25 N
    circlip_t=1.0, clip_washer_t=0.3,      # DIN 471 for 10 mm, and the washer that keeps its turning ears off the bearing's outer race
    enc_t=2.5,              # encoder ring magnets
    two_plugs_from=66.0,    # outside diameter from which the board has room for a plug in and a plug out
    boss_wall=1.4,          # housing boss round the rotor bearings
    tube_clear=0.3,         # wire tube to sun bore, radial
)

SCREW = {   # nominal: (tap drill as modelled = nominal, clearance hole, socket head d, head h, key, csk head d, csk h, pitch)
    "M2": dict(d=2.0, clear=2.2, hd=3.8, hh=2.0, key=1.5, torx=1.70, cd=3.8, ch=1.2, p=0.40),
    "M2.5": dict(d=2.5, clear=2.7, hd=4.5, hh=2.5, key=2.0, torx=2.34, cd=4.7, ch=1.5, p=0.45),
    "M3": dict(d=3.0, clear=3.2, hd=5.5, hh=3.0, key=2.5, torx=2.75, cd=5.5, ch=1.7, p=0.50),
    "M4": dict(d=4.0, clear=4.3, hd=7.0, hh=4.0, key=3.0, torx=3.85, cd=7.5, ch=2.3, p=0.70),
}


def load(knee=None, spec=None):
    k = json.loads(pathlib.Path(knee or ROOT / "design/knee.json").read_text()) if not isinstance(knee, dict) else knee
    s = json.loads(pathlib.Path(spec or ROOT / "design/spec.json").read_text()) if not isinstance(spec, dict) else spec
    return k, s


def gear_radii(st):
    """Tip and root radii of sun, planet, ring for one stage, with the tip shortening the shifts ask for."""
    m, zs, zp, zr, a = st["m_mm"], st["z_sun"], st["z_planet"], st["z_ring"], st["centre_mm"]
    xs, xp, xr = st["x_sun"], st["x_planet"], st["x_ring"]
    k = min(0.0, (a - m * (zs + zp) / 2) / m - (xs + xp))
    return dict(sa=m * (zs / 2 + 1 + xs + k), sf=m * (zs / 2 - 1.25 + xs), pa=m * (zp / 2 + 1 + xp + k), pf=m * (zp / 2 - 1.25 + xp),
                ra=m * (zr / 2 - 1 + xr), rf=m * (zr / 2 + 1.25 + xr))


def package(name):
    """knee.<name> from the package at the top of the repository, never cad/build.py, whatever the search path says."""
    import importlib
    m = sys.modules.get("knee")
    if m is not None and not hasattr(m, "__path__"): del sys.modules["knee"]
    sys.path.insert(0, str(ROOT))
    try: return importlib.import_module(f"knee.{name}")
    finally: sys.path.remove(str(ROOT))


class Layout:
    def __init__(s, knee=None, spec=None, **over):
        s.k, s.spec = load(knee, spec)
        s.c = c = dict(C, **s.k.get("mech", {}).get("clearances", {}), **over)
        m, g, me = s.k["motor"], s.k["gear"], s.k["mech"]
        s.m, s.g, s.me = m, g, me
        s.g1, s.g2 = g["stage1"], g["stage2"]
        s.R = R = s.spec["od_mm"] / 2
        s.rso, s.rsi, s.rro, s.rri = m["stator_od_mm"] / 2, m["stator_id_mm"] / 2, m["rotor_od_mm"] / 2, m["rotor_id_mm"] / 2
        s.rri = min(s.rri, s.rro - m["magnet_t_mm"] - me["wall_min_mm"])                 # a Halbach ring asks for hardly any back iron, but the cup still has to be turned and held
        s.gear_pins()
        s.ryi = s.rso - m["yoke_t_mm"]
        s.Q, s.P, s.H = m["slots"], m["poles"], m["stack_mm"]
        # ------------------------------------------------ coil section, tooth along +x
        th, li = pi / s.Q, m["slot_liner_mm"] + 0.03                  # liner plus a hair of varnish
        s.cy0 = m["tooth_w_mm"] / 2 + li
        s.cx1 = s.rsi + m["tip_h_mm"] + m["tip_taper_mm"] + li
        y = s.cy0
        for _ in range(30):                                   # outer corner sits under the yoke arc
            x = sqrt((s.ryi - li) ** 2 - y ** 2); y = x * tan(th) - c["coil_split"] / cos(th)
        s.cx2, s.cy2 = x, y
        s.cy1 = s.cx1 * tan(th) - c["coil_split"] / cos(th)
        if s.cy1 - s.cy0 < 0.3: raise ValueError(f"slot closes at the bore: {s.cy1 - s.cy0:.2f} mm left for wire")
        s.he = c["coil_base"] + s.cy2 - s.cy0                 # end turn stands this far past the iron
        s.coil_r_max = sqrt(s.cx2 ** 2 + s.cy2 ** 2)
        # ------------------------------------------------ gears
        s.r1, s.r2 = gear_radii(s.g1), gear_radii(s.g2)
        s.ph1, s.ph2 = s.planet_angles(s.g1), s.planet_angles(s.g2)
        s.tube_ri = me["wire_tube_id_mm"] / 2; s.tube_ro = s.tube_ri + me["wire_tube_wall_mm"]
        s.bore = s.tube_ro + c["tube_clear"]
        rb = me["rotor_bearing"]; ob = me["output_bearing"]
        s.rbd, s.rbD, s.rbB = rb["d_mm"] / 2, rb["D_mm"] / 2, rb["B_mm"]
        s.obd, s.obD, s.obB = ob["d_mm"] / 2, ob["D_mm"] / 2, ob["B_mm"]
        s.ob_in, s.ob_out = ob["shoulder_shaft_mm"] / 2, ob["shoulder_housing_mm"] / 2
        s.chain()
        s.radii()
        s.guard()

    def chain(s, spread=0.0):
        """The two axial chains. spread is extra distance between the rotor bearings, found on a second pass."""
        c, m, me = s.c, s.m, s.me
        z = c["dome"]; s.z_cov0 = z; z += c["cover_t"]; s.z_cov1 = z
        plug = me["bus_plug"]
        z += c["plug_air"]; s.z_plug0 = z; z += plug["high_mm"]; s.z_pcb0 = z
        z += me["board_t_mm"]; s.z_pcb1 = z
        z += c["pad_t"]; s.z_bh0 = z; z += c["bulkhead_t"]; s.z_bh1 = z
        z += c["coil_air"] + s.he; s.z_st0 = z; z += s.H; s.z_st1 = z
        s.z_coil1 = z + s.he
        mid = (s.z_st0 + s.z_st1) / 2; hm = m["magnet_len_mm"] / 2
        s.z_mag0, s.z_mag1 = mid - hm, mid + hm
        s.z_rot0, s.z_rot1 = s.z_mag0 - c["rotor_over"], s.z_mag1 + c["rotor_over"]
        # inner chain from the rear: encoder magnet, circlip, bearing, lip, spring, bearing, web, stage one
        z = s.z_pcb1 - 1.3; s.z_menc0 = z; z += c["enc_t"]; s.z_menc1 = z
        z += 0.85 + c["circlip_t"]; s.z_brA0 = z; s.z_clip0 = z - c["clip_washer_t"] - c["circlip_t"]; z += s.rbB; s.z_brA1 = z
        s.z_lip1 = z + c["brg_lip"]; z = s.z_lip1 + spread; s.z_spr0 = z; z += c["spring_h"]; s.z_brB0 = z; z += s.rbB; s.z_brB1 = z
        s.z_web0 = z + 0.2; z = s.z_web0 + c["web_t"]; s.z_web1 = z
        z += c["air_axial"] + c["shield_collar"]; s.z_sh0 = z; z += c["shield_t"]; s.z_sh1 = z
        z += 0.25; s.z_c1r0 = z; z += c["c1_plate_r"]; s.z_c1r1 = z
        z += c["w1"] + 0.05; s.z_p10 = z; z += s.g1["face_mm"]; s.z_p11 = z
        z += c["w1"] + 0.05; s.z_c1f0 = z; z += c["c1_plate_f"]; s.z_c1f1 = z
        inner_front = z + c["thrust"] + 0.1                   # earliest rear face of carrier 2
        # outer chain: end turns, ring-1 disc, ring-2 lugs, the slotted sensor sleeve, teeth
        s.z_rim0 = max(s.z_coil1 + c["coil_air"], s.z_p11 - spread + 0.15 + c["ring1_lip"] - c["ring1_disc_t"])      # a short motor: stage one reaches past it and the disc goes with it
        s.z_rim1 = s.z_rim0 + c["ring1_disc_t"]
        s.z_in0, s.z_in1 = s.z_rim0, s.z_rim1
        s.z_r20 = s.z_rim1; s.z_neck0 = s.z_r20 + c["lug_t"]; s.z_neck1 = s.z_neck0 + c["neck_l"]
        plate = c["c2_plate_r"] + c["w2"] + 0.05
        s.z_p20 = max(s.z_neck1 + 0.15, s.z_rim1 + c["air_axial"] + plate, inner_front + plate)
        s.z_c2r1 = s.z_p20 - c["w2"] - 0.05; s.z_c2r0 = s.z_c2r1 - c["c2_plate_r"]
        slack = s.z_c2r0 - inner_front                        # room left over goes between the two rotor bearings
        room = s.z_rot1 - 1.0 - s.z_web1
        lim = max(0.0, s.z_rim1 - c["ring1_lip"] - 0.15 - s.z_p11)            # ring 1 keeps a shoulder of the disc in front of it
        if min(slack, lim) > 1e-6 and spread == 0.0 and room > 0.2: return s.chain(min(slack, lim, room))
        s.spread = spread
        move = max(0.0, min(slack, lim)); s.thrust_t = c["thrust"] + max(0.0, slack) - move   # and what is left makes the washer between the carriers thicker
        if move > 1e-6:                                       # what the rotor cannot use moves stage one forward
            for n in ("z_c1r0", "z_c1r1", "z_p10", "z_p11", "z_c1f0", "z_c1f1", "z_sh0", "z_sh1"): setattr(s, n, getattr(s, n) + move)
        s.z_p21 = s.z_p20 + s.g2["face_mm"]
        s.z_c2f0 = s.z_p21 + c["w2"] + 0.05
        s.z_r21 = s.z_p21 + 0.3
        s.z_ob0 = max(s.z_c2f0 + c["c2_plate_f"], s.z_r21 + c["lip_t"]); s.z_ob1 = s.z_ob0 + s.obB
        s.z_front = s.z_ob1 + c["flange_t"]
        s.z_joint = max(s.z_rim0 + c["joint_past"], s.z_st1 + 4.8)      # the radial joint screws stay clear of the stator
        #               # barrel end face against the gear housing flange
        s.z_th1 = s.z_joint + c["thigh_t"]                    # face the thigh bracket lands on
        s.length = s.z_front
        front = s.z_front - s.z_p20                             # stage two, its carrier plate, the crossed roller and the flange
        s.len_motor = s.z_coil1 + c["coil_air"] + c["ring1_disc_t"] + c["lug_t"] + c["neck_l"] + 0.15 + front       # board, bulkhead, end turns, stack, end turns, disc, torque sleeve, then the front
        s.len_gear = max(inner_front - spread + plate, s.z_p11 - spread + 0.15 + c["ring1_lip"] + c["lug_t"] + c["neck_l"] + 0.15) + front      # board, two rotor bearings with spring, web, shield, stage one, then its front plate or disc and sleeve, then the front

    def radii(s):
        c, m, me, R = s.c, s.m, s.me, s.R; rb = me["rotor_bearing"]
        s.r_ring1 = s.g1["od_mm"] / 2; s.r_ring2 = s.g2["od_mm"] / 2
        s.r_gh = s.r_ring2 + gear_wall(R, s.r_ring2, s.S("thigh")["hd"])
        s.r_front = max(s.r_gh, s.obD + 4.6)                  # housing round the crossed roller, room for keeper screws
        s.r_sp_i = max(s.rso - c["spigot_wall"], s.coil_r_max + 0.12)      # thin yoke, thin spigot
        s.gauge_z0 = (s.z_neck0 + s.z_neck1 - c["gauge_h"]) / 2; s.gauge_z1 = s.gauge_z0 + c["gauge_h"]; s.r_lug_o = min(s.r_ring2 + c["lug_reach"], s.r_sp_i + 0.3)
        s.r_pilot1 = s.r_sp_i
        s.r_tail = min(s.rbd - 1.0, s.r1["sf"] - 0.15)        # sun 1 has a plain tail, smaller than its root, bonded into the rotor journal
        s.r_hub = s.rbd + 1.0                                 # shoulder for the front bearing, and the sleeve the grease shield runs on
        s.r_cup = min(s.r_ring1 + c["cup_wall"], s.rri - c["air_radial"])                                              # 7075 cup round the first ring
        pin1, pin2 = s.pin1, s.pin2
        s.r_c2r = min(s.g2["centre_mm"] + pin2 + 1.6, s.r2["ra"] - 0.6)
        s.r_c1 = min(s.g1["centre_mm"] + pin1 + 1.6, s.r1["ra"] - 0.5)
        s.r_plug = min(s.r2["sa"] - 0.1, s.g1["centre_mm"] - pin1 - 0.83)      # tips of sun 2 where it plugs into the carrier-1 plate: 0.8 of metal left to the pin bores
        s.r_lug = min(s.r_ring2 + 1.95, s.r_sp_i - 1.2)            # disc screws, between the lugs
        s.r_shield = s.r1["rf"] + 0.35
        s.z_ring1f = s.z_p11 + 0.15
        s.z_hub1 = s.z_p10 - 0.55                             # rotor cup sleeve reaches forward to just behind the planets
        s.th_sun1, s.th_sun2 = 0.0, 0.0
        s.r_menc = s.rbd + 2.6; s.r_board_i = s.r_menc + 0.8 + 0.4; s.r_board = R - 1.3 - 1.6 - 0.5; s.r_board_screw = s.r_board - 2.6
        s.lead_angles = [rad(90 + d) for d in (-36, 0, 36)]                           # 1 mm of board between a motor wire's solder ring and a screw head
        n = me["bus_plug"].get("count", 1); hw = me["bus_plug"]["wide_mm"] / 2; w = 2 * math.atan((hw + 0.3) / (sqrt(R**2 - hw**2) - 0.15 - me["bus_plug"]["long_mm"]))      # side by side, touching at their inner corners
        s.lead_groove = pi / s.Q; s.flex_w = 3.0; s.flex_d = min(0.45, me["wall_barrel_mm"] - me["wall_min_mm"])      # flat groove in the housing bore for the flex of the torque gauges, far from the motor wires
        s.plug_angles = [rad(270) + (i - (n - 1) / 2) * w for i in range(n)]
        q = max(pi / 4, (n - 1) / 2 * w + math.asin(min(1.0, (hw + 2.2) / s.r_board_screw))); s.board_screw_angles = [pi / 4, 3 * pi / 4, 3 * pi / 2 - q, 3 * pi / 2 + q]        # the lower two make room for the plugs on a small board
        s.z_tgt1 = min(s.z_pcb0 - c["target_gap"], s.z_menc0 - 1.0 - 0.2); s.z_tgt0 = s.z_tgt1 - c["target_t"]; s.z_tube0 = s.z_tgt0 - 0.9
        s.pin2_in = c["c2_plate_f"] - 0.4                     # pins stop on a thin floor with a push-out hole
        s.r_hub2 = max(s.tube_ro + 4.0, s.g2["centre_mm"] - pin2 - 1.3)
        s.r_hub3 = max(s.r_hub2, s.obd - 4.3 - s.S("shank")["d"] / 2 - 1.4)          # hub is a ring in front of the pins
        s.r_flange = s.ob_in + 0.75
        s.z_hubf = s.z_ob1 - c["proud"]; s.shank_depth = min(8.0, s.z_hubf - s.z_c2f0 - 0.3); s.dowel_in = s.obB - 0.8
        N = s.g2["planets"]; s.dowel_angles = list(s.ph2)
        s.flange_screw_angles = [(a + b) / 2 for a, b in zip(s.ph2, s.ph2[1:] + [s.ph2[0] + 2 * pi])]

    def gear_pins(s):
        """Pin, bore and needle sizes come from the gear model; a number in design/knee.json wins over it."""
        gear = package("gear")
        ev = gear.evaluate(dict(s.g, T_peak_Nm=float(s.spec["peak_torque_Nm"])))
        for i, st, d in ((1, s.g1, ev["stage1"]), (2, s.g2, ev["stage2"])):
            pin = float(st.get("pin_d_mm", d["pin_d_mm"])) / 2; nd = float(st.get("needle_d_mm", d["needle_d_mm"]))
            setattr(s, f"pin{i}", pin); setattr(s, f"nd{i}", nd); setattr(s, f"pinb{i}", float(st.get("pin_bore_mm", d.get("pin_bore_mm", 1.3 * pin))) / 2)

    def S(s, which): return SCREW[s.me[f"{which}_screws"]["size"]]

    @staticmethod
    def planet_angles(st):
        n = st["z_sun"] + st["z_ring"]; N = st["planets"]
        return [round(i * n / N) * 2 * pi / n for i in range(N)]

    def guard(s):
        """Fail loudly before any solid is made, and say which number to move."""
        bad = []; w = s.me["wall_min_mm"]
        def need(name, have, want, move):
            if have < want - 1e-6: bad.append(f"{name}: {have:.2f} mm, needs {want:.2f}. {move}")
        need("length limit minus length", s.spec["length_mm"] - s.length, 0, "Lower motor.stack_mm or the gear face widths, or raise length_mm in the spec.")
        need("barrel wall", s.R - s.rso, 1.2, "Lower motor.stator_od_mm or raise od_mm in the spec.")
        need("7075 cup wall round ring 1", s.r_cup - s.r_ring1, 0.6, "Ring 1 is too big for the rotor bore: lower gear.stage1.od_mm or raise motor.rotor_id_mm.")
        need("ring-1 rim under the root", s.r_ring1 - s.r1["rf"], w, "Raise gear.stage1.od_mm.")
        need("ring-2 rim under the root", s.r_ring2 - s.r2["rf"], min(1.2, 1.6 * s.g2["m_mm"]), "Raise gear.stage2.od_mm.")
        need("disc shoulder in front of ring 1", s.z_rim1 - s.z_ring1f, 0.5, "Lower gear.stage1.face_mm or raise motor.stack_mm.")
        need("sun-1 tail wall", s.r_tail - s.bore, 0.65, "Lower mech.wire_tube_id_mm, or take a sun with more teeth, or a rotor bearing with a bigger bore.")
        need("sun-2 wall to the bore", s.r2["sf"] - s.bore, 1.2, "Lower mech.wire_tube_id_mm or raise gear.stage2.z_sun.")
        need("tooth height left where sun 2 plugs into carrier 1", s.r_plug - s.r2["sf"], 0.45, "Raise gear.stage1.centre_mm, lower gear.stage1.pin_d_mm, or take fewer teeth on sun 2.")
        need("spigot wall outside the coils", s.rso - s.r_sp_i, 1.2, "Raise motor.yoke_t_mm.")
        for n, st, r in (("1", s.g1, s.r1), ("2", s.g2, s.r2)):
            ang = min((b - a) for a, b in zip(s.planet_angles(st), s.planet_angles(st)[1:] + [2 * pi]))
            need(f"planet to planet, stage {n}", 2 * st["centre_mm"] * sin(ang / 2) - 2 * r["pa"], 0.4, f"Take fewer planets in gear.stage{n}.")
        need("planet-1 rim over the needles", s.r1["pf"] - s.pin1 - s.nd1, w, "Lower gear.stage1.pin_d_mm.")
        need("planet-2 rim over the needles", s.r2["pf"] - s.pin2 - s.nd2, 1.0, "Lower gear.stage2.pin_d_mm.")
        need("housing outside ring 2 inside the envelope", s.R - s.r_front, 2.0, "Take a smaller mech.output_bearing or gear.stage2.od_mm, or raise od_mm in the spec.")
        need("ring-2 lugs outside the ring", s.r_lug_o - s.r_ring2, 1.8, "Lower gear.stage2.od_mm: the lugs need room between the ring and the stator's outside.")
        need("carrier-2 rear plate outside its pin", s.r_c2r - s.g2["centre_mm"] - s.pin2, w, "Lower gear.stage2.pin_d_mm.")
        need("bearing hub outside the hub ring", s.obd - s.r_hub3, 5.0, "Take a mech.output_bearing with a bigger bore.")
        n, d, N = s.me["shank_screws"]["count"], s.me["shank_dowels"]["count"], s.g2["planets"]
        if n % N or n == N: bad.append(f"shank_screws.count {n}: use {2 * N}, twice the second stage planets, or a screw meets a planet pin or a flange screw.")
        if d != N: bad.append(f"shank_dowels.count {d}: use {N}, one behind each second stage planet pin.")
        a, b = s.me["thigh_screws"]["count"], s.me["thigh_dowels"]["count"]
        if (a + b) % b: bad.append(f"thigh_screws.count {a} with thigh_dowels.count {b}: the screws must be a multiple of the dowels.")
        need("ring-2 sensor sleeve wall inside the root circle", s.r_ring2 - s.c["neck_t"] - s.r2["rf"], -0.4, "Raise gear.stage2.od_mm.")
        need("metal between the holes on the shank circle", shank_gap(s.obd - 4.3, s.g2["planets"], s.me["shank_dowels"]["d_mm"], s.me["shank_screws"]["size"]), w - 0.05, "Take a smaller mech.shank_screws.size or a mech.output_bearing with a bigger bore.")
        need("groove in the barrel for the gauge flex", s.flex_d, 0.3, "Raise mech.wall_barrel_mm.")
        need("thigh land for the screw heads", s.R - s.r_front, s.S("thigh")["hd"] + 0.2, "Take a smaller mech.thigh_screws.size or mech.output_bearing.")
        need("thigh land beside the dowels", (s.R - s.r_front - s.me["thigh_dowels"]["d_mm"]) / 2, w, "Take a smaller mech.thigh_dowels.d_mm and more of them.")
        need("carrier-1 plate outside its pin", s.r_c1 - s.g1["centre_mm"] - s.pin1, w, "Lower gear.stage1.pin_d_mm.")
        if bad: raise ValueError("this machine does not close:\n  " + "\n  ".join(bad))

    def table(s):
        return {n: round(v, 3) for n, v in vars(s).items() if isinstance(v, (int, float)) and not isinstance(v, bool)}


# ------------------------------------------------------------ joints and bearings for a machine nobody drew before
FACTOR = 1.5          # wanted against the overload, screws counted for nothing (cad/joints.py uses the same)
BEAR_7075 = 600.0     # MPa, assumed: bearing yield of 7075-T6 at two diameters from the edge
DOWEL_SHEAR = 700.0   # MPa, assumed: a hardened steel pin
SHARE = 1.5           # assumed: the hardest dowel carries this much more than the mean


def ring2_limit(od_mm, screw="M2.5"):
    """Largest second ring gear for an outside diameter: housing wall, then a flange wide enough for the thigh screws."""
    return od_mm - 2 * (C["gear_wall_min"] + SCREW[screw]["hd"] + 0.2)


def gear_wall(R, r_ring2, head_d):
    """Housing wall round ring 2: the full one, or what a large ring and the thigh screw heads leave of it."""
    return min(C["gear_wall"], max(C["gear_wall_min"], R - head_d - 0.2 - r_ring2))


def ring1_limit(rotor_id_mm):
    """Largest first ring gear for a rotor bore: cup wall and running gap."""
    return rotor_id_mm - 2 * (C["air_radial"] + 0.6)


def dowel_factor(T_Nm, r_mm, n, d_mm, l_mm):
    """How many times the hardest dowel of a joint stands the torque: the hole in 7075 or the pin itself, whichever goes first."""
    F = T_Nm * 1e3 / r_mm / n * SHARE; return min(BEAR_7075 * d_mm * l_mm, DOWEL_SHEAR * pi / 4 * d_mm**2) / F


ADVICE = {"thigh bracket": "raise od_mm (--od) or lower the torque (--torque)", "ring 2": "raise od_mm (--od), so that its lugs sit further out, or lower the torque (--torque)", "output flange": "raise od_mm (--od), so that a crossed roller with a bigger bore fits, or lower the torque (--torque)",
          "ring 1": "raise gear.stage1.face_mm or od_mm (--od), or lower the torque (--torque)", "sun 1": "take a gear with a bigger ratio or lower the torque (--torque)", "sun 2": "take a second stage with a bigger sun or lower the torque (--torque)"}

def weak_joints(L):
    """What cad/joints.py says of this layout: one sentence for each joint under the factor, with the number to move."""
    if str(ROOT / "cad") not in sys.path: sys.path.insert(0, str(ROOT / "cad"))
    from joints import rows
    return [(r["joint"], f"{r['joint']}: {r['carried_by']}, factor {r['factor']:.2f} at {FACTOR} times the peak, needs {FACTOR}. " + next((v[0].upper() + v[1:] for k, v in ADVICE.items() if r["joint"].startswith(k)), "Lower the torque") + ".") for r in rows(L)[0] if r["factor"] < FACTOR]


def shank_gap(r, N, d, size):
    """Metal between neighbours on the shank circle: N dowels, N M2.5 flange screws half way between them, 2N shank screws between those."""
    a = pi / (2 * N); return 2 * r * sin(a / 2) - SCREW[size]["clear"] / 2 - max(d, SCREW["M2.5"]["cd"]) / 2


def mech_for(spec, motor, gear):
    """A whole mech block for a given motor and gear: crossed roller from the catalogue, dowels and screws from the torque.
    Raises ValueError with the reason when no bearing in the catalogue fits. spec, motor, gear: dicts as in design/."""
    if gear.get("kind", "planetary2") != "planetary2": raise ValueError(f"the drawing knows two simple planetary stages (planetary2), not {gear.get('kind')}. Ask the search for kind planetary2.")
    G, B = package("gear"), package("bearing"); R = spec["od_mm"] / 2; T = spec["peak_torque_Nm"] * G.OVERLOAD; N = gear["stage2"]["planets"]
    me = json.loads((ROOT / "design/knee.json").read_text())["mech"]                      # what does not grow with the machine is kept: board, plug, wall, rotor bearing
    me = json.loads(json.dumps(me)); me["wall_barrel_mm"] = round(R - motor["stator_od_mm"] / 2, 3); me["wire_tube_id_mm"] = float(spec.get("bore_wire_mm", me["wire_tube_id_mm"]))
    if 2 * R < C["two_plugs_from"]: me["bus_plug"]["count"] = 1                          # a machine this small ends the cable chain: its board has no room for a plug that passes the bus on
    even = lambda x, lo: max(lo, 2 * round(x / 2))
    me["joint_screws"]["count"] = 8 if R < 45 else 12                                     # never 10: ten equal screws always meet a lug slot or a disc screw, which repeat every 60 degrees
    base = json.loads((ROOT / "design/spec.json").read_text()); size = spec.get("robot_mass_kg", 45) / base["robot_mass_kg"]; ld = B.knee_loads(); h, hp = ld["hard"]["flat"], ld["hard"]["people"]
    shoulders = {"RAU": (2.5, 4.0), "CRBT": (2.5, 4.0)}; why = []
    rows = sorted((r for r in B.catalogue().values() if r["group"] == "output_bearing"), key=lambda r: r["mass_g"])
    for people in (True, False):                                                          # first a bearing that also stands the sideways moment people make, then one that stands a flat landing
      for r in rows:
        q = next((v for k, v in shoulders.items() if r["id"].startswith(k)), None)
        if q is None: why.append(f"{r['id']}: no shoulder sizes on file for this series"); continue
        fs = min(float(B.crossed_roller(r, h["Fr_N"] * size, h["M_Nm"] * size, h["Fa_N"] * size)["fs"]), float(min(B.crossed_roller(r, ld["Fr_N"] * size, ld["M_Nm"] * size, ld["Fa_N"] * size)["fs"])) / 1.5)
        fp = float(B.crossed_roller(r, hp["Fr_N"] * size, hp["M_Nm"] * size, hp["Fa_N"] * size)["fs"])
        if people and fp < 0.95: continue
        if fs < 1.1: why.append(f"{r['id']}: static safety {fs:.2f} in a flat landing, needs 1.1. Lower robot_mass_kg or raise od_mm"); continue
        m = json.loads(json.dumps(me)); m["output_bearing"] = dict(id=r["id"], d_mm=float(r["d_mm"]), D_mm=float(r["D_mm"]), B_mm=float(r["B_mm"]), pitch_mm=r["pitch_mm"], shoulder_shaft_mm=r["d_mm"] + q[0], shoulder_housing_mm=r["D_mm"] - q[1], safety_flat_landing=round(fs, 2), safety_sideways=round(fp, 2))
        r2 = gear["stage2"]["od_mm"] / 2; flange = lambda k: R - max(r2 + gear_wall(R, r2, SCREW[k]["hd"]), r["D_mm"] / 2 + 4.6)          # what a screw size leaves of the thigh flange
        big = [k for k in ("M3", "M2.5", "M2") if SCREW[k]["hd"] + 0.2 <= flange(k) + 1e-6]; land = flange(big[0] if big else "M2"); rt = R - land / 2
        if not big: why.append(f"{r['id']}: only {land:.1f} mm of flange left outside it for the thigh screws, needs 4.0. Lower gear.stage2.od_mm or raise od_mm"); continue
        lt = C["thigh_t"] - 1.2
        dt = [(n, d) for n in (4, 6, 8) for d in (3.0, 4.0, 5.0, 2.5) if d <= land - 2 * me["wall_min_mm"] + 1e-6 and dowel_factor(T, rt, n, d, lt) >= FACTOR]
        if not dt: why.append(f"{r['id']}: no set of dowels carries {T:.0f} N·m in a {land:.1f} mm flange"); continue
        n, d = dt[0]; m["thigh_dowels"] = dict(d_mm=d, count=n); m["thigh_screws"] = dict(size=big[0], count=n if 3 * n > 4 * R / 10 + 8 else 2 * n)
        rs = r["d_mm"] / 2 - 4.3
        ds = [d for d in (3.0, 4.0, 5.0) if dowel_factor(T, rs, N, d, r["B_mm"] - 0.8) >= FACTOR]
        if not ds: why.append(f"{r['id']}: {N} dowels of 5 mm at radius {rs:.1f} do not carry {T:.0f} N·m into the shank. Raise od_mm (--od), so that a bearing with a bigger bore fits, or lower the torque (--torque)"); continue
        sz = [k for k in ("M4", "M3", "M2.5") if shank_gap(rs, N, ds[0], k) >= me["wall_min_mm"]]
        if not sz: why.append(f"{r['id']}: no room on its shank circle for {3 * N} screws and {N} dowels of {ds[0]:g} mm. Raise od_mm (--od), so that a bearing with a bigger bore fits, or lower the torque (--torque)"); continue
        m["shank_dowels"] = dict(d_mm=ds[0], count=N); m["shank_screws"] = dict(size=sz[0], count=2 * N); m["keeper_screws"]["count"] = even(12 * r["D_mm"] / 61, 8)
        try: L = Layout(dict(motor=motor, gear=gear, mech=m), spec)
        except ValueError as e: why.append(f"{r['id']}: {e}"); continue
        weak = weak_joints(L)
        if weak: why.append(f"{r['id']}: " + " ".join(t for _, t in weak)); continue
        return m
    raise ValueError("no crossed roller in analysis/buyable.json fits this machine:\n  " + "\n  ".join(dict.fromkeys(why)))


if __name__ == "__main__":
    L = Layout(); t = L.table()
    for n in sorted((n for n in t if n.startswith("z_")), key=lambda n: t[n]): print(f"{n:10s} {t[n]:7.2f}")
    print({n: v for n, v in t.items() if not n.startswith("z_")})
