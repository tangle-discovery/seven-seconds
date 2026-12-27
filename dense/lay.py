"""One shared layout for the dense machine: every axis, joint face, bolt circle and port between the parts in dense/sub.
Sizes of the actuator come from cad/layout.py (design/knee.json), so a remix moves this file too. Never type a size that has a name here.

FRAME. Millimetres. The knee's axis is z. z = 0 is the outside of the rear cover, z = L.z_front (59.04) the output flange face. Angle 0 is +x, the FRONT of the robot.
THE LEG. The thigh leaves the knee toward -y (that is UP in the world; the two power plugs point there), the shin toward +y (DOWN in the world).
The shin group is drawn straight (leg stretched). Pictures turn it by KNEE_DEG about +z, which takes the foot to -x: a bent knee.
WHAT TURNS (the word in Sub.add(turns=...)): "motor" rotor, magnets, sun 1, inner races of the two ball bearings; "middle" carrier 1 and sun 2;
"knee" carrier 2, flange, inner race of the crossed roller, through tube, everything of the shin; "planet1", "planet2"; "still" all else.

    from lay import L, A, LEG, PORT, ENV, MATERIALS     # L.z_st0, L.rso ... from cad/layout.py (python cad/layout.py prints them in order)
"""
import math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [p for p in (str(ROOT / "cad"), str(ROOT)) if p not in sys.path]
import layout as _cad                                               # cad/layout.py
class _Lazy:                                                        # cad/parts.py loads build123d (4 s of processor time), so it is only loaded when somebody asks for a solid
    def __getattr__(s, n): import parts; return getattr(parts, n)
CAD = _Lazy()                                                       # cad/parts.py: every existing solid, one function each: CAD.motor_housing(L), CAD.magnet(L) ...
import os
DESIGN = pathlib.Path(os.environ.get("DENSE_DESIGN", ROOT / "design"))    # another machine: DENSE_DESIGN=dense/other python dense/run.py NAME --fast   (its parts go to dense/out_other)
DESIGN = DESIGN if DESIGN.is_absolute() else ROOT / DESIGN; OUT = ROOT / "dense" / ("out" if DESIGN == ROOT / "design" else f"out_{DESIGN.name if DESIGN.name != 'design' else DESIGN.parent.name}")
L = _cad.Layout(DESIGN / "knee.json", DESIGN / "spec.json"); SCREW = _cad.SCREW
rad, deg, pi = math.radians, math.degrees, math.pi

# ------------------------------------------------------------ angles and bolt circles (radians, mm)
def _angles():
    return dict(
        slots=[2 * pi * i / L.Q for i in range(L.Q)],                   # tooth i stands on this angle
        poles=[2 * pi * i / L.P for i in range(L.P)],
        planets=list(L.ph1),                                            # both stages
        posts=CAD.post_angles(L),                                       # carrier posts, between the planets
        plugs=list(L.plug_angles),                                      # 253 and 287 degrees: two XT30, mouth outward
        motor_leads=list(L.lead_angles),                                # 54, 90, 126 degrees, r 34.2: phase leads through the bulkhead into the board
        lugs=CAD.lug_angles(L), gauges=CAD.gauge_angles(L), webs=CAD.web_angles(L),
        gauge_lead=L.lead_groove,                                       # the gauge flex runs back along the barrel's bore here
        ears_screws=CAD.thigh_angles(L), ears_dowels=CAD.thigh_dowel_angles(L),            # 8 screws M2.5 and 4 dowels 3 mm, r = R_EAR
        joint=[pi * (2 * i + 1) / L.me["joint_screws"]["count"] for i in range(L.me["joint_screws"]["count"])],           # radial M2x3, motor housing onto gear housing
        cover=CAD.cover_angles(L),                                      # 6 radial M2 in the rear cover
        keeper=CAD.keeper_angles(L), shank_screws=CAD.shank_angles(L), shank_dowels=list(L.dowel_angles), flange_screws=list(L.flange_screw_angles),
        board_screws=list(L.board_screw_angles),
    )
def _places():
    """the angles and radii above, kept in dense/out/places.json under the text of the design and of cad/, so that build123d is not needed to read them"""
    import hashlib, json, os
    key = hashlib.sha256(b"".join((ROOT / f).read_bytes() for f in (DESIGN / "knee.json", DESIGN / "spec.json", "cad/layout.py", "cad/parts.py", "dense/lay.py"))).hexdigest(); f = OUT / "places.json"
    try: J = json.loads(f.read_text()); assert J["key"] == key
    except Exception:
        J = dict(key=key, A=_angles(), R=[CAD.thigh_r(L), CAD.keeper_r(L), CAD.shank_r(L)]); f.parent.mkdir(parents=True, exist_ok=True); t = f.with_suffix(f".{os.getpid()}"); t.write_text(json.dumps(J)); os.replace(t, f)
    return J["A"], J["R"]
A, (R_EAR, R_KEEPER, R_SHANK) = _places(); R_BOARD_SCREW = L.r_board_screw

# ------------------------------------------------------------ the leg around it
KNEE_DEG = 35.0
LEG = dict(
    # joint faces of the actuator
    ear_face_z=L.z_th1,                                             # 40.44: the thigh ring lands on the front of the ears (its face looks to -z)
    ear_back_z=L.z_joint,                                           # 35.24
    pilot_r=L.r_front, pilot_gap=0.03,                              # the thigh ring's bore slides over the gear housing's nose
    flange_z=L.z_front, flange_r=L.r_flange,                        # the shin hub lands here, 6 screws M4 and 3 dowels 4 mm on R_SHANK, spigot to nothing: the dowels locate it
    barrel_clear_r=42.0,                                            # nothing of the leg comes inside this radius for z < 40.44, except plugs, cables and the clip that holds them
    centre_z=30.0,                                                  # the middle plane of thigh, shin and foot
    # THIGH (y from -45 to -368): a ring plate round the nose, then a C-shaped beam, open to the front (+x), closed by thigh_fit's cover
    thigh_ring=dict(z0=L.z_th1, z1=52.0, ro=49.0),                  # full ring; z1 stays under what turns with the knee (the shin sweeps r > 47 from z = 58.5 up, and r > 50.5 below that)
    thigh_box=dict(x=(-27.0, 22.0), z=(6.0, 54.0), y0=-52.0, y1=-300.0, wall=4.0),                          # back wall x -27..-23, side walls z 6..10 and 50..54, front rims at x = 22; a saddle of radius 43 clears the barrel
    thigh_cover=dict(x=(22.0, 27.0), bosses=[(22.0, y, z) for y in (-85.0, -145.0, -205.0, -265.0) for z in (14.0, 46.0)], thread="M3", boss_r=3.6),       # bosses grow from the side walls, their face at x = 22, threaded
    thigh_tray=dict(face_x=-19.0, bosses=[(-19.0, y, z) for y in (-110.0, -175.0, -240.0) for z in (18.0, 42.0)], thread="M3", boss_r=3.6),                # bosses on the back wall inside, for thigh_fit's tray, board and harness
    thigh_cable_door=dict(y=(-62.0, -78.0), z=(6.0, 10.0), x=(-16.0, 16.0)),                                # opening in the side wall z = 6..10: the two bus cables enter the beam here
    hip=dict(y=-330.0, axis="x", ro=38.0, ri=24.0, face_x=(-27.0, 27.0), bolts=12, bolt_r=31.0, bolt="M4"),  # hip end: machined ring, axis x through (0, -330, 30); the next actuator would bolt here
    stop_thigh=dict(angle=170.0, r=58.0), # knee stop at 125 degrees of bend: a rubber bumper on the thigh at this place, the shin's lug meets it
    # SHIN (drawn straight, y from 0 to 385): hub plate on the flange, a step inward past the thigh ring, then two plates with spacers
    hub=dict(z0=L.z_front, z1=68.0, ro=33.0, bore_r=7.0),
    shin_plates=[(8.0, 12.0), (48.0, 52.0)],                        # two milled plates (z from, to); the hub's arm lands on the outside of the plate at 52 and is joined to it by 6 M4 and 2 dowels between y = 56 and 92
    shin_x=(-24.0, 24.0), shin_y=(54.0, 386.0),
    shin_sweep="nothing of the shin inside r = 50.5 for z < 58.5",
    shin_spacers=[(x, y) for y in (88.0, 238.0, 300.0) for x in (-17.0, 17.0)],                              # hex or round bars between the plates (z 12..48), M4 from both sides
    shin_cover=dict(x=24.0, y=(100.0, 160.0, 220.0, 280.0, 335.0), z=(10.0, 50.0), thread="M2.5"),            # tapped holes in the front edges of both plates for shin_fit's guard
    knee_range=(-3.0, 125.0),
    # ankle: two small rotary motors between the plates, their cranks outside, two push rods down to the foot
    ankle_motors=[dict(c=(0.0, 132.0), axis_z=+1, body=(14.0, 48.0), r=25.0, plate=1, crank_z=(52.6, 58.0), rod_z=62.0), dict(c=(0.0, 190.0), axis_z=-1, body=(12.0, 46.0), r=25.0, plate=0, crank_z=(2.0, 7.4), rod_z=-2.0)],
    ankle_motor_joint=dict(bolt="M3", n=6, r=21.0, a0=0.0, opening_r=14.5),                                   # holes in the plate each motor sits on; the other plate has a window of r = 20 there
    crank_l=26.0,                                                   # crank points to -x (angle 180 degrees), its ball at (-26, motor y)
    rods=dict(x=-26.0, z=(62.0, -2.0), y1=376.0),                   # rods run straight down behind the plates (x = -26) to the foot's horns; M5 rod ends at both ends
    ankle=dict(x=0.0, y=372.0, z=30.0, plate_bore_r=8.0, pin_d=8.0),               # universal joint: pitch pin along z through both plates (688 bearings 8 x 16 x 5 in the plates), roll pin along x in the foot's two yokes
    sole=dict(y=420.0, x=(-75.0, 145.0), z=(-10.0, 70.0)),
)
# ------------------------------------------------------------ ports: where one builder's part meets another's
PORT = dict(
    plug_mouth=[dict(angle=a, r=39.2, z=(2.2, 7.2), wide=15.5) for a in L.plug_angles],                      # board owns the socket half, wiring owns the plug half and its cable
    bus_cable=dict(from_r=52.0, z=4.7, clip=(0.0, -56.0, 3.0), enter=(0.0, -70.0, 8.0), hand_over=[(-7.0, -92.0, 22.0), (7.0, -92.0, 22.0)]),          # wiring's two cables leave the plugs, share a clip on the thigh, go through the door and end in two XT30 halves here; thigh_fit owns what comes after
    ankle_cable=dict(bore_r=L.tube_ri, out=(0.0, 0.0, L.z_front + 9.0), then=[(0, 10, 72), (0, 40, 73), (0, 62, 70)], hand_over=(8.0, 96.0, 40.0)),       # out of the hub's middle, under a small cover on the hub, over the step and between the plates to a 4-way connector; shin_fit owns what comes after
    phase_leads=dict(angles=list(L.lead_angles), r=34.2, z_from=L.z_coil1, z_to=L.z_pcb0),
    gauge_flex=dict(angle=L.lead_groove, r=L.rso, z_from=L.z_joint, z_to=L.z_pcb0),
)
# ------------------------------------------------------------ envelope of each builder: (r_in, r_out, z0, z1) round the knee axis, or a box; run.py checks it
ENV = dict(
    stator_core=("rev", L.rsi - 0.01, L.rso + 0.01, L.z_st0 - 1.2, L.z_st1 + 1.2),
    winding=("rev", L.r_board - 9.3, L.rso + 0.2, 3.9, L.z_coil1 + 0.35),
    rotor=("rev", L.tube_ro, L.rro + 0.01, L.z_menc0 - 0.5, L.z_mag1 + 6.0),
    stage_one=("rev", L.tube_ro, 38.7, L.z_sh0 - 1.0, L.z_neck1),
    stage_two=("rev", L.tube_ro, 36.2, L.z_joint - 1.5, L.z_hubf + 0.01),
    output=("rev", 0.0, L.r_front + 0.01, L.z_c2f0 - 0.1, L.z_front + 0.01),
    gear_housing=("rev", L.ob_out - 0.5, L.R + 0.09, min(L.z_joint - 6.5, L.z_st1), L.z_front - 0.5),
    motor_housing=("rev", 0.0, L.R + 0.35, -0.4, L.z_joint + 0.01),
    board=("rev", 0.0, L.R, L.z_cov1 - 0.1, L.z_bh0 + 0.6),
    wiring=("box", -45, 45, -98, 102, -1, 80),
    thigh=("box", -64, 52, -370, 52, -9, 69),
    thigh_fit=("box", -62, 60, -372, 52, -12, 62),
    shin=("box", -60, 54, -36, 390, 7, 78),
    shin_fit=("box", -62, 48, 50, 388, -10, 72),
    foot=("box", -85, 150, 340, 425, -14, 74),
)
# ------------------------------------------------------------ materials: key: (density g/cm3, sRGB, metal, roughness, grade). dense/render/materials.py holds a real one of each key.
MATERIALS = dict(
    alu_anodised_black=(2.81, "#17181b", 1, .42, "EN AW-7075-T6, hard anodised 25 um"), alu_machined=(2.81, "#b9bcbf", 1, .30, "EN AW-7075-T6, milled"), alu_turned=(2.70, "#c0c3c6", 1, .25, "EN AW-6082-T6, turned"),
    alu_blasted=(2.81, "#9c9fa2", 1, .52, "EN AW-7075-T6, glass bead blasted, natural anodised"), steel_ground=(7.80, "#c9cbcd", 1, .14, "100Cr6, ground"), steel_gear=(7.83, "#8d8f92", 1, .26, "18CrNiMo7-6, case hardened, ground"), steel_turned=(7.85, "#a2a4a7", 1, .30, "42CrMo4, turned"), steel_bright=(7.80, "#d8dadc", 1, .06, "100Cr6, polished ball or roller"),
    steel_black_oxide=(7.85, "#1c1c1e", 1, .40, "12.9 screw, black oxide"), steel_stainless=(7.90, "#c4c4c1", 1, .22, "A2 / 1.4301"), steel_spring=(7.85, "#5b5e63", 1, .28, "C75S / 1.4568"), steel_phosphated=(7.85, "#4a4b4d", 1, .55, "C15, phosphated"),
    lamination=(7.60, "#6f7479", 1, .45, "NO20, 0.20 mm, bonded"), copper_enamel=(8.96, "#a8421c", 1, .22, "Cu-ETP, enamel class 200"), copper_bare=(8.96, "#c8744a", 1, .28, "Cu-ETP"), copper_tinned=(8.96, "#c9c8c2", 1, .30, "tinned copper"), solder=(8.5, "#d2d4d6", 1, .16, "SnPb or SAC305"),
    magnet_nickel=(7.55, "#c3c1b8", 1, .16, "NdFeB N48SH, Ni-Cu-Ni"), brass=(8.45, "#c9a24b", 1, .22, "CuZn39Pb3"), cage_polyamide=(1.25, "#e6dcc3", 0, .5, "PA66 cage"), cage_brass=(8.45, "#b99343", 1, .3, "brass cage"),
    kapton=(1.42, "#b9671a", 0, .18, "polyimide film"), peek=(1.32, "#b79f78", 0, .5, "PEEK 450G"), felt=(0.30, "#6e6a62", 0, .97, "wool felt, oiled"), titanium=(4.43, "#8f8b86", 1, .35, "Ti-6Al-4V"), nomex=(0.95, "#e3dcc4", 0, .85, "aramid paper"), lcp=(1.62, "#d9d3c0", 0, .55, "LCP GF30"), glass_cord=(1.9, "#ece8dc", 0, .8, "glass fibre lacing cord"), resin=(1.95, "#5a4632", 0, .12, "filled potting epoxy"), glue=(1.2, "#3c5a3a", 0, .2, "retaining adhesive, cured"),
    rubber_black=(1.2, "#151515", 0, .8, "NBR 70"), viton_brown=(1.85, "#4a2f20", 0, .6, "FKM 75"), rubber_grey=(1.3, "#5d6063", 0, .75, "silicone"), foam_grey=(0.05, "#3c3e41", 0, .95, "PU foam"), grease=(0.9, "#c9a869", 0, .08, "gear grease"), oil_film=(0.9, "#6b5526", 0, .03, "oil"),
    pcb_black=(1.9, "#0d1512", 0, .35, "FR-4, black mask"), pcb_green=(1.9, "#0c4a2a", 0, .3, "FR-4, green mask"), silkscreen=(1.4, "#eceae2", 0, .6, "white legend ink"), ic_black=(2.0, "#1a1a1c", 0, .45, "epoxy package"), ceramic_tan=(5.5, "#a98a62", 0, .5, "X7R ceramic"), ceramic_grey=(4.0, "#5e5a57", 0, .5, "chip resistor, inductor"), gold=(8.9, "#d6a94a", 1, .18, "gold flash"),
    plastic_yellow=(1.4, "#e0a80f", 0, .4, "PA, XT30 yellow"), plastic_black=(1.35, "#141416", 0, .5, "PA66 GF"), plastic_white=(1.35, "#e9e7e0", 0, .45, "PBT white"), plastic_shell=(1.15, "#dadbd9", 0, .5, "PA12 shell, painted"),
    wire_red=(3.2, "#a8160f", 0, .4, "silicone wire"), wire_black=(3.2, "#141416", 0, .45, "silicone wire"), wire_white=(2.9, "#dedcd4", 0, .35, "PTFE wire"), wire_yellow=(2.9, "#d8a514", 0, .4, "PTFE wire"), wire_blue=(2.9, "#1c4b8f", 0, .4, "PTFE wire"), braid_black=(1.4, "#1b1b1d", 0, .7, "PET braid"), heatshrink=(1.3, "#121213", 0, .3, "polyolefin"),
    label_plate=(2.7, "#c7c9ca", 1, .3, "anodised aluminium plate"), engraving=(1.2, "#d9dadb", 0, .6, "laser mark on anodise"), paint_green=(1.4, "#1f5a34", 0, .4, "paint"), paint_white=(1.4, "#dcdcd8", 0, .4, "powder coat"), cast_alu=(2.68, "#9a9c9d", 1, .6, "AlSi10Mg, cast, blasted"), carbon=(1.55, "#1d1e20", 0, .3, "carbon fibre tube, twill"),
    threadlock_blue=(1.1, "#1a4f9c", 0, .3, "thread locker, medium"), threadlock_green=(1.1, "#2b7a3c", 0, .3, "bearing retainer"), torque_stripe=(1.2, "#d8b21a", 0, .5, "witness paint"), foil_gauge=(6.0, "#b38a55", 1, .35, "constantan foil"), flex_kapton=(1.6, "#a55f17", 0, .25, "polyimide flex, copper tracks"), glass_fibre=(1.9, "#cfd2b8", 0, .5, "G10"), hot_blue=(7.8, "#4a5a86", 1, .3, "steel with temper colour"),
)
if __name__ == "__main__":
    print(f"ears r {R_EAR:.2f}, keeper r {R_KEEPER:.2f}, shank r {R_SHANK:.2f}"); [print(f"{k:16s}", " ".join(f"{deg(a) % 360:.1f}" for a in v) if isinstance(v, list) else f"{deg(v):.1f}") for k, v in A.items()]
    for k, v in ENV.items(): print(f"{k:14s} {v[0]} " + " ".join(f"{x:.2f}" for x in v[1:]))
