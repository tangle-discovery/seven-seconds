"""The list of everything in the machine: solid, places, material, how it is made, what locates it, what holds it, what reaches it."""
import math
from dataclasses import dataclass, field
from build123d import Compound, Location, Rot, Pos
import parts as P
from layout import Layout, SCREW, pi, cos, sin

MAT = {  # name: (density g/cm3, colour rgb, metal, rough, grade)
    "al7075": (2.81, (0.78, 0.79, 0.80), 1.0, 0.38, "EN AW-7075-T6"),
    "al6082": (2.70, (0.74, 0.75, 0.77), 1.0, 0.45, "EN AW-6082-T6"),
    "gearsteel": (7.83, (0.55, 0.56, 0.58), 1.0, 0.28, "18CrNiMo7-6, case hardened 60 HRC, ground"),
    "carburised": (7.83, (0.46, 0.47, 0.49), 1.0, 0.34, "18CrNiMo7-6, carburised"),
    "nitrided": (7.83, (0.36, 0.37, 0.39), 1.0, 0.42, "31CrMoV9, gas nitrided"),
    "rotorsteel": (7.85, (0.48, 0.49, 0.51), 1.0, 0.40, "C15 / 1.0401 low carbon steel, phosphated"),
    "bearingsteel": (7.80, (0.72, 0.73, 0.75), 1.0, 0.16, "100Cr6"),
    "lamination": (7.60, (0.42, 0.44, 0.48), 1.0, 0.50, "NO20-1350N, 0.2 mm, bonded"),
    "copper": (8.96, (0.80, 0.36, 0.12), 1.0, 0.32, "Cu-ETP, enamel grade 2, class 200"),
    "magnet": (7.55, (0.70, 0.71, 0.73), 1.0, 0.22, "NdFeB, NiCuNi or epoxy coated"),
    "springsteel": (7.85, (0.30, 0.31, 0.33), 1.0, 0.35, "C75S / 17-7PH"),
    "screw": (7.85, (0.13, 0.13, 0.14), 1.0, 0.42, "steel 12.9 / 10.9, black"),
    "peek": (1.32, (0.72, 0.62, 0.47), 0.0, 0.55, "PEEK 450G"),
    "lcp": (1.62, (0.90, 0.88, 0.80), 0.0, 0.60, "LCP / PPS GF30 end plates, Nomex 410 liners"),
    "ptfe": (2.10, (0.16, 0.17, 0.18), 0.0, 0.65, "PTFE with 15% graphite"),
    "fr4": (2.90, (0.03, 0.17, 0.10), 0.0, 0.45, "FR-4, 6 layers, 70 um"),
    "g10": (1.90, (0.72, 0.73, 0.60), 0.0, 0.50, "G10 disc with 35 um copper, hub EN AW-6082-T6"),
    "chip": (2.40, (0.05, 0.05, 0.06), 0.0, 0.50, "epoxy package"),
    "ceramic": (5.5, (0.62, 0.52, 0.40), 0.0, 0.50, "X7R ceramic"),
    "glass": (2.6, (0.30, 0.20, 0.10), 0.0, 0.15, "glass bead thermistor, TEWA TT2-10KC8-3"),
    "gold": (8.90, (0.90, 0.66, 0.25), 1.0, 0.25, "gold plated brass"),
    "pa66": (1.30, (0.09, 0.09, 0.10), 0.0, 0.55, "PA66"),
    "silicone": (1.30, (0.25, 0.45, 0.70), 0.0, 0.80, "silicone"),
    "wire_r": (3.6, (0.55, 0.06, 0.05), 0.0, 0.60, "18 AWG, PTFE"),
    "wire_k": (3.6, (0.05, 0.05, 0.05), 0.0, 0.60, "18 AWG, PTFE"),
    "flex": (2.0, (0.60, 0.36, 0.10), 0.0, 0.45, "polyimide flex with copper tracks"),
    "wire_s": (3.0, (0.85, 0.85, 0.82), 0.0, 0.60, "28 AWG, PTFE"),
    "eptfe": (0.9, (0.93, 0.93, 0.90), 0.0, 0.9, "ePTFE vent membrane"),
}


@dataclass
class Item:
    name: str; shape: object; mat: str; group: str
    locs: list = None                      # places for repeats, else None
    mass: float = None                     # grams each, when not volume times density
    mass_src: str = ""
    buy: str = ""                          # id in analysis/buyable.json
    make: str = ""; locate: str = ""; hold: str = ""; tool: str = ""; fit: str = ""
    lift: float = 0.0                      # how far it moves out along z when the machine is taken apart (mm), for the page
    count_mass: bool = True; tol: float = 0.05; ang: float = 0.35; names: list = None
    unit: str = ""                         # repeats with the same unit and number come out of the machine as one piece
    pieces: int = 0                        # how many real pieces the one drawn solid stands for (chips of one kind), for the counts in masses.json
    allow: tuple = ()                      # names it may touch into (thread engagement, press fit) without it being a fault

    def placed(s): return [s.shape] if s.locs is None else [s.shape.moved(l) for l in s.locs]
    def labels(s): return s.names or ([s.name] if s.locs is None else [f"{s.name}_{i + 1}" for i in range(len(s.locs))])


def build(L, only=None):
    I = []; add = lambda *a, **k: I.append(Item(*a, **k))
    m = L.m; d_, *look, _ = MAT["lamination"]; lam = m.get("lam", "NO20")
    MAT["lamination"] = ({"VACODUR49": 8.12}.get(lam, 7.60), *look, f"{'NO20-1350N' if lam == 'NO20' else lam}, {m.get('lam_t_mm', 0.2):g} mm, bonded"); d_, *look, _ = MAT["magnet"]; MAT["magnet"] = (d_, *look, f"NdFeB {m.get('magnet_grade', '')}, NiCuNi or epoxy coated")
    rt = L.g2.get("ring_treatment", "low pressure carburised, case 0.16 to 0.20 mm, gas quenched; flanks finished hard, roots never touched after the furnace"); d_, *look, _ = MAT["carburised"]
    MAT["carburised"] = (d_, *look, ", ".join([L.g2.get("ring_material", "18CrNiMo7-6")] + [x.strip() for x in rt.split(";")[0].split(",")[:2]]))                # one text, in design/knee.json
    # ---------------------------------------------------------------- motor module
    add("motor_housing", P.motor_housing(L), "al6082", "motor", make="turned from bar in one chucking for stator bore and both bearing seats, then 4-axis milled", locate="datum of the motor", hold=f"{L.me['joint_screws']['count']} x M2x3 radial into the gear housing spigot", tool="T6 from outside", fit="stator bore H7; bearing seats 15 H6 coaxial within 0.01", lift=0)
    co, lo = P.coil(L)
    add("stator_core", P.stator_core(L), "lamination", "motor", locs=lo, unit="tooth", make="one tooth and its piece of yoke, stamped or laser cut 0.2 mm sheet, bonded stack, faces 0 to -0.01", locate=f"closed to a ring on a mandrel of {2 * L.rsi:.2f}, rear ledge of the housing", hold="housing shrunk over the ring, plus Loctite 648", tool="mandrel; housing at 120 C, dropped over", fit="outside s6 in H7, bore gauged to 0.05 total", lift=45)
    add("stator_insulation", P.stator_insulation(L), "lcp", "motor", locs=lo, unit="tooth", make="two moulded end plates and folded film for each tooth", locate="clipped on its tooth", hold="under the coil", lift=45)
    cu, src = copper_mass(L)
    add("coil", co, "copper", "motor", locs=lo, unit="tooth", mass=cu / L.Q, mass_src=src, make="wound on its loose tooth outside the machine, wires laid in rows, potted with the closed ring; neighbours of one phase in one go", locate="tooth", hold="varnish", lift=45, tol=0.06, ang=0.5)
    for n, j in zip(("jumper_u", "jumper_v", "jumper_w", "star_ring"), P.jumpers(L)): add(n, j, "copper", "motor", hold="tied to the end turns, potted", lift=45, tol=0.1, ang=0.5)
    ld = P.phase_leads(L)
    add("phase_lead", Compound(children=ld), "copper", "motor", names=["phase_leads"], make="winding's own ends in polyimide sleeve", hold="soldered through the board", tool="iron from the rear", lift=45, tol=0.1, ang=0.5)
    a, b = P.rotor_bearings(L)
    rb = L.me["rotor_bearing"]["id"]
    add("rotor_bearing_rear", a, "bearingsteel", "rotor", buy=rb, locate="housing seat, shoulder in front", hold="circlip on the shaft", tool="push in from the rear", fit="shaft j5, housing H6", lift=-14, tol=0.08, ang=0.6)
    add("rotor_bearing_front", b, "bearingsteel", "rotor", buy=rb, locate="sun shaft shoulder", hold="wave spring to the housing shoulder", tool="goes in with the rotor", fit="shaft k5, housing H6", lift=14, tol=0.08, ang=0.6)
    add("preload_spring", P.wave_spring(L), "springsteel", "rotor", make="bought wave spring, Smalley CM15-L1", locate="bearing bore", hold="between shoulder and front outer ring, about 25 N", lift=8)
    add("circlip_washer", P.circlip_washer(L), "springsteel", "rotor", make="stamped shim washer 10 x 11 x 0.3", locate="shaft", hold="between the inner race and the circlip", tool="slid on from the rear before the circlip", lift=-18)
    add("shaft_circlip", P.circlip(L), "springsteel", "rotor", buy="DIN471-10", locate="shaft groove", hold="itself", tool="circlip pliers from the rear, board off", lift=-20)
    add("rotor_cup", P.rotor_cup(L), "rotorsteel", "rotor", make="turned in one piece: magnet seat and bearing journal in one chucking, 8 holes drilled", locate="its journal in the two bearings", hold="shoulder and circlip", fit="journal 10 k5", lift=26)
    mg, ml = P.magnet(L)
    add("magnet", mg, "magnet", "rotor", locs=ml, make="arc segment, ground, coated", locate="jig, rotor cup face", hold="Loctite AA 326", lift=26, tol=0.1, ang=0.3)
    add("sun1", P.sun1(L), "gearsteel", "rotor", make="turned, hobbed through, case hardened, flanks ground through", locate="tail in the journal bore, tooth ends on the hub", hold="Loctite 648 on the 8 mm tail", fit="8 H7/h6, glue gap 0 to 24 um", lift=34, tol=0.03, ang=0.6)
    add("encoder_magnet_motor", P.enc_magnet_motor(L), "magnet", "rotor", make="diametral NdFeB ring", locate="shaft end", hold="Loctite 638", lift=-24)
    # ---------------------------------------------------------------- rear
    add("tube_guide", P.tube_guide(L), "peek", "rear", make="turned or moulded", locate="flange on the bulkhead", hold="Loctite 401 at three pads", tool="by hand from the rear", lift=-28)
    et = P.encoder_target(L); gt = sum(s.volume * d for s, d in zip(et, (MAT["al6082"][0], MAT["g10"][0], 8.96))) * 1e-3
    add("encoder_target", Compound(children=list(et)), "g10", "rear", mass=gt, mass_src="aluminium hub, G10 disc 27 mm, half-moon of 0.035 mm copper: volume x density of each", make="printed circuit disc with one copper half-moon, glued on a turned aluminium hub", locate="wire tube end", hold="Loctite 222 (comes off by hand)", tool="slid on from the rear, cover off", lift=-46)
    ws = P.winding_sensors(L)
    for i, w in enumerate(ws): add(f"winding_sensor_{i + 1}", w, "glass", "motor", mass=0.04, mass_src="NTC250 in analysis/buyable.json", hold="laid in the valley between the two end turns of its phase, under the resin", lift=45)
    bo_ = P.board(L); cu_t = 6 * 0.070 * 0.55
    add("board", bo_, "fr4", "rear", mass=bo_.volume / L.me["board_t_mm"] * (1.85e-3 * (L.me["board_t_mm"] - cu_t) + 8.96e-3 * cu_t), mass_src="6 layers of 70 um copper covering 55 % (assumed), the rest glass and resin at 1.85 g/cm3", make="6 layer board", locate="four housing bosses", hold="4 x M2x3", tool="1.5 mm hex from the rear, cover off", lift=-36)
    pm = dict(mosfet=("chip", .12), shunt=("chip", .04), capacitor=("ceramic", .10), brake_switch=("chip", .041), gate_driver=("chip", .17), microcontroller=("chip", .095), can_transceiver=("chip", .08), encoder_chip_motor=("chip", .03), encoder_chip_output=("chip", .03), torque_chip=("chip", .08), inductor=("chip", .25), small_parts=("ceramic", .02))
    for n, sh in P.board_parts(L).items():
        mt, g = pm[n]
        add(n, Compound(children=sh) if len(sh) > 1 else sh[0], mt, "rear", names=[f"board_{n}"], mass=g * len(sh), pieces=len(sh), mass_src="package mass, analysis/buyable.json", hold="soldered", lift=-36)
    add("gap_pad", P.gap_pad(L)[0], "silicone", "rear", make="cut sheet 0.5 mm, 6 W/mK", locate="under the power half of the board", hold="squeezed by the board screws", lift=-30)
    bd, pn = P.bus_plug(L)
    add("bus_plug", bd[0], "pa66", "rear", locs=[Rot(0, 0, math.degrees(a - L.plug_angles[0])) for a in L.plug_angles], buy=L.me["bus_plug"]["id"], locate="board pads", hold="soldered pins", tool="plug goes in through the rim window", lift=-36)
    add("bus_plug_pins", pn[0], "gold", "rear", locs=[Rot(0, 0, math.degrees(a - L.plug_angles[0])) for a in L.plug_angles], mass=0.0, mass_src="inside bus_plug", lift=-36)
    add("plug_gasket", P.plug_gasket(L)[0], "silicone", "rear", locs=[Rot(0, 0, math.degrees(a - L.plug_angles[0])) for a in L.plug_angles], make="cut from closed-cell silicone sheet", locate="round the plug", hold="squeezed by the cover", lift=-44)
    add("rear_cover", P.rear_cover(L), "al6082", "rear", make="turned, or stamped at volume", locate="spigot in the housing bore", hold=f"{L.me['cover_screws']['count']} x M2x3 radial, sealant Loctite 5970", tool="T6 from outside", fit="H8/f7", lift=-64)
    add("vent", P.vent(L), "eptfe", "rear", make="adhesive membrane", locate="over the vent hole", hold="own adhesive", lift=-60)
    sc = P.csk_screw("M2", 3); s2 = P.cap_screw("M2", 3)
    add("board_screw", s2, "screw", "rear", locs=[Pos(*P.pol(L.r_board_screw, a), L.z_pcb0) * Rot(180, 0, 0) for a in P.board_bosses(L)], hold="thread in 6082, Loctite 243", tool="1.5 mm hex", lift=-52)
    add("cover_screw", sc, "screw", "rear", locs=P.cover_joint(L), tool="T6", hold="thread in the cover rim", lift=-64)
    add("joint_screw", sc, "screw", "housing", locs=P.front_joint(L), tool="T6", hold="thread in the 7075 spigot", lift=0)
    # ---------------------------------------------------------------- gear module
    add("gear_housing", P.gear_housing(L), "al7075", "housing", make="turned both ends in one chucking for ring seat and bearing seat, milled, hard anodised outside, seats masked", locate="spigot in the stator bore", hold=f"{L.me['joint_screws']['count']} x M2x3 radial", fit=f"{2 * L.rso:g} H7/g6; ring seat F7; bearing seat {L.me['output_bearing']['D_mm']:g} N6", lift=96)
    add("ring2", P.ring2(L), "nitrided" if "nitrid" in rt else "carburised", "gears2", make="turned, windows milled, " + rt, locate="housing bore and front shoulder", hold="six lugs carry the torque, play filled with Loctite 648; the disc screws keep it in", tool="slides in by hand from the rear", fit=f"{2 * L.r_ring2:.1f} F7/h6 greased, 30 to 79 um: a ring gripped by a cold housing would send torque past the gauges; lugs 5 H7/g6", lift=70, tol=0.03, ang=0.6)
    tg, tl = P.torque_gauges(L)
    add("torque_gauge", tg, "flex", "gears2", locs=tl, mass=0.04, mass_src="SGT-1D in analysis/buyable.json", make="foil half bridge, 45 degrees", locate="webs of the ring-2 sleeve", hold="strain gauge adhesive, silicone cover", lift=70)
    add("gauge_leads", P.gauge_leads(L), "flex", "gears2", make="two-layer flex 0.2 thick, 3 wide", hold="laid past one lug, in the spigot notch and in the flat groove of the housing bore, soldered to the board", lift=60)
    add("ring1", P.ring1(L), "nitrided", "gears1", make="turned, skived, gas nitrided", locate="cup bore and its front shoulder", hold="Loctite 648 over the whole outside (needs 2 MPa in a fall)", tool="pushed in from the rear", fit="H7/h6 for the glue line", lift=58, tol=0.03, ang=0.6)
    add("ring1_cup", P.ring1_cup(L), "al7075", "gears1", make="turned from bar, milled lugs", locate="spigot bore, face of ring 2", hold="six lugs for torque, 6 x M2x3 countersunk into the housing", tool="T6 from the rear", fit="H7/h6", lift=58)
    add("ring1_screw", P.csk_screw("M2", 3), "screw", "gears1", locs=[Pos(*P.pol(L.r_lug, a), L.z_rim0) * Rot(180, 0, 0) for a in P.disc_angles(L)], hold="thread in the 7075 housing, Loctite 243", tool="T6 from the rear", lift=52)
    add("grease_shield", P.grease_shield(L), "peek", "gears1", make="turned or moulded", locate="counterbore in ring 1", hold="snap and Loctite 401", lift=50)
    for n in (1, 2):
        s, l = P.planet(L, n); g = f"gears{n}"
        z = (62, 84)[n - 1]
        add(f"planet{n}", s, "gearsteel", g, locs=l, make="hobbed, case hardened, ground, bore ground as needle race", locate="needles on the pin", hold="thrust washers", lift=z, tol=0.03, ang=0.6)
        s, l = P.needles(L, n); add(f"needles{n}", s, "bearingsteel", g, locs=l, make="loose needles, full set", locate="pin and planet bore", hold="washers", lift=z, tol=0.12, ang=0.7)
        s, l = P.planet_washers(L, n); add(f"washer{n}", s, "bearingsteel", g, locs=l, make="hardened washer", locate="pin", hold="between carrier and planet", lift=z)
        s, l = P.pin(L, n); add(f"pin{n}", s, "bearingsteel", g, locs=l, make="hollow ground pin", locate="carrier bores", hold=("press fit both ends", "press fit and Loctite 638 in a blind bore, staked")[n - 1], fit=("H7/r6", "H7/s6")[n - 1], lift=z)
    add("carrier1_front", P.carrier1_front(L), "gearsteel", "gears1", make="turned, milled, case hardened, bore wire cut to the sun's tooth form", locate="floats: three planets behind, second planets in front", hold="thrust washers", lift=68, tol=0.03, ang=0.6)
    add("sun2", P.sun2(L), "gearsteel", "gears1", make="hobbed through, case hardened, flanks ground through", locate="its own teeth in the plate bore", hold="Loctite 648 and three laser tacks behind", fit="flank fit 0 to 0.02", lift=72, tol=0.03, ang=0.6)
    add("carrier1_rear", P.carrier1_rear(L), "gearsteel", "gears1", make="turned and milled", locate="tenons of the three posts", hold="three laser welds on the tenons (tenons masked from carburising)", lift=56)
    add("thrust_ring", P.thrust_ring(L), "peek", "gears1", make="cut from sheet", locate="sun neck", hold="trapped between the carriers", lift=74)
    add("carrier2", P.carrier2(L), "al7075", "gears2", make="5-axis milled from bar, hard anodised", locate="crossed roller inner ring", hold="clamped by the output flange", fit=f"{2 * L.obd:g} f6", lift=88)
    i, o, r = P.output_bearing(L); ob = L.me["output_bearing"]["id"]
    vi, vo, vr = i.volume, o.volume, sum(q.volume for q in r.solids()); mb = buy_mass(ob, 32.0); tot = vi + vo + vr
    add("output_bearing_inner", i, "bearingsteel", "output", mass=mb * vi / tot, mass_src=f"{ob}, share of catalogue mass", locate="carrier hub", hold="output flange", lift=104)
    add("output_bearing_outer", o, "bearingsteel", "output", mass=mb * vo / tot, mass_src=f"{ob}, share of catalogue mass", locate="housing bore and shoulder", hold="keeper ring", fit=f"{2 * L.obD:g} N6, housing at 70 C", lift=104)
    add("output_bearing_rollers", r, "bearingsteel", "output", mass=mb * vr / tot, mass_src=f"{ob}, share of catalogue mass", lift=104, tol=0.1, ang=0.6)
    add("bearing_keeper", P.bearing_keeper(L), "al7075", "output", make="turned, drilled", locate="bearing outer ring face", hold=f"{L.me['keeper_screws']['count']} x M2x6", tool="T6 from the front", lift=116)
    add("output_seal", P.output_seal(L), "ptfe", "output", make="cut from sheet, lip formed", locate="keeper recess", hold="clamped under the keeper", lift=112)
    add("flange_shim", P.flange_shim(L), "springsteel", "output", make="etched or cut foil, thickness picked after measuring the gap", locate="round the screws", hold="under the flange", lift=120)
    add("output_flange", P.output_flange(L), "al7075", "output", make="turned, drilled, hard anodised 40 um, rim polished to Ra 0.2 for the lip", locate="spigot in the carrier hub", hold=f"{len(L.flange_screw_angles)} x M2.5x6 countersunk, then the shank screws", tool="T8 from the front", fit="H7/g6", lift=128)
    add("keeper_screw", P.csk_screw("M2", 6), "screw", "output", locs=[Pos(*P.pol(P.keeper_r(L), a), L.z_ob1 + L.c["keeper_t"]) for a in P.keeper_angles(L)], hold="thread in 7075, Loctite 243", tool="T6", lift=122)
    add("flange_screw", P.csk_screw("M2.5", 6), "screw", "output", locs=[Pos(*P.pol(P.shank_r(L), a), L.z_front) for a in L.flange_screw_angles], hold="thread in 7075, Loctite 243", tool="1.5 mm hex", lift=136)
    dd = L.me["shank_dowels"]["d_mm"]
    add("shank_dowel", P.cyl(dd / 2 - 0.0, 0, L.dowel_in + L.c["flange_t"] + 3.0), "bearingsteel", "output", locs=[Pos(*P.pol(P.shank_r(L), a), L.z_ob1 - L.dowel_in) for a in L.dowel_angles], make="ISO 8734 m6", locate="reamed holes", hold="press fit in the carrier hub", lift=136)
    # ---------------------------------------------------------------- wires
    add("wire_tube", P.wire_tube(L), "al6082", "wires", make="drawn tube 6 x 0.5, hard anodised, PTFE lined", locate="output flange bore, tube guide", hold="collar in the flange, Loctite 222", tool="from the front, pushed out from the rear", lift=150)
    wr = P.ankle_wires(L)
    for (w, rw), n, mt in zip(wr, ("wire_power_plus", "wire_power_minus", "wire_can_high", "wire_can_low"), ("wire_r", "wire_k", "wire_s", "wire_s")): add(n, w, mt, "wires", hold="soldered to the board, tied at a saddle", lift=150, tol=0.1, ang=0.6)
    add("grommet", P.grommet(L), "silicone", "wires", make="moulded, split", locate="front end of the tube", hold="squeezed in, silicone glue", lift=158)
    d3 = L.me["thigh_dowels"]["d_mm"]
    add("thigh_dowel", P.cyl(d3 / 2, 0, 8.0), "bearingsteel", "housing", locs=[Pos(*P.pol(P.thigh_r(L), a), L.z_th1 - 4.4) for a in P.thigh_dowel_angles(L)], make=f"ISO 8734 {d3:g} x 8 m6", locate="reamed holes in the thigh flange", hold="press fit; they carry the torque, the screws clamp", lift=110)
    I = [i for i in I if only is None or i.name in only]
    return I


def copper_mass(L):
    m = L.m; a = math.pi / 4 * m["strand_mm"] ** 2; n = m["turns"] * m["strands"]
    w = (L.cy1 + L.cy2) / 2 - L.cy0
    mlt = 2 * (L.H + 2 * L.c["coil_base"]) + 2 * (2 * L.cy0) + math.pi * w         # mean turn: two sides, two ends, corners
    slot = L.Q * n * a * mlt * 8.96e-3
    return slot, f"{m['turns']} turns x {m['strands']} strands x {m['strand_mm']} mm, mean turn {mlt:.1f} mm; fill of the drawn coil {n * a / ((L.cy1 + L.cy2 - 2 * L.cy0) / 2 * (L.cx2 - L.cx1)):.2f}"


def buy_mass(pid, default=None):
    import json, pathlib
    p = pathlib.Path(__file__).resolve().parent.parent / "analysis/buyable.json"
    if p.exists():
        for it in json.loads(p.read_text())["items"]:
            if it["id"] == pid and it.get("mass") and it["mass"].get("value") is not None: return float(it["mass"]["value"])
    if default is None: raise KeyError(f"{pid} has no mass in analysis/buyable.json")
    return default


SUBSYSTEMS = {"rotor": lambda i: i.group == "rotor", "stator": lambda i: i.group == "motor" and i.name != "motor_housing", "stage1": lambda i: i.group == "gears1", "stage2": lambda i: i.group == "gears2", "output": lambda i: i.group == "output",
              "housings": lambda i: i.name in ("motor_housing", "gear_housing", "rear_cover", "joint_screw", "cover_screw", "thigh_dowel"), "board": lambda i: i.group == "rear" and i.name not in ("rear_cover", "cover_screw"), "wires": lambda i: i.group == "wires"}


def subsystem(name, L=None):
    """{node name: solid in its place, mm} for rotor, stator, stage1, stage2, output, housings, board or wires, as drawn from design/knee.json."""
    from layout import Layout
    return {lab: s for i in build(L or Layout()) if SUBSYSTEMS[name](i) for lab, s in zip(i.labels(), i.placed())}
