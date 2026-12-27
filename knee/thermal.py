"""Heat in the knee: a sixteen-node transient network built from the design's own sizes, and a two-node reduction of it fast enough for
twelve thousand motors at sixty frames a second.

  network(design)                      -> dict    nodes, conductances W/K, heat capacities J/K, every input with its kind
  run(design, cycle, ambient_C, hours) -> temps   transient, any cycle made of (seconds, joint torque, joint speed) samples
  hold_time(design, torque_Nm, start)  -> s       until the hottest copper reaches the limit
  continuous_torque(design, ambient_C) -> N·m     steady, all limits kept
  fast(cols, ...)                      -> arrays  the same network reduced per design (closed form afterwards), numpy over all rows

Everything is written for arrays of designs; one design is a row of one. SI inside, except names ending in _mm and _g.
Nodes: hot (inner half of the slot copper, at the hot-spot temperature), slot (outer half), ends (end turns), teeth, yoke, rotor
(magnets and ring), gears (second stage), housing, board, thigh (root of the thigh link), stage1 (first gear stage), switch (the bridge
switches of the hottest phase with the board under them). Ambient air is the boundary.
The copper and its teeth exist twice: hot, slot, ends, teeth are the hottest phase, hotB .. teethB the other two. While the knee moves all three
phases share the heat (EVEN). Holding perfectly still, the current is frozen and one phase can carry two thirds of it, twice its fair part (STILL).
Laboratories often heat two phases with direct current and leave the third cold (TWO_PHASE_DC).
Not modelled: heat into the shank through the output bearing, and sun on the robot. The first makes us pessimistic, the second not.
"""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
NODES = ["hot", "slot", "ends", "teeth", "yoke", "rotor", "gears", "housing", "board", "thigh", "stage1", "switch", "hotB", "slotB", "endsB", "teethB"]; N = len(NODES); IX = {n: i for i, n in enumerate(NODES)}
EVEN, STILL, TWO_PHASE_DC = (1 / 3, 1 / 3), (1 / 3, 2 / 3), (2 / 3, 1.)      # (part of the coils in the hot group, part of the copper loss made there)
CU = [0, 1, 2, 12, 13, 14]
ALPHA_CU, ALPHA_BR = 0.00393, -0.0011      # published: copper resistivity per K at 20 C; NdFeB SH-class remanence per K

# name: (value, unit, kind, source or reason)
INPUTS = {
 "k_slot_fill":    (1.9, "W/m/K", "published", "resin between the wires and beside the liner: CoolTherm EP-2000, sheet DS4323 (analysis/assembly/resin.json, maker); plain epoxy 0.2 to 0.35"),
 "resin_kg_m3":    (2730.0, "kg/m3", "published", "same sheet; 0 = the resin's heat is not counted"),
 "resin_J_kgK":    (970.0, "J/kg/K", "computed", "from the filler share, taken to be alumina (maker, analysis/assembly/resin.json); 850 to 1050; not in the sheet"),
 "resin_filled":   (0.80, "-", "assumed", "share of the room between the wires that the resin fills. 0.80 puts the winding inside what others measured on packed enamelled wire (1.56 to 2.04 W/m/K, doi 10.1049/joe.2018.8198), 0.95 a little above; the mass counts 0.95, so both sides are on the careful side; settled by weighing one stator before and after. Holes conduct nothing"),
 "k_enamel":       (0.26, "W/m/K", "published", "polyamide-imide, Torlon 4203L in Solvay's design guide (ASTM C177), taken for the wire's enamel of the same family"),
 "enamel_share":   (0.197, "-", "published", "area of the enamel over the area of the bare copper: 24 AWG heavy build, 0.511 mm bare and 0.559 mm outside (remingtonindustries.com magnet wire page, found by the maker); 0 = no enamel in the model"),
 "k_liner":        (0.139, "W/m/K", "published", "Nomex 410 at 0.18 mm, data sheet (arclin.com, Nomex 410 technical data sheet)"),
 "liner_air_mm":   (0.05, "mm", "assumed", "residual gap beside the liner filled with the same resin; no measurement of ours"),
 "k_iron":         (25.0, "W/m/K", "published", "thin 3 % Si steel in the sheet plane, 20 to 30 in makers' sheets"),
 "stack_factor":   (0.95, "-", "published", "0.2 mm sheet, typical makers' value"),
 "k_al":           (167.0, "W/m/K", "published", "EN AW-6061-T6 handbook value; 7075-T6 is 130"),
 "fit_gap_mm":     (0.030, "mm", "assumed", "bond line between lamination edge and housing; industrial motors show air gaps of 0.01 to 0.08 mm, 0.03 suggested to start with (Boglietti et al. 2009, IEEE Trans. Ind. Electron. 56(3), descargas.indielec.com/web/Thermal_Analysis_Approaches.pdf)"),
 "k_fit":          (0.15, "W/m/K", "assumed", "retaining compound in that gap; air is 0.026"),
 "end_fill_k":     (0.0, "W/m/K", "assumed", "0 = end turns stand in air; a number = potted to the housing wall with this conductivity"),
 "end_gap_mm":     (1.5, "mm", "assumed", "distance end turn to housing wall, filled when end_fill_k > 0"),
 "gear_to_housing":(0.6, "W/K", "assumed", "second stage: planets and carrier to its ring in the housing, 16 cm2 over 0.5 mm of grease at 0.15 W/m/K, tooth contact and the output bearing; range 0.3 to 1.5"),
 "stage1_to_housing":(0.40, "W/K", "assumed", "first stage, from the drawing: ring bond 2.3, 1.2 mm 7075 disc 1.8, disc rim to gear housing 2.8, inside (grease, teeth) 0.9 W/K, in series; range 0.2 to 0.8"),
 "stage1_to_stage2":(0.3, "W/K", "assumed", "first carrier and second sun are one part; needles and grease; range 0.1 to 0.6"),
 "stage1_share":  (0.5, "-", "assumed", "part of the gear loss made in the first stage: both stages pass the same power and knee.gear gives them near equal loss; 0 = single stage"),
 "bearing_R":      (10.0, "K/W", "assumed", "one small rotor ball bearing, outer to inner ring"),
 "joint_h":        (3000.0, "W/m2/K", "published", "bolted dry aluminium joint, handbook range 2000 to 12000"),
 "barrel_wall_mm": (2.0, "mm", "assumed", "wall that carries the heat from the stator along to the thigh; drawn 1.4 round the stator and 1.45 to 1.7 round the gears, results.json as_drawn says what that does"),
 "flange_mm2":     (1200.0, "mm2", "assumed", "real contact ring between housing and thigh link"),
 "thigh_perim_m":  (0.20, "m", "assumed", "thigh link as a 60 x 40 mm aluminium box tube with a 2 mm wall, bare to the air"),
 "thigh_wall_mm":  (2.0, "mm", "assumed", "same"),
 "emissivity":     (0.85, "-", "published", "hard-anodised aluminium, handbook 0.8 to 0.9"),
 "v_air_m_s":      (1.0, "m/s", "computed", "air over the knee while walking; standing uses 0"),
 "case_W_per_K":  (0.0, "W/K", "chosen", "0 = the housing and thigh films below; a number = conductance of the whole case to air, for like-for-like runs with a stated mounting"),
 "leg_W_per_K":   (0.0, "W/K", "chosen", "0 = our thigh link; a number = conductance from housing to a leg held at air temperature, as others state it (the rival design 0.32)"),
 "board_to_housing":(0.6, "W/K", "assumed", "four screw bosses and 3 mm of air; the drawn pad touches only the switch tops"),
 "switch_to_housing":(1.33, "W/K", "computed", "all twelve, copper side through vias and the 0.5 mm pad into the motor bulkhead (maker, analysis/assembly/switches.py); 0.89 with everything against us"),
 "switch_to_board":(0.5, "W/K", "assumed", "sideways through the copper planes to the rest of the board"),
 "switch_J_per_K":(4.7, "J/K", "computed", "twelve switches with their board (maker, analysis/assembly/switches.py); 3.1 with everything against us. The six-switch board had 3.1 J/K: six TDSON-8 (0.12 g each) with 9 cm2 of 1.2 mm board and four 70 um copper planes"),
 "switch_mOhm":   (0.82, "mOhm", "published", "per position, two Infineon ISC016N08NM8 in parallel, 1.64 mOhm most each at 10 V and 25 C (data sheet, read by the maker)"),
 "switch_hot":    (1.49, "-", "published", "resistance at 100 C over the cold value, diagram 9 of the same data sheet"),
 "switching_mOhm":(1.11, "mOhm", "computed", "edges, dead time, shunt and board copper at 90 A in one leg (maker, analysis/assembly/switches.py), written as a resistance; it does not fall when the switch resistance does. At smaller currents this understates it, but there the bridge heat is small"),
 "board_W":        (1.7, "W", "computed", "0.96 W gate charge of twelve switches at 20 kHz from 48 V, 0.41 W driver chip (both data sheet typical, maker), about 0.3 W processor and two encoders; 2.2 W with the sheets' most"),
 "R_phase_fet_frac":(-1., "-", "computed", "bridge loss over copper loss at 20 C = (switch_mOhm x switch_hot + switching_mOhm) over the phase resistance (geometry and turns); -1 = work it out, 0.06 when the turns are not known"),
 "copper_limit_C": (140.0, "C", "chosen", "design/spec.json"),
 "magnet_limit_C": (100.0, "C", "assumed", "SH-grade magnets kept clear of demagnetisation at peak current; the em model sets the true limit"),
 "gear_limit_C":   (100.0, "C", "assumed", "grease life"),
 "board_limit_C":  (100.0, "C", "assumed", "board away from the bridge"),
 "switch_limit_C": (117.0, "C", "assumed", "125 C for board material and solder, less 8: two switches in parallel do not share the edges evenly and the hotter one rises 9 % more than this node (maker)"),
}
COAT = dict(k_slot_fill=.35, resin_kg_m3=0., resin_filled=1., enamel_share=0.)      # a coat of varnish, its heat not counted: what every motor we did not design keeps (bare_motor, check_outside, the G1-like knee), so the comparison with their makers' numbers does not move when our own resin does
PLAIN_EPOXY = dict(k_slot_fill=.35, resin_kg_m3=1150., resin_J_kgK=1200.)              # an unfilled epoxy that gets between the wires for certain, if the filled one does not
SIX_SWITCHES = dict(switch_mOhm=3.0, switch_hot=1.6, switching_mOhm=1.45, switch_J_per_K=3.1, switch_to_housing=.25)      # the first drawing: six BSC030N08NS5 (3.0 mOhm published), plastic tops against a pad
FALLBACK = dict(kM20=0.30, eta=0.94, drag_Nm=0.2, ratio=25.0, J_rotor_kgm2=3.0e-5, sat_T=9.0, sat_n=2.0, fe_h=0.004, fe_e=2.0e-5)   # used only when em and gear give nothing; the result says so
RHO = dict(cu=8960., fe=7650., mag=7500., al=2700.); CP = dict(cu=385., fe=460., mag=440., al=896., steel=460.)

# ---------------------------------------------------------------- published correlations
def air(T_C):
    """Air at 1 bar near T: conductivity, kinematic viscosity, Prandtl (fits to handbook tables, 0 to 150 C)."""
    T = np.asarray(T_C) + 273.15; return .0241 * (T / 273.15) ** .81, 1.327e-5 * (T / 273.15) ** 1.81, .71
def h_outside(D, Ts, Ta, v, eps):
    """Outer surface W/m2/K: Churchill & Chu (1975) natural and Churchill & Bernstein (1977) forced flow over a cylinder, joined by cubes, plus radiation."""
    k, nu, Pr = air((Ts + Ta) / 2); dT = np.maximum(np.abs(Ts - Ta), 1.); Ra = 9.81 * dT * D**3 * Pr / ((Ts + Ta) / 2 + 273.15) / nu**2
    Nn = (.6 + .387 * Ra ** (1 / 6) / (1 + (.559 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2; Re = np.maximum(v * D / nu, 1e-9)
    Nf = .3 + .62 * Re**.5 * Pr ** (1 / 3) / (1 + (.4 / Pr) ** (2 / 3)) ** .25 * (1 + (Re / 282000) ** .625) ** .8
    a, b = Ts + 273.15, Ta + 273.15; return (Nn**3 + np.where(v > 0, Nf, 0) ** 3) ** (1 / 3) * k / D + eps * 5.67e-8 * (a**2 + b**2) * (a + b)
def h_plate(L, Ts, Ta, eps):
    """Upright plate in still air: Churchill & Chu (1975), plus radiation."""
    k, nu, Pr = air((Ts + Ta) / 2); Ra = 9.81 * np.maximum(np.abs(Ts - Ta), 1.) * L**3 * Pr / ((Ts + Ta) / 2 + 273.15) / nu**2; a, b = Ts + 273.15, Ta + 273.15
    return (.825 + .387 * Ra ** (1 / 6) / (1 + (.492 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2 * k / L + eps * 5.67e-8 * (a**2 + b**2) * (a + b)
def h_end_space(v): return 15 * (1 + (.4 * np.maximum(v, 0)) ** .9)    # published: Schubert's relation as printed, eq. 7 of Boglietti, Cavagnino, Staton, "End Space Heat Transfer Coefficient Determination" (IAS 2008, descargas.indielec.com/web/IAS_2008_End_Space_HTC_for_IM.pdf), v = rotor surface speed
def k_bundle(f, ki, kc=390.): return ki * ((1 + f) * kc + (1 - f) * ki) / ((1 - f) * kc + (1 + f) * ki)     # published: Hashin & Shtrikman (1962), wires across
def lower_field_code():
    """Torque of the second field code over ours at the peak, magnets brought to our shape (+1.4 %): the rule of knee/compose_all.py on the same file. 0.967 when that file is not there."""
    f = ROOT / "analysis/second/final2d_check.json"
    if not f.exists(): return .967
    r = json.loads(f.read_text())["rows"][-1]; return min(1., 1.014 * r["second_2d_Nm"] / r["ours_2d_Nm"])
def winding_k(c):
    """Conductivity across the winding and of the resin with its holes. The one rule three times: holes in resin, copper in enamel, coated wires in resin."""
    f, e = np.asarray(c["fill"], float), c["enamel_share"]; kr = c["k_slot_fill"] * c["resin_filled"] / (2 - c["resin_filled"]); wire = np.where(e > 0, k_bundle(1 / (1 + e), c["k_enamel"]), 390.); return k_bundle(np.minimum(f * (1 + e), .9), kr, wire), kr
def resin_heat(c, g):
    """J/K of enamel and resin between the wires, slots and end turns. Liner on three sides of each coil side.
    Our machine: 4.2 cm3 of room in the slots and 2.0 in the end turns; the maker counts 4.26 and 2.05, the slice 4.1 and 2.0. Resin in the slot mouths and on the outside of the end turns is left out."""
    mm = 1e-3; cu = c["fill"] * g["A_side"]; en = c["enamel_share"] * cu; room = np.maximum(g["A_side"] - (2 * g["a"] + g["hs"]) * (c["slot_liner_mm"] + c["liner_air_mm"]) * mm - cu - en, 0.); return 2 * g["Q"] * (g["L"] + g["le"]) * (en * 1400. * 1100. + room * c["resin_filled"] * c["resin_kg_m3"] * c["resin_J_kgK"])      # enamel 1,400 kg/m3 and 1,100 J/kg/K, assumed
def slot_block(a, h):
    """Rectangle a by h, heated evenly, held cold on one a-side and one h-side: (mean, peak) rise times k / (q a^2). Fourier series (Saint-Venant)."""
    n = np.arange(1, 12, 2.); x = np.multiply.outer(np.pi * h / (2 * a), n); x = np.minimum(x, 300)
    return (1 - 192 / np.pi**5 * (a / h) * (np.tanh(x) / n**5).sum(-1)) / 3, .5 * (1 - 32 / np.pi**3 * ((-1.) ** ((n - 1) / 2) / np.cosh(x) / n**3).sum(-1))

# ---------------------------------------------------------------- designs to columns
MOTOR_KEYS = ("slots", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "tooth_w_mm", "yoke_t_mm", "tip_h_mm", "stack_mm", "fill", "slot_liner_mm")
def columns(designs):
    """List of design dicts {motor, gear, em, thermal, mass_g...} to the dict of arrays `fast` wants."""
    c = {k: np.array([float(d["motor"][k]) for d in designs]) for k in MOTOR_KEYS}; c["inner"] = np.array([d["motor"].get("type", "in") == "in" for d in designs])
    get = lambda d, k, f: (d.get("em") or {}).get(k, (d.get("gear") or {}).get(k, f)); c["ratio"] = np.array([float((d.get("gear") or {}).get("ratio", FALLBACK["ratio"])) for d in designs])
    for k in ("kM20", "sat_T", "sat_n", "fe_h", "fe_e", "eta", "J_rotor_kgm2", "drag_Nm"): c[k] = np.array([float(get(d, k, FALLBACK[k])) for d in designs])
    for k, f in (("gear_g", 330.), ("housing_g", 200.), ("board_g", 34.), ("od_mm", 80.), ("length_mm", 68.)): c[k] = np.array([float(d.get(k, f)) for d in designs])
    for k in INPUTS: c[k] = np.array([float((d.get("thermal") or {}).get(k, INPUTS[k][0])) for d in designs])
    for k, f in (("turns", np.nan), ("parallel", 1.), ("poles", 28.)): c[k] = np.array([float(d["motor"].get(k) or f) for d in designs])
    one = np.array([(d.get("gear") or {}).get("kind") == "planetary1" for d in designs]); c["stage1_share"] = np.where(one, 0., c["stage1_share"]); return bridge(c)

def bridge(c):
    """Bridge loss as a part of the copper loss: fewer turns mean more amperes through the same switches."""
    f = np.asarray(c["R_phase_fet_frac"], float); n = np.asarray(c.get("turns", np.nan), float); g = geometry(c); R = 1.724e-8 * g["Q"] * n**2 * 2 * (g["L"] + g["le"]) / (3 * np.asarray(c.get("parallel", 1.), float) ** 2 * g["A_side"] * c["fill"]); c["R_phase_ohm"] = R
    x = (c["switch_mOhm"] * c["switch_hot"] + c["switching_mOhm"]) * 1e-3 / R; c["R_phase_fet_frac"] = np.where(f >= 0, f, np.where(np.isfinite(x), x, .06)); return c

def geometry(c):
    """Slot, copper and iron sizes in SI from the cross-section numbers."""
    mm = 1e-3; inn = c["inner"]; rs, rb = np.where(inn, c["stator_id_mm"], c["stator_od_mm"]) * mm / 2, np.where(inn, c["stator_od_mm"], c["stator_id_mm"]) * mm / 2
    ty, tw, tip, L, Q = c["yoke_t_mm"] * mm, c["tooth_w_mm"] * mm, c["tip_h_mm"] * mm, c["stack_mm"] * mm, c["slots"]
    hs = np.abs(rb - rs) - ty - tip; sg = np.where(inn, 1, -1); rm = rs + sg * (tip + hs / 2); a = np.maximum((2 * np.pi * rm / Q - tw) / 2, 2e-4)
    A_side = a * hs; le = tw + np.pi / 2 * a; r_y = np.abs(rb - sg * ty / 2)
    m_slot = 2 * Q * A_side * c["fill"] * L * RHO["cu"]; m_end = 2 * Q * A_side * c["fill"] * le * RHO["cu"]
    return dict(rs=rs, rb=rb, ty=ty, tw=tw, tip=tip, L=L, Q=Q, hs=hs, rm=rm, a=a, A_side=A_side, le=le, r_y=r_y, m_slot=m_slot, m_end=m_end, sg=sg,
                m_teeth=Q * tw * (hs + tip) * L * RHO["fe"] * c["stack_factor"], m_yoke=2 * np.pi * r_y * ty * L * RHO["fe"] * c["stack_factor"],
                m_rotor=np.pi * np.abs((c["rotor_od_mm"] * mm / 2) ** 2 - (c["rotor_id_mm"] * mm / 2) ** 2) * L * 1.05 * RHO["mag"], end_out=np.maximum(1e-3 + a, 1.8e-3))

def assemble(c, T=None, Ta=25., w_rotor=100., v_air=None, fA=1 / 3):
    """Conductance matrix G (rows, N, N), conductance to air Ga (rows, N) and capacities C (rows, N). Outside films use the temperatures T."""
    g = geometry(c); B = len(g["L"]); mm = 1e-3; G = np.zeros((B, N, N)); Ga = np.zeros((B, N)); T = np.full((B, N), Ta + 40.) if T is None else T; named = {}
    def tie(x, y, val, why): val = np.broadcast_to(val, (B,)); i, j = IX[x], IX[y]; G[:, i, j] += val; G[:, j, i] += val; named[f"{x}-{y}"] = named.get(f"{x}-{y}", 0) + val
    kc = 390.; f = c["fill"]; ke, kr = winding_k(c); L, a, hs, Q = g["L"], g["a"], g["hs"], g["Q"]; inn = c["inner"]
    # slot copper to iron. All coil sides in parallel: q = P / (2 Q a h L)
    mean, peak = slot_block(a, hs); s = a**2 / (ke * 2 * Q * a * hs * L); Rm, Rh = mean * s, peak * s
    Rl = (c["slot_liner_mm"] * mm / c["k_liner"] + c["liner_air_mm"] * mm / kr) / (2 * Q * (a + hs) * L)
    y = a**2 / (a**2 + hs**2)                                                # share of the heat that leaves through the slot bottom into the yoke
    R1 = np.maximum(2 * Rm - Rh, .2 * Rm) + Rl; groups = (("", fA), ("B", 1 - fA))
    for q, f_ in groups:                                                     # two halves placed so that mean and peak match the series
        tie("hot" + q, "slot" + q, f_ / (4 * (Rh - Rm)), ""); tie("slot" + q, "teeth" + q, f_ * (1 - y) / R1, ""); tie("slot" + q, "yoke", f_ * y / R1, "")
        tie("slot" + q, "ends" + q, f_ * 4 * Q * kc * f * g["A_side"] / (L / 6 + g["le"] / 6), "along the copper, 2 ends of 2Q coil sides")
    tie("hot", "hotB", ke * hs * L / (a / 2) * Q * min(fA, 1 - fA), "coil sides of different phases facing each other in a slot, one side per coil")
    # iron
    kfe = c["k_iron"] * c["stack_factor"]; A_t = Q * g["tw"] * L; A_y = 2 * np.pi * g["r_y"] * L
    for q, f_ in groups: tie("teeth" + q, "yoke", f_ / ((hs / 2) / (kfe * A_t) + (g["ty"] / 2) / (kfe * A_y)), "")
    A_fit = 2 * np.pi * g["rb"] * L; fit = c["fit_gap_mm"] * mm / (c["k_fit"] * A_fit) + g["ty"] / 2 / (kfe * A_y)
    # outside rotor: the stator sits on a hub 2 mm thick that carries the heat along itself to the rear plate
    hub = np.where(inn, 0, (L / 3 + 4e-3) / (c["k_al"] * 2 * np.pi * (g["rb"] - 1e-3) * 2e-3)); tie("yoke", "housing", 1 / (fit + hub), "")
    # air gap: Taylor-Couette flow below its first instability, Nu = 2 on twice the gap
    ka, nu, _ = air(80.); gap = c["gap_mm"] * mm; rg = g["rs"]; Tay = w_rotor * rg**.5 * gap**1.5 / nu; Nu = np.where(Tay < 41.3, 2., .212 * np.maximum(Tay, 1) ** .63 * .71**.27)
    for q, f_ in groups: tie("teeth" + q, "rotor", f_ * np.maximum(Nu, 2.) * ka / (2 * gap) * 2 * np.pi * rg * L, "")
    # end turns to the housing (in air, or potted), rotor faces to the end space
    A_end = 2 * 2 * np.pi * g["rm"] * (g["end_out"] + hs / 2) * 1.0; h = h_end_space(w_rotor * rg)
    for q, f_ in groups: tie("ends" + q, "housing", f_ * np.where(c["end_fill_k"] > 0, c["end_fill_k"] * 2 * 2 * np.pi * (g["rm"] + g["sg"] * hs / 4) * (g["end_out"] + hs / 2) / (c["end_gap_mm"] * mm + hs / 4), h * A_end / 2), "")
    ro, ri = c["rotor_od_mm"] * mm / 2, c["rotor_id_mm"] * mm / 2; A_face = np.pi * np.abs(ro**2 - ri**2) * 2 + np.where(inn, 0, 2 * np.pi * ro * L)
    tie("rotor", "housing", 1 / (2 / (h * A_face)) + 1 / c["bearing_R"], ""); s1 = c["stage1_share"] > 0; web = 2 * np.pi * 45. * 1.2e-3 / np.log(np.maximum(ri, 9e-3) / 6e-3) + ka / 1e-3 * 2 * np.pi * np.maximum(ri - 2e-3, 5e-3) * L * .6             # steel web and the thin air over the nested first stage
    tie("rotor", "stage1", np.where(s1, web, 1e-9), ""); tie("rotor", "gears", np.where(s1, 1e-9, web), ""); tie("stage1", "housing", np.where(s1, c["stage1_to_housing"], 1e-9), ""); tie("stage1", "gears", np.where(s1, c["stage1_to_stage2"], 10.), "")
    tie("switch", "housing", fA * c["switch_to_housing"], ""); tie("switch", "board", fA * c["switch_to_board"], "")
    tie("gears", "housing", c["gear_to_housing"], ""); tie("board", "housing", c["board_to_housing"], "")
    # housing to thigh link: along the barrel from mid-stack to the flange, then the bolted joint
    D, H = c["od_mm"] * mm, c["length_mm"] * mm; tie("housing", "thigh", 1 / (.35 * H / (c["k_al"] * np.pi * (D - c["barrel_wall_mm"] * mm) * c["barrel_wall_mm"] * mm) + 1 / (c["joint_h"] * c["flange_mm2"] * 1e-6)), "")
    v = c["v_air_m_s"] if v_air is None else v_air; h1 = h_outside(D, T[:, IX["housing"]], Ta, v, c["emissivity"]); Ga[:, IX["housing"]] = h1 * (np.pi * D * H * .85 + np.pi / 4 * D**2 * .8)
    h2 = h_outside(.05, Ta + .6 * (T[:, IX["thigh"]] - Ta), Ta, v, c["emissivity"]); P, kA = c["thigh_perim_m"], c["k_al"] * c["thigh_perim_m"] * c["thigh_wall_mm"] * mm; m = np.sqrt(h2 * P / kA)
    Ga[:, IX["thigh"]] = kA * m * np.tanh(m * .33); C = np.zeros((B, N)); half = g["m_slot"] / 2 * CP["cu"]
    for i, f_ in ((0, fA), (12, 1 - fA)): C[:, i] = C[:, i + 1] = half * f_; C[:, i + 2] = g["m_end"] * CP["cu"] * f_; C[:, i + 3] = g["m_teeth"] * CP["fe"] * f_
    C[:, CU] *= (1 + resin_heat(c, g) / ((g["m_slot"] + g["m_end"]) * CP["cu"]))[:, None]
    C[:, 4], C[:, 5] = g["m_yoke"] * CP["fe"], g["m_rotor"] * CP["mag"]; cg_ = c["gear_g"] * 1e-3 * CP["steel"]; C[:, 10] = np.where(s1, .26, .01) * cg_; C[:, 6] = cg_ - C[:, 10]; C[:, 7] = c["housing_g"] * 1e-3 * CP["al"]; C[:, 11] = c["switch_J_per_K"] * fA; C[:, 8] = np.maximum(c["board_g"] * 1e-3 * 900. - C[:, 11], 1.)
    C[:, 9] = kA / c["k_al"] * RHO["al"] * CP["al"] * np.tanh(m * .33) / m
    cg, lg = c["case_W_per_K"], c["leg_W_per_K"]; Ga[:, 7] = np.where(cg > 0, cg, Ga[:, 7]); Ga[:, 9] = np.where(cg > 0, 0., np.where(lg > 0, 1e4, Ga[:, 9]))
    tt = np.where(cg > 0, 1e-6, np.where(lg > 0, lg, -1.)); old = G[:, 7, 9].copy(); new = np.where(tt > 0, tt, old); G[:, 7, 9] = G[:, 9, 7] = new; named["housing-thigh"] = new
    named.update({"housing-air": Ga[:, 7], "thigh-air": Ga[:, 9]}); return G, Ga, C, dict(g, h_housing=h1, h_thigh=h2, named=named, ke=ke, R_slot_mean=Rm + Rl, R_slot_peak=Rh + Rl)

# ---------------------------------------------------------------- losses
def joint_to_loss(c, tau, wj, acc=0.):
    """Joint torque (N·m, holding +), joint speed (rad/s, flexion +) and extension acceleration to motor torque and speed, gear loss. The rotor's own
    inertia is added at the motor. Shapes (rows, samples) or (samples,)."""
    tau, wj = np.atleast_1d(tau), np.atleast_1d(wj); r = c["ratio"][:, None]; s = np.tanh(-wj / .05)                                   # as knee.gear.motor_torque: s = +1 when the knee extends
    T_loss = c["drag_Nm"][:, None] + (1 / c["eta"][:, None] - 1) * np.abs(tau); return (tau + s * T_loss) / r + c["J_rotor_kgm2"][:, None] * r * acc, np.abs(wj) * r, np.abs(s * T_loss * wj)
def copper20(c, Tm): Tm = np.abs(Tm); return (Tm / c["kM20"][:, None]) ** 2 * (1 + (Tm / c["sat_T"][:, None]) ** c["sat_n"][:, None]) ** 2
def iron(c, w): w = np.abs(w); return c["fe_h"][:, None] * w + c["fe_e"][:, None] * w**2

def heat(c, g, p_cu20, p_fe, p_gear, phases=EVEN):
    """Heat into the nodes: a constant part q0 and a part q1 times (winding resistance ratio). p_* (rows,). phases = (coils in the hot group, their part of the copper loss)."""
    fA, sA = phases; B = len(p_cu20); q0, q1 = np.zeros((B, N)), np.zeros((B, N)); e = g["m_end"] / (g["m_end"] + g["m_slot"]); t = g["m_teeth"] / (g["m_teeth"] + g["m_yoke"])
    for i, k, f_ in ((0, sA, fA), (12, 1 - sA, 1 - fA)): q1[:, i] = q1[:, i + 1] = k * p_cu20 * (1 - e) / 2; q1[:, i + 2] = k * p_cu20 * e; q0[:, i + 3] = .9 * p_fe * t * f_
    q0[:, 4] = .9 * p_fe * (1 - t); q0[:, 5] = .1 * p_fe; q0[:, 6] = p_gear * (1 - c["stage1_share"]); q0[:, 10] = p_gear * c["stage1_share"]; fet = c["R_phase_fet_frac"] * p_cu20
    q0[:, 8] = c["board_W"]; q1[:, 11] = fet * sA; q1[:, 8] = fet * (1 - sA); return q0, q1

def _split(q1, G, Ga, q0, Ta, field):
    """Copper loss follows its own node temperature, so the system stays linear: (diag + ...) T = rhs. field = 1/(flux at magnet temperature)^2."""
    A = -G.copy(); d = np.arange(N); A[:, d, d] += G.sum(2) + Ga; qs = q1 * field[:, None]; cu = np.zeros_like(qs); cu[:, CU] = qs[:, CU]
    A[:, d, d] -= cu * ALPHA_CU; return A, q0 + qs + cu * ALPHA_CU * -20. + Ga * Ta

def steady(c, p_cu20, p_fe, p_gear, Ta=25., w_rotor=100., v_air=None, iters=8, phases=EVEN):
    """Steady node temperatures (rows, N). Films, copper resistance and magnet strength all iterated. inf where the copper runs away."""
    B = len(p_cu20); T = np.full((B, N), Ta + 40.)
    for _ in range(iters):
        G, Ga, C, g = assemble(c, T, Ta, w_rotor, v_air, phases[0]); q0, q1 = heat(c, g, p_cu20, p_fe, p_gear, phases); field = (1 + ALPHA_BR * (np.clip(T[:, 5], 20, 200) - 20)) ** -2.
        A, b = _split(q1, G, Ga, q0, Ta, field); Tn = np.linalg.solve(A, b[..., None])[..., 0]; bad = (Tn < Ta - 1).any(1) | (Tn > 1000).any(1); T = np.where(bad[:, None], 1000., Tn)
    return np.where(bad[:, None], np.inf, T), g

def hottest(T): return np.maximum(T[..., 0], T[..., 2])
def mean_copper(T, g):                                                       # of the hot group; the same as the whole winding when phases = EVEN
    e = g["m_end"] / (g["m_end"] + g["m_slot"]); return (1 - e) * (T[..., 0] + T[..., 1]) / 2 + e * T[..., 2]

# ---------------------------------------------------------------- one design
EM_KEYS = ("kM20", "sat_T", "sat_n", "fe_h", "fe_e", "J_rotor_kgm2", "T_max_demag_Nm")
def em_key(what):
    """Name of a cached motor: what was solved, and the solver's own source, so that neither can go stale unseen."""
    import hashlib; return hashlib.sha1((what + "".join((ROOT / "knee" / n).read_text() for n in ("em.py", "em_kernels.py"))).encode()).hexdigest()[:12]
def load(design=None):
    """design = path, dict or None (design/knee.json). Fills in what other modules know: d["em"] from knee.em.motor_map (kept in
    analysis/thermal/em_cache.json under a hash of the motor and of the solver's source, so a changed motor or solver is solved again), gear efficiency, drag and mass from
    knee.gear.evaluate, housing and board mass from knee.actuator.overhead. d["_from"] says where each came from."""
    d = json.loads(pathlib.Path(design or ROOT / "design/knee.json").read_text()) if not isinstance(design, dict) else dict(design)
    if "motor" not in d or ("em" in d and d.get("_from")): return d
    d["_from"] = src = {}; sp = json.loads((ROOT / "design/spec.json").read_text()); d.setdefault("od_mm", sp["od_mm"]); d.setdefault("length_mm", sp["length_mm"])
    if not d.get("em"):
        h = em_key(json.dumps(d["motor"], sort_keys=True)); f = ROOT / "analysis/thermal/em_cache.json"; cache = json.loads(f.read_text()) if f.exists() else {}
        if h not in cache:
            try: from knee import em; m = em.motor_map(d["motor"]); cache = json.loads(f.read_text()) if f.exists() else {}; cache[h] = {k: float(m[k]) for k in EM_KEYS if k in m} | {"motor": d["motor"]}; f.write_text(json.dumps(cache, indent=0))
            except Exception as e: src["em"] = f"fallback numbers, knee.em failed: {e!r}"[:160]
        if h in cache: d["em"] = {k: v for k, v in cache[h].items() if k != "motor"}; src["em"] = "knee.em.motor_map"
    g = d.get("gear") or {}
    if g and "eta" not in g:
        try: from knee import gear; ev = gear.evaluate(g, sp["peak_torque_Nm"]); d["gear"] = dict(g, eta=1 / (1 + ev["loss_coeff"]), drag_Nm=ev["drag_out_Nm"]); d.setdefault("gear_g", ev["mass_total_g"]); src["gear"] = "knee.gear.evaluate"
        except Exception as e: src["gear"] = f"fallback numbers, knee.gear failed: {e!r}"[:160]
    if "housing_g" not in d:
        try: from knee import actuator; o = actuator.overhead(d["motor"], d.get("gear"), sp); d["housing_g"] = sum(o[k] for k in ("motor_housing", "front_housing", "rear_cover", "output_flange")); d["board_g"] = o["board"]; src["housing"] = "knee.actuator.overhead"
        except Exception as e: src["housing"] = f"fallback numbers: {e!r}"[:160]
    bad = {k: v for k, v in src.items() if "fallback" in v}
    if bad: print("knee.thermal.load: PLACEHOLDER NUMBERS, not this machine:", bad, file=sys.stderr, flush=True)
    return d
def network(design=None, ambient_C=25., v_air=None):
    d = load(design); c = columns([d]); T, g = steady(c, np.array([10.]), np.array([1.]), np.array([1.]), ambient_C, v_air=v_air); G, Ga, C, g = assemble(c, T, ambient_C, 100., v_air)
    used = [k for k in ("kM20", "eta", "J_rotor_kgm2", "sat_T", "fe_h") if k not in (d.get("em") or {}) and k not in (d.get("gear") or {})]
    return dict(nodes=NODES, C_J_per_K=dict(zip(NODES, C[0])), G_W_per_K={k: float(np.ravel(v)[0]) for k, v in g["named"].items()}, films=dict(housing=float(np.ravel(g["h_housing"])[0]), thigh=float(np.ravel(g["h_thigh"])[0])),
                slot=dict(k_bundle=float(g["ke"][0]), R_mean=float(g["R_slot_mean"][0]), R_peak=float(g["R_slot_peak"][0]), copper_g=float((g["m_slot"] + g["m_end"])[0] * 1e3)), inputs={k: dict(value=float(c[k][0]), unit=u, kind=kd if float(c[k][0]) == v else "design", source=s) for k, (v, u, kd, s) in INPUTS.items()}, defaults_used=used)

def run(design, cycle, ambient_C=25., hours=2., start=None, dt=None, record=240, v_air=None, stop_C=None):
    """Transient through repeats of `cycle` = dict(dt or t, torque_Nm, speed_rad_s, v_air). Cycles shorter than 5 s are averaged (their
    ripple is far below the copper's time constant); longer ones are stepped through. Backward Euler. Returns dict of arrays over time."""
    c = columns([load(design)]) if not isinstance(design, dict) or "inner" not in design else design; tau, w = np.asarray(cycle["torque_Nm"], float), np.asarray(cycle["speed_rad_s"], float); n = len(tau); Tcyc = cycle["period_s"]; v = cycle.get("v_air", 0.) if v_air is None else v_air
    Tm, wm, pg = joint_to_loss(c, tau, w, np.asarray(cycle.get("acc_rad_s2", 0.))); cu, fe = copper20(c, Tm)[0], iron(c, wm)[0]; pg = pg[0]; total = hours * 3600.
    if Tcyc <= 5: cu, fe, pg, wm = (np.array([x.mean()]) for x in (cu, fe, pg, wm[0])); h = dt or 2.; idx = lambda k: 0
    else:
        h = dt or min(1., Tcyc / 40); m = max(1, int(round(Tcyc / h))); h = Tcyc / m; k = (np.arange(n) * m // n); av = lambda x: np.array([x[k == i].mean() if (k == i).any() else x[min(n - 1, i * n // m)] for i in range(m)]); cu, fe, pg, wm = av(cu), av(fe), av(pg), av(wm[0]); idx = lambda s: s % m
    T = np.full((1, N), float(ambient_C)) if start is None else np.array(start, float).reshape(1, N).copy(); steps = max(1, int(round(total / h))); every = max(1, steps // record); ts, out, d = [0.], [T[0].copy()], np.arange(N); old = None; peak = T[0].copy()
    for s in range(steps):
        i = idx(s)
        if old is None or np.abs(T - old).max() > 1.:                              # everything that does not change from step to step, once
            G, Ga, C, g = assemble(c, T, ambient_C, float(wm.mean()), v); old = T.copy(); o, z = np.ones(1), np.zeros(1); qb, q1 = heat(c, g, o, z, z); qf, qg = heat(c, g, z, o, z)[0][0] - qb[0], heat(c, g, z, z, o)[0][0] - qb[0]; q1 = q1[0]; qc = np.zeros(N); qc[CU] = q1[CU] * ALPHA_CU; bc = q1 - 20 * qc
            base = -G[0]; base[d, d] += G[0].sum(1) + Ga[0] + C[0] / h; b0 = qb[0] + Ga[0] * ambient_C; Ch = C[0] / h
        k = cu[i] * (1 + ALPHA_BR * (T[0, 5] - 20)) ** -2.; A = base.copy(); A[d, d] -= k * qc; T = np.linalg.solve(A, b0 + fe[i] * qf + pg[i] * qg + k * bc + Ch * T[0])[None]; peak = np.maximum(peak, T[0])
        if (s + 1) % every == 0 or s == steps - 1: ts.append((s + 1) * h); out.append(T[0].copy())
        if stop_C and hottest(T)[0] >= stop_C: ts.append((s + 1) * h); out.append(T[0].copy()); break
    out = np.array(out); r = {k: out[:, i] for k, i in IX.items()}; r.update(t_s=np.array(ts), hottest_copper=hottest(out), copper_mean=mean_copper(out, {k: x[0] for k, x in g.items() if k in ("m_end", "m_slot")}), end=T[0], peak=dict(zip(NODES, peak)),
        loss_W=dict(copper20=float(cu.mean()), iron=float(fe.mean()), gear=float(pg.mean())), dt=h); return r

def hold_time(design, torque_Nm, start=None, ambient_C=25., limit_C=None, t_max=7200., speed_rad_s=0., n=400, phases=None, switch_limit_C=None, detail=False):
    """Seconds at a constant joint torque until the hottest copper or the switches reach their limit, whichever comes first. start = node
    temperatures (N,), or None for cold. inf when it settles below. Standing still, one phase carries up to twice its fair part of the heat (phases = STILL);
    with speed the three share it (EVEN) and the motor works against the load. detail=True: dict(s, by, copper_s, switch_s); an inf
    beside a finite s means: not within five times that."""
    c = columns([load(design)]) if not isinstance(design, dict) or "inner" not in design else design; lim = limit_C or float(c["copper_limit_C"][0]); ls = switch_limit_C or float(c["switch_limit_C"][0]); T = np.full((1, N), float(ambient_C)) if start is None else np.array(start, float).reshape(1, N).copy()
    phases = phases or (EVEN if speed_rad_s else STILL); Tm, wm, pg = joint_to_loss(c, np.array([torque_Nm]), np.array([-speed_rad_s])); cu, fe, pg = copper20(c, Tm)[:, 0], iron(c, wm)[:, 0], pg[:, 0]; t = 0.; d = np.arange(N); grid = np.concatenate([[0], np.geomspace(.005, t_max, n)])
    got = {"copper": 0. if hottest(T)[0] >= lim else math.inf, "switch": 0. if T[0, 11] >= ls else math.inf}; G = None
    q0, q1 = heat(c, geometry(c), cu, fe, pg, phases); q0, q1 = q0[0], q1[0]; qc = np.zeros(N); qc[CU] = q1[CU] * ALPHA_CU; bc = q1 - 20 * qc; old = None
    for h in np.diff(grid):
        if old is None or np.abs(T - old).max() > 1.: G, Ga, C, g = assemble(c, T, ambient_C, float(wm[0, 0]), 0., phases[0]); old = T.copy(); base = -G[0]; base[d, d] += G[0].sum(1) + Ga[0]; b0 = q0 + Ga[0] * ambient_C
        f = (1 + ALPHA_BR * (T[0, 5] - 20)) ** -2.; A = base.copy(); A[d, d] += C[0] / h - f * qc; Tn = np.linalg.solve(A, b0 + f * bc + C[0] / h * T[0])[None]
        for k, x0, x1, l in (("copper", hottest(T)[0], hottest(Tn)[0], lim), ("switch", T[0, 11], Tn[0, 11], ls)):
            if got[k] == math.inf and (x1 >= l or x1 < x0 - 50): got[k] = t + h * ((l - x0) / (x1 - x0) if x1 >= l else .5)      # a step in which the copper runs away reads below its start: the limit fell inside it
        if min(got.values()) < math.inf and (not detail or max(got.values()) < math.inf or t > 5 * min(got.values()) or hottest(Tn)[0] > 400): break
        T, t = Tn, t + h
    by = min(got, key=got.get); return dict(s=got[by], by=by if got[by] < math.inf else None, copper_s=got["copper"], switch_s=got["switch"]) if detail else got[by]

def phase_shares(theta_e):
    """Part of the copper heat made in each phase when the rotor stands at electrical angle theta_e (current on the torque axis): 2/3 cos^2."""
    return 2 / 3 * np.cos(np.asarray(theta_e)[..., None] - np.array([0., 2 * np.pi / 3, -2 * np.pi / 3])) ** 2

def _three(G, Ga, C):
    """The network with the two other phases apart: nodes 12 to 15 become phase b (12 to 15) and phase c (16 to 19), each with half of what they had."""
    M = N + 4; B = [12, 13, 14, 15]; o = np.r_[np.arange(N), B]; w = np.ones(M); w[12:] = .5; g = G[0][np.ix_(o, o)].copy(); b = np.arange(12, 16); c = np.arange(16, 20)
    g[:12, 12:] *= .5; g[12:, :12] *= .5; g[np.ix_(b, b)] *= .5; g[np.ix_(c, c)] *= .5; g[np.ix_(b, c)] = 0; g[np.ix_(c, b)] = 0; g[12, 16] = g[16, 12] = G[0][0, 12] / 2; return g, np.r_[Ga[0], np.zeros(4)], C[0][o] * w

def rock(design, torque_Nm=140., swing_deg=.2, hz=1., start=None, ambient_C=25., centre_e=0., wave="sine", inertia_kgm2=None, limit_C=None, t_max=120., dt=.01, share=None):
    """Hold a torque while the knee rocks by +- swing_deg at hz, three phases heated one by one from the electrical angle, until the hottest copper reaches
    the limit. The rocking itself costs torque: the body (inertia_kgm2 at the knee, default torque / g x 0.13 m of lever, as in a level squat) and the
    rotor are pushed to and fro, and the gears lose on the way up what they give back on the way down. wave "creep" = one way at the same mean speed.
    share = fixed shares instead of the angle (for checks). Returns dict(s, peak_torque_Nm, shares (mean), rms_torque_Nm, C (three phases))."""
    c = columns([load(design)]) if not isinstance(design, dict) or "inner" not in design else design; lim = limit_C or float(c["copper_limit_C"][0]); Nr = float(c["ratio"][0]); pp = float(np.ravel(c["poles"])[0]) / 2
    J = torque_Nm / 9.81 * .13 if inertia_kgm2 is None else inertia_kgm2; T = np.full(N + 4, float(ambient_C)) if start is None else np.r_[np.asarray(start, float), np.asarray(start, float)[12:16]]; A0 = math.radians(swing_deg); w = 2 * math.pi * hz; d = np.arange(N + 4)
    sub = max(4, int(math.ceil(dt * (A0 * w * Nr * pp) / .15))); t = 0.; old = None; seen, tq, sq = np.zeros(3), 0., 0.; n = 0; hot = lambda T: max(T[i] for i in (0, 2, 12, 14, 16, 18))
    while t < t_max:
        x = t + (np.arange(sub) + .5) / sub * dt
        if wave == "creep": ph, v, a = 4 * A0 * hz * x, 0 * x + 4 * A0 * hz, 0 * x
        else: ph, v, a = A0 * np.sin(w * x), A0 * w * np.cos(w * x), -A0 * w * w * np.sin(w * x)
        tau = torque_Nm + J * a; Tm, wm, pg = joint_to_loss(c, tau, -v, a); cu = copper20(c, Tm)[0]; sh = phase_shares(centre_e + ph * Nr * pp) if share is None else np.tile(np.asarray(share, float), (sub, 1)); Pk = (cu[:, None] * sh).mean(0); fe, pg = float(iron(c, wm).mean()), float(pg.mean())
        if old is None or np.abs(T - old).max() > 1.:
            G, Ga, C, g = assemble(c, T[None, :N], ambient_C, max(float(wm.mean()), 1e-3), 0.); g3, ga3, C3 = _three(G, Ga, C); L = -g3; L[d, d] += g3.sum(1) + ga3; old = T.copy(); e = float((g["m_end"] / (g["m_end"] + g["m_slot"]))[0])
        P = Pk.sum(); q0, _ = heat(c, g, np.array([P]), np.array([fe]), np.array([pg])); q0 = np.r_[q0[0], 0., 0., 0., 0.]; q0[15] /= 2; q0[19] = q0[15]; q1 = np.zeros(N + 4)
        for k, i in enumerate((0, 12, 16)): q1[i] = q1[i + 1] = Pk[k] * (1 - e) / 2; q1[i + 2] = Pk[k] * e
        f = (1 + ALPHA_BR * (T[5] - 20)) ** -2.; fet = float(c["R_phase_fet_frac"][0]); q1 = q1 * f; M = L.copy(); cui = q1 > 0; M[d[cui], d[cui]] -= q1[cui] * ALPHA_CU; q0[11] += fet * Pk[0] * f; q0[8] += fet * (Pk[1] + Pk[2]) * f
        b = q0 + q1 * (1 - 20 * ALPHA_CU) + ga3 * ambient_C + C3 / dt * T; M[d, d] += C3 / dt; Tn = np.linalg.solve(M, b); seen += sh.mean(0); tq = max(tq, float(np.abs(tau).max())); sq += float((tau**2).mean()); n += 1; h0, h1 = hot(T), hot(Tn)
        if h1 >= lim: t += dt * (lim - h0) / (h1 - h0); T = Tn; break
        T, t = Tn, t + dt
    else: t = math.inf
    return dict(s=float(t), peak_torque_Nm=tq, rms_torque_Nm=math.sqrt(sq / n), shares=(seen / n).tolist(), C=[float(max(T[i], T[i + 2])) for i in (0, 12, 16)])

def continuous_torque(design, ambient_C=25., speed_rad_s=0., v_air=0., limits=None, phases=None):
    """Largest joint torque held for ever with every limit kept, and which limit stops it. The rotor turns with speed_rad_s (motor working)."""
    c = columns([load(design)]) if not isinstance(design, dict) or "inner" not in design else design; lim = {"copper": c["copper_limit_C"], "magnet": c["magnet_limit_C"], "gear": c["gear_limit_C"], "board": c["board_limit_C"], "switch": c["switch_limit_C"], **(limits or {})}; phases = phases or (EVEN if speed_rad_s else STILL)
    B = len(c["ratio"]); lo, hi = np.zeros(B), np.full(B, 400.); 
    for _ in range(26):
        x = (lo + hi) / 2; Tm, wm, pg = joint_to_loss(c, x[:, None], np.full((B, 1), -speed_rad_s)); T, g = steady(c, copper20(c, Tm)[:, 0], iron(c, wm)[:, 0], pg[:, 0], ambient_C, float(np.mean(wm)), v_air, 5, phases); gear = np.maximum(T[:, 6], T[:, 10])
        ok = (hottest(T) <= lim["copper"]) & (T[:, 5] <= lim["magnet"]) & (gear <= lim["gear"]) & (T[:, 8] <= lim["board"]) & (T[:, 11] <= lim["switch"]); lo, hi = np.where(ok, x, lo), np.where(ok, hi, x)
    m = np.stack([lim["copper"] - hottest(T), lim["magnet"] - T[:, 5], lim["gear"] - gear, lim["board"] - T[:, 8], lim["switch"] - T[:, 11]], 1); who = np.array(["copper", "magnet", "gear", "board", "switch"])[np.argmin(m, 1)]
    return (float(lo[0]), str(who[0])) if B == 1 else (lo, who)

# ---------------------------------------------------------------- the fast one
FAST_EQUATIONS = """Two nodes per motor: Tw = mean copper, Th = housing (all iron, gears, board and magnets ride on it). Joint torque tau (N·m), air Ta.
Pcu = loss_per_Nm2 * tau^2 * (1 + (|tau|/tau_sat)^sat_n)^2 * (1 + 0.00393 (Tw - 20)) / (1 - 0.0011 (Th - 20))^2
C_w dTw/dt = Pcu - (Tw - Th)/R_wh
C_h dTh/dt = (Tw - Th)/R_wh + P_other - (Th - Ta)/R_ha
Thot = Tw + (beta / R_wh) (Tw - Th), beta in K/W      P_other = iron, gear and board loss (0 to 6 W here; walking value given per motor)
One frame of dt seconds, safe at any dt: x = exp(-dt/(R_wh C_w)); Tw <- Th + R_wh Pcu + (Tw - Th - R_wh Pcu) x;  Th <- Th + dt/C_h (that heat - (Th - Ta)/R_ha)"""

# How much of the slower masses counts during a hold of seconds to minutes. Fitted to the full network by analysis/thermal/check_fast.py on
# designs that are not the ones its errors are quoted for.
SHARE = dict(iron=.4, gears=.6, thigh=.4)

def reduce(c, T=None, Ta=25., w_rotor=100., v_air=1.0, phases=EVEN):
    """The two-node numbers of every row, taken from the full network by unit-loss solves, so steady states agree exactly by construction.
    With phases = STILL the winding node is the hottest phase alone; R_wh and C_w are then per watt of the whole copper loss."""
    fA, sA = phases; G, Ga, C, g = assemble(c, T, Ta, w_rotor, v_air, fA); B = len(C); d = np.arange(N); A = -G; A[:, d, d] += G.sum(2) + Ga; e = g["m_end"] / (g["m_end"] + g["m_slot"]); one = np.ones(B); z = 0 * one; rhs = np.zeros((B, N, 3)); c0 = dict(c, board_W=z, R_phase_fet_frac=z)
    rhs[:, :, 0] = heat(c0, g, one, z, z, phases)[1]; rhs[:, :, 1] = heat(c0, g, z, one, z, phases)[0]; rhs[:, :, 2] = heat(c0, g, z, z, one, phases)[0]
    X = np.linalg.solve(A, rhs); th = X[:, 7]; Tw = (1 - e)[:, None] * (X[:, 0] + X[:, 1]) / 2 + e[:, None] * X[:, 2]; R_wh = Tw[:, 0] - th[:, 0]; R_ha = th[:, 0]
    rise = np.clip((X[:, :, 0] - th[:, :1]) / R_wh[:, None], 0, 1); irn = C[:, 3] * rise[:, 3] / sA + C[:, 4] * rise[:, 4]
    C_w = C[:, :3].sum(1) / sA + SHARE["iron"] * irn; C_h = C[:, 3] + C[:, 15] + C[:, 4] - SHARE["iron"] * irn + C[:, 7] + C[:, 8] + SHARE["gears"] * (C[:, 5] + C[:, 6] + C[:, 10]) + SHARE["thigh"] * C[:, 9]
    gear = lambda j: np.maximum(X[:, 6, j], X[:, 10, j])
    return dict(R_wh=R_wh, R_ha=R_ha, C_w=C_w, C_h=C_h, beta=np.maximum(X[:, 0, 0], X[:, 2, 0]) - Tw[:, 0], R_fe=Tw[:, 1] - th[:, 1], R_mag_cu=X[:, 5, 0] - th[:, 0], R_mag_fe=X[:, 5, 1] - th[:, 1], R_mag_gear=X[:, 5, 2] - th[:, 2],
                R_gear=gear(2) - th[:, 2], copper_g=(g["m_end"] + g["m_slot"]) * 1e3) | dict(_g=g)

def exact_time(c, p_cu20, phases, T0, Ta=25., limit=140., t_max=7200., switch_limit=125., p_fe=0., p_gear=0., w_rotor=1e-3, rows=4000):
    """Hold times of many designs on the FULL network at once. With the films, the magnets and the losses frozen at their start values the network is
    linear and symmetric, so one eigen-solution per design gives every temperature as a sum of exponentials, and the time is a root found by bisection.
    Holds longer than 30 s are solved twice more with films and magnets taken halfway between start and end.
    T0 (rows, N). Returns (seconds until the hottest copper reaches limit, seconds until the hottest phase's switches do)."""
    B = len(p_cu20); out = np.empty((2, B)); full = lambda v: np.broadcast_to(np.asarray(v, float), (B,)); p_fe, p_gear, w_rotor = full(p_fe), full(p_gear), full(w_rotor); pick = lambda c, z: {q: (np.asarray(v)[z] if np.ndim(v) and len(np.atleast_1d(v)) == B else v) for q, v in c.items()}
    def solve(z, Tf, Tm):
        """Rows z with the films taken at temperatures Tf and the magnets at Tm. Returns the two times and the temperatures when the copper gets there."""
        k = pick(c, z); T = T0[z]; G, Ga, C, g = assemble(k, Tf, Ta, w_rotor[z], 0., phases[0]); q0, q1 = heat(k, g, p_cu20[z], p_fe[z], p_gear[z], phases); A, b = _split(q1, G, Ga, q0, Ta, (1 + ALPHA_BR * (Tm - 20)) ** -2.); r = 1 / np.sqrt(C); lam, V = np.linalg.eigh(A * r[:, :, None] * r[:, None, :]); f = np.einsum("bij,bi->bj", V, b * r); y0 = np.einsum("bij,bi->bj", V, T / r)
        def modes(t): x = np.clip(lam * t[:, None], -60, 700); e = np.exp(-x); return y0 * e + f * np.where(np.abs(x) < 1e-9, t[:, None], -np.expm1(-x) / np.where(np.abs(lam) < 1e-300, 1e-300, lam))
        def root(nodes, lim):
            Vi = V[:, nodes, :] * r[:, nodes, None]; look = lambda t: np.einsum("bnj,bj->bn", Vi, modes(t)).max(1); n = len(T); lo, hi = np.full(n, -5.), np.full(n, math.log10(t_max)); never = look(10**hi) < lim
            for _ in range(28): m = (lo + hi) / 2; up = look(10**m) >= lim; lo, hi = np.where(up, lo, m), np.where(up, m, hi)
            return np.where(never, np.inf, 10**hi)
        a = root([0, 2], limit); return a, root([11], switch_limit), np.einsum("bnj,bj->bn", V * r[:, :, None], modes(np.minimum(a, t_max)))
    for a in range(0, B, rows):
        z = np.arange(a, min(a + rows, B)); T = T0[z]; ta, ts, Te = solve(z, T + .35 * np.maximum(limit - T.max(1, keepdims=True), 0) * (np.arange(N) == 7), T[:, 5]); out[0, z], out[1, z] = ta, ts
        for _ in range(2):                                                     # holds of a minute and more warm the magnets and the case: again, halfway between start and end
            y = z[out[0, z] > 30.]
            if len(y): Tm = .5 * (T0[y] + np.clip(Te[np.isin(z, y)] if len(Te) == len(z) else Te, Ta, limit + 60)); ta, ts, Te2 = solve(y, Tm, Tm[:, 5]); out[0, y], out[1, y] = ta, ts; full_ = Te.copy() if len(Te) == len(z) else np.repeat(T0[z][:, :], 1, 0); full_[np.isin(z, y)] = Te2; Te = full_
    return out

def phase_time(p, tau, share, Tw0, Th0, Ta=25., limit=140., t_max=7200., grow=1.06):
    """Seconds to the limit in the page's own small model (mean winding, housing, and how far the hottest phase stands off the mean), with fixed
    phase shares. Same rule as the JavaScript in analysis/thermal/rocking.py, all rows at once."""
    Rd = p["R_wh_still"] - p["R_wh"]; kap = (p["beta_still"] - p["beta"]) / Rd; b0 = p["loss_per_Nm2"] * tau**2 * (1 + (np.abs(tau) / p["tau_sat"]) ** p["sat_n"]) ** 2; Tw, Th = np.array(Tw0, float), np.array(Th0, float); d = 0 * Tw; t, dt = 0., .02; out = np.full_like(Tw, np.inf); h0 = Tw
    while t < t_max:
        P0 = b0 / (1 + ALPHA_BR * (Th - 20)) ** 2; Pa, Pb = P0 * share * (1 + ALPHA_CU * (Tw + d - 20)), P0 * (1 - share) * (1 + ALPHA_CU * (Tw - d / 2 - 20)); P = Pa + Pb; y, x = np.exp(-dt / (p["R_wh"] * p["C_w"])), np.exp(-dt / (p["C_d"] * Rd))
        T1 = Th + p["R_wh"] * P; n = T1 + (Tw - T1) * y; q = P * dt - p["C_w"] * (n - Tw); Tw, Th = n, Th + (q + (p["P_board"] - (Th - Ta) / p["R_ha_still"]) * dt) / p["C_h"]; z = 3 * Rd * (Pa - P / 3); d = z + (d - z) * x; hot = np.minimum(Tw + d * (1 + kap) + p["beta"] / p["R_wh"] * (Tw - Th), 1e4)
        now = (hot >= limit) & np.isinf(out); out = np.where(now, t + dt * np.clip((limit - h0) / np.maximum(hot - h0, 1e-9), 0, 1), out); h0 = hot; t += dt; dt = min(dt * grow, 30.); Tw, d = np.minimum(Tw, 2e3), np.clip(d, -2e3, 2e3)
        if np.isfinite(out).all(): break
    return out

def two_node_time(p, tau, T0w, T0h, Ta=25., limit=140., P_other=None, t_max=7200., drive=True):
    """Seconds until Thot reaches `limit` at constant joint torque tau: exact solution of the two linear equations, root by bisection."""
    k = p["loss_per_Nm2"] * tau**2 * (1 + (np.abs(tau) / p["tau_sat"]) ** p["sat_n"]) ** 2 / (1 + ALPHA_BR * (T0h - 20)) ** 2; P0 = p["P_board"] + k * p["fet"] if P_other is None else P_other
    a11, a12 = (k * ALPHA_CU - 1 / p["R_wh"]) / p["C_w"], 1 / p["R_wh"] / p["C_w"]; a21, a22 = 1 / p["R_wh"] / p["C_h"], -(1 / p["R_wh"] + 1 / p["R_ha"]) / p["C_h"]; b1, b2 = k * (1 - 20 * ALPHA_CU) / p["C_w"], (P0 + Ta / p["R_ha"]) / p["C_h"]
    D = a11 * a22 - a12 * a21; sw, sh = (-b1 * a22 + b2 * a12) / D, (-b2 * a11 + b1 * a21) / D; tr = (a11 + a22) / 2; q = np.sqrt(np.maximum(tr**2 - D, 1e-30)); l1, l2 = tr + q, tr - q
    x0, y0 = T0w - sw, T0h - sh; c1 = ((a11 - l2) * x0 + a12 * y0) / (l1 - l2); c2 = x0 - c1; d1, d2 = c1 * (l1 - a11) / a12, c2 * (l2 - a11) / a12; r = p["beta"] / p["R_wh"]
    def hot(t): e1, e2 = np.exp(np.minimum(l1 * t, 50)), np.exp(np.minimum(l2 * t, 50)); w, h = sw + c1 * e1 + c2 * e2, sh + d1 * e1 + d2 * e2; return w + r * (w - h)
    lo, hi = np.full_like(sw, -4.), np.full_like(sw, math.log10(t_max)); never = hot(10**hi) < limit
    for _ in range(34): m = (lo + hi) / 2; up = hot(10**m) >= limit; lo, hi = np.where(up, lo, m), np.where(up, m, hi)
    return np.where(never, np.inf, np.where(T0w + r * (T0w - T0h) >= limit, 0., 10**hi))

def shift(design=None, ambient_C=25., hours=2., **kw):
    """The hard shift of edge.md, demand B, on the full network: see knee.motion.shift. Search version: fast(cols, motion.duty("shift")), column T_shift_peak_C."""
    from knee import motion; r = run(design, motion.shift(**kw), ambient_C, hours, dt=.5); return r
def complete(cols):
    """Columns as the search hands them over, with every missing thermal input, mass and loss number filled from the labelled defaults."""
    c = dict(cols); B = len(np.atleast_1d(c["stack_mm"])); full = lambda v: np.broadcast_to(np.asarray(v, float), (B,)); c["inner"] = np.broadcast_to(np.asarray(c.get("inner", np.ones(B, bool)), bool), (B,))
    for k, (v, *_ ) in INPUTS.items(): c[k] = full(c.get(k, v))
    for k, v in FALLBACK.items(): c[k] = full(c.get(k, v))
    for k, v in (("gear_g", 330.), ("housing_g", 200.), ("board_g", 34.), ("od_mm", 80.), ("length_mm", 68.)): c[k] = full(c.get(k, v))
    for k in MOTOR_KEYS: c[k] = full(c[k])
    c["turns"], c["parallel"], c["poles"] = full(c.get("turns", np.nan)), full(c.get("parallel", 1.)), full(c.get("poles", 28.)); c = bridge(c)
    return c, B, full

def fast(cols, walk, peak_Nm=140., ambient_C=25., v_air=None, copper_limit_C=None, tie=6):
    """All rows at once. cols from columns() or the search (missing thermal inputs and masses get the labelled defaults).
    walk = dict(torque_Nm, speed_rad_s) of one walking cycle (knee.motion.duty()). Returns per row:
    R_wh, R_ha, C_w, C_h, beta, loss_per_Nm2, tau_sat, sat_n, P_walk_W (copper hot), P_other_walk_W, T_walk_cu_C, T_walk_hot_C, T_walk_mag_C, T_walk_gear_C, T_walk_house_C,
    from walking-warm at peak_Nm, full network solved exactly per row: hold_peak_s (copper, moving at 8 rad/s, gear loss in), hold_still_s (copper, standing perfectly still, worst phase), hold_rock_s (copper, rocking just enough for even phases), switch_s, switch_still_s, hold_first_s (the shortest);
    continuous_Nm (still, worst phase, copper limit only), the _still set of the two-node numbers, and C_d, the heat capacity by which one phase runs away from the others in the page's small model."""
    c, B, full = complete(cols)
    lim = copper_limit_C or float(c["copper_limit_C"][0]); va = float(c["v_air_m_s"][0]) if v_air is None else v_air
    p20, pfe, pg, w, bits = 0., 0., 0., 0., []
    for share, y in walk.get("parts") or [(1., walk)]:
        Tm, wm, g1 = joint_to_loss(c, np.asarray(y["torque_Nm"], float)[None], np.asarray(y["speed_rad_s"], float)[None], np.asarray(y.get("acc_rad_s2", 0.))); bits.append(copper20(c, Tm).mean(1)); p20, pfe, pg, w = p20 + share * bits[-1], pfe + share * iron(c, wm).mean(1), pg + share * g1.mean(1), w + share * wm.mean(1)
    r = reduce(c, None, ambient_C, w, va); g = r.pop("_g"); fet = c["R_phase_fet_frac"]
    for i in range(4):                                                            # copper resistance, magnets and films settle in four passes
        if i == 2: T = np.repeat(th[:, None], N, 1); T[:, 9] = ambient_C + .7 * (th - ambient_C); r = reduce(c, T, ambient_C, w, va); g = r.pop("_g")
        mag = 60. if i == 0 else tm; f = p20 / (1 + ALPHA_BR * (mag - 20)) ** 2; other = pfe + pg + c["board_W"] + fet * f
        # Tw = Ta + R_ha (P + other) + R_wh P + R_fe pfe with P = f (1 + a (Tw - 20))
        s = f * (r["R_ha"] + r["R_wh"]); den = 1 - s * ALPHA_CU; tw = np.where(den > .02, (ambient_C + r["R_ha"] * other + r["R_fe"] * pfe + s * (1 - 20 * ALPHA_CU)) / np.maximum(den, .02), 1e4)
        P = f * (1 + ALPHA_CU * (np.minimum(tw, 1000) - 20)); th = np.minimum(ambient_C + r["R_ha"] * (P + other), 900.); tm = np.minimum(th + r["R_mag_cu"] * P + r["R_mag_fe"] * pfe + r["R_mag_gear"] * pg, 200.)
    re = c["ratio"]; r.update(loss_per_Nm2=1 / (c["kM20"] * re) ** 2, tau_sat=c["sat_T"] * re, sat_n=c["sat_n"], P_board=c["board_W"], fet=fet, P_walk_W=P, P_iron_walk_W=pfe, P_gear_walk_W=pg, P_other_walk_W=other, T_walk_cu_C=tw, T_walk_hot_C=tw + r["beta"] * P, T_walk_house_C=th, T_walk_mag_C=tm, T_walk_gear_C=th + r["R_gear"] * pg)
    if walk.get("parts"):                                                          # ripple of the burst once a period on top of the mean: two-node winding, periodic
        b, Tp = walk["burst_s"], walk["period_s"]; tc = r["R_wh"] * r["C_w"]; k = (1 + ALPHA_CU * (np.minimum(tw, 1000) - 20)) / (1 + ALPHA_BR * (tm - 20)) ** 2; dP = (bits[-1] - bits[0]) * k
        r["T_shift_peak_C"] = tw + (r["R_wh"] + r["beta"]) * (bits[0] * k - P) + r["beta"] * P + (r["R_wh"] + r["beta"]) * dP * (1 - np.exp(-b / tc)) / (1 - np.exp(-Tp / tc))
    # hold times at the peak: the full network, solved exactly for every row (see exact_time), from the walking-warm state of that row
    still = reduce(c, np.repeat((ambient_C + .75 * (lim - ambient_C) * np.ones(B))[:, None], N, 1), ambient_C, 0., 0., STILL); still.pop("_g")
    for k in ("R_wh", "R_ha", "C_w", "C_h", "beta"): r[k + "_still"] = still[k]
    T0, g0 = steady(c, p20, pfe, pg, ambient_C, w, va, 10); runs = np.isfinite(T0).all(1) & (hottest(T0) < 400.); T0 = np.where(runs[:, None], T0, 400.)      # walking itself: the full network, a machine that runs away reads 400 C
    tw, th, tm = mean_copper(T0, g0), T0[:, 7], T0[:, 5]; r.update(T_walk_cu_C=tw, T_walk_hot_C=hottest(T0), T_walk_house_C=th, T_walk_mag_C=tm, T_walk_gear_C=np.maximum(T0[:, 6], T0[:, 10])); pk = full(peak_Nm); wp = .001; v8 = 8.
    cu = lambda speed: copper20(c, joint_to_loss(c, pk[:, None], np.full((B, 1), -speed))[0])[:, 0]; Tm8, wm8, pg8 = joint_to_loss(c, pk[:, None], np.full((B, 1), -v8))
    r["hold_still_s"], r["switch_still_s"] = exact_time(c, cu(0.), STILL, T0, ambient_C, lim, switch_limit=float(c["switch_limit_C"][0])); r["hold_rock_s"], _ = exact_time(c, cu(0.), EVEN, T0, ambient_C, lim)
    r["hold_peak_s"], r["switch_s"] = exact_time(c, copper20(c, Tm8)[:, 0], EVEN, T0, ambient_C, lim, switch_limit=float(c["switch_limit_C"][0]), p_fe=iron(c, wm8)[:, 0], p_gear=pg8[:, 0], w_rotor=wm8[:, 0]); r["hold_first_s"] = np.minimum(np.minimum(r["hold_peak_s"], r["switch_s"]), np.minimum(r["hold_still_s"], r["switch_still_s"]))
    # the page's small model is tied to those two times: C_w so that even phases agree at the peak, C_d so that a dead-still hold does
    r["C_d"] = r["C_w"].copy(); fit = np.isfinite(r["hold_rock_s"]) & np.isfinite(r["hold_still_s"]) & (r["hold_still_s"] > .02)
    for key, share, goal in (("C_w", 1 / 3, r["hold_rock_s"]), ("C_d", 2 / 3, r["hold_still_s"])):
        for _ in range(tie):
            t_ = phase_time(r, pk, share, tw, th, ambient_C, lim, 4000.); ok_ = fit & np.isfinite(t_) & np.isfinite(goal); k = np.where(ok_, np.where(ok_, goal, 1.) / np.where(ok_ & (t_ > 0), t_, 1.), 1.); far = goal > 4 * r["R_wh"] * r["C_w"]; k = np.clip(k ** (1. if key == "C_w" else 1.6), .4, 2.5)
            r["C_h"] = r["C_h"] * np.where(far & (key == "C_w"), k, 1.); r[key] = np.clip(r[key] * np.where(far, 1., k), .2 * r["copper_g"] * .385, 6 * r["copper_g"] * .385)
    r["continuous_Nm"] = _steady_torque(dict(r, R_ha=still["R_ha"], R_wh=still["R_wh"], beta=still["beta"]), ambient_C, lim)
    return {k: v for k, v in r.items()}

def _steady_torque(p, Ta, lim):
    """Standing still for ever, copper limit only: Thot = lim, saturation by a few fixed-point steps."""
    x = p["beta"] + p["R_wh"] + p["R_ha"] * (1 + p["fet"] / 1.4); P = np.maximum(lim - Ta - p["R_ha"] * p["P_board"], 0) / x; Tw = lim - p["beta"] * P; Th = Ta + p["R_ha"] * (P + p["P_board"]); q = P / (1 + ALPHA_CU * (Tw - 20)) * (1 + ALPHA_BR * (Th - 20)) ** 2 / p["loss_per_Nm2"]
    t = np.sqrt(q)
    for _ in range(12): t = np.sqrt(q) / (1 + (t / p["tau_sat"]) ** p["sat_n"])
    return t

# ---------------------------------------------------------------- a bare frameless motor as its data sheet mounts it
def bare_motor(motor, em, mount, winding_C=155., ambient_C=25., speed_rad_s=0., hot=False, thermal=None, phases=EVEN):
    """Continuous shaft torque of a frameless motor at a stated winding temperature, with the data sheet's mounting. mount is
      {"kind": "plate", "plate_m": [a, b, t], "housing_len_mm": L, "housing_wall_mm": w, "emissivity": e}   aluminium plate and tube in still air
      {"kind": "R", "K_per_W": x}  case to air      {"kind": "fixed", "case_C": x}  case held.
    Stator network as in `assemble` (slots, teeth, yoke, fit, end turns, air gap); rotor heat path only through the gap and the end space."""
    d = dict(motor=motor, em=em, thermal=dict(COAT, **(thermal or {}), board_W=0., R_phase_fet_frac=0.)); c = columns([d]); T = np.full((1, N), (winding_C + ambient_C) / 2); w = abs(speed_rad_s); case = (winding_C + ambient_C) / 2; mm = 1e-3
    for _ in range(12):
        fA, sA = phases; G, _, _, g = assemble(c, T, ambient_C, max(w, 1e-3), 0., fA); ids = [0, 1, 2, 3, 4, 5, 12, 13, 14, 15]; G = G[0]; A = -G[np.ix_(ids, ids)]; A[np.arange(10), np.arange(10)] += G[np.ix_(ids, ids)].sum(1) + G[ids, 7]; e = float(g["m_end"][0] / (g["m_end"] + g["m_slot"])[0]); share = np.array([(1 - e) / 2, (1 - e) / 2, e])
        if mount["kind"] == "fixed": case = mount["case_C"]; Gair = np.inf
        elif mount["kind"] == "R": Gair = 1 / mount["K_per_W"]
        else:
            a, b, t = mount["plate_m"]; D = (max(motor["stator_od_mm"], motor["rotor_od_mm"]) + 2 * mount.get("housing_wall_mm", 6.)) * mm; L = mount.get("housing_len_mm", motor["stack_mm"] + 20) * mm; ep = mount.get("emissivity", .2)
            h = h_plate(b, case, ambient_C, ep); ro = math.sqrt(a * b / math.pi); mr = math.sqrt(2 * h / (150. * t)); eta = 1 / (1 + (mr * (ro - D / 2)) ** 2 / 3 * math.sqrt(2 * ro / D)); Gair = h * (2 * a * b - math.pi / 4 * D**2) * eta + h_outside(D, case, ambient_C, 0., ep) * math.pi * D * L
        pfe = float(iron(c, np.array([[w]]))[0, 0]); q = np.zeros(10); t = float(g["m_teeth"][0] / (g["m_teeth"] + g["m_yoke"])[0]); q[3], q[9], q[4], q[5] = .9 * t * pfe * fA, .9 * t * pfe * (1 - fA), .9 * (1 - t) * pfe, .1 * pfe
        u = np.zeros(10); u[:3] = share * sA; u[6:9] = share * (1 - sA); X = np.linalg.solve(A, np.stack([u, q], 1)); ref = (lambda x: max(x[0], x[2])) if hot else (lambda x: (1 - e) * (x[0] + x[1]) / 2 + e * x[2]); R1, dT = ref(X[:, 0]), ref(X[:, 1])
        P = (winding_C - case - dT) / R1 if mount["kind"] == "fixed" else (winding_C - ambient_C - dT - pfe / Gair) / (R1 + 1 / Gair)
        P = max(P, 0.); case = case if mount["kind"] == "fixed" else ambient_C + (P + pfe) / Gair; T = np.full((1, N), float(case)); T[0, ids] = case + X[:, 0] * P + X[:, 1]
    mean = float(mean_copper(T, {k: np.ravel(g[k])[0] for k in ("m_end", "m_slot")})[0]); q20 = P / (1 + ALPHA_CU * (mean - 20)) * (1 + ALPHA_BR * (T[0, 5] - 20)) ** 2; lo, hi = 0., 1000.
    for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if copper20(c, np.array([[m]]))[0, 0] < q20 else (lo, m)
    return dict(torque_Nm=lo, P_copper_W=P, R_winding_case=R1, R_winding_ambient=(winding_C - ambient_C) / max(P + pfe, 1e-9), case_C=float(case), magnet_C=float(T[0, 5]), P_iron_W=pfe, C_winding_J_per_K=float((g["m_end"] + g["m_slot"])[0] * CP["cu"]) * fA / sA)
