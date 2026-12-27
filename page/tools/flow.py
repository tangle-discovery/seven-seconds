"""python page/tools/flow.py   ->  page/data/flow.json: the current, the force and the heat, station by station, through the dense machine.
Another machine:  DENSE_DESIGN=machines/NAME/design python page/tools/flow.py   ->  page/data/flow_NAME.json (its parts are read from dense/out_NAME).

No number is typed here. Places come from dense/lay.py, dense/sub/winding.py (the real routes of the links) and the meshes in dense/out/*/manifest.json. Quantities come from
knee/gear.py, knee/em.py, knee/thermal.py, knee/structure.py and the result files named beside each station; the page moves them with the load by the tables written here.
A station whose number is not in the repository says "not on file" and shows none.

The state a visitor sees: the knee carries a load and creeps, a fraction of a degree a second, so everything on the screen runs at its true speed.
One turn of the current takes about one degree of knee. The three phases share the heat (knee.thermal EVEN), friction of the gears counts in full."""
import json, math, os, pathlib, sys, time
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "dense"), str(ROOT / "dense/sub"), str(ROOT / "cad"), str(ROOT)]
from lay import L, A, LEG, PORT, DESIGN, OUT, R_EAR, R_SHANK
from knee import em, gear, thermal
HOME = DESIGN == ROOT / "design"; BASE = ROOT if HOME else DESIGN.parent
K, SPEC = json.loads((DESIGN / "knee.json").read_text()), json.loads((DESIGN / "spec.json").read_text())
m, G, s1, s2 = K["motor"], K["gear"], K["gear"].get("stage1"), K["gear"]["stage2"]
PEAK, VOLT = float(SPEC["peak_torque_Nm"]), float(SPEC["bus_V"]); pi, cos, sin = math.pi, math.cos, math.sin
def read(rel):
    """a result file of this machine, or None: another machine only has what lies beside its own design"""
    f = BASE / rel; return json.loads(f.read_text()) if f.exists() else None

# ------------------------------------------------------------ the parts, and where they stand
SUBS = {p.name: json.loads((p / "manifest.json").read_text())["parts"] for p in sorted(OUT.iterdir()) if (p / "manifest.json").exists()}
def rows(name):
    sub, k = name.split("."); star = k.endswith("*"); k = k.rstrip("*"); return [p for p in SUBS.get(sub, []) if any(n.startswith(k) if star else n == k for n in (p["kind"], p["name"]))]
_mesh = {}
def points(sub, p):
    f = OUT / sub / p["mesh"]
    if f not in _mesh:
        try: _mesh[f] = np.load(f)["V"].astype(float)
        except (OSError, ValueError, EOFError):                    # a builder is writing this part just now: begin again in a while, with its new list
            n = int(os.environ.get("FLOW_AGAIN", 0))
            if n > 8: raise
            print(f"  {f.name} is being built, again in 10 s", flush=True); time.sleep(10); os.environ["FLOW_AGAIN"] = str(n + 1); os.execv(sys.executable, [sys.executable, *sys.argv])
    return _mesh[f]
def centres(name):
    """middle of every piece of a kind, home place in mm"""
    out = []; sub = name.split(".")[0]
    for p in rows(name):
        V = points(sub, p); c = (V.min(0) + V.max(0)) / 2
        for q in p["places"]: q = np.array(q, float).reshape(4, 4); out.append(q[:3, :3] @ c + q[:3, 3])
    return np.array(out).reshape(-1, 3)
def near(name, p, w=(1, 1, 1)):
    c = centres(name); return c[int((((c - np.array(p)) * w) ** 2).sum(1).argmin())] if len(c) else np.array(p, float)
pol = lambda r, a, z: np.array([r * cos(a), r * sin(a), z])

# ------------------------------------------------------------ the models, once
t0 = time.time(); ev = gear.evaluate(G, PEAK); ratio = float(G["ratio"]); W_PEAK = float(SPEC["speed_at_peak_rad_s"])
mm_ = em.motor_map(m); one = em.motor_map(dict(m, turns=1, parallel=1)); turns, par, strands = m["turns"], m.get("parallel", 1), m["strands"]
from knee import actuator, motion
o = actuator.overhead(m, G, SPEC)
D = dict(K, od_mm=SPEC["od_mm"], length_mm=SPEC["length_mm"], em={k: float(mm_[k]) for k in thermal.EM_KEYS if k in mm_}, gear=dict(G, eta=1 / (1 + ev["loss_coeff"]), drag_Nm=ev["drag_out_Nm"]), gear_g=ev["mass_total_g"],
         housing_g=sum(o[k] for k in ("motor_housing", "front_housing", "rear_cover", "output_flange")), board_g=o["board"], _from={"flow": "the same sources as knee.thermal.load"})
AIR = float(SPEC["ambient_C"]); walk = thermal.run(D, motion.duty("robot"), AIR, 2.0); START = walk["end"]; c = thermal.columns([D]); NODES = thermal.NODES; IX = thermal.IX; print(f"  models {time.time() - t0:.0f} s")
CREEP = 0.25                                                       # degrees of knee a second: chosen for the eye, one turn of the current in about four seconds
T = np.linspace(0, PEAK, 15); Tm = np.array([float(gear.motor_torque(ev, x, 1.0)) for x in T])                          # full friction, working against the load
NI = np.interp(Tm, one["curve_T80_Nm"], one["curve_NI"], left=0); NI = np.where(Tm < one["curve_T80_Nm"][0], Tm / one["curve_T80_Nm"][0] * one["curve_NI"][0], NI); I = NI * par / turns
cu20 = thermal.copper20(c, Tm[None])[0]; hot = lambda C_, Cm: (1 + thermal.ALPHA_CU * (C_ - 20)) / (1 + thermal.ALPHA_BR * (Cm - 20)) ** 2
warm = hot(float(thermal.mean_copper(START, {k: v[0] for k, v in thermal.geometry(c).items() if k in ("m_end", "m_slot")})), START[5]); Pcu = cu20 * warm; fet = float(c["R_phase_fet_frac"][0]); Pfet = cu20 * fet * hot(20., START[5]); Pboard = float(c["board_W"][0])
creep = math.radians(CREEP); Ploss_gear = ev["drag_out_Nm"] + ev["loss_coeff"] * T; Pin = Pcu + Pfet + Pboard + (T + Ploss_gear) * creep; bus = Pin / VOLT
wm = W_PEAK * ratio; fe = float(thermal.iron(c, np.array([[wm]]))[0, 0]); bus_fast = ((T + Ploss_gear) * W_PEAK + fe + Pcu + Pfet + Pboard) / VOLT
As = pi / 4 * m["strand_mm"] ** 2; Jmm = I / par / strands / As; NQ = 8.49e28 * 1.602e-19                         # free electrons in copper, one an atom (8960 kg/m3, 63.5 g/mol): coulombs in a cubic metre
drift = lambda amps, mm2: np.asarray(amps) / (mm2 * 1e-6) / NQ * 1000                                          # mm/s
r0 = lambda x, n=4: [float(f"{v:.{n}g}") for v in np.atleast_1d(np.asarray(x, float))]
r_gap = (m["stator_id_mm"] + m["rotor_od_mm"]) / 4; i2 = 1 + s2["z_ring"] / s2["z_sun"]; i1 = 1 + s1["z_ring"] / s1["z_sun"] if s1 else 1.
def stage(tag, key): return np.array([gear.evaluate(G, max(x, 1e-3))[tag][key] for x in T])
Ft1, Fp1 = (stage("stage1", k) for k in ("Ft_N", "Fpin_N")) if s1 else (None, None); Ft2, Fp2 = (stage("stage2", k) for k in ("Ft_N", "Fpin_N"))
loss2 = gear._stage_eval(s2, PEAK, G["material"], G["sun_bore_mm"] + (2. if s1 else 0.), True, "s2", guided=G.get("ring_guided", True))[2]; Tc1 = T / i2 * (1 + loss2)                    # as knee.gear._ev_planetary: the second stage's own loss is carried by the first
Rring2 = T * s2["z_ring"] / (s2["z_sun"] + s2["z_ring"]); Rs2 = T - Rring2; Rring1 = Rs2 * s1["z_ring"] / (s1["z_sun"] + s1["z_ring"]) if s1 else 0 * T; Rmot = Rs2 - Rring1
TAB = {}
def tab(name, y, what, status="computed", src=""): TAB[name] = dict(y=r0(y), what=what, status=status, **{"from": src}); return name
from knee import bearing
def bearing_load():
    if not HOME: return None
    return bearing.knee_loads(K)["hard"]["flat"]
plug, sw, sur, res, buy = read("analysis/assembly/plug.json"), read("analysis/assembly/switches.json"), read("analysis/assembly/surge.json"), read("analysis/assembly/resin.json"), read("analysis/buyable.json")

# ------------------------------------------------------------ writing a path
NOT = "not on file"
class Path:
    def __init__(s, key, word, colour, unit): s.key, s.word, s.colour, s.unit, s.legs, s.stations = key, word, colour, unit, [], []
    def leg(s): s.legs.append([]); return s
    def to(s, *P, f="still", home=None):
        """points in the drawing's frame; f = what they turn with"""
        for p in P: s.legs[-1].append([*np.round(np.asarray(p, float)[:3], 2).tolist(), f])
        return s
    def stop(s, id, name, parts, words, num=None, unit="", second=None, second_unit="", status="computed", src="", view=None, digits=None, bare=None, **more):
        """a station at the last point. parts: kinds that light up, first the one the words stand by. num: a table's name, a number, or dict(node=...) / dict(link=...) for the live heat model"""
        have = [p for p in parts if rows(p)]
        if not have: print(f"  {s.key}.{id}: no part of {parts} in {OUT.name}, left out"); return s
        gone = [p for p in parts if p not in have]; gone and print(f"  {s.key}.{id}: not in this machine: {gone}")
        n = len(words.split()) + max(0, len(second_unit.split()) - 1)
        if n > 12: raise SystemExit(f"{s.key}.{id}: {n} words: {words} / {second_unit}")
        if num is None: status, src, words = NOT, "", bare or words
        words = words if HOME else words.replace("knee", "joint")
        s.stations.append(dict(id=id, name=name, parts=have, leg=len(s.legs) - 1, at=len(s.legs[-1]) - 1, num=num, unit=unit, second=second, second_unit=second_unit, status=status, words=words, **{"from": src}, view=view, **({"digits": digits} if digits is not None else {}), **more)); return s
    def json(s): return dict(word=s.word, colour=s.colour, legs=s.legs, stations=s.stations)
view = lambda az, el, dist, cut=None, mid=0.: dict(az=round(az, 3), el=round(el, 3), dist=dist, cut=cut, mid=mid)                     # az 0 looks from the output side, pi from the rear, pi/2 from the front of the robot. cut = [yaw, tip, distance from the middle of the machine]; mid 0..1 = how far the look moves from the station toward the axis
REAR = pi; zc = 30.0; back = lambda z: [round(pi, 4), 0.0, round(zc - z, 2)]                                        # cut away all that lies behind the height z
side = [round(pi / 2, 4), 0.0, 0.0]                                                                                 # cut away the front half

# ------------------------------------------------------------ 1. the current
C_ = Path("current", "the current", [1.0, .46, .10], "A")
zp0, zp1 = L.z_pcb0, L.z_pcb1; ap = A["plugs"][0]; PH = __import__("parts").phases(L); Q = L.Q; E = "knee/em.py motor_map, knee/gear.py motor_torque"
sw_ = centres("board.bridge_switch"); sw_ = sw_[np.argsort(np.arctan2(sw_[:, 1], sw_[:, 0]))] if len(sw_) else sw_
def supply():
    """middle line of the red cable that comes to the first plug, read off its mesh"""
    best = None
    for p in rows("wiring.bus_supply"):
        V = points("wiring", p); g = np.linspace(V[:, 1].min() + .4, V[:, 1].max() - .4, 12); P = np.array([V[np.abs(V[:, 1] - y) < 1.2].mean(0) for y in g if (np.abs(V[:, 1] - y) < 1.2).any()])
        if best is None or P[-1, 0] < best[-1, 0]: best = P
    return best if best is not None else np.array([pol(52, ap, 4.7), pol(44, ap, 4.7)])
def ret():
    best = None
    for p in rows("wiring.bus_return"):
        V = points("wiring", p); g = np.linspace(V[:, 1].min() + .4, V[:, 1].max() - .4, 12); P = np.array([V[np.abs(V[:, 1] - y) < 1.2].mean(0) for y in g if (np.abs(V[:, 1] - y) < 1.2).any()])
        if best is None or P[-1, 0] < best[-1, 0]: best = P
    return best if best is not None else np.array([pol(52, ap, 4.7), pol(44, ap, 4.7)])
import winding as WD
leads = A["motor_leads"]; legU = sw_[len(sw_) // 3:2 * len(sw_) // 3] if len(sw_) >= 6 else sw_; legV = sw_[2 * len(sw_) // 3:] if len(sw_) >= 6 else sw_
def coil(i, up=True, loops=1):
    """round tooth i, rear start, out on one flank and back on the other"""
    a = 2 * pi * i / Q; e = np.array([cos(a), sin(a), 0]); t = np.array([-sin(a), cos(a), 0]); r = (L.cx1 + L.cx2) / 2; y = (L.cy0 + (L.cy1 + L.cy2) / 2) / 2; h = .55 * L.he; z0, z1 = L.z_st0, L.z_st1; q = []
    for k in range(loops):
        d = r + (k - (loops - 1) / 2) * 1.6; q += [e * d + t * y * u + np.array([0, 0, z]) for u, z in ((-1, z0 - .2 * h), (-1, (z0 + z1) / 2), (-1, z1 + .3 * h), (-.55, z1 + h), (.55, z1 + h), (1, z1 + .3 * h), (1, (z0 + z1) / 2), (1, z0 - .2 * h), (.55, z0 - h), (-.55, z0 - h))]
    q = q[:-1]; return q if up else q[::-1]
def route(kind, phase, coil_no):
    """middle line of a link of the drawing that touches coil number coil_no, starting at that coil"""
    for n, k, keys, j in WD.runs():
        if n != phase or k != kind: continue
        f = [((x[0] - WD.OFF) / WD.TD + .5) % Q for x in (keys[0], keys[-1])]
        for end, v in enumerate(f):
            if abs(v - coil_no) < .05: P = WD.ribbon(keys)[0]; P = P[::-1] if end else P; return list(P[::max(1, len(P) // 26)]) + [P[-1]]
    return []
def next_link(i, j):
    a = [2 * pi * x / Q for x in (i, j)]; return [pol(WD.RO, a[0] + (a[1] - a[0]) * f, WD.ZS) for f in (.15, .5, .85)]
groups = [[i, (i + 1) % Q] for i in range(Q) if PH[i] == PH[(i + 1) % Q] and PH[i - 1] != PH[i]]; real = bool(WD.HARNESS)
C_.leg(); S0 = supply(); far = S0 if S0[0, 1] < S0[-1, 1] else S0[::-1]; pin = near("board.bus_plug_pins", pol(33, ap, 6))
C_.to(*far[:-1], far[-1]).to(pol(PORT["plug_mouth"][0]["r"] + 1.5, ap, 4.7))
two = pol(L.r_board - 4, ap, 4.7)
C_.stop("plug", "Battery plug", ["wiring.plug_body", "board.bus_plug", "board.bus_plug_pins", "wiring.bus_supply", "wiring.bus_return", "wiring.power_pin", "wiring.power_socket"], "from the battery. The coils carry far more", tab("bus_A", bus, "battery current while the knee creeps: copper, bridge, board and the slow lift, over the bus voltage", src="knee/thermal.py losses over design/spec.json bus_V"), "A",
        tab("plug_W", bus ** 2 * 2 * plug["inputs"]["contact_mOhm"]["value"] / 1000, "two contacts at the most the maker's sheet allows", src="analysis/assembly/plug.json contact_mOhm") if plug else None, "W lost here", src="knee/thermal.py losses, design/spec.json bus_V", view=view(REAR - .35, .25, 230), digits=1, fast=tab("bus_fast_A", bus_fast, f"battery current at {W_PEAK:g} rad/s, copper as warm as after the walk", src="knee/thermal.py losses, design/spec.json"), speed="v_bus")
C_.to(pin, pin * [.8, .8, 1] + [0, 0, 1.5])
u_hi, u_lo = (legU[0], legU[1]) if len(legU) > 1 else (pol(25, pi / 2, 6.9),) * 2; v_lo = legV[1] if len(legV) > 1 else u_lo; cap = near("board.bus_capacitor", pol(33, math.atan2(u_hi[1], u_hi[0]), 6.5))
aP = math.atan2(pin[1], pin[0]); aU = math.atan2(u_hi[1], u_hi[0]) + 2 * pi * 0; aP = aP if aP > 0 else aP + 2 * pi; zpl = (zp0 + zp1) / 2; way = [pol(27.5 if k else 26, aP + (aU + 2 * pi - aP) * k / 9, zpl) for k in range(1, 9)]            # round the board's outside, past the plug that goes on, to the switches
C_.to(*way[:4]).stop("bus", "Supply plane", ["board.plane_3_supply", "board.plated_hole"], "Copper planes in the board take it round to the switches", VOLT, "V", status="chosen", src="design/spec.json bus_V", view=view(REAR, .1, 170, back(zp0 - .2), mid=0.55), speed="v_bus")
C_.to(*way[4:], cap + [0, 0, .6]).stop("caps", "Capacitors", ["board.bus_capacitor", "board.bus_capacitor_ends"], "of ripple at full push. The switches gulp, these fill in", sur["ripple_at_the_peak_V"]["by the curve, 48 V"] if sur else None, "V", status="computed", src="analysis/assembly/surge.json ripple_at_the_peak_V", bare="The switches gulp. These fill the gaps", view=view(REAR, .12, 120, back(zp0 - 4), mid=0.45), speed="v_bus", count=len(centres("board.bus_capacitor")))
C_.to(u_hi).stop("switch", "Bridge switches", ["board.bridge_switch", "board.bridge_switch_leads"], f"of heat. {len(sw_)} switches chop it into three currents", tab("bridge_W", Pfet, "all switches, edges and board copper together", src="knee/thermal.py bridge, analysis/assembly/switches.json"), "W", src="knee/thermal.py bridge(), analysis/assembly/switches.json", view=view(REAR, .1, 95, back(zp0 - 4), mid=0.35), wave="U", digits=1, speed="v_lead")
sh = near("board.shunt", (u_hi + u_lo) / 2); leadU = near("winding.lead_end", pol(PORT["phase_leads"]["r"], leads[1], 7.5) + [2, 0, 0])
if rows("board.shunt"): C_.to(sh).stop("shunt", "Shunt", ["board.shunt", "board.shunt_ends"], "cross half a milliohm. So the knee knows its torque", tab("phase_A", I, "crest of the current in one phase", src=E), "A", src=E, view=view(REAR, .1, 80, back(zp0 - 4), mid=0.3), wave="U", digits=0, speed="v_lead")
C_.to(leadU * [.9, .9, 1], leadU).stop("lead", "Phase lead", ["winding.lead_end", "winding.phase_lead_wire", "winding.lead_sleeve", "board.lead_solder"], f"in phase U, up through the bulkhead on {par * strands} wires", "phase_A", "A", tab("J_Amm2", Jmm, "crest, in one wire of the coil", src=E + ", design/knee.json strands"), "A/mm²", src=E, view=view(REAR + .25, .3, 85, back(L.z_bh0 + .1), mid=0.4), wave="U", digits=0, speed="v_coil")
ends = dict(U=0, V=1, W=2)
if real:                                                           # the drawing's own way: lead U, coil 7, 6, the long link, 0, 1, star point, and out by V: 3, 2, link, 8, 9, lead V
    a, b, c2, d = 7, 6, 0, 1; q = route("lead", "U", a)[::-1]; C_.to(leadU + [0, 0, 1.6], *q)
    C_.to(*coil(a, False)); C_.to(*next_link(a, b), *coil(b)); j = route("jump", "U", b); C_.to(*j[:len(j) // 2]).stop("ring", "Ring of joints", ["winding.link_jump_wire", "winding.joint_braze", "winding.link_next_wire", "winding.link_sleeve", "winding.joint_sleeve"], f"in each path. {len(centres('winding.joint_braze'))} brazed laps join {Q} coils", tab("coil_A", I / par, "crest in one coil", src=E), "A", src=E, view=view(REAR - .2, .22, 150, back(L.z_bh1 + .1), mid=.6), wave="U", digits=0, speed="v_coil")
    C_.to(*j[len(j) // 2:]); k = coil(c2, False); C_.to(*k[:3])
    C_.stop("coil", "The coils that work now", ["winding.coil_wire_*"], "on each tooth. Amber: field out. Blue: field in", tab("NI", NI, "ampere-turns on a tooth at the crest", src=E), "A·turns", tab("copper_W", Pcu, "all copper, as warm as after the walk", src="knee/thermal.py copper20"), "W in the copper", src=E, view=view(REAR - .12, .16, 205, back(L.z_st0 + 2.5), mid=.92), wave="U", digits=0, coils=True, speed="v_coil")
    C_.to(*k[3:], *next_link(c2, d), *coil(d)); st = route("star", "U", d); C_.to(*st)
    C_.stop("star", "Star point", ["winding.star_strip", "winding.star_braze", "winding.star_wire_ends", "winding.star_tape", "winding.star_tail_wire"], "Three currents meet here and add up to nothing", 0, "A", status="computed", src="Kirchhoff's law at a star without a neutral wire (design/knee.json connection)", view=view(REAR + .15, .2, 75, back(L.z_bh1 + .1), mid=0.3), digits=0, speed="v_coil", after="V")
    a, b, c2, d = 3, 2, 8, 9; C_.to(*route("star", "V", a)[::-1], *coil(a, False), *next_link(a, b), *coil(b), *route("jump", "V", b), *coil(c2, False), *next_link(c2, d), *coil(d), *route("lead", "V", d))
else:                                                              # a machine whose links are not drawn yet: along the ring from group to group of one phase
    mine = [g for g in groups if PH[g[0]] == 0][:max(1, len([g for g in groups if PH[g[0]] == 0]) // par)]; other = [g for g in groups if PH[g[0]] == 1][:len(mine)]; seen = False; C_.to(leadU + [0, 0, 1.6], leadU + [0, 0, 3.])
    for g in mine:
        for i in g:
            C_.to(*coil(i));
            if not seen: seen = True; C_.stop("coil", "The coils that work now", ["winding.coil_wire_*"], "on each tooth. Amber: field out. Blue: field in", tab("NI", NI, "ampere-turns on a tooth at the crest", src=E), "A·turns", tab("copper_W", Pcu, "all copper, as warm as after the walk", src="knee/thermal.py copper20"), "W in the copper", src=E, view=view(REAR - .1, .12, 125, back(L.z_st0 + 2.5)), wave="U", digits=0, coils=True, speed="v_coil")
    for g in other: [C_.to(*coil(i)) for i in g]
leadV = near("winding.lead_end", pol(PORT["phase_leads"]["r"], leads[-1], 7.5)); C_.to(leadV + [0, 0, 1.6], leadV, leadV * [.9, .9, 1], v_lo)
C_.stop("low", "And back", ["board.bridge_switch", "board.lead_solder", "board.plane_5_ground"], "back by phase V, through a lower switch, to ground", "phase_A", "A", src=E, view=view(REAR + .15, .1, 95, back(zp0 - 4), mid=0.35), wave="V", digits=0, speed="v_bus", after="")
aV = math.atan2(v_lo[1], v_lo[0]); pin2 = pin + pol(1.6, ap + pi / 2, 1.0) * [1, 1, 0]; B0 = ret(); B0 = B0 if B0[0, 1] < B0[-1, 1] else B0[::-1]
C_.to(*[pol(22, aV + (aP - aV) * k / 7, zpl + .3) for k in range(1, 7)], pin2, pol(PORT["plug_mouth"][0]["r"] + 1.5, ap, 4.7) + pol(1.6, ap + pi / 2, 0), *B0[::-1])
C_.stop("home", "To the battery", ["wiring.bus_return", "wiring.plug_body", "wiring.ground_wire"], f"if the knee moved at {W_PEAK:g} rad/s under the same load", "bus_fast_A", "A", src="knee/thermal.py losses, design/spec.json speed_at_peak_rad_s", view=view(REAR - .5, .3, 260), digits=0, speed="v_bus")
wire = next((w for w in (buy or {}).get("wires", []) if w.get("id") == "bus_wire"), {}); awg = next((int(x) for x in wire.get("part", "").replace(",", " ").split() if x.isdigit()), None); Abus = pi / 4 * (.127 * 92 ** ((36 - awg) / 39)) ** 2 if awg else None
tab("v_coil", drift(I / par / strands, As), "speed of the electrons in a coil wire at the crest, mm/s", src="current density over the charge of the free electrons in copper"); tab("v_bus", drift(bus, Abus) if Abus else 0 * T, f"the same in the battery cable ({wire.get('part', NOT)})", src="analysis/buyable.json bus_wire" if Abus else NOT); tab("v_lead", drift(I / par / strands, As), "taken as in the wires: the board's copper sections are not on file", "assumed")

# ------------------------------------------------------------ 2. the force: up the section x = 0, where a planet of each stage stands at the top (the thigh's side)
DRIVE = {'magnets': 'motor_Nm', 'sun1': 'motor_Nm', 'planet1': 'motor_Nm', 'carrier1': 'c1_Nm', 'sun2': 'c1_Nm', 'needles': 'c1_Nm', 'carrier2': 'out_Nm', 'bearing': 'out_Nm', 'flange': 'out_Nm', 'shin': 'out_Nm', 'stator': 'still_Nm', 'glue': 'still_Nm', 'joint': 'joint_Nm', 'ring2': 'ring2_Nm', 'lugs': 'ring2_Nm', 'ears': 'out_Nm', 'thigh': 'out_Nm'}                  # the torque that passes each station
F_ = Path("force", "the force", [.98, .80, .30], "N·m"); r1, r2 = (1 + s1["z_ring"] / s1["z_sun"]) if s1 else 1., i2; UP = -pi / 2
def off_top(b): f = lambda n: abs((n + 60) % 120 - 60); return f(270 - math.degrees(b) ) ** 2 + (f(270 - math.degrees(b * r2)) ** 2 if s1 else 0)      # planets stand at 0, 120, 240 degrees at home
bends = np.radians(np.arange(12, 75, .25)); BEND = float(bends[int(np.argmin([off_top(b) for b in bends]))]); turn = dict(still=0., motor=BEND * r1 * r2, middle=BEND * r2, knee=BEND)
def home(p, f): a = -turn[f]; x, y, z = p; return np.array([x * cos(a) - y * sin(a), x * sin(a) + y * cos(a), z])       # where a point that now stands at p sits in the drawing
top = lambda r, z, f="still": home((0., -r, z), f)
zm, z1m, z2m = (L.z_mag0 + L.z_mag1) / 2, (L.z_p10 + L.z_p11) / 2, (L.z_p20 + L.z_p21) / 2; ps1, ps2 = s1["m_mm"] * s1["z_sun"] / 2, s2["m_mm"] * s2["z_sun"] / 2; pr1, pr2 = s1["m_mm"] * s1["z_ring"] / 2, s2["m_mm"] * s2["z_ring"] / 2; SEC = lambda d, el=.12, az=0.: view(pi / 2 + az, el, d, side); J = "knee/gear.py evaluate"
F_.leg().to(top(r_gap + .1, zm, "motor"), top(L.rro - m["magnet_t_mm"] / 2, zm, "motor"), f="motor")
tab("motor_Nm", Tm, "torque of the motor, friction of the gears in full", src="knee/gear.py motor_torque"); tab("gap_N", Tm / (r_gap / 1000), "pull along the air gap, all round", src="motor torque over the gap's radius")
F_.stop("magnets", "Magnets", ["rotor.magnet", "rotor.magnet_glue"], "The coils drag the magnets. The push starts here", "motor_Nm", "N·m", "gap_N", "N round the gap", src="knee/gear.py motor_torque", view=SEC(150), digits=1)
F_.to(top(L.rri + .6, zm, "motor"), top(L.rri + .3, L.z_web0 + .4, "motor"), top(16, L.z_web0 + .5, "motor"), top(ps1 * .7, L.z_web0 + .5, "motor"), top(ps1 * .8, z1m, "motor"), f="motor")
F_.stop("sun1", "First sun", ["rotor.sun_shaft", "rotor.rotor_cup"], "The whole motor on three small tooth contacts", "motor_Nm", "N·m", tab("Ft1_N", Ft1, "tangential force in each mesh of the first sun", src=J), "N each", src=J, view=SEC(85), digits=1)
F_.to(top(ps1 + .1, z1m, "middle"), top(s1["centre_mm"] - .5, z1m, "middle"), f="middle").stop("planet1", "First planets", ["stage_one.planet", "stage_one.needle"], "on each pin. Planets roll in the ring and pull it", tab("Fp1_N", Fp1, "force on each planet's pin", src=J), "N", src=J, view=SEC(75), digits=0)
F_.to(top(s1["centre_mm"], (L.z_c1f0 + L.z_c1f1) / 2, "middle"), top(ps2 + .5, (L.z_c1f0 + L.z_c1f1) / 2 + .3, "middle"), f="middle"); tab("c1_Nm", Tc1, "the load over the second stage's ratio, with that stage's own tooth and needle loss", src="knee/gear.py _stage_eval")
F_.stop("carrier1", "First carrier", ["stage_one.carrier_front", "stage_one.carrier_rear", "stage_one.pin", "stage_one.pin_cap"], f"{i1:.2f} times slower than the motor, nearly as much stronger", "c1_Nm", "N·m", src="knee/gear.py _stage_eval, design/knee.json teeth", view=SEC(75), digits=1)
F_.to(top(ps2 * .85, z2m, "middle"), f="middle").stop("sun2", "Second sun", ["stage_two.sun2"], "Same torque. Three bigger planets share it", "c1_Nm", "N·m", tab("Ft2_N", Ft2, "tangential force in each mesh of the second sun", src=J), "N each", src=J, view=SEC(80), digits=1)
F_.to(top(ps2 + .1, z2m, "knee"), top(s2["centre_mm"] - s2["m_mm"] * s2["z_planet"] / 4, z2m, "knee"), top(s2["centre_mm"], z2m, "knee"), f="knee")
F_.stop("needles", "Needles and pin", ["stage_two.needle2", "stage_two.pin2", "stage_two.planet2"], f"on each planet, through {ev['stage2']['needles']} needles onto a hollow pin", tab("Fp2_N", Fp2, "force on each pin of the second stage", src=J), "N", src=J, view=SEC(70), digits=0)
F_.to(top(s2["centre_mm"], (L.z_c2f0 + L.z_ob0) / 2, "knee"), top(s2["centre_mm"] + 1.5, L.z_ob0 - .5, "knee"), f="knee"); tab("out_Nm", T, "the load on the knee", "chosen", "the load dial, up to design/spec.json peak_torque_Nm")
F_.stop("carrier2", "Second carrier", ["stage_two.carrier2"], f"{i2:.2f} times slower again. This is the knee's own torque", "out_Nm", "N·m", status="chosen", src="the load dial", view=SEC(80), digits=0)
bl = bearing_load(); F_.to(top(L.obd + .8, (L.z_ob0 + L.z_ob1) / 2, "knee"), f="knee")
F_.stop("bearing", "Crossed roller bearing", ["output.bearing_inner_ring", "output.crossed_roller", "output.bearing_outer_ring", "output.roller_spacer"], "in a hard landing. It carries the body; torque passes by", round(bl["Fr_N"]) if bl else None, "N", src="knee/bearing.py knee_loads, hard landing on a flat foot, sideways part assumed", bare="It carries the body; torque passes by", view=SEC(75), digits=0)
F_.to(top(L.obd - 2, L.z_ob1 + .9, "knee"), top(R_SHANK, (L.z_ob1 + L.z_front) / 2 + .3, "knee"), f="knee"); nd = len(A["shank_dowels"])
F_.stop("flange", "Output flange", ["output.output_flange", "output.shank_dowel", "shin.shank_screw"], f"on each of {nd} dowels, if they carried it alone", tab("dowel_N", T * 1000 / R_SHANK / nd, "load over the dowel circle, shared evenly, no friction counted", src="dense/lay.py R_SHANK, cad/layout.py"), "N", src="load over radius and count, cad/layout.py", view=SEC(110, .2, -.35), digits=0)
hz = (LEG["hub"]["z0"] + LEG["hub"]["z1"]) / 2; ya = LEG["ankle"]["y"]; pz = LEG["shin_plates"][1]
F_.to((0, -10, hz), (0, 0, hz), (0, 25, hz), (0, 50, hz - 1), (0, 70, (pz[0] + pz[1]) / 2 + 4), (0, 95, (pz[0] + pz[1]) / 2), (0, 160, (pz[0] + pz[1]) / 2), (0, 235, (pz[0] + pz[1]) / 2), f="knee")
F_.stop("shin", "Shin", ["shin.shin_hub", "shin.shin_plate_outer", "shin.shin_plate_inner", "shin.arm_screw", "shin.spacer_front"], f"at the ankle, {ya / 1000:.2f} m away", tab("ankle_N", T / (ya / 1000), "load over the distance from knee to ankle", src="dense/lay.py LEG ankle"), "N", src="load over dense/lay.py LEG ankle", view=view(pi / 2 - .45, .1, 560, None), digits=0)
S_ = "motor torque and tooth numbers: knee/structure.py ring_torque, losses left out"; rm_ = (L.rsi + L.ryi) / 2
F_.leg().to(top(L.rsi + .4, zm), top(rm_, zm), top((L.ryi + L.rso) / 2, zm)); tab("still_Nm", Rmot, "what the stator must hold", src=S_); tab("glue_kPa", Rmot / (2 * pi * (L.rso / 1000) ** 2 * m["stack_mm"] / 1000) / 1000, "shear in the glue between stator and housing, spread evenly", src="stator torque over the glue's area")
F_.stop("stator", "And the answer", ["stator_core.sheet", "stator_core.sheet_keyed"], "Every push has an answer. The stator is dragged back", "still_Nm", "N·m", src=S_, view=SEC(130), digits=1)
F_.to(top(L.rso, zm + 1)).stop("glue", "Glue", ["motor_housing.stator_glue_ring", "motor_housing.bare_stator_bore"], "in the glue that holds the stator. Hardly anything", "glue_kPa", "kPa", src="knee/structure.py ring_torque, design/knee.json", view=SEC(75), digits=0)
rw = (L.rso + L.R) / 2; F_.to(top(rw, zm + 5), top(rw, L.z_joint - 3)); nj = len(A["joint"]); ts = Rmot + Rring1; tab("joint_Nm", ts, "stator and first ring together", src=S_)
F_.stop("joint", "Joint screws", ["gear_housing.joint_screw", "motor_housing.motor_housing", "stage_one.ring1", "stage_one.ring1_cup"], "The first ring's answer joins through its cup", "joint_Nm", "N·m", src=S_, view=SEC(80), digits=1)
F_.to(top(L.r_front + .8, L.z_joint + .6)); F_.leg().to(top(pr2 - .2, z2m), top(L.r_ring2 - 1.2, z2m)); tab("ring2_Nm", Rring2, "what the second ring must hold", src=S_)
F_.stop("ring2", "Second ring", ["stage_two.ring2"], f"It must not turn. {s2['z_ring']} teeth hold most of the torque", "ring2_Nm", "N·m", src=S_, view=SEC(85), digits=0)
nl = len(A["lugs"]); rl = (L.r_ring2 + L.r_lug_o) / 2 if hasattr(L, "r_lug_o") else L.r_ring2 + 1; lug_z = (L.z_r20 + L.z_neck0) / 2; F_.to(top(L.r_ring2 - .4, (L.z_neck0 + L.z_neck1) / 2), top(rl + .6, lug_z))
F_.stop("lugs", "Sleeve and lugs", ["stage_two.ring2", "wiring.gauge_grid", "wiring.gauge_carrier", "gear_housing.lug_retainer"], f"on each of {nl} lugs. Gauges read the twisting sleeve", tab("lug_N", Rring2 * 1000 / rl / nl, "second ring's torque on its lugs, shared evenly", src="knee/structure.py lugs"), "N", src="knee/structure.py lugs, even sharing", view=SEC(65), digits=0)
F_.to(top(R_EAR + .5, L.z_joint + 2.4), top(R_EAR, (L.z_joint + L.z_th1) / 2 + .8)); ne = len(A["ears_dowels"])
F_.stop("ears", "Ears", ["gear_housing.gear_housing", "thigh.ear_screw", "gear_housing.thigh_dowel"], f"on each of {ne} dowels, if they held the thigh alone", tab("ear_N", T * 1000 / R_EAR / ne, "whole torque on the dowel circle, shared evenly, no friction counted", src="dense/lay.py R_EAR"), "N", src="load over dense/lay.py R_EAR and count", view=SEC(75), digits=0)
tr, tb = LEG["thigh_ring"], LEG["thigh_box"]; F_.to(top(R_EAR + 2, (tr["z0"] + tr["z1"]) / 2), (0, -52, (tr["z0"] + tr["z1"]) / 2 + 1), (-10, -75, 50), (-20, -110, 44), (-25, -160, 34), (-25, -215, 30))
F_.stop("thigh", "Thigh", ["thigh.thigh_beam"], "The thigh holds what the shin pushes. The loop closes", "out_Nm", "N·m", status="chosen", src="the load dial", view=view(pi / 2 - .4, .1, 560, None), digits=0)

for x in F_.stations: x["drive"] = DRIVE[x["id"]]

# ------------------------------------------------------------ 3. the heat: the network of knee/thermal.py itself, handed to the page
H_ = Path("heat", "the heat", [1.0, .23, .06], "°C"); wc = max(creep * ratio, 1e-3); Gm, Ga, Cn, g = thermal.assemble(c, START[None], AIR, wc, 0.); z0, z1_ = np.zeros(1), np.ones(1); q0, q1 = thermal.heat(c, g, z1_, z0, z0); lim = {k: float(c[f"{k}_limit_C"][0]) for k in ("copper", "board", "switch", "gear", "magnet") if f"{k}_limit_C" in c}
Wc = float(np.mean(np.abs(motion.duty("robot")["speed_rad_s"]))) * ratio; Gw, Gaw, _, gw = thermal.assemble(c, START[None], AIR, Wc, None); lw = walk["loss_W"]; qw0, qw1 = thermal.heat(c, gw, np.array([lw["copper20"]]), np.array([lw["iron"]]), np.array([lw["gear"]]))
def explicit(Tl, limit, dt=.004, tmax=400.):
    """the page's own way of stepping, here to be checked against knee.thermal.hold_time"""
    x = START.copy(); M = Gm[0]; ga = Ga[0]; cap = Cn[0]; p = float(np.interp(Tl, T, cu20)); t = 0.
    while t < tmax:
        f = p / (1 + thermal.ALPHA_BR * (x[5] - 20)) ** 2; h = q0[0] + q1[0] * f * np.where(np.isin(np.arange(len(x)), thermal.CU), 1 + thermal.ALPHA_CU * (x - 20), 1.); x = x + dt / cap * (h + M @ x - M.sum(1) * x + ga * (AIR - x)); t += dt
        if max(x[0], x[2]) >= limit: break
    return t, x
chk = {}
for Tl in (PEAK, .7 * PEAK):
    a = explicit(Tl, lim["copper"])[0]; b = thermal.hold_time(D, Tl, start=START, ambient_C=AIR, speed_rad_s=.2, phases=thermal.EVEN, n=900); chk[f"{Tl:g}"] = dict(page_s=round(a, 2), knee_thermal_s=round(float(b), 2))       # .2 rad/s: the gears' friction counts in full there too
print("  heat check, seconds to the limit while creeping:", chk)
node = lambda n: dict(node=n); link = lambda *ab, air=(): dict(link=[list(x) for x in ab], air=list(air)); src = "knee/thermal.py network, live"
al = min((2 * pi * i / Q for i in range(Q)), key=lambda x: abs((x - 1.5 * pi + pi) % (2 * pi) - pi)); e, tt = np.array([cos(al), sin(al), 0]), np.array([-sin(al), cos(al), 0]); rs = (L.cx1 + L.cx2) / 2 + .6; zcut = zm - 2.5; pt = lambda r, y, z: e * r + tt * y + np.array([0, 0, z]); HC = lambda d, el=.1: view(REAR - .12, el, d, back(zcut + .2)); ym = (L.cy0 + (L.cy1 + L.cy2) / 2) / 2; hot_ = "winding.coil_wire_*"
H_.leg().to(pt(rs, ym + .9, zcut + 6), pt(rs, ym + .5, zcut)).stop("copper", "Hottest copper", [hot_], "in the hottest wire. All of it starts here", node("hot"), "°C", dict(loss="copper"), "W of heat", src=src, view=HC(48), digits=0)
H_.to(pt(rs, (ym + L.cy0) / 2, zcut)).stop("resin", "Slot resin", ["winding.slot_resin", "winding.groove_resin"], "in the resin between the wires", node("slot"), "°C", link(("slot", "teeth"), ("slotB", "teethB"), ("slot", "yoke"), ("slotB", "yoke"), ("slot", "ends"), ("slotB", "ends"), ("slotB", "endsB")), "W pass through", src=src, view=HC(36), digits=0)
H_.to(pt(rs, L.cy0 - .25, zcut), pt(rs, .3, zcut)).stop("tooth", "Tooth", ["stator_core.sheet"], "past paper and glue film, into thin steel sheets", node("teeth"), "°C", link(("slot", "teeth"), ("slotB", "teethB")), "W pass through", src=src, view=HC(36), digits=0)
H_.to(pt(L.ryi - .4, .2, zcut), pt((L.ryi + L.rso) / 2, 1.2, zcut)).stop("yoke", "Back iron", ["stator_core.sheet_keyed", "stator_core.sheet", "stator_core.joint_glue"], "where the teeth meet, behind the coils", node("yoke"), "°C", link(("teeth", "yoke"), ("teethB", "yoke"), ("slot", "yoke"), ("slotB", "yoke")), "W pass through", src=src, view=HC(40), digits=0)
H_.to(pt(L.rso, 1.6, zcut)).stop("glue", "Glue", ["motor_housing.stator_glue_ring"], "through a film thinner than a hair" if c["fit_gap_mm"][0] <= .06 else "through a thin film", link(("yoke", "housing")), "W", src=src, view=HC(34), digits=1)
ez = (L.z_joint + L.z_th1) / 2; H_.to(pt(rw, 1.8, zcut)).to(pt(rw, 1., L.z_st1), pt(rw - .3, 0, ez)); H_.stop("housing", "Housing", ["motor_housing.motor_housing", "gear_housing.gear_housing"], "It soaks up seconds of hard work and warms slowly", node("housing"), "°C", dict(link=[["housing", "thigh"]], air=["housing"]), "W pass on", src=src, view=view(pi / 2 + .5, .15, 170, side), digits=1)
H_.to((0, -44, (tr["z0"] + tr["z1"]) / 2), (0, -56, (tr["z0"] + tr["z1"]) / 2), (-12, -85, 48), (-24, -130, 36), (-25, -170, 30)).stop("thigh", "Thigh", ["thigh.thigh_beam"], "The bolted joint leads into a long cooling fin", node("thigh"), "°C", link(("housing", "thigh")), "W pass through", src=src, view=view(pi / 2 - .5, .1, 480, None), digits=1)
H_.to((-30, -190, 30), (-52, -205, 30), (-85, -225, 30)).stop("air", "Air", ["thigh.thigh_beam", "motor_housing.motor_housing", "motor_housing.rear_cover"], "outside. Still air takes all of it in the end", node("air"), "°C", dict(link=[], air=["housing", "thigh"]), "W pass on", status="assumed", src="design/spec.json ambient_C; watts from " + src, view=view(pi / 2 - .5, .1, 560, None), digits=0)
hs = legU[1] if len(legU) > 1 else pol(25, pi / 2, 6.9); as_ = math.atan2(hs[1], hs[0]); H_.leg().to(hs - [0, 0, .5], hs).stop("switch", "Switches", ["board.bridge_switch", "board.bridge_switch_leads"], "on the board, a second fire", node("switch"), "°C", dict(loss="bridge"), "W of heat", src=src, view=view(REAR, .15, 90, back(zp0 - 4)), digits=0)
H_.to(pol(27, as_, zpl)).stop("board", "Board", ["board.laminate", "board.copper_front", "board.via_field*", "board.heat_pad"], "A soft pad hands it to the bulkhead", node("board"), "°C", link(("board", "housing"), ("switch", "housing")), "W pass through", src=src, view=view(REAR + .4, .3, 90, back(zp0 - 4)), digits=1)
H_.to(pol(30, as_, L.z_bh0 + .5), pol(36, as_, L.z_bh1 - .5), pol(L.R - .8, as_, L.z_bh0), pol(L.R - 1., as_, 3.), pol(26, as_, L.c["dome"] + .4)).stop("cover", "Rear cover", ["motor_housing.rear_cover"], "The rear cover sheds it with the whole housing", node("housing"), "°C", dict(link=[], air=["housing"]), "W pass on", src=src, view=view(REAR + .5, .3, 220, None), digits=1)
heat = dict(nodes=list(NODES), G=[[i, j, round(float(Gm[0, i, j]), 5)] for i in range(len(NODES)) for j in range(i) if Gm[0, i, j] > 1e-8], air_G=r0(Ga[0], 5), C=r0(Cn[0], 5), q0=r0(q0[0], 5), q1=r0(q1[0], 5), copper=[int(i) for i in np.atleast_1d(np.arange(len(NODES))[thermal.CU])], alpha=[thermal.ALPHA_CU, thermal.ALPHA_BR], bridge=[int(IX["switch"]), int(IX["board"])],
            start=r0(START, 5), air_C=AIR, limits_C=lim, walk=dict(what="after two hours of the robot's own walk", torque_rms_Nm=round(float(np.sqrt(np.mean(np.square(motion.duty("robot")["torque_Nm"])))), 2), G=[[i, j, round(float(Gw[0, i, j]), 5)] for i in range(len(NODES)) for j in range(i) if Gw[0, i, j] > 1e-8], air_G=r0(Gaw[0], 5), q0=r0(qw0[0], 5), q1=r0(qw1[0], 5), loss_W={k: round(float(v), 3) for k, v in lw.items()}), check=dict(what="seconds from the walk's warmth to the copper limit while the knee creeps: the page's stepping against knee.thermal.hold_time", **chk),
            cu20=tab("cu20_W", cu20, "copper loss at 20 C, before warmth", src="knee/thermal.py copper20"), said="The network's own error against outside actuators is in analysis/thermal/outside_check.csv")

# ------------------------------------------------------------ which coils carry, from the star of slots: the sense of each tooth and the middle of each phase, electrical radians
p = L.P // 2; el = [(p * 2 * pi * i / Q) % (2 * pi) for i in range(Q)]; axis = {}; sense = [0] * Q
for f, want in ((0, 0.), (1, 2 * pi / 3), (2, 4 * pi / 3)):
    own = [i for i in range(Q) if PH[i] == f]; ref = None
    for i in own: ref = el[i] if ref is None else ref; sense[i] = 1 if cos(el[i] - ref) > 0 else -1
    z = sum(sense[i] * np.exp(1j * el[i]) for i in own); axis[f] = float(np.angle(z))
base = axis[0]
for f, want in ((1, 2 * pi / 3), (2, 4 * pi / 3)):
    d = min((abs(((axis[f] + s_ * pi - base - w + pi) % (2 * pi)) - pi), s_, w) for s_ in (0, 1) for w in (2 * pi / 3, 4 * pi / 3))
    if d[1]: axis[f] += pi; sense = [-v if PH[i] == f else v for i, v in enumerate(sense)]
coils = dict(phase=PH, sense=sense, axis=[round(axis[f] % (2 * pi), 4) for f in range(3)], pole_pairs=p, turns=turns, parallel=par, slots=Q, what="current of phase f = crest x sin(axis f - pole pairs x rotor angle), north pole 0 on angle 0; a coil carries phase current over parallel paths in its own sense")

out = dict(_about="python page/tools/flow.py writes this. Every number has its source; the page moves them with the load by the tables.", design=K.get("name"), version=K.get("version"), made=time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime()), load=dict(T=r0(T), peak=PEAK, unit="N·m", on="on the knee" if HOME else "on the joint"), creep_deg_s=CREEP, creep_kind="chosen for the eye", bend0=round(BEND, 5), ratio=round(ratio, 5), beads=dict(current="ten times the speed of the electrons in the wire", current_times=10, force="faster where the torque is larger", heat="faster where more watts pass"),
           tables=TAB, coils=coils, heat=heat, paths={P.key: P.json() for P in (C_, F_, H_)})
for P in (C_, F_, H_):
    for s in P.stations:
        for k in s["parts"]: assert rows(k), k
        if isinstance(s["num"], str): assert s["num"] in TAB
f = ROOT / "page/data" / ("flow.json" if HOME else f"flow_{OUT.name[4:]}.json"); f.write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":"))); print(f"  {f.relative_to(ROOT)} {f.stat().st_size / 1e3:.0f} kB, bend {math.degrees(BEND):.2f} deg, {time.time() - t0:.0f} s")
for P in (C_, F_, H_):
    print(f"  {P.key}: {sum(map(len, P.legs))} points, {len(P.stations)} stations")
    for s in P.stations:
        v = TAB[s["num"]]["y"][-1] if isinstance(s["num"], str) else s["num"]; w = TAB[s["second"]]["y"][-1] if isinstance(s["second"], str) else s["second"]; print(f"    {s['id']:9s} {str(v)[:44]:>10} {s['unit']:8s} {str(w)[:40] if w is not None else '':>8} {s['second_unit'] if w is not None else '':7s} {s['status']:9s} {s['words']}")
