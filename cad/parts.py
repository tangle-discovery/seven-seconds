"""One function per part. Each takes the Layout and returns a solid in its place in the machine (or, for repeats, one copy
plus the list of places). No sizes are written here except feature sizes that belong to that one part."""
import math
import numpy as np
from build123d import (Axis, Box, Compound, Cylinder, Edge, Face, Location, Plane, Polyline, Pos, Rot, Solid, Vector, Wire,
                       extrude, revolve, sweep, Transition, Part, Sphere, Cone)
from layout import SCREW, pi, sin, cos, tan, sqrt
import teeth
rad, deg = math.radians, math.degrees
BIG = 200.0


# ------------------------------------------------------------ small tools
class PartError(ValueError): pass
class Empty(ValueError):
    """A stretch with nothing in it: axis 'z' or 'r', from, to."""
    def __init__(s, axis, a, b): s.axis, s.a, s.b = axis, a, b; super().__init__(f"{axis} from {a:.2f} to {b:.2f}")


# which number moves which plane or radius, for the message a remixer reads
MOVES = (("z_st", "motor.stack_mm"), ("z_mag", "motor.magnet_len_mm"), ("z_coil", "motor.slot depth and turns"), ("z_bh", "mech.clearances.bulkhead_t"), ("z_br", "motor.stack_mm (room for two rotor bearings)"), ("z_spr", "motor.stack_mm (room for two rotor bearings)"), ("z_p1", "gear.stage1.face_mm"), ("z_sh", "gear.stage1.face_mm"),
         ("z_p2", "gear.stage2.face_mm"), ("z_neck", "mech.clearances.neck_l"), ("z_r2", "mech.clearances.lug_t"), ("z_th", "mech.clearances.thigh_t"), ("z_ob", "mech.output_bearing.B_mm"), ("z_front", "mech.clearances.flange_t"), ("r_ring2", "gear.stage2.od_mm"), ("r_ring1", "gear.stage1.od_mm"), ("r_cup", "motor.rotor_id_mm"),
         ("rri", "motor.rotor_id_mm"), ("rro", "motor.rotor_od_mm"), ("rso", "motor.stator_od_mm"), ("rsi", "motor.stator_id_mm"), ("ryi", "motor.yoke_t_mm"), ("r_sp", "motor.yoke_t_mm"), ("r_hub", "mech.output_bearing (bigger bore)"), ("rb", "mech.rotor_bearing"), ("ob", "mech.output_bearing"), ("r_front", "od_mm in the spec"), ("R", "od_mm in the spec"), ("tube", "mech.wire_tube_id_mm"), ("pin", "gear.stage pin_d_mm"))


def explain(L, name, e):
    """The sentence for a part that could not be drawn."""
    if not isinstance(e, Empty): return PartError(f"part {name}: could not be drawn ({type(e).__name__}: {str(e).strip()[:120] or 'the solid came out empty'}). The gear or the bearing is probably too big or too small for this diameter: try another gear row, or raise od_mm in the spec.")
    T = {n: v for n, v in L.table().items() if (n.startswith("z_") if e.axis == "z" else not n.startswith("z_"))}
    near = lambda v: min(T, key=lambda n: abs(T[n] - v)); a, b = near(e.a), near(e.b); ok = lambda n, v: f"{n} ({v:.2f} mm)" if abs(T[n] - v) < 1.5 else f"{v:.2f} mm"
    mv = [next((m for k, m in MOVES if n.startswith(k)), None) for n in (b, a)]; mv = [m for m in dict.fromkeys(mv) if m]
    return PartError(f"part {name}: the cut between {ok(a, e.a)} and {ok(b, e.b)} is empty" + (f", raise {' or '.join(mv)}" if mv else ", change the clearance of that name in cad/layout.py"))


def rev(pts):
    """Turned part: closed profile given as (r, z)."""
    from shapely.geometry import Polygon
    q = Polygon(pts)
    if q.area < 1e-6 or not q.is_valid:
        r, z = [p[0] for p in pts], [p[1] for p in pts]                                 # name the shorter side that has turned over
        if len(pts) == 4: raise Empty("r", pts[0][0], pts[1][0]) if pts[1][0] - pts[0][0] < 1e-6 else Empty("z", pts[1][1], pts[2][1])
        for (r0, z0), (r1, z1), (r2, z2), (r3, z3) in zip(pts, pts[1:] + pts[:1], pts[2:] + pts[:2], pts[3:] + pts[:3]):
            if abs(r0 - r1) < 1e-9 and abs(r2 - r3) < 1e-9 and (z1 - z0) * (z3 - z2) > 0 and abs(z1 - z2) < 1e-9: raise Empty("z", z0, z3)
        raise Empty("z" if max(z) - min(z) < max(r) - min(r) else "r", *((min(z), max(z)) if max(z) - min(z) < max(r) - min(r) else (min(r), max(r))))
    return revolve(Face(Wire.make_polygon([Vector(r, 0, z) for r, z in pts], close=True)), axis=Axis.Z)


def ring(ri, ro, z0, z1):
    if z1 - z0 < 1e-6: raise Empty("z", z0, z1)
    if ro - ri < 1e-6: raise Empty("r", ri, ro)
    return rev([(ri, z0), (ro, z0), (ro, z1), (ri, z1)]) if ri > 0 else cyl(ro, z0, z1)


def cyl(r, z0, z1, x=0.0, y=0.0):
    if z1 - z0 < 1e-6: raise Empty("z", z0, z1)
    if r < 1e-6: raise Empty("r", 0.0, r)
    return Pos(x, y, (z0 + z1) / 2) * Cylinder(r, z1 - z0)


def pol(r, a): return r * cos(a), r * sin(a)
def at(r, a, z=0.0, spin=None): return Location((r * cos(a), r * sin(a), z), (0, 0, deg(a if spin is None else spin)))


def cut(a, tools):
    tools = [t for t in tools if t is not None]
    return a - tools if tools else a


def prism(pts, z0, z1):
    return Pos(0, 0, z0) * extrude(Face(Wire.make_polygon([Vector(x, y, 0) for x, y in pts], close=True)), z1 - z0, dir=(0, 0, 1))


def sector(ri, ro, a0, a1, z0, z1):
    e = [teeth._arc(ro, a0, a1), Edge.make_line(Vector(*pol(ro, a1)), Vector(*pol(ri, a1))), teeth._arc(ri, a1, a0), Edge.make_line(Vector(*pol(ri, a0)), Vector(*pol(ro, a0)))]
    return Pos(0, 0, z0) * extrude(Face(Wire(e)), z1 - z0, dir=(0, 0, 1))


def tube(points, r, corner=None):
    """A wire along a polyline with rounded corners."""
    P = [Vector(*p) for p in points]
    w = Wire(Polyline(*P).edges()) if len(P) > 2 else Wire([Edge.make_line(P[0], P[1])])
    if corner and len(P) > 2:
        try: w = w.fillet_3d(corner, w.vertices()[1:-1]) if False else w
        except Exception: pass
    s = Edge.make_spline([p for p in P]) if len(P) > 2 else P and Edge.make_line(P[0], P[1])
    pl = Plane(P[0], z_dir=s.tangent_at(0))
    from build123d import Circle
    return sweep(pl * Circle(r), path=Wire([s]))


def set_teeth(blank, wire, r, z0, z1, turn=0.0):
    """Swap the plain bore of radius r between z0 and z1 for a toothed one, by exchanging faces and sewing: a boolean against a hundred teeth takes ten times as long.
    That stretch of bore must have a radius of its own in the blank; where it ends in a flat face of the blank, that face gets the toothed hole."""
    from build123d import GeomType, Shell
    core = Pos(0, 0, z0) * Rot(0, 0, turn) * extrude(Face(Wire.make_circle(r), [wire]), z1 - z0, dir=(0, 0, 1)); keep, ends = [], {}
    for f in core.faces():
        if f.geom_type == GeomType.PLANE and abs(f.normal_at().Z) > 0.99: ends[0 if abs(f.center().Z - z0) < 1e-3 else 1] = f
        elif not (f.geom_type == GeomType.CYLINDER and abs(f.radius - r) < 1e-4): keep.append(f)
    for f in blank.faces():
        if f.geom_type == GeomType.CYLINDER and abs(f.radius - r) < 1e-4 and z0 - 1e-3 < f.center().Z < z1 + 1e-3: continue
        k = None
        if f.geom_type == GeomType.PLANE and abs(f.normal_at().Z) > 0.99:
            k = next((i for i, z in ((0, z0), (1, z1)) if abs(f.center().Z - z) < 1e-3), None); round_ = [w for w in f.inner_wires() if abs(w.length - 2 * pi * r) < 1e-3]
            if k is not None and abs(f.outer_wire().length - 2 * pi * r) < 1e-3 and f.inner_wires():                 # a hair of a step where the bore goes on smaller: the tooth end lands there
                keep.append(Face(f.inner_wires()[0], [ends.pop(k).inner_wires()[0]])); continue
            if k is not None and round_: keep.append(Face(f.outer_wire(), [w for w in f.inner_wires() if abs(w.length - 2 * pi * r) >= 1e-3] + [ends.pop(k).inner_wires()[0]])); continue
        keep.append(f)
    keep += list(ends.values())
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid
    from OCP.TopoDS import TopoDS
    from OCP.TopAbs import TopAbs_SHELL
    from OCP.BRepLib import BRepLib
    w = BRepBuilderAPI_Sewing(1e-3)
    for f in keep: w.Add(f.wrapped)
    w.Perform(); q = w.SewedShape()
    if w.NbFreeEdges() or q.ShapeType() != TopAbs_SHELL: raise ValueError(f"teeth did not close with the blank: {w.NbFreeEdges()} open edges")
    q = BRepBuilderAPI_MakeSolid((getattr(TopoDS, "Shell_s", None) or TopoDS.Shell)(q)).Solid(); (getattr(BRepLib, "OrientClosedSolid_s", None) or BRepLib.OrientClosedSolid)(q); s = Solid(q)
    if not s.is_valid or s.volume <= 0: raise ValueError("teeth did not close with the blank")
    return s


def around(n, a0=0.0): return [a0 + 2 * pi * i / n for i in range(n)]


# ------------------------------------------------------------ screws
def cap_screw(size, length):
    """ISO 4762, head on z = 0 upward, shank down."""
    S = SCREW[size]; r = S["d"] / 2
    return (cyl(r, -length, 0) + cyl(S["hd"] / 2, 0, S["hh"])) - Pos(0, 0, S["hh"]) * hexagon(S["key"], S["hh"] * 0.55)


def csk_screw(size, length):
    """ISO 14581, six-lobe socket, flat top on z = 0, whole length below."""
    S = SCREW[size]; r = S["d"] / 2
    return (cyl(r, -length, -S["ch"] + 0.01) + rev([(0, 0), (S["cd"] / 2, 0), (S["cd"] / 2, -0.12), (r, -S["ch"]), (0, -S["ch"])])) - lobe(S["torx"], S["ch"] * 0.7)


def lobe(A, depth):
    """Six-lobe (Torx) socket, A across the points."""
    return prism([pol(A / 2 * (0.86 + 0.14 * cos(6 * t)), t) for t in around(36)], -depth, 0.0)


def hexagon(key, depth):
    R = key / 2 / cos(pi / 6)
    return prism([pol(R, a) for a in around(6)], -depth, 0.0)


def csk_hole(size, t):
    """Tool for a flush countersunk hole through thickness t, surface on z = 0."""
    S = SCREW[size]
    return cyl(S["clear"] / 2, -t - 1, 0.5) + rev([(0, 0.5), (S["cd"] / 2 + 0.05, 0.5), (S["cd"] / 2 + 0.05, -0.12), (S["clear"] / 2, -S["ch"] - 0.02), (0, -S["ch"] - 0.02)])


def post_slot(ri, ro, p, rc, n, wall):
    """A curved slot that takes the middle out of a carrier post and leaves `wall` all round: (radius of its middle line, cutter radius, half its angle), or None when there is no room.
    The post is the ring ri to ro between two planets on radius p with clearance radius rc."""
    from shapely.geometry import Point, LineString
    best = None; half = pi / n; O = Point(0, 0); g = O.buffer(ro, 64).difference(O.buffer(ri, 64)).difference(Point(*pol(p, -half)).buffer(rc, 64)).difference(Point(*pol(p, half)).buffer(rc, 64)).buffer(-wall)
    for q in np.arange(1.0, 3.01, 0.25):                                      # cutters of 2 to 6 mm
        for r in np.arange(ri + wall + q, ro - wall - q + 1e-6, 0.1):
            for h in np.arange(0.0, half, 0.02):
                if not g.contains(LineString([pol(r, a) for a in np.linspace(-h - 1e-4, h + 1e-4, 9)]).buffer(q - 0.01, 16)): break
                A = 4 * q * r * h + pi * q * q
                if best is None or A > best[0]: best = (A, float(r), float(q), float(h))
    return best and best[1:]


def carrier_slot(L, n):
    """The post slot of carrier 1 or 2: (middle radius, cutter radius, half angle) or None."""
    if n == 1: p = L.g1["centre_mm"]; return post_slot(p - 0.8, L.r_c1, p, L.r1["pa"] + 0.45, len(L.ph1), L.c["post_wall1"])
    p = L.g2["centre_mm"]; return post_slot(p - 1.0, min(L.r_c2r, L.ob_in), p, L.r2["pa"] + 0.6, len(L.ph2), L.c["post_wall2"])


def slot_tools(s, angles, z0, z1):
    if not s: return []
    r, q, h = s; t = []
    for a in angles:
        t += [cyl(q, z0, z1, *pol(r, a + d)) for d in ((-h, h) if h else (0,))] + ([sector(r - q, r + q, a - h, a + h, z0, z1)] if h else [])
    return t


# ------------------------------------------------------------ joints shared by more than one part
def front_joint(L):
    """Radial M2 screws through the barrel into the gear housing spigot."""
    z = L.z_joint - 0.95 - SCREW["M2"]["cd"] / 2
    return [Location(((L.R - 0.06) * cos(a), (L.R - 0.06) * sin(a), z)) * Rot(0, 0, deg(a)) * Rot(0, 90, 0) for a in around(L.me["joint_screws"]["count"], pi / L.me["joint_screws"]["count"])]


def cover_angles(L):
    """Spread over the rim that is left beside the plug windows."""
    n = L.me["cover_screws"]["count"]; e = math.asin((L.me["bus_plug"]["wide_mm"] / 2 + 0.8 + 2.6) / L.R)
    a, b = max(L.plug_angles) + e, min(L.plug_angles) - e + 2 * pi
    return [a + (b - a) * i / (n - 1) for i in range(n)]


def cover_joint(L):
    z = L.z_cov1 + 1.6
    return [Location(((L.R - 0.06) * cos(a), (L.R - 0.06) * sin(a), z)) * Rot(0, 0, deg(a)) * Rot(0, 90, 0) for a in cover_angles(L)]


def lug_angles(L): return around(6, 0.0)
SLOT_END = 0.4                                                               # round at the blind end of the lug slots; ring 2 stops on its shoulder, never here
def lug_slot(r0, r1, w, z0, z1, q=0.5, end=0.0):
    """Tool on angle 0 for a slot open to the bore, its two inside corners rounded by the end mill; a sharp corner has no stress value, only a mesh size. end: the blind end sits that much deeper and is rounded by the same amount, a ball-cornered mill."""
    from build123d import fillet
    b = Pos((r0 + r1) / 2, 0, (z0 + z1 + end) / 2) * Box(r1 - r0, w, z1 + end - z0); b = fillet(b.edges().filter_by(Axis.Z).group_by(Axis.X)[-1], q)
    return fillet([e for e in b.faces().sort_by(Axis.Z)[-1].edges() if e.center().X > r0 + 1e-3], end) if end else b
def thigh_places(L):
    """One ring of holes: every so many is a dowel, the rest are screws."""
    a, b = L.me["thigh_screws"]["count"], L.me["thigh_dowels"]["count"]; n = a + b; k = n // b
    if n % b: raise ValueError(f"thigh screws {a} plus dowels {b} must divide evenly round the flange")
    all_ = around(n, pi / n); d = all_[::k]; return [x for x in all_ if x not in d], d
def thigh_angles(L): return thigh_places(L)[0]
def thigh_dowel_angles(L): return thigh_places(L)[1]
def lead_lug(L): return min(lug_angles(L), key=lambda x: abs(x - L.lead_groove))            # the lug the gauge leads pass
def disc_angles(L): return [a + pi / 6 for a in lug_angles(L)]
def web_angles(L): return around(12, 0.0)                                    # one web on every lug, one between: gears' finite element run gives the lower peak this way round
def gauge_angles(L): return around(6, pi / 6)                                # on the webs between lugs, where the strain is even; six cancel waves 1 to 5 round the ring
def thigh_r(L): return (max(L.r_front, L.r_ring2) + L.R) / 2 - 0.1
def keeper_angles(L):
    n = L.me["keeper_screws"]["count"]; return around(n, pi / n)
def keeper_r(L): return (L.obD + L.r_front) / 2 - 0.45                         # 0.5 inside the wall's middle: the countersinks stay clear of the keeper's rim, 0.95 to the bearing seat
def shank_r(L): return L.obd - 4.3
def shank_angles(L):
    n = L.me["shank_screws"]["count"]; return around(n, pi / n)
def post_angles(L):
    p = L.ph2; return [(a + b) / 2 for a, b in zip(p, p[1:] + [p[0] + 2 * pi])]
def board_bosses(L): return L.board_screw_angles


# ------------------------------------------------------------ motor module
def round_groove(r0, r1, a, w, q, z0, z1):
    """Groove cut outwards from a bore, half angle w, floor corners rounded by q: the shrunk stator pulls on this wall, and a sharp corner would double the stress."""
    e = [teeth._arc(r1, a - w + q / r1, a + w - q / r1)]; P = lambda r, b: Vector(*pol(r, b), 0); k = 0.293 * q
    for s in (1, -1):
        A, M, B, C = P(r1, a + s * (w - q / r1)), P(r1 - k, a + s * (w - k / r1)), P(r1 - q, a + s * w), P(r0, a + s * w); e += [Edge.make_three_point_arc(A, M, B), Edge.make_line(B, C)]
    return Pos(0, 0, z0) * extrude(Face(Wire(e + [teeth._arc(r0, a - w, a + w)])), z1 - z0, dir=(0, 0, 1))


def motor_housing(L):
    c = L.c; R = L.R; sk = R - 1.3; bo = L.rbD + c["boss_wall"]; led = L.r_sp_i + 1.25
    z0 = L.z_cov0; b0, b1 = L.z_bh0, L.z_bh1; lip = L.rbD - 1.0
    zf = L.z_brB1 - 0.3; rc = L.rbD + 1.3                      # rear bore opened for the circlip and its pliers
    body = rev([(sk, z0), (R, z0), (R, L.z_joint), (L.rso + 0.18, L.z_joint), (L.rso, L.z_joint - 0.5), (L.rso, L.z_st0), (led, L.z_st0), (led, b1),
                (bo + 1.6, b1), (bo, b1 + 1.6), (bo, zf), (L.rbD, zf), (L.rbD, L.z_spr0), (lip, L.z_spr0), (lip, L.z_brA1), (L.rbD, L.z_brA1), (L.rbD, L.z_brA0), (rc, L.z_brA0), (rc, b0), (R - 0.9, b0), (R - 0.9, L.z_cov1 + 3.6), (sk, L.z_cov1 + 3.2)])          # 0.9 beside the board, where the barrel only closes the room; the full wall where the cover's spigot and screws sit
    bosses = [cyl(2.6, L.z_pcb1, b0 + 0.01, *pol(L.r_board_screw, a)) for a in board_bosses(L)]
    body = body + bosses
    t = [cyl(1.0, L.z_pcb1 - 1, b1 + 0.1, *pol(L.r_board_screw, a)) for a in board_bosses(L)]
    t += [q * csk_hole("M2", 3) for q in front_joint(L) + cover_joint(L)]
    for a in L.lead_angles:                                                # phase leads go through the bulkhead
        t.append(at(34.2 * L.R / 40, a, 0) * Pos(0, 0, (b0 + b1) / 2) * Box(3.0, 6.0, 6.0))
    w = L.flex_w / 2 / L.rso + 0.006; t.append(round_groove(L.rso - 1.0, L.rso + L.flex_d, L.lead_groove, w, 0.25, L.z_pcb0 - 0.8, L.z_joint + 1))          # flat groove for the gauge flex, slotted in the bore, so the stator stays round and plain
    t.append(at(L.r_board_i + 2.0, 0.0, b0 + 0.3) * Box(4.4, 4.4, 1.2))        # relief for the motor encoder chip
    w = L.me["bus_plug"]["wide_mm"] + 0.8
    for a in L.plug_angles:                                                # window open to the rear, so the board drops in with its plug on
        t.append(at(R - 1, a) * Pos(0, 0, (L.z_cov0 - 1 + L.z_pcb0 + 0.3) / 2) * Box(9, w, L.z_pcb0 + 0.3 - L.z_cov0 + 1))
    t += [at(R, a, L.z_joint) * Box(2.0, 8.0, 1.0) for a in (0.0, pi)]           # pry notches
    return cut(body, t)


def stator_wire(L, grow=0.0):
    """Bore side outline of the lamination: shoes, slots, yoke arc. grow makes it fatter everywhere (end insulators)."""
    m = L.m; th = pi / L.Q; so, tw = m["slot_open_mm"] / 2 - grow, m["tooth_w_mm"] / 2 + grow
    rb = L.rsi - grow * 0; r1 = rb + m["tip_h_mm"] + grow; r2 = rb + m["tip_h_mm"] + m["tip_taper_mm"] + grow; ry = L.ryi - grow
    b0 = th - math.asin(so / rb); b1 = th - math.asin(so / r1); ay = math.asin(tw / ry); x2 = r2
    e = []
    for i in range(L.Q):
        a = 2 * th * i; rot = lambda x, y: Vector(x * cos(a) - y * sin(a), x * sin(a) + y * cos(a), 0)
        A0, A1 = rot(*pol(rb, -b0)), rot(*pol(rb, b0)); B0, B1 = rot(*pol(r1, -b1)), rot(*pol(r1, b1))
        C0, C1 = rot(x2, -tw), rot(x2, tw); D0, D1 = rot(*pol(ry, -ay)), rot(*pol(ry, ay)); N = rot(*pol(ry, 2 * th - ay)); M = rot(*pol(ry, th))
        E0 = rot(*pol(r1, 2 * th - b1)); F0 = rot(*pol(rb, 2 * th - b0)); G0 = Vector(x2 * cos(a + 2 * th) + tw * sin(a + 2 * th), x2 * sin(a + 2 * th) - tw * cos(a + 2 * th), 0)
        e += [teeth._arc(rb, a - b0, a + b0), Edge.make_line(A1, B1), Edge.make_line(B1, C1), Edge.make_line(C1, D1), Edge.make_three_point_arc(D1, M, N), Edge.make_line(N, G0), Edge.make_line(G0, E0), Edge.make_line(E0, F0)]
    return Wire(e)


def tooth_face(L, grow=0.0, ro=None, side=0.005, corner=0.1):
    """Outline of one tooth along +x with its piece of yoke, cut flat at the middle of the slot on both sides. side: how far each cut face stands back."""
    m = L.m; th = pi / L.Q; ro = ro or L.rso; so, tw = m["slot_open_mm"] / 2 - grow, m["tooth_w_mm"] / 2 + grow
    rb = L.rsi; r1 = rb + m["tip_h_mm"] + grow; r2 = rb + m["tip_h_mm"] + m["tip_taper_mm"] + grow; ry = L.ryi - grow
    b0 = th - math.asin(so / rb); b1 = th - math.asin(so / r1); ay = math.asin(tw / ry); t1, t2 = th - side / ry, th - side / ro; P2 = lambda r, a: Vector(*pol(r, a), 0)
    k = corner / ry; c1, c2 = P2(ry, t1 - k), P2(ry + corner, th - side / (ry + corner)); cm = P2(ry + 0.29 * corner, t1 - 0.29 * k)              # small round where the cut meets the slot floor
    up = [Edge.make_line(P2(rb, b0), P2(r1, b1)), Edge.make_line(P2(r1, b1), Vector(r2, tw, 0)), Edge.make_line(Vector(r2, tw, 0), P2(ry, ay)), teeth._arc(ry, ay, t1 - k), Edge.make_three_point_arc(c1, cm, c2), Edge.make_line(c2, P2(ro, t2))]
    from build123d import Plane
    return Face(Wire([teeth._arc(rb, -b0, b0)] + up + [teeth._arc(ro, -t2, t2)] + [e.mirror(Plane.XZ) for e in up]))


def stator_core(L):
    """One tooth of the core with its piece of yoke, cut at the middle of the slots by flat radial faces. The faces stand back 0.005 mm each: the middle of 0 to -0.01."""
    return Pos(0, 0, L.z_st0) * extrude(tooth_face(L), L.H, dir=(0, 0, 1))


def stator_insulation(L):
    """What one tooth wears under its coil: a moulded end plate at each end, a sheet along each flank and under its half of the yoke."""
    m = L.m; li = m["slot_liner_mm"]; ro = L.r_sp_i - 0.06
    f, g = (tooth_face(L, q, ro, 0.02, 0.05) for q in (0.10, -0.17)); h = L.c["coil_base"] - 0.05                                               # two steps stand in for the round edge the wire bends over
    a = Pos(0, 0, L.z_st1) * (extrude(f, h / 2, dir=(0, 0, 1)) + Pos(0, 0, h / 2) * extrude(g, h / 2, dir=(0, 0, 1)))
    b = Pos(0, 0, L.z_st0) * (extrude(f, h / 2, dir=(0, 0, -1)) + Pos(0, 0, -h / 2) * extrude(g, h / 2, dir=(0, 0, -1)))
    th = pi / L.Q; tw = m["tooth_w_mm"] / 2; r2 = L.rsi + m["tip_h_mm"] + m["tip_taper_mm"]; x1 = sqrt(L.ryi**2 - tw**2); ay = math.asin((tw + li) / L.ryi) + 0.002; lin = []
    for s in (1, -1):                                                      # flat sheet along each tooth flank and under the yoke
        lin.append(prism([(r2 + 0.05, s * tw), (x1, s * tw), (x1 - 0.0, s * (tw + li)), (r2 + 0.05, s * (tw + li))], L.z_st0, L.z_st1))
        lin.append(sector(L.ryi - li, L.ryi, *sorted((s * ay, s * (th - 0.02 / L.ryi))), L.z_st0, L.z_st1))
    return Compound(children=[a, b] + lin)


def coil(L):
    """One tooth coil, tooth along +x. The section is the packed bundle with the wires showing on its outside; the ends are round."""
    d = max(L.m["strand_mm"], 0.45) * 1.08
    x1, x2, y0, y1, y2 = L.cx1, L.cx2, L.cy0, L.cy1, L.cy2
    n = max(4, int((x2 - x1) / d))
    pts = [(x1, 0.0), (x2, 0.0)]
    nt = max(2, int((y2 - y0) / d)); k = 0.16 * d
    for i in range(nt):                                                    # yoke side
        a, b = (y2 - y0) * i / nt, (y2 - y0) * (i + 1) / nt
        pts += [(x2 - k, a + 0.001), (x2, (2 * a + b) / 3), (x2, (a + 2 * b) / 3)] if i else [(x2, (a + 2 * b) / 3)]
    for i in range(n):                                                     # slot side, from the yoke down to the bore
        f0, f1 = i / n, (i + 1) / n
        P = lambda f, o: (x2 + (x1 - x2) * f, (y2 - y0) + (y1 - y2) * f - o)
        pts += [P(f0, k), P(f0 + 0.3 / n, 0), P(f0 + 0.7 / n, 0)]
    pts += [(x1, (y1 - y0) - k)]
    hz = L.H / 2 + L.c["coil_base"]; zc = (L.z_st0 + L.z_st1) / 2; rc = 0.6
    # path: rectangle round the tooth in the y z plane, corners rounded; the section starts at y = y0, z = zc going up
    y, z = y0, hz
    q = lambda a, b: Vector(0, a, b)
    s2 = rc * (1 - 1 / sqrt(2))
    e = [Edge.make_line(q(y, 0), q(y, z - rc)), Edge.make_three_point_arc(q(y, z - rc), q(y - s2, z - s2), q(y - rc, z)), Edge.make_line(q(y - rc, z), q(-y + rc, z)),
         Edge.make_three_point_arc(q(-y + rc, z), q(-y + s2, z - s2), q(-y, z - rc)), Edge.make_line(q(-y, z - rc), q(-y, -z + rc)),
         Edge.make_three_point_arc(q(-y, -z + rc), q(-y + s2, -z + s2), q(-y + rc, -z)), Edge.make_line(q(-y + rc, -z), q(y - rc, -z)),
         Edge.make_three_point_arc(q(y - rc, -z), q(y - s2, -z + s2), q(y, -z + rc)), Edge.make_line(q(y, -z + rc), q(y, 0))]
    sec = Face(Wire.make_polygon([Vector(a, y0 + b, 0) for a, b in pts], close=True))
    s = sweep(sec, path=Wire(e), transition=Transition.ROUND)
    return Pos(0, 0, zc) * s, [Rot(0, 0, 360 / L.Q * i) for i in range(L.Q)]


def jumpers(L):
    """Phase crossovers and star ring: four flat bundles lying over the yoke beside the rear end turns."""
    ri = L.ryi + 0.18; ro = min(L.r_sp_i + 1.1, L.rso - 0.42 - 0.3 - 0.12); h = (L.he + L.c["coil_air"] - 0.55 - 0.35) / 4; z = L.z_st0 - 0.55; out = []
    for i, gap in enumerate((0.3, 0.9, 1.6, 2.3)):
        t = ring(ri, ro, z - h * (i + 1) + 0.06, z - h * i)
        out.append(t - at(ri, gap, z - h * (i + 0.5)) * Box(4, 4.0, h + 0.02))
    return out


def phase_leads(L):
    out = []
    for a in L.lead_angles:
        for k in (-1, 1):
            b = a + k * 1.25 / 34
            r = 34.2 * L.R / 40
            out.append(cyl(0.62, L.z_pcb0 - 0.6, L.z_bh1 + 0.3, *pol(r, b)))
    return out


def rotor_cup(L):
    """Back iron, web, hub and bearing journal in one steel turning, so magnets and bearings share one axis. Sun 1 is bonded in its bore. The shoulder touches the front bearing only up to 0.5 mm from the bore, so it clears the standing shield."""
    rb = L.rro - L.m["magnet_t_mm"]; j = L.rbd; rt = L.r_tail + 0.01
    b = rev([(L.rri, L.z_rot0), (rb, L.z_rot0), (rb, L.z_rot1), (L.rri, L.z_rot1), (L.rri, L.z_web1 + 0.8), (L.rri - 0.8, L.z_web1), (L.r_hub, L.z_web1),
             (L.r_hub, L.z_hub1), (rt, L.z_hub1), (rt, L.z_menc0), (j - 0.5, L.z_menc0), (j - 0.5, L.z_menc1), (j - 0.15, L.z_menc1), (j, L.z_menc1 + 0.2), (j, L.z_brB1), (j + 0.5, L.z_brB1), (j + 0.5, L.z_brB1 + 0.3), (L.r_hub, L.z_brB1 + 0.3), (L.r_hub, L.z_web0 - 0.0), (L.rri - 0.8, L.z_web0), (L.rri, L.z_web0 - 0.8)])
    rm = (L.r_hub + L.rri) / 2 + 0.4; rh = min((L.rri - L.r_hub) / 2 - 2.0, rm * sin(pi / 8) - 0.9)
    return cut(b, [cyl(rh, L.z_web0 - 2, L.z_web1 + 2, *pol(rm, a)) for a in around(8)] + [ring(j - 0.2, j + 1, L.z_clip0 - 0.05, L.z_clip0 + L.c["circlip_t"] + 0.05)])


def magnet(L):
    a = pi / L.P * L.m["magnet_arc"]
    return sector(L.rro - L.m["magnet_t_mm"], L.rro, -a, a, L.z_mag0, L.z_mag1), [Rot(0, 0, 360 / L.P * i) for i in range(L.P)]


def sun1(L):
    """First sun with a plain tail smaller than the root, so hob and grinding wheel run straight through."""
    st, r = L.g1, L.r1; zt0 = L.z_hub1 + 0.02; zt1 = L.z_p11 + 0.25; za = L.z_menc0 + 0.3
    f = Face(teeth.external_wire(st["m_mm"], st["z_sun"], st["x_sun"], r["sa"]), [Wire.make_circle(L.bore)])
    return Pos(0, 0, zt0) * extrude(f, zt1 - zt0, dir=(0, 0, 1)) + rev([(L.bore, za), (L.r_tail - 0.3, za), (L.r_tail, za + 1.0), (L.r_tail, zt0 + 0.01), (L.bore, zt0 + 0.01)])


def ball_bearing(ri, ro, B, z0, nb=11, shield=True):
    """Deep groove ball bearing as rings, balls and shields."""
    t = ro - ri; rm = (ri + ro) / 2; db = t * 0.5; h = t * 0.27; z1 = z0 + B; zm = z0 + B / 2
    inner = ring(ri, ri + h, z0, z1); outer = ring(ro - h, ro, z0, z1)
    from build123d import Torus
    g = Pos(0, 0, zm) * Torus(rm, db / 2 + 0.02)
    inner, outer = inner - g, outer - g
    balls = [Pos(*pol(rm, a), zm) * Sphere(db / 2) for a in around(nb)]
    sh = [ring(ri + h + 0.08, ro - h, z0 + 0.1, z0 + 0.25), ring(ri + h + 0.08, ro - h, z1 - 0.25, z1 - 0.1)] if shield else []
    return Compound(children=[inner, outer] + balls + sh)


def rotor_bearings(L):
    return ball_bearing(L.rbd, L.rbD, L.rbB, L.z_brA0), ball_bearing(L.rbd, L.rbD, L.rbB, L.z_brB0)


def wave_spring(L):
    """Smalley CM15-L1: flat wire 0.25 x 1.47 edge-wound in three turns, crest to crest, 5.18 high when free, 25 N at 2.57, 9.58 N/mm (published). Drawn squeezed into its room. Drawn with 3.5 waves a turn, which was assumed; the maker's table says 2.5 (published, Smalley catalogue CC2013), to be taken with the next build."""
    z0, z1 = L.z_spr0 + 0.02, L.z_brB0 - 0.02; t, w, turns, waves = 0.25, 1.47, 3, 3.5; ro = L.rbD - 0.1; ri = ro - w; air = 0.02
    n = 28 * turns; q = [2 * pi * turns * i / n for i in range(n + 1)]; lo, hi = 0.0, 1.0
    for _ in range(40):                                                   # wave height that fills the room, neighbouring turns 0.02 apart at the crests
        amp = (lo + hi) / 2; h = [(t + 2 * amp + air) * a / (2 * pi) + amp * cos(waves * a) for a in q]; lo, hi = (lo, amp) if max(h) - min(h) + t > z1 - z0 else (amp, hi)
    low = z0 - min(h); m = n // 12; pt = lambda r, k: Vector(r * cos(q[k]), r * sin(q[k]), low + h[k]); tan = lambda r, k: Vector(-r * sin(q[k]), r * cos(q[k]), (t + 2 * amp + air) / (2 * pi) - amp * waves * sin(waves * q[k]))
    f = [Face.make_surface_from_curves(*(Edge.make_spline([pt(r, k) for k in range(j * m, j * m + m + 1)], tangents=[tan(r, j * m), tan(r, j * m + m)]) for r in (ri, ro))) for j in range(12)]
    p = [extrude(x, t, dir=(0, 0, 1)) for x in f]; return p[0] + p[1:]    # twelve quarter turns: a single face of three turns comes back from STEP with the wrong volume


def circlip(L):
    z0 = L.z_clip0; z1 = z0 + L.c["circlip_t"]
    r = ring(L.rbd - 0.19, L.rbd + 1.1, z0, z1)
    lug = [cyl(1.0, z0, z1, *pol(L.rbd + 1.7, a)) - cyl(0.45, 0, 99, *pol(L.rbd + 1.7, a)) for a in (-0.3, 0.3)]
    return (r + lug) - at(L.rbd, 0, (z0 + z1) / 2) * Box(5, 1.3, 3)


def circlip_washer(L):
    """Between the inner race and the circlip: without it the circlip's turning ears stand 0.02 mm from the outer race, which stands still."""
    return ring(L.rbd + 0.01, L.rbd + 0.5, L.z_brA0 - L.c["clip_washer_t"], L.z_brA0)          # smaller than the inner race, so it touches neither shield nor outer race


def enc_magnet_motor(L):
    return ring(L.rbd - 0.49, L.r_menc, L.z_menc0 + 0.05, L.z_menc1 - 0.05)


def tube_guide(L):
    """Still plastic cap over the turning shaft end: keeps the ankle wires off the rotor and is the rear bush of the wire tube."""
    ro = L.r_menc - 0.15; z0 = L.z_menc0 - 1.0; rf = max(L.rbD + 1.3, ro + 0.5)
    t = rev([(L.tube_ro + 0.03, z0), (ro + 1.0, z0), (ro + 1.0, L.z_bh0 - 0.5), (rf + 1.8, L.z_bh0 - 0.5), (rf + 1.8, L.z_bh0), (ro + 0.45, L.z_bh0), (ro + 0.45, z0 + 0.6), (L.tube_ro + 0.9, z0 + 0.6), (L.tube_ro + 0.03, z0 + 0.6)])
    return cut(t, [Pos(ro + 1.05 + 3, 0, L.z_bh0) * Box(6, 4.2, 3)])                       # notch for the encoder chip


# ------------------------------------------------------------ gear module
def gear_housing(L):
    c = L.c; R = L.R; zs = L.z_st1 + 0.35
    b = rev([(L.r_sp_i, zs), (L.rso - 0.02, zs), (L.rso - 0.02, L.z_joint), (R, L.z_joint), (R, L.z_th1), (L.r_front, L.z_th1), (L.r_front, L.z_ob1 - L.c["proud"]), (L.obD, L.z_ob1 - L.c["proud"]), (L.obD, L.z_ob0),
             (L.ob_out, L.z_ob0), (L.ob_out, L.z_r21 + 1.0), (L.ob_out + 1.0, L.z_r21), (L.r_ring2, L.z_r21), (L.r_ring2, L.z_rim1), (L.r_sp_i, L.z_rim1)])
    t = []
    for a in lug_angles(L):
        t += [Rot(0, 0, deg(a)) * lug_slot(L.r_ring2 - 1, L.r_sp_i + 0.9, 5.0, zs - 1, L.z_rim1 + 0.05, end=SLOT_END), Rot(0, 0, deg(a)) * lug_slot(L.r_ring2 - 1, L.r_lug_o + 0.25, 5.0, L.z_rim1, L.z_neck0 + 0.02, end=SLOT_END)]
    q = [(L.r_ring2 - 1, 3.05), (L.r_ring2, 3.05), (L.r_ring2 + 0.55, 2.5), (L.r_ring2 + 0.55, -2.5), (L.r_ring2, -3.05), (L.r_ring2 - 1, -3.05)]
    from build123d import fillet
    m = prism(q, L.z_rim1 - 0.1, L.z_neck0 + 0.02 + SLOT_END); m = fillet([e for e in m.faces().sort_by(Axis.Z)[-1].edges() if e.center().X > L.r_ring2 - 0.9], SLOT_END)
    t += [Rot(0, 0, deg(a)) * m for a in lug_angles(L)]                                                      # mouth of the slot clears the lug's root
    t += [cyl(1.0, L.z_rim1 - 0.1, L.z_rim1 + 2.4, *pol(L.r_lug, a)) for a in disc_angles(L)]
    t += [cyl(1.8, zs - 1, L.z_rim1, *pol(L.r_lug, a)) for a in disc_angles(L)]                       # scallops for the T6 blade
    t.append(ring(L.r_ring2 - 1, L.r_ring2 + 0.25, L.gauge_z0 - 0.15, L.gauge_z1 + 0.15))             # room for the gauges; also keeps seat grease away from the glued lugs
    t += [cyl(L.S("thigh")["d"] / 2, L.z_th1 - L.c["thigh_t"] + 0.6, L.z_th1 + 1, *pol(thigh_r(L), a)) for a in thigh_angles(L)]
    t += [cyl(L.me["thigh_dowels"]["d_mm"] / 2, L.z_th1 - 4.4, L.z_th1 + 1, *pol(thigh_r(L), a)) for a in thigh_dowel_angles(L)]
    t += [cyl(1.0, L.z_ob1 - 5.0, L.z_ob1 + 1, *pol(keeper_r(L), a)) for a in keeper_angles(L)]
    t += [q * cyl(1.0, -4.2, 0.5) for q in front_joint(L)]
    t += [at(R, a, L.z_joint) * Box(2.0, 8.0, 2.0) for a in (0.0, pi)]
    a, q = L.lead_groove, lead_lug(L); lo, hi = min(a, q) - 0.05, max(a, q) + 0.05
    t.append(sector(L.r_sp_i - 1, L.rso + 1, lo, hi, zs - 1, zs + 1.0))      # gauge leads lie in this notch when the two modules close
    t.append(Rot(0, 0, deg(q)) * lug_slot(L.r_ring2 - 1, L.r_sp_i + 0.9, 3.6, L.z_rim1, L.z_neck0 + 0.45 + SLOT_END / 2))
    zp0, zp1 = L.z_th1 + 3.0, L.z_ob1 - 1.6
    n = L.me["keeper_screws"]["count"]; w = 2 * L.r_front * sin(pi / n) - 5.6                              # outside pockets between the keeper screws
    if L.r_front - L.obD > 3.5 and w > 3: t += [at(L.r_front, a, (max(zp0, L.z_r21 + 0.6) + zp1) / 2) * Box(2 * (L.r_front - L.obD - 2.1), w, zp1 - max(zp0, L.z_r21 + 0.6)) for a in around(n)]
    return cut(b, t)


def ring2(L):
    """Second ring gear. Teeth in front, a slotted sleeve behind them that twists enough to be read by strain gauges, six fitted lugs at the rear."""
    st, r = L.g2, L.r2; c = L.c
    psi = teeth.mesh_planet(L.th_sun2, L.ph2[0], st["z_sun"], st["z_planet"]); th = teeth.mesh_ring(psi, L.ph2[0], st["z_planet"], st["z_ring"])
    rn = max(L.r_ring2 - c["neck_t"], r["rf"] + 0.12); sl = L.r_ring2 - c["relief"]; ro = L.r_ring2 - 0.01                # the sleeve stands 0.15 clear of the housing
    rk = min(rn - 0.1, r["rf"])                                             # the ring that carries the lugs is as thick as the rim
    s = rev([(rk, L.z_r20), (sl, L.z_r20), (sl, L.gauge_z1 + 0.1), (ro, L.gauge_z1 + 0.1), (ro, L.z_r21), (rn + 0.05, L.z_r21), (rn + 0.05, L.z_neck1), (rn, L.z_neck1), (rn, L.z_neck0), (rk, L.z_neck0)])
    w = 2 * pi * L.r_ring2 / 12 * c["neck_open"]
    from build123d import fillet
    hole = Box(6, w, c["neck_l"] - 0.5); hole = fillet(hole.edges().filter_by(Axis.X), 0.4)              # corners R0.4: that is where the peak stress sits
    win = [at(L.r_ring2, a + pi / 12, (L.z_neck0 + L.z_neck1) / 2) * hole for a in web_angles(L)]
    q = [(rn + 0.3, 2.94), (sl, 2.94), (sl + 0.45, 2.49), (L.r_lug_o - 0.2, 2.49), (L.r_lug_o, 2.29)]; q = q + [(x, -y) for x, y in q[::-1]]              # root corners broken by 0.45, tips by 0.2 to clear the slot's rounded corners
    lug = [Rot(0, 0, deg(a)) * prism(q, L.z_r20, L.z_neck0) for a in lug_angles(L)]
    return set_teeth(cut(s, win) + lug, teeth.ring_wire(st["m_mm"], st["z_ring"], st["x_ring"], r["ra"], r["rf"]), rn + 0.05, L.z_neck1, L.z_r21, deg(th))


def torque_gauges(L):
    """Six half bridges on the webs between the lugs, 60 degrees apart."""
    r = L.r_ring2 - L.c["relief"]; w = L.c["gauge_w"] / 2 / r
    return sector(r, r + 0.07, gauge_angles(L)[0] - w, gauge_angles(L)[0] + w, L.gauge_z0, L.gauge_z1), [Rot(0, 0, 60 * i) for i in range(6)]


def gauge_leads(L):
    """Flat lead ring round the lugs' rear side and a flex 0.2 thick that runs back in a groove of the housing bore, over the stator, to the board."""
    a = L.lead_groove; b = lead_lug(L); r = L.rso + 0.05; w = L.flex_w / 2 / L.rso; zn = (L.z_neck0 + L.z_neck1) / 2; ro = L.r_ring2; x = L.r_sp_i + 0.62
    tail = sector(r, r + 0.2, a - w, a + w, L.z_pcb0 - 0.3, L.z_st1 + 0.25) + sector(L.rso - 0.1, r + 0.19, a - w, a + w, L.z_st1 + 0.05, L.z_st1 + 0.25); foot = sector(L.r_board - 1.2, r + 0.19, a - w, a + w, L.z_pcb0 - 0.3, L.z_pcb0 - 0.1)
    link = sector(L.r_sp_i + 0.15, L.rso - 0.06, min(a, b) - 0.004, max(a, b) + 0.004, L.z_st1 + 0.05, L.z_st1 + 0.25)
    down = at(x, b, (L.z_st1 + 0.05 + L.z_neck0 + 0.3) / 2) * Box(0.22, 3.0, L.z_neck0 + 0.3 - L.z_st1 - 0.05)
    over = at((x + ro + 0.02) / 2, b, L.z_neck0 + 0.2) * Box(x - ro - 0.02, 3.0, 0.2)                 # across the front of the lug to the gauges
    band = ring(ro - 0.04, ro + 0.08, zn - 0.9, zn + 0.9) + sector(ro - 0.03, ro + 0.07, b - 1.5 / ro, b + 1.5 / ro, L.z_neck0 + 0.1, zn)
    return Compound(children=[tail, foot, link, down + over, band])


def ring1(L):
    """First ring gear: a plain steel ring, bonded into the 7075 cup."""
    st, r = L.g1, L.r1
    psi = teeth.mesh_planet(L.th_sun1, L.ph1[0], st["z_sun"], st["z_planet"]); th = teeth.mesh_ring(psi, L.ph1[0], st["z_planet"], st["z_ring"])
    f = Face(Wire.make_circle(L.r_ring1), [teeth.ring_wire(st["m_mm"], st["z_ring"], st["x_ring"], r["ra"], r["rf"])])
    return Pos(0, 0, L.z_sh1) * Rot(0, 0, deg(th)) * extrude(f, L.z_ring1f - L.z_sh1, dir=(0, 0, 1))


def ring1_cup(L):
    """7075 cup that reaches back into the rotor with ring 1 in it, and the flat disc that carries it: closes the gearbox off from the motor."""
    r = L.r1; ri = r["rf"] + 0.1; t = L.c["ring1_disc_t"]; ro = L.r_cup; zf = L.z_ring1f; z1 = L.z_rim0
    prof = [(L.r_ring1, L.z_sh0), (ro, L.z_sh0), (ro, z1 - 0.8), (ro + 0.8, z1), (L.r_sp_i - 0.02, z1), (L.r_sp_i - 0.02, L.z_rim1)]
    prof += [(ri, L.z_in1), (ri, zf), (L.r_ring1, zf)]
    b = rev(prof)
    lug = [Rot(0, 0, deg(a)) * lug_slot(L.r_sp_i - 0.35, L.r_sp_i + 0.75, 4.9, z1, L.z_rim1) for a in lug_angles(L)]
    slot = [at(L.r_sp_i + 0.6, lead_lug(L), (z1 + L.z_rim1) / 2) * Box(0.9, 3.4, 3)]          # gauge leads
    return cut(b + lug, [Pos(*pol(L.r_lug, a), z1) * Rot(180, 0, 0) * csk_hole("M2", 3) for a in disc_angles(L)] + slot)


def grease_shield(L):
    """Still plastic shield behind stage one, also its thrust face. The long bore over the rotor sleeve carries a return groove."""
    ri = L.r_hub + 0.15; zc = L.z_sh0 - L.c["shield_collar"]
    b = rev([(ri, zc), (ri + 1.0, zc), (ri + 1.2, L.z_sh0 + 0.02), (L.r_shield - 0.02, L.z_sh0 + 0.02), (L.r_shield - 0.02, L.z_sh1 - 0.02), (ri, L.z_sh1 - 0.02)])
    return cut(b, [ring(ri - 0.1, ri + 0.22, zc + 0.35 + 0.62 * i, zc + 0.65 + 0.62 * i) for i in range(3)])


def planet(L, n):
    st, r = (L.g1, L.r1) if n == 1 else (L.g2, L.r2); pin, nd = (L.pin1, L.nd1) if n == 1 else (L.pin2, L.nd2)
    z0, z1 = (L.z_p10, L.z_p11) if n == 1 else (L.z_p20, L.z_p21); ph = L.ph1 if n == 1 else L.ph2; ths = L.th_sun1 if n == 1 else L.th_sun2
    f = Face(teeth.external_wire(st["m_mm"], st["z_planet"], st["x_planet"], r["pa"]), [Wire.make_circle(pin + nd + 0.01)])
    return extrude(f, z1 - z0), [Location((st["centre_mm"] * cos(a), st["centre_mm"] * sin(a), z0), (0, 0, deg(teeth.mesh_planet(ths, a, st["z_sun"], st["z_planet"])))) for a in ph]


def needles(L, n):
    pin, nd = (L.pin1, L.nd1) if n == 1 else (L.pin2, L.nd2); st = L.g1 if n == 1 else L.g2
    z0, z1 = (L.z_p10, L.z_p11) if n == 1 else (L.z_p20, L.z_p21); ph = L.ph1 if n == 1 else L.ph2
    Z = int(pi / math.asin(nd / (2 * pin + nd))); ln = st["face_mm"] - 0.4
    one = Compound(children=[Pos(*pol(pin + nd / 2 + 0.005, a), st["face_mm"] / 2) * Cylinder(nd / 2 - 0.004, ln) for a in around(Z)])
    return one, [Location((st["centre_mm"] * cos(a), st["centre_mm"] * sin(a), z0)) for a in ph]


def planet_washers(L, n):
    pin, nd = (L.pin1, L.nd1) if n == 1 else (L.pin2, L.nd2); st, r = (L.g1, L.r1) if n == 1 else (L.g2, L.r2); w = L.c["w1"] if n == 1 else L.c["w2"]
    z0, z1 = (L.z_p10, L.z_p11) if n == 1 else (L.z_p20, L.z_p21); ph = L.ph1 if n == 1 else L.ph2
    ro = min(r["pf"] - 0.2, pin + nd + 1.3)
    return ring(pin + 0.05, ro, 0, w), [Location((st["centre_mm"] * cos(a), st["centre_mm"] * sin(a), z)) for a in ph for z in (z0 - w - 0.02, z1 + 0.02)]


def pin(L, n):
    p = L.pin1 if n == 1 else L.pin2; st = L.g1 if n == 1 else L.g2; ph = L.ph1 if n == 1 else L.ph2
    bore = L.pinb1 if n == 1 else L.pinb2
    z0, z1 = (L.z_c1r0, L.z_c1f1 - 0.4) if n == 1 else (L.z_c2r0, L.z_c2f0 + L.pin2_in)
    h = z1 - z0
    return rev([(bore, 0), (p, 0), (p, h - 0.8), (p - 0.21, h), (bore, h)]), [Location((st["centre_mm"] * cos(a), st["centre_mm"] * sin(a), z0)) for a in ph]


def carrier1_front(L):
    """Front plate of carrier 1 with its three posts. The bore is wire cut to the tooth form of sun 2, tips cut short, which plugs in like a spline."""
    st, r = L.g2, L.r2; p1 = L.g1["centre_mm"]; rb = L.r_plug + 0.25
    b = rev([(rb, L.z_c1f0), (L.r_c1, L.z_c1f0), (L.r_c1, L.z_c1f1), (rb, L.z_c1f1)])
    posts = ring(p1 - 0.8, L.r_c1, L.z_c1r1, L.z_c1f0 + 0.01) + ring(p1 - 0.3, L.r_c1 - 1.0, L.z_c1r0, L.z_c1r1 + 0.01)
    posts = cut(posts, [cyl(L.r1["pa"] + 0.45, 0, 99, *pol(p1, a)) for a in L.ph1])
    n = len(L.ph1); sl = slot_tools(carrier_slot(L, 1), [a + pi / n for a in L.ph1], L.z_c1r1, L.z_c1f1 + 1)          # posts carry a few MPa: hollow from the front, whole where the rear plate is welded on
    b = cut(b + posts, sl + [cyl(L.pin1, L.z_c1f0 - 1, L.z_c1f1 - 0.4, *pol(p1, a)) for a in L.ph1] + [cyl(min(L.pin1 - 1.0, 1.6), L.z_c1f0 - 1, L.z_c1f1 + 1, *pol(p1, a)) for a in L.ph1])
    return set_teeth(b, teeth.external_wire(st["m_mm"], st["z_sun"], st["x_sun"], L.r_plug + 0.03, 0.0), rb, L.z_c1f0, L.z_c1f1, deg(L.th_sun2))


def sun2(L):
    """Second sun: a plain pinion, teeth from end to end. On the rear 2 mm the tips are turned down: that end sits in the carrier-1 plate, and the step is its stop."""
    st, r = L.g2, L.r2; b2 = max(L.bore, r["sf"] - max(1.6, 2.0 * st["m_mm"])); z0, z1 = L.z_c1f0, L.z_p21 + 0.2
    f = Face(teeth.external_wire(st["m_mm"], st["z_sun"], st["x_sun"], r["sa"]), [Wire.make_circle(b2)])
    return cut(Pos(0, 0, z0) * Rot(0, 0, deg(L.th_sun2)) * extrude(f, z1 - z0, dir=(0, 0, 1)), [ring(L.r_plug, r["sa"] + 1, z0 - 1, L.z_c1f1)])


def carrier1_rear(L):
    p1 = L.g1["centre_mm"]
    b = ring(L.r_hub + 0.35, L.r_c1, L.z_c1r0, L.z_c1r1)
    posts = cut(ring(p1 - 0.3, L.r_c1 - 1.0, L.z_c1r0 - 1, L.z_c1r1 + 1), [cyl(L.r1["pa"] + 0.45, 0, 99, *pol(p1, a)) for a in L.ph1])
    return cut(b, [posts] + [cyl(L.pin1, 0, 99, *pol(p1, a)) for a in L.ph1])


def thrust_ring(L):
    return ring(L.r2["sa"] + 0.2, min(L.r_c1 - 0.6, L.g2["centre_mm"] - 1.0), L.z_c1f1 + 0.05, L.z_c1f1 + L.thrust_t)


def carrier2(L):
    """Output carrier: rear plate, posts, front plate and bearing hub from one billet; planets go in through the windows."""
    p2 = L.g2["centre_mm"]; rs = max(L.r2["sa"] + 0.45, p2 - L.pin2 - 1.5); zt = L.z_hubf; zw = L.z_c2f0 + L.pin2_in + 0.4
    rear = ring(rs, L.r_c2r, L.z_c2r0, L.z_c2r1)
    front = rev([(L.r_hub2, L.z_c2f0), (L.ob_in, L.z_c2f0), (L.ob_in, L.z_ob0), (L.obd, L.z_ob0), (L.obd, zt - 0.4), (L.obd - 0.4, zt), (L.r_hub3, zt), (L.r_hub3, zw), (L.r_hub2, zw)])
    ro = min(L.r_c2r, L.ob_in)
    posts = cut(ring(p2 - 1.0, ro, L.z_c2r1 - 0.01, L.z_c2f0 + 0.01), [cyl(L.r2["pa"] + 0.6, 0, 99, *pol(p2, a)) for a in L.ph2])
    s = rear + front + posts
    t = [cyl(L.pin2, L.z_c2r0 - 1, L.z_c2f0 + L.pin2_in, *pol(p2, a)) for a in L.ph2] + [cyl(1.5, L.z_c2r0 - 1, zt + 1, *pol(p2, a)) for a in L.ph2]
    t += [cyl(L.S("shank")["d"] / 2, zt - L.shank_depth, zt + 1, *pol(shank_r(L), a)) for a in shank_angles(L)]
    t += [cyl(L.me["shank_dowels"]["d_mm"] / 2, zt - L.dowel_in, zt + 1, *pol(shank_r(L), a)) for a in L.dowel_angles]
    t += [cyl(1.25, zt - 5, zt + 1, *pol(shank_r(L), a)) for a in L.flange_screw_angles]
    n = len(L.ph2); t += slot_tools(carrier_slot(L, 2), [a + pi / n for a in L.ph2], L.z_c2r0 - 1, min(L.z_c2f0, zt - L.shank_depth - 1.5))      # the posts again, from the rear, stopping 1.5 short of the shank threads
    return cut(s, t)


def output_bearing(L):
    """Crossed roller bearing: two rings with a square race and rollers on alternate diagonals."""
    z0, z1 = L.z_ob0, L.z_ob1; zm = (z0 + z1) / 2; pr = L.me["output_bearing"]["pitch_mm"] / 2; d = 2.0; h = d / sqrt(2) + 0.03; gap = 0.25
    inner = rev([(L.obd, z0), (pr - gap, z0), (pr - gap, zm - h + gap), (pr - h, zm), (pr - gap, zm + h - gap), (pr - gap, z1), (L.obd, z1)])
    outer = rev([(L.obD, z0), (pr + gap, z0), (pr + gap, zm - h + gap), (pr + h, zm), (pr + gap, zm + h - gap), (pr + gap, z1), (L.obD, z1)])
    n = int(2 * pi * pr / (d * 1.18)) // 2 * 2
    rol = Cylinder(d / 2, d * 0.93)
    r = Compound(children=[Location((*pol(pr, a), zm), (0, 0, deg(a))) * Rot(0, 45 if i % 2 else -45, 0) * rol for i, a in enumerate(around(n))])
    return inner, outer, r


def output_flange(L):
    z0, z1 = L.z_ob1, L.z_front; ro = L.r_flange
    b = rev([(L.tube_ro + 0.02, z1 - 1.2), (L.r_hub2 - 0.3, z1 - 1.2), (L.r_hub2 - 0.02, z0 - 0.8), (L.r_hub2 - 0.02, z0), (L.ob_in + 0.4, z0), (L.ob_in + 0.4, z0 + 0.3), (ro, z0 + 0.3), (ro, z1), (L.tube_ro + 0.02, z1)]) if False else \
        rev([(L.tube_ro + 0.02, z1 - 1.1), (L.r_hub3 - 1.2, z1 - 1.1), (L.r_hub3 - 1.2, z0 - 0.9), (L.r_hub3 - 0.02, z0 - 0.9), (L.r_hub3 - 0.02, z0), (L.ob_in + 0.4, z0), (L.ob_in + 0.4, z0 + 0.3), (ro, z0 + 0.3), (ro, z1 - 0.5), (ro - 0.2, z1), (L.tube_ro + 0.02, z1)])
    t = [cyl(L.S("shank")["clear"] / 2, z0 - 2, z1 + 1, *pol(shank_r(L), a)) for a in shank_angles(L)]
    t += [cyl(L.me["shank_dowels"]["d_mm"] / 2, z0 - 2, z1 + 1, *pol(shank_r(L), a)) for a in L.dowel_angles]
    t += [Pos(*pol(shank_r(L), a), z1) * csk_hole("M2.5", 4) for a in L.flange_screw_angles]
    t += [cyl(L.tube_ro + 1.02, z1 - 0.8, z1 + 1) - Pos(L.tube_ro + 1.02, 0, z1) * Box(0.68, 9, 4)]
    return cut(b, t)


def bearing_keeper(L):
    z0 = L.z_ob1; z1 = z0 + L.c["keeper_t"]
    b = rev([(L.r_flange + 0.35, z0 + 1.0), (L.r_flange + 0.85, z0 + 0.5), (L.obD - 1.0, z0 + 0.45), (L.obD - 1.0, z0), (L.obD + 0.4, z0), (L.obD + 0.4, z0 + 0.02), (L.r_front, z0 + 0.02), (L.r_front, z1 - 0.4), (L.r_front - 0.4, z1), (L.r_flange + 0.35, z1)])
    return cut(b, [Pos(*pol(keeper_r(L), a), z1) * csk_hole("M2", 3) for a in keeper_angles(L)])


def output_seal(L):
    """PTFE lip washer clamped under the keeper, its inner edge turned out against the flange."""
    z0 = L.z_ob1
    return rev([(L.r_flange + 0.0, z0 + 0.75), (L.r_flange + 0.25, z0 + 0.75), (L.r_flange + 0.6, z0 + 0.42), (L.obD - 1.05, z0 + 0.42), (L.obD - 1.05, z0 + 0.05), (L.r_flange + 0.6, z0 + 0.05), (L.r_flange + 0.25, z0 + 0.32), (L.r_flange, z0 + 0.5)])


def wire_tube(L):
    """Turns with the output. A collar with one flat drops into the flange from the front, so the tube comes out again."""
    zf = L.z_front
    t = rev([(L.tube_ri, L.z_tube0), (L.tube_ro, L.z_tube0), (L.tube_ro, zf - 0.8), (L.tube_ro + 1.0, zf - 0.8), (L.tube_ro + 1.0, zf - 0.02), (L.tube_ri, zf - 0.02)])
    return t - Pos(L.tube_ro + 1.0, 0, zf) * Box(0.7, 9, 4)


def encoder_target(L):
    """Target of the output encoder on the wire tube's rear end: aluminium hub, G10 disc, half-moon of 0.035 copper that the coils etched in the board read. No second magnet to upset the motor encoder. Returns hub, disc, copper."""
    r = L.c["target_r"]; z0, z1 = L.z_tgt0, L.z_tgt1; ro = L.tube_ro; cu = 0.035
    hub = rev([(ro + 0.02, z0 - 0.68), (ro + 1.55, z0 - 0.68), (ro + 1.55, z0 - 0.98), (ro + 3.5, z0 - 0.98), (ro + 3.7, z0 - 0.78), (ro + 3.7, z0), (ro + 0.02, z0)])
    return hub, ring(ro + 0.04, r, z0, z1 - cu), sector(r - 2.9, r - 0.25, rad(172), rad(368), z1 - cu, z1)


def flange_shim(L):
    """Shim ground to the measured gap: lets the flange clamp the inner ring and the hub at once."""
    z1 = L.z_ob1; t = [cyl(L.S("shank")["clear"] / 2, 0, 99, *pol(shank_r(L), a)) for a in shank_angles(L)] + [cyl(L.me["shank_dowels"]["d_mm"] / 2 + 0.1, 0, 99, *pol(shank_r(L), a)) for a in L.dowel_angles] + [cyl(1.4, 0, 99, *pol(shank_r(L), a)) for a in L.flange_screw_angles]
    return cut(ring(L.r_hub3 + 0.05, L.obd - 0.5, z1 - L.c["proud"], z1), t)


def plug_gasket(L):
    """Closed-cell silicone frame round each plug in the rim window."""
    P = L.me["bus_plug"]; w, h = P["wide_mm"], P["high_mm"]; x = sqrt(L.R**2 - (w / 2 + 0.4)**2) - 0.25; z0, z1 = L.z_cov1 + 0.02, L.z_pcb0 + 0.28
    f = Pos(x - 0.9, 0, (z0 + z1) / 2) * Box(1.8, w + 0.76, z1 - z0) - Pos(x - 0.9, 0, L.z_pcb0 - h / 2) * Box(3, w, h) - Pos(x - 5 + 0.1, 0, L.z_pcb0 + 0.5) * Box(10, 40, 1.0)
    return [Rot(0, 0, deg(a)) * f for a in L.plug_angles]


def phases(L):
    """Phase 0, 1, 2 of every tooth, from the star of slots: each phase owns 60 degrees of it and the 60 opposite, wound the other way round."""
    return [int((i * L.m["poles"] / 2 * 360 / L.Q + 1e-6) % 180 // 60) for i in range(L.Q)]


def sensor_valleys(L):
    """One slot for each phase: the valley between two neighbouring coils of that phase, as near as can be to the middle of the motor wires."""
    ph = phases(L); p = 2 * pi / L.Q; mid = L.lead_angles[len(L.lead_angles) // 2]; off = lambda a: abs((a - mid + pi) % (2 * pi) - pi); own = lambda k: [(i + 0.5) * p for i in range(L.Q) if ph[i] == k and ph[(i + 1) % L.Q] == k] or [(i + 0.5) * p for i in range(L.Q) if ph[i] == k]
    return sorted(min(own(k), key=lambda a: (round(off(a), 6), a)) for k in range(3))


def winding_sensors(L):
    """Three glass bead thermistors, one a phase, each laid in the valley between two neighbouring rear end turns of that phase and potted with both, clear of the turning magnets."""
    out = []; r = min(L.cx1 + 1.25, 34.2 * L.R / 40 - 0.62 - 1.1 - 0.15); z = L.z_bh1 + 0.08 + 0.55
    for a in sensor_valleys(L):
        out.append(Compound(children=[at(r, a, z) * Rot(0, 90, 0) * Cylinder(0.55, 2.2)] + [cyl(0.15, L.z_bh1 + 0.04, z, *pol(r + 0.9, a + d)) for d in (-0.011, 0.011)]))
    return out


# ------------------------------------------------------------ rear: board, plug, cover, wires
def board(L):
    b = ring(L.r_board_i, L.r_board, L.z_pcb0, L.z_pcb1)
    t = [cyl(1.1, 0, 99, *pol(L.r_board_screw, a)) for a in board_bosses(L)]
    for a in L.lead_angles:
        for k in (-1, 1): t.append(cyl(0.75, 0, 99, *pol(34.2 * L.R / 40, a + k * 1.25 / 34)))
    return cut(b, t)


def chip(L, r, a, lx, ly, h, side, spin=0.0):
    """Box part on the board. side +1 faces the bulkhead (front), -1 faces the cover."""
    z = L.z_pcb1 + h / 2 if side > 0 else L.z_pcb0 - h / 2
    return at(r, a, z) * Rot(0, 0, spin) * Box(lx, ly, h)


class Placer:
    """Puts parts on the rear face of the board one after the other. A part whose place is taken moves to the nearest free one."""
    def __init__(p, L):
        from shapely.geometry import Point, box
        from shapely import affinity
        p.L, p.A, p.box = L, affinity, box; W = L.me["bus_plug"]; w = W["wide_mm"] / 2 + 0.7; x1 = sqrt(L.R**2 - (W["wide_mm"] / 2)**2) - 0.15; dot = lambda r, a, q: Point(*pol(r, a)).buffer(q)
        p.free = Point(0, 0).buffer(L.r_board - 0.4, 64).difference(Point(0, 0).buffer(L.r_board_i + 0.4, 64)); no = []
        no += [affinity.rotate(box(x1 - W["long_mm"] - 0.7, -w, L.R, w), deg(q), origin=(0, 0)) for q in L.plug_angles]                                   # plugs
        no += [dot(34.2 * L.R / 40, q + k * 1.25 / 34, 1.25) for q in L.lead_angles for k in (-1, 1)] + [dot(L.r_board_screw, q, 2.7) for q in board_bosses(L)]   # lead holes, screw heads
        no += [wire_lane(L, *q) for q in wires(L)]                                                                                                            # where the ankle wires come down
        no.append(affinity.rotate(box(L.r_board - 1.8, -L.flex_w / 2 - 0.3, L.R, L.flex_w / 2 + 0.3), deg(L.lead_groove), origin=(0, 0)))                                                  # pads of the gauge leads
        for q in no: p.free = p.free.difference(q)
    def put(p, name, r, a, lx, ly, h, spin=0.0, must=True, far=9.0):
        """lx along the radius. Tries the asked place, then places further and further away."""
        tries = sorted(((abs(dr) + abs(dt) + (1.5 if sp else 0), dr, dt, sp) for dr in np.arange(-far, far + .1, 0.75) for dt in np.arange(-far, far + .1, 0.75) for sp in (0, 90)), key=lambda t: t[0])
        for _, dr, dt, sp in tries:
            R_, A_ = r + dr, a + dt / max(r + dr, 5.0)
            if R_ < p.L.r_board_i: continue
            q = p.A.rotate(p.box(R_ - lx / 2 - 0.12, -ly / 2 - 0.12, R_ + lx / 2 + 0.12, ly / 2 + 0.12), spin + sp, origin=(R_, 0)); q = p.A.rotate(q, deg(A_), origin=(0, 0))
            if p.free.contains(q): p.free = p.free.difference(q); return chip(p.L, R_, A_, lx, ly, h, -1, spin + sp)
        if must: raise PartError(f"part board: no room for the {name}, raise od_mm in the spec or lower mech.bus_plug.count")
        return None


def board_parts(L):
    """Power parts sit on the rear face and pass their heat through filled vias to bare copper on the front, which lies on the gap pad."""
    s = L.R / 40; out = {}; up = 90; P = Placer(L); many = lambda name, spots, *q, **k: [c for c in (P.put(name, r, a, *q, **k) for r, a in spots) if c is not None]
    rm = min(max(25.3, 25.3 * s), L.r_board - 4.2)                                                       # twelve, two in parallel at each place of the bridge; six on a board too small for that
    n = 12 if rm - 3.1 > 5.45 / rad(14.0) - 0.2 else 6; da = 14.0 if n == 12 else 25.0
    out["mosfet"] = many("bridge transistors", [(rm, rad(up + da * (i - (n - 1) / 2))) for i in range(n)], 6.15, 5.15, 1.0)
    out["brake_switch"] = many("brake switches", [(30.95 * s, a) for a in L.lead_angles], 3.3, 3.3, 1.0)                                        # join the motor wires when the battery is gone
    out["shunt"] = many("current shunts", [(19.6 * s, rad(up + d)) for d in (-50, 0, 50)], 3.18, 6.35, 0.6)
    out["microcontroller"] = many("microcontroller", [(21.5 * s, rad(218))], 7, 7, 0.6); out["gate_driver"] = many("gate driver", [(21.5 * s, rad(190))], 7, 7, 1.0)
    out["can_transceiver"] = many("CAN transceiver", [(30.0 * s, rad(202))], 4.9, 6.0, 1.4)
    out["encoder_chip_motor"] = [chip(L, L.r_board_i + 2.0, 0.0, 3, 3, 0.9, +1)]
    out["encoder_chip_output"] = many("output encoder chip", [(20.5 * s, rad(330))], 4.4, 5.0, 1.1); out["torque_chip"] = many("strain gauge amplifier", [(27.5 * s, rad(322))], 5.0, 6.4, 1.1)
    out["inductor"] = many("inductor", [(29.5 * s, rad(340))], 5, 5, 2.4)
    rr = min(max(33.4 * s, rm + 4.7), L.r_board - 1.8); rim = [(rr, rad(up + d)) for d in np.linspace(-84, 84, 21) if all(abs(rad(up + d) - b) * rr > 3.3 for b in L.lead_angles)]; want = max(6, round(14 * L.spec["peak_torque_Nm"] * L.spec["speed_at_peak_rad_s"] / 1120))       # 14 is what the 1.1 kW machine asks for, assumed
    out["capacitor"] = many("bus capacitors", rim + [(20.0 * s, rad(up + d)) for d in (-72, -30, -20, 20, 30, 72)] + [(30.7 * s, rad(up + d)) for d in (-19, 19, 57)], 2.5, 3.2, 2.5, must=False, far=3.0)
    if len(out["capacitor"]) < want:                                                                    # small board: take any free place, the nearest to the bridge first
        any_ = [(r, rad(up + d)) for d in sorted(range(-180, 180, 6), key=abs) for r in (rr, rm - 5.5, rm, 17.5 * s)]
        for r, a in any_:
            if len(out["capacitor"]) >= want: break
            out["capacitor"] += many("bus capacitors", [(r, a)], 2.5, 3.2, 2.5, must=False, far=1.5)
    if len(out["capacitor"]) < want: raise PartError(f"part board: room for {len(out['capacitor'])} bus capacitors, {want} wanted, raise od_mm in the spec")
    sot = many("small transistors", [(17.0 * s, rad(up + d)) for d in (-88, 88)], 2.4, 2.9, 1.1, must=False)
    spots = [(rm + 3.8, rad(up + da * (i - (n - 1) / 2))) for i in range(n)] + [(r * s, rad(d)) for r in (17.4, 27.0, 31.5) for d in range(176, 242, 7)] + [(r * s, rad(d)) for r in (23.0, 31.8) for d in range(312, 332, 5)]
    out["small_parts"] = sot + many("small parts", spots, 1.0, 0.5, 0.45, must=False, far=3.0)
    return out


def gap_pad(L):
    s = L.R / 40
    p = sector(L.r_board_i + 6.2, min(30.9 * s, L.r_board_screw - 2.9), rad(90 - 85), rad(90 + 85), L.z_pcb1, L.z_bh0)
    return [p]


def bus_plug(L):
    P = L.me["bus_plug"]; l, w, h = P["long_mm"], P["wide_mm"], P["high_mm"]
    x1 = sqrt(L.R**2 - (w / 2)**2) - 0.15
    body = Pos(x1 - l / 2, 0, L.z_pcb0 - h / 2) * Box(l, w, h) - Pos(x1 - 3.0, 0, L.z_pcb0 - h / 2) * Box(6.2, w - 1.4, h - 1.4)
    from build123d import fillet
    pins = [Pos(x1 - 4.5, y, L.z_pcb0 - h / 2) * Rot(0, 90, 0) * Cylinder(1.0, 6.5) for y in (-5.0, 0.0)] + [Pos(x1 - 4.5, y, L.z_pcb0 - h / 2) * Rot(0, 90, 0) * Cylinder(0.45, 6.0) for y in (3.6, 5.6)]
    return [Rot(0, 0, deg(a)) * body for a in L.plug_angles], [Rot(0, 0, deg(a)) * Compound(children=pins) for a in L.plug_angles]


def rear_cover(L):
    c = L.c; sk = L.R - 1.32; z0, z1 = L.z_cov0, L.z_cov1; t = c["cover_t"]; rd = c["dome_r"]
    b = rev([(0, 0), (rd - 3.0, 0), (rd, z0), (sk, z0), (sk, z1 + 3.0), (sk - 1.6, z1 + 3.0), (sk - 1.6, z1), (rd - 0.3, z1), (rd - 3.3, t), (0, t)])
    w = L.me["bus_plug"]["wide_mm"] + 1.0
    tl = [at(sk, a) * Pos(0, 0, z1 + 5.0) * Box(9, w, 10.0) for a in L.plug_angles]
    tl += [q * cyl(1.0, -4.2, 0.5) for q in cover_joint(L)]
    tl += [cyl(0.6, -1, 9, 21.0, 0)]
    wa = math.asin((w - 0.5) / 2 / L.R)
    return cut(b, tl) + [sector(sk - 0.5, L.R - 0.02, a - wa, a + wa, z0, z1) for a in L.plug_angles]


def vent(L): return cyl(3.5, L.z_cov1, L.z_cov1 + 0.3, 21.0, 0)


WIRES = ((0.95, rad(0), 1.15, 0.75), (0.95, rad(245), -0.55, -1.25), (0.42, rad(172), -1.35, 1.35), (0.42, rad(315), 1.35, -1.35))     # radius, way out where the board is large, place in the tube


def wire_lane(L, rw, q, x, y):
    """Strip of the board under one ankle wire that leaves the tube at (x, y) and runs out at angle q."""
    from shapely.geometry import box
    from shapely import affinity
    v, e = -x * sin(q) + y * cos(q), x * cos(q) + y * sin(q)
    return affinity.rotate(box(L.r_board_i, v - rw - 0.35, L.c["target_r"] + 6.4 + e + rw, v + rw + 0.35), deg(q), origin=(0, 0))


def wires(L):
    """WIRES with the way out turned aside where a plug, a board screw or another wire is in it."""
    from shapely.geometry import Point, box
    from shapely import affinity
    W = L.me["bus_plug"]; hw = W["wide_mm"] / 2; x1 = sqrt(L.R**2 - hw**2) - 0.15; out = []
    no = [affinity.rotate(box(x1 - W["long_mm"] - 0.3, -hw - 0.3, L.R, hw + 0.3), deg(a), origin=(0, 0)) for a in L.plug_angles] + [Point(*pol(L.r_board_screw, a)).buffer(2.2) for a in board_bosses(L)]
    for rw, a, x, y in WIRES:
        for d in sorted(np.arange(-90, 91, 3), key=lambda d: (abs(d), d)):
            lane = wire_lane(L, rw, a + rad(float(d)), x, y)
            if not any(lane.intersects(q) for q in no): break
        else: raise PartError("part ankle wires: no way out between the plugs, raise od_mm in the spec or lower mech.bus_plug.count")
        no.append(lane); out.append((rw, a + rad(float(d)), x, y))
    return out


def ankle_wires(L):
    """Two power and two signal wires from pads on the board, round the bend under the dome and out through the tube."""
    from build123d import Circle
    out = []
    for i, (rw, a, x, y) in enumerate(wires(L)):
        c = Vector(x, y, 0); u = Vector(cos(a), sin(a), 0)
        rb = 1.5 + rw; zt = L.z_tube0 + 0.2                                    # the bend is an arc under the tube end
        zl = zt - rb - 0.05 * i; r0 = L.c["target_r"] + 6.0
        p0 = c + u * r0 + Vector(0, 0, L.z_pcb0 - rw - 0.05); p1 = c + u * (r0 - 9.0) + Vector(0, 0, zl); p2 = c + u * rb + Vector(0, 0, zl)
        e = [Edge.make_spline([p0, p1], tangents=[-u, -u]), Edge.make_line(p1, p2),
             Edge.make_three_point_arc(p2, c + u * rb * (1 - sin(pi / 4)) + Vector(0, 0, zl + rb * (1 - cos(pi / 4))), c + Vector(0, 0, zl + rb)), Edge.make_line(c + Vector(0, 0, zl + rb), c + Vector(0, 0, L.z_front + 14))]
        out.append((sweep(Plane(p0, z_dir=-u) * Circle(rw), path=Wire(e)), rw))
    return out


def grommet(L):
    """Silicone plug in the front end of the tube, a hole for each wire: keeps the board bay closed to the shank."""
    b = cyl(L.tube_ri - 0.01, L.z_front - 6, L.z_front - 1.0)
    return cut(b, [cyl(rw + 0.01, L.z_front - 9, L.z_front + 1, x, y) for rw, a, x, y in WIRES])


# ------------------------------------------------------------ cache
def _bare(r):
    """The plain solid, without the modelling history build123d hangs on it (that cannot be stored)."""
    from build123d import Shape
    if isinstance(r, Location): return r
    if isinstance(r, Shape): return Shape.cast(r.wrapped)
    if isinstance(r, dict): return {k: _bare(v) for k, v in r.items()}
    if isinstance(r, (list, tuple)): return type(r)(_bare(x) for x in r) if type(r) in (list, tuple) else [_bare(x) for x in r]
    return r


def _cached(fn):
    """Solids are kept in cad/.cache under a key made of the function's own text, the shared tools and every layout number, so
    a change of one part rebuilds one part and a change of the design rebuilds all that see it."""
    import functools, hashlib, inspect, json, pathlib, pickle, sys
    from build123d.persistence import modify_copyreg
    modify_copyreg()
    here = pathlib.Path(__file__).resolve().parent; me = pathlib.Path(__file__).read_text()
    shared = me[:me.index("# ------------------------------------------------------------ joints shared")] + (here / "teeth.py").read_text()
    joints = me[me.index("# ------------------------------------------------------------ joints shared"):me.index("# ------------------------------------------------------------ motor module")]
    src = inspect.getsource(fn)

    @functools.wraps(fn)
    def run(L, *a):
        lists = {n: v for n, v in vars(L).items() if isinstance(v, (list, tuple))}
        key = hashlib.sha256("|".join([src, shared, joints, repr(a), json.dumps(L.table(), sort_keys=True), repr(lists), json.dumps(L.k, sort_keys=True), json.dumps(L.c, sort_keys=True)]).encode()).hexdigest()[:24]
        d = here / ".cache"; d.mkdir(exist_ok=True); f = d / f"{fn.__name__}-{key}.pkl"
        if f.exists():
            try: return pickle.loads(f.read_bytes())
            except Exception: f.unlink()
        import time; t = time.time()
        from build123d.topology import SkipClean
        try:
            with SkipClean(): r = _bare(fn(L, *a))
        except PartError: raise
        except Exception as e: raise explain(L, fn.__name__ + "".join(f" {x}" for x in a), e) from e
        try:
            f.write_bytes(pickle.dumps(r))
            for old in sorted(d.glob(f"{fn.__name__}-*.pkl"), key=lambda q: q.stat().st_mtime)[:-8]: old.unlink(missing_ok=True)          # the last eight of each part are enough
        except Exception as e: print("  not cached:", fn.__name__, e, file=sys.stderr)
        if time.time() - t > 4: print(f"  {fn.__name__}{a or ''}: {time.time() - t:.0f} s", flush=True)
        return r
    return run


for _n in ("motor_housing stator_core stator_insulation coil jumpers phase_leads rotor_cup magnet sun1 rotor_bearings wave_spring circlip circlip_washer enc_magnet_motor tube_guide "
           "gear_housing ring2 ring1 ring1_cup torque_gauges gauge_leads grease_shield planet needles planet_washers pin carrier1_front sun2 carrier1_rear thrust_ring carrier2 output_bearing output_flange "
           "bearing_keeper output_seal wire_tube encoder_target flange_shim plug_gasket winding_sensors grommet board board_parts gap_pad bus_plug rear_cover vent ankle_wires").split():
    globals()[_n] = _cached(globals()[_n]); CACHED = globals().get("CACHED", []) + [_n]
