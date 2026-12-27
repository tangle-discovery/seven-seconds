"""The links of the robot, in mm, each in its own joint frame (x left, y up, z forward).
Left limbs are drawn; right limbs are the same castings mirrored in x.

Read from photographs of real machines before drawing: dark actuators with pale shells
flared over them, one round cap repeated at every joint, shells split where a hand could
lift them off, slender ankles with bare push rods, soles that are plainly a separate part.
"""
import json, functools
from pathlib import Path
import numpy as np
from sdf import *
REPO = Path(__file__).resolve().parents[2]

# ---- the joint table. motion.json is built to the same numbers.
J = dict(thigh=350., shank=350., hip_half=100., ankle_h=70., waist=90., shoulder_y=315.,
         shoulder_x=185., neck=375., upper_arm=215., forearm=205.,
         elbow_out=6., wrist_out=9.)              # arms hang a little away from the thighs
# ---- the knee: every size from the layout, none kept here. Output flange inboard, rear cover outboard.
LAY = json.load(open(REPO / "cad/out/layout.json"))
FOOT_OFFSET = 10.0          # mm the output bearing's mid plane sits inboard of the foot's centre line; gears allows 15
_zb = (LAY["z_ob0"] + LAY["z_ob1"]) / 2
def KX(z): return _zb - z - FOOT_OFFSET          # actuator z (0 at the rear face) to leg x, left leg
MECH = json.load(open(REPO / "design/knee.json"))["mech"]
R_THIGH = (max(LAY["r_front"], LAY["r_ring2"]) + LAY["R"]) / 2 - .1; R_SHANK = LAY["obd"] - 4.3      # screw circles, as in cad/parts.py thigh_r and shank_r
KNEE_R, X_OUT, X_LAND, X_REAR = LAY["R"], KX(LAY["z_front"]), KX(LAY["z_th1"]), KX(0)
Q = 1.0                                          # triangle budget multiplier


def T(n): return int(n * Q)


def actuator(R, x0, x1, seg=32, bolts=6, flange=True, gland=True, cover=True):
    """Any joint of the family: finned can, flat rear cover with its screws, output flange.
    x0 output face, x1 rear cover; the rear looks outboard."""
    P = [(x0 + 5, 0), (x0 + 5, R * .95), (x0 + 6.5, R)]                       # the fins are painted in the atlas: see FINS
    P += [(x1 - 2.5, R), (x1 - .5, R - 2), (x1 - .5, R * .78), (x1 - 2.5, R * .77), (x1 - 2.5, 0)] if cover else [(x1, R), (x1, 0)]
    out = [from_manifold(revolve(P, 0, seg), "anodised", 30)]
    if cover: out.append(from_manifold(revolve([(x1 - 3, 0), (x1 - 3, R * .72), (x1 - .8, R * .72), (x1, R * .69), (x1, R * .30), (x1 - 2, R * .27), (x1 - 2, 0)], 0, seg), "anodised", 30))
    out += ring_bolts((x1 - .5, 0, 0), R * .87, bolts, 0, 1, r=R * .06, h=1.4, start=.3)
    if flange: out.append(from_manifold(revolve([(x0, 0), (x0, R * .80), (x0 + 6, R * .80), (x0 + 6, 0)], 0, seg), "machined", 30))
    if gland: out.append(from_manifold(revolve([(x1 - 2, 0), (x1 - 2, R * .2), (x1 + 3, R * .18), (x1 + 4, R * .13), (x1 + 4, 0)], 0, 12), "rubber", 30))
    return out


def seat(d, hull, prism, land=6, deep=3):
    """hollow the casting under a cover, leaving a land all round for the cover's edge to sit on"""
    return np.maximum(d, -np.maximum(prism + land, -(hull + deep)))


def lid(cov, hull, prism, r=5):
    """the cover itself: stands proud of the casting, thin, edge rolled over"""
    return np.maximum(smax(cov, prism, r), -(hull + 2.4))


CAP = lambda x, r, seg=26, c=(0, 0, 0): from_manifold(revolve([(x - 3, 0), (x - 3, r), (x + 1.5, r), (x + 3, r - 2), (x + 3, r * .42), (x + 1.6, r * .36), (x + 1.6, 0)], 0, seg, c), "anodised")


# ---------------------------------------------------------------- leg

PART = 59.                                       # the thigh is two castings: they part this far above the knee's axis


def _thigh(g):
    """the field of the whole thigh, socket included; thigh() and socket() each keep their own side of the parting"""
    L = J["thigh"]
    st = [(-L + 14, -3, 12, 13, 32, 2.6), (-290, 0, 13, 29, 40, 2.7), (-232, 2, 13, 42, 50, 2.9), (-165, 3, 10, 50, 57, 3.0),
          (-105, 4, 6, 51, 58, 2.9), (-58, 7, 2, 44, 52, 2.7), (-20, 20, 0, 24, 42, 2.4), (10, 30, 0, 13, 36, 2.2)]
    hull = loft(g, st, 1, 10)
    disc = cyl(g, (33, 0, 0), 46, 12, 0, 4)
    xa, xb = X_LAND - 9, X_LAND + 6                               # seat plate behind the landing face, and the rim round the barrel
    ring = cyl(g, ((xa + xb) / 2, -L, 0), KNEE_R + 10, (xb - xa) / 2, 0, 3)
    ears = box(g, (xa / 2 + xb / 2, -L - 12, 46), ((xb - xa) / 2, 9, 9), 4)      # stop for a straight knee, with its buffer
    d = union(16, hull, disc); d = union(20, d, ring); d = union(8, d, ears)
    # the open outboard side: pocket with its ribs
    open_ = loft(g, [(a, b + 60, c, e + 60, f - 9, max(n, 3)) for a, b, c, e, f, n in st], 1, 6)      # the same outline seen from the side, open outboard
    pocket = np.maximum(open_, np.maximum(12 - g.x, np.maximum(g.y + 74, -(g.y + 283))))
    ribs = union(3, plate(g, (-78, -34), (-150, 58), 2.6, 0, 8, 60), plate(g, (-150, 58), (-222, -36), 2.6, 0, 8, 60),
                 plate(g, (-222, -36), (-290, 40), 2.6, 0, 8, 60), plate(g, (-86, 40), (-150, -50), 2.6, 0, 8, 38))
    ribs = np.maximum(ribs, hull + 5)
    boss = union(3, cyl(g, (30, -150, 44), 8, 21, 0), cyl(g, (30, -222, -26), 8, 21, 0), cyl(g, (30, -88, -24), 8, 21, 0))
    boss = np.maximum(boss, hull + 3)
    d = cut(d, pocket, 5); d = smin(smin(d, ribs, 7), boss, 5)
    clear = cyl(g, (-38, 0, 0), 48, 58, 0, 2)                      # the hip can turns in here
    d = cut(d, clear, 3)
    # painted cover: front and inboard side, a hand's breadth of it, screwed at its corners
    cov = loft(g, [(a, b, c, e + 3.2, f + 3.2, n) for a, b, c, e, f, n in st], 1, 6)
    prism = smax(smax(np.maximum(-(g.y + 268), (g.y + 62) + (g.z - 10) * -.25), 12 + g.x * .55 - g.z, 7), -clear - 2, 3)
    d = seat(d, hull, prism)
    d = cut(d, cyl(g, (xa - 1.2 - 40, -L, 0), 48, 40, 0, 2), 4)                                # room for the shank's plate to turn
    d = cut(d, np.maximum(cyl(g, (xa - 2 - 40, -L, 0), 66, 40, 0, 2), g.z + 8 + (g.y + L) * .15), 6)      # and for the S when the knee is folded
    d = cut(d, cyl(g, (X_LAND + 6 + 40, -L, 0), KNEE_R + 5, 40, 0, 2), 3)                       # nothing overhangs the open barrel
    return d, hull, cov, prism, xa, xb


def thigh(h):
    L = J["thigh"]; g = Grid((-62, -L + PART - 4, -76), (72, 58, 82), h); d, hull, cov, prism, xa, xb = _thigh(g)
    d = smax(d, .3 - (g.y + L - PART), 1.6)
    out = [solid(d, g, "cast", T(2300), [(rod((46.6, 0, 0), 39, 3.4, 0, 48), "machined")])]
    # round cap at the hip: the same cap as every other joint
    out.append(CAP(44, 28))
    out += ring_bolts((43.2, 0, 0), 34, 8, 0, 1, r=2.8, h=2.6)
    out.append(solid(lid(cov, hull, prism), g, "enamel", T(620)))
    for y, x in ((-90, 26), (-90, -30), (-246, 22), (-246, -22)):
        out.append(on_surface(cov, g, (x, y, 90), (0, 0, -1), 3.2, 1.2))
    # the bus: two leads clipped along the pocket, held by a rubber grommet where they leave it. lead_in and lead_free go on from there
    for k, z in enumerate((8, -4)): out.append(sweep([(26, -84, 14 - 11 * k), (33, -120, z - 3), (34, -190, z + 4), (33, -240, z - 6), LEAD[k]], 3.1, 6, "rubber", 13))
    out.append(solid(box(g, (31.5, -272, -14.5), (6.2, 5.5, 10.5), 2.5), g, "rubber", T(90)))
    return out


# ---------------------------------------------------------------- the socket and what belongs to it. Every piece in the thigh's or shank's own frame with the origin in the knee.
# Angles run from straight ahead (0) upwards (90). The machine sits with its x axis forward and its y axis up, plugs down.
AHEAD = lambda deg, r, x=0.: np.array([x, r * np.sin(np.radians(deg)), r * np.cos(np.radians(deg))])
LEAD = [(32., -276., -9.), (32., -276., -20.)]
def cut_wedge():
    """the piece left out of everything that stands still, degrees in the machine's own frame, from cad/out/knee.glb"""
    import struct
    b = open(REPO / "cad/out/knee.glb", "rb").read(); g = json.loads(b[20:20 + struct.unpack("<I", b[12:16])[0]]); f = lambda o: o.get("cut_wedge_deg") if isinstance(o, dict) else None
    return next((f(n.get("extras")) for n in [g, g["scenes"][0], *g["nodes"]] if f(n.get("extras"))), (-67.5, 37.5))


_n = MECH["thigh_screws"]["count"] + MECH["thigh_dowels"]["count"]; _all = [(i + .5) * 360 / _n for i in range(_n)]
SEAT_DOWELS = _all[::_n // MECH["thigh_dowels"]["count"]]; SEAT_SCREWS = [a for a in _all if a not in SEAT_DOWELS]       # the same rule as cad/parts.py thigh_places
HUB_SCREWS = [(i + .5) * 360 / MECH["shank_screws"]["count"] for i in range(MECH["shank_screws"]["count"])]; HUB_DOWELS = [i * 360 / MECH["shank_dowels"]["count"] for i in range(MECH["shank_dowels"]["count"])]
_w = np.degrees(np.arcsin((MECH["bus_plug"]["wide_mm"] + 3.2) / 2 / 32.8)) * 2; PLUGS = [270 + (i - (MECH["bus_plug"]["count"] - 1) / 2) * 33.6 for i in range(MECH["bus_plug"]["count"])]; X_PLUG = KX((LAY["z_plug0"] + LAY["z_pcb0"]) / 2)
SLITS = [(a, 12.) if a else (7.5, 7.) for a in range(0, 360, 30) if not 48 < a < 132]      # angle and length; the one above the straight-knee stop is short


def socket_facts():
    xb = X_LAND + 6 - .6; r = lambda v: round(float(v), 2)
    return dict(what="the empty place for the motor, on thigh_l and mirrored on thigh_r. The motor travels along the thigh's x axis from outboard, output flange first; 0 = landed, in the pose of knee_unit.real_knee.",
        kind="computed", source="cad/robot/parts.py from cad/out/layout.json and design/knee.json", travel_axis=[1, 0, 0],
        mm_left_when=dict(output_flange_passes_the_mouth=r(xb - X_OUT), gear_housing_enters_the_bore=r(X_LAND - X_OUT), barrel_enters_the_rim=r(xb - X_LAND), landed=0),
        bore_radius_mm=r(LAY["r_gh"] + .3), rim_radius_mm=r(KNEE_R + .3), screws=dict(count=len(SEAT_SCREWS), size=MECH["thigh_screws"]["size"], circle_radius_mm=r(R_THIGH), degrees_up_from_ahead=SEAT_SCREWS), dowels_deg=SEAT_DOWELS, hub_screws=dict(count=len(HUB_SCREWS), size=MECH["shank_screws"]["size"], circle_radius_mm=r(R_SHANK)), cut_wedge_deg_up_from_ahead=[r(v) for v in cut_wedge()],
        show=dict(empty=["socket", "socket_cut", "hub", "lead_free"], seated=["socket", "socket_cut", "hub", "lead_in", "seat_screws", "hub_screws"], seated_and_open="as seated, without socket_cut", glow="glow and glow_cut, only while a motor is seated; glow_cut goes with socket_cut; COLOR_0 is its brightness from 0 to 1"))


def _slit(a, x, r0, r1, wide=12., high=3.4):
    """a radial slot through the socket's wall"""
    t = np.linspace(0, np.pi, 7); c = wide / 2 - high / 2; P = np.concatenate([np.stack([high / 2 * np.cos(t), c + high / 2 * np.sin(t)], 1), np.stack([-high / 2 * np.cos(t), -c - high / 2 * np.sin(t)], 1)])
    m = m3.CrossSection([P]).extrude(r1 - r0).translate([0, 0, r0]); d = AHEAD(a, 1); R = np.stack([[1., 0, 0], np.cross(d, [1., 0, 0]), d], 1); return m.transform(np.hstack([R, [[x], [0], [0]]]))


def _pie(a0, a1, r=90, x=60): return extrude([(0, 0)] + [tuple(AHEAD(a, r)[1:]) for a in np.linspace(a0, a1, 12)], 2 * x, 0, (0, 0, 0))


@functools.lru_cache
def socket(h):
    """what the motor goes into: bore, landing face with the bolt circle, pilot rim with its lead-in, slits through the wall. Returns the ring and the slice in front of the machine's cut."""
    L = J["thigh"]; g = Grid((X_LAND - 40, -L - 62, -66), (X_LAND + 42, -L + PART + 4, 66), min(h, .95)); d, *_, xa, xb = _thigh(g); d = smax(d, .3 + (g.y + L - PART), 1.6); g = _shift(g, L)
    R = KNEE_R; land = X_LAND; turn = lambda P, m="machined": (revolve(P, 0, 72), m)
    cuts = [turn([(land, 0), (land, R + .3), (land + 2.4, R + .3), (land + 6.2, R + 3.2), (land + 30, R + 3.2), (land + 30, 0)]), (rod((0, 0, 0), LAY["r_gh"] + .3, 40, 0, 72), "machined"),
            turn([(land - .7, R - .9), (land - .7, R + .3), (land + .4, R + .3), (land + .4, R - .9)]),                       # undercut, so the barrel lands flat
            turn([(xb - .6, 0), (xb - .6, R + 7.4), (xb + 5, R + 7.4), (xb + 5, 0)]), turn([(xa + .8, 0), (xa + .8, R + 3), (xa - 5, R + 3), (xa - 5, 0)]),
            turn([(xa + .7, LAY["r_gh"]), (xa + .7, LAY["r_gh"] + 1.5), (xa + 2.0, LAY["r_gh"] + .2), (xa + 2.0, LAY["r_gh"] - 1)])]
    cuts += [(rod(AHEAD(a, R_THIGH, 0), 1.45, 30, 0, 14), "machined") for a in SEAT_SCREWS] + [(rod(AHEAD(a, R_THIGH, land), MECH["thigh_dowels"]["d_mm"] / 2 + .03, 4.6, 0, 16), "machined") for a in SEAT_DOWELS]
    cuts += [(_slit(a, (xa + land) / 2 + .2, 30, 80, w), "machined") for a, w in SLITS]
    cuts += [(brick(AHEAD(-90, R + 5.6, xb - .6), (.45, 2.4, .35)), "machined")]                                                # one scribed line: this side down
    a0, a1 = cut_wedge(); rest, cut_ = solid(d, g, "cast", T(2600), cuts, slice_=(_pie(a0, a1), _pie(a0 + .15, a1 - .15)))
    ear = from_manifold(rod(((xa + xb) / 2, -23, 47), 6, 3.5, 1, 14), "rubber"); return [rest], [cut_, ear]


def _shift(g, dy):
    import copy
    q = copy.copy(g); q.lo = g.lo + [0, dy, 0]; q.y = g.y + np.float32(dy); return q


def seat_screws(): xa = X_LAND - 9; return [bolt(AHEAD(a, R_THIGH, xa + .8), (-1, 0, 0), 2.3, 2.5, 8) for a in SEAT_SCREWS]
def hub_screws(): return [bolt(AHEAD(a, R_SHANK, X_OUT - 7.5 - 4.6), (-1, 0, 0), 3.5, 3.4, 8) for a in HUB_SCREWS]


def hub():
    """turned disc let into the shank's plate: the output flange lands here"""
    rf = LAY["r_flange"]; x = X_OUT; b = revolve([(x - 9, 5.6), (x - 9, rf - 2), (x - 2.6, rf - 2), (x - 2.6, 36.2), (x - 1.6, 36.6), (x - 1.3, 36.2), (x - 1.3, rf + .3), (x - .3, rf - .1), (x, rf - .5), (x, 6.6), (x - 1, 5.6)], 0, 60)
    for a in HUB_SCREWS: b -= rod(AHEAD(a, R_SHANK, x), 2.25, 7.5, 0, 14); b -= rod(AHEAD(a, R_SHANK, x), 2.25, .5, 0, 14, 2.9)
    for a in HUB_DOWELS: b -= rod(AHEAD(a, R_SHANK, x), MECH["shank_dowels"]["d_mm"] / 2 + .03, 6, 0, 16)
    b -= revolve([(x - .35, 11), (x - .35, 14.5), (x + 1, 14.5), (x + 1, 11)], 0, 48)                                              # relief, so it seats on its rim
    return [from_manifold(b, "machined", 30)]


def _plug(p, d, side):
    """half of an XT30: yellow body, pins inside, a sleeve of heat shrink. p: where it meets, d: the way its cable leaves, side: its long side"""
    d = np.array(d, float); s = np.array(side, float); s -= d * (s @ d); s /= np.linalg.norm(s); R = np.stack([s, np.cross(d, s), d], 1); put = lambda m: m.transform(np.hstack([R, np.array(p, float)[:, None]]))
    w, t = MECH["bus_plug"]["wide_mm"] / 2, MECH["bus_plug"]["high_mm"] / 2 + .4; P = [(-w, -t), (w - 1.8, -t), (w, -t + 1.8), (w, t - 1.8), (w - 1.8, t), (-w, t)]
    return [from_manifold(put(m3.CrossSection([P]).extrude(10).translate([0, 0, .2])), "plug"), from_manifold(put(m3.CrossSection([[(k * .82, v * .72) for k, v in P]]).extrude(3.2).translate([0, 0, 10])), "rubber")]


def lead_in():
    """the two bus leads, from the thigh's grommet round the back of the barrel into the plugs in its rear rim"""
    out = []; R = KNEE_R; up = np.array([0, J["thigh"], 0.]); xs = (X_PLUG + 2.6, X_PLUG - 4.6)
    for k, a in enumerate(PLUGS):
        p = AHEAD(a, R - .4, X_PLUG); d = AHEAD(a, 1); out += _plug(p, d, np.cross(d, [1., 0, 0])); r = (R + 8.5, R + 8.8)[k]; x = xs[k]; far = k * 7
        out.append(sweep([np.array(LEAD[k]) + up, AHEAD(118 + k * 4, r + 5, 34 + k * 1), AHEAD(150, r + 1, x), AHEAD(180, r, x), AHEAD(208, r + 1, x), AHEAD(232 + 6 * k, r + 6 + far, x)] + ([AHEAD(256, r + 13, x + 1)] if k else []) + [AHEAD(a - 5 + 1 * k, R + 21 - 0 * k, X_PLUG), AHEAD(a, R + 12.5, X_PLUG)], 3.1, 7, "rubber", 30))
    c = AHEAD(172, R + 8.6, X_PLUG - 1); out.append(from_manifold(brick(c, (7.6, 1.6, 4.1)), "polymer")); return out


def lead_free():
    """the same leads with nothing to go to: they hang behind the opening, clear of the motor's way in"""
    out = []; up = np.array([0, J["thigh"], 0.])
    for k in (0, 1):
        e = [(46., -38., -55.), (37., -20., -63.)][k]; d = np.array([[-.10, .97, .10], [.12, .97, -.10]][k]); d /= np.linalg.norm(d); q = np.array(e)
        out.append(sweep([np.array(LEAD[k]) + up, (38 + 3 * k, 56 - 2 * k, -30 - 9 * k), (47 - 4 * k, 30, -46 - 9 * k), q + d * 26, q + d * 12.5], 3.1, 7, "rubber", 18)); out += _plug(q, d, (.8, 0, -.5))
    return out


def glow(front):
    """Strips that stand a hair in front of the metal inside the seams: those in front of the machine's cut (front), or the others. Returns V, F and a brightness for every corner."""
    a0, a1 = cut_wedge(); mine = lambda a: (a0 <= (a + 180) % 360 - 180 <= a1) == front
    V, F, B = [], [], []; R = KNEE_R; land = X_LAND; xa = land - 9
    def quads(rows, br, closed):
        o = sum(map(len, V)); n = len(rows[0])
        for r_, b in zip(rows, br): V.append(np.array(r_)); B.append(np.full(n, b))
        for i in range(len(rows) - 1):
            for j in range(n if closed else n - 1): a, b = o + i * n + j, o + i * n + (j + 1) % n; F.extend([(a, b, b + n), (a, b + n, a + n)])
    t = np.linspace(a0, a1, 22) if front else np.linspace(a1, a0 + 360, 52)
    quads([[AHEAD(a, r, x) for a in t] for r, x in ((R + .10, land + 2.3), (R + .34, land + 2.55), (R + 1.5, land + 4.05), (R + 2.6, land + 5.5))], (1., .85, .34, .06), False)      # round the barrel, spilling up the lead-in
    quads([[AHEAD(a, r, x) for a in t] for r, x in ((LAY["r_gh"] + .28, xa + 2.0), (LAY["r_gh"] + .9, xa + 1.35), (LAY["r_gh"] + 1.5, xa + .72))], (.8, .4, .08), False)                    # the inboard edge of the bore
    xm = (xa + land) / 2 + .2; k = np.linspace(0, np.pi, 5); hi = 3.4; oval = lambda c: np.concatenate([np.stack([hi / 2 * np.cos(k), c + hi / 2 * np.sin(k)], 1), np.stack([-hi / 2 * np.cos(k), -c - hi / 2 * np.sin(k)], 1)]) * .97
    for a, w in [s for s in SLITS if mine(s[0])]:
        o = oval(w / 2 - hi / 2); d = AHEAD(a, 1); s = np.cross(d, [1., 0, 0]); ring = lambda r: [np.array([xm + p, 0, 0]) + s * q + d * r for p, q in o]; n0 = sum(map(len, V)); quads([ring(LAY["r_gh"] + .6), ring(41.), ring(48.5)], (1., .45, .05), True)
        V.append(np.array([[xm, 0, 0] + d * (LAY["r_gh"] + .6)])); B.append(np.array([1.])); m = len(o); F.extend([(n0 + m * 3, n0 + (j + 1) % m, n0 + j) for j in range(m)])
    return np.vstack(V), np.array(F), np.concatenate(B)


def knee_unit(h=None):
    """The outside of our actuator as the layout draws it: every radius and plane is read from cad/out/layout.json."""
    L = LAY; f = lambda pts: [(KX(z), r) for z, r in pts]; R = L["R"]; zf = L["z_front"]
    out = [from_manifold(revolve(f([(L["z_joint"] + .25, 0), (L["z_joint"] + .25, R - .5), (L["z_joint"] - .3, R), (L["z_cov1"] + 3.2, R), (L["z_cov1"] + 3.2, 0)]), 0, 42), "knee", 30),
           from_manifold(revolve(f([(zf - .8, 0), (zf - .8, L["r_front"] - .6), (zf - 1.4, L["r_front"]), (L["z_th1"], L["r_front"]), (L["z_th1"], R - .4), (L["z_th1"] - .4, R), (L["z_joint"] + .6, R), (L["z_joint"] + .1, R - .5), (L["z_joint"] + .1, 0)]), 0, 42), "knee", 30),
           from_manifold(revolve(f([(L["z_cov1"] + 3, 0), (L["z_cov1"] + 3, R - .5), (L["z_cov1"] + 2.6, R), (L["z_cov0"] + .8, R), (L["z_cov0"], R - .8), (L["z_cov0"], 14.5), (.4, 11), (0, 10), (0, 0)]), 0, 42), "knee", 14),
           from_manifold(revolve(f([(zf, 0), (zf, L["r_flange"] - .4), (zf - .4, L["r_flange"]), (zf - 1.2, L["r_flange"]), (zf - 1.2, 0)]), 0, 32), "machined", 30)]
    a = MECH["joint_screws"]["count"]; b = MECH["cover_screws"]["count"]; k = MECH["keeper_screws"]["count"]
    for n, z in ((b, 5.2),):                                         # radial screws round the barrel
        for i in range(n): t = 2 * np.pi * (i + .5) / n; d = np.array([0, np.sin(t), np.cos(t)]); out.append(bolt(np.array([KX(z), 0, 0]) + d * (R - .1), d, 1.9, .35, 6))
    out += ring_bolts((KX(zf - .8), 0, 0), (L["obD"] + L["r_front"]) / 2, k, 0, -1, r=1.9, h=.3, seg=6)
    return out


def on_surface(d, g, p, direc, r, h, mat="steel"):
    """march from p along direc to the field's surface and seat a screw there"""
    p = np.array(p, float); direc = np.array(direc, float)
    d = np.broadcast_to(d, tuple(g.n)); s = p + direc * np.arange(0, 220, .5)[:, None]
    inside = np.all((s >= g.lo) & (s <= g.lo + g.h * (g.n - 1)), axis=1)
    f = np.where(inside, sdf_sample(d, g, s), 9); i = int(np.argmax(f < 0)); q = s[i]
    n = sdf_grad(d, g, q[None])[0]; n /= np.linalg.norm(n)
    return bolt(q - n * .2, n, r, h, 8, mat)


from scipy.interpolate import PchipInterpolator   # noqa: E402
from sdf import _sample as sdf_sample, _grad as sdf_grad   # noqa: E402

CR = np.array([0, 0, -34.])                      # crank arm and heel horn: the same vector, so the rod stays true
ROD_A = (np.array([49., -128, -14]), np.array([31., -350, 0]))
ROD_B = (np.array([-45., -188, -12]), np.array([-31., -350, 0]))


def shank(h):
    L = J["shank"]; g = Grid((-58, -L - 26, -72), (60, 46, 62), h)
    XD = X_OUT - 7.5                                               # the plate that bolts to the output flange; below it the S back to the foot's line
    st = [(-330, 0, 0, 20, 19, 2.6), (-285, 0, 0, 22, 23, 2.7), (-240, 0, -4, 28, 31, 2.8), (-190, 0, -8, 36, 43, 2.9),
          (-140, -1, -9, 41, 47, 2.9), (-108, -3, -6, 37, 45, 2.9), (-78, XD + 8, -2, 18, 39, 2.9), (-46, XD, 0, 6.6, 35, 3), (6, XD, 0, 6, 30, 2.6)]
    hull = loft(g, st, 1, 8)
    disc = cyl(g, (XD, 0, 0), 37, 6, 0, 2.5)
    d = union(12, hull, disc)
    lugs = union(0, cyl(g, (17.5, -L, 0), 17, 5.5, 0, 2), cyl(g, (-17.5, -L, 0), 17, 5.5, 0, 2),
                 box(g, (17.5, -L + 14, 0), (5.5, 16, 14), 2), box(g, (-17.5, -L + 14, 0), (5.5, 16, 14), 2))
    d = union(9, d, lugs)
    open_ = loft(g, [(a, b, c, e + 60, f - 6.5, max(n, 3)) for a, b, c, e, f, n in st], 1, 6)
    slot = lambda s: np.maximum(open_, np.maximum(5 - s * g.x, np.maximum(g.y + 216, -(g.y + 318))))
    d = cut(cut(d, slot(1), 3), slot(-1), 3)
    ribs = np.maximum(union(2, plate(g, (-214, 26), (-262, -24), 2.4, 0, -30, 30), plate(g, (-262, -24), (-318, 18), 2.4, 0, -30, 30)), hull + 3.5)
    d = smin(d, ribs, 5)
    # radiused relief for the thigh's clamp ring, and the turning circle of the foot lug
    d = cut(d, cyl(g, (X_OUT - 2.2 + 60, 0, 0), KNEE_R + 13.5, 60, 0, 3), 2)
    # the S is an I-beam: sunk web, thick flanges fore and aft
    web = loft(g, [(a, b, c, e + 30, f - 9, 3.2) for a, b, c, e, f, n in st], 1, 6)
    for s in (1, -1): d = cut(d, np.maximum(np.maximum(web, -(s * (g.x - S_mid(g, st)) - S_half(g, st) + 3.4)), np.maximum(g.y + 44, -(g.y + 97))), 3)
    d = cut(d, np.maximum(cyl(g, (0, -L, 0), 19.5, 11.8, 0), -200))
    cov = loft(g, [(a, b, c, e + 3, f + 3, n) for a, b, c, e, f, n in st], 1, 6)
    prism = smax(smax(np.maximum(-(g.y + 246), g.y + 102 - g.z * .12), 9 + np.abs(g.x) * .12 - g.z, 6), -cyl(g, (X_OUT + 58, 0, 0), KNEE_R + 16, 60, 0, 3), 3)
    d = seat(d, hull, prism)
    cuts = [(rod((XD - 7.6, 0, 0), 32, 3, 0, 44), "machined"), (rod((XD, 0, 0), 8, 20, 0, 20), "machined"),
            (rod((0, -128, -14), 27.3, 60, 0, 40), "machined"), (rod((0, -188, -12), 22.3, 60, 0, 36), "machined"),
            (rod((25, -L, 0), 13, 3, 0, 28), "machined"), (rod((-25, -L, 0), 13, 3, 0, 28), "machined")]
    out = [solid(d, g, "cast", T(2700), cuts)]
    # the ankle leads come out of the hollow shaft here and run down inside the S
    for dz, r in ((2.6, 2.3), (-2.6, 1.7)): out.append(sweep([(XD, 0, dz * .7), (XD - 12, -5, dz), (XD - 15, -24, dz + 1), (-35.5, -56, dz + 3), (-36.5, -84, dz + 2), (-41, -106, dz), (-32, -124, dz - 2)], r, 5, "rubber", 13))
    # two ankle motors lie across the calf, caps showing on both flanks
    for (y, z, r, w) in ((-128, -14, 27, 45), (-188, -12, 22, 41)):
        a = [(x, q) for x, q in ((-w, 0), (-w, r * .74), (-w + 1.6, r * .78), (-w + 1.6, r * .93), (-w + 4, r), (w - 4, r), (w - 1.6, r * .93), (w - 1.6, r * .78), (w, r * .74), (w, 0))]
        out.append(from_manifold(revolve(a, 0, 26, (0, y, z)), "anodised"))
        for s in (1, -1): out += ring_bolts((s * (w - 1.8), y, z), r * .855, 5, 0, s, r=1.8, h=1.3, start=.5, seg=6)
    for (c, _), s, r in ((ROD_A, 1, 12), (ROD_B, -1, 11)):
        x = c[0]; m = rod((x, c[1], c[2]), r, 4, 0, 18) + rod((x, c[1], c[2] + CR[2]), 7.5, 4, 0, 12) + \
            extrude([(-r * .8, 0), (r * .8, 0), (6.5, CR[2]), (-6.5, CR[2])], 6.4, 0, (x, c[1], c[2]))
        out.append(from_manifold(m, "machined")); out.append(bolt((x + s * 3.8, c[1], c[2]), (s, 0, 0), 4.5, 3))
    out.append(from_manifold(revolve([(-28, 0), (-28, 6), (-22, 8), (22, 8), (28, 6), (28, 0)], 0, 20, (0, -L, 0)), "steel"))
    pad = np.maximum(np.maximum(cov - 2.2, -(cov + 2)), np.maximum(np.abs(g.y + 150) - 34, np.abs(g.x) - 13)) - 1.2
    out.append(solid(lid(cov, hull, prism), g, "enamel", T(500)))
    out.append(solid(smax(pad, -g.z, 1), g, "rubber", T(110)))
    for y, x in ((-116, 26), (-116, -26), (-228, 17), (-228, -17)):
        out.append(on_surface(cov, g, (x, y, 60), (0, 0, -1), 2.6, 1.1))
    return out


def S_mid(g, st): st = np.array(sorted(st)); return PchipInterpolator(st[:, 0], st[:, 1])(np.clip(g.y, st[0, 0], st[-1, 0])).astype(np.float32)
def S_half(g, st): st = np.array(sorted(st)); return PchipInterpolator(st[:, 0], st[:, 3])(np.clip(g.y, st[0, 0], st[-1, 0])).astype(np.float32)


def pushrod(which):
    """ankle rod: node origin at its upper pin. top and bottom pins move together."""
    c, a = ROD_A if which == "a" else ROD_B
    p = c + CR; q = a + CR; s = 1 if which == "a" else -1; v = q - p; n = v / np.linalg.norm(v)
    out = [sweep([n * 9, v * .5, v - n * 9], 3.3, 7, "machined", 2),
           sweep([n * 9, n * 26], 5, 6, "steel", 2), sweep([v - n * 26, v - n * 9], 5, 6, "steel", 2)]
    for e in ((0, 0, 0), v):
        out.append(from_manifold(revolve([(-4, 4), (-4, 9), (4, 9), (4, 4)], 0, 12, np.array(e) + (s * 8.2, 0, 0)), "steel"))
        out.append(from_manifold(rod(np.array(e) + (s * 6, 0, 0), 3.8, 8, 0, 8), "steel"))
    return [q_ for q_ in out]


def foot(h):
    A = J["ankle_h"]; g = Grid((-52, -A - 4, -74), (52, 24, 154), h)
    up = loft(g, [(-62, 0, -52, 26, 10, 2.8), (-35, 0, -47, 31, 15, 2.6), (0, 0, -44, 33, 19, 2.4), (35, 0, -47, 37, 15, 2.5),
                  (75, 0, -50, 40, 11, 2.7), (115, 0, -52, 40, 8, 2.8), (139, 0, -53, 32, 6, 2.6)], 2, 7)
    up = np.maximum(up, -(g.y + 56.5))
    post = union(6, cyl(g, (0, 0, 0), 16.5, 10.6, 0, 2), box(g, (0, -22, 0), (10.6, 22, 14), 3))
    horn = union(6, capsule(g, (22, -46, -26), (31, -2, -34), 8, 6.5), capsule(g, (-22, -46, -26), (-31, -2, -34), 8, 6.5))
    horn = union(4, horn, cyl(g, (31, 0, -34), 8.5, 4, 0, 1), cyl(g, (-31, 0, -34), 8.5, 4, 0, 1))
    toe = [plate(g, (34, 0), (112, x), 2, 1, -52, -36) for x in (-22, 0, 22)]
    toe = np.maximum(union(2, *toe), up - 3.2)
    d = union(10, up, post); d = union(8, d, horn); d = smin(d, toe, 5)
    cuts = [(rod((0, 0, 0), 8.2, 20, 0, 24), "machined"), (rod((31 + 5.5, 0, -34), 10, 1.5, 0, 20), "machined"), (rod((-31 - 5.5, 0, -34), 10, 1.5, 0, 20), "machined"),
            (rod((31, 0, -34), 3.8, 20, 0, 14), "machined"), (rod((-31, 0, -34), 3.8, 20, 0, 14), "machined")]
    out = [solid(d, g, "cast", T(1000), cuts)]
    plan = loft(g, [(-65, 0, -62, 25, 40, 2.6), (-40, 0, -62, 33, 40, 2.6), (0, 0, -62, 35, 40, 2.6), (40, 0, -62, 39.5, 40, 2.6),
                    (85, 0, -62, 42.5, 40, 2.6), (122, 0, -62, 40, 40, 2.6), (145, 0, -62, 27, 40, 2.4)], 2, 12)
    lift = np.maximum(g.z - 96, 0) ** 2 * .0036 + np.maximum(-44 - g.z, 0) ** 2 * .012
    sole = smax(plan, np.maximum(-(g.y + A) + lift, g.y + 57), 2.5)
    toecap = np.maximum(np.maximum(plan + .5, -(g.y + A) + lift), np.maximum(g.y + 44 - (g.z - 118) * -.25, 118 - g.z))
    sole = union(3, sole, toecap)
    tread = [brick((0, -A, z), (60, 2.4, 2)) for z in range(-30, 100, 26)]
    out.append(solid(sole, g, "rubber", T(420), [(sum_m(tread), "rubber")]))
    for x, z in ((24, 62), (-24, 62), (20, -44), (-20, -44)):
        out.append(on_surface(up, g, (x, 20, z), (0, -1, 0), 3.2, 2))
    return out


def sum_m(ms):
    import manifold3d as m3
    return m3.Manifold.batch_boolean(ms, m3.OpType.Add)


# ---------------------------------------------------------------- trunk

def pelvis(h):
    g = Grid((-88, -84, -72), (88, 72, 74), h)
    ax = np.abs(g.x)
    hub = loft(g, [(-70, 0, -2, 14, 18, 2.4), (-46, 0, 0, 27, 34, 2.6), (-10, 0, 0, 42, 48, 2.9), (30, 0, 0, 52, 52, 3), (60, 0, 0, 50, 48, 2.8)], 1, 8)
    gs = mirror_grid(g)
    ring = cyl(gs, (66, 0, 0), 50, 11, 0, 3)
    port = box(g, (0, 8, 46), (27, 33, 12), 8)
    d = union(18, hub, ring); d = union(9, d, port)
    ribs = union(2, plate(gs, (14, 40), (62, 34), 2.6, 2, -44, 44), plate(gs, (12, -40), (62, -30), 2.6, 2, -40, 40))
    d = smin(d, np.maximum(ribs, np.abs(g.z) - 40), 7)
    cuts = [(rod((s * 80, 0, 0), 41.3, 45, 0, 40), "machined") for s in (1, -1)] + [(brick((0, 8, 60), (21, 27, 3.4)), "machined"), (rod((0, 62, 0), 40, 5, 1, 40), "machined")]
    out = [solid(d, g, "cast", T(1500), cuts)]
    for s in (1, -1):
        can = actuator(41, 32, 118, seg=36, bolts=0, flange=False, gland=False, cover=False)
        out += [q if s > 0 else flip(q) for q in can]
    # power inlet under a rubber flap: where the charger goes in
    out.append(from_manifold(brick((0, 8, 57.5), (19.5, 25.5, 3)), "anodised"))
    out.append(solid(box(g, (0, 2, 61), (12, 13, 4), 3), g, "rubber", T(90)))
    out += [bolt((x, y, 60.5), (0, 0, 1), 2.6, 1.8) for x in (-15, 15) for y in (-13, 29)]
    # waist: yaw ring, then the pitch can across it
    out.append(from_manifold(revolve([(52, 0), (52, 46), (58, 47), (59, 44.5), (61, 44.5), (62, 47), (66, 47), (68, 44), (68, 0)], 1, 36), "anodised"))
    out.append(from_manifold(revolve([(-46, 0), (-46, 26), (-44.5, 28), (-44.5, 32), (-42, 34), (42, 34), (44.5, 32), (44.5, 28), (46, 26), (46, 0)], 0, 32, (0, J["waist"], 0)), "anodised"))
    out.append(from_manifold(brick((0, 72, 0), (30, 12, 26)), "anodised"))
    return out


class mirror_grid:
    """draw one side, get both"""
    def __init__(s, g): s.x, s.y, s.z, s.n, s.lo, s.h = np.abs(g.x), g.y, g.z, g.n, g.lo, g.h


def flip(p): return Piece(p.V * [-1, 1, 1], p.F[:, ::-1], p.N[:, ::-1] * [-1, 1, 1], p.M)


def torso(h):
    g = Grid((-238, 18, -112), (238, 404, 116), h * 1.15); gs = mirror_grid(g)
    Y = J["shoulder_y"]; X = J["shoulder_x"]
    st = [(42, 0, 0, 58, 42, 2.8), (80, 0, 2, 82, 62, 3), (140, 0, 5, 99, 76, 3.1), (210, 0, 7, 118, 87, 3.1), (270, 0, 5, 133, 90, 3),
          (318, 0, 0, 134, 84, 2.9), (352, 0, -4, 104, 68, 2.6), (376, 0, -6, 54, 46, 2.3)]
    hull = loft(g, st, 1, 10)
    yoke = loft(gs, [(0, 352, -4, 24, 62, 2.6), (70, 357, -4, 22, 60, 2.6), (140, 368, -2, 17, 54, 2.7), (190, 373, 0, 13, 50, 2.8), (224, 370, 0, 9, 42, 2.6)], 0, 8)
    ears = union(4, cyl(gs, (54, 0 + 0, 0), 34, 6, 0, 2), box(gs, (54, 30, 0), (6, 34, 30), 4))
    d = union(22, hull, yoke)
    arm = np.maximum(cyl(gs, (X, Y, 0), 46.5, 34, 0, 2), -400)
    d = cut(d, arm, 4)
    d = union(10, d, cyl(gs, (140, Y, 0), 46, 12, 0, 3))
    d = np.where(True, d, d)
    # chest plate, split above the drive boards
    cov = loft(g, [(a, b, c, e + 3.2, f + 3.2, n) for a, b, c, e, f, n in st], 1, 6)
    prism = smax(np.maximum(-(g.y - 88), g.y - 338 + gs.x * .12), np.maximum(26 + np.maximum(gs.x - 60, 0) * .1 - g.z, gs.x - (44 + (g.y - 88) * .30)), 9)
    # shoulder saddles: thick, domed, soft edged, made to be leaned on
    sad = loft(gs, [(80, 352, -4, 22, 58, 2.3), (120, 363, -3, 28, 61, 2.35), (160, 369, -1, 30, 61, 2.4), (200, 367, 0, 30, 57, 2.4), (228, 357, 0, 27, 50, 2.3), (247, 344, 0, 18, 38, 2.2)], 0, 12)
    sad = smax(sad, -cyl(gs, (X + 30, Y, 0), 48, 90, 0), 3); sad = smax(sad, 350 - g.y, 4)
    under = np.minimum(hull, yoke); d = seat(seat(d, hull, prism), under, sad)
    cuts = [(rod((s * 156, Y, 0), 38.3, 26, 0, 44), "machined") for s in (1, -1)] + [(rod((0, 384, -6), 31, 8, 1, 32), "machined")]
    # flanks: deep upright slots between ribs, the drive boards breathe through them
    for s in (1, -1):
        for i, z in enumerate((-46, -30, -14, 2, 18)):
            sl = brick((0, 176, z), (22, 66 - 3 * abs(i - 2), 4.6)).translate([0, 0, 0]).transform(np.array([[1, np.sin(.155) * 1., 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]], float))
            cuts.append((sl.translate([79, 0, 0]) if s > 0 else sl.translate([79, 0, 0]).mirror([1, 0, 0]), "cast"))
    out = [solid(d, g, "cast", T(2900), cuts)]
    for s in (1, -1):
        out.append(from_manifold(rod((s * 54, 0, 0), 33, 5, 0, 28) + brick((s * 54, 28, 0), (5, 28, 27)), "machined"))
        out += ring_bolts((s * 59, 0, 0), 21, 6, 0, s, r=2.4, h=2)
        can = actuator(37.5, X - 48, X + 16, seg=34, bolts=0, flange=False, gland=False, cover=False)
        for q in can: out.append((q if s > 0 else flip(q)).move((0, Y, 0)))
    c = np.maximum(lid(cov, hull, prism, 6), -1e3)
    out.append(solid(c, g, "enamel", T(900)))
    for x, y in ((92, 316), (-92, 316), (74, 212), (-74, 212), (68, 180), (-68, 180), (46, 104), (-46, 104)):
        out.append(on_surface(cov, g, (x, y, 114), (0, 0, -1), 3.4, 1.3))
    sad = np.maximum(sad, -(under + 2.4))
    for s in (1, -1): out.append(solid(np.maximum(sad, 40 - s * g.x), g, "enamel", T(520)))
    # battery on the back, with a strap to lift it by
    bat = box(g, (0, 200, -84), (74, 92, 26), 14); bat = smax(bat, -(box(g, (0, 200, -112), (56, 74, 5), 6)), 3)
    out.append(solid(bat, g, "polymer", T(420)))
    out.append(ribbon([(-46, 270, -109), (-36, 272, -121), (0, 273, -133), (36, 272, -121), (46, 270, -109)], 24, 2.4, (0, 1, 0), "webbing", 11))
    out += [bolt((x, y, -109.5), (0, 0, -1), 3.6, 1.6) for x in (-46, 46) for y in (262, 278)] + [bolt((x, 122, -105.6), (0, 0, -1), 4, 2) for x in (-40, 40)]
    out.append(from_manifold(revolve([(-122, 0), (-122, 9), (-119, 11.5), (-116, 11.5), (-114, 7), (-104, 7), (-104, 0)], 2, 20, (42, 236, 0)), "signal"))
    for s in (1, -1): out.append(torus((s * 62, 383, -40), 9, 2.6, 0, (s * -.2, 1, -.25)))
    out.append(from_manifold(revolve([(373, 0), (373, 30), (379, 31), (381, 28), (384, 30), (387, 29), (389, 26), (392, 27.5), (395, 25), (395, 0)], 1, 28, (0, 0, -6)), "rubber"))
    return out


def torus(c, R, r, axis, up, n=12, m=6):
    """lifting eye"""
    u = np.array(up, float); u /= np.linalg.norm(u); v = np.cross([1., 0, 0], u); v /= np.linalg.norm(v); w = np.cross(u, v)
    a = np.linspace(0, 2 * np.pi, n, endpoint=False); pts = [np.array(c) + R * (np.cos(t) * u + np.sin(t) * v) for t in a]; V, N = [], []
    for t, p in zip(a, pts):
        o = np.cos(t) * u + np.sin(t) * v
        for k in range(m): q = 2 * np.pi * k / m; d = np.cos(q) * o + np.sin(q) * w; V.append(p + r * d); N.append(d)
    F = [t for i in range(n) for k in range(m) for A, B, C_, D in [(i * m + k, i * m + (k + 1) % m, ((i + 1) % n) * m + (k + 1) % m, ((i + 1) % n) * m + k)] for t in ((A, B, C_), (A, C_, D))]
    V, N, F = np.array(V), np.array(N), np.array(F); x = V[F[0]]
    if np.cross(x[1] - x[0], x[2] - x[0]) @ N[F[0, 0]] < 0: F = F[:, ::-1]
    return Piece(V, F, N[F], np.full(len(F), MAT["steel"]))


def loft_half(g, st):
    st = np.array(sorted(st)); return np.interp(g.y, st[:, 0], st[:, 3]).astype(np.float32)


def head(h):
    g = Grid((-104, -14, -104), (104, 222, 112), h)
    st = [(-90, 0, 137, 54, 46, 3), (-62, 0, 138, 76, 62, 3.2), (0, 0, 138, 84, 68, 3.5), (50, 0, 138, 84, 68, 3.6), (74, 0, 138, 80, 64, 3.6)]
    body = loft(g, st, 2, 7)
    recess = box(g, (0, 134, 80), (68, 54, 14), 10)
    d = cut(body, recess, 3)
    rim = (150 + (g.z - 40) * .22 - g.y) * .97; d = seat(d, body, np.maximum(rim, g.z - 72))
    for i in range(3): d = cut(d, box(g, (47, 96 - i * 7, 70), (13, 1.6, 9), 1.4))   # microphones
    neck = union(12, cyl(g, (0, 40, -6), 29, 30, 1, 3, 23), d); neck = union(6, neck, cyl(g, (0, 6, -6), 25, 26, 0, 4))
    out = [solid(neck, g, "cast", T(1000))]
    hood = loft(g, [(-93, 0, 137, 55, 47, 3), (-62, 0, 138, 80, 66, 3.2), (0, 0, 138, 88, 72, 3.5), (50, 0, 138, 88, 72, 3.6), (100, 0, 140, 86, 71, 3.6)], 2, 5)
    inside = loft(g, [(-93, 0, 137, 40, 30, 3), (0, 0, 137, 80, 66, 3.5), (120, 0, 139, 82, 66.5, 3.6)], 2, 0)
    c = np.maximum(hood, -np.maximum(inside, 70 - g.z))
    c = np.maximum(smax(c, rim, 4), -(body + 2.4))
    out.append(solid(c, g, "enamel", T(760)))
    # turret: one long lens and two short ones on a turned plate, like an old film camera
    tc = np.array([0., 130, 66])
    out.append(from_manifold(revolve([(60, 0), (60, 50), (70, 50), (72, 48), (72, 0)], 2, 40, (0, 130, 0)), "machined"))
    for (px, py, r, l) in ((9, 14, 23, 30), (-24, -14, 13, 20), (13, -25, 11, 16)):
        x, y = px, 130 + py; z = 72
        out.append(from_manifold(revolve([(z - 2, 0), (z - 2, r + 2), (z + 4, r + 2), (z + 4.5, r), (z + l * .5, r), (z + l * .5 + .5, r + 1.2), (z + l * .8, r + 1.2), (z + l, r - .5), (z + l, r * .80), (z + l - 5, r * .72), (z + l - 5, 0)], 2, 26 if r > 15 else 18, (x, y, 0)), "anodised"))
        out.append(lens(r * .74, z + l - 5.2, r * .16, (x, y)))
    out += ring_bolts((0, 130, 72), 44, 3, 2, 1, r=2.2, h=1.4, start=2.4)
    for s in (1, -1):
        cap = CAP(87, 26, 28, (0, 122, -14))
        out.append(cap if s > 0 else flip(cap)); out += ring_bolts((s * 89.8, 122, -14), 17.5, 5, 0, s, r=2, h=1.2, seg=6)
    for s in (1, -1): cap = CAP(26.5, 19, 20, (0, 6, -6)); out.append(cap if s > 0 else flip(cap))
    # cable from the skull down the back of the neck
    out.append(sweep([(0, 92, -72), (0, 62, -58), (0, 34, -42), (0, 4, -40), (0, -14, -34)], 5.5, 6, "rubber", 9))
    return out


def lens(r, z, bulge, c, seg=18, rings=3):
    P = [(z - 1, 0), (z - 1, r)] + [(z + bulge * np.cos(t), r * np.sin(t)) for t in np.linspace(np.pi / 2, 0, rings + 1)]
    return from_manifold(revolve(P, 2, seg, (c[0], c[1], 0)), "glass", 50)


# ---------------------------------------------------------------- arm

def upper_arm(h):
    L = J["upper_arm"]; e = J["elbow_out"]; g = Grid((-46, -L - 44, -52), (54, 52, 54), h)
    st = [(-L + 14, e - 1, 3, 12, 22, 2.5), (-168, e, 2, 27, 30, 2.7), (-112, 6, 0, 33, 36, 2.8), (-66, 8, 0, 29, 36, 2.7), (-24, 26, 0, 14, 32, 2.4), (6, 31, 0, 9, 26, 2.2)]
    hull = loft(g, st, 1, 8)
    d = union(14, hull, cyl(g, (33, 0, 0), 42.5, 12, 0, 6)); d = union(14, d, cyl(g, (e - 1, -L, 0), 38, 10, 0, 3))
    d = cut(d, cyl(g, (-30, 0, 0), 43, 49, 0, 2), 3)
    cov = loft(g, [(a, b, c, e + 2.8, f + 2.8, n) for a, b, c, e, f, n in st], 1, 5)
    prism = smax(np.maximum(-(g.y + 164), g.y + 56), 10 - g.x + np.abs(g.z) * .1, 6); d = seat(d, hull, prism)
    cuts = [(rod((e - 1, -L, 0), 31.2, 30, 0, 36), "machined"), (rod((e + 9.8, -L, 0), 35, 1.4, 0, 36), "machined"), (rod((46, 0, 0), 34, 2.6, 0, 40), "machined")]
    out = [solid(d, g, "cast", T(1100), cuts)]
    out.append(CAP(44, 24))
    out += ring_bolts((43.6, 0, 0), 29.6, 6, 0, 1, r=2.6, h=2.2)
    out += [q.move((e, -L, 0)) for q in actuator(31, -28, 28, seg=28, bolts=5)]
    out.append(solid(lid(cov, hull, prism), g, "enamel", T(300)))
    out.append(sweep([(-14, -62, -34), (-10, -110, -40), (0, -170, -36), (24, -200, -30), (e + 33, -L, -4)], 3, 5, "rubber", 10))
    return out


def forearm(h):
    L = J["forearm"]; w = J["wrist_out"]; g = Grid((-46, -L - 8, -42), (52, 40, 44), h)
    st = [(-196, w, 0, 20, 21, 2.3), (-165, w - 1, 0, 23, 25, 2.5), (-118, 5, 0, 29, 32, 2.7), (-80, -1, 0, 29, 32, 2.7), (-54, -16, 0, 19, 27, 2.6), (-26, -32, 0, 6.5, 25, 2.4), (4, -33, 0, 5.5, 22, 2.2)]
    hull = loft(g, st, 1, 6)
    d = union(10, hull, cyl(g, (-33.5, 0, 0), 30, 5.5, 0, 2.5))
    d = cut(d, cyl(g, (18, 0, 0), 41, 46, 0, 2), 3)
    win = np.maximum(loft(g, [(a, b, c, e + 40, f - 7, max(n, 3)) for a, b, c, e, f, n in st], 1, 4), np.maximum(np.maximum(g.y + 96, -(g.y + 158)), 10 - g.x))
    d = cut(d, win, 3)
    cuts = [(rod((-40, 0, 0), 25, 2.6, 0, 36), "machined"), (rod((w, -L + 8, 0), 18, 5, 1, 28), "machined")]
    out = [solid(d, g, "cast", T(950), cuts)]
    out += ring_bolts((-37.6, 0, 0), 19, 6, 0, -1, r=2.2, h=2)
    out.append(from_manifold(brick((14, -127, 0), (12, 27, 17)), "anodised"))
    for y in (-106, -120, -134, -148): out.append(from_manifold(brick((28.6 - (y + 127) * .06, y, 0), (2.2, 3.4, 17)), "anodised"))
    out.append(from_manifold(revolve([(-L - 4, 0), (-L - 4, 17), (-L - 2, 19), (-L + 1, 19), (-L + 2, 17.5), (-L + 4, 17.5), (-L + 5, 19), (-L + 8, 19), (-L + 9, 17), (-L + 9, 0)], 1, 22, (w, 0, 0)), "anodised"))
    return out


def hand(h):
    """three thick fingers and a thumb, half curled, palm towards the thigh"""
    h = min(h, 1.3); g = Grid((-52, -158, -52), (28, 8, 66), h)
    palm = loft(g, [(-84, -2, 0, 12, 36, 3), (-60, 0, 0, 15, 39, 3), (-30, 0, 0, 16, 36, 2.8), (-8, 0, 0, 15, 22, 2.5), (2, 0, 0, 15, 17, 2.2)], 1, 5)
    out = [solid(palm, g, "cast", T(320))]
    pad = np.maximum(box(g, (-13, -50, 0), (7, 27, 31), 6), -400); out.append(solid(pad, g, "rubber", T(110)))
    for z, k in ((25, 1.), (0, 1.06), (-25, .94)):
        p = np.array([0., -86, z]); ang = .06
        for i, (l, r) in enumerate(((34, 10.2), (26, 9.4), (20, 8.8))):
            l *= k; q = p + l * np.array([-np.sin(ang), -np.cos(ang), 0])
            out.append(solid(capsule(g, p, q, r, r * .95), g, "polymer" if i < 2 else "rubber", T(76)))
            if i < 2:
                out.append(from_manifold(rod(p, r * .72, r * 1.06, 2, 10), "steel"))
            p = q; ang += .34
    p = np.array([-6., -28, 34]); 
    for i, (v, r) in enumerate((((-3, -20, 18), 10.5), ((-6, -25, 5), 9.6), ((-8, -19, -2), 9))):
        q = p + np.array(v, float); out.append(solid(capsule(g, p, q, r, r * .95), g, "polymer" if i < 2 else "rubber", T(76)))
        if i: out.append(from_manifold(rod(p, r * .7, r * 1.05, 2, 10), "steel"))
        p = q
    out.append(from_manifold(revolve([(-6, 0), (-6, 18), (2, 18), (3, 16), (3, 0)], 1, 20), "machined"))
    return out
