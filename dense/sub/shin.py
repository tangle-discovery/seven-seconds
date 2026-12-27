"""The machined shin: hub on the actuator's output flange, a step inward past the standing thigh ring, two pocketed plates, spacers, brace, knee stop, ankle bores.
Drawn straight: y 0 at the knee, LEG["ankle"] at 372. Plates are drawn in their own frame (z 0 inner face, 4 outer face) and laid to both sides."""
from kit import *
import itertools
JR = m3.JoinType.Round
# ------------------------------------------------------------ small sizes of my own, each once
CH = 0.3                 # broken edge of a milled part: what a deburring cutter leaves
RIB = 2.0                # rib between a pocket and a window or an edge: thinnest a 7075 rib is milled 2.5 deep without chatter
SKIN = 1.5               # skin left under a pocket, chosen
SWEEP = 50.9             # what turns with the shin stays outside this radius below z = 58.5 (rule: 50.5, plus 0.4 to spare)
Z_SW = min(58.7, LEG["hub"]["z0"])     # above this the hub may pass over the thigh ring
WAS = (8.0, 0.5); SEAT = 0.511           # the head stands a hair above, the kit's head has a 0.01 cone. DIN 433 washer for M4: small outside, so it drops into the counterbore
CB_R = 4.35              # counterbore for that washer
Z_CB = LEG["hub"]["z1"] - 4.7            # its floor: head and washer (4.0 + 0.5) end 0.2 under the hub's face, the cable passes over
Z_ARM = 58.0             # seat of the arm's joint screws: 6 mm of arm on 4 mm of plate
ROWS = (62.0, 75.0, 88.0); XJ = 17.0; XR = (17.8, 17.8, XJ)     # the arm's six M4 (y and +-x); the last pair goes on into the first two spacers
Z_RAIL = Z_ARM + 4.75    # top of the two rails along the arm: the heads lie 0.2 under it, nothing catches the other leg
PINS = [(-8.0, 61.0), (8.0, 84.0)]       # two 4 mm dowels, 28 mm apart: they carry the torque, the screws clamp
SLOT = (5.0, 70.0, 12.4, 12.4, 3.0)      # opening for the ankle cable (asked by wiring: 10 x 10 clear) with a grommet of 1.2 wall
def cover_y(y):
    """the first free place for a pair of cover threads: y as wiring asked for it, else nearer to the middle"""
    for q in (y, 0.0):
        if all(math.hypot(abs(R_SHANK * cos(a)) - 9.5, R_SHANK * sin(a) - q) > CB_R + 1.6 for a in A["shank_screws"]): return q
    return y
COVER_M25 = [(s * 9.5, cover_y(y)) for y in (-4.0, 26.0) for s in (-1, 1)]          # threads for wiring's cable cover
R_STOP = 56.8; A_STOP = rad(LEG["stop_thigh"]["angle"] - LEG["knee_range"][1])        # radius of the stop bar; its strike face lies in the radial plane at 45 degrees
SKF = 0.03                # depth of a masked bare face, drawn as a thin part of its own, as on the gear housing
DEG = (30.6, 2.4)         # scale of the knee angle: a 45 degree bevel on the hub's rim from this radius, this deep
A_PTR = rad(300.0)        # world angle of the pointer on the thigh ring
BR_Y = (250.0, 288.0); BR_X = -17.0      # feet of the cross brace
JIG = [(0.0, 161.3), (0.0, 352.6)]       # 5 mm holes the plate was pinned by on the fixture
TIES = [(0.0, 254.0), (0.0, 285.0), (6.0, 318.0)]        # cable tie anchors on the inside of the outer plate (places agreed with shin_fit)
DATA = (0.0, 226.0, 24.0, 12.0)          # data plate: middle and size
P0, P1 = LEG["shin_plates"]; TP = P1[1] - P1[0]
M4, M3, M25 = SCREW["M4"], SCREW["M3"], SCREW["M2.5"]
AY = LEG["ankle"]["y"]; RB = LEG["ankle"]["plate_bore_r"]


# ------------------------------------------------------------ tools of this file
def prof(cs, st):
    """solid from one section and stations [(z, inset), ...]: every corner keeps its place in all stations, so bevels and foot radii come out clean on concave edges too"""
    loops = [np.asarray(p, float) for p in cs.simplify(.008).to_polygons() if len(p) > 2]; V, F, base = [], [], 0; dirs = []
    for P in loops:
        d = np.roll(P, -1, 0) - P; d /= np.maximum(1e-9, np.linalg.norm(d, axis=1))[:, None]; n1 = np.stack([-d[:, 1], d[:, 0]], 1); n0 = np.roll(n1, 1, 0); dirs.append((n0 + n1) / np.maximum(.35, 1 + (n0 * n1).sum(1))[:, None])
    N = sum(len(P) for P in loops); k = len(st)
    for z, q in st: V.append(np.vstack([np.c_[P + D * q, np.full(len(P), z)] for P, D in zip(loops, dirs)]))
    s = 0
    for P in loops:
        i = np.arange(len(P)) + s; j = np.roll(i, -1); s += len(P)
        for a in range(k - 1): F += [np.stack([a * N + i, a * N + j, (a + 1) * N + j], 1), np.stack([a * N + i, (a + 1) * N + j, (a + 1) * N + i], 1)]
    for a, flip in ((0, True), (k - 1, False)):
        off = 0; L_ = []
        for P in loops: L_.append(V[a][off:off + len(P), :2].copy()); off += len(P)
        t = np.asarray(m3.triangulate(L_, 1e-5)).astype(int).reshape(-1, 3); F.append((t[:, ::-1] if flip else t) + a * N)
    return solid(np.vstack(V), np.vstack(F))
def plate_of(cs, z0, z1, c=CH, c1=None): c1 = c if c1 is None else c1; return prof(cs, [(z0, c), (z0 + c, 0), (z1 - c1, 0), (z1, c1)])
def pocket(cs, z0, z1, foot=.5, c=CH): """cutter's body for a pocket open at z1: foot radius of the end mill at the floor, broken mouth""" ; return prof(cs, [(z0, foot), (z0 + .15 * foot, .4 * foot), (z0 + .4 * foot, .12 * foot), (z0 + foot, 0), (z1 - c, 0), (z1 + .5, -c - .5)])
def tracks(cs, z0, step=3.0, w=.25, dp=.05, first=1.1):
    """marks the end mill leaves in a pocket floor: one fine groove round each pass"""
    out = []; q = cs.offset(-first, JR, 2, 24).simplify(.03)
    while not q.is_empty() and q.area() > 1.5: q = q.simplify(.03); g = q - q.offset(-w, JR, 2, 24); out.append(g.extrude(dp + .2).translate([0, 0, z0 - dp])); q = q.offset(-step, JR, 2, 24)
    return out
def drill(r, z0, z1, c0=.25, c1=.25, x=0., y=0.): """through tool with both mouths broken""" ; return rev([(0, z0 - .5), (r + c0 + .5, z0 - .5), (r, z0 + c0), (r, z1 - c1), (r + c1 + .5, z1 + .5), (0, z1 + .5)]).translate([x, y, 0])
def sink(s, z0, z1, x=0., y=0., deep=.02): """clearance hole with a cone for a flat head, open at z1""" ; r = s["cd"] / 2 + .08; k = s["clear"] / 2; return rev([(0, z0 - .5), (k + .7, z0 - .5), (k, z0 + .2), (k, z1 - s["ch"] - deep), (r, z1 - deep - .1), (r, z1 + .5), (0, z1 + .5)]).translate([x, y, 0])
def tapped(d, depth, x=0., y=0., z=0., up=1): """blind hole at thread diameter with drill point, mouth broken; opens at z in direction up""" ; q = rev([(0, -depth - .3 * d), (d / 2, -depth), (d / 2, -.3), (d / 2 + .8, .5), (0, .5)]); return (q if up > 0 else q.mirror([0, 0, 1])).translate([x, y, z])
def coil_hole(s, l, depth, up=1): """tapped hole wide enough for a wire insert of length l""" ; r = s["d"] / 2; w = .85 * s["p"] + .015; q = rev([(0, -depth - .3 * r), (r, -depth), (r, -l - .1), (r + w, -l - .1), (r + w, -.35), (r + w + .85, .5), (0, .5)]); return q if up > 0 else q.mirror([0, 0, 1])
def coil(s, l): """wire thread insert, its inner edge just outside the screw's thread, top at z = -0.35""" ; p = s["p"]; w = .85 * p; return sweep(helix(s["d"] / 2 + w / 2 + .008, p, (l - .4) / p - 1, -l + p / 2, per=24), [(w / 2, 0), (0, w / 2 * .98), (-w / 2, 0), (0, -w / 2 * .98)])
def band(a, b, r): return CrossSection.hull(CrossSection.circle(r, 32).translate(a) + CrossSection.circle(r, 32).translate(b))
def resample(P, step): q = np.vstack([P, P[:1]]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; t = np.linspace(0, s[-1], int(s[-1] / step), endpoint=False); return np.stack([np.interp(t, s, q[:, 0]), np.interp(t, s, q[:, 1])], 1)
def disc(r, x=0., y=0., n=64): return CrossSection.circle(r, n).translate([x, y])
def opened(cs, r): return cs.offset(-r, JR, 2, 48).offset(r, JR, 2, 48)
def closed(cs, r): return cs.offset(r, JR, 2, 48).offset(-r, JR, 2, 48)
def curve(P): return [(x, y) for x, y, _ in spline([(x, y, 0) for x, y in P], 1.2)]


# ------------------------------------------------------------ the plates
FY = LEG["shin_cover"]["y"]; FX = LEG["shin_cover"]["x"]; SP = LEG["shin_spacers"]; MOT = LEG["ankle_motors"]; MJ = LEG["ankle_motor_joint"]
def bar_at(q=0.): """middle of the stop bar in the plane of the plates""" ; a = A_STOP; return R_STOP * cos(a) + 6.4 * sin(a), R_STOP * sin(a) - 6.4 * cos(a)
def outline():
    dip = lambda y, a, b, d: FX - d * max(0., sin(pi * (y - a) / (b - a)) ** 2 - .05) / .95                    # shallow scallops between the guard's screws, only below the motors
    front = [(FX, 66.0), (FX, 90.0), (FX, FY[2])] + [(dip(y, a, b, 2.6), y) for a, b in zip(FY[2:], FY[3:]) for y in np.linspace(a, b, 33)[1:]] + curve([(FX, FY[-1] + 4), (21.6, 346), (16.6, 357), (13.2, 367)])
    back = curve([(-13.4, 367), (-14.9, 352), (-18.0, 334), (-21.6, 316), (-22.7, 300), (-22.0, 285), (-21.6, 269), (-22.0, 252), (-23.0, 236), (-24, 215), (-24, 190), (-24, 132), (-24, 100), (-23.6, 78), (-21.5, 60), (-17.5, 54)])
    o = poly(front + back + [(-17, 46), (18, 46)]) + disc(14.0, 0, AY, 96); o += disc(MOT[0]["r"] - .4, *MOT[0]["c"], 128) + disc(MOT[0]["r"] - .4, *MOT[1]["c"], 128)
    x, y = bar_at(); o += CrossSection.hull(disc(6.3, x, y) + disc(3, 21, 72) + disc(3, 12, 60)); o -= disc(57.0, -5.5 * cos(rad(42)), -5.5 * sin(rad(42)), 256)            # one sweep of the cutter along the top: r 51.5 from the knee at the horn, 54 at the shin, more at the calf
    return opened(closed(o, 7.0), 2.5)
def plate(k):
    """k = 0: at z 8..12, 1: at z 48..52. Own frame: z 0 inner face, 4 outer face, x and y as in the leg."""
    O = outline(); mc = MOT[k]["c"] if MOT[k]["plate"] == k else MOT[1 - k]["c"]; wc = [m["c"] for m in MOT if m["plate"] != k][0]; mc = [m["c"] for m in MOT if m["plate"] == k][0]; bx, by = bar_at()
    solid_ = [disc(6.0, x, y) for x, y in SP] + [disc(24.6, *mc, 128), disc(22.4, *wc, 128), disc(12.6, 0, AY), disc(6.3, bx, by), CrossSection.hull(rect(DATA[2] + 2, DATA[3] + 2, 1).translate(DATA[:2]))] + [disc(4.8, BR_X, y) for y in BR_Y] + [disc(4.6, *p) for p in JIG] + [disc(4.6, *p) for p in TIES if k]
    solid_ += [rect(9.6, 7.0, 1).translate([FX - 3.4, y]) for y in FY]
    low = [((-24, 238), (24, 238)), ((-17, 240), (18, 269)), ((18, 269), (-17, 298)), ((-24, 300), (24, 300)), ((-17, 300), (20, 329)), ((-17, 353), (17, 353))]; top = [((bx, by), (18, 90)), ((-17, 89), (9, 58)), ((9, 58), (17, 88)), ((-24, 90), (24, 90))]
    lines = union_cs([band(a, b, 3.7) for a, b in low + (top if k == 0 else [])])
    cell = rect(80, 116).translate([0, 239 + 58]) + (rect(80, 60).translate([0, 72]) if k == 0 else CrossSection())
    W = opened((cell ^ O.offset(-6.8, JR, 2, 48)) - lines - union_cs([s.offset(.6, JR, 2, 32) for s in solid_]), 3.0); W = union_cs([w for w in W.decompose() if w.area() > 45])
    pad = [rect(60, 45).translate([0, 74])] if k else []                                 # under the arm the plate stays full
    P = opened(closed(O.offset(-RIB - .3, JR, 2, 48) - W.offset(RIB, JR, 2, 48) - union_cs(solid_ + pad), .7), 1.6); P = union_cs([p for p in P.decompose() if p.area() > 14])
    b = prof(O - W, [(0, CH), (CH, 0), (1.9, 0), (1.93, .07), (TP - CH, .07), (TP, CH + .07)]) + prof(disc(12.6, 0, AY, 96), [(-3.8, .4), (-3.4, 0), (.5, 0), (.6, 0)]) + rev([(0, -1.2), (12.5, -1.2), (13.7, .01), (13.7, .3), (0, .3)], 96).translate([0, AY, 0])
    t = [pocket(P, SKIN, TP)] + tracks(P, SKIN)
    # seat of the motor and window for the other one
    t += [drill(MJ["opening_r"], 0, TP, x=mc[0], y=mc[1]), drill(20.0, 0, TP, x=wc[0], y=wc[1])] + [sink(M3, 0, TP, mc[0] + MJ["r"] * cos(a), mc[1] + MJ["r"] * sin(a)) for a in around(MJ["n"], MJ["a0"])]
    for a in around(MJ["n"], MJ["a0"] + pi / 6):                                         # weight cut between the motor's screws, 1.2 deep: the seat behind it stays flat
        g = opened(poly([(mc[0] + r * cos(a + s * .27), mc[1] + r * sin(a + s * .27)) for r, s in [(23.0, u) for u in np.linspace(-1, 1, 11)] + [(16.8, u) for u in np.linspace(1, -1, 9)]]), 1.0); t.append(pocket(g, TP - 1.2, TP, .4))
    # ankle: bearing from the outside against a lip, clip groove outside of it
    t.append(rev([(0, -5), (6.8, -5), (6.8, -2.8 - .02), (RB + .15, -2.8 - .02), (RB + .15, -2.6), (RB, -2.45), (RB, 2.2), (RB + .45, 2.2), (RB + .45, 3.3), (RB, 3.3), (RB, TP - .3), (RB + .8, TP + .5), (0, TP + .5)], 128).translate([0, AY, 0]))
    # screws: caps on the outer plate, flat heads on the plate next to the other leg
    for x, y in SP: t.append(drill(M4["clear"] / 2, 0, TP, x=x, y=y) if k else sink(M4, 0, TP, x, y))
    for y in BR_Y: t.append(sink(M3, 0, TP, BR_X, y))
    for M, d in bar_holes(k): x, y = M; t.append(drill(1.515, 0, TP, x=x, y=y) if d == 3 else drill(M4["clear"] / 2, 0, TP, x=x, y=y) if k else sink(M4, 0, TP, x, y))
    for x, y in TIES if k else (): t.append(drill(1.5, 0, TP, x=x, y=y))
    if k == 0: t.append(mark_cut(PLATE_MARKS))
    for x, y in JIG: t.append(drill(2.5, 0, TP, x=x, y=y))
    for y in FY: t.append(move(coil_hole(M25, 5.0, 7.0), on((FX, y, TP / 2), (1, 0, 0))))
    for sx in (-1, 1) if k else ():
        for sy in (-1, 1): t.append(drill(.8, 0, TP, .1, .1, x=DATA[0] + sx * (DATA[2] / 2 - 1.8), y=DATA[1] + sy * (DATA[3] / 2 - 1.8)))
    if k:
        t.append(prof(rect(*SLOT[2:]).translate(SLOT[:2]), [(-.5, -.8), (.3, 0), (TP + .5, 0)]))
        for y, xr in zip(ROWS[:2], XR): t += [drill(M4["clear"] / 2, 0, TP, x=s * xr, y=y) for s in (-1, 1)]
        t += [drill(2.006, 0, TP, x=x, y=y) for x, y in PINS] + [rev([(0, -1), (1.006, -1), (1.006, TP - 1.02), (1.95, TP - .02), (1.95, TP + 1), (0, TP + 1)], 24).translate([s * XR[0], y, 0]) for s in (-1, 1) for y in RIVY]
    return b - union(t)
RIVY = (68.5, 80.0)      # rivets of the nut plates, between and beyond their threads
def union_cs(q): return CrossSection.batch_boolean(q, m3.OpType.Add) if len(q) > 1 else q[0] if q else CrossSection()
def bar_holes(k):
    F = rz(A_STOP); return [(tuple((F @ [x, y, 0, 1])[:2]), d) for x, y, d in ((R_STOP - 2.0, -6.5, 4), (R_STOP + 3.6, -6.5, 3))]
def to_leg(k): """place of a thing drawn in the plate's frame""" ; return T(z=P1[0]) if k else np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, P0[1]], [0, 0, 0, 1.]])


# ------------------------------------------------------------ hub and arm
def hub():
    z0, z1, ro, rb = (LEG["hub"][k] for k in ("z0", "z1", "ro", "bore_r")); Rs = R_SHANK; at = lambda r, a: (r * cos(a), r * sin(a))
    plan = disc(ro, 0, 0, 192) + poly([(-31.0, 9.0), (-25.0, 46.0), (-23.8, 58.0), (-23.8, 94.0), (23.8, 94.0), (23.8, 58.0), (25.0, 46.0), (31.0, 9.0)]); plan = opened(closed(plan, 9.0), 4.0)
    top = [(-60, z1), (50.4, z1)] + [(50.4 + 23.0 * u, Z_ARM + (z1 - Z_ARM) * (1 - u) ** 2.1) for u in np.linspace(.04, 1, 16)] + [(120, Z_ARM)]            # the ball mill's sweep down the step
    side = poly([(-60, z0)] + top + [(120, P1[1]), (40, P1[1]), (40, z0)]).extrude(120).translate([0, 0, -60]); side = side.transform(np.array([[0, 0, 1., 0], [1., 0, 0, 0], [0, 1., 0, 0]]))
    b = prof(plan, [(P1[1], CH), (P1[1] + CH, 0), (z1 - CH, 0), (z1, CH)]) ^ side
    # broken edge that follows the ramp round the arm
    zt = lambda y: float(np.interp(y, [q[0] for q in top], [q[1] for q in top])); C = max(plan.to_polygons(), key=len); C = np.roll(C, -int(np.argmin(C[:, 1])), 0); C = np.array([q for q in resample(C, .7) if q[1] > 47.0]); d = np.gradient(C, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; nrm = np.stack([d[:, 1], -d[:, 0]], 1)
    b -= loft([[(*(q + m * u), zt(q[1]) + v) for u, v in ((-CH - 1.0, 1.0), (1.0, -CH - 1.0), (1.0, 1.0))] for q, m in zip(C, nrm)])
    for q in (rect(40, 45).translate([-20 - 11.0, 75.0]), rect(40, 45).translate([20 + 12.2, 75.0]) + rect(40, 14).translate([20 + 11.0, 88.0])): b += prof(opened(q ^ plan, 1.5), [(Z_ARM - 1, 0), (Z_RAIL - .35, 0), (Z_RAIL, .35)])          # rails: they carry the bending of the step and hide the heads
    b -= rev([(DEG[0] - .5, z1 + .5), (ro + .6, z1 - DEG[1] - .6), (ro + .6, z1 + .5)], 256) ^ sector(20, 40, rad(166), rad(374), z1 - 4, z1 + 1, 96)
    b -= rev([(0, 40), (SWEEP, 40), (SWEEP, Z_SW - 1.2), (SWEEP - .35, Z_SW - .35), (SWEEP - 1.2, Z_SW), (0, Z_SW)], 256) + box(-60, 60, 0, SWEEP + .25, 40, Z_SW - .4, 0)
    t = []; dd = L.me["shank_dowels"]["d_mm"] / 2 + .006; cov = [q for q in COVER_M25 if all(math.dist(q, at(Rs, a)) > CB_R + 1.6 for a in A["shank_screws"])]; len(cov) < 4 and print(f"  shin: left out {4 - len(cov)} threads of the cable cover, no room beside the screws")
    for a in A["shank_screws"]: x, y = at(Rs, a); t += [drill(M4["clear"] / 2, z0, Z_CB, x=x, y=y), rev([(0, Z_CB), (CB_R - .2, Z_CB), (CB_R, Z_CB + .2), (CB_R, z1 - .3), (CB_R + .8, z1 + .5), (0, z1 + .5)]).translate([x, y, 0])]
    for a in A["shank_dowels"]: x, y = at(Rs, a); t.append(rev([(0, z0 - .5), (dd + .8, z0 - .5), (dd, z0 + .3), (dd, z0 + 4.2), (dd - .4, z0 + 4.6), (dd - .4, z1 - .25), (dd + .35, z1 + .5), (0, z1 + .5)]).translate([x, y, 0]))   # reamed 4 mm, then a 3.2 hole to drive the hub off its pins
    t.append(drill(rb, z0, z1, .3, .4)); t.append(ring(L.r_flange + .4, 60, z0 - 1, z0 + .5) - box(-60, 60, 51.2, 120, 0, 99))                                            # land on the flange only
    keep = union_cs([disc(3.3, x, y) for x, y in cov] + [disc(CB_R + 1.5, *at(Rs, a)) for a in A["shank_screws"]] + [disc(dd + 1.4, *at(Rs, a)) for a in A["shank_dowels"]])
    spokes = union_cs([band((0, 0), at(40, a), 1.25) for a in A["shank_screws"]])
    inner = opened(disc(Rs - 4.7, 0, 0, 128) - disc(rb + 3.0, 0, 0, 128) - spokes - keep, 1.2); rim = opened((plan.offset(-2.6, JR, 2, 64) ^ disc(DEG[0] - 1.6, 0, 0, 160)) - disc(Rs - 2.9, 0, 0, 128) - spokes - keep, 1.5)
    web = opened((plan.offset(-2.8, JR, 2, 64) ^ rect(80, 30).translate([0, 34.6])) - disc(ro - .4, 0, 0, 160) - rect(12.4, 80).translate([0, 40]) - union_cs([band((s * 12, 26), (s * 17.5, 60), 1.25) for s in (-1, 1)]) - keep, 1.5)
    for nm, cs, d, st in (("inner", inner, 3.6, 2.0), ("rim", rim, 4.2, 2.2), ("web", web, 5.0, 2.2)):
        cs = union_cs([q for q in cs.decompose() if q.area() > 9])
        if cs.is_empty(): print(f"  shin: left out the {nm} pockets of the hub, no room"); continue
        t += [pocket(cs, z1 - d, z1)] + tracks(cs, z1 - d, st)
    for x, y in cov: t.append(tapped(2.5, 5.0, x, y, z1))
    # the joint with plate 2: heads sunk between the rails' walls
    for y, xr in zip(ROWS, XR):
        for s in (-1, 1): t += [drill(M4["clear"] / 2, P1[1], Z_ARM, x=s * xr, y=y), rev([(0, Z_ARM), (CB_R - .2, Z_ARM), (CB_R, Z_ARM + .2), (CB_R, Z_RAIL - .25), (CB_R + .3, Z_RAIL + .02), (CB_R + .3, z1 + 5), (0, z1 + 5)]).translate([s * xr, y, 0])]
    for x, y in PINS: t.append(drill(2.006, P1[1], Z_ARM, x=x, y=y)); t.append(cyl(3.0, Z_ARM, z1 + 5, x, y))
    c = rect(*SLOT[2:]).translate(SLOT[:2]); t += [prof(c, [(40, 0), (Z_ARM - .3, 0), (Z_ARM, -.3), (Z_ARM + .1, -.4)]), prof(c, [(Z_ARM, -1.0), (z1 + 5, -1.0)])]
    t += [mark_cut(ARM_MARK), scale(.2)]
    t.append(prof(rect(9.0, 6.0, 1.9).translate([0, 50.4]), [(z1 - 1.6, .5), (z1 - 1.3, .1), (z1 - 1.0, 0), (z1 + 3, 0)]))                # hollow under the last tie of the ankle cable
    return b - union(t)
# engraved and filled marks: (text, height, x, y, turn) with their face and side
ARM_MARK = (Z_ARM, 1, [("K140-S01  SN 0007", 1.4, 0, 91.0, 0)])
PLATE_MARKS = (TP, 0, [("K140-S02", 2.2, DATA[0], DATA[1] - 1.8, 0), ("SN 0007", 2.2, DATA[0], DATA[1] + 1.8, 0)])
MD = .1                  # depth of a mark
def marks(M):
    """letters lying in the metal, readable from outside with the thigh up"""
    z, front, rows = M; return [move(text(s, h, MD), T(x, y, z - MD) @ (rz(pi + q) if front else rz(pi + q) @ np.diag([-1., 1, 1, 1]))) for s, h, x, y, q in rows]
def scale(up=0.):
    """degree lines and numbers of the knee angle on the hub's bevel; up: how far they stand out of the metal (for cutting). A mark b meets the pointer when the knee is bent by b."""
    ro, z1 = LEG["hub"]["ro"], LEG["hub"]["z1"]; k = sqrt(.5); lo, hi = (int(v) for v in LEG["knee_range"]); out = []
    def fr(a, s): e = np.array([cos(a), sin(a), 0]); u = np.array([0, 0, 1.]); Y, Z = (e - u) * k, (e + u) * k; M = np.eye(4); M[:3, 0], M[:3, 1], M[:3, 2] = np.cross(Y, Z), Y, Z; M[:3, 3] = e * ro + u * (z1 - DEG[1]) - Y * s; return M        # s: way up the slope from the outer edge
    for b in range(lo, hi + 1):
        l, w = (1.55, .2) if b % 30 == 0 else (1.2, .16) if b % 5 == 0 else (.7, .11); out.append(move(box(-w / 2, w / 2, -l, -.12, -MD, up), fr(A_PTR - rad(b), 0)))
        if b % 30 == 0: q = text(str(b), 1.2, MD + up); out.append(move(q, fr(A_PTR - rad(b), 2.45) @ T(z=-MD)))
    return union(out)
def marks_of(M): return union(marks(M))
def mark_cut(M): return union([m.translate([0, 0, .0]) for m in marks(M)] + [m.translate([0, 0, .05]) for m in marks(M)])
def grommet():
    """rubber lining: sleeve through arm and plate, a flange on each side, drawn at its place"""
    x, y, w, h, r = SLOT; c = rect(w - .04, h - .04, r); i = rect(10, 10, 2.2, 8); zt = Z_ARM; zb = P1[0]
    out = prof(c, [(zb - .2, 0), (zt + .2, 0)]) + prof(rect(w + 1.5, h + 1.5, r + .75, 10), [(zt + .01, .0), (zt + .5, 0), (zt + .9, .4)]) + prof(rect(w + 1.5, h + 1.5, r + .75, 10), [(zb - .9, .4), (zb - .5, 0), (zb - .01, 0)])
    return (out - prof(i, [(zb - 1.4, -.9), (zb - .4, 0), (zt + .4, 0), (zt + 1.4, -.9)])).translate([x, y, 0])


# ------------------------------------------------------------ spacer, stop, brace, small things
SZ = (P0[1], P1[0]); SL = SZ[1] - SZ[0]
def spacer(front):
    """round bar 10 mm, both ends tapped with wire inserts"""
    p = [(0, 0), (4.5, 0), (5, .5), (5, 5.2), (4.7, 5.5), (4.7, 5.9)] + ([(4.985, 6.2), (4.985, SL - 6.2)] if not front else [(4.7, 6.0), (3.9, 6.45), (3.9, SL - 6.45), (4.7, SL - 6.0)]) + [(4.7, SL - 5.9), (4.7, SL - 5.5), (5, SL - 5.2), (5, SL - .5), (4.5, SL), (0, SL)]
    b = rev(p, 96); h = coil_hole(M4, 6.5, 10.5); b = b - h.translate([0, 0, SL]) - h.mirror([0, 0, 1]); f = box(4.0, 9, -9, 9, 1.0, 4.8)
    return less(b, f, f.mirror([1, 0, 0]))
def stop_bar():
    """in the frame turned to the strike face: x along the radius, face at y = 0"""
    c = rect(11.0, 8.0, 2.2).translate([R_STOP + .4, -6.5]); b = prof(c, [(SZ[0], CH), (SZ[0] + CH, 0), (SZ[1] - CH, 0), (SZ[1], CH)]); s = move(coil_hole(M4, 6.5, 10), T(R_STOP - 2.0, -6.5, SZ[1])); s2 = move(coil_hole(M4, 6.5, 10, -1), T(R_STOP - 2.0, -6.5, SZ[0]))
    d = [cyl(1.515, SZ[0] - 1, SZ[0] + 7, R_STOP + 3.6, -6.5), cyl(1.515, SZ[1] - 7, SZ[1] + 1, R_STOP + 3.6, -6.5)]
    w = pocket(rect(4.4, 20.0, 2.0), 0, 2.4).transform(on((R_STOP + 5.9 - 2.4, -6.5, 30.0), (1, 0, 0))[:3, :4])
    return less(b, s, s2, *d, w, *[move(tapped(2.5, 4.2), on((R_STOP + .4, y, z), (0, n, 0))) for zs, y, n in STRIKES for z in zs])
STRIKE = (23.0, 37.0); STRIKES = [(STRIKE, -2.5, 1), ((26.0, 34.0), -10.5, -1)]       # screws of the two hard faces: front one meets the rubber at 125 degrees, rear one at -3
def strike(zs):
    b = prof(rect(11.0, 34.0, 1.5), [(0, .15), (.15, 0), (2.1, 0), (2.5, .5)]); return b - union([sink(M25, 0, 2.5, 0, z - 30.0) for z in zs])
def on_z(p, d): """like on(), with local y along +z""" ; d = np.array(d, float); M = np.eye(4); M[:3, 1] = 0, 0, 1; M[:3, 2] = d; M[:3, 0] = np.cross(M[:3, 1], d); M[:3, 3] = p; return M
def brace():
    """X between the plates behind the shin, drawn in its own plane: u along y, v along z, w its thickness"""
    u0, u1 = BR_Y; m = (u0 + u1) / 2; H = SL / 2; ft = [(u, v) for u in BR_Y for v in (-H + 4, H - 4)]
    c = union_cs([rect(9, 8, 1).translate(p) for p in ft] + [band((u0, -H + 4), (u1, H - 4), 2.7), band((u0, H - 4), (u1, -H + 4), 2.7), disc(6.0, m, 0)]); c = closed(c, 2.5) - disc(3.0, m, 0); b = plate_of(c, -2.0, 2.0) + union([box(p[0] - 4.5, p[0] + 4.5, p[1] - 4, p[1] + 4, -3.5, 3.5, 2.2, .5) for p in ft])
    ch = union_cs([band((u0 + 9, -H + 4 + 6.6), (m - 6.5, -4.6), 1.1), band((m + 6.5, 4.6), (u1 - 9, H - 4 - 6.6), 1.1), band((u0 + 9, H - 4 - 6.6), (m - 6.5, 4.6), 1.1), band((m + 6.5, -4.6), (u1 - 9, -H + 4 + 6.6), 1.1)])
    b = b - pocket(ch, .7, 2.0, .3, .2) - pocket(ch, .7, 2.0, .3, .2).mirror([0, 0, 1]); M = np.array([[0, 0, 1., BR_X], [1., 0, 0, 0], [0, 1., 0, 30.0], [0, 0, 0, 1]]); b = move(b, M)
    return b - union([coil_hole(M3, 5.0, 7.5).translate([BR_X, y, SZ[1]]) for y in BR_Y] + [coil_hole(M3, 5.0, 7.5, -1).translate([BR_X, y, SZ[0]]) for y in BR_Y])
def nut_plate():
    """steel bar with two M4 threads, z 0 (against the plate) down to -3; drawn at x = 0"""
    a, b = ROWS[0] - 5.0, RIVY[1] + 2.5; c = rect(7.6, b - a, 2.0).translate([0, (a + b) / 2]); s = prof(c, [(-3.0, .4), (-2.6, 0), (-.15, 0), (0, .15)]); return s - union([drill(2.0, -3, 0, .3, .1, y=y) for y in ROWS[:2]] + [drill(1.006, -3, 0, .1, .1, y=y) for y in RIVY])
def rivet(r, l, hr, hh, tail=True): """solid rivet, head up, seat z = 0, the far end closed over""" ; return rev([(0, -l - (.5 * r if tail else 0))] + ([(r * 1.35, -l - .5 * r), (r * 1.5, -l - .2 * r), (r * 1.4, -l - .005)] if tail else []) + [(r - .01, -l - .005 if tail else -l), (r - .01, 0), (hr, 0)] + [(hr * cos(t), hh * sin(t)) for t in np.linspace(.2, pi / 2 - .1, 5)] + [(0, hh)], 24)
def anchor():
    """screw-on mount for a cable tie, z 0 on the metal: cable lies along y in the groove (floor at 3.7), the tie runs across x in a slot over the screw's head"""
    b = rbox(9.0, 9.0, 4.7, .8); return less(b, sink(M3, 0, 2.0), cyl(2.85, 1.9, 9), box(-9, 9, -1.5, 1.5, 2.0, 3.3, 0), cyl(5.2, -9, 9, n=96).rotate([90, 0, 0]).translate([0, 0, 8.8]), *[cyl(5.75, y - 1.2, y + 1.2, n=96).rotate([90, 0, 0]).translate([0, 0, 8.8]) for y in (-4.4, 4.4)])       # flared mouths: the wire bends here
def plug(): """push-in plug for a 5 mm jig hole, head on z = 0""" ; return rev([(1.5, -3.4), (2.2, -3.4), (2.48, -2.9), (2.48, 0), (3.6, 0), (3.6, .35), (3.3, .75), (.9, .75), (.8, .5), (0, .5), (0, -.5), (1.5, -.5)], 48)
def data_plate():
    x, y, w, h = DATA; b = prof(rect(w, h, 1.0), [(0, 0), (.5, 0), (.6, .1)]); tt = [("SHIN K140-S00", 1.7, 0, 3.2), ("SN 0007", 1.9, 0, .4), ("7075-T6", 1.4, 0, -2.8)]
    b -= union([text(s, k, .3).translate([u, v, .5]) for s, k, u, v in tt] + [box(-9, 9, -1.15, -1.0, .52, 1)]); return b - union([drill(.8, 0, .6, .02, .05, x=sx * (w / 2 - 1.8), y=sy * (h / 2 - 1.8)) for sx in (-1, 1) for sy in (-1, 1)])
def build(S, L_):
    cnt = itertools.count(); ex = (0, 0, 1); kw = dict(turns="knee"); z1 = LEG["hub"]["z1"]
    H = hub(); z0 = LEG["hub"]["z0"]; Rs = R_SHANK; on_c = lambda P, r, za, zb: union([cyl(r, za, zb, x, y, 64) for x, y in P]); shank = [(Rs * cos(a), Rs * sin(a)) for a in A["shank_screws"]]; arm = [(s * xr, y) for y, xr in zip(ROWS, XR) for s in (-1, 1)]
    def bare(body, name, region, job, M=None, **k): q = body ^ region; S.add(name, move(q, M) if M is not None else q, "alu_machined", job=job + ", masked before anodising", **k, **kw); return body - region
    Hb = bare(H, "bare_flange_land", cyl(L.r_flange + .45, z0 - .1, z0 + SKF, n=192), "land on the output flange, milled flat in one cut", layer=3)
    Hb = bare(Hb, "bare_bolt_seats", union(on_c(shank, CB_R + .05, Z_CB - SKF, Z_CB + .02), on_c(arm, CB_R + .05, Z_ARM - SKF, Z_ARM + .02)), "seats of the hub's and the arm's screws", layer=3)
    Hb = bare(Hb, "bare_arm_joint", box(-40, 40, 40, 110, P1[1] - .1, P1[1] + SKF), "face of the arm on plate 2: friction and two dowels carry the knee's torque here", layer=3)
    S.add("shin_hub", Hb, "alu_blasted", job="hub, step and arm from one billet of 7075: takes the knee's torque from the flange round the outside of the thigh ring to plate 2", cut="yes", explode=ex, layer=3, **kw)
    PL = [plate(0), plate(1)]
    for k in (0, 1):
        q = PL[k]; e = dict(explode=(0, 0, 1 if k else -1), layer=2 if k else 1); mc = [m["c"] for m in MOT if m["plate"] == k][0]; M = to_leg(k); nm = "outer" if k else "inner"
        q = bare(q, f"bare_motor_seat_{nm}", ring(MJ["opening_r"] - .2, 24.0, -.1, SKF, 128).translate([*mc, 0]) + (ring(MJ["opening_r"] - .2, MJ["opening_r"] + SKF, .3, TP - .3, 128)).translate([*mc, 0]), "seat and centring bore of the ankle motor", M, **e)
        q = bare(q, f"bare_bearing_bore_{nm}", ring(RB - .3, RB + SKF, -2.6, 2.19, 128).translate([0, AY, 0]) + ring(6.7, RB + .2, -2.82 - SKF, -2.81, 128).translate([0, AY, 0]), "seat of the 688 bearing, 16 mm H7, and its lip", M, **e)
        if k: q = bare(q, "bare_washer_seats", on_c([p for p in SP if p[1] > 100] + [bar_holes(1)[0][0]], 4.3, TP - SKF, TP + .1), "spot faces under the washers of the spacer screws and of the stop", M, **e)
        S.add(f"shin_plate_{nm}", move(q, M), "alu_blasted", job=nm + " side plate of the shin, 4 mm 7075 pocketed to a 1.5 mm skin; carries one ankle motor and one ankle bearing", **e, **kw)
    # hub screws
    sp = lambda: hand(next(cnt), 7); w = washer(M4["clear"], WAS[0], WAS[1]); hs = [polar(R_SHANK, a, Z_CB + SEAT, sp()) for a in A["shank_screws"]]
    ls = max(q for q in (8, 10, 12, 14, 16, 18, 20, 25) if Z_CB + SEAT - q > L.z_hubf - L.shank_depth + .3); S.add("shank_screw", cap_screw("M4", ls), "steel_black_oxide", hs, job=f"M4 x {ls} ISO 4762 12.9: clamps the hub on the output flange; the dowels carry the torque", cut="whole", layer=5, **kw)
    S.add("shank_washer", w, "steel_stainless", [polar(R_SHANK, a, Z_CB) for a in A["shank_screws"]], job="DIN 433 washer 4.3 x 8 x 0.5: keeps the steel head off the aluminium", cut="whole", layer=4, **kw)
    # arm joint
    aj = [T(s * xr, y, Z_ARM + SEAT, sp()) for y, xr in zip(ROWS[:2], XR) for s in (-1, 1)]; S.add("arm_screw", cap_screw("M4", 14), "steel_black_oxide", aj, job="M4 x 14 12.9: clamps arm and plate 2 into the nut plate behind", cut="whole", layer=5, **kw)
    al = [T(s * XJ, ROWS[2], Z_ARM + SEAT, sp()) for s in (-1, 1)]; S.add("arm_screw_long", cap_screw("M4", 20), "steel_black_oxide", al, job="M4 x 20 12.9: through arm and plate into the first spacers, so both plates pull on the arm", cut="whole", layer=5, **kw)
    S.add("arm_washer", w, "steel_stainless", [T(s * xr, y, Z_ARM) for y, xr in zip(ROWS, XR) for s in (-1, 1)] , job="DIN 433 washer under the arm's screws", cut="whole", layer=4, **kw)
    S.add("arm_dowel", dowel(4.0, 10.0), "steel_ground", [T(x, y, P1[0]) for x, y in PINS], job="ISO 8734 4 m6 x 10: carries the knee's torque from arm to plate in shear", cut="whole", layer=4, **kw)
    S.add("nut_plate", nut_plate(), "steel_phosphated", [T(s * XR[0], 0, P1[0]) for s in (-1, 1)], job="steel strip with two M4 threads, riveted behind plate 2 so nobody has to hold a nut", explode=(0, 0, -1), layer=1, **kw)
    S.add("nut_plate_rivet", rev([(0, -7.6), (.9, -7.55), (1.5, -7.3), (1.55, -7.02), (1.0, -7.005), (1.0, -1.0), (1.9, -.06), (1.9, -.01), (0, -.01)], 24), "alu_turned", [T(s * XR[0], y, P1[1]) for s in (-1, 1) for y in RIVY], job="2 mm aluminium rivet, sunk head under the arm: holds the nut plate until the screws are in", cut="whole", layer=2, **kw)
    S.add("threadlock_ring", rev([(2.02, 0), (2.75, 0), (2.6, -.22), (2.25, -.42), (2.02, -.45)], 24), "threadlock_blue", [T(s * XR[0], y, P1[0] - 3.0, a) for s, y, a in ((-1, ROWS[0], 0), (1, ROWS[0], 1), (-1, ROWS[1], 2), (1, ROWS[1], 3))], job="medium thread locker squeezed out behind the nut plate", cut="whole", explode=(0, 0, -1), layer=2, **kw)
    S.add("cable_grommet", grommet(), "rubber_black", job="silicone lining 10 x 10 mm: the ankle cable passes arm and plate here without touching metal", layer=4, **kw)
    # spacers
    for nm, pl, fr in (("spacer_rear", [p for p in SP if p[0] < 0], False), ("spacer_front", [p for p in SP if p[0] > 0], True)): S.add(nm, spacer(fr), "alu_turned", [T(x, y, SZ[0], hand(next(cnt), 8)) for x, y in pl], job="10 mm bar 36 long, tapped M4 both ends: keeps the two plates 36 mm apart and makes them one box", explode=(0, 0, -1), layer=0, **kw)
    ci = coil(M4, 6.5); S.add("spacer_insert", ci, "steel_stainless", [T(x, y, SZ[1]) for x, y in SP] + [T(x, y, SZ[0]) @ rx(pi) for x, y in SP], job="M4 wire thread insert: steel thread in the soft end of the bar", cut="whole", layer=0, **kw)
    S.add("spacer_screw", cap_screw("M4", 12), "steel_black_oxide", [T(x, y, P1[1] + SEAT, sp()) for x, y in SP if y > 100], job="M4 x 12 12.9: outer plate onto the spacer", cut="whole", layer=4, **kw)
    S.add("spacer_washer", w, "steel_stainless", [T(x, y, P1[1]) for x, y in SP if y > 100], job="DIN 433 washer under the spacer screws", cut="whole", layer=3, **kw)
    S.add("spacer_screw_flat", csk_screw("M4", 12), "steel_black_oxide", [T(x, y, P0[0]) @ rx(pi) @ rz(sp()) for x, y in SP], job="M4 x 12 ISO 14581: inner plate onto the spacer, flush, because the other leg passes close by", cut="whole", explode=(0, 0, -1), layer=3, **kw)
    # knee stop
    F = rz(A_STOP); bh = bar_holes(0); S.add("stop_bar", move(stop_bar(), F), "alu_blasted", job="knee stop: ties the two horns together and meets the thigh's rubber at 125 degrees of bend", explode=(1, 0, 0), layer=1, **kw)
    for zs, y, n in STRIKES:
        M = F @ on_z((R_STOP + .4, y, 30.0), (0, n, 0)); nm, w_ = ("bend", "125 degrees of bend") if n > 0 else ("straight", "3 degrees past straight"); S.add(f"stop_strike_{nm}", move(strike(zs), M), "steel_gear", job=f"hardened face of the knee stop, 2.5 mm, meets the thigh's rubber at {w_}, so the rubber wears no hollow into the aluminium", explode=(n, n, 0), layer=2, **kw)
        S.add("strike_screw", csk_screw("M2.5", 6), "steel_black_oxide", [M @ T(0, z - 30.0, 2.48, sp()) for z in zs], job="M2.5 x 6 flat head: holds the strike face, sunk so rubber never sees it", cut="whole", explode=(n, n, 0), layer=3, **kw)
    (bx, by), (dx, dy) = bh[0][0], bh[1][0]
    S.add("stop_screw", cap_screw("M4", 12), "steel_black_oxide", [T(bx, by, P1[1] + SEAT, sp())], job="M4 x 12 12.9: outer horn onto the stop bar", cut="whole", layer=4, **kw); S.add("stop_washer", w, "steel_stainless", [T(bx, by, P1[1])], job="DIN 433 washer", cut="whole", layer=3, **kw)
    S.add("stop_screw_flat", csk_screw("M4", 12), "steel_black_oxide", [T(bx, by, P0[0]) @ rx(pi)], job="M4 x 12 flat head: inner horn onto the stop bar", cut="whole", explode=(0, 0, -1), layer=3, **kw)
    S.add("stop_insert", ci, "steel_stainless", [T(bx, by, SZ[1]), T(bx, by, SZ[0]) @ rx(pi)], job="M4 wire thread insert in the stop bar", cut="whole", **kw)
    S.add("stop_dowel", dowel(3.0, 10.0), "steel_ground", [T(dx, dy, P1[0] - 6.0), T(dx, dy, P0[1] + 6.0) @ rx(pi)], job="ISO 8734 3 m6 x 10: keeps the bar from turning round its screw when the stop is hit", cut="whole", layer=3, **kw)
    # brace
    S.add("cross_brace", brace(), "alu_blasted", job="X between the plates behind the shin: stops the box from leaning over when the foot twists", explode=(-1, 0, 0), layer=2, **kw)
    S.add("brace_insert", coil(M3, 5.0), "steel_stainless", [T(BR_X, y, SZ[1]) for y in BR_Y] + [T(BR_X, y, SZ[0]) @ rx(pi) for y in BR_Y], job="M3 wire thread insert in the foot of the brace", cut="whole", **kw)
    S.add("brace_screw", csk_screw("M3", 10), "steel_black_oxide", [T(BR_X, y, P1[1] - .02, sp()) for y in BR_Y] + [T(BR_X, y, P0[0] + .02) @ rx(pi) @ rz(sp()) for y in BR_Y], job="M3 x 10 flat head: plate onto the brace, flush", cut="whole", layer=3, **kw)
    # front edge threads
    S.add("guard_insert", coil(M25, 5.0), "steel_stainless", [on((FX, y, z), (1, 0, 0)) for y in FY for z in LEG["shin_cover"]["z"]], job="M2.5 wire thread insert in the plate's front edge: the guard comes off often", cut="whole", explode=(1, 0, 0), layer=2, **kw)
    # cable anchors
    an = [to_leg(1) @ T(x, y, 0) @ rx(pi) for x, y in TIES]; S.add("tie_anchor", anchor(), "plastic_black", an, job="screw-on mount for a cable tie: the harness never hangs from its plugs", cut="whole", layer=1, **kw)
    S.add("tie_anchor_screw", csk_screw("M3", 5), "steel_stainless", [M @ T(z=1.99) @ rz(sp()) for M in an], job="M3 x 5 flat head: holds the cable tie mount, the tie passes over its head", cut="whole", layer=2, **kw)
    S.add("jig_plug", plug(), "plastic_black", [to_leg(k) @ T(x, y, TP) for k in (0, 1) for x, y in JIG] , job="plug in the 5 mm hole the plate was pinned by on the milling fixture: keeps dust out", cut="whole", explode=(0, 0, 1), layer=3, **kw)
    S.add("data_plate", data_plate(), "label_plate", [T(DATA[0], DATA[1], P1[1], pi)], job="data plate: assembly drawing, serial number, alloy", layer=4, **kw)
    S.add("data_plate_rivet", rivet(.8, TP + .6, 1.35, .55), "alu_turned", [T(DATA[0] + sx * (DATA[2] / 2 - 1.8), DATA[1] + sy * (DATA[3] / 2 - 1.8), P1[1] + .6) for sx in (-1, 1) for sy in (-1, 1)], job="1.6 mm drive rivet for the data plate", cut="whole", layer=5, **kw)
    # marks and witness paint
    S.add("laser_mark", [marks_of(ARM_MARK), move(marks_of(PLATE_MARKS), to_leg(0))], "plastic_black", job="drawing number and serial number, cut 0.1 deep and filled black", cut="whole", layer=4, **kw)
    S.add("angle_scale", scale(), "plastic_black", job="knee angle, -3 to 125 degrees, every degree a line, numbers every 30: read against the pointer on the thigh ring", cut="whole", layer=4, **kw)
    pb = []; sc = cap_screw("M4", ls)
    for i, M in enumerate(hs): under = abs(M[0, 3]) < 4 and M[1, 3] > 0; a = hand(i, 31); q = move(stroke(2.5, 1.7, .16, 1, 32) if under else stroke(4.9, 1.7, .32, i % 4, 32)       # the one under the cable cover: a short stroke from head to counterbore, below the face
       , T(M[0, 3], M[1, 3], z1 - .19) @ rz(a) @ T(1.95)) - H - move(sc, M); pb.append(max(q.decompose(), key=lambda m: m.volume()))
    S.add("witness_paint", pb, "torque_stripe", job="stripe of witness paint over head and hub: broken paint shows a screw that moved", cut="whole", layer=6, **kw)
    # shapes and sizes of my own, no strength calculation behind them
    own = ("shin_hub", "shin_plate_", "bare_", "spacer_rear", "spacer_front", "nut_plate", "stop_bar", "stop_strike", "cross_brace", "cable_grommet", "tie_anchor", "jig_plug", "data_plate", "threadlock", "witness")
    for q in S.parts: q["note"] = "assumed" if q["name"].startswith(own) and not q["name"].endswith("_screw") else q["note"]
