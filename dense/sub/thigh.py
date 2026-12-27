"""The thigh: one part, five-axis milled from 7075 plate, from the ring round the actuator's nose to the ring at the hip, and everything screwed, pressed, riveted or stuck to it.
Load path: ears of the gear housing -> 4 dowels and the ring's 4 mm flange -> ring wall -> shelf and gussets -> side walls and saddle -> truss pockets -> hip spool -> 12 bolts."""
from kit import *

# small sizes of this file, each with its reason
R_TOOL = 3.0          # end mill 6 mm: no inside corner is sharper
FLOOR = 0.9           # corner radius of that cutter, left at the foot of every wall
BREAK = 0.35          # broken edge, a bright line and no more
FLANGE = 4.0          # what the 8 ear screws clamp: 40.44 to 44.44
STEP_R = R_EAR + 3.15 # the ring's bore opens here above the flange, so that heads, washers and a key get in
SADDLE_R = 43.0; SADDLE_WALL = 4.6
SKIN = 1.2            # what a pocket leaves of a 4 mm wall
PLUG_Z = 9.6; WALL_Y = -52.7   # nothing of the thigh below this height where the two power plugs stick out; the rear side wall starts past them
WASH25, WASH3, WASH4 = 0.5, 0.5, 0.8                    # washer thickness, ISO 7092
CPL = 4.0             # thickness of the hip coupling ring
BUMP_H = 6.0          # thickness of the rubber bumper
SEAT = 0.012          # hair of air under a head, so that seat and washer do not share metal
BRG = dict(d=40.0, D=52.0, B=7.0)                        # 61808, thin section bearing at the hip

RG, BX, HP = LEG["thigh_ring"], LEG["thigh_box"], LEG["hip"]
Z0, Z1, RO = RG["z0"], RG["z1"], RG["ro"]; ZS = Z0 + FLANGE; RI = LEG["pilot_r"] + LEG["pilot_gap"]
X0, X1 = BX["x"]; ZA, ZB = BX["z"]; W = BX["wall"]; YK, YH = -36.0, BX["y1"]                # the saddle's horns reach up the barrel to y = -36
ZC = LEG["centre_z"]; H = on((0, HP["y"], ZC), (1, 0, 0))                                    # hip frame: z' = x of the machine, angle 0 toward the knee, 90 toward +z

# ------------------------------------------------------------ milling
def M4(u, v, n, p): m = np.eye(4); m[:3, 0], m[:3, 1], m[:3, 2], m[:3, 3] = u, v, n, p; return m
F_TOP = M4((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, ZB))                                      # side wall that looks to the output: outline in (x, y)
F_BOT = M4((0, 1, 0), (1, 0, 0), (0, 0, -1), (0, 0, ZA))                                     # side wall that looks to the rear cover: (y, x)
F_BACK = M4((0, 0, 1), (0, 1, 0), (-1, 0, 0), (X0, 0, 0))                                    # back wall, outside: (z, y)
F_IN = M4((0, 1, 0), (0, 0, 1), (1, 0, 0), (X0 + W, 0, 0))                                   # back wall, inside: (y, z)
def outline(cs):
    P = max(cs.to_polygons(), key=lambda q: abs(CrossSection([q]).area())); P = np.asarray(P, float); d = np.linalg.norm(np.roll(P, -1, 0) - P, axis=1); P = P[d > .02]
    return P if np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]) > 0 else P[::-1]
def rounded(pts, r=R_TOOL, land=0.): """polygon shrunk by land, corners as the cutter leaves them""" ; return outline(poly(pts).offset(-(land + r), m3.JoinType.Miter, 4).offset(r, m3.JoinType.Round, 2, 28))
def inset(P, d):
    e = np.roll(P, -1, 0) - P; n = np.stack([e[:, 1], -e[:, 0]], 1); n /= np.linalg.norm(n, axis=1)[:, None]; k = np.roll(n, 1, 0); m = (n + k) / (1 + (n * k).sum(1))[:, None]; return P - m * d
def stack(P, zs): """solid through insets of one outline: [(z, inset), ...] from below""" ; return loft([np.c_[inset(P, i), np.full(len(P), z)] for z, i in zs])
def pocket(P, depth, f=FLOOR, lip=.22, marks=True):
    """what the cutter takes out: mouth at z = 0, floor at -depth with its corner radius, a broken edge at the mouth, and two rounds that went a hair deeper"""
    q = [(-depth + f * (1 - cos(t)), f * (1 - sin(t))) for t in np.linspace(0, pi / 2, 4)]; b = stack(P, q + [(-lip, 0.), (0., -lip), (1., -lip)]); out = [b]
    if marks:
        for i, d in ((f + 1.9, .035), (f + 4.6, .07)):
            s = CrossSection([P]).offset(-i, m3.JoinType.Round, 2, 20)
            if not s.is_empty() and s.area() > 6: out.append(s.extrude(.5).translate([0, 0, -depth - d]))
    return union(out)
def through(P, z0, z1, lip=.22): return stack(P, [(z0 - 1, -lip), (z0, -lip), (z0 + lip, 0), (z1 - lip, 0), (z1, -lip), (z1 + 1, -lip)])
def hole(r, depth, lip=.2, tip=True): """drilled from z = 0 downward, edge broken, drill point left at the end""" ; return rev([(0, -depth - (r * .58 if tip else 0)), (r, -depth), (r, -lip), (r + lip, 0), (r + lip, 1), (0, 1)])
def coil(size, l): """wire thread insert, tang broken off, top one turn below the face""" ; s = SCREW.get(size) or _p(size); p = s["p"]; w = .78 * p; return sweep(helix(s["d"] / 2 + w / 2 + .012, p, l / p - 1.4, -l + .5 * p, per=26), [(w / 2, 0), (0, w / 2), (-w / 2, 0), (0, -w / 2)])
def _p(size): d = float(size[1:]); return dict(d=d, p={5: .8, 6: 1.}[d])
def r_ins(size): s = SCREW.get(size) or _p(size); return s["d"] / 2 + .78 * s["p"] + .025
def ins_hole(size, l, extra=2.0): return hole(r_ins(size), l + extra, .15)


# ------------------------------------------------------------ the part
CB, TB = LEG["thigh_cover"], LEG["thigh_tray"]                                               # the bosses of the cover keep y and z, their faces follow the rim
def cover_bosses(): return [(float(rim(y)), y, z) for _, y, z in CB["bosses"]]
DOOR = LEG["thigh_cable_door"]; DX = DOOR["x"][1]; DY = DOOR["y"][1]
JIG = [(-74.0, ZC), (-287.0, ZC)]                                                            # two 6 mm reamed holes in the back wall: the part hangs on them in the mill
HB = around(12, pi / 12); HD = [rad(120), rad(300)]                                                      # hip bolts and dowels
STRAP = (15.6, -283.0)                                                                       # earth point on the side wall
PLATE = (-3.0, -86.0, 34.0, 17.0)                                                            # data plate: x, y, length, height, on the wall that looks to the output
yF = [-104., -145., -205., -265.]; yB = [-124., -175., -235., -289.]                         # nodes of the truss: front chord at the cover's screws, back chord between them

# ------------------------------------------------------------ the shape of the outside
def rim(y):
    """front edge of both side walls, agreed with the cover: 22 at the knee, 30 at y = -232, 28 at the hip, then under the face of the hip flange"""
    y = np.asarray(y, float); w = np.clip((-y - 62) / 170, 0, 1); q = np.clip((-y - 232) / 55, 0, 1); return X1 + 8 * w * w * (3 - 2 * w) - 1.8 * q * q - 1.7 * ss(-y, 287, 296)
def bow(y): """how far the two chords of the back wall stand out to the rear""" ; return 4.6 * ss(-np.asarray(y, float), 128, 215) * (1 - ss(-np.asarray(y, float), 244, 296))
C_WAIST = 6.0         # largest cut on the two rear edges: the inner corner (R 2.6) still leaves 2.4 mm there
CH = 2.0              # the two chords stand this much proud of the side walls
DG = 1.1              # the diagonals stand this much proud: lower than the chords
LOW = 1.2             # height of the thin ribs on the pocket floors
LIP = 4.8             # the cover's lip covers this much of the side walls behind their rim: nothing stands proud there
R_FL = 300.0          # flare from chord to hip ring
MASS = [0.]; WIN = []        # filled by body(): the beam's own mass, the outlines of the windows
PORT_R, PORT_X = 10.0, -4.0            # port for the harness hose through the hip spool, agreed with the harness
BARE = 0.10           # depth of the faces that are milled bare after anodising
def ss(x, a, b): x = np.clip((np.asarray(x, float) - a) / (b - a), 0, 1); return x * x * (3 - 2 * x)
def waist(y): """1 just above the knee, 0 at both ends""" ; return ss(-np.asarray(y, float), 78, 125) * (1 - ss(-np.asarray(y, float), 148, 264))
def cut_c(y): return .6 + (C_WAIST - .6) * waist(y)
def x_front(y): return rim(np.maximum(y, -287.)) - LIP - 4.4 * waist(y) + 1.0 * ss(-np.asarray(y, float), 288.5, 306)                       # outer edge of the front chord
def x_rear(y): return X0 + cut_c(y) + CH                                                                       # the facet cuts the rear chord here
def w_front(y): return 3.4 + 1.8 * ss(-np.asarray(y, float), 288, 306)
def rise(y):
    """height of the chords over the side wall: flat, then an arc of R_FL that ends as a tangent on the hip ring"""
    y = np.asarray(y, float); h0 = ZB - ZC + CH; ro = HP["ro"]; dy = math.sqrt((ro + R_FL) ** 2 - (h0 + R_FL) ** 2); yt = HP["y"] + dy; e = np.maximum(0, yt - y); arc = h0 + R_FL - np.sqrt(np.maximum(1., R_FL ** 2 - e ** 2)); on_ring = np.sqrt(np.maximum(0, ro ** 2 - (y - HP["y"]) ** 2)) - .5
    return np.where(y < HP["y"] + dy * ro / (ro + R_FL), on_ring, arc) - (ZB - ZC) - CH * (1 - ss(-y, 97, 116))
def bar(ys, xi, xo, h, z0=-3.0, c=.35):
    """a milled rib that follows a curve: section with broken edges, lofted along y; local z = 0 is the face of the wall"""
    return loft([np.array([(i, y, z0), (o, y, z0), (o, y, k - c), (o - c, y, k), (i + c, y, k), (i, y, k - c)]) for y, i, o, k in zip(ys, xi, xo, np.maximum(h, z0 + 2 * c + .1))])
def ribs(nodes, w): """bands between nodes, with a round pad on each""" ; return CrossSection.batch_boolean([poly(_band(a, b, w)) for a, b in zip(nodes, nodes[1:])] + [CrossSection.circle(w * .5 + 1.5, 40).translate(tuple(map(float, n))) for n in nodes], m3.OpType.Add)
def _band(a, b, w): a, b = np.array(a, float), np.array(b, float); d = b - a; d /= np.linalg.norm(d); n = np.array([-d[1], d[0]]) * w / 2; return [a - n, b - n, b + n, a + n]
def cells(region, land=0.):
    """what is left between ribs, as the 6 mm cutter can reach it"""
    c = region.offset(-(land + R_TOOL), m3.JoinType.Miter, 4).offset(R_TOOL, m3.JoinType.Round, 2, 28); return [outline(q) for q in c.decompose() if q.area() > 30]
SY = np.unique(np.r_[np.linspace(-97, -284, 60), np.linspace(-284, -323, 40)])                                        # stations along the beam
def nodes(): """truss nodes on the two chords: Warren truss, load runs from the ring down to the hip""" ; y = [-99., -122., -147., -173., -199., -225., -251., -277.]; return [((x_front(v) - 2.0) if i % 2 == 0 else (x_rear(v) + 1.6), v) for i, v in enumerate(y)]

def side(sign):
    """relief and pockets of one side wall, drawn in (x, y) with z = 0 on the wall's outer face. sign +1: the wall that looks to the output"""
    N = [(float(x), y) for x, y in nodes()]; y = SY; xf, xr, wf = x_front(y), x_rear(y), w_front(y); h = rise(y); dia = ribs(N, 2.6)
    add = [bar(y, xf - wf + .25, xf, h), bar(y, np.full(len(y), X0), xr + 3.2 - .25, h), slab(dia ^ poly([(q, v) for q, v in zip(xf - 1, y)] + [(q, v) for q, v in zip((xr + 1)[::-1], y[::-1])]), -3, DG, .3)]
    pad = CrossSection.circle(4.4, 48).translate(STRAP)
    if sign > 0: add += [cyl(4.4, -3, Z_STRAP - ZB, *STRAP, c=.3), rev([(0, -3), (6.2, -3), (6.2, -.1), (5.2, .25), (4.55, 1.0), (4.4, 1.9), (0, 1.9)], 48).translate([*STRAP, 0])]
    m = (y <= -100) & (y >= -303); reg = poly([(q, v) for q, v in zip((xf - wf)[m], y[m])] + [(q, v) for q, v in zip((xr + 3.2)[m][::-1], y[m][::-1])]) - dia
    if sign > 0: reg -= pad.offset(.3, m3.JoinType.Round)
    cut = []; low = []
    for i, P in enumerate(sorted(cells(reg), key=lambda q: -q[:, 1].mean())):
        win = sign > 0 and i in (2, 3, 4); k = pocket(P, W - SKIN, marks=not win); c = P.mean(0)
        if win: WIN.append(P)
        if win: k += through(outline(CrossSection([P]).offset(-3.4, m3.JoinType.Round, 2, 40)), -W - .5, -W + SKIN)              # goes right through, a land is left as a step
        elif abs(CrossSection([P]).area()) > 120:                                                                                    # thin low ribs from the middle to the three walls
            for a in (0.5, 0.5 + 2 * pi / 3, 0.5 + 4 * pi / 3): k -= move(box(0, 40, -.7, .7, -W + SKIN - .2, -W + SKIN + LOW, c=.2), T(*c, 0, a + (pi if c[0] > -4 else 0)))
            k -= rev([(0, -W + SKIN - .2), (2.6, -W + SKIN - .2), (2.6, -W + SKIN + LOW - .3), (2.3, -W + SKIN + LOW), (0, -W + SKIN + LOW)], 32).translate([*map(float, c), 0])
        cut.append(k)
    return union(add), cut

def tongue():
    """the ring's outline runs on into the back wall; stays under z = 44.4, the shin's nut plate passes at 45 when the knee is bent"""
    a = rad(206); P = spline([(RO * cos(a) + .2, RO * sin(a), 0), (-37.6, -37.5, 0), (-32.6, -53, 0), (-29.4, -74, 0), (-27.7, -100, 0), (-26.9, -124, 0)], 1.5)[:, :2]
    c = poly([tuple(q) for q in P] + [(-22, -124), (-22, -50), (-24, -38)]) - CrossSection.circle(RO - 1, 200); zt = 44.4
    w = cells(c.offset(.01) - CrossSection.circle(RO + .6, 200) - rect(20, 200).translate([X0 + 10.8, -80]), 2.4 - 0.)
    t = slab(c, Z0, zt, .4); return t, [move(through(q, -(zt - Z0), 0), T(z=zt)) for q in w]

def body():
    WIN.clear()
    # the plate: C profile, cavity milled from the front
    outer = slab(CrossSection([rounded([(X0, YH - 22), *[(float(rim(v)), v) for v in np.linspace(YH - 22, -62, 90)], (X1, YK), (X0, YK)], 1.2)]), ZA, ZB, .5)
    arc = SADDLE_R + SADDLE_WALL; q = np.linspace(rad(270) - math.asin(-(X0 + W) / arc), rad(270) + math.asin((X1 + 1) / arc), 40)
    cav = rounded([(arc * cos(a), arc * sin(a)) for a in q] + [(X1 + 16, arc * sin(q[-1])), (X1 + 16, YH - 30), (X0 + W, YH - 30)], 2.6)
    f = 2.4; ql = [(ZA + W + f * (1 - cos(t)), f * (1 - sin(t))) for t in np.linspace(0, pi / 2, 6)]; qh = [(ZA + ZB - z, i) for z, i in ql[::-1]]; cavity = stack(cav, ql + qh)
    lv = [box(x, X1 + 16, YH + 4, -56, ZA + W - d, ZB - W + d) for x, d in ((-9., .035), (3.5, .07), (14., .105))]            # the walls were cut in four passes: each left a line
    b = outer - union([cavity] + lv); MT, MB_ = T(z=ZB), M4((1, 0, 0), (0, 1, 0), (0, 0, -1), (0, 0, ZA)); k = []
    for sg, M in ((1, MT), (-1, MB_)):
        add, cut = side(sg); b += move(add, M) if sg > 0 else _mir(add); k += [move(c, M) if sg > 0 else _mir(c) for c in cut]
    # hip: a spool with two flanges, webs and bosses, turned and milled
    ri, ro = HP["ri"], HP["ro"]; xa, xb = HP["face_x"]; tb, tn = 29.4, 27.2; c = BREAK                    # barrel: 29.4 over the bearing seat and round the hose port, 27.2 elsewhere
    spool = rev([(ri - .5, xa), (ro - c, xa), (ro, xa + c), (ro, xa + 6 - c), (ro - c, xa + 6), (tb + 2.2, xa + 6), (tb + .6, xa + 6.7), (tb, xa + 8.3), (tb, xa + 12.6), (tn + .5, xa + 14.6), (tn, xa + 16), (tn, xb - 11.5), (tn + .7, xb - 9.4), (tb + .6, xb - 8.7), (tb + 2.2, xb - 8), (ro - c, xb - 8), (ro, xb - 8 + c), (ro, xb - c), (ro - c, xb), (ri - .5, xb)], 160)
    bosses = [rev([(0, xb - 16.5), (2.8, xb - 16.5), (4.5, xb - 14.6), (4.5, xb - 7), (0, xb - 7)], 40).translate([HP["bolt_r"] * cos(a), HP["bolt_r"] * sin(a), 0]) for a in HB]
    webs = [move(slab(rect(ro - tb, 2.2), xa + 5, xb - 7), T(a=a) @ T((ro + tb) / 2 - 1.2)) for a in around(12, 0)]
    seat = sector(ri, tb, rad(-32), rad(32), xa + 9, xb - 9, 40); b = union(b, move(union([spool, seat] + bosses + webs), H))
    # two chords along the back wall, bowed to the rear; the facet of the waist cuts their outer flanks
    v = np.linspace(-126, -297, 60); zi = ZA + cut_c(v) + .6; b += move(bar(v, zi, zi + bow(v) + 2.3, bow(v)), F_BACK) + _mir(move(bar(v, zi, zi + bow(v) + 2.3, bow(v)), F_BACK), local=False)
    # knee: ring plate, blended into the beam with a 24 mm corner in front and 8 mm behind, the tongue, a shelf inside, three gussets that carry the shelf's load into the wall
    pl = CrossSection.circle(RO, 220) + rect(X1 - X0, 34, .5).translate([(X0 + X1) / 2, -49]); blend = lambda r: pl.offset(r, m3.JoinType.Round, 2, 160).offset(-r, m3.JoinType.Round, 2, 160)
    plate = (blend(8) ^ rect(100, 200).translate([-50, 0])) + (blend(24) ^ rect(100, 200).translate([50, 0])); tg, tw = tongue(); k += tw
    b = union(b, slab(plate, Z0, Z1, BREAK), tg)
    for x in (-17.5, -4.5, 7.0): b += Manifold.hull_points(np.array([(x + s, y, z) for s in (-1.1, 1.1) for y, z in ((-60, Z0 + 1.2), (-60, ZB - 2), (-101, ZB - W - .2), (-101, ZB - 2), (-66, Z0 + 1.2))]))
    # bosses of cover and tray
    for x, y, z in cover_bosses():
        s = 1 if z > ZC else -1; w = ZB - 2 if s > 0 else ZA + 2; r = CB["boss_r"]; zz = sorted((z, w)); sh = y > -90 and s < 0; e0, e1, e2 = (10.7, 9.3, 10.7) if sh else (17., 12.5, 18.)                     # the boss beside the two bus plugs ends at x = 11.3
        b = union(b, move(rev([(0, -e0), (2.2 if sh else 1.2, -e0), (r, -e1), (r, -.3), (r - .3, 0), (0, 0)], 40), on((x, y, z), (1, 0, 0))), Manifold.hull_points(np.array([(xx, y + dy, zv) for (xx, dy) in ((x - .3, -r), (x - .3, r), (x - e1, -r), (x - e1, r), (x - e2, -1), (x - e2, 1)) for zv in zz])))
    for x, y, z in TB["bosses"]: r = TB["boss_r"]; b += move(rev([(0, -5), (r + 1.4, -5), (r + 1.4, -(x - X0 - W) + .05), (r + .35, -(x - X0 - W) + .35), (r, -(x - X0 - W) + 1.3), (r, -.25), (r - .25, 0), (0, 0)], 48), on((x, y, z), (1, 0, 0)))
    for z in (24.0, 36.0): b += box(X0 + 2, X0 + W + 2.6, -262, -92, z - .9, z + .9, c=.2)                                    # two low stringers under the tray
    # cuts ------------------------------------------------------------------------------------------------
    # the waist: a facet along both rear edges that grows from 0.6 to 6 mm and back
    yy = np.linspace(-60, -291, 70); t = 9.0
    for sg in (1, -1): k.append(loft([np.array([(X0 + c_ + t, y, t), (X0 - t, y, t), (X0 - t, y, -c_ - t)]) @ np.diag([1, 1, sg]) + (0, 0, ZB if sg > 0 else ZA) for y, c_ in zip(yy, cut_c(yy))]) if sg > 0 else _mir(loft([np.array([(X0 + c_ + t, y, ZB + t), (X0 - t, y, ZB + t), (X0 - t, y, ZB - c_ - t)]) for y, c_ in zip(yy, cut_c(yy))]) , local=False))
    k.append(move(rev([(0, -9), (PORT_R + .4, -9), (PORT_R + .4, -6.2), (PORT_R, -5.6), (PORT_R, .1 - 3.0), (PORT_R, 9), (0, 9)], 72), on((PORT_X, HP["y"] + tb, ZC), (0, 1, 0)))); k.append(move(cyl(12.4, -9, 12, n=72, c=0), on((PORT_X, HP["y"] + tb, ZC), (0, 1, 0))) - move(cyl(tb, -40, 40, n=200, c=0), H))                # port for the harness hose into the hip's bore, and a free seat for its grommet
    m_ = np.array([.629, -.777]); k.append(Manifold.hull_points(np.array([(*(m_ * d + np.array([-m_[1], m_[0]]) * q), z) for d, z in ((26.8, Z1 - .7), (28.6, ZB + .1), (28.6, ZB + 1), (0, Z1 - .7), (0, ZB + 1)) for q in (-75, -30)])) ^ box(X0 - 9, 0, -62, -30, 40, 60, c=0) - cyl(RO + 1.2, 0, 90, n=200))       # corner taken down: the shin's hub passes here up to 129 degrees, so the rubber works before metal meets metal
    k += [cyl(SADDLE_R, -5, Z0, n=240), rev([(SADDLE_R - .1, Z0 - .5), (SADDLE_R + .4, Z0 - .5), (SADDLE_R, Z0), (SADDLE_R - .1, Z0)], 200)]
    k += [rev([(0, Z0 - 3), (RI + .4, Z0 - 3), (RI + .4, Z0), (RI, Z0 + .4), (RI, ZS - .3), (RI + .3, ZS), (STEP_R - .8, ZS), (STEP_R - .23, ZS + .23), (STEP_R, ZS + .8), (STEP_R, Z1 - .5), (STEP_R + .5, Z1), (STEP_R + .5, ZB + 1), (0, ZB + 1)], 240)]
    k += [box(X0 - 1, X1 + 1, WALL_Y, YK + 3, ZA - 1, PLUG_Z, c=.3), rev([(0, Z1), (RO + 1.2, Z1), (RO + 2.8, ZB), (RO + 2.8, ZB + 1), (0, ZB + 1)], 200)]
    # the wall over the ring: three pockets that follow the ring, between the gussets behind it
    for x0, x1 in ((-20.6, -6.2), (-2.8, 5.2), (8.8, 18.0)):
        reg = (rect(200, 30).translate([0, -59.6]) - CrossSection.circle(56.4, 200)) ^ rect(x1 - x0, 60).translate([(x0 + x1) / 2, -60])
        for P in cells(reg): k.append(move(pocket(P, W - SKIN), F_TOP))
    # the ring between its screws: arc pockets of a 4 mm cutter; none where the stop is screwed on from below
    for a0, a1 in ARCS: k.append(move(pocket(arc_slot(42.7, 47.2, a0, a1, 2.0), 6.4, .6, marks=False), T(z=Z1)))
    k += [move(through(rounded([(y, x) for x, y in ((-DX, DOOR["y"][0]), (DX, DOOR["y"][0]), (DX, DY), (-DX, DY))]), -W, 0), F_BOT)] + [move(through(np.array(circle(r_ins("M3"), 32)), -W, 0, .15), F_BOT @ T(CLAMP[1], CLAMP[0]))]
    # hip: bearing seat from the back with its groove, bore, edges
    k += [move(rev([(0, xa - 1), (BRG["D"] / 2 + .35, xa - 1), (BRG["D"] / 2 + .35, xa), (BRG["D"] / 2, xa + .35), (BRG["D"] / 2, xa + 1.5), (BRG["D"] / 2 + 1.5, xa + 1.5), (BRG["D"] / 2 + 1.5, xa + 3.65), (BRG["D"] / 2, xa + 3.65), (BRG["D"] / 2, xa + 3.65 + BRG["B"]), (ri, xa + 3.65 + BRG["B"]), (ri, xb - .35), (ri + .35, xb), (ri + .35, xb + 1), (0, xb + 1)], 200), H)]
    k += [move(ins_hole("M4", 8.0, 2.5), H @ T(HP["bolt_r"] * cos(a), HP["bolt_r"] * sin(a), xb)) for a in HB] + [move(hole(2.01, 7, tip=False), H @ T(HP["bolt_r"] * cos(a), HP["bolt_r"] * sin(a), xb)) for a in HD]
    k += [move(through(rounded([(-8, 31.6), (8, 31.6), (6.6, 36.8), (-6.6, 36.8)], 1.5), xa, xa + 6), H @ T(a=a)) for a in around(6, pi / 6)]        # weight taken out of the rear flange, away from the beam
    # the back wall: triangles between two curved edges, with a low rib on each floor
    ys = [-93, -119, -145, -171, -197, -223, -249, -275, -292]; zl = lambda y, d=0.: ZA + float(cut_c(y) + bow(y)) + 2.9 + d; zu = lambda y, d=0.: ZB - float(cut_c(y) + bow(y)) - 2.9 - d; st_ = np.linspace(-91, -292, 60)
    N = [((zl(y, -1.2) if i % 2 else zu(y, -1.2)), y) for i, y in enumerate(ys)]; reg = poly([(zl(y), y) for y in st_] + [(zu(y), y) for y in st_[::-1]]) - ribs(N, 2.4)
    for z, y in [(zj, yj) for yj, zj in JIG]: reg -= CrossSection.circle(6.5, 40).translate((float(z), float(y)))
    for P in cells(reg):
        g = pocket(P, W - SKIN - .1); c_ = P.mean(0); fl = -(W - SKIN - .1)
        if CrossSection([P]).area() > 150: g -= union([move(box(0, 40, -.7, .7, fl - .2, fl + LOW, c=.2), T(*c_, 0, a)) for a in ((pi / 2, -pi / 6 , pi + pi / 6) if c_[0] > ZC else (-pi / 2, pi / 6, pi - pi / 6))] + [rev([(0, fl - .2), (2.6, fl - .2), (2.6, fl + LOW - .3), (2.3, fl + LOW), (0, fl + LOW)], 32).translate([*map(float, c_), 0])])
        g -= union([rev([(0, fl - .2), (4.2, fl - .2), (4.2, fl + 1.2), (3.9, fl + 1.5), (0, fl + 1.5)], 36).translate([z, y, 0]) for _, y, z in TB["bosses"]])        # low pads under the threads of the tray
        k.append(move(g, F_BACK))
    # plain places near the knee: the rear wall on both sides of the hang hole, and the strip over the cable door
    for z0, z1, y0, y1 in ((11.5, 22.0, -88.0, -47.0), (25.2, 37.6, -64.0, -47.0)): k.append(move(pocket(rounded([(z0, y0), (z1, y0), (z1, y1), (z0, y1)]), W - SKIN - .1), F_BACK))
    for x0, x1 in ((-17.5, -1.2), (1.2, 16.5)): k.append(move(pocket(rounded([(y, x) for x, y in ((x0, -95.6), (x1, -95.6), (x1, -84.4), (x0, -84.4))]), W - SKIN), F_BOT))
    # threads, dowels, jig holes
    k += [cyl(SCREW["M2.5"]["clear"] / 2, Z0 - 1, ZS + 1, R_EAR * cos(a), R_EAR * sin(a)) for a in A["ears_screws"]] + [cyl(2.0, Z0 - 1, ZS + 1, R_EAR * cos(a), R_EAR * sin(a)) for a in A["ears_dowels"]]
    k += [move(ins_hole("M3", 6.0, 1.3), on(p, (1, 0, 0))) for p in cover_bosses()] + [move(ins_hole("M3", 4.5, .8), on(p, (1, 0, 0))) for p in TB["bosses"]]
    k += [move(cyl(3.0, -9, 1, c=0), on((X0, y, z), (-1, 0, 0))) for y, z in JIG] + [move(ins_hole("M3", 6.0, 1.1), T(*STRAP, Z_STRAP))]
    # where the bus cables cross the wall: two round notches in its edge, and a ramp down into the opening
    k += [cyl(4.6, ZA - 1, PLUG_Z, s * 14.8, WALL_Y + 1.8, c=0) for s in (-1, 1)] + [Manifold.hull_points(np.array([(x, y, z) for x in (-15.6, 15.6) for y, z in ((DOOR["y"][0] + 1.7, ZA - .01), (DOOR["y"][0] + 1.7, ZA - 1), (DOOR["y"][0] - .2, ZA + 1.9), (DOOR["y"][0] - .2, ZA - 1))]))]
    k += [move(ins_hole("M2.5", 3.2, 2.), on((x, y, ZA), (0, 0, -1))) for x, y in DOORS]
    k += [move(ins_hole("M5", 6.0, 1.5), H @ on(p, d)) for p, d in LIFT]
    k += [move(hole(1.05, 2.8), T(x, y, ZB)) for x, y in rivets()]
    # threads and pin holes for the knee stop's bracket, in the ring's rear face
    k += [move(ins_hole("M3", 6.0, 1.2), on((R_STOP * cos(a), R_STOP * sin(a), Z0), (0, 0, -1))) for a in STOP_A + STOP2_A] + [move(hole(1.5, 4.2, tip=False), on((R_STOP * cos(a), R_STOP * sin(a), Z0), (0, 0, -1))) for a in STOP_PIN + STOP2_PIN] + [move(ins_hole("M2.5", 3.2, 1.5), PTR @ T(R_PTR, y, Z1)) for y in (-PTR_Y, PTR_Y)]
    return less(b, k)

def _mir(m, local=True):
    """the other side wall: the same drawing turned over, z -> ZA - z for a drawing on the wall's face, z -> ZA + ZB - z for one in place"""
    return m.mirror([0, 0, 1]).translate([0, 0, ZA if local else ZA + ZB])
def arc_slot(r0, r1, a0, a1, r): q = np.linspace(rad(a0), rad(a1), 24); return outline(poly([(r0 * cos(a), r0 * sin(a)) for a in q[::-1]] + [(r1 * cos(a), r1 * sin(a)) for a in q]).offset(-r, m3.JoinType.Miter, 4).offset(r, m3.JoinType.Round, 2, 32))
ARCS = [(26.5, 41.5), (48.5, 71.5), (78.5, 103.5), (106.5, 131.5), (138.5, 161.5), (228.5, 251.5), (258.5, 283.5), (318.5, 341.5)]            # between the laser marks at the screws; the ring stays full over both stops and under the pointer
Z_STRAP = ZB + 6.6

def bare(full):
    """where the part touches its neighbours the oxide is milled off after anodising: thin faces, cut out of the dark body. Returns (body, {name: face})"""
    e = BARE; free = (rad(-46), rad(203)); xa, xb = HP["face_x"]; ro = HP["ro"]
    knee = union(cyl(RO + 1.1, Z1 - e, Z1 + 1, n=200) - cyl(30, 0, 90), sector(RO - e, RO + 1, *free, Z0 - 1, Z1 + 1, 200), sector(SADDLE_R - 3, RO + 1, *free, Z0 - 1, Z0 + e, 200), ring(RI - 1, SADDLE_R - .05, Z0 - 1, Z0 + e, 200, c=0), ring(RI - 1, RI + e + .3, Z0 - 1, ZS + 1, 200, c=0), ring(RI - 1, STEP_R - .3, ZS - e, ZS + 1, 200, c=0))
    hip = move(union(ring(20, ro + 1, xb - e, xb + 1, 200, c=0), ring(20, ro + 1, xa - 1, xa + e, 200, c=0), sector(ro - e, ro + 1, rad(80), rad(280), xb - 8 - 1, xb + 1, 160), sector(ro - e, ro + 1, rad(80), rad(280), xa - 1, xa + 6 + 1, 160), ring(20, BRG["D"] / 2 + e, xa, xa + 11, 200, c=0) - cyl(25.2, -90, 90)), H)
    rv = [v for v in np.linspace(YH - 22, -62, 90) if v > -288]; pads = less(union([poly([(float(rim(v)) - e, v) for v in rv] + [(float(rim(v)) + 2, v) for v in rv[::-1]]).extrude(ZB - ZA + 2).translate([0, 0, ZA - 1])] + [move(cyl(TB["boss_r"] + .2, -e, 1, c=0), on(p, (1, 0, 0))) for p in TB["bosses"]] + [cyl(4.5, Z_STRAP - e, Z_STRAP + 1, *STRAP, c=0)] + [move(cyl(5.6, -e, 1, c=0), on((X0, y, z), (-1, 0, 0))) for y, z in JIG] + [move(cyl(1.3, -e, .5, c=0, n=20), on((X0 + W, y, z), (1, 0, 0))) for y, z in RACK] + [cyl(2.7, ZA - 1, ZA + e, *EARTH, c=0)]), [hip])
    return less(full, [knee, hip, pads]), dict(bare_knee_face=full ^ knee, bare_hip_face=full ^ hip, bare_pads=full ^ pads)

DOORS = [(s * 18.9, y) for s in (-1, 1) for y in (-66.0, -75.0)]; EARTH = (-18.9, -66.0); CLAMP = PORT["bus_cable"]["clip"][:2]                      # one M3 thread for the wiring builder's cable clamp
LIFT = [((HP["ro"] * cos(a), HP["ro"] * sin(a), HP["face_x"][1] - 4), (cos(a), sin(a), 0)) for a in (pi, pi / 2, -pi / 2)]        # three M5 threads in the front flange for a lifting eye
PTR = T(a=rad(300)); R_PTR = 45.0; PTR_Y = 5.2                                                          # pointer for the knee angle: agreed with the shin, whose hub carries the scale
R_STOP = 45.7; STOP_A = [rad(188.5), rad(203.0)]; STOP_PIN = [rad(180.8), rad(195.8)]; STOP2_A = [rad(6.2), rad(-8.3)]; STOP2_PIN = [rad(14.0), rad(-1.1)]; STOP = LEG["stop_thigh"]; STOP_R = (52.0, 62.0); STOP_Z = (13.4, 44.0)      # agreed with the shin: contact face in the radial plane, r 52..62, between its two plates
RACK = [(-160., 22.), (-160., 38.), (-226., 30.)]                                              # where the anodising rack held the part: three small spots without oxide, on the back wall inside
def rivets(): x, y, l, h = PLATE; return [(x + s * (l / 2 - 2.2), y + t * (h / 2 - 2.2)) for s in (-1, 1) for t in (-1, 1)]


def build(S, L):
    out = (0, 0, 1); up = (0, -1, 0); fr = (1, 0, 0)
    full = body(); MASS[0] = full.volume() * 2.81e-3; dark, face = bare(full)                                        # 7075: 2.81 g per cm3; the plate carries this number
    S.add("thigh_beam", dark, "alu_anodised_black", job="carries the robot's weight from the knee's ring to the hip; milled in one piece from 7075 plate, walls 4 mm, pocket skins 1.2 mm, hard anodised")
    for n, j in (("bare_knee_face", "the thigh's own faces at the knee, milled bare after anodising: pilot, seat and ring run true to each other"), ("bare_hip_face", "the thigh's own faces at the hip, turned bare after anodising: flange, rims and bearing seat"), ("bare_pads", "the thigh's own pads for cover, tray, earth screw and the two holes it hangs on: no oxide, so metal touches metal")):
        S.add(n, face[n], "alu_machined", job=j, note="same piece as thigh_beam, a face 0.1 mm deep")
    hd = lambda a, r=HP["bolt_r"], z=0., spin=0.: H @ T(r * cos(a), r * sin(a), z, a + spin); xa, xb = HP["face_x"]; g = np.random.default_rng(7)
    # ---- ear screws
    pe = [T(R_EAR * cos(a), R_EAR * sin(a), ZS + WASH25 + SEAT, a) for a in A["ears_screws"]]
    S.add("ear_screw", cap_screw("M2.5", 8), "steel_black_oxide", [M @ rz(hand(i, 44)) for i, M in enumerate(pe)], job="M2.5 x 8, 12.9: clamps the ring on the gear housing's ears; the dowels take the torque", cut="whole", explode=out, layer=2)
    S.add("ear_washer", washer(2.7, 4.5, WASH25), "steel_stainless", [M @ T(z=-WASH25 - SEAT) for M in pe], job="2.7 x 4.5 x 0.5: spreads the head on the aluminium", cut="whole", explode=out, layer=1)
    way = spline([(.9, 0, 2.5), (1.9, 0, 2.5), (2.2, 0, 2.42), (2.29, 0, 2.2), (2.29, 0, .3), (2.29, 0, -.3), (2.36, 0, -.47), (2.55, 0, -.505), (3.3, 0, -.505)], .06); run = np.r_[0, np.cumsum(np.linalg.norm(np.diff(way, axis=0), axis=1))]; tg = np.gradient(way, axis=0); tg /= np.linalg.norm(tg, axis=1)[:, None]
    def drape(q): i = min(len(run) - 1, max(0, int(np.searchsorted(run, q[0])))); h = q[2] + .045; return (way[i, 0] - tg[i, 2] * h, q[1], way[i, 2] + tg[i, 0] * h)
    for k in range(3): S.add("witness_paint", stroke(run[-1] - .1, 1.15, .13, 50 + k).refine(3).warp(drape), "torque_stripe", [M @ rz(pi / 2 * (1 if i % 2 else -1) + g.uniform(-.35, .35)) for i, M in enumerate(pe) if i % 3 == k], job="a stroke across head and ring: broken paint shows a screw that has moved", explode=out, layer=2)
    S.add("dowel_bush", ring(1.505, 2.0, Z0 + .05, ZS - .05, c=.12), "steel_ground", [T(R_EAR * cos(a), R_EAR * sin(a)) for a in A["ears_dowels"]], job="hardened bush 3 x 4: the gear housing's 4 pins push on steel, not on aluminium", explode=out, layer=1, note="assumed")
    # ---- thread inserts
    S.add("insert_m3_cover", coil("M3", 6.0), "steel_stainless", [on(p, fr) for p in cover_bosses()], job="wire thread insert M3 x 6: the cover comes off often, aluminium threads would not last", explode=fr, layer=1)
    S.add("insert_m3_tray", coil("M3", 4.5), "steel_stainless", [on(p, fr) for p in TB["bosses"]], job="wire thread insert M3 x 4.5 for the tray inside", explode=fr, layer=1)
    S.add("insert_m4_hip", coil("M4", 8.0), "steel_stainless", [hd(a, z=xb) for a in HB], job="wire thread insert M4 x 8 for the hip bolts", explode=fr, layer=1)
    # ---- hip: coupling ring, bolts, wire, pins, bearing
    ri = HP["ri"]; cp = rev([(20.5, xb - 3), (ri - .3, xb - 3), (ri - .02, xb - 2.7), (ri - .02, xb), (36.2, xb), (36.5, xb + .3), (36.5, xb + CPL - .3), (36.2, xb + CPL), (22.5, xb + CPL), (22.2, xb + CPL - .3), (20.5, xb + CPL - 2)], 180)
    cp = less(cp, [cyl(SCREW["M4"]["clear"] / 2, xb - 1, xb + 9, 31 * cos(a), 31 * sin(a)) for a in HB] + [cyl(2.01, xb - 1, xb + 9, 31 * cos(a), 31 * sin(a)) for a in HD] + [cyl(1.5, xb - 1, xb + 9, 31 * cos(rad(60)), 31 * sin(rad(60)))] + [cyl(1.5, xb - 4, xb + 9, 25.6 * cos(a), 25.6 * sin(a)) for a in around(6, pi / 6)])
    S.add("hip_coupling_ring", move(cp, H), "steel_turned", job="joint ring of the hip actuator, which is the next machine up the leg: only this ring of it is drawn", explode=fr, layer=2, note="assumed")
    S.add("coupling_thread_plug", set_screw(3.0, .5, 3.0, 1.5), "steel_black_oxide", [hd(a, 25.6, xb + CPL - .4, hand(i, 42)) for i, a in enumerate((pi / 2, pi * 7 / 6, pi * 11 / 6))], job="set screw M3 x 3: closes the three threads that the harness plate leaves free", cut="whole", explode=fr, layer=3)
    pairs = [(HB[2 * i], HB[2 * i + 1]) for i in range(6)]; zb = xb + CPL + WASH4 + SEAT; ang = lambda v: math.atan2(v[1], v[0]); spots = [[], [], []]; wires = []
    for i, (a, b) in enumerate(pairs):                   # each head stands as it stopped; the wire leaves the first head outside and reaches the second inside, so it pulls both tight
        A0, B0 = (31 * np.array([cos(v), sin(v)]) for v in (a, b)); d = (B0 - A0) / np.linalg.norm(B0 - A0); n_ = np.array([-d[1], d[0]]); ta, tb_ = .42 + g.uniform(-.2, .3), .42 + g.uniform(-.2, .3); da = d * cos(ta) - n_ * sin(ta); db = d * cos(tb_) - n_ * sin(tb_)
        for j, (P, t) in enumerate(((A0, ang(da)), (B0, ang(db)))): spots[(2 * i + j + i // 2) % 3].append(H @ T(*P, zb, t))
        wires.append(move(lockwire(A0, B0, da, db), H @ T(z=zb + .85)))
    for k in range(3):                                   # three heads: the cross hole is drilled where the drill found the head, not in line with the socket
        S.add("hip_bolt", less(move(cap_screw("M4", 12), rz(hand(k, 45))), move(cyl(.42, -5, 5, n=16), on((0, 0, .85), (1, 0, 0)))), "steel_stainless", spots[k], job="M4 x 12, head drilled for wire: 12 of them carry the leg", cut="whole", explode=fr, layer=4)
    S.add("hip_washer", washer(4.3, 8.0, WASH4), "steel_stainless", [hd(a, z=xb + CPL) for a in HB], job="4.3 x 8 x 0.8 under each hip bolt", cut="whole", explode=fr, layer=3)
    S.add("safety_wire", wires, "steel_stainless", job="0.6 mm wire twisted between two heads: neither bolt can turn loose without pulling the other tight", cut="whole", explode=fr, layer=5)
    S.add("hip_dowel", dowel(4.0, 10), "steel_ground", [hd(a, z=xb - 6.5) for a in HD], job="4 x 10 m6: locates the hip actuator, takes the shear", explode=fr, layer=3)
    zc = xa + 3.65; Rb, rb = BRG["D"] / 2, BRG["d"] / 2; pr = (Rb + rb) / 2; bd = 3.5; zm = zc + BRG["B"] / 2; gr = lambda s: [(pr + s * (bd / 2 + .02) * cos(t), zm + (bd / 2 + .02) * sin(t)) for t in np.linspace(-.95, .95, 9)]
    S.add("hip_bearing_outer", move(rev([(Rb - .3, zc), (Rb - .01, zc + .3), (Rb - .01, zc + BRG["B"] - .3), (Rb - .3, zc + BRG["B"]), (pr + 1.05, zc + BRG["B"])] + gr(1)[::-1] + [(pr + 1.05, zc)], 160), H), "steel_ground", job="61808, outer ring 52 mm: carries the free side of the hip", explode=(-1, 0, 0), layer=2)
    S.add("hip_bearing_inner", move(rev([(rb + .3, zc), (rb, zc + .3), (rb, zc + BRG["B"] - .3), (rb + .3, zc + BRG["B"]), (pr - 1.05, zc + BRG["B"])] + gr(-1)[::-1] + [(pr - 1.05, zc)], 160), H), "steel_ground", job="61808, inner ring 40 mm: turns with the hip shaft", explode=(-1, 0, 0), layer=2)
    nb = 26; S.add("hip_bearing_ball", ball(bd / 2 - .005, 28), "steel_bright", [H @ T(pr * cos(a), pr * sin(a), zm) for a in around(nb)], job="3.5 mm ball", cut="whole", explode=(-1, 0, 0), layer=2)
    cage = less(ring(pr - .75, pr + .75, zm - 2.3, zm + 1.6, 120, c=.15), [move(ball(bd / 2 + .06, 20), T(pr * cos(a), pr * sin(a), zm)) for a in around(nb)]); S.add("hip_bearing_cage", move(cage, H), "cage_polyamide", job="snap cage: keeps the balls apart", explode=(-1, 0, 0), layer=2)
    S.add("hip_circlip", move(circlip(Rb, 2.0, 1.45).translate([0, 0, xa + 1.58]), H @ rz(rad(180))), "steel_spring", job="DIN 472, 52 x 2: holds the bearing in the hip ring", explode=(-1, 0, 0), layer=3)
    cap = rev([(0, xa + .5), (13.2, xa + .5), (14.2, xa - .5), (24.7, xa - .5), (25.4, xa + .2), (25.4, xa + 1.45), (15.2, xa + 1.45), (14.4, xa + 2.1), (0, xa + 2.1)], 120)
    leg = rev([(17.9, xa + 1.2), (19.2, xa + 1.2), (19.2, xa + 3.75), (19.94, xa + 4.2), (19.94, xa + 10.72), (20.6, xa + 10.95), (20.6, xa + 11.5), (19.7, xa + 12.4), (18.5, xa + 12.4), (18.2, xa + 6)], 120)
    cap = less(union([cap] + [leg ^ move(box(10, 26, -3.4, 3.4, xa, xa + 14, c=0), T(a=a)) for a in around(6)] + [move(box(3, 18.2, -.6, .6, xa + 1.6, xa + 3.2, c=.2), T(a=a)) for a in around(6, pi / 6)]), [move(box(23.6, 27, -2.2, 2.2, xa - 1, xa + .5, c=.2), T(a=a)) for a in (.4, .4 + pi)])
    S.add("hip_dust_cap", move(cap, H), "plastic_black", job="snaps into the bearing's inner ring from behind: no dust and no daylight through the hip; two notches for a screwdriver", explode=(-1, 0, 0), layer=5, note="assumed")
    # ---- a stop at each end of the knee's range, and the pointer
    stop(S, "", rad(STOP["angle"]), 1, 0., (174.5, 209.0), STOP_A, STOP_PIN, 43.2, (44.6, 47.4), "the shin's cross bar arrives at 125 degrees")
    stop(S, "straight_", rad(42.0), -1, 13., (-14.3, 20.2), STOP2_A, STOP2_PIN, 38.4, (39.6, 42.0), "the shin's cross bar arrives at 3 degrees past straight")
    pointer(S)
    # ---- earth strap
    strap(S, hd, xb)
    # ---- plugs
    cap = rev([(0, 0), (4.3, 0), (4.3, .5), (3.9, 1.1), (2.2, 1.35), (0, 1.35)], 48) + rev([(0, -5.2), (1.9, -5.2), (3.12, -4.4), (2.96, -3.95), (2.96, .1), (0, .1)], 40); cap = less(cap, rev([(0, -6), (1.7, -6), (1.7, -1.2), (0, -1.0)], 28), box(-5, 5, -.4, .4, -6, -1.6))
    S.add("jig_hole_plug", cap, "plastic_black", [on((X0, y, z), (-1, 0, 0)) for y, z in JIG], job="closes a 6 mm reamed hole in which the part hung while it was milled", explode=(-1, 0, 0), layer=1)
    S.add("insert_m5_lift", coil("M5", 6.0), "steel_stainless", [H @ on(p, d) for p, d in LIFT], job="wire thread insert M5 x 6 for a lifting eye", explode=up, layer=1)
    S.add("lift_hole_plug", set_screw(5.0, .8, 5.0, 2.5), "steel_black_oxide", [H @ on(np.array(p) - .4 * np.array(d), d, .7) for p, d in LIFT], job="set screw M5 x 5: closes the lifting thread when no eye is in it", cut="whole", explode=up, layer=2)
    lock = less(ring(2.0, 3.13, -.42, -.12, 40, c=0), move(set_screw(5.0, .8, 5.0, 2.5), T(z=-.4, a=.7)), coil("M5", 6.0)); S.add("plug_thread_lock", lock, "threadlock_blue", [H @ on(p, d) for p, d in LIFT], job="ring of thread locker at the mouth: the set screw must not work loose on a walking machine", explode=up, layer=2, note="assumed")
    # ---- door for the two bus cables, and the thread for their clamp
    S.add("insert_m3_clamp", coil("M3", 4.0), "steel_stainless", [on((*CLAMP, ZA), (0, 0, -1))], job="wire thread insert M3 x 4, right through the wall: the clamp of the two bus cables screws in here from behind", explode=(0, 0, -1), layer=1); door(S)
    # ---- plate and marks
    marks(S); vents(S)


def lockwire(A0, B0, da, db):
    """two strands between two drilled heads. One goes through the hole, the other round the head; twisted from head to head, then a tail bent back"""
    w = .3; Rh = 3.5 + w + .02; v3 = lambda p, z=0.: np.array([p[0], p[1], z]); p0, p1 = A0 + da * (Rh + .5), B0 - db * (Rh + .5)
    mid = spline([v3(p0), v3((p0 + p1) / 2, .35), v3(p1)], .1); n = len(mid); q = np.minimum(1, np.minimum(np.arange(n), np.arange(n)[::-1]) / 6.)
    out = []
    for s in (0, pi):
        X = lay_along(mid, .33, 2.3, s, up=(0, 0, 1)); X = mid + (X - mid) * q[:, None] ** .5; out.append(X)
    tail = spline([v3(B0 + db * (Rh + .3)), v3(B0 + db * (Rh + 1.6), .1), v3(B0 + db * (Rh + 3.0) + np.array([-db[1], db[0]]) * .8, .5), v3(B0 + db * (Rh + 3.2) + np.array([-db[1], db[0]]) * 2.4, 1.0)], .1)
    arc = lambda C, a0, a1: np.array([v3(C + Rh * np.array([cos(t), sin(t)]), .12 * sin(3 * t)) for t in np.linspace(a0, a1, 26)]); aa, ab = math.atan2(da[1], da[0]), math.atan2(db[1], db[0])
    t1 = [v3(A0 - da * (Rh + .05)), v3(A0 - da * 3.0), v3(A0 + da * 3.0)]; s1 = np.vstack([t1, out[0], [v3(B0 - db * 3.0), v3(B0 + db * 3.0)], lay_along(tail, .32, 2.2, 0, up=(0, 0, 1))])
    s2 = np.vstack([arc(A0, aa + pi, aa + .12), out[1][2:-2], arc(B0, ab + pi - .12 - 2 * pi + 2 * pi, ab), lay_along(tail, .32, 2.2, pi, up=(0, 0, 1))])
    k = lambda P: P[np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > .05]]; return union(sweep(k(s1), circle(w, 8)), sweep(k(s2), circle(w, 8)), ball(w * 1.05, 12).translate(list(map(float, v3(A0 - da * Rh)))))


def circlip(R, t, depth):
    """internal retaining ring: tapered, two eyes with pliers holes"""
    ro = R + depth; q = np.linspace(rad(16), rad(344), 120); w = 3.1 + 1.3 * np.sin((q - q[0]) / (q[-1] - q[0]) * pi); c = poly([(ro * cos(a), ro * sin(a)) for a in q] + [((ro - b) * cos(a), (ro - b) * sin(a)) for a, b in zip(q[::-1], w[::-1])])
    for s in (-1, 1): p = ((R - 3.0) * cos(rad(16.5)), s * (R - 3.0) * sin(rad(16.5))); c = c + CrossSection.circle(3.3, 40).translate(p) + CrossSection.circle(2.4, 30).translate(((R - .6) * cos(rad(19)), s * (R - .6) * sin(rad(19))))
    c = c ^ CrossSection.circle(ro, 160)
    for s in (-1, 1): c = c - CrossSection.circle(1.25, 28).translate(((R - 3.0) * cos(rad(16.5)), s * (R - 3.0) * sin(rad(16.5))))
    return slab(c, 0, t, 0)


def stop(S, pre, a, side, vc, ft_, scr, pin, u0, gu, where):
    """bracket and bumper under the ring's rear face, between the shin's two plates. Frame: u along the direction a, v to the side the shin comes from (side +1: toward larger angles is behind the bumper), z as the machine; contact face at v = vc"""
    U = M4((cos(a), sin(a), 0), (-sin(a), cos(a), 0), (0, 0, 1), (0, 0, 0)); g = lambda m: move(m if side > 0 else m.mirror([0, 1, 0]), U); pt = lambda u, v, z: (U @ (u, side * v, z, 1))[:3]; vd = side * U[:3, 1]
    r0, r1 = STOP_R; z0 = STOP_Z[0]; ft = 4.4; v0, v1 = vc + BUMP_H, vc + BUMP_H + 5.0; dn = (0, 0, -1); far = (cos(a), sin(a), 0)
    arm = slab(CrossSection([rounded([(u0, Z0), (u0, Z0 - 9.0), (51.0, z0), (r1, z0), (r1, 36.0), (55.0, Z0)], 1.4)]), v0, v1, .35)                       # drawn in (u, z), extruded along v
    arm = move(arm, M4((1, 0, 0), (0, 0, 1), (0, -1, 0), (0, v0 + v1, 0))); gus = [Manifold.hull_points(np.array([(u + s, v, z) for s in (-1.1, 1.1) for v, z in ((v1 - .4, z_), (v1 - .4, Z0 - 1), (v1 + w_, Z0 - 1), (v1 + w_, Z0 - ft + .2))])) for u, z_, w_ in ((gu[0], 27.5, 3.0), (gu[1], 22.0, 2.2))]
    # a pocket in the back of the arm, as deep as the cutter may go
    uc = (r0 + r1) / 2; zb = (z0 + Z0) / 2 - .6; zs = (zb - 6.0, zb + 6.0)
    b = union(sector(42.6, 48.9, rad(ft_[0]), rad(ft_[1]), Z0 - ft, Z0, 40), g(union([arm] + gus))) - cyl(42.5, 0, 60, n=200)
    b = less(b, [g(move(cyl(1.6, -9, 30), on((uc, vc, z), (0, 1, 0)))) for z in zs] + [g(move(union(cyl(3.3, -1, .5)), on((uc, v1 - .5, z), (0, 1, 0)))) for z in zs] + [cyl(1.6, 20, 50, R_STOP * cos(q), R_STOP * sin(q)) for q in scr] + [cyl(3.3, 10, Z0 - ft + .4, R_STOP * cos(q), R_STOP * sin(q)) for q in scr] + [cyl(1.5, Z0 - 4.0, 50, R_STOP * cos(q), R_STOP * sin(q)) for q in pin])
    pk = lambda q, z, w=0.: on((R_STOP * cos(q), R_STOP * sin(q), z), dn, w); sd = 60 if pre else 61
    S.add(pre + "stop_bracket", b, "alu_anodised_black", job=f"arm under the ring, between the two plates of the shin: holds the bumper where {where}", explode=(far[0], far[1], -.4), layer=2)
    S.add(pre + "stop_pin", dowel(3.0, 7.8), "steel_ground", [pk(q, Z0 + 4.0) for q in pin], job="3 x 7.8: takes the blow of the stop, so the two screws only clamp", explode=dn, layer=1)
    S.add(pre + "insert_m3_stop", coil("M3", 6.0), "steel_stainless", [pk(q, Z0) for q in scr], job="wire thread insert M3 x 6 in the ring", explode=dn, layer=1)
    S.add(pre + "stop_washer", washer(3.2, 6.0, WASH3), "steel_stainless", [pk(q, Z0 - ft + .4) for q in scr], job="3.2 x 6 x 0.5", cut="whole", explode=dn, layer=3)
    S.add(pre + "stop_screw", cap_screw("M3", 10), "steel_black_oxide", [pk(q, Z0 - ft + .4 - WASH3 - SEAT, hand(i, sd)) for i, q in enumerate(scr)], job="M3 x 10: bracket on the ring", cut="whole", explode=dn, layer=4)
    # bumper: rubber moulded round a threaded steel plate. Local: x along z of the machine, y along the radius, up out of the contact face
    M = M4((0, 0, -1), (1, 0, 0), (0, -1, 0), (uc, v0, zb)); lx, ly = Z0 - z0 - 3.0, r1 - r0; out = tuple(-vd)
    pl = less(slab(rect(lx - 3, ly - 2.4, .8), 0, 1.6, .15), [cyl(1.5, -1, 3, x) for x in (-6, 6)]); rb = less(slab(rect(lx, ly, 1.8), 0, BUMP_H, .8, 4), slab(rect(lx - 3, ly - 2.4, .8), -1, 1.6), [cyl(1.62, 0, 3.4, x) for x in (-6, 6)], [box(x - .4, x + .4, -9, 9, BUMP_H - .5, BUMP_H + 1) for x in np.arange(-10, 11, 2.5)], [box(-20, 20, s * ly / 2 - .55, s * ly / 2 + .55, 2.6, 3.7) for s in (-1, 1)])
    S.add(pre + "stop_plate", g(move(pl, M)), "steel_turned", job="threaded plate moulded into the bumper", explode=out, layer=1)
    S.add(pre + "stop_bumper", g(move(rb, M)), "rubber_black", job="rubber, 70 Shore A: the last degrees of the knee's travel end here and not on metal", explode=out, layer=1, note="assumed")
    dv = lambda z, v, w=0.: on(pt(uc, v, z), vd, w)
    S.add(pre + "bumper_washer", washer(3.2, 6.0, WASH3), "steel_stainless", [dv(z, v1 - .5) for z in zs], job="3.2 x 6 x 0.5", cut="whole", explode=tuple(vd), layer=3)
    S.add(pre + "bumper_screw", cap_screw("M3", 8), "steel_black_oxide", [dv(z, v1 - .5 + WASH3 + SEAT, hand(i, sd + 2)) for i, z in enumerate(zs)], job="M3 x 8 from behind: a worn bumper is changed with two screws", cut="whole", explode=tuple(vd), layer=4)


def pointer(S):
    """bent sheet on the ring that points at the scale on the rim of the shin's hub"""
    rh, zh = LEG["hub"]["ro"], LEG["hub"]["z1"] - 2.6; t = 1.0; up = (0, 0, 1)
    P = spline([(43.4, 0, Z1 + t / 2), (42.4, 0, Z1 + t / 2 + .1), (41.2, 0, Z1 + 1.6), (39.6, 0, Z1 + 5.0), (rh + 4.0, 0, zh - 3.2), (rh + 2.6, 0, zh - 1.2), (rh + 1.1, 0, zh - .25)], .35); d = np.gradient(P, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; n = np.stack([-d[:, 2], 0 * d[:, 0], d[:, 0]], 1) * t / 2; s = np.linspace(0, 1, len(P)); w = 8.0 * (1 - s) ** .8 + .35 + 7.0 * np.clip(1 - s * 7, 0, 1) ** 2
    e = np.array([0, 1., 0]); blade = loft([np.array([p - e * v / 1 + m, p - e * v - m, p + e * v - m, p + e * v + m]) for p, m, v in zip(P, n, w / 2)])
    foot = slab(rect(5.4, 2 * PTR_Y + 5.4, 2.2), Z1, Z1 + t, .12).translate([R_PTR, 0, 0]); b = less(union(foot, blade), [cyl(1.45, 40, 70, R_PTR, y) for y in (-PTR_Y, PTR_Y)])
    S.add("angle_pointer", move(b, PTR), "steel_black_oxide", job="points at the knee angle on the rim of the shin's hub", explode=up, layer=3, note="assumed")
    S.add("pointer_screw", button_screw("M2.5", 4), "steel_stainless", [PTR @ T(R_PTR, y, Z1 + t + SEAT, hand(i, 64)) for i, y in enumerate((-PTR_Y, PTR_Y))], job="M2.5 x 4: holds the pointer; its holes are 0.3 mm wide of the screw, so zero can be set", cut="whole", explode=up, layer=4)
    S.add("insert_m2.5_pointer", coil("M2.5", 3.2), "steel_stainless", [PTR @ T(R_PTR, y, Z1) for y in (-PTR_Y, PTR_Y)], job="wire thread insert M2.5 x 3.2 in the ring", explode=up, layer=1)


def strap(S, hd, xb):
    a = rad(60); pB = (hd(a, z=xb + CPL) @ (0, 0, 0, 1))[:3]; pA = np.array([*STRAP, Z_STRAP]); fr = (1, 0, 0); up = (0, 0, 1)
    star = poly([((3.0 if i % 2 else 2.45) * cos(q), (3.0 if i % 2 else 2.45) * sin(q)) for i, q in enumerate(around(24))]) - CrossSection.circle(1.6, 32)
    teeth = slab(star, 0, .35); S.add("star_washer", union(teeth, [move(box(2.35, 2.95, -.18, .18, -.0, .5), T(a=q)) for q in around(12, pi / 24)]), "steel_spring", [T(*pA), on(pB, fr)], job="toothed washer: bites through the oxide film so that the strap really touches metal", cut="whole", explode=fr, layer=5)
    t = .7; lug = slab(CrossSection.circle(3.2, 40) + rect(8, 3.6).translate([5, 0]), 0, t, .1) - cyl(1.6, -1, 3); bar = move(slab(rect(4.9, 2.5, 1.0) - rect(4.0, 1.62, .75), 0, 5.4), on((7.6, 0, 1.25), (1, 0, 0)) @ rz(0)); lug = union(lug, bar)
    dirA = np.array([.62, -.785, 0]); dirA /= np.linalg.norm(dirA); dirB = np.array([0, .83, .558]); dirB /= np.linalg.norm(dirB); MA = M4(dirA, np.cross((0, 0, 1), dirA), (0, 0, 1), pA + (0, 0, .5)); MB = M4(dirB, np.cross((1, 0, 0), dirB), (1, 0, 0), pB + (.5, 0, 0))
    S.add("strap_lug", lug, "copper_tinned", [MA, MB], job="ring terminal for M3, crimped on the strap", cut="whole", explode=fr, layer=6)
    S.add("strap_screw", button_screw("M3", 8), "steel_stainless", [MA @ T(z=t + SEAT, a=.4)], job="M3 x 8 through lug and star washer into the thigh", cut="whole", explode=fr, layer=7); S.add("strap_screw_hip", button_screw("M3", 5), "steel_stainless", [MB @ T(z=t + SEAT, a=1.1)], job="M3 x 5 into the coupling ring", cut="whole", explode=fr, layer=7); S.add("insert_m3_strap", coil("M3", 6.0), "steel_stainless", [T(*pA)], job="wire thread insert M3 x 6", explode=up, layer=1)
    q0 = (MA @ (9.0, 0, 1.25, 1))[:3]; q1 = (MB @ (9.0, 0, 1.25, 1))[:3]; P = spline([q0, q0 + dirA * 4.4, q0 + dirA * 8.5 + (1.5, .6, .9), (q0 + q1) / 2 + (3.0, 2.2, 2.6), q1 + dirB * 6 + (.6, 0, .2), q1 + dirB * 3.5, q1], .5); fl = [(1.65 * cos(t), .52 * sin(t)) for t in around(14)]
    # the braid: flat core and 10 strands laid over it both ways
    PP, tt, U, V = frames(P, up=np.cross((0, 0, 1), dirA)); n = len(P); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; e = np.linspace(0, 1, n)[:, None]
    # turn the flat side from the wall's normal to the ring's normal
    Uw = np.cross((0, 0, 1), dirA) * (1 - e) + np.cross((1, 0, 0), dirB) * e; Uw -= tt * (Uw * tt).sum(1)[:, None]; Uw /= np.linalg.norm(Uw, axis=1)[:, None]; Vw = np.cross(tt, Uw)
    core = loft([p + np.array(fl)[:, :1] * u + np.array(fl)[:, 1:] * v for p, u, v in zip(P, Uw, Vw)]); st = []
    for sgn in (1, -1):
        for k in range(8):
            f = 2 * pi * k / 8 + sgn * 2 * pi * s / 11.0; r = .13; X = P + (1.72 * np.cos(f))[:, None] * Uw + (.60 * np.sin(f))[:, None] * Vw; st.append(sweep(X, circle(r, 5)))
    S.add("earth_strap", union([core] + st), "copper_tinned", job="flat braid from thigh to hip: keeps both at one potential, bearings make poor contacts", cut="whole", explode=fr, layer=6, note="assumed")


def door(S):
    """two small plates that close the opening round the cables, with a rubber edge on the line agreed with the wiring"""
    dn = (0, 0, -1); y0, y1 = DY - 2.0, DOOR["y"][0] + .5; t = 1.2; E_ = np.array([(16.8, -61.5), (13.0, -69.0), (12.4, -80.0)])
    e = spline([(16.8, -61.5, 0), (15.2, -64.4, 0), (13.35, -68.2, 0), (12.8, -71.5, 0), (12.4, -80.0, 0)], .8)[:, :2]; e[:, 0] = np.maximum(e[:, 0], np.interp(-e[:, 1], -E_[:, 1], E_[:, 0]))
    d = np.gradient(e, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; nn = np.stack([-d[:, 1], d[:, 0]], 1); nn *= np.sign(nn[:, :1]); lip = e + nn * .95
    P = outline(poly([tuple(q) for q in lip] + [(21.2, y0), (21.2, y1)]).offset(-.9, m3.JoinType.Miter, 4).offset(.9, m3.JoinType.Round, 2, 32)); pl = less(slab(CrossSection([P]), ZA - t, ZA - .02, .2), [cyl(1.4, 0, 9, x, y) for x, y in DOORS if x > 0])
    U = [(.0, -.75), (.25, -1.05), (1.5, -1.05), (1.5, -.62), (.93, -.62), (.93, .56), (.93, .56), (.25, .56), (.0, .3)]; m = (e[:, 1] < y1 - 1.6) & (e[:, 1] > y0 + 1.2)
    ed = less(loft([np.array([(*(p + n * a_), ZA - t / 2 + h_) for a_, h_ in U]) for p, n in zip(e[m], nn[m])]), pl)
    for s in (1, -1):
        g = (lambda q: q) if s > 0 else (lambda q: q.mirror([1, 0, 0]))
        if s < 0: spot = ring(1.4, 2.5, ZA - t - .5, ZA - t + BARE, 40, c=0).translate([*EARTH, 0]); S.add("bare_door_spot", g(pl) ^ spot, "alu_machined", job="bare spot under the lug of the earth wire: metal touches metal", explode=dn, layer=1, note="same piece as door_half")
        S.add("door_half", g(pl) if s > 0 else g(pl) - spot, "alu_anodised_black", job="half of the cable door: keeps stones out of the beam, comes off so that a plug can pass", explode=dn, layer=1)
        S.add("door_edge", g(ed), "rubber_black", job="rubber edge pushed on the plate where the cables pass", explode=dn, layer=1)
    S.add("door_washer", washer(2.7, 4.5, .4), "steel_stainless", [on((x, y, ZA - t), dn) for x, y in DOORS if (x, y) != EARTH], job="2.7 x 4.5 x 0.4; the fourth screw holds the lug of the housing's earth wire instead", cut="whole", explode=dn, layer=2)
    S.add("door_screw", button_screw("M2.5", 5), "steel_black_oxide", [on((x, y, ZA - t - .4 - SEAT), dn, hand(i, 41)) for i, (x, y) in enumerate(DOORS)], job="M2.5 x 5: holds a door half", cut="whole", explode=dn, layer=3)
    S.add("insert_m2.5_door", coil("M2.5", 3.2), "steel_stainless", [on((x, y, ZA), dn) for x, y in DOORS], job="wire thread insert M2.5 x 3.2 in the side wall", explode=dn, layer=1)


def marks(S):
    x, y, l, h = PLATE; up = (0, 0, 1); F = T(x, y, ZB, 0); Fz = F @ rz(pi)
    b = less(slab(rect(l, h, 1.2), 0, .5, .08), [cyl(1.05, -1, 2, p - x, q - y) for p, q in rivets()]); S.add("data_plate", b, "label_plate", [F], job="says what this part is: the only name it carries", explode=up, layer=1)
    rv = union(rev([(0, -2.6), (.95, -2.6), (1.0, -2.4), (1.0, .5), (0, .5)], 28), rev([(0, .5), (1.75, .5), (1.6, .85), (1.1, 1.15), (0, 1.25)], 32)); S.add("plate_rivet", rv, "alu_turned", [T(p, q, ZB) for p, q in rivets()], job="2 mm drive rivet, blind hole", cut="whole", explode=up, layer=2)
    rows = [("KNEE-140 THIGH", 2.15, 4.7), ("DWG 29   REV A", 1.7, 1.3), (f"EN AW-7075-T6   MASS {round(MASS[0])} g", 1.3, -1.7), ("SERIAL 0007", 2.2, -4.9)]
    S.add("plate_text", union([move(text(s, hh, .03), T(0, v, .5)) for s, hh, v in rows]), "engraving", [Fz], job="type, drawing, material and serial, cut into the plate's oxide", explode=up, layer=1, note="assumed: drawing 29 is the next free number, no such sheet exists yet")
    seq = [0, 4, 2, 6, 1, 5, 3, 7]; S.add("mark_order", union([move(text(str(seq[i] + 1), 2.6, .02), T(44.9 * cos(a), 44.9 * sin(a), Z1, a - pi / 2)) for i, a in enumerate(A["ears_screws"])]), "engraving", job="laser mark: the order in which the 8 ear screws are tightened, crosswise", explode=up, layer=0)
    S.add("mark_front", union(move(text("FRONT", 2.6, .02), T(44.9, 0, Z1, -pi / 2)), move(poly([(0, 0), (-1.6, 1.1), (-1.6, -1.1)]).extrude(.02), T(47.6, 0, Z1))), "engraving", job="laser mark: this side faces forward", explode=up)
    er = [slab(rect(.45, 2.6), 0, .02, 0).translate([0, 1.5, 0])] + [slab(rect(w_, .45), 0, .02, 0).translate([0, .1 - .85 * i, 0]) for i, w_ in enumerate((3.6, 2.3, 1.0))]
    S.add("mark_earth", move(union(er), T(STRAP[0] - 10.5, STRAP[1] - 1.5, ZB - W + SKIN - .065, pi)), "engraving", job="laser mark: the earth sign beside the strap's screw", explode=up)
    c, D_ = .32, matrix("THIGH 0007"); n = len(D_); S.add("mark_code", move(union([box((j - n / 2) * c, (j + r - n / 2) * c, (n / 2 - i - 1) * c, (n / 2 - i) * c, 0, .02, c=0) for i, row in enumerate(D_) for j, r in runs(row)]), M4((0, 0, 1), (0, 1, 0), (-1, 0, 0), (X0, -84.0, ZC))), "engraving", job="laser mark: data matrix that says THIGH 0007, read by the tester before the part is fitted", explode=(-1, 0, 0), note="made by the rules of ECC 200, not yet read back with a reader")


def runs(row):
    """dark cells that follow each other as one box: (start, length)"""
    out = []; j = 0
    while j < len(row):
        if row[j]: r = 1; 
        else: j += 1; continue
        while j + r < len(row) and row[j + r]: r += 1
        out.append((j, r)); j += r
    return out
def matrix(txt):
    """Data Matrix ECC 200, 14 x 14: 8 data words, 10 check words"""
    w = []; i = 0
    while i < len(txt):
        if txt[i:i + 2].isdigit() and len(txt[i:i + 2]) == 2: w.append(130 + int(txt[i:i + 2])); i += 2
        else: w.append(ord(txt[i]) + 1); i += 1
    assert len(w) <= 8
    while len(w) < 8: w.append(129 if len(w) == len(txt) else (129 + (149 * (len(w) + 1)) % 253 + 1 - 1) % 254 + 1)
    ex, lg = [1], [0] * 256
    for i in range(254): v = ex[-1] * 2; ex.append(v ^ 301 if v > 255 else v)
    for i, v in enumerate(ex): lg[v] = i
    mul = lambda a, b: 0 if not a or not b else ex[(lg[a] + lg[b]) % 255]
    g = [1]
    for i in range(1, 11):                                   # product of (x - 2^i)
        q = g + [0]
        for j in range(len(g)): q[j + 1] ^= mul(g[j], ex[i])
        g = q
    r = [0] * 10
    for v in w:
        f = v ^ r[0]; r = r[1:] + [0]
        for j in range(10): r[j] ^= mul(g[j + 1], f)
    w += r; n = 12; M = [[None] * n for _ in range(n)]
    def put(y, x, c, b):
        if y < 0: y += n; x += 4 - (n + 4) % 8
        if x < 0: x += n; y += 4 - (n + 4) % 8
        M[y][x] = (w[c] >> (7 - b)) & 1
    def utah(y, x, c):
        for b, (dy, dx) in enumerate(((-2, -2), (-2, -1), (-1, -2), (-1, -1), (-1, 0), (0, -2), (0, -1), (0, 0))): put(y + dy, x + dx, c, b)
    c = 0; y, x = 4, 0
    def corner(P, c):
        for b, (yy, xx) in enumerate(P): M[yy % n][xx % n] = (w[c] >> (7 - b)) & 1
    while y < n or x < n:
        if y == n and x == 0: corner([(-1, 0), (-1, 1), (-1, 2), (0, -2), (0, -1), (1, -1), (2, -1), (3, -1)], c); c += 1
        if y == n - 2 and x == 0 and n % 4: corner([(-3, 0), (-2, 0), (-1, 0), (0, -4), (0, -3), (0, -2), (0, -1), (1, -1)], c); c += 1
        if y == n - 2 and x == 0 and n % 8 == 4: corner([(-3, 0), (-2, 0), (-1, 0), (0, -2), (0, -1), (1, -1), (2, -1), (3, -1)], c); c += 1
        while True:
            if y < n and x >= 0 and M[y][x] is None: utah(y, x, c); c += 1
            y -= 2; x += 2
            if not (y >= 0 and x < n): break
        y += 1; x += 3
        while True:
            if y >= 0 and x < n and M[y][x] is None: utah(y, x, c); c += 1
            y += 2; x -= 2
            if not (y < n and x >= 0): break
        y += 3; x += 1
    if M[-1][-1] is None: M[-1][-1] = M[-2][-2] = 1; M[-1][-2] = M[-2][-1] = 0
    D = [[0] * 14 for _ in range(14)]
    for i in range(14): D[i][0] = 1; D[13][i] = 1; D[0][i] = 1 - i % 2; D[i][13] = i % 2
    for i in range(12):
        for j in range(12): D[i + 1][j + 1] = M[i][j]
    assert c == 18; return D


def vents(S):
    """woven wire in the three windows of the truss: warm air from the boards goes out, stones stay out"""
    z0 = ZB - W + SKIN; p, d = 1.8, .45; A_ = d / 2 + .012; up = (0, 0, 1)
    M_, F_, G_ = [], [], []
    for P in WIN:
        o = CrossSection([P]); fo = o.offset(-.15, m3.JoinType.Round, 2, 40); fi = o.offset(-3.0, m3.JoinType.Round, 2, 40); hold = o.offset(-1.1, m3.JoinType.Round, 2, 40); Q = outline(hold); lo, hi = Q.min(0), Q.max(0); W_ = []
        for ax in (0, 1):
            for k in range(math.ceil(lo[ax] / p), math.floor(hi[ax] / p) + 1):
                v = k * p + 1e-4; a, b = Q, np.roll(Q, -1, 0); m = (a[:, ax] - v) * (b[:, ax] - v) < 0; t = (v - a[m, ax]) / (b[m, ax] - a[m, ax]); u = np.sort(a[m, 1 - ax] + t * (b[m, 1 - ax] - a[m, 1 - ax]))
                if len(u) < 2 or u[-1] - u[0] < 2: continue
                q = np.arange(u[0], u[-1], p / 4); z = z0 + .75 + (1 if ax else -1) * A_ * np.cos(pi * q / p + pi * k); X = np.stack([np.full(len(q), v), q, z] if ax == 0 else [q, np.full(len(q), v), z], 1); W_.append(sweep(X, circle(d / 2, 5)))
        mesh = union(W_); M_.append(mesh); F_.append(less(union(slab(fo, z0 + .5, z0 + 1.5, .2), slab(o.offset(-.97, m3.JoinType.Round, 2, 40), z0 + .06, z0 + .7, 0)) - slab(fi, z0 - 1, z0 + 3, 0), [mesh]))                # stepped below, clear of the cutter's radius at the foot of the wall
        G_.append(slab(o.offset(-.97, m3.JoinType.Round, 2, 40), z0, z0 + .06, 0) - slab(o.offset(-2.8, m3.JoinType.Round, 2, 40), z0 - 1, z0 + 1, 0))
    if not WIN: print("thigh: left out the window vents, no room"); return
    S.add("vent_mesh", M_, "steel_stainless", job="woven wire 0.45 mm, 1.8 mm apart: warm air from the boards goes out here, stones stay out", cut="whole", explode=up, layer=2, note="assumed")
    S.add("vent_frame", F_, "plastic_black", job="frame moulded round the edge of the wire mesh", explode=up, layer=2, note="assumed")
    S.add("vent_glue", G_, "glue", job="holds the vent's frame on the step of the window", explode=up, layer=1, note="assumed")
