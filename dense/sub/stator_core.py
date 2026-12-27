"""The stator core without its copper: loose teeth of thin sheets (24 of 77 in the knee), their end caps, slot paper, wedges, and all that holds the ring in the housing.
Drawn in the frame of one tooth: x along the tooth, z along the axis. Tooth i + 1 stands on A["slots"][i]."""
from kit import *
from math import hypot

SHEET = L.m["lam_t_mm"] - .010   # steel of a sheet without its coat of bonding varnish: 0.19 of 0.20
EDGE = 0.014           # roll-over of the punch on one side of each sheet
SHY = 0.018            # the varnish ends this far inside the edge, it shrinks as it bakes
SCAT = 0.008           # how far a sheet may sit off the others in its stack; whole teeth sit off by half of it
VW, VD = 0.24, 0.22    # small V on the outside of every yoke joint: half its width, its depth. The weld sits in it, below the seat
AIR = 0.012            # paper to iron, a hair of varnish
HEM = min(0.76, L.rso - .68 - L.ryi)    # paper folded over the front end of the yoke, how far out: stops short of the bead of glue at the rim
FLOOR = 0.21           # floor of the rear cap over the yoke: the links of the winding fill the ring behind it from 0.24 on
CUFF_H = 0.30          # paper stands this far past the shoe before it folds back
CAP_T = 0.40           # end cap under the coil: CAD.stator_insulation's height
CAP_R = 0.56           # round edge the wire bends over; the coil bends on 0.60 about the same centre
GROOVE = 0.055         # depth of the grooves that lead the first layer of wire
LIP_R = L.rsi + .235   # inside of the cap's lip: 0.63 clear of the turning magnets
LIP_X = L.cx1 - 0.075  # its outside, a hair before the coil
CAP_H = 1.18           # lip and posts past the iron
CORD, CORD_Z = 0.16, 0.105 # glass cord in the rim of the rear caps, its height over the iron
KNOT_TOOTH = round(L.Q * 300 / 360) % L.Q     # at 300 degrees, clear of the phase leads
WIRE = L.m["strand_mm"] * 1.08  # one wire with its enamel
STARTS = [L.cy0 + .48 * WIRE - k * 1.123 * WIRE for k in range(L.m["strands"])]        # where the start wires of the coil cross the rim of the cap, off the middle of the tooth
FLOOR_R = min(L.r_sp_i + 1.17, L.rso - .1)     # rim of the rear cap's floor
HIGH = 0.006           # the high spots of the yoke's back that bear on the housing; the rest stands this far off
KEY_D, KEY_L = 1.0, min(10.0, int(L.H - 2.5))   # dowel ISO 8734 1 x 10, half in the yoke, half in the housing
KEY_TOOTH = 0          # tooth 1, the front of the robot: the housing has no pocket and no groove outside there

th = pi / L.Q; m = L.m; ro, rb, ry = L.rso, L.rsi, L.ryi; tw = m["tooth_w_mm"] / 2; so = m["slot_open_mm"] / 2; r1 = rb + m["tip_h_mm"]; r2 = r1 + m["tip_taper_mm"]; H = L.H
SPAN = H / 15.55       # tacks and glue were laid out on the knee's 15.55 mm stack
b0, b1 = th - math.asin(so / rb), th - math.asin(so / r1); side = m["yoke_joint_mm"] / 2; N_SHEET = int(H / m["lam_t_mm"]); PITCH = (H - SHEET) / (N_SHEET - 1)
P = lambda r, a: (r * cos(a), r * sin(a)); arc = lambda r, a, b, n: [P(r, t) for t in np.linspace(a, b, n)]
up = lambda i, z=0.: T(z=z, a=A["slots"][i]); mid = lambda i, z=0.: T(z=z, a=A["slots"][i] + th); FLIP = rx(pi)
LIP_W = rb * sin(b0) + .31      # half the length of the cap's lip: the shoe and a clip each side
SHOE = hypot(r2 - r1 * cos(b1), tw - r1 * sin(b1))         # underside of the shoe

# ------------------------------------------------------------ helpers
def inset(p, d):
    """the same loop, every side moved in by d"""
    p = np.asarray(p, float); e = np.roll(p, -1, 0) - p; e /= np.linalg.norm(e, axis=1)[:, None]; n = np.stack([-e[:, 1], e[:, 0]], 1); q = np.roll(n, 1, 0); return p + d * (n + q) / np.maximum(.35, 1 + (n * q).sum(1))[:, None]
def bev(p, layers):
    """closed solid over one outline: layers [(z, inset)] from below up. Any outline, few triangles."""
    p = np.asarray(p, float); p = p if .5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]) > 0 else p[::-1]; n = len(p); R = [inset(p, d) if d else p for _, d in layers]
    V = np.vstack([np.c_[q, np.full(n, z)] for q, (z, _) in zip(R, layers)]); i = np.arange(n); j = (i + 1) % n; F = [np.asarray(m3.triangulate([R[0]]))[:, ::-1], np.asarray(m3.triangulate([R[-1]])) + n * (len(R) - 1)]
    for k in range(len(R) - 1): a, b = k * n, (k + 1) * n; F += [np.stack([a + i, a + j, b + j], 1), np.stack([a + i, b + j, b + i], 1)]
    return solid(V, np.vstack(F))
def lens(z0, z1, c, k=1): """a broken edge of size c below and above""" ; return [(z0, c)] + [(z0 + c, 0), (z1 - c, 0)] + [(z1, c)]
def sect(ri, ro_, a0, a1, n=6): return arc(ro_, a0, a1, n) + arc(ri, a1, a0, n)

# ------------------------------------------------------------ one sheet
def tooth(key=False, v=True, d=0.):
    rf, c = 0.2, 0.1; ro = L.rso - HIGH; px = sqrt(ry * ry - tw * tw); k = c / ry; t1 = th - side / ry
    h = ([P(ro, th - (side + VW) / ro), P(ro - VD, th - side / (ro - VD))] if v else [P(ro, th - side / ro)]) + [P(ry + c, th - side / (ry + c)), P(ry + .29 * c, t1 - .29 * k)] + arc(ry, t1 - k, math.asin((tw + rf) / ry), 5) + [(px - .29 * rf, tw + .29 * rf), (px - rf, tw), (r2, tw), P(r1, b1), P(rb, b0)]
    t = th - (side + VW) / ro if v else th - side / ro; out = arc(ro, -t, t, 9)[1:-1]
    if key: q = KEY_D / 2 + .01; a = q / ro; out = arc(ro, -t, -a, 4)[1:] + [(ro + q * sin(b), q * -cos(b)) for b in np.linspace(0, -pi, 7)[1:-1]] + arc(ro, a, t, 4)[:-1]
    return np.array([(x, -y) for x, y in h[::-1]] + out + h + arc(rb, b0, -b0, 7)[1:-1])
def sheets(S):
    rg = np.random.default_rng(140); lay = [(0, 0), (SHEET - EDGE * 1.4, 0), (SHEET, EDGE)]; pl = []; kp = []; fl = []; fk = []; tot = CAD.stator_core(L).volume * MATERIALS["lamination"][0] / 1000 / N_SHEET
    for i in range(L.Q):
        d0 = rg.uniform(0, SCAT / 2)
        for k in range(N_SHEET - 1): (fk if i == KEY_TOOTH else fl).append(up(i, L.z_st0 + k * PITCH + SHEET))
        for k in range(1, N_SHEET - 1):
            M = up(i, L.z_st0 + k * PITCH) @ T(-min(SCAT, d0 + abs(rg.normal(0, SCAT / 3))), np.clip(rg.normal(0, SCAT / 2), -SCAT, SCAT)); (kp if i == KEY_TOOTH else pl).append(M)
    j = f"{m['lam_t_mm']} mm sheet {m['lam']}, bonding varnish on both faces. Carries the flux; thin, so that eddy currents stay small"
    S.add("sheet", bev(tooth(), lay), "lamination", pl, job=j, layer=0, mass=tot, note=f"{SHEET:.2f} steel plus coat: the coat is drawn {1000 * (PITCH - SHEET):.0f} um so the joint shows")
    S.add("sheet_keyed", bev(tooth(True), lay), "lamination", kp, job="the same sheet with a half-round notch in its back for the pin that sets the angle of the ring", layer=0, mass=tot * .998)
    fz = [(0.0005, 0), (PITCH - SHEET - .0005, 0)]; S.add("bond_film", [bev(inset(tooth(), SHY), fz)], "resin", fl, job="bonding varnish, baked: glues sheet to sheet and keeps them apart electrically", layer=0, mass=0., note="weight is in the sheets")
    S.add("bond_film_keyed", bev(inset(tooth(True), SHY), fz), "resin", fk, job="the same varnish round the notch of the locating pin", layer=0, mass=0.)
    hn = min(.8, ro - ry - .63); rm = (ry + HEM + ro - .3) / 2; sc = [(rm + rg.uniform(-.06, .06), rg.uniform(-.12, .12)) for _ in range(L.Q)]             # one line scribed over each joint while the ring sat on its mandrel
    def scribe(k, sg): r, q = sc[k % L.Q]; return box(-.045, .015, -.75, .75, SHEET - .025, 1).rotate([0, 0, deg(q)]).translate([r, 0, 0]).rotate([0, 0, sg * deg(th)])
    for i in range(L.Q):
        base = bev(tooth(i == KEY_TOOTH), lay); mark = move(text(str(i + 1), hn, .2), T(ry + .27 + hn / 2, tw * .9 if i == KEY_TOOTH else 0, SHEET - .05, -pi / 2))
        S.add("end_sheet_front", less(base, mark, scribe(i, 1), scribe(i - 1, -1)), "lamination", [up(i, L.z_st1 - SHEET)], job=f"last sheet of tooth {i + 1} at the front: its number burnt in by laser, and a line scribed on to each neighbour that shows whether a tooth has moved", mass=tot)
        S.add("end_sheet_rear", base - mark, "lamination", [up(i, L.z_st0 + SHEET) @ FLIP], job=f"last sheet of tooth {i + 1} at the rear, number burnt in", mass=tot)

# ------------------------------------------------------------ paper
def liner(ch=CUFF_H, HEM=HEM):
    """half a slot, folded by hand so no two cuffs are alike: under the shoe, along the flank, under the yoke. A cuff over the shoe and a hem over the yoke at both ends."""
    iron = poly(tooth(v=False)); t = m["slot_liner_mm"]; cs = iron.offset(AIR + t + .03, m3.JoinType.Round, quality=32).offset(-.03, m3.JoinType.Round, quality=32) - iron.offset(AIR, m3.JoinType.Round, quality=32)
    g = 0.03; keep = poly([(20, 0), P(60, 0), P(60, th - .02 / ry), P(20, th - .02 / ry)]) ^ CrossSection.circle(ry - AIR, 480); mouth = poly([(20, -so - g), (L.cx1 + .075, -so - g), (L.cx1 + .075, so + g), (20, so + g)]).rotate(deg(th)); cs = (cs ^ keep) - mouth - CrossSection.circle(r1, 480)
    body = cs.extrude(H - .02).translate([0, 0, .01])
    p0, p1 = np.array([r2, tw]), np.array(P(r1, b1)); u = (p1 - p0) / np.linalg.norm(p1 - p0); n = np.array([-u[1], u[0]]); n = n if n[0] > 0 else -n                       # along the shoe, and into the slot
    ri_, ro_ = .022, AIR + t; hook = [(ri_ if q == 0 else ro_, 0) for q in (1,)] + [(ro_ * cos(q), ch + ro_ * sin(q)) for q in np.linspace(0, pi, 9)] + [(-ro_, .02), (-ri_, .02)] + [(ri_ * cos(q), ch + ri_ * sin(q)) for q in np.linspace(pi, 0, 5)] + [(ri_, 0)]
    B = np.eye(4); s0 = p0 + u * .263 * SHOE; B[:3, 0] = [*n, 0]; B[:3, 1] = [0, 0, 1]; B[:3, 2] = np.cross(B[:3, 0], B[:3, 1]); L_ = .689 * SHOE; d = B[:2, 2] @ u; o = s0 if d > 0 else s0 + u * L_; B[:3, 3] = [*o, 0]; cuff = move(poly(hook).extrude(L_), B)
    ra, rz_ = ry - AIR - t, ry - AIR; hem = lambda w: rev([(ra, 0), (rz_, 0), (rz_, .015), (rz_ + w, .015), (rz_ + w, .015 + t)] + [(rz_ - t * sin(q), .015 + t * cos(q)) for q in np.linspace(0, pi / 2, 5)], 360, deg(th - .03 / ry - (tw + .625) / ry)).rotate([0, 0, deg((tw + .625) / ry)])
    return union(body, (cuff + hem(HEM)).translate([0, 0, H - .012]), cuff.mirror([0, 0, 1]).translate([0, 0, .012]))
def wedge(e0=.3, e1=.3, skew=0.):
    """closes the slot mouth, in the frame of the slot: a tongue between the shoes, wings under the paper, narrow at its ends for the clips of the caps. Cut to length by hand: e0, e1 short of the core, the saw skew degrees off"""
    t = m["slot_liner_mm"] + AIR + .015; r_ = lambda x, y: (hypot(x, y) * cos(th - math.atan2(y, x)), hypot(x, y) * sin(th - math.atan2(y, x)))
    a0, a1 = r_(*P(r1, b1)), r_(r2, tw); sl = (a1[0] - a0[0]) / (a1[1] - a0[1]); f = lambda y: a0[0] + sl * (y - a0[1]) + t * sqrt(1 + sl * sl); y1 = so - .02; y2 = a0[1] + .423 * (a1[1] - a0[1]); W = L.cx1 - .085
    half = [(rb + .12, y1 - .08), (rb + .2, y1), (f(y1), y1), (f(y2), y2), (sqrt(W * W - y2 * y2), y2), (sqrt(W * W - y2 * y2 / 4), y2 / 2), (W, 0.)]
    q = half + [(x, -y) for x, y in half[-2::-1]]; w = bev(q, [(e0, .03), (e0 + .3, 0), (H - e1 - .3, 0), (H - e1, .03)]); x = f(y1) - .02
    w = less(w, [box(rb - 1, x, *sorted((k * (so - .36), k * (so + 1))), za, zb) for k in (1, -1) for za, zb in ((-1, 2.6), (H - 2.6, H + 1))])
    return w.trim_by_plane((0, sin(rad(skew)), -cos(rad(skew))), -(H - e1 - .04) * cos(rad(skew))) if skew else w

# ------------------------------------------------------------ end caps
def cap(rear, cavity=1, knot=False):
    """moulded end cap from one of four cavities (dots beside the gate say which), z up away from the iron, its foot on z = 0"""
    yc, zc = L.cy0 - .6, L.c["coil_base"] - .6; d = WIRE; xs = np.arange(LIP_X - .3, L.r_sp_i - .06, d / 4); R = []
    for x in xs:
        g = GROOVE * (.5 - .5 * cos(2 * pi * (x - L.cx1) / d)) if x > L.cx1 else 0.; r = CAP_R - g * .8; a0 = math.asin(-zc / r); a1 = math.asin(min(.999, (CAP_T - zc) / r)) if CAP_T - zc < r else pi / 2 - .05; q = np.linspace(a0, a1, 6); pr = [(yc + r * cos(t), zc + r * sin(t) - (g * .25 if k == 5 else 0)) for k, t in enumerate(q)]
        R.append([(x, y, max(0., z)) for y, z in pr] + [(x, -y, max(0., z)) for y, z in pr[::-1]])
    body = loft(R); body = body ^ cyl(L.r_sp_i - .06, -1, 5, n=480)
    lw = LIP_W; o1, o2 = .437 * lw, .642 * lw; ye, re = .778 * lw, .089 * lw; bi = math.asin(lw / LIP_R); lip = bev(arc(LIP_R, bi, -bi, 7) + [(LIP_X, -lw), (LIP_X, lw)], [(0, 0), (CAP_H - .06, 0), (CAP_H, .06)])
    p0, p1 = np.array([r2, tw]), np.array(P(r1, b1)); u = (p1 - p0) / np.linalg.norm(p1 - p0); n = np.array([-u[1], u[0]]); n = n if n[0] > 0 else -n; q = m["slot_liner_mm"] + AIR + .03; pk = []
    for s in (1, -1): a, b = p0 + u * .226 * SHOE, p0 + u * .99 * SHOE; pk.append(poly([(x, s * y) for x, y in (a - n * q, b - n * q, b + n * q * 3, a + n * q * 3)]).extrude(CUFF_H + q + .02).translate([0, 0, -.01]))
    lip = less(lip, [box(20, 40, *sorted((k * o1, k * o2)), CAP_H - .38, 3) for k in (1, -1)], pk, [cyl(re, CAP_H - .03, CAP_H + 1, LIP_R + .28, ye, 16)]) + rev([(0, CAP_H - .1), (re, CAP_H - .1), (re * .93, CAP_H - .01), (re * .45, CAP_H + .018), (re * .2, CAP_H), (0, CAP_H)], 14).translate([LIP_R + .27, -ye, 0]); legs = []            # ejector pin's dent, torn stub of the gate
    for s in (1, -1):                                                 # clips: stand in the slot mouth against the side of the shoe
        e = np.array(P(rb + .08, b0 + .0002)); f = np.array(P(r1 - .02, b1)); w = np.array([-(f - e)[1], (f - e)[0]]); w /= np.linalg.norm(w); w = w if w[1] > 0 else -w; a, b = e + w * .012, f + w * .012
        legs.append(bev([(x, s * y) for x, y in (a, b, b + w * .3, a + w * .3)], [(-2.3, .09), (-1.9, 0), (.5, 0)]))
    s = union([body, lip] + legs + [rev([(0, -.05), (.05, -.05), (.05, .012), (.03, .02), (0, .02)], 8).translate([LIP_R + .16 + .14 * (k % 2), -lw + .3 - .13 * (k // 2), CAP_H]) for k in range(cavity)])
    if rear:                                                          # floor over the yoke, shallow notches where the three wires of the coil's start cross it, a groove for the cord in its rim
        a = th - .06 / ry; r0, r9 = L.r_sp_i + .02, FLOOR_R; fl = bev(sect(r0 - .25, r9, -a, a, 9), [(0, 0), (FLOOR - .04, 0), (FLOOR, .04)])
        fl = less(fl, [sector(r0 - 1, r0, *sorted((k * (L.cy0 - .02) / ry, k * .2)), -1, 2) for k in (1, -1)], [slab(rect(3, WIRE + .01), 0, 1).translate([r0 + .55, -y, FLOOR - .07]) for y in STARTS])
        if knot: fl = fl - box(r9 - .62, r9 + 1, -.55, .55, -1, 1, r=.2)
        s = union(s, fl) - ring(r9 - CORD / 2 - .02, r9 + .5, CORD_Z - CORD / 2 - .01, CORD_Z + CORD / 2 + .01, 480)
    return s

# ------------------------------------------------------------ what holds the ring
def vfill(z0, z1, rise, g, ends=.35, step=.12, rip=0., seed=0):
    """fills the V of a yoke joint from z0 to z1, seen from outside: rise is the height of its back against the seat, rip the ripples of a weld"""
    rg = np.random.default_rng(seed); zs = np.linspace(z0, z1, int(round((z1 - z0) / step)) + 1); R = []
    for k, z in enumerate(zs):
        e = min(1., min(z - z0, z1 - z) / ends); f = .25 + .75 * sqrt(max(0., 1 - (1 - e) ** 2)); top = ro - VD + .03 + (VD - .03 + rise) * f - (rip * (k % 2) + rg.random() * rip * .5); w = lambda r: (side + VW * (r - ro + VD) / VD) - .012
        lo = ro - VD + .028; md = (lo + top) / 2; R.append([(lo, -w(lo), z), (md, -w(md), z), (top - .035 * f, -w(top) + .02, z), (top, -w(top) * .4, z), (top, w(top) * .4, z), (top - .035 * f, w(top) - .02, z), (md, w(md), z), (lo, w(lo), z)][::-1])
    return loft(np.array(R)[:, ::-1])
TACKS = [1.5 * SPAN, 1.9 * SPAN, 1.2 * SPAN]
def holding(S, Q):
    rg = np.random.default_rng(7); tk = [vfill(-l / 2, l / 2, -.02, 0, .3, .1, .022, k) for k, l in enumerate(TACKS)]; pl = [[], [], []]
    for i in Q:
        for k, f in enumerate((.16, .5, .84)): pl[int(rg.integers(3))].append(mid(i, L.z_st0 + H * f + rg.uniform(-.35, .35) * SPAN))
    for b, p in zip(tk, pl): S.add("tack_weld", [b], "steel_turned", p, job="laser tack in the V of a yoke joint: held the loose teeth to a ring until the housing took over; below the seat, short, so it bridges few sheets", layer=1)
    gl = [vfill(-l / 2, l / 2, -.012, 0, .5, .3, .012, 20 + k) for k, l in enumerate((2.6 * SPAN, 2.2 * SPAN))]
    S.add("joint_glue", [gl[0]], "threadlock_green", [mid(i, L.z_st0 + H * .33) for i in Q], job="Loctite 648 drawn into the V between two tacks as the hot housing slid over", layer=1)
    S.add("joint_glue", [gl[1]], "threadlock_green", [mid(i, L.z_st0 + H * .67) for i in Q], job="Loctite 648 in the upper stretch of the V", layer=1)
    zk = L.z_st1 - .4 - KEY_L; S.add("locating_pin", rev([(0, 0), (KEY_D * .4, 0), (KEY_D * .47, .06), (KEY_D / 2, .2), (KEY_D / 2, KEY_L - .15), (KEY_D * .43, KEY_L), (0, KEY_L)], 40), "steel_ground", [polar(ro, A["slots"][KEY_TOOTH], zk)], job="ISO 8734 pin 1 x 10, half in the back of tooth 1, half in the housing: only sets the angle, tooth 1 to the front; the shrink fit carries the torque", cut="whole", layer=1)
    q = KEY_D / 2 - .005; hp = lambda z0, z1: slab(poly([(ro + q * sin(b), -q * cos(b)) for b in np.linspace(0, -pi, 12)]), z0, z1)
    S.add("pin_glue", [hp(L.z_st0 + .05, zk - .02), hp(L.z_st1 - .38, L.z_st1 - .04)], "threadlock_green", [up(KEY_TOOTH)], job="Loctite 648 behind and before the pin: fills the rest of its notch so it cannot creep out", layer=1)
    n = 288; t = np.linspace(0, 2 * pi, n, endpoint=False); w = .2 + .05 * np.sin(5 * t + 1) + .03 * np.sin(17 * t) + .02 * rg.normal(size=n); w = np.clip(w, .1, .28)
    R = [[(ro - .012 - a, .012), (ro - .012, .012), (ro - .012, .012 + b), (ro - .012 - .3 * a, .012 + .32 * b)] for a, b in zip(w, np.roll(w, 3))]
    S.add("glue_fillet", loft([[(r * cos(q_), r * sin(q_), L.z_st1 + z) for r, z in sec][::-1] for sec, q_ in zip(R, t)], close=True), "threadlock_green", job="bead of Loctite 648 pushed out in front as the hot housing slid over the ring; shows the fit is full all round", layer=1)
    # cord in the rim of the rear caps
    r = FLOOR_R - CORD / 2 + .035; z = L.z_st0 - CORD_Z; a0 = rad(300); n = 720; c = np.stack([r * np.cos(np.linspace(0, 2 * pi, n, endpoint=False)), r * np.sin(np.linspace(0, 2 * pi, n, endpoint=False)), np.full(n, z)], 1); lobe = [(CORD / 2 * (.86 + .14 * cos(3 * q)) * cos(q), CORD / 2 * (.86 + .14 * cos(3 * q)) * sin(q)) for q in around(9)]
    P_, _, U, W = frames(c, (0, 0, 1), True); sec = np.array(lobe); w = np.linspace(0, 2 * pi / 3 * 480, n, endpoint=False); S.add("binding_cord", loft(np.stack([p + (sec[:, 0] * cos(k) - sec[:, 1] * sin(k))[:, None] * u + (sec[:, 0] * sin(k) + sec[:, 1] * cos(k))[:, None] * v for p, u, v, k in zip(P_, U, W, w)]), close=True), "glass_cord", job="glass cord pulled tight round the rim of the rear caps: kept the ring closed before the shrink fit, stays in", explode=(0, 0, -1), layer=3)
    a0 = A["slots"][KNOT_TOOTH]; q = np.linspace(0, 2 * pi, 40, endpoint=False); kr = CORD / 2 * .8
    tre = np.stack([.075 * (np.sin(q) + 2 * np.sin(2 * q)) * .8, .085 * (np.cos(q) - 2 * np.cos(2 * q)), -.038 * np.sin(3 * q)], 1); tail = lambda k: spline([(-.06, k * .12, 0), (-.16, k * .3, .01), (-.2 - .05 * k, k * .47, -.01)], .06)
    kn = union(sweep(tre, circle(kr, 7), close=True), sweep(tail(1), circle(kr, 7)), sweep(tail(-1), circle(kr, 7))); S.add("cord_knot", kn, "glass_cord", [polar(r - .16, a0, z)], job="reef knot of the binding cord, laid in the open rim of one cap so nothing stands up under the links", explode=(0, 0, -1), layer=3)
    S.add("knot_seal", rev([(0, -.03), (.16, -.03), (.2, 0), (.16, .03), (0, .05)], 14).scale([1, 1.3, 1]), "glue", [polar(r - .42, a0, L.z_st0 - .16)], job="drop of lacquer that keeps the knot's ends from working loose", explode=(0, 0, -1), layer=3)
    g = np.random.default_rng(9); sc = []
    for k, l in enumerate(TACKS):
        t = np.linspace(0, pi, 10); f = [bev([(sg * (side + VW + .01 + (0 if e in (0, 9) else (.16 + .07 * g.random()) * sin(x))), -cos(x) * l * .55) for e, x in enumerate(t)], [(0, 0), (HIGH - .002, 0)]) for sg in (1, -1)]; sc.append(wrap(f[0], L.rso - HIGH + .001) + wrap(f[1], L.rso - HIGH + .001))
    for b, p in zip(sc, pl): S.add("tack_scorch", [b], "resin", p, job="bonding varnish burnt brown beside a tack by the heat of the laser", layer=1)
def marks(S, Q):
    """tooth numbers and phase letters, scratches"""
    def fit(s): t = text(s, .46, .012, weight="medium"); b = t.bounding_box(); k = min(1., (2 * .437 * LIP_W - .12) / (b[3] - b[0])); return t.scale([k, k, 1])
    ph = CAD.phases(L); h = LIP_R + .33
    for i in Q:
        sgn = "+" if (i * L.m["poles"] / 2 * 360 / L.Q) % 360 < 180 - 1e-6 else "-"; s = f"{i + 1} {'UVW'[ph[i]]}{sgn}"; j = f"printed on the cap: tooth {i + 1}, phase {'UVW'[ph[i]]}, wound {'with' if sgn == '+' else 'against'} the sense of the phase"
        S.add("cap_mark_front", fit(s), "wire_black", [up(i, L.z_st1 + CAP_H) @ T(h, 0, 0, -pi / 2)], job=j, layer=3)
        S.add("cap_mark_rear", fit(s), "wire_black", [up(i, L.z_st0 - CAP_H) @ FLIP @ T(h, 0, 0, -pi / 2)], job=j, explode=(0, 0, -1), layer=3)
    rg = np.random.default_rng(3); st = [scratches(rg, n, w) for n, w in ((13, .30), (8, .16), (18, .5), (6, .4), (11, .22))]; pl = [[] for _ in st]
    for i in Q:
        for d in rg.uniform(-.75, .75, int(rg.integers(1, 4))) * th:
            if i != KEY_TOOTH or abs(d) * ro > 1.4: pl[int(rg.integers(5))].append(T(z=L.z_st0 + rg.uniform(.02, .3), a=A["slots"][i] + d))
    for b, p in zip(st, pl):
        if p: S.add("bore_scratch", [b], "steel_turned", p, job="hairline scratches along the back of the yoke, close together at the rear edge that went in first: the housing's bore dragged here, so the tooth bears", layer=1)
def scratches(rg, n, spread):
    """a loose bundle of hairlines from z = 0 up, each its own length, some broken off and going on"""
    out = []; top = H - .5; w0 = lambda: rg.uniform(.007, .018)
    for _ in range(n):
        x = rg.normal(0, spread); z0 = abs(rg.normal(0, .5)); l = min(top - z0, rg.lognormal(.75, .8)); w = w0(); q = rg.normal(0, .012)
        for a, b in (((0, 1),) if rg.random() > .35 else ((0, .45), (.6, 1.))):
            za, zb = z0 + a * l, z0 + b * l; f = lambda t: x + q * t; out.append([(f(a), za), (f(a) + w, za + .12 * (zb - za)), (f(b) + w * .6, za + .75 * (zb - za)), (f(b), zb), (f(b) - w * .5, za + .7 * (zb - za)), (f(a) - w, za + .1 * (zb - za))])
    s = union([bev(p, [(0, 0), (HIGH - .001, 0)]) for p in out]); r = L.rso - HIGH + .001
    return s.warp_batch(lambda v: np.stack([(r + v[:, 2]) * np.cos(v[:, 0] / r), (r + v[:, 2]) * np.sin(v[:, 0] / r), v[:, 1]], 1))

def build(S, L):
    Q = range(L.Q); sheets(S)
    lv = [liner(), liner(.25, .70), liner(.28, .73)]; pick = np.random.default_rng(11).integers(0, 3, (2, L.Q))
    for f in (0, 1):
        for k in range(3): S.add("slot_liner", [lv[k].mirror([0, 1, 0]) if f else lv[k]], "nomex", [up(i, L.z_st0) for i in Q if pick[f][i] == k], job="folded aramid paper 0.25 mm: keeps 48 V copper off the iron; its cuffs stop it from creeping along the slot", layer=1)
    wv = [wedge(), wedge(.42, .36, 1.6), wedge(.34, .5, -2.4)]; pick = np.random.default_rng(12).integers(0, 3, L.Q)
    for k in range(3): S.add("slot_wedge", [wv[k]], "glass_fibre", [mid(i, L.z_st0) for i in Q if pick[i] == k], job="strip of glass laminate, cut to length by hand and pushed in from the front: closes the slot mouth so that no wire reaches the magnets and the resin stays in", layer=2)
    cav = [int(x) for x in np.random.default_rng(5).permutation(np.arange(L.Q) % 4)]
    for k in range(4):
        S.add("end_cap_front", [cap(False, k + 1)], "lcp", [up(i, L.z_st1) for i in Q if cav[i] == k], job="moulded cap on the front of the tooth: rounds the edge for the wire, holds the first layer in grooves, clips into the slot mouth", layer=2)
        S.add("end_cap_rear", [cap(True, k + 1)], "lcp", [up(i, L.z_st0) @ FLIP for i in Q if cav[-1 - i] == k and i != KNOT_TOOTH], job="moulded cap on the rear: as in front, with a floor over the yoke under the crossing wires and a notch for each start wire", explode=(0, 0, -1), layer=2)
    S.add("end_cap_knot", [cap(True, 3, True)], "lcp", [up(KNOT_TOOTH, L.z_st0) @ FLIP], job="the rear cap whose rim is cut open for the knot of the binding cord", explode=(0, 0, -1), layer=2)
    holding(S, Q); marks(S, Q)
