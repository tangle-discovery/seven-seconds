"""Every wire that is not on the board or in the winding, the through tube, and the torque and angle sensing.
W101, W102: the two bus cables on the back. W103: the ankle cable through the middle of the machine. W104: the flex of the six strain gauges."""
from kit import *

X3 = np.array([1., 0, 0]); Y3 = np.array([0, 1., 0]); Z3 = np.array([0, 0, 1.])
# ---- small sizes of this file (nothing in lay.py has them)
R16, R18, R28 = 1.5, .95, .42            # insulation radius: 16 AWG silicone, 18 AWG and 28 AWG PTFE (the last two as in cad/parts.py)
NOSE = (13.9, 3.4, 5.9)                   # plug nose: 0.1 of air a side in the board's cavity (CAD.bus_plug)
PINS = ((-5., 1.0, 1.35), (0., 1.0, 1.35), (3.6, .45, .68), (5.6, .45, .68))      # y in the plug, pin radius, socket radius: as CAD.bus_plug places its pins
MALE_X, MALE_CUP = 11.0, 9.8              # pin half at the hand-over: length, end of its cups
BODY_X, CAP_X, BOOT_X = 6.0, 9.0, 14.0   # plug body, cap and boot end, from the mouth outward
MID = -1.4                               # the cable leaves the plug this far off its middle, under the two power pins
LAY = ((-1.55, 0.), (1.55, 0.), (0., 1.76))   # in the cable: return, supply, and the signal pair in the valley between them
AMP, YT = .12, .11                      # braid: half the step over and under, yarn thickness
SQ = dict(clamp_y=-56.0)


# ------------------------------------------------------------ tools
def route(pts, R, step=.5):
    """straight runs with true arcs of radius R (one number or one per corner) in the corners"""
    P = [np.array(p, float) for p in pts]; R = [R] * (len(P) - 2) if np.isscalar(R) else list(R); out = [P[0]]
    for i in range(1, len(P) - 1):
        a, b = P[i - 1] - P[i], P[i + 1] - P[i]; a /= np.linalg.norm(a); b /= np.linalg.norm(b); c = float(np.clip(a @ b, -1, 1)); th = pi - math.acos(c)
        if th < 1e-3: continue
        t = R[i - 1] * math.tan(th / 2); h = a + b; h /= np.linalg.norm(h); o = P[i] + h * (R[i - 1] / cos(th / 2)); e1 = P[i] + a * t - o; e1 /= np.linalg.norm(e1); e2 = -a
        for q in np.linspace(0, th, max(4, int(R[i - 1] * th / step) + 1)): out.append(o + R[i - 1] * (cos(q) * e1 + sin(q) * e2))
    out.append(P[-1]); out = np.array(out); keep = np.r_[True, np.linalg.norm(np.diff(out, axis=0), axis=1) > 1e-4]; return resample(out[keep], step)
def arclen(P): return np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
def resample(P, step):
    """even steps; corners of an arc stay on the arc to a few microns"""
    s = arclen(P); n = max(2, int(s[-1] / step) + 1); q = np.linspace(0, s[-1], n); return np.stack([np.interp(q, s, P[:, k]) for k in range(3)], 1)
def compose(q):
    """closed solids that do not touch, carried as one"""
    V = []; F = []; n = 0
    for b in q:
        m = b.to_mesh(); v = np.asarray(m.vert_properties)[:, :3]; V.append(v); F.append(np.asarray(m.tri_verts).astype(np.int64) + n); n += len(v)
    return solid(np.vstack(V), np.vstack(F))
def smooth(x): x = np.clip(x, 0, 1); return x * x * (3 - 2 * x)
def part_of(P, a, b=None):
    """the piece of a path between two lengths from its start (negative: from its end)"""
    s = arclen(P); a = a if a >= 0 else s[-1] + a; b = s[-1] if b is None else (b if b > 0 else s[-1] + b); q = np.r_[a, s[(s > a + 1e-3) & (s < b - 1e-3)], b]; return np.stack([np.interp(q, s, P[:, k]) for k in range(3)], 1)
def strands(P, n, d, pitch=9., m=6):
    """n strands of d mm, laid 1 + 6 + 12 (+ 18), as one tinned bundle; each strand is its own closed wire"""
    out = []; k = 0; ring_ = 0
    while k < n:
        c = 1 if ring_ == 0 else 6 * ring_
        for i in range(min(c, n - k)): out.append(sweep(P if ring_ == 0 else lay_along(P, ring_ * d * 1.02, pitch, 2 * pi * i / c + .2 * ring_), circle(d / 2, m)))
        k += c; ring_ += 1
    return compose(out)
def jacket(P, r, n=14): return sweep(P, circle(r, n))
def stroke(pts, w, n=8):
    """a flat track of width w along a polyline, as a CrossSection"""
    c = lambda p: CrossSection.circle(w / 2, n).translate([float(p[0]), float(p[1])]); return m3.CrossSection.batch_boolean([m3.CrossSection.batch_hull([c(a), c(b)]) for a, b in zip(pts, pts[1:])], m3.OpType.Add)
def dome(rx_, ry_, h, n=14, k=4):
    """a bead of solder or glue standing on z = 0"""
    R = [np.stack([rx_ * cos(t) * np.cos(np.array(around(n))), ry_ * cos(t) * np.sin(np.array(around(n))), np.full(n, h * sin(t))], 1) for t in np.linspace(0, 1.35, k)]; return loft(R)
def hull_loop(circles, grow=0., n=72):
    """outline round a set of circles (x, y, r), evenly sampled, with outward normals"""
    cs = m3.CrossSection.batch_hull([CrossSection.circle(r + grow, 64).translate([x, y]) for x, y, r in circles]); p = np.array(cs.to_polygons()[0]); p = np.vstack([p, p[:1]]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; q = np.linspace(0, s[-1], n, endpoint=False)
    v = np.stack([np.interp(q, s, p[:, 0]), np.interp(q, s, p[:, 1])], 1); t = np.roll(v, -1, 0) - np.roll(v, 1, 0); t /= np.linalg.norm(t, axis=1)[:, None]; return v, np.stack([t[:, 1], -t[:, 0]], 1), s[-1]


def aligned(circles, grow, n=72):
    """outline of these circles with its first point on +x, so that a stack of them can be lofted"""
    v = hull_loop(circles, grow, n * 12)[0]; c = v.mean(0); i = int(np.argmin(np.abs(np.arctan2(v[:, 1] - c[1], v[:, 0] - c[0])))); return np.roll(v, -i, 0)[::12]
class Flat:
    """a flat cable: a middle line and the direction its width points to, turned smoothly from f0 at the start to f1 at the end between two lengths"""
    def __init__(c, P, f0, f1, s0, s1):
        c.P, c.t, U, W = frames(P, f0); c.s = arclen(c.P); u, w = U[-1], W[-1]; f1 = np.array(f1, float); q = math.atan2(f1 @ w, f1 @ u); a = q * smooth((c.s - s0) / (s1 - s0)); c.U = np.cos(a)[:, None] * U + np.sin(a)[:, None] * W; c.W = np.cross(c.t, c.U); c.len = c.s[-1]
    def at(c, s): return tuple(np.stack([np.interp(s, c.s, M[:, k]) for k in range(3)], -1) for M in (c.P, c.U, c.W, c.t))
    def line(c, x, y=0., a=0., b=None, step=.5):
        b = c.len if b is None else b; q = np.linspace(a, b, max(3, int((b - a) / step))); P, U, W, _ = c.at(q); return P + np.broadcast_to(np.asarray(x, float), q.shape)[:, None] * U + np.broadcast_to(np.asarray(y, float), q.shape)[:, None] * W
    def shell(c, loop, a, b, step=.6, scale=None):
        """solid of this outline from length a to b"""
        q = np.linspace(a, b, max(2, int((b - a) / step) + 1)); P, U, W, _ = c.at(q); k = np.ones(len(q)) if scale is None else np.array([scale((x - a) / (b - a)) for x in q]); return loft(np.stack([p + f * (loop[:, :1] * u + loop[:, 1:] * w) for p, u, w, f in zip(P, U, W, k)]))
    def frame(c, s):
        P, U, W, t = c.at(np.array([s])); m = np.eye(4); m[:3, 0], m[:3, 1], m[:3, 2], m[:3, 3] = U[0] / np.linalg.norm(U[0]), W[0] / np.linalg.norm(W[0]), t[0] / np.linalg.norm(t[0]), P[0]; return m
def braid(c, circles, a, b, N=14, pitch=20., width=.8, per=3, side=1):
    """plain braid: N yarns one way (side +1) or the other (-1), each going over one and under one. Three filaments lie side by side in a yarn."""
    v, nrm, per_ = hull_loop(circles, AMP + YT / 2 + .03, 240); v = np.vstack([v, v[:1]]); nrm = np.vstack([nrm, nrm[:1]]); g = np.linspace(0, 1, 241); step = pitch / (2 * N) / per; q = np.linspace(a, b, int((b - a) / step) + 1); P, U, W, T_ = c.at(q); tau = 2 * N * (q - a) / pitch; off = side * AMP * np.cos(pi * tau); out = []
    w = width / 2; h = YT / 2; sec = np.array([(-w, 0), (-w * .8, -h), (0, -h * .75), (w * .8, -h), (w, 0), (w * .67, h), (w * .33, h * .55), (0, h), (-w * .33, h * .55), (-w * .67, h)])
    for k in range(N):
        f = (k / N + side * (q - a) / pitch) % 1.0; x, y = np.interp(f, g, v[:, 0]), np.interp(f, g, v[:, 1]); nx, ny = np.interp(f, g, nrm[:, 0]), np.interp(f, g, nrm[:, 1]); l = np.hypot(nx, ny); nx /= l; ny /= l
        L_ = P + (x + off * nx)[:, None] * U + (y + off * ny)[:, None] * W; n3 = nx[:, None] * U + ny[:, None] * W; t = np.gradient(L_, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; n3 -= t * (n3 * t).sum(1)[:, None]; n3 /= np.linalg.norm(n3, axis=1)[:, None]; e = np.cross(n3, t)
        out.append(loft(L_[:, None] + sec[None, :, :1] * e[:, None] + sec[None, :, 1:] * n3[:, None]))
    return compose(out)


# ------------------------------------------------------------ through tube, its ends and holder
def tube_and_target(S):
    zt, zf, ri, ro = L.z_tube0, L.z_front, L.tube_ri, L.tube_ro
    t = rev([(ri + .25, zt), (ro - .08, zt), (ro, zt + .08), (ro, zf - .8), (ro + .9, zf - .8), (ro + 1., zf - .7), (ro + 1., zf - .12), (ro + .9, zf - .02), (ri + .3, zf - .02), (ri + .08, zf - .1), (ri, zf - .35), (ri, zt + .5), (ri + .07, zt + .2)]) - box(ro + .65, ro + 3, -4.5, 4.5, zf - 2, zf + 1)
    S.add("wire_tube", t, "alu_turned", job="leads the four ankle wires through the middle of the machine and turns with the shin: 6 x 0.5 mm, front end rolled out to a collar with one flat, rear end opened to a bell mouth", turns="knee", group="tube", explode=(0, 0, 1), layer=3)
    q = .11; li = rev([(ri - q, zt - .02), (ri + .02, zt - .12), (ri + .75, zt - .12), (ri + .75, zt - .01), (ri + .25, zt - .01), (ri + .06, zt + .2), (ri - .01, zt + .5), (ri - .01, zf - .35), (ri + .07, zf - .1), (ri + .3, zf - .01), (ri + .8, zf - .01), (ri + .8, zf + .09), (ri + .2, zf + .09), (ri - q, zf - .3)])
    S.add("tube_liner", li, "plastic_white", job="PTFE liner 0.1 mm thick, flared warm over both ends of the tube, so no wire rubs on a metal edge", turns="knee", group="tube", layer=3, note="assumed")
    # holder: a split ring in the bore of the shin hub; a set screw along the split spreads it
    z0, z1, a = zf + .0, zf + 4.4, rad(215); rh = LEG["hub"]["bore_r"] - .03
    h = rev([(ro + .4, z0 + .1), (ro + .95, z0 + .1), (ro + .95, z0), (rh - .3, z0), (rh, z0 + .3), (rh, z1 - .3), (rh - .3, z1), (ro + 1., z1), (ro + .4, z1 - .6)]) - ring(4.2, 5.35, z0 - 1, z0 + .78) - box(2, 9, -.35, .35, z0 - 1, z1 + 1).transform(rz(a)[:3, :4]) - cyl(1., z0 + .9, z1 + 1).translate([5.15 * cos(a), 5.15 * sin(a), 0])
    S.add("tube_holder", h, "plastic_black", job="split ring in the 14 mm bore of the shin hub: spread by its set screw it holds the tube's collar down in the flange", turns="knee", group="tube", layer=5, note="assumed")
    S.add("holder_set_screw", set_screw(2., .4, 3.2, .9), "steel_black_oxide", [T(5.15 * cos(a), 5.15 * sin(a), z1 - .15, hand(0, 33))], job="M2 x 3 set screw in the split of the holder: turned in, it spreads the ring against the hub", turns="knee", cut="whole", group="tube", layer=6)
    q = np.array(around(14)); S.add("holder_o_ring", rev([(4.775 + .5 * cos(x), z0 + .39 + .385 * sin(x)) for x in q]), "viton_brown", job="O-ring 8.5 x 1, squeezed by the holder on the flange: no water into the machine along the tube", turns="knee", group="tube", layer=4, note="assumed")
    # encoder target
    r = L.c["target_r"]; d0, d1 = L.z_tgt0, L.z_tgt1; cu = .035; hs = around(3, rad(30)); scr = [T(5.65 * cos(x), 5.65 * sin(x), d1, hand(i, 34)) for i, x in enumerate(hs)]
    hub = rev([(ro + .02, 4.72), (4.55, 4.72), (4.55, 4.42), (6.5, 4.42), (6.7, 4.62), (6.7, d0), (ro + .02, d0)]) - union([cyl(.5, 4, 7, 5.65 * cos(x), 5.65 * sin(x), n=20) for x in hs] + [rev([(0, d1 - .62), (.5, d1 - .62), (.97, d1 - .13), (0, d1 - .13)], 24).translate([5.65 * cos(x), 5.65 * sin(x), 0]) for x in hs])
    S.add("target_hub", hub, "alu_turned", job="hub of the angle target, a light press on the rear end of the wire tube, bore and face turned in one setting: a disc 0.2 mm off centre reads 4 degrees wrong until it is calibrated", turns="knee", group="angle", explode=(0, 0, -1), layer=2)
    csk = [rev([(0, d1 - .62), (.5, d1 - .62), (.97, d1 - .13), (.97, d1 + 1), (0, d1 + 1)], 24).translate([5.65 * cos(x), 5.65 * sin(x), 0]) for x in hs]
    disc = ring(ro + .04, r, d0, d1 - cu, n=128) - union(csk) - union([cyl(.5, 4, 7, 5.65 * cos(x), 5.65 * sin(x), n=20) for x in hs]) - cyl(.6, 4, 7, 6.6 * cos(rad(200)), 6.6 * sin(rad(200)), n=16)
    S.add("target_disc", disc, "glass_fibre", job="G10 disc 27 mm across, 0.47 thick, carries the copper that the coils on the board read", turns="knee", group="angle", explode=(0, 0, -1), layer=3)
    S.add("target_coarse", sector(10.6, r - .25, rad(172), rad(368), d1 - cu, d1, 60), "copper_bare", job="half-moon of copper, 0.035 mm: one electrical turn for one turn of the knee. It tells which turn the motor is in after a power cut; the motor's own encoder gives the rest", turns="knee", group="angle", explode=(0, 0, -1), layer=4)
    S.add("target_screw", csk_screw("M1", 1.45), "steel_stainless", scr, job="M1 x 1.4 flat head, holds the disc flat on its hub while the glue sets", turns="knee", cut="whole", group="angle", explode=(0, 0, -1), layer=5, note="assumed")
    S.add("target_glue", rev([(6.7, d0 - .4), (6.86, d0 - .16), (7.15, d0), (6.7, d0)]), "glue", job="bead of epoxy in the corner between hub and disc", turns="knee", group="angle", explode=(0, 0, -1), layer=2)
    back = lambda t_, h_, x, y, q=0.: move(text(t_, h_, .02), T(x, y, d0, q) @ rx(pi)); S.add("target_print", compose([back("K55", 1.5, 0, 10.2), back("0", 2.0, 0, -10.4), move(box(-.12, .12, -13.2, -12.0, -.02, 0), T(z=d0))]), "silkscreen", job="printed name and zero line of the angle target: the zero stands under the mark of the flange", turns="knee", cut="whole", group="angle", explode=(0, 0, -1), layer=3)
    st = ring(3.45, 4.5, 4.5, 4.7, n=64) + union([box(ro + .01, 3.5, -.32, .32, 4.5, 4.7).transform(rz(x)[:3, :4]) for x in around(8)])
    S.add("star_lock_ring", st, "steel_spring", job="push-on lock ring for a 6 mm tube without a groove: its eight teeth bite, the target cannot walk off the tube", turns="knee", group="angle", explode=(0, 0, -1), layer=6, note="assumed")


# ------------------------------------------------------------ ankle cable
def ankle(S):
    W = CAD.wires(L); mats = ("wire_red", "wire_black", "wire_white", "wire_blue"); nm = ("supply_plus", "supply_minus", "can_high", "can_low"); zt = L.z_tube0 + .2; r0 = L.c["target_r"] + 6; zs = L.z_front - 3.5; za, zb = 9., L.z_front - 6.6; job = ("48 V to the ankle", "return of the ankle", "signal A to the ankle", "signal B to the ankle")
    rear = []; bare = []; dome_ = []; ends = []
    for i, (rw, a, x, y) in enumerate(W):
        c = np.array([x, y, 0]); u = np.array([cos(a), sin(a), 0]); rb = 1.5 + rw; zl = zt - rb - .05 * i; h0 = L.z_pcb0 - rw - .05; e0 = c @ u; rr = np.linspace(r0 + .3, 9.6 - e0, 44); f = rr + e0; hh = np.where(f > 16.6, 4.8 + (h0 - 4.8) * smooth((f - 17.6) / 1.7), zl + (4.8 - zl) * smooth((f - 9.9) / 5.8))
        p = [c + u * (r0 + .6) + Z3 * h0] + [c + u * f + Z3 * h for f, h in zip(rr, hh)] + [c + u * (rb + rb * 0) + Z3 * zl] + [c + u * rb * (1 - sin(t)) + Z3 * (zl + rb * (1 - cos(t))) for t in np.linspace(.12, pi / 2, 12)]
        tw = np.linspace(zl + rb + .4, zs, 110); th = 2 * pi * smooth((tw - za) / (zb - za)) if False else 2 * pi * np.clip((tw - za) / (zb - za), 0, 1); p += [np.array([x * cos(t) - y * sin(t), x * sin(t) + y * cos(t), z]) for t, z in zip(th, tw)]; P = np.array(p); strip = 2.1 if rw > .5 else 1.7
        rear.append(part_of(P, strip)); d = .2 if rw > .5 else .127; Q = part_of(P, 0, strip + .8); drop = np.clip(1 - arclen(Q) / strip, 0, 1)[:, None] * (rw + .05 - (.5 if rw > .5 else .2)) * Z3; bare.append(strands(resample(Q + drop, .3), 19 if rw > .5 else 7, d)); ends.append((Q[0] * [1, 1, 0], a, rw))
        rear[-1] = (rear[-1], sweep(part_of(Q, strip - .1), circle(.52 if rw > .5 else .2, 12)))
        S.add("ankle_strands", bare[-1], "copper_tinned", job="tinned strands of the stripped end, each one drawn", cut="whole", group="ankle", explode=(0, 0, -1), layer=2)
        s = dome(1.5 if rw > .5 else .95, 1.15 if rw > .5 else .7, 1.15 if rw > .5 else .55); s = move(s, T(*(c + u * (r0 - .15))[:2], L.z_pcb0, a) @ rx(pi)) - bare[-1] - rear_grow(rear[-1][0], rw)
        S.add("ankle_solder", s, "solder", job="solder that wets pad and strands", cut="whole", group="ankle", explode=(0, 0, -1), layer=2)
    # sleeves where the thick wires bend under the dome
    for i in (0, 1):
        rw = W[i][0]; Q = rear[i][0]; z = Q[:, 2]; k1 = int(np.argmax((z > zt - .9) & (np.arange(len(Q)) > 30))); k0 = int(np.argmax(z < 2.9)); Q = resample(Q[k0:k1], .35)
        S.add("bend_sleeve", sweep(Q, circle(rw + .2, 18)) - sweep(np.vstack([2 * Q[0] - Q[1], Q, 2 * Q[-1] - Q[-2]]), circle(rw + .012, 18)), "rubber_grey", job="silicone sleeve over the PTFE where the wire turns into the tube: keeps the bend soft and off the dome", cut="whole", group="ankle", explode=(0, 0, -1), layer=3, note="assumed")
    # plugs of silicone in both ends of the tube
    holes = lambda g, zz0, zz1: union([cyl(rw + g, zz0, zz1, x, y, n=24) for rw, a, x, y in W])
    S.add("grommet_front", rev([(0, zf_(6)), (L.tube_ri - .13, zf_(6)), (L.tube_ri - .13, zf_(1.6)), (L.tube_ri - .35, zf_(1.2)), (0, zf_(1.2))]) - holes(.012, 40, 70), "rubber_grey", job="silicone plug with a hole for each wire, glued in the front end of the tube", turns="knee", group="tube", layer=2)
    S.add("grommet_rear", ring(.0, L.tube_ri - .15, L.z_tube0 + .9, L.z_tube0 + 3.4) - holes(.02, 0, 9), "rubber_grey", job="soft silicone plug at the rear end: it stays with the wires and the tube slips round it on its PTFE lining, grease and dust stay out of the board bay", group="tube", explode=(0, 0, -1), layer=2)
    # over the hub, through the arm and into the connector, all of it turning with the shin
    H = PORT["ankle_cable"]["hand_over"]; zc = {0: -5.25, 1: -1.75, 2: 1.75, 3: 5.25}; sl = (5.0, 70.0); ZE = 44.8           # the slot in the arm, and where the sleeve ends below it
    C = route([(0, 0, zs), (0, 0, 72.0), (0, 40, 72.8), (1.5, 60, 72.2), (*sl, 71.4), (*sl, ZE - .6)], [7.5, 60, 25, 8.], .5); s = arclen(C); P, t, U, V = frames(C, X3); k = (2 * pi + rad(24)) * np.clip((s - 14) / (s[-1] - 20), 0, 1); yc = 26.0; f = lambda yy: int(np.argmin(np.abs(C[:, 1] - yy) + 100 * (C[:, 2] < 70))); jc = f(yc); out = []
    for i, (rw, a, x, y) in enumerate(W):
        Q = P + (x * np.cos(k) - y * np.sin(k))[:, None] * U + (x * np.sin(k) + y * np.cos(k))[:, None] * V; e = Q[-1]; zz = H[2] + zc[i]; d_ = [(e[0] + .3, e[1], zz)] if i < 2 else [(e[0], e[1], 41.5)] if i == 2 else [(e[0], e[1], 41.9)]
        far = [(H[0], 79.0, zz)] if i < 2 else [(e[0] + .5, 73.6, 41.6), (H[0], 78.4, zz)] if i == 2 else [(H[0] - .3, 74.2, 42.6), (H[0], 78.4, zz)]; tail = route([e, *d_, *far, (H[0], 86.0, zz)], [5.5, 9.] if i < 2 else [2.7, 5., 5.], .4); full = np.vstack([Q[jc:-1], tail]); full = resample(full, .5); out.append(full); strip = 2.2; m_ = 14 if rw > .5 else 10
        S.add("ankle_wire", jacket(np.vstack([rear[i][0], Q[1:jc + 1]]), rw, m_) - rear[i][1], mats[i], job=f"{job[i]}: {'18 AWG, 19 strands' if rw > .5 else '28 AWG, 7 strands'}, PTFE, one length from its pad on the board through the middle of the machine. The four lie in one full turn round each other, so the swing of the knee only opens and closes the lay", turns="knee", twist=(8.0, round(zf_(6.1), 2)), cut="whole", group="ankle", explode=(0, 0, 1), layer=2)
        S.add("ankle_wire_shin", jacket(part_of(full, 0, -strip), rw, m_), mats[i], job=f"{job[i]}: the same wire further on. It is drawn in two lengths that meet under the clip on the hub, where both turn together", turns="knee", cut="whole", group="ankle", layer=3)
        S.add("ankle_front_strands", strands(resample(part_of(full, -strip), .4), 19 if rw > .5 else 7, .2 if rw > .5 else .127), "copper_tinned", job="tinned strands in the crimp of the contact", turns="knee", cut="whole", group="ankle", layer=3)
    # sleeve, lacing, ties
    D = C[f(14.0):int(np.argmax(C[:, 2] < ZE))]; S.add("ankle_sleeve", jacket(D, 2.95, 22) - jacket(np.vstack([D[:1] * 2 - D[1:2], D, D[-1:] * 2 - D[-2:-1]]), 2.42, 22), "rubber_grey", job="silicone sleeve 4.8 x 0.5 round the four ankle wires, from the cover through the hole in the shin's arm: no wire touches the edge there", turns="knee", group="ankle", layer=4, note="assumed")
    T3 = lambda j, spin=0.: on(C[j], t[j], spin); je = int(np.argmax(C[:, 2] < ZE + 1.25))
    S.add("ankle_tie", cable_tie(2.97, 2.2, .8), "plastic_black", [T3(f(36.5), -1.62), T3(f(50.), -1.55), T3(je, 2.6)], job="nylon tie 2.2 mm wide round the sleeve: before and after the bend over the step, and where the wires leave the sleeve", turns="knee", cut="whole", group="ankle", layer=5)
    # connector, my half: y 80..96
    hx, hy, hz = H; b = box(4, 12, 33, 47, -96, -80, .8, .25); b = move(b, np.array([[1., 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])); yb = lambda r, y0_, y1_, dz, n=24: move(cyl(r, y0_, y1_, n=n), on((hx, 0, hz + dz), Y3))
    cut_ = [yb(.5, 94, 97, d) for d in zc.values()] + [yb(.86, 85., 95.2, d) for d in zc.values()] + [yb(W[i][0] + .05, 79, 85.02, zc[i]) for i in range(4)]
    fun = [move(rev([(0, -.05), (r_ + .45, -.05), (r_, .45), (0, .45)], 24), on((hx, y_, hz + d), n_)) for i_, d in zc.items() for y_, n_, r_ in ((80., Y3, W[i_][0] + .05), (96., -Y3, .5))]; rib_ = [box(x_, x_ + .5, 86.6 + 1.1 * k_, 87.1 + 1.1 * k_, hz + z_, hz + z_ + 3.4) for x_ in (3.8, 11.7) for z_ in (-6.2, 2.8) for k_ in range(5)]; gate = move(rev([(0, -.12), (.6, -.12), (.6, .1), (0, .1)], 20), on((4., 92.5, hz), (-1, 0, 0)))
    b = b - union(fun) - union(rib_) - gate
    S.add("ankle_socket_body", b - union(cut_) + move(box(-1.5, 1.5, 88.5, 91.6, 0, .9), np.array([[0, 0, 1., 12], [0, 1, 0, 0], [-1, 0, 0, hz], [0, 0, 0, 1]])), "plastic_white", job="socket half of the 4-way ankle connector, 3.5 mm pitch, with the nose the other half's latch snaps over", turns="knee", group="ankle", layer=4)
    S.add("ankle_socket_lock", move(box(-6.4, 6.4, 83.6, 85.8, 0, .7, .3, .08), np.array([[0, 0, -1., 4.], [0, 1, 0, 0], [1, 0, 0, hz], [0, 0, 0, 1]])) + union([move(box(-.5, .5, 82.6, 84, 0, .5, .15), np.array([[0, 0, -1., 4.], [0, 1, 0, 0], [1, 0, 0, hz + d], [0, 0, 0, 1]])) for d in zc.values()]), "plastic_yellow", job="lock bar pushed in from the side: no contact can back out", turns="knee", cut="whole", group="ankle", layer=5)
    face_ = np.array([[0, 0, 1., 12.], [0, 1, 0, 0], [-1, 0, 0, hz], [0, 0, 0, 1]]); S.add("ankle_socket_number", compose([move(text(str(i + 1), 1.7, .05), face_ @ T(-zc[i], 83.0, 0, pi)) for i in range(4)]), "ic_black", job="contact numbers 1 to 4: supply, return, signal A, signal B", turns="knee", cut="whole", group="ankle", layer=4)
    for i, d in zc.items():
        rw = W[i][0]; rb = .52 if rw > .5 else .21
        S.add("ankle_contact", yb(.84, 86., 95.1, d) - yb(.5, 90., 96, d) - (yb(rb, 83, 88.6, d)) - move(box(-.12, .12, -2, 2, 91, 97), on((hx, 0, hz + d), Y3)), "gold", job="gold flashed contact: crimped on the strands behind, sprung sleeve for a 1 mm pin in front", turns="knee", cut="whole", group="ankle", layer=4)
    # cover on the hub, and in front of it a clip that holds the cable down with the same two screws
    # the rear pair of screws makes room for a hub screw, as the shin does
    zh = LEG["hub"]["z1"]; yr = 0. if any(math.hypot(x - R_SHANK * cos(q), -4. - R_SHANK * sin(q)) < 5.95 for x in (-9.5, 9.5) for q in A["shank_screws"]) else -4.; sc = [(x, y) for x in (-9.5, 9.5) for y in (yr, yc)]; j = f(yc); near = C[j - 14:j + 15]; pipe = lambda r: jacket(near, r, 40); cz = C[j][2]; tf = 1.6
    o = box(-6.4, 6.4, -9, 21.6, zh, 78.0, 2.6, .7) + box(-12.6, 12.6, -8.6, 30.0, zh, zh + tf, 2.5, .3) + union([box(s_ * 6.3 - .5, s_ * 6.3 + .5 + .0, y - .5, y + .5, zh + 1, zh + 5.2, .2) + move(poly([(0, 0), (3.6, 0), (0, 3.6)]).extrude(.9).translate([0, 0, -.45]), np.array([[s_ * 1., 0, 0, s_ * 6.3], [0, 0, 1., y], [0, 1, 0, zh + tf - .05], [0, 0, 0, 1]])) for s_ in (-1, 1) for y in (3., 14.)])
    i_ = box(-5.2, 5.2, -7.8, 40, zh - 1, 76.8, 1.6, .5) - box(-20, 20, 20.4, 50, zh - 2, zh + tf) + box(-3.6, 3.6, 18, 40, zh + tf - .3, 90, .5); cov = o - (i_ - box(-20, 20, 21.7, 60, zh + tf, 99)) - box(-20, 20, 21.6, 31, zh + tf, 90) - union([cyl(1.35, 60, 80, x, y) for x, y in sc]) - pipe(3.77); mk = move(text("W103", 3.0, .12), T(0, 9., 77.9 + .02, -pi / 2) @ rz(0))
    S.add("ankle_cover", cov - mk - mk.translate([0, 0, .1]), "plastic_black", job="moulded cover over the bend of the ankle cable, so nothing can hook the wires as the knee swings", turns="knee", cut="hide", group="ankle", layer=7)
    S.add("ankle_cover_mark", mk, "silkscreen", job="wire number of the ankle cable, printed in the sunk letters", turns="knee", cut="hide", group="ankle", layer=7)
    win = box(-9, 9, yc - 3, yc + 3, zh + tf - .001, 90); S.add("clip_liner", (pipe(3.75) - pipe(2.96)) ^ box(-9, 9, yc - 3.4, yc + 3.4, zh, 90), "rubber_black", job="rubber lining of the clip: grips the sleeve without cutting it", turns="knee", group="ankle", layer=6)
    leg_ = union([box(min(a_, b_), max(a_, b_), yc - 3, yc + 3, zh + tf, zh + tf + .6, 1.2) for a_, b_ in ((3.2, 12.4), (-12.4, -3.2))]); strap = ((jacket(near, 4.37, 48) ^ win) + leg_) - pipe(3.76) - union([cyl(1.35, 60, 80, x, yc) for x in (-9.5, 9.5)]); S.add("cable_clip", strap, "steel_stainless", job="two-hole clip of 0.6 mm sheet: holds the ankle cable on the hub, so the pull of the shin stops here", turns="knee", cut="whole", group="ankle", layer=7)
    S.add("ankle_cover_screw", button_screw("M2.5", 6), "steel_black_oxide", [T(x, y, zh + tf + .012 + (.6 if y > 9 else 0), hand(i, 31)) for i, (x, y) in enumerate(sc)], job="M2.5 x 6 button head: two hold the cover, two hold clip and cover on the shin hub", turns="knee", cut="whole", group="ankle", layer=8)
    # lacing cord where the sleeve has not begun
    for yy, sd in ((10.5, .3),):
        j = f(yy); D = resample(C[j - 6:j + 7], .1); q = np.linspace(0, 1, 90); th = sd + 2 * pi * 3 * q; al = arclen(D)[-1] / 2 + (q - .5) * 1.5 + .06 * np.sin(7 * q); pt, tt, uu, vv = frames(D, X3); a_ = arclen(D); g_ = lambda M: np.stack([np.interp(al, a_, M[:, n]) for n in range(3)], 1); r_ = 2.52 + .02 * np.sin(5 * th); turns_ = g_(pt) + (r_ * np.cos(th))[:, None] * g_(uu) + (r_ * np.sin(th))[:, None] * g_(vv)
        e0, e1 = turns_[0], turns_[-1]; out0 = (e0 - g_(pt)[0]) / 2.5; cord = sweep(turns_, circle(.17, 7)); knot = ball(.42, 14).scale([1.1, .9, .8]).translate([float(v) for v in (e0 + e1) / 2 + out0 * .36]); tails = [tube([(e0 + e1) / 2 + out0 * .4, (e0 + e1) / 2 + out0 * 1.1 + sg * tt[0] * .7, (e0 + e1) / 2 + out0 * 1.3 + sg * tt[0] * 1.9 + Z3 * .2 * sg], .16, 7) for sg in (1, -1)]
        S.add("lacing", union([cord, knot] + tails), "glass_cord", job="lacing cord, three turns and a reef knot: keeps the four wires in one lay", turns="knee", cut="whole", group="ankle", layer=5)
    # numbers on the wires, just before the connector
    for i, P in enumerate(out):
        rw = W[i][0]; Q = part_of(P, -9.8, -6.2); a_ = jacket(resample(Q, .4), rw + .2, 18) - jacket(resample(part_of(P, -10.4, -5.6), .4), rw + .012, 18); S.add("wire_marker", a_, "heatshrink" if i != 1 else "wire_yellow", job=f"shrink sleeve that marks wire {i + 1} of W103", turns="knee", cut="whole", group="ankle", layer=5)
def zf_(d): return L.z_front - d
def rear_grow(P, r): return sweep(P, circle(r + .015, 16))


# ------------------------------------------------------------ torque gauges, drawn flat: x along the turn, y along the axis from the middle of the sleeve, z outward from it
RS = L.r_ring2 - L.c["relief"]; ZC = (L.gauge_z0 + L.gauge_z1) / 2
def gauge_foil():
    """two grids at +-45 degrees that share the middle tab: one feels the stretch of the twisted sleeve, the other its squeeze"""
    n, p, w, l = 14, .135, .07, 1.75; g = []; x = [(i - (n - 1) / 2) * p for i in range(n)]; path = []
    for i in range(n): path += [(x[i], -l / 2), (x[i], l / 2)] if i % 2 == 0 else [(x[i], l / 2), (x[i], -l / 2)]
    cs = stroke(path, w) + m3.CrossSection.batch_boolean([rect(p + w, .17).translate([(x[i] + x[i + 1]) / 2, (l / 2 + .05) * (1 if i % 2 == 0 else -1)]) for i in range(n - 1)], m3.OpType.Add); a, b = (x[0], -l / 2), (x[-1], -l / 2); out = CrossSection(); c0 = np.array([1.47, .22])
    for s in (-1, 1):
        # right grid: lines lean 45 degrees, their feet toward the lower right; left grid is its mirror image
        r = lambda q: np.array([(q[0] * cos(pi / 4) - q[1] * sin(pi / 4)) + c0[0], (q[0] * sin(pi / 4) + q[1] * cos(pi / 4)) + c0[1]]); one = cs.rotate(45).translate([float(c0[0]), float(c0[1])]); A_, B_ = r(a), r(b)
        one = one + stroke([A_, A_ + [.0, -.12], (.42, -1.35), (.2, -1.62)], .16) + stroke([B_, B_ + [.16, -.2], (2.62, -1.25), (2.1, -1.62)], .16); out = out + (one if s > 0 else one.mirror([1, 0]))
    out = out + m3.CrossSection.batch_boolean([rect(1.05, .72, .1).translate([x, -1.9]) for x in (-1.95, 0, 1.95)], m3.OpType.Add)
    marks = [poly([(-.14, 0), (.14, 0), (0, .3)]).translate([0, 2.05]).mirror([0, 1]).translate([0, 4.35]), poly([(0, -.13), (.3, 0), (0, .13)]).translate([-3.4, .22]), poly([(0, -.13), (0, .13), (-.3, 0)]).translate([3.4, .22])]; return out, m3.CrossSection.batch_boolean(marks[1:], m3.OpType.Add)
def hair(pts): return tube(pts, .04, 6, .12)
def gauges(S):
    P6 = [T(z=ZC, a=a) for a in A["gauges"]]; w = lambda s: wrap(s, RS); g = "torque"; ex = dict(group=g, explode=(0, 0, 1)); put = lambda n, s, m, job, layer=2, cut="whole", **k: S.add(n, w(s), m, P6, job=job, cut=cut, layer=layer, group=g, **k)
    foil, marks = gauge_foil(); h1, h2, h3 = .015, .045, .06
    put("gauge_glue", slab(rect(7.0, 5.0, .3), 0, h1), "glue", "strain gauge adhesive, 0.015 mm, cured under a silicone pad")
    put("gauge_carrier", slab(rect(L.c["gauge_w"], L.c["gauge_h"], .25), h1, h2), "kapton", "polyimide carrier 7.0 x 5.1 mm of the strain gauge")
    put("gauge_grid", slab(foil, h2, h3), "foil_gauge", "constantan foil: two meanders at 45 degrees to the axis, 350 ohm each; one is stretched when the sleeve twists, one is squeezed")
    put("gauge_marks", slab(marks, h2, h3), "foil_gauge", "etched arrows, set on the scribed lines of the sleeve when the gauge is glued")
    tabs = (-1.95, 0., 1.95); px = (4.3, 5.25, 6.2); py = -1.95; fx = (3.8, 4.5, 5.2)
    beads = [dome(.4, .27, .13).translate([x, -1.9, h3]) for x in tabs]; ts0, ts1 = .015, .085
    lead = [hair([(1.95, -1.9, .13), (2.5, -1.85, .24), (3.3, -1.9, .24), (3.9, -1.95, .22), (4.3, py, .17)]), hair([(0, -1.9, .13), (.45, -2.2, .2), (1.1, -2.32, .13), (3., -2.33, .13), (4.5, -2.34, .16), (4.95, -2.2, .24), (5.25, py, .17)]), hair([(-1.95, -1.9, .13), (-1.5, -2.25, .2), (-.9, -2.46, .13), (3., -2.47, .13), (5.3, -2.48, .16), (5.9, -2.25, .24), (6.2, py, .17)])]
    up = [hair([(px[0], py, .17), (4.2, -1.45, .24), (3.72, -.9, .16), (3.68, 0, .1), (3.7, 1.1, .16), (fx[0], 1.76, .2)]), hair([(px[1], py, .17), (5., -1.4, .26), (3.98, -.8, .16), (3.86, .1, .1), (3.95, 1.0, .18), (fx[1], 1.76, .2)]), hair([(px[2], py, .17), (5.9, -1.35, .28), (4.3, -.72, .18), (4.05, .2, .1), (4.3, .95, .2), (fx[2], 1.76, .2)])]
    tb = [dome(.32, .26, .12).translate([x, py, ts1 + .015]) for x in px]; fb = [dome(.2, .17, .09).translate([x, 1.76, .165]) for x in fx]; wires = union(lead + up)
    put("gauge_solder", union(beads) - wires, "solder", "three beads of solder on the tabs, no higher than 0.13 mm")
    put("hair_lead", compose(lead), "copper_enamel", "enamelled wires 0.08 mm from the tabs to the terminal strip, with slack so the sleeve can twist")
    put("terminal_strip", slab(rect(3.1, 1.2, .1).translate([5.25, -1.95]), ts0, ts1), "glass_fibre", "terminal strip: takes the pull of the wires, so none reaches the gauge")
    put("terminal_glue", slab(rect(3.0, 1.1, .1).translate([5.25, -1.95]), 0, ts0), "glue", "adhesive under the terminal strip")
    put("terminal_pads", slab(m3.CrossSection.batch_boolean([rect(.72, .95, .08).translate([x, py]) for x in px], m3.OpType.Add), ts1, ts1 + .015), "copper_bare", "three copper pads on the strip")
    put("terminal_solder", union(tb) - wires, "solder", "solder on the strip, a wire in and a wire out of each bead")
    put("jumper_lead", compose(up), "copper_enamel", "enamelled wires 0.08 mm from the strip along the edge of the web to the flex")
    # flex round the front ring of the sleeve
    y0, y1 = 1.56, 2.62; gap = rad(3.); ringf = lambda a, b, h0, h1_, y_0, y_1, n=200: sector(RS + h0, RS + h1_, a, b, ZC + y_0, ZC + y_1, n); a0, a1 = gap + pi, 3 * pi - gap; car = union([move(w(slab(rect(7.1, 5.2, .2), -.02, h2 + .003)), M) for M in P6])
    S.add("flex_glue", ringf(a0, a1, 0, .055, y0 + .05, y1 - .05) - car, "glue", job="double sided film 0.05 mm that holds the flex on the front ring of the sleeve", cut="yes", layer=2, group=g)
    # lead out: down the web on angle 0, over the lug's face, past the lug, across to the groove and back to the board
    a = A["gauge_lead"]; t_ = .1; hr = RS + .055 + t_ / 2; zl = L.z_neck0 + .2; rd_ = L.r_sp_i + .62; zk = L.z_st1 + .64; rt = L.rso + .16; wf = L.flex_w; zc_ = L.z_pcb0 - .7
    leg = [route([(hr, 0, ZC + y0 + .3), (hr, 0, zl), (rd_, 0, zl), (rd_, 0, zk), (L.rso - .15, 0, zk)], [.3, .3, .3], .1), route([(rd_ - .3, 0, zk), (rt, 0, zk), (rt, 0, zc_), (L.r_board - 1.2, 0, zc_)], [.3, .35], .1)]
    rib = lambda P, u0, u1, v0, v1: sweep(P, [(u0, v0), (u1, v0), (u1, v1), (u0, v1)], up=(0, 1., 0)); body = [rib(leg[0], -wf / 2, wf / 2, -t_ / 2, t_ / 2), move(rib(leg[1], -wf / 2, wf / 2, -t_ / 2, t_ / 2), T(a=a)), sector(rd_ - .25, L.rso - .15, -wf / 2 / 38, a + wf / 2 / 38, zk - t_ / 2, zk + t_ / 2, 12)]
    S.add("gauge_flex", union(ringf(a0, a1, .055, .055 + t_, y0, y1), body), "flex_kapton", job="W104: two-layer flexible circuit, collects the six half bridges round the sleeve and runs back in the groove of the barrel to the board", cut="yes", layer=3, group=g)
    tr = [ringf(a0 + .01, a1 - .01, .058 + t_, .073 + t_, 2.06 + .15 * i, 2.14 + .15 * i, 160) for i in range(3)]; tr += [w(slab(rect(.44, .42, .06).translate([x, 1.79]), .058 + t_, .073 + t_)).transform(M[:3, :4]) for M in P6 for x in fx]; S.add("flex_tracks_ring", compose(tr), "copper_bare", job="copper tracks and pads of the flex round the sleeve", cut="whole", layer=3, group=g)
    v = -1 if (frames(leg[1], (0, 1., 0))[3][len(leg[1]) // 2] @ X3) > 0 else 1; tk = []
    for i in range(5): u = (i - 2) * .52; tk.append(move(rib(leg[1][2:-2], u - .13, u + .13, *(sorted((v * t_ / 2, v * (t_ / 2 + .015))))), T(a=a)))
    S.add("flex_tracks_tail", compose(tk), "copper_bare", job="five tracks: supply, return, two signals and a shield between them", cut="whole", layer=3, group=g)
    rr_ = rt + t_ / 2 + .017; S.add("flex_print", move(wrap(text("W104  K35", 1.5, .012).transform(rz(pi / 2)[:3, :4]), rr_), T(z=20.5, a=a)), "silkscreen", job="wire number and drawing number, printed on the flex", cut="whole", layer=3, group=g)
    S.add("flex_stiffener", move(box(L.r_board + .25, rt - .5, -wf / 2, wf / 2, zc_ + t_ / 2, zc_ + t_ / 2 + .2, .2), T(a=a)), "glass_fibre", job="stiffener behind the end of the flex, so a finger can push it into its connector", layer=3, group=g, explode=(0, 0, -1))
    S.add("flex_solder", compose([move(w(union(fb) - wires), M) for M in P6]), "solder", job="solder of the hair wires on the pads of the flex", cut="whole", layer=3, group=g)
    cov = slab(rect(11.2, 4.1, .8).translate([1.75, -.56]), 0, .33, .12); used = union([slab(rect(7.0, 5.1, .25), 0, h3 + .003), slab(rect(3.1, 1.2, .1).translate([5.25, -1.95]), 0, ts1 + .018), wires, union(beads), union(tb), box(-9, 9, 1.4, 4, -1, .4)]); win = box(4.4, 9, -1.25, 1.25, -1, .035)
    put("gauge_silicone", cov - used - win, "rubber_grey", "silicone over grid and wires, 0.3 mm: keeps grease and moisture off 350 ohm of foil", layer=5, cut="hide")
    # connector on the rear face of the board
    r1 = L.r_board - .05; r0_ = r1 - 1.75; M = T(a=a); zb = L.z_pcb0; q = box(r0_, r1, -1.9, 1.9, zb - 1.4, zb - .08, .15, .06) - box(r0_ + .5, r1 + 1, -wf / 2 - .03, wf / 2 + .03, zc_ - .09, zc_ + .09)
    S.add("flex_connector", move(q, M), "plastic_black", job="5-way connector for the flex, soldered to the rear face of the board", layer=1, group=g, explode=(0, 0, -1), note="assumed")
    S.add("flex_connector_feet", union([move(box(r0_ - .45, r0_ + .0, (i - 2) * .52 - .12, (i - 2) * .52 + .12, zb - .16, zb - .01), M) for i in range(5)] + [move(box(r0_ - .06, r0_, (i - 2) * .52 - .12, (i - 2) * .52 + .12, zb - .7, zb - .01), M) for i in range(5)]), "copper_tinned", job="five solder feet of that connector", cut="whole", layer=1, group=g, explode=(0, 0, -1))
    S.add("flex_connector_latch", move(box(r1 - .75, r1 - .05, -1.75, 1.75, zb - 1.62, zb - 1.41, .1, .04), M), "plastic_white", job="flap that locks the flex in the connector", layer=2, group=g, explode=(0, 0, -1))


# ------------------------------------------------------------ bus cables on the back
def plug_places():
    rm = sqrt(L.R ** 2 - (L.me["bus_plug"]["wide_mm"] / 2) ** 2) - .04
    a = [T(rm * cos(p["angle"]), rm * sin(p["angle"]), sum(p["z"]) / 2, p["angle"]) for p in PORT["plug_mouth"]]
    m = np.eye(4); m[:3, 0], m[:3, 1], m[:3, 2] = (0, 1, 0), (0, 0, -1), (-1, 0, 0); b = []
    for h in PORT["bus_cable"]["hand_over"]: q = m.copy(); q[:3, 3] = h; b.append(q)
    return a, b
def on_cable(c, s, flat, lift):
    """place a flat drawing (x along the cable, y across, z outward) on the cable's straight side: flat = height of that side, lift = its sign"""
    def f(v):
        v = np.asarray(v); P, U, W, _ = c.at(s + v[:, 0]); return P + (lift * v[:, 1])[:, None] * U + (lift * (flat + v[:, 2]))[:, None] * W
    return lambda q: q.refine_to_length(.5).warp_batch(f)
def bus(S):
    A4, B4 = plug_places(); g = "bus"; ex = dict(group=g, explode=(0, -1, 0)); xcyl = lambda r, x0, x1, y, n=28: move(cyl(r, x0, x1, n=n), on((0, y, 0), X3)); xs = lambda cs, x0, x1, c=0.: move(slab(cs, x0, x1, c), np.array([[0, 0, 1., 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1]]))
    wr_ = lambda y: R16 if y < 1 else R28
    nose = poly([(-6.95, -.45), (-5.7, -1.7), (6.95, -1.7), (6.95, 1.7), (-6.6, 1.7), (-6.95, 1.35)]); big = rect(15.4, 4.9, .7)
    flip = np.diag([1., -1, -1, 1]); ribs = [box(x, x + .45, y - 2.6, y + 2.6, z, z + .5) for x in (1.6, 2.7, 3.8, 4.9) for y in (-4.4, 4.4) for z in (-2.75, 2.25)]
    body = xs(nose, -NOSE[2], .1) + xs(big, .1, BODY_X, .25) - union(ribs) - union([xcyl(r, -6.1, 4.2, y) for y, _, r in PINS]) - union([xcyl(wr_(y) + .06, 4.1, 20, y) for y, *_ in PINS])
    word = move(text("XT30", 1.5, .14), T(3.0, 0, 2.43, -pi / 2)); hook = [box(3.2, 6.1, *sorted((k * 7.71, k * 8.12)), -1.1, 1.1, .1, .08) + box(3.2, 3.8, *sorted((k * 7.5, k * 7.75)), -1.0, 1.0) for k in (1, -1)]; slot_ = [box(3.15, 3.85, *sorted((k * 7.45, k * 8)), -1.05, 1.05) for k in (1, -1)]
    body = body - union(slot_) + word + move(word, flip)
    S.add("plug_body", body, "plastic_yellow", A4, job="cable half of an XT30 (2+2) plug: the nose has one broken corner, so it goes in one way only; ribs for the fingers", layer=3, **ex)
    # raised marks on both faces: supply and return are moulded, not printed
    face = lambda x, h: union([move(m, F @ T(x, (-1 if F is flip else 1) * y, h - .02, -pi / 2)) for F in (np.eye(4), flip) for m, y in ((text("-", 2.4, .2), -5.), (text("+", 2.0, .2), 0.))])
    cap = xs(rect(14.6, 4.7, .8), BODY_X + .02, CAP_X, .35) - union([xcyl(wr_(y) + .06, 4.1, 20, y) for y, *_ in PINS]) + face(7.5, 2.35) + union([h_ + box(6.03, 6.6, *sorted((k * 7.2, k * 8.12)), -1.1, 1.1, .1, .08) for h_, k in zip(hook, (1, -1))]); S.add("plug_cap", cap, "plastic_yellow", A4, job="cap clipped on behind, covers the solder cups and snaps over the body with a hook on each side; plus and minus are moulded on it", layer=4, **ex)
    pb = xs(rect(15.5, 5., .7), 0, MALE_X, .25) - xs(rect(14.1, 3.6, .3), -1, 6.2) - union([xcyl(rp, 5, 9, y) for y, rp, _ in PINS]) - union([xcyl(r + .02, 7.0, MALE_CUP + .05, y) for y, _, r in PINS]) - union([xcyl(wr_(y) + .06, MALE_CUP, 20, y) for y, *_ in PINS]) - union(ribs[:12]) + face(8.6, 2.5)
    S.add("pin_half_body", pb, "plastic_yellow", B4, job="pin half of the XT30 (2+2) pair inside the thigh; the live side beyond it is the socket, so no finger meets 48 V", layer=3, **ex)
    def pin(rp, ro, wr): return cyl(rp, .5, 7.2, n=24, c=min(.3, rp * .4)) + cyl(ro, 7.02, MALE_CUP, n=24, c=.05) - cyl(wr + .1, 7.5, 20, n=20) - box(-ro - 1, ro + 1, 0, ro + 1, 8.0, 20)
    for nm, sel, q in (("power_pin", (0, 1), pin(1., 1.35, .76)), ("signal_pin", (2, 3), pin(.45, .68, .22))): S.add(nm, q, "gold", [M @ on((0, PINS[i][0], 0), X3) for M in B4 for i in sel], job=f"gold plated pin {2 if sel[0] == 0 else .9} mm across with a cup for the wire behind it", cut="whole", layer=3, **ex)
    def socket(r, ro, cup, wr): return cyl(ro, -5.7, cup, n=28, c=.08) - cyl(r + .01, -6, 0) - cyl(wr + .1, .9, 9, n=24) - box(-ro - 1, ro + 1, 0, ro + 1, 1.6, 9) - box(-.1, .1, -3, 3, -6, -1.5) - box(-3, 3, -.1, .1, -6, -1.5)
    for nm, sel, q in (("power_socket", (0, 1), socket(1., 1.35, 4.0, .76)), ("signal_socket", (2, 3), socket(.45, .68, 3.6, .22))): S.add(nm, q, "gold", [M @ on((0, PINS[i][0], 0), X3) for M in A4 for i in sel], job=f"gold plated spring socket, four slits, slides over the {2 if sel[0] == 0 else .9} mm pin on the board; behind it a cup for the wire", cut="whole", layer=3, **ex)
    # the cables
    lobes = [(*LAY[0], R16), (*LAY[1], R16), (*LAY[2], 2 * R28)]; hug = hull_loop(lobes, .42, 72)[0]; two = [(*LAY[0], R16), (*LAY[1], R16)]; zc = PORT["bus_cable"]["clip"][2] - .28; ym = PORT["bus_cable"]["enter"][1]; eat = []; cups = []; pads = []
    for k in (0, 1):
        M, N = A4[k], B4[k]; d = M[:3, 0]; p0 = (M @ [CAP_X, MID, 0, 1])[:3]; p9 = (N @ [MALE_X, MID, 0, 1])[:3]; sx = -1 if k == 0 else 1; c0 = p0 + d * 1.6; c1 = p0 + d * 6.6; c1[2] = zc; x2 = sx * 8.5; nm = f"W10{k + 1}"
        C = route([p0, c0, c1, (x2, ym + .3, zc), (p9[0], ym + .3, p9[2]), p9], [8., 7., 8.3, 8.3], .4); c = Flat(C, M[:3, 1], (0, 0, -1.), 24, arclen(C)[-1] - 4); n = c.len; up = np.interp(np.arange(0, n, .1), c.s, C[:, 2]); s_end = float(np.arange(0, n, .1)[np.argmax((up > 12.5) & (np.arange(0, n, .1) > 15))])       # the braid ends here, inside the beam
        sc_ = float(np.interp(-SQ["clamp_y"], -C[:int(len(C) * .6), 1], c.s[:int(len(C) * .6)])); s_lab = (sc_ + 4.8, sc_ + 10.4)
        def way(yp, lay):
            q = np.linspace(0, n, int(n / .4)); g_ = np.minimum(smooth(q / 5.2), smooth((n - q) / 5.6)); x = np.full(len(q), lay[0]); y = np.full(len(q), lay[1])
            x = (yp - MID) + (x - (yp - MID)) * g_; y = y * np.minimum(smooth(q / 2.7), smooth((n - q) / 2.9)) * (1 + .4 * np.sin(pi * g_)); P, U, V, _ = c.at(q); return P + x[:, None] * U + y[:, None] * V
        jac = []; pair = twisted_pair(flat_loop(c, way(4.6, LAY[2]), s_end + 2.4, n - 6.6), c.U[0], c.U[-1], R28)
        for kind, yp, lay, rw, mat, tw, ns, ds, jb in (("return", -5., LAY[0], R16, "wire_black", None, 19, .29, "return of the 48 V bus, 16 AWG silicone wire"), ("supply", 0., LAY[1], R16, "wire_red", None, 19, .29, "48 V bus, 16 AWG silicone wire"), ("can_high", 3.6, LAY[2], R28, "wire_white", pi, 7, .127, "bus signal high, 28 AWG PTFE, twisted with its partner"), ("can_low", 5.6, LAY[2], R28, "wire_blue", 0., 7, .127, "bus signal low, 28 AWG PTFE, twisted with its partner")):
            I = way(yp, lay) if tw is None else pair[0 if tw else 1]; a_, b_ = (M @ [1.2, yp, 0, 1])[:3], (N @ [7.6, yp, 0, 1])[:3]
            P = np.vstack([np.linspace(a_, I[0], 8)[:-1], I, np.linspace(I[-1], b_, 8)[1:]]); st = 3.3; J = resample(part_of(P, st, -st), .5); body = jacket(J, rw, 14 if rw > 1 else 9); jac.append(sweep(J, circle(rw + .015, 14 if rw > 1 else 9))); S.add(f"bus_{kind}", body, mat, job=f"{nm}: {jb}", cut="whole", layer=4, **ex)
            e = [strands(resample(part_of(P, 0, st), .5), ns, ds), strands(resample(part_of(P, -st), .5), ns, ds)]; S.add("bus_strands", compose(e), "copper_tinned", job=f"{nm}: tinned strands in the solder cups at both ends", cut="whole", layer=4, **ex); cups += [(M, yp, e[0], rw, 1.0, 3.9 if rw > 1 else 3.5), (N, yp, e[1], rw, 7.55, MALE_CUP - .1)]
        near = union(jac)
        for sd, w_ in ((1, "one way"), (-1, "the other way")): S.add("bus_braid", braid(c, lobes, 5.0, s_end, N=14, pitch=17., width=.7, side=sd), "braid_black", job=f"{nm}: polyester braid, its 14 yarns of three filaments that run {w_}, each over one and under one", cut="whole", layer=5, **ex)
        end = c.shell(hull_loop(lobes, .72, 72)[0], s_end - 4.2, s_end + 1.0, .4, lambda x: 1.0 - .1 * smooth((x - .84) / .16)); S.add("braid_end_sleeve", end - c.shell(hug, s_end - 5, s_end - .05, .4) - near, "heatshrink", job=f"{nm}: shrink sleeve that catches the cut end of the braid", cut="whole", layer=6, **ex)
        # boots
        for Q, s0, sg, lb, gr in ((M, 0., 1, lobes, .42), (N, n, -1, lobes, .04)):
            rr = []; top = 5.9 if sg > 0 else 6.0; e_ = 5.2 if sg > 0 else 5.6; y_ = 2.7 if sg > 0 else 2.9
            for x in np.linspace(0, top, 40):
                g_ = smooth(x / e_); u = x / top; w_ = min(1., x / e_); ry = LAY[2][1] * smooth(x / y_) * (1 + .4 * sin(pi * g_)); at_ = lambda p_, l_: (p_ - MID) + (l_ - (p_ - MID)) * g_; wires_ = [(at_(-5., LAY[0][0]), 0, R16), (at_(0., LAY[1][0]), 0, R16)] + [(at_(4.6, 0) + k_ * (1 - .57 * g_) * sqrt(1 + (36 * w_ * (1 - w_) / e_) ** 2), ry, R28) for k_ in (-1, 1)]
                rib_ = -.32 if (x % 1.3) > .7 and .5 < x < top - .4 else 0; P, U, V, _ = c.at(np.array([s0 + sg * (x + .03)])); l = aligned(wires_, .62 + .22 * g_ + (.42 if sg > 0 else 0) * smooth((x - 3.6) / 1.2) * (1 if x > 3.6 else 0) + rib_ - .3 * smooth((u - .93) / .07)); rr.append(P[0] + l[:, :1] * U[0] + l[:, 1:] * V[0])
            b = loft(rr if sg > 0 else rr[::-1]) - near
            if sg > 0: b = b - c.shell(hug, 4.9, 12, .4)
            S.add("bus_boot", b, "rubber_black", job=f"{nm}: rubber boot, spreads the bend so that no wire breaks at its solder cup", layer=5, **ex)
        # label: white print on black shrink sleeve, on the side a hand sees first
        S.add("bus_label_sleeve", c.shell(hull_loop(lobes, .66, 72)[0], *s_lab, .4) - c.shell(hug, s_lab[0] - 1, s_lab[1] + 1, .4), "heatshrink", job=f"shrink sleeve that carries the wire number {nm}", cut="whole", layer=6, **ex)
        t = text(nm, 1.9, .03); S.add("bus_label_print", on_cable(c, sum(s_lab) / 2, R16 + .66, -1)(t), "silkscreen", job=f"wire number {nm}, printed white", cut="whole", layer=6, **ex)
        # ties inside the beam: one round the wires, one that keeps the spare loop of the signal pair
        P, U, V, tt = c.at(np.array([s_end + 5.1, n - 9.1]))
        for q in range(2):
            m = c.frame([s_end + 5.1, n - 9.1][q]); held = lobes + [(k_ * 2.35, 2.45, .87) for k_ in (-1, 1)]; lp = hull_loop(held, .03, 48)[0]; lo = hull_loop(held, .8, 48)[0]; ringt = poly(lo).extrude(2.2) - poly(lp).extrude(4).translate([0, 0, -1]); head = rbox(3.4, 2.6, 2.6, .25).translate([0, -R16 - 1.75, -.2]) + box(-.5, .4, -R16 - 5.2, -R16 - 1.6, .1, 2.1, .2); S.add("bus_tie", move(ringt.translate([0, 0, -1.1]) + head.translate([0, 0, -1.1]), m) - near, "plastic_black", job=f"{nm}: nylon tie 2.2 mm wide, holds the wires together and the spare length of the signal pair flat on them", cut="whole", layer=6, **ex)
        eat.append(c.shell(hull_loop(lobes, .84, 72)[0], sc_ - 7, sc_ + 7, .5)); pads.append(c.shell(hull_loop(lobes, .83, 72)[0], sc_ - 7, sc_ + 7, .5) - c.shell(hug, sc_ - 7.5, sc_ + 7.5, .5)); S._loops = getattr(S, "_loops", []) + [c]
    for Q, yp, e, rw, u0, u1 in cups:
        r = .85 if rw > 1 else .31; q = move(cyl(r, u0, u1, n=20), Q @ on((0, yp, 0), X3)) - e
        if q.volume() > .01: S.add("cup_solder", q, "solder", job="solder that fills the cup round the strands", cut="whole", layer=4, **ex)
    # the clamp that both cables share
    x0, x1 = -22.6, 19.6; y = SQ["clamp_y"]; bar = box(x0, x1, y - 3, y + 3, -.6, 5.97, 1.5, .4); hole = [cyl(1.6, -2, 9, 0, y), rev([(0, -1), (3.1, -1), (3.1, 0.), (1.6, 1.5), (0, 1.5)], 40).translate([0, y, 0])]; pock = [box(x, x + 5.4, y - 1.9, y + 1.9, 1.2, 7, .5) for x in (-8.6, 3.2)] + [box(x, x + .5, y - 5, y + 5, -1, -.35) for x in (-20., -18.5, -17., 14., 15.5, 17.)]
    S.add("clamp_pad", [(q ^ box(-40, 40, y - 2.6, y + 2.6, -2, 5.97)) for q in pads], "rubber_grey", job="rubber lining 0.4 mm in the clamp: holds the braid without biting it", layer=6, **ex)
    hook_ = box(-26.9, -22.2, y - 1.5, y + 1.5, 1.0, 4.3, .8, .3) - sweep(ground_path()[0], circle(.77, 18)) - sweep(ground_path()[0], [(-.4, 0), (.4, 0), (.4, 5), (-.4, 5)], up=(1, 0, 0)).scale([1, 1, 1]); S.add("cable_clamp", bar + hook_ - union(eat) - union(hole) - union(pock), "plastic_black", job="moulded bar that presses both bus cables on the thigh, so no pull of the leg reaches the plugs", layer=6, **ex)
    S.add("cable_clamp_screw", csk_screw("M3", 10), "steel_black_oxide", [T(0, y, -.28, hand(0, 32)) @ rx(pi)], job="M3 x 10 flat head, into the thread insert in the side wall of the thigh", cut="whole", layer=7, **ex)
def flat_loop(c, way_, s0, s1):
    """middle line of the signal pair with its spare length: one long flat loop lying on the two thick wires between s0 and s1, held under both ties. Numbers are (along, across, up) in the cable."""
    R = 2.35; a, b = s0 + R + .3, s1 - R - .3; m = (a + b) / 2; lo, hi, top = LAY[2][1], 2.42, 3.55; arc = lambda o, q0, q1: [(o + R * cos(q), R * sin(q), hi + (top - hi) * cos(q) ** 2) for q in np.linspace(q0, q1, 7)]
    K = [(s0 - 2.2, 0, lo), (s0 - .6, 0, lo), (a - .6, .15, lo), (m - .9, .9, lo + .35), (m + 1.6, 2.1, hi)] + arc(b, pi / 2, -pi / 2) + [(m, -R, hi)] + arc(a, 1.5 * pi, pi / 2)[:-1] + [(a + .7, R * .97, hi + .3), (m - .2, 1.35, hi + 1.72), (m + 1.8, .35, hi + .9), (b - .2, 0, lo + .02), (s1 + .6, 0, lo), (s1 + 2.2, 0, lo)]
    K = spline(K, .3); P, U, V, _ = c.at(K[:, 0]); mid_ = P + K[:, 1:2] * U + K[:, 2:] * V; q = np.linspace(0, c.len, len(way_)); return resample(np.vstack([way_[q < K[0, 0] - .2], mid_, way_[q > K[-1, 0] + .2]]), .4)
def twisted_pair(C, u0, u1, r, spread=1.0, pitch=10.5, e0=5.2, e1=5.6):
    """two wires of radius r round their middle line; at both ends they open to 2 x spread along u0 and u1"""
    P, t, U, W = frames(C, u0); s = arclen(P); n = s[-1]; turn = math.atan2(np.array(u1) @ W[-1], np.array(u1) @ U[-1]); full = turn + 2 * pi * round((n - e0 - e1) / pitch); q = full * np.clip((s - e0) / (n - e0 - e1), 0, 1); g = np.minimum(smooth(s / e0), smooth((n - s) / e1)); rr = spread + (r * 1.03 - spread) * g
    return [P + (k * rr)[:, None] * (np.cos(q)[:, None] * U + np.sin(q)[:, None] * W) for k in (-1, 1)]


def ground_path():
    """middle line of the earth wire W105, and the two points it ties together"""
    a = rad(207); d = np.array([-cos(pi / 6), -.5, 0]); h = np.array([27.6 * cos(a), 27.6 * sin(a), 0]) + d * 5.4; q = np.array([-18.9, -66., 0]); u = np.array([-.66, .75, 0]); u /= np.linalg.norm(u); zb = 3.68      # the lug's hole and the door's screw, agreed with motor_housing and thigh
    return route([h - d * 1.4 + Z3 * .53, h + d * 1.6 + Z3 * .53, h + d * 4.0 + Z3 * .16, (-32.9, -24.5, .1), (-27.6, -44, 1.3), (-25.3, -55.6, 2.5), tuple(q + u * 8.6 + Z3 * zb), tuple(q + u * 3.5 + Z3 * zb)], [3., 3.5, 12., 14., 9., 5.], .4), h, d, q, u, zb
def ground(S):
    """W105: ties the housing of the actuator to the thigh, because grease and anodise carry no current"""
    g = "ground"; ex = dict(group=g, explode=(-.4, -.6, -1)); P, h, d, q, u, zb = ground_path(); r = .75; st0, st1 = 3.0, 3.25
    J = resample(part_of(P, st0, -st1), .5); mk = sweep(J, circle(r, 24)); stripe = [sweep(J, [(.76 * cos(t + w), .76 * sin(t + w)) for t in np.linspace(-.5, .5, 7)] + [(.66 * cos(t + w), .66 * sin(t + w)) for t in np.linspace(.5, -.5, 7)]) ^ mk for w in (.4, .4 + pi)]
    S.add("ground_wire", mk - union(stripe), "paint_green", job="W105: green and yellow earth wire, 20 AWG, from the lug on the actuator's cover to the thigh", cut="whole", layer=5, **ex); S.add("ground_wire_stripe", union(stripe), "wire_yellow", job="yellow stripes in the insulation of the earth wire", cut="whole", layer=5, **ex)
    e0, e1 = strands(resample(part_of(P, 0, st0), .4), 19, .18), strands(resample(part_of(P, -st1), .4), 19, .18); S.add("ground_strands", compose([e0, e1]), "copper_tinned", job="tinned strands at both ends of the earth wire", cut="whole", layer=5, **ex)
    S.add("ground_solder", move(dome(1.35, .95, .95), T(*h[:2], L.z_cov0, math.atan2(d[1], d[0])) @ rx(pi)) - e0 - mk, "solder", job="solder that joins the strands to the housing's lug", cut="whole", layer=5, **ex)
    A_ = T(*q[:2], 0, math.atan2(u[1], u[0])); b = lambda r_, x0, x1: move(cyl(r_, x0, x1, n=28), on((0, 0, zb), X3)); lug = union([ring(1.36, 2.3, 4.4, 4.8, 48), box(1.9, 3.3, -1.2, 1.2, 4.4, 4.8) - cyl(1.7, 4, 5), Manifold.hull(box(2.9, 3.3, -1.2, 1.2, 4.4, 4.8) + b(1.1, 3.9, 4.0)) - box(0, 9, -.8, .8, 2, 4.38), b(1.1, 3.9, 6.6)]) - b(.47, 3.5, 9) - move(rbox(1.0, .9, 1., .2), T(5.2, 0, zb + .86))
    S.add("ground_ring_lug", move(lug, A_), "copper_tinned", job="ring lug crimped on the strands, under a door screw of the thigh: the earth path of the actuator", cut="whole", layer=6, **ex)
    S.add("ground_lug_sleeve", jacket(np.array([q + u * x + Z3 * zb for x in np.linspace(4.6, 7.6, 8)]), 1.28, 20) - move(b(1.115, 0, 6.62), A_) - sweep(resample(part_of(P, -8, -.2), .5), circle(r + .012, 24)), "heatshrink", job="shrink sleeve over crimp and wire", cut="whole", layer=6, **ex)


def build(S, L_):
    tube_and_target(S); ankle(S); gauges(S); bus(S); ground(S)
