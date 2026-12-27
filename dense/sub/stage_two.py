"""Second planetary stage: 26-38-103 teeth, module 0.6, face 8 mm, three planets, 140 N.m at the knee.
Teeth come from cad/teeth.py (true involutes, true root curves), planes and radii from lay.py. The hub of carrier 2 follows the output side: insert bores, dowel holes, a smooth centring bore."""
from kit import *
import teeth
G, RR = L.g2, L.r2; MOD, ZS, ZP, ZR, AX, FACE = G["m_mm"], G["z_sun"], G["z_planet"], G["z_ring"], G["centre_mm"], G["face_mm"]
PH, POSTS = list(L.ph2), A["posts"]; NPL = len(PH)                      # A["planets"] is stage one's in a design where the two stages differ
PSI = [teeth.mesh_planet(L.th_sun2, a, ZS, ZP) for a in PH]; TH_RING = teeth.mesh_ring(PSI[0], PH[0], ZP, ZR)
# ---- small sizes of our own, each with its reason (assumed unless a name of lay.py stands in it)
TIP_C = .18          # tip chamfer at the tooth ends, so the sharp hardened corner does not chip
END_R = .035         # flanks fall back this much at the ends: a tilted planet does not cut with its edge
NEEDLE_N = int(pi / math.asin(L.nd2 / (2 * L.pin2 + L.nd2)))     # 23: the full loose set the design counts on, one row (parts.csv K37)
NEEDLE_L = FACE - .4 # as in cad/parts.py
NEEDLE_END = .22     # rounded ends, so no needle digs into its washer
PIN_CROSS = .6       # radius of the two grease holes through the pin wall
FIL_POST = .4        # corner radius of the planet windows
SHIM_T = .05         # one shim; two make the 0.10 that stage two is set with
ENGR = .06           # depth of laser marks
WASHER_R = min(RR["pf"] - .2, L.pin2 + L.nd2 + 1.3) - .3      # 0.3 less than cad/parts.py: its edge clears the housing's step when the carrier turns (spin test)
BALL_R = 1.0         # 2 mm ball that shuts the filling hole of a pin
OIL_G = .10          # depth of oil grooves in the washers, a third of their thickness
z_mid = (L.z_p20 + L.z_p21) / 2


# ------------------------------------------------------------ solids through sections
def prism(loops):
    """closed solid through loops (k, n, 3) stacked along +z, ends triangulated: any outline, not only star shaped ones"""
    P = np.asarray(loops, float); k, n = P.shape[:2]; i = np.arange(n); j = (i + 1) % n; F = []
    for a in range(k - 1): b = a + 1; F += [np.stack([a * n + i, a * n + j, b * n + j], 1), np.stack([a * n + i, b * n + j, b * n + i], 1)]
    F += [m3.triangulate([P[0][:, :2]])[:, ::-1], m3.triangulate([P[-1][:, :2]]) + (k - 1) * n]; return solid(P.reshape(-1, 3), np.vstack(F))
def at_z(p, z): return np.c_[p, np.full(len(p), z)]
def pol(R, t): return np.c_[np.asarray(R) * np.cos(t), np.asarray(R) * np.sin(t)]
def _five(q, n=5): q = np.asarray(q, float); s = np.linspace(0, len(q) - 1, n); return np.c_[np.interp(s, np.arange(len(q)), q[:, 0]), np.interp(s, np.arange(len(q)), q[:, 1])]
def out_half(z, x, ra, thin=.02, n=6): fil, fl, _ = teeth.external_half(MOD, z, x, ra, thin, n=n); return np.vstack([_five(fil), fl])             # (R, angle) root to tip
def out_gear(z, x, ra, thin=.02, n=6):
    """outline of an outside gear, tooth 0 on +x; always the same number of points, so sections can be joined"""
    h = out_half(z, x, ra, thin, n); p = 2 * pi / z; one = np.vstack([np.c_[h[:, 0], -h[:, 1]], [[ra, 0.]], h[::-1], [[h[0, 0], p / 2]]]); return np.vstack([pol(one[:, 0], one[:, 1] + p * i) for i in range(z)])
def in_half(ra, thin=.02, n=6): arc, fl, thc = teeth.ring_half(MOD, ZR, G["x_ring"], ra, RR["rf"], thin, n=n); return np.vstack([np.c_[np.hypot(*arc.T), np.arctan2(arc[:, 1], arc[:, 0])], fl[1:]])     # (R, angle) of a space, root to tip
def in_gear(ra, thin=.02, n=6):
    h = in_half(ra, thin, n); p = 2 * pi / ZR; one = np.vstack([np.c_[h[::-1, 0], -h[::-1, 1]], h, [[ra, p / 2]]]); return np.vstack([pol(one[:, 0], one[:, 1] + p * i) for i in range(ZR)])
def skin(P, N, t, t0=.001):
    """thin closed film on a surface given as a grid of points (u, v, 3) with normals; t: thickness grid"""
    P, N, t = np.asarray(P, float), np.asarray(N, float), np.asarray(t, float); u, v = P.shape[:2]; a = (P + N * t0).reshape(-1, 3); b = (P + N * np.maximum(t, t0 + .0015)[..., None]).reshape(-1, 3); I = np.arange(u * v).reshape(u, v); m = u * v; F = []
    q = np.stack([I[:-1, :-1], I[1:, :-1], I[1:, 1:], I[:-1, 1:]], -1).reshape(-1, 4); F += [q[:, [0, 2, 1]], q[:, [0, 3, 2]], q[:, [0, 1, 2]] + m, q[:, [0, 2, 3]] + m]
    e = np.r_[I[:, 0], I[-1, 1:], I[::-1, -1][1:], I[0, ::-1][1:-1]]; f = np.roll(e, -1); F += [np.stack([e, f, f + m], 1), np.stack([e, f + m, e + m], 1)]; return solid(np.vstack([a, b]), np.vstack(F))
def arc_text(s, h, depth, r, a, spacing=0.):
    """letters on a circle, tops outward, read from +z, middle of the word on angle a, standing on z = 0"""
    q = text(s, h, depth, spacing=spacing).refine_to_length(.35)
    def f(v): v = np.asarray(v); w = a - v[:, 0] / r; d = r + v[:, 1]; return np.stack([d * np.cos(w), d * np.sin(w), v[:, 2]], 1)
    return q.warp_batch(f)
def flip(s, z): """turn a drawing made for +z so that it is read from -z, its foot on plane z""" ; return move(s, T(z=z) @ rx(pi))
def hull(*s): return m3.Manifold.batch_hull(list(s))
def arc_slot(r, q, h, a, z0, z1, c=.4, n=5):
    """curved slot along radius r, cutter radius q with a corner radius c, half angle h round angle a"""
    P = [move(cyl(q, z0, z1, c=c, n=28), polar(r, a + d)) for d in np.linspace(-h, h, n)]; return union([hull(x, y) for x, y in zip(P, P[1:])])
def bead(P, r, scale, squash=1., n=12, up=None): return sweep(np.asarray(P, float), [(r * cos(q), r * squash * sin(q)) for q in around(n)], up=up, scale=scale)
def swell(n, seed, lo=.55, ends=.12):
    """smooth uneven thickness along a bead of grease, thin at both ends"""
    g = np.random.default_rng(seed); s = np.linspace(0, 1, n); w = 1 + sum(g.uniform(-.24, .24) / k ** .5 * np.sin(2 * pi * k * s + g.uniform(0, 6.3)) for k in (1, 2, 3)); e = np.clip(np.minimum(s, 1 - s) * 6, 0, 1); return np.maximum(ends, np.clip(w, lo, 1.5) * np.sqrt(np.clip(1 - (1 - e) ** 2, 0, 1)))
def blob(C, R, edge=.14, soft=1.25):
    """wet lump: balls of radius R at C that run into one smooth skin; the field falls evenly from the middle out, so the skin has no dimples"""
    C = np.asarray(C, float); R = np.asarray(R, float); lo = (C - R[:, None] * 1.9).min(0); hi = (C + R[:, None] * 1.9).max(0); k = soft / R ** 2
    def f(x, y, z): d = C - (x, y, z); q = math.log(max(1e-30, float(np.exp(soft - k * np.einsum("ij,ij->i", d, d)).sum()))) / soft; return 1 - sqrt(max(0., 1 - q))
    return Manifold.level_set(f, [*lo, *hi], edge, 0., .004)


# ------------------------------------------------------------ gears
def planet_body():
    x = G["x_planet"]; ra = RR["pa"]; f = lambda c, e, z: at_z(out_gear(ZP, x, ra - c, .02 + e), z)
    b = prism([f(TIP_C, END_R, 0), f(0, .012, TIP_C), f(0, 0, 1.1), f(0, 0, FACE - 1.1), f(0, .012, FACE - TIP_C), f(TIP_C, END_R, FACE)])
    rb = L.pin2 + L.nd2 + .01; w0, w1 = L.pin2 + L.nd2 + 1.38, RR["pf"] - .16                                          # web recess outside the washer's track
    b -= rev([(0, -1), (rb + .2, -1), (rb + .2, 0), (rb, .2), (rb, FACE - .2), (rb + .2, FACE), (rb + .2, FACE + 1), (0, FACE + 1)], 96)
    return (b - (ring(w0, w1, -1, .16, 96) + ring(w0, w1, FACE - .16, FACE + 1, 96)), (w0, w1)) if w1 - w0 > .45 else (b, None)

def sun_body():
    x = G["x_sun"]; ra = RR["sa"]; z0, z1, zs = L.z_c1f0, L.z_p21 + .2, L.z_c1f1; f = lambda r, e, z: at_z(out_gear(ZS, x, r, .02 + e), z); rp, rg = L.r_plug, L.r_plug - .22
    b = prism([f(rp - .2, .03, z0), f(rp, 0, z0 + .25), f(rp, 0, zs - .34), f(rg, .01, zs - .26), f(rg, .01, zs), f(ra, .01, zs + 1e-3), f(ra, 0, zs + .8), f(ra, 0, z1 - 1.), f(ra, .012, z1 - TIP_C), f(ra - TIP_C, END_R, z1)])
    b2 = max(L.bore, RR["sf"] - max(1.6, 2 * MOD)); return b - rev([(0, z0 - 1), (b2 + .25, z0 - 1), (b2 + .25, z0), (b2, z0 + .25), (b2, z1 - .25), (b2 + .25, z1), (b2 + .25, z1 + 1), (0, z1 + 1)], 72), b2

def ring_body():
    c = L.c; rn = max(L.r_ring2 - c["neck_t"], RR["rf"] + .12); sl = L.r_ring2 - c["relief"]; ro = L.r_ring2 - .01; rk = min(rn - .1, RR["rf"]); z0, zn0, zn1, z1 = L.z_r20, L.z_neck0, L.z_neck1, L.z_r21; zg = L.gauge_z1 + .1; q = .28
    o = [(rk + .2, z0), (sl - .2, z0), (sl, z0 + .2), (sl, zg), (ro, zg + .06)]
    o += [(ro, z1 - .3), (ro - .15, z1), (RR["ra"] - .4, z1), (RR["ra"] - .4, zn1)]
    o += [(rn - q + q * sin(t), zn1 - q + q * cos(t)) for t in np.linspace(0, pi / 2, 5)] + [(rn - q + q * cos(t), zn0 + q - q * sin(t)) for t in np.linspace(0, pi / 2, 5)] + [(rk, zn0), (rk, z0 + .2)]
    b = rev(o, 240)
    w = 2 * pi * L.r_ring2 / 12 * c["neck_open"]; win = slab(rect(c["neck_l"] - .5, w, .4, 6), -3, 3)
    b -= union([move(win, radial(L.r_ring2, a + pi / 12, (zn0 + zn1) / 2) @ rz(pi / 2) if False else on((L.r_ring2 * cos(a + pi / 12), L.r_ring2 * sin(a + pi / 12), (zn0 + zn1) / 2), (cos(a + pi / 12), sin(a + pi / 12), 0)) @ rz(_spin(a + pi / 12))) for a in A["webs"]])
    fr = .45; h = 2.49; lug = [(rn + .3, h + fr)] + [(sl + fr - fr * cos(t), h + fr - fr * sin(t)) for t in np.linspace(0, pi / 2, 7)] + [(L.r_lug_o - .2, h), (L.r_lug_o, h - .2)]; lug = poly(lug + [(x, -y) for x, y in lug[::-1]])
    b += copies(slab(lug, z0, zn0, .12), [T(a=a) for a in A["lugs"]])
    f = lambda r, e, z: at_z(in_gear(r, .02 + e), z); ra = RR["ra"]
    cut = prism([f(ra + TIP_C + .3, END_R, zn1 - .3), f(ra + TIP_C, END_R, zn1), f(ra, .012, zn1 + TIP_C), f(ra, 0, zn1 + 1.1), f(ra, 0, z1 - 1.1), f(ra, .012, z1 - TIP_C), f(ra + TIP_C, END_R, z1), f(ra + TIP_C + .3, END_R, z1 + .3)])
    b -= move(cut, T(a=TH_RING))
    b -= copies(slab(rect(1.3, 7., .5), z0 + 1.0, z0 + 1.75).translate([rk, 0, 0]), [T(a=a) for a in A["lugs"][1::2]])            # notches for the legs of a puller
    return b, rn, rk, sl
def _spin(a):
    """turn that puts local x of on(.., radial) along z"""
    d = np.array([cos(a), sin(a), 0.]); M = on((0, 0, 0), d); return math.atan2(M[:3, 1] @ (0, 0, 1.), M[:3, 0] @ (0, 0, 1.))


# ------------------------------------------------------------ carrier
def post_loop(n=110):
    cs = (CrossSection.circle(min(L.r_c2r, L.ob_in), 240) - CrossSection.circle(AX - 1., 200) - CrossSection.circle(RR["pa"] + .6, 200).translate([AX * cos(pi / NPL), AX * sin(pi / NPL)]) - CrossSection.circle(RR["pa"] + .6, 200).translate([AX * cos(pi / NPL), -AX * sin(pi / NPL)])) ^ CrossSection([[(0, -12), (40, -12), (40, 12), (0, 12)]])
    p = max(cs.offset(-.5, m3.JoinType.Round).offset(.5, m3.JoinType.Round, quality=48).to_polygons(), key=len); p = np.vstack([p, p[:1]]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; u = np.linspace(0, s[-1], n + 1)[:-1]
    q = np.c_[np.interp(u, s, p[:, 0]), np.interp(u, s, p[:, 1])]; d = np.roll(q, -1, 0) - np.roll(q, 1, 0); d /= np.linalg.norm(d, axis=1)[:, None]; return q, np.c_[d[:, 1], -d[:, 0]]

def carrier_body():
    p2 = AX; r = L.pin2; rs = max(RR["sa"] + .45, p2 - r - 1.5); zt = L.z_hubf; zf = L.z_c2f0; zw = zf + L.pin2_in + .4; z0, z1 = L.z_c2r0, L.z_c2r1; h2, h3 = L.r_hub2, L.r_hub3; zs = 53.6
    rear = rev([(rs + .25, z0), (L.r_c2r - .4, z0), (L.r_c2r, z0 + .4), (L.r_c2r, z1 - .3), (L.r_c2r - .3, z1), (rs + .25, z1), (rs, z1 - .25), (rs, z0 + .25)], 200)
    front = rev([(h2 + .3, zf), (L.ob_in - .3, zf), (L.ob_in, zf + .3), (L.ob_in, L.z_ob0 - .15), (L.ob_in - .15, L.z_ob0), (L.obd + .12, L.z_ob0), (L.obd - .1, L.z_ob0 - .1), (L.obd - .16, L.z_ob0 + .1), (L.obd, L.z_ob0 + .45), (L.obd, zt - .4), (L.obd - .4, zt), (h3 + .3, zt), (h3, zt - .3), (h3, zs + .4), (h3 + .2, zs + .1), (h3 + .2, zw + .5), (h3 - .1, zw + .1), (h3 - .5, zw), (h2 + .2, zw), (h2, zw - .2), (h2, zf + .3)], 200)
    P, N = post_loop(); f = FIL_POST; t = np.linspace(0, pi / 2, 6); lo = [(f * (1 - sin(q)), z1 + f * (1 - cos(q))) for q in t]; hi = [(o, z1 + zf - z) for o, z in lo[::-1]]
    post = prism([at_z(P + N * o, z) for o, z in [(f, z1 - .05)] + lo + hi + [(f, zf + .05)]]); b = union([rear, front] + [move(post, T(a=a)) for a in POSTS])
    s = CAD.carrier_slot(L, 2); t = []
    if s: zsl = min(zf, zt - L.shank_depth - 1.5); t += [arc_slot(*s, a, z0 - 1, zsl) for a in POSTS] + [arc_slot(s[0], s[1] + .25, s[2], a, z0 - 1, z0 + .3, .25) for a in POSTS]
    t += [move(rev([(0, z0 - 1), (r + .3, z0 - 1), (r + .3, z0), (r, z0 + .3), (r, zf + L.pin2_in), (1.5, zf + L.pin2_in), (1.5, zt + 1), (0, zt + 1)], 96), polar(p2, a)) for a in PH]
    hole = lambda rr, d, c, tip=.0: rev([(0, zt - d - tip), (rr * (.02 if tip else 1), zt - d - tip), (rr, zt - d), (rr, zt - c), (rr + c + .3, zt + .3), (0, zt + .3)], 40)
    near = lambda a: any(math.hypot(R_SHANK * cos(a) - p2 * cos(b), R_SHANK * sin(a) - p2 * sin(b)) < r + 2.55 + .65 for b in PH); room = zt - (zf + L.pin2_in) - .65                    # a pin right behind the bore: stop 0.65 in front of it
    for a in A["shank_screws"]: d = min(6.6, room) if near(a) else 6.6; t += [move(hole(2.55, d, .3), polar(R_SHANK, a))] + ([] if near(a) and room < L.shank_depth else [move(cyl(2., zt - L.shank_depth, zt - 6.5, n=32), polar(R_SHANK, a))])
    t += []                         # inserts of the output side, and room for the screw's end
    t += [move(hole(L.me["shank_dowels"]["d_mm"] / 2, L.dowel_in, .2), polar(R_SHANK, a)) for a in A["shank_dowels"]] + [move(hole(1.25, 5., .2, .7), polar(R_SHANK, a)) for a in A["flange_screws"]]
    pocket = hull(ball(.8, 16).translate([r + 1., 0, .55]), ball(.8, 16).translate([r + 3.9, 0, .55]))                     # ball cutter, 0.25 deep, longer than the washer is wide: grease gets in
    for a in PH: t += [move(pocket, polar(p2, a, z1) @ rx(pi) @ rz(q)) for q in (pi / 2, -pi / 2, pi * .83, -pi * .83)] + [move(pocket, polar(p2, a, zf) @ rz(q)) for q in (pi / 2, -pi / 2, pi)]
    r1 = thrust_r(); t += [move(slab(rect(r1 + 1.15 - rs, TANG_W + .1, .5), z0 - 1, z0 + TANG_H + .12), polar((rs - 1 + r1 + .15) / 2, POSTS[0]))] if TANG_L else []                    # keyway for the tang of the thrust ring
    t += [move(cyl(MAG_R + .05, z1 - MAG_T - .1, z1 + 1, n=40) + cyl(.6, z0 - 1, z1, n=16), polar(MAG_AT, a)) for a in MAG_A]
    if BAL: t += [move(rev([(0, z0 - 1), (.9, z0 - 1), (.9, z0 + .5), (0, z0 + 1.)], 20), polar(L.r_c2r - 2.0, a)) for a in BAL]               # two drill points: balance
    for a in PH:                                                                                                         # stake: punch marks beside the pin
        t += [move(hull(slab(rect(.9, 1.5, .2), -1, .01), slab(rect(.12, 1.0, .05), .3, .42)), polar(p2, a, z0) @ rz(q) @ T(r + 1.0)) for q in STAKE]
    b = b - union(t); lump = rev([(r - .3, z0 + .002), (r + .4, z0 + .002), (r + .4, z0 + .5), (r + .001, z0 + .5), (r + .001, z0 + .303)], 96)
    return b + union([move(lump ^ union([sector(r - 1, r + 1, q - .1, q + .1, z0, z0 + 1) for q in STAKE]), polar(p2, a)) for a in PH]), rs
TANG_W, TANG_H = 3.0, .8                     # tang of the thrust ring
def thrust_r(): return min(L.r_c1 - .6, AX - 1.)
TANG_L = min(2.6, thrust_r() - max(RR["sa"] + .45, AX - L.pin2 - 1.5) - .9); TANG_L = TANG_L if TANG_L > .9 else 0
def free(r, a, q, wall=.65):
    """is a hole of radius q at (r, a) in the rear plate clear of pins, post pockets and the rim?"""
    s = CAD.carrier_slot(L, 2); x, y = r * cos(a), r * sin(a); ok = r + q + .7 < L.r_c2r and all(math.hypot(x - AX * cos(b), y - AX * sin(b)) > L.pin2 + q + wall for b in PH)
    return ok and (not s or all(math.hypot(x - s[0] * cos(b + d), y - s[0] * sin(b + d)) > s[1] + .25 + q + .3 for b in POSTS for d in np.linspace(-s[2], s[2], 7)))
MAG_R, MAG_T, MAG_AT = 1.5, 1.0, L.r_c2r - 2.3                                                                             # stock disc magnet 3 x 1, beside a post, under the mesh with ring 2
_d = next((d for d in np.r_[.345, np.arange(.2, pi / NPL, .01)] if free(MAG_AT, POSTS[0] - d, MAG_R + .05, L.nd2 + 1.4)), None); MAG_A = [POSTS[1] - _d, POSTS[0] - _d] if _d else []
_d = next((d for d in np.r_[.30, np.arange(.2, pi / NPL, .01)] if free(L.r_c2r - 2., POSTS[2] - d, .9) and free(L.r_c2r - 2., POSTS[2] - d - .08, .9)), None); BAL = [POSTS[2] - _d, POSTS[2] - _d - .08] if _d else []
STAKE = [pi / 4 + pi / 2 * i for i in range(4)]


def build(S, L):
    zp0, zp1 = L.z_p20, L.z_p21; at_p = [polar(AX, a, zp0) for a in PH]; P_places = [T(AX * cos(a), AX * sin(a), zp0, s) for a, s in zip(PH, PSI)]; rp, rn_ = L.pin2, L.nd2 / 2; rbore = rp + L.nd2 + .01
    down = (0, 0, -1); up = (0, 0, 1)
    # ------------------------------------------------ ring 2
    ring2, rn, rk, sl = ring_body(); rm = (rk + L.r_ring2) / 2
    marks_f = arc_text("K33  0007", 1.1, ENGR, rm, rad(75)).translate([0, 0, L.z_r21 - ENGR]); dots = [polar(rm, TH_RING + 2 * pi / ZR * k, 0) for k in (round((a - TH_RING) * ZR / 2 / pi) for a in PH)]; dot = cyl(.42, L.z_r21 - .12, L.z_r21, n=24)
    ring2 = ring2 - union(marks_f, *[move(cyl(.44, L.z_r21 - .13, L.z_r21 + 1, n=24), M) for M in dots])
    S.add("ring2", ring2, "steel_gear", job="last ring gear, 103 teeth: takes the knee's torque; its thin slotted sleeve twists and is read by the gauges, its six lugs hand the torque to the housing", explode=down, layer=2)
    S.add("ring2_laser_mark", marks_f, "steel_black_oxide", job="laser mark: part K33, serial 0007", explode=down, layer=2)
    S.add("ring2_datum_dot", dot, "paint_white", dots, job="datum dot over the tooth space that a marked planet tooth goes into", explode=down, layer=2)
    q = 2 * pi / 12 * L.c["neck_open"] / 2; web = sector(rn - .014, rn - .002, -pi / 12 + q * .5 + .02, pi / 12 - q * .5 - .02, L.z_neck0 + .3, L.z_neck1 - .3, 9)
    S.add("ring2_masked_zone", web, "steel_phosphated", [T(a=a) for a in A["webs"]], job="matt skin where stop-off paint kept the furnace's carbon out of the sleeve: the case ends here and the web stays tough", explode=down, layer=2)

    c_ = [(sl + .45 - .45 * cos(t), 2.94 - .45 * sin(t)) for t in np.linspace(.12, pi / 2 - .05, 8)]; ad = slab(poly([(x + .004, y + .004) for x, y in c_] + [(sl + .63, 2.515), (sl + .45, 2.69), (sl + .18, 2.96)]), L.z_r20 + .1, L.z_neck0 - .08)
    S.add("ring2_lug_adhesive", [ad, ad.mirror([0, 1, 0])], "threadlock_green", [T(a=a) for a in A["lugs"]], job="cured Loctite 648 squeezed out at the lug's root: it fills the play between lug and housing slot", explode=down, layer=2)

    # ------------------------------------------------ planets
    body, rec = planet_body(); tx = None
    if rec: tx = arc_text("K36  0007", .62, .05, sum(rec) / 2, pi / 2).translate([0, 0, FACE - .16 - .05]); body = body - tx
    else: print("stage_two: left out the web recess of the planet and its number, no room beside the washer")
    kt = [round((a - q) * ZP / 2 / pi) for a, q in zip(PH, PSI)]; job = "output planet, %d teeth: a third of the 140 N.m goes through each; bore ground as a needle race" % ZP if NPL == 3 else "output planet, %d teeth; bore ground as a needle race" % ZP
    dm, zm = (rec[1] - .24, FACE - .16) if rec else (RR["pf"] + .32, FACE - .1); dots_ = lambda i, q, z0, z1: union([cyl(q, z0, z1, dm, (k - i / 2) * .46, 16) for k in range(i + 1)])     # in the web recess, or sunk 0.1 into the tooth's end
    if rec: S.add("planet2", body, "steel_gear", P_places, job=job, turns="planet2", explode=up, layer=1)
    else: [S.add("planet2", body - move(dots_(i, .21, zm - .002, FACE + 1), T(a=2 * pi / ZP * kt[i])), "steel_gear", [P_places[i]], job=job, turns="planet2", explode=up, layer=1) for i in range(NPL)]
    if tx: S.add("planet2_etching", tx, "steel_black_oxide", P_places, job="etched part number K36 in the web recess, clear of the washer", turns="planet2", explode=up, layer=1)
    for i in range(NPL): S.add("planet2_match_mark", dots_(i, .2, zm + .001, zm + .015), "paint_white", [T(AX * cos(PH[i]), AX * sin(PH[i]), zp0, PSI[i] + 2 * pi / ZP * round((PH[i] - PSI[i]) * ZP / 2 / pi))], job=f"{i + 1} dot{'s' if i else ''} on the tooth that meets ring 2's datum dot: planet {i + 1} goes back where it ran in", turns="planet2", explode=up, layer=1)

    # ------------------------------------------------ needles: loose, a full ring of them, standing in grease
    nr = rn_ - .004; e = NEEDLE_END; pr = rp + rn_ + .005; prof = [(0, 0), (nr - e, 0)] + [(nr - e + e * sin(t), e - e * cos(t)) for t in (.4, .8, 1.2, pi / 2)]; prof += [(r_, NEEDLE_L - z_) for r_, z_ in prof[::-1]]
    pitch = 2 * math.asin(nr / pr) + .0004; slack = 2 * pi - NEEDLE_N * pitch; NP = []
    for i, M in enumerate(at_p):                                                                                          # loose needles share the slack unevenly, each planet in its own way
        g = np.random.default_rng(70 + i); w = g.exponential(1., NEEDLE_N); w *= slack / w.sum(); NP += [M @ polar(pr, a, (FACE - NEEDLE_L) / 2) for a in g.uniform(0, 6) + np.cumsum(pitch + w)]
    S.add("needle2", rev(prof, 24), "steel_bright", NP, job=f"loose needle roller {L.nd2:g} x {NEEDLE_L:.1f} mm with rounded ends, {NEEDLE_N} fill the ring round one pin: they carry 2.5 kN per planet at 140 N.m", turns="planet2", cut="whole", explode=up, layer=1)
    nook = ring(pr + .56, rbore - .012, .75, FACE - .75, 120); one = cyl(nr + .006, 0, FACE, n=24)
    for i in range(NPL): S.add("grease_between_needles", nook - union([move(one, np.linalg.inv(at_p[i]) @ M) for M in NP[i * NEEDLE_N:(i + 1) * NEEDLE_N]]), "oil_film", [at_p[i]], job="grease in the corners between the needles and the planet's bore", turns="planet2", explode=up, layer=1)
    wo = WASHER_R; tw = L.c["w2"]; ws = ring(rp + .05, wo, 0, tw, 96, c=.05); gr = hull(cyl(.42, -.5, OIL_G, wo + .3, 0, 12), cyl(.42, -.5, OIL_G, wo - 2.1, 0, 12)); ws -= union([move(g, T(a=a + o)) for g, o in ((gr, 0), (move(gr, T(z=tw) @ rx(pi)), pi / 6)) for a in around(6)])
    S.add("planet2_washer", ws, "steel_ground", [polar(AX, a, z) for a in PH for z in (zp0 - tw - .02, zp1 + .02)], job="hardened thrust washer 0.3 mm with six oil grooves each side: keeps planet and needles off the aluminium", turns="knee", explode=up, layer=1)

    # ------------------------------------------------ pins
    zb, zt_ = L.z_c2r0, L.z_c2f0 + L.pin2_in; h = zt_ - zb; bi = L.pinb2; gz = .45; pinp = [polar(AX, a, zb) for a in PH]
    pin = rev([(bi + .2, 0), (rp - .32, 0), (rp, .32), (rp, h - .8), (rp - .21, h), (bi + .2, h), (bi, h - .2), (bi, gz + .5), (bi + .3, gz + .5), (bi + .3, gz), (bi, gz), (bi, .2)], 96)
    zc = z_mid - zb; pin -= union([move(rev([(0, 0), (PIN_CROSS, 0), (PIN_CROSS, 6.2), (PIN_CROSS + .5, 6.6), (0, 6.6)], 24), T(z=zc) @ rz(a) @ ry(pi / 2)) for a in (0, pi)])
    S.add("pin2", pin, "steel_ground", pinp, job="hollow ground axle 13 mm of an output planet; two cross holes feed grease from its bore to the needles", turns="knee", explode=down, layer=1)
    zk = 2.9; zball = zk - sqrt(BALL_R ** 2 - .7 ** 2); pl = rev([(0, 1.0), (bi - .02, 1.0), (bi - .02, 1.5), (bi - .38, 1.6), (bi - .38, 2.0), (bi - .02, 2.1), (bi - .02, 2.6), (bi - .3, 2.8), (bi - 1.1, 2.8), (bi - 1.1, 1.9), (2.3, 1.9), (2.0, 2.2), (2.0, 3.45), (1.85, 3.6), (0, 3.6)], 72) - cyl(BALL_R, .5, zk, n=32) - cyl(.7, 0, 5, n=32) - rev([(0, .9), (1.25, .9), (1.0, 1.15), (0, 1.15)], 32)
    S.add("pin2_rear_plug", pl, "alu_turned", pinp, job="turned plug closes the pin's bore so it can hold grease; grease goes in through its middle hole", turns="knee", explode=down, layer=2)
    S.add("pin2_filling_ball", ball(BALL_R - .003, 32), "steel_bright", [M @ T(z=zball) for M in pinp], job="steel ball 2 mm pressed into the plug's hole once the pin is greased", turns="knee", cut="whole", explode=down, layer=3)
    S.add("pin2_plug_oring", sweep([((bi - .185) * cos(q), (bi - .185) * sin(q), 1.8) for q in around(48)], circle(.165, 8), close=True), "viton_brown", pinp, job="O-ring in the plug's groove keeps thin oil in the pin", turns="knee", explode=down, layer=2)
    wr = sweep([((bi + .06) * cos(q), (bi + .06) * sin(q), gz + .25) for q in np.linspace(.35, 2 * pi - .35, 60)], circle(.2, 8)); S.add("pin2_plug_ring", wr, "steel_spring", [M @ rz(hand(i, 2)) for i, M in enumerate(pinp)], job="snap ring of 0.4 mm wire in the pin's groove holds the plug against the grease", turns="knee", explode=down, layer=3)
    S.add("pin2_front_plug", rev([(0, h - 1.5), (bi - .02, h - 1.5), (bi - .02, h - .35), (bi - .2, h - .12), (bi - .7, h - .12), (bi - .7, h - .9), (0, h - .9)], 72), "alu_turned", pinp, job="pressed cup shuts the pin's blind end, behind it is the push-out hole", turns="knee", explode=down, layer=1)
    S.add("pin2_retainer", ring(rp - .2, rp - .005, h - .8, h - .005, 96) ^ rev([(rp - .195, h - .005), (rp - .003, h - .74), (rp - .003, h - .005)], 96), "threadlock_green", pinp, job="cured Loctite 638 round the pin's front end in its blind bore", turns="knee", explode=down, layer=1)

    # ------------------------------------------------ carrier 2
    car, rs = carrier_body(); s_ = CAD.carrier_slot(L, 2); mk = flip(arc_text("K40  0007", 1.2, ENGR, L.r_c2r - 1.55, -POSTS[1]), L.z_c2r0 + ENGR)
    num = [move(cyl(.32, -1, 1, n=20), radial(L.ob_in, a + (k - i / 2) * 1.1 / L.ob_in, z_mid)) ^ (cyl(L.ob_in - .004, 0, 99, n=240) - cyl(L.ob_in - .08, -1, 100, n=240)) for i, a in enumerate(POSTS) for k in range(i + 1)]; car = car - union(mk, *num)
    S.add("carrier2", car, "alu_machined", job="output carrier, one piece of 7075: rear plate, three hollow posts, front plate and bearing hub; brings three planets' torque to the flange", turns="knee", layer=0, note="hard anodised clear on paper")
    S.add("carrier2_laser_mark", mk, "steel_black_oxide", job="laser mark: part K40, serial 0007", turns="knee", layer=0)
    S.add("carrier2_post_dots", num, "steel_black_oxide", job="count dots on a carrier post: the planet with as many dots goes in before it", turns="knee", layer=0)
    if not MAG_A: print("stage_two: left out the dust magnets, no room beside the posts")
    if not BAL: print("stage_two: left out the balance drill points, no room")
    if MAG_A:
        mz = L.z_c2r1 - MAG_T - .04; magp = [polar(MAG_AT, a, mz) for a in MAG_A]
        S.add("dust_magnet", cyl(MAG_R - .03, 0, MAG_T, n=40, c=.12), "magnet_nickel", magp, job="magnet 3 x 1 mm in a pocket beside the mesh: catches wear dust before the needles do", turns="knee", cut="whole", explode=up, layer=1, note="assumed")
        S.add("dust_magnet_glue", ring(MAG_R - .028, MAG_R + .048, .02, MAG_T - .15, 40), "glue", magp, job="ring of adhesive that holds the magnet", turns="knee", explode=up, layer=1)
        g = np.random.default_rng(5); fuzz = [cyl(.62, 0, .02, n=14)]
        for n_ in range(120):                                                                                                # thickest on the rim, where the field leaves the magnet
            a, r_ = g.uniform(0, 2 * pi), MAG_R * (g.uniform(.74, .90) if n_ % 4 else .7 * sqrt(g.uniform(.05, 1))); hh = g.uniform(.12, .27) if n_ % 4 else g.uniform(.05, .11); fuzz.append(move(rev([(0, -.05), (.06, -.05), (.04, hh * .6), (.012, hh), (0, hh)], 5), polar(r_, a) @ ry(g.uniform(.0, .75) * r_ / MAG_R)) ^ cyl(3, 0, 1, n=8))
        S.add("wear_dust", union(fuzz).translate([0, 0, MAG_T + .001]), "steel_phosphated", magp, job="fine steel dust from running in, stood up along the field on the magnet", turns="knee", cut="whole", explode=up, layer=1)

    # ------------------------------------------------ sun 2 and what sits in it
    sun, b2 = sun_body(); z1 = L.z_p21 + .2; ct = .5; gf, bl = z1 - 1.25, 3.0; ww = .28; gr_ = gf - ww - bl - ct; groove = lambda z: ring(b2 - 1, b2 + .28, z - .02, z + ct + .02, 72)
    room = b2 - L.tube_ro > 2.; sun = sun - groove(gf) - groove(gr_) if room else sun; mt = arc_text("K30  0007", .8, .05, (b2 + RR["sf"]) / 2, pi / 2).translate([0, 0, z1 - .05]); sun -= mt
    S.add("sun2", sun, "steel_gear", job="second sun, 26 teeth: the rear 2 mm, tips turned down, plug into carrier 1 like a spline, the step is the stop", turns="middle", explode=down, layer=3)
    S.add("sun2_etching", mt, "steel_black_oxide", job="etched part number K30 on the sun's front face", turns="middle", explode=down, layer=3)
    spot = lambda x, y, r_: rev([(0, -.12 * r_ / .3), (r_ * .55, -.09 * r_ / .3), (r_ * .9, -.03), (r_, -.001), (0, -.001)], 18).translate([x, y, 0]); tack = union(spot(0, 0, .34), spot(.05, .36, .30), spot(-.04, -.33, .28), spot(.02, .66, .19))
    S.add("sun2_laser_tack", tack, "steel_turned", [polar((L.r_plug + RR["sf"]) / 2 + .1, a, L.z_c1f0) for a in around(3, pi / 3 + pi / ZS)], job="laser tack, four spots in a row, across the joint of sun 2 and carrier 1, behind", turns="middle", cut="whole", explode=down, layer=3)
    if not room: print("stage_two: left out the bush, wave washer and snap rings in sun 2, no room round the wire tube")
    else:
        bush = rev([(L.tube_ro + .2, 0), (b2 - .25, 0), (b2 - .02, .25), (b2 - .02, bl - .25), (b2 - .25, bl), (L.tube_ro + .2, bl)], 64) - union([ring(1, L.tube_ro + .55, .45 + k * .8, .85 + k * .8, 48) for k in range(3)])
        S.add("sun2_bush", bush.translate([0, 0, gf - ww - bl]), "cage_polyamide", job="plastic bush with three grease grooves: keeps the wire tube central and gear grease away from the encoder", turns="middle", explode=up, layer=3, note="assumed")
        wv = ring(L.tube_ro + 1.0, b2 - .12, -.05, .05, 72).refine_to_length(.5).warp_batch(lambda v: np.c_[np.asarray(v)[:, :2], np.asarray(v)[:, 2] + .085 * np.cos(3 * np.arctan2(np.asarray(v)[:, 1], np.asarray(v)[:, 0]))])
        S.add("sun2_wave_washer", wv.translate([0, 0, gf - ww / 2]), "steel_spring", job="wave washer 0.1 mm, three waves: takes the rattle out of the bush", turns="middle", explode=up, layer=4, note="assumed")
        cl = CrossSection.circle(b2 + .24, 72) - CrossSection.circle(b2 - .72, 64).translate([.16, 0]) - CrossSection([[(-9, -1.0), (0, -.55), (0, .55), (-9, 1.0)]]); eye = [(-(b2 - .95) * cos(.36), s * (b2 - .95) * sin(.36)) for s in (1, -1)]; cl = cl + CrossSection.circle(.78, 24).translate(eye[0]) + CrossSection.circle(.78, 24).translate(eye[1]) - CrossSection.circle(.4, 16).translate(eye[0]) - CrossSection.circle(.4, 16).translate(eye[1]) - CrossSection([[(-9, -.95), (0, -.5), (0, .5), (-9, .95)]])
        S.add("sun2_snap_ring", slab(cl, 0, ct, .05), "steel_spring", [T(z=gf, a=.9), T(z=gr_, a=2.6)], job="snap ring with two plier holes in the sun's bore, one on each side of the bush", turns="middle", explode=up, layer=5, note="assumed")

    # ------------------------------------------------ thrust ring and shims between the carriers
    r0, r1 = RR["sa"] + .2, thrust_r(); rt = r1 - .55 - TANG_L / 2; za, zs = L.z_c1f1 + .05, L.z_c2r0 - 2 * SHIM_T; tr = rev([(r0 + .12, za), (r1 - .12, za), (r1, za + .12), (r1, zs), (r0, zs), (r0, za + .12)], 120)
    tr = tr + move(slab(rect(TANG_L, TANG_W, .4), zs - .1, L.z_c2r0 + TANG_H - .1, 0), polar(rt, POSTS[0])) if TANG_L else tr
    gv = lambda a: [((r0 - .3 + (r1 - r0 + .6) * k) * cos(a + .32 * k), (r0 - .3 + (r1 - r0 + .6) * k) * sin(a + .32 * k), za - .3) for k in np.linspace(0, 1, 7)]
    g = np.random.default_rng(11); tr -= union([sweep(gv(a), circle(.5, 10)) for a in around(8, .2)] + [move(ball(5., 36).scale([1, .55, 1]), polar(g.uniform(r0 + 1.2, r1 - 1.), a + g.uniform(-.05, .05), za - 4.955, g.uniform(-.5, .5) + a)) for a in around(34)] + [move(ball(5., 36).scale([1, .4, 1]), polar(g.uniform(r0 + 1.5, r1 - 1.3), a, za - 4.95, a + 1.2 + g.uniform(-.4, .4))) for a in around(26, .1)])
    S.add("thrust_ring", tr, "cage_polyamide", job="thrust ring of PEEK 450G between the two carriers; eight oil grooves and scraped hollows run on carrier 1, its tang turns it with carrier 2" if TANG_L else "thrust ring of PEEK 450G between the two carriers, with oil grooves", mass=tr.volume() * 1.30 / 1000, turns="knee", explode=down, layer=2)
    sh = ring(rs + .1, r1 - .1, 0, SHIM_T - .002, 120) - move(slab(rect(TANG_L + .2, TANG_W + .2, .45), -1, 1), polar(rt, POSTS[0])); word = arc_text("0.05", 1.3, 1, (rs + r1) / 2, POSTS[1]).translate([0, 0, SHIM_T - .015]) ^ cyl(40, 0, SHIM_T - .002, n=12); sh -= word
    S.add("thrust_shim", sh, "steel_stainless", [T(z=zs + .001 + k * SHIM_T) for k in range(2)], job="shim 0.05 mm: two of them set the play between the carriers", turns="knee", explode=down, layer=1)
    S.add("thrust_shim_etching", word, "steel_black_oxide", [T(z=zs + .001 + k * SHIM_T) for k in range(2)], job="etched thickness 0.05 on the shim", turns="knee", explode=down, layer=1)

    grease(S, L, body, sun, ring2, car)


# ------------------------------------------------------------ grease, film, marking paste
def _spaces():
    """cutters: the air of one tooth space of the ring and of a planet, middle on +x, a hair off the metal"""
    h = in_half(RR["ra"], .012); a = pol(np.r_[h[::-1, 0], h[:, 0]] - .004, np.r_[-h[::-1, 1], h[:, 1]]); k = out_half(ZP, G["x_planet"], RR["pa"], .012); p = pi / ZP
    b = pol(np.r_[k[::-1, 0], k[:, 0]] + .004, np.r_[-(p - k[::-1, 1]), p - k[:, 1]]); f = lambda q: CrossSection([q]) if not CrossSection([q]).is_empty() else CrossSection([q[::-1]]); return f(a), f(b)

def flank(kind, u0=0., u1=1., n=9):
    """points and outward normals (2D) along one flank: ring space on +x, upper side; planet tooth on +x, upper side"""
    h = in_half(RR["ra"], .02, 12)[4:] if kind == "ring" else out_half(ZP, G["x_planet"], RR["pa"], .02, 12)[5:]; s = np.linspace(0, 1, len(h)); q = np.linspace(u0, u1, n); P = pol(np.interp(q, s, h[:, 0]), np.interp(q, s, h[:, 1])); d = np.gradient(P, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; N = np.c_[-d[:, 1], d[:, 0]]
    return P, N * (1 if (N[len(N) // 2, 1] > 0) == (kind != "ring") else -1)

def patch(kind, side, z0, z1, u0, u1, seed, t=.011, nu=9, nv=26):
    """a rubbed-out patch on a flank: thin film with a ragged oval edge, thinner in the middle where the teeth touched"""
    g = np.random.default_rng(seed); w = g.uniform(-.05, .05, 4); vs = np.linspace(0, 1, nv); P3, N3, TT = [], [], []
    for v in vs:
        k = max(.05, (1 - (2 * v - 1) ** 4)) ** .5; m = (u0 + u1) / 2 + w[0] * sin(7 * v + 1) * .5; hw = (u1 - u0) / 2 * k * (1 + w[1] * 2 * sin(17 * v) + w[2] * 2 * sin(31 * v + 2)); P, N = flank(kind, max(.02, m - hw), min(.98, m + hw), nu); z = z0 + (z1 - z0) * v
        P3.append(np.c_[P[:, 0], P[:, 1] * side, np.full(nu, z)]); N3.append(np.c_[N[:, 0], N[:, 1] * side, np.zeros(nu)]); e = np.sin(np.linspace(0, pi, nu)); TT.append(.003 + t * (.35 + .65 * np.abs(np.cos(np.linspace(0, pi, nu)))) * (.4 + .6 * e) * k)
    return skin(np.array(P3), np.array(N3), np.array(TT))

def pool(kind, z0, z1, seed, deep=.085, climb=.15, m=26):
    """wet film in one tooth root: a shallow pool with a hollow face that climbs the two flanks and runs out thin at both ends (0.02 to 0.12 mm)"""
    g = np.random.default_rng(seed); s = np.linspace(0, 1, m); f = MOD / .6; w = (.55 + .45 * np.sin(2 * pi * g.uniform(.8, 1.6) * s + g.uniform(0, 6)) * g.uniform(.5, 1)) * np.clip(np.minimum(s, 1 - s) * 5, 0, 1) ** .6; y = np.linspace(-.62, .62, 13) * f; R = []
    for z, k in zip(z0 + (z1 - z0) * s, w):
        x = (.012 + deep * k + (.02 + climb * k) * (np.abs(y) / (.45 * f)) ** 2.2) * f
        if kind == "ring": q = np.vstack([[RR["rf"] + .3, y[0]], [RR["rf"] + .3, y[-1]], np.c_[RR["rf"] - x, y][::-1]])
        else: q = np.vstack([[RR["pf"] - .3, y[-1]], [RR["pf"] - .3, y[0]], np.c_[RR["pf"] + x, y]])
        R.append(at_z(q, z))
    return prism(R)

def grease(S, L, planet, sun, ring2, car):
    """thin and wet: films in the roots, a few small beads, a smear where a mesh ends. Nothing thicker than about 0.3 mm."""
    zp0, zp1 = L.z_p20, L.z_p21; csr, csp = _spaces(); step = 2 * pi / ZR; ps = 2 * pi / ZP; ring_at = lambda k: T(a=TH_RING + step * k); kk = [round((a - TH_RING) / step) for a in PH]; P_ = [T(AX * cos(a), AX * sin(a), zp0, q) for a, q in zip(PH, PSI)]; Pw = [move(planet, M) for M in P_]
    J = "wet film of gear grease in a tooth root, hollow in the middle, climbing the flanks"; keep = lambda b: max(b.decompose(), key=lambda m: m.volume()); crumbs = lambda b: union([m for m in b.decompose() if m.volume() > .004] or [keep(b)]); zn, zr = L.z_neck1, L.z_r21; dn, up = (0, 0, -1), (0, 0, 1); far = lambda k: min(abs((k - c + ZR / 2) % ZR - ZR / 2) for c in kk)
    # ring roots: every one that is not in a mesh, three hands
    air = csr.extrude(zr - zn - .06).translate([0, 0, zn + .03]); g = np.random.default_rng(3); pl = [[], [], []]
    for k in range(ZR):
        if far(k) > 5 and g.uniform() < .8: pl[int(g.integers(3))].append(ring_at(k))
    films = [pool("ring", zn + a, zn + b, sd) ^ air for a, b, sd in ((.06, zr - zn - .1, 1), (.5, zr - zn - 1.4, 2), (1.9, zr - zn - .1, 3))]
    for b, p in zip(films, pl): S.add("grease_ring_root", b, "oil_film", p, job=J, explode=dn, layer=2)
    airp = csp.extrude(FACE - .1).translate([0, 0, .05]); pl = [[], []]; bd = []
    for i, a in enumerate(PH):
        k0 = round((a - PSI[i]) / ps - .5)
        for k in range(ZP):
            d = abs((k + ZP / 2) % ZP - ZP / 2); d = min(d, ZP / 2 - d)                                                    # the sun is half a turn from the ring
            if d > 3.5 and g.uniform() < .85: pl[int(g.integers(2))].append(P_[i] @ rz(ps * (k0 + .5 + k)))
            if d > 4.5 and g.uniform() < .16: bd.append(P_[i] @ rz(ps * (k0 + .5 + k)))
    filmp = [pool("planet", a, b, sd) ^ airp for a, b, sd in ((.1, FACE - .1, 5), (.9, FACE - .3, 6))]
    for b, p in zip(filmp, pl): S.add("grease_planet_root", b, "oil_film", p, job=J, turns="planet2", explode=up, layer=1)
    # small beads
    bead_ = lambda x, z, sd: blob([(x, .03, z), (x, -.06, z + .22), (x, .05, z - .3)][:1 + sd % 3], [.15, .12, .10][:1 + sd % 3], .07)
    rb = [ring_at(k) for k in range(ZR) if far(k) > 6 and g.uniform() < .17]
    for sd, z in enumerate((zn + 1.1, zr - 2.0)): S.add("grease_bead_ring", keep((bead_(RR["rf"] - .12, z, sd + 1) ^ air) - union(films)), "grease", rb[sd::2], job="small bead of grease left in a tooth root", explode=dn, layer=2)
    S.add("grease_bead_planet", keep((bead_(RR["pf"] + .12, FACE * .7, 2) ^ airp) - union(filmp)), "grease", bd, job="small bead of grease left in a tooth root", turns="planet2", explode=up, layer=1)
    # smears where the meshes end: flat, a tenth of a millimetre high
    def smear(R, a, h0, h1, m, wide, z, lo, hi, sq, seed, crop): g = np.random.default_rng(seed); w = np.sqrt(np.clip(1 - np.linspace(-1, 1, m) ** 2, .05, 1)); q = a + np.linspace(h0, h1, m) + g.uniform(-.008, .008, m); r = R + g.normal(0, wide, m) * w; return blob(np.c_[r * np.cos(q), r * np.sin(q), np.zeros(m)], lo + w * g.uniform(0, hi, m), .13, .9).scale([1, 1, sq]).translate([0, 0, z]) ^ crop
    for i, a in enumerate(PH):
        S.add("grease_smear", crumbs(smear(RR["ra"] + .6, a, -.16, .19, 40, .22, zn + .02, .14, .16, .3, 40 + i, ring(L.r_c2r + .5, RR["rf"] + .1, zn - .4, zp0 + .3, 96)) - ring2 - Pw[i]), "oil_film", job="grease the ring mesh pushed out at its rear end, wiped flat", explode=dn, layer=2)
        for z, tag in ((zp1 + .03, "front"), (zp0 - .02, "rear")): S.add("grease_smear", crumbs(smear(RR["sa"] - .45, a, -.38, .36, 30, .22, z, .14, .16, .4, 50 + 2 * i + (tag == "rear"), cyl(RR["sa"] + 1.3, z - .4, min(z + .35, L.z_c2f0 - .02) if tag == "front" else z + .3, n=96)) - sun - Pw[i]), "oil_film", job=f"grease the sun mesh pushed out at its {tag} end, wiped flat", turns="middle", explode=up, layer=1)
    # what crept to the lowest place of the still ring, in the corner behind the teeth
    rb_ = L.r_ring2 - L.c["neck_t"]; q = np.linspace(rad(58), rad(117), 110); w = swell(110, 6, .5); c = .05 * np.sin(q * 9)
    S.add("grease_slump", keep(bead(np.c_[(rb_ - .06 + c) * np.cos(q), (rb_ - .06 + c) * np.sin(q), np.full(110, zn - .03)], .36, w, 1., n=16, up=(0, 0, 1)) ^ ring(L.r_c2r + 1., rb_ - .02, L.z_neck0 + .3, zn + .4, 240) - ring2), "oil_film", job="thin wet line where grease crept to the lowest side of ring 2, in the corner behind its teeth", explode=dn, layer=2)
    w0, w1 = L.pin2 + L.nd2 + 1.38, RR["pf"] - .16
    for s, (q0, q1) in enumerate(((3.4, 4.5), (5.1, 5.75))) if w1 - w0 > .45 else ():
        q = np.linspace(q0, q1, 40); w = swell(40, 60 + s, .6); rr = w0 + .06 + .02 * np.sin(q * 7); b = bead(np.c_[rr * np.cos(q), rr * np.sin(q), np.full(40, FACE - .14)], .13, w, .8, n=12, up=(0, 0, 1)) ^ ring(w0, w1, FACE - .5, FACE - .003, 96)
        S.add("grease_washer_edge", keep(b - planet), "oil_film", P_, job="thin line of grease in the planet's web recess, wiped off by the washer", turns="planet2", explode=up, layer=1)
    P, _ = post_loop(); o = P[np.hypot(*P.T) > L.ob_in - .4]; q1 = float(np.arctan2(o[:, 1], o[:, 0]).max()); g = np.random.default_rng(9); m = 30; z = np.linspace(zp0 + .9, zp1 - 1.2, m); w = np.sqrt(np.clip(1 - np.linspace(-1, 1, m) ** 2, .05, 1))
    b = move(blob(np.c_[np.zeros(m), L.ob_in * (q1 - .045) + g.normal(0, .2, m) * w, z], .14 + w * g.uniform(0, .16, m), .13, .9).scale([.35, 1, 1]).warp_batch(lambda v: np.c_[(L.ob_in + v[:, 0]) * np.cos(v[:, 1] / L.ob_in), (L.ob_in + v[:, 0]) * np.sin(v[:, 1] / L.ob_in), v[:, 2]]), T(a=POSTS[0])) - car
    S.add("grease_on_post", keep(b), "oil_film", [T(a=a - POSTS[0]) for a in POSTS], job="smear a carrier post carries along on its leading edge", turns="knee", explode=up, layer=1)
    # film on flanks that have just left the mesh, and the paste of the contact pattern test
    film = lambda kind, side, seed: patch(kind, side, .3 if kind == "planet" else zn + .3, FACE - .3 if kind == "planet" else zr - .35, .05, .97, seed, .007)
    S.add("oil_film_ring", film("ring", 1, 1), "oil_film", [ring_at(c + k) for c in kk for k in (4, 5, 6, 7)], job="film of grease wiped thin by the last mesh", explode=dn, layer=2)
    S.add("oil_film_planet", film("planet", 1, 3), "oil_film", [M @ rz(ps * (round((a - q) / ps) + k)) for a, q, M in zip(PH, PSI, P_) for k in (4, 5, 7, -5)], job="film of grease wiped thin by the last mesh", turns="planet2", explode=up, layer=1)
    S.add("contact_paste_ring", patch("ring", -1, zn + .19 * FACE, zr - .23 * FACE, .18, .82, 7), "threadlock_blue", [ring_at(kk[0] + k) for k in (12, 13)], job="blue marking paste left from the contact pattern test: the patch sits in the middle of the ring's flank", explode=dn, layer=2)
    S.add("contact_paste_planet", patch("planet", -1, .19 * FACE, .79 * FACE, .18, .85, 8), "threadlock_blue", [P_[0] @ rz(ps * k) for k in (9, 10)], job="the same paste on the planet's flank", turns="planet2", explode=up, layer=1)
    z0, z1 = L.z_c2r0 + 3.0, L.z_c2f0 + L.pin2_in - 1.7; z = np.linspace(z0, z1, 24); ri = L.pinb2 - .004; t = .05 + .03 * np.sin(np.linspace(0, 9, 24)); t[[0, -1]] = .012
    S.add("grease_in_pin", rev([(ri, z0), (ri, z1)] + [(ri - w, zz) for zz, w in zip(z[::-1], t[::-1])], 72), "oil_film", [polar(AX, a) for a in PH], job="wet film on the pin's bore, the way grease takes to the cross holes and the needles", turns="knee", explode=dn, layer=1)
