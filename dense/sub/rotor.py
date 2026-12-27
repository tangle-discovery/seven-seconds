"""Everything that turns at motor speed, and the two 6700ZZ bearings it runs in. Owner: the rotor builder. Sizes from lay.py; the small ones of this file are named below."""
from kit import *
import kit, teeth

# ---- small sizes of this file, each with its reason (assumed where no source is named)
GLUE = .04                       # magnet glue line, AA 326 likes 0.05 or less; taken off the outside of the cup
MC = .16                         # broken edge of a ground and plated magnet
DW = .635 * (L.rbD - L.rbd)      # ball of a 6700, 1/16 inch: 11 of them on 12.5 mm give the 0.86 / 0.44 kN of its catalogue rating
N_BALL = int(pi * (L.rbD + L.rbd) / DW / 2.24)
LAND_I, LAND_O = L.rbd + .32 * (L.rbD - L.rbd), L.rbD - .32 * (L.rbD - L.rbd)          # shoulders of the two races
ROLL = "motor*0.44"              # balls and cage: (1 - DW / 12.5) / 2 of the shaft's speed
SH_T = .18                       # shield sheet
CG_T = .14                       # cage sheet
WAVE_T, WAVE_W, WAVE_N, WAVE_TURNS = .25, 1.47, 2.5, 3                     # Smalley CM15-L1: flat wire 0.25 x 1.47, 3 turns crest to crest; 5.18 free, 25 N at 2.57, 9.58 N/mm, 2.5 waves a turn (Smalley CC2013, page 23 of the file)
PROP = L.c["clip_washer_t"]        # washer between bearing and circlip: without it the ears grind on the still outer race
RUN = .30                        # what turns at motor speed keeps this from the still rings of its own bearings
SHEET = .25                      # aluminium cone behind the web
BEADS = 14                       # pressed into that cone, 0.9 deep
N_BAL = 12
FOAM = rad(7.5)                 # half width of a foam wedge: it hides behind a spoke, the holes stay clear for the puller
TILT = .22                       # degrees: no two magnets lie the same in their glue
FEET_Z = 2.7                     # the puller's feet hook this far behind the web (analysis/assembly/tool.py): nothing may stand there between r 11.4 and 21.8
RPM = "4,900 turns a minute"


class Sizes:
    """radii and counts of this file that follow the design: a remix moves them all. b.. cup outside, i.. cup bore."""
    def __init__(s, L):
        s.i = L.rri; s.b = L.rro - L.m["magnet_t_mm"]; s.boss = L.rbD + L.c["boss_wall"]                                 # boss: the still housing round the front bearing
        s.rm = (L.r_hub + s.i) / 2 + .4; s.rh = min((s.i - L.r_hub) / 2 - 2.0, s.rm * sin(pi / 8) - .9)                  # web holes, as in cad/parts.py rotor_cup
        s.gap = 2 * (pi / L.P) * (1 - L.m["magnet_arc"]) * s.b; s.rib = s.gap - .28 if s.gap > .75 else 0.               # comb rib: the rest of the gap is room for squeezed glue
        s.foot0, s.foot1 = s.i + .315, s.b + .755; s.mid = (s.foot0 + s.foot1) / 2 - .15; s.stop = s.b + .805           # comb foot, middle of its face, stop ring
        s.nq = next(k for k in (4, 3, 2, 5, 1) if L.P % k == 0); s.per = L.P // s.nq                                     # pieces of the comb, magnets in each
        s.felt = max(s.i - 2.135, L.r_cup + .7); s.dam = max(s.felt - .25, L.r_cup + .6)                                 # felt and its ring keep clear of the still cup of ring 1
        s.drill = s.rm + s.rh + .28; s.flange = min(11.5, s.rm - (s.rh - .45) - .12); s.collar = max(s.boss + .65, min(s.boss + 1.25, s.flange - .4))   # the cone's flange ends where the puller's feet begin
        s.tab = s.rm - sqrt(max(0, s.rh ** 2 - 1)) + .01; s.tabs = s.tab > s.collar + .9
        s.br = s.i - 1.585; s.ring = s.br - 1.6 > L.r_hub + 4 and L.z_web0 - FEET_Z - L.z_rot0 > 6                        # balance threads
def hush(what): print(f"rotor: left out {what}, no room")


# ------------------------------------------------------------ shapes
def sheet(Pa, Pb, ring_=False):
    """closed solid between two grids of points (k, n, 3). ring_=True: the n direction closes on itself."""
    Pa, Pb = np.asarray(Pa, float), np.asarray(Pb, float); k, n = Pa.shape[:2]; V = np.vstack([Pa.reshape(-1, 3), Pb.reshape(-1, 3)]); N = k * n; F = []
    m = n if ring_ else n - 1; j0 = np.arange(m); j1 = (j0 + 1) % n
    for i in range(k - 1): a, b, c, d = i * n + j0, i * n + j1, (i + 1) * n + j1, (i + 1) * n + j0; F += [np.stack([a, b, c], 1), np.stack([a, c, d], 1), np.stack([N + a, N + c, N + b], 1), np.stack([N + a, N + d, N + c], 1)]
    for i, s in ((0, 1), (k - 1, -1)): a, b = i * n + j0, i * n + j1; q = [np.stack([a, N + a, N + b], 1), np.stack([a, N + b, b], 1)]; F += q if s > 0 else [x[:, ::-1] for x in q]
    if not ring_:
        i0 = np.arange(k - 1)
        for j, s in ((0, -1), (n - 1, 1)): a, b = i0 * n + j, (i0 + 1) * n + j; q = [np.stack([a, N + a, N + b], 1), np.stack([a, N + b, b], 1)]; F += q if s > 0 else [x[:, ::-1] for x in q]
    return solid(V, np.vstack(F))
def pol3(r, a, z): r, a, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(a, float), np.asarray(z, float)); return np.stack([r * np.cos(a), r * np.sin(a), z], -1)
def feed(r, z0, z1, p, d):
    """a line along the axis at radius r with the thread a turning tool leaves: pitch p, depth d (d > 0 cuts outward)"""
    n = max(1, int(abs(z1 - z0) / p)); z = np.linspace(z0, z1, 2 * n + 1); return [(r + (d if i % 2 else 0), q) for i, q in enumerate(z)]
def face(z, r0, r1, p, d):
    """the same on a flat face"""
    n = max(1, int(abs(r1 - r0) / p)); r = np.linspace(r0, r1, 2 * n + 1); return [(q, z + (d if i % 2 else 0)) for i, q in enumerate(r)]
def arc(cr, cz, r, a0, a1, n=6): return [(cr + r * cos(q), cz + r * sin(q)) for q in np.linspace(rad(a0), rad(a1), n)]
def letters(s, h, depth, r, a0, z, down=False, gap=.12):
    """engraving on a flat face round the axis, letter by letter, readable from +z (or from -z with down)"""
    out = []; a = a0; sg = 1 if down else -1
    for ch in s:
        if ch == " ": a += sg * h * .45 / r; continue
        g = text(ch, h, depth); b = g.bounding_box(); w = b[3] - b[0]; a += sg * w / 2 / r
        g = move(g, rx(pi)) if down else g; out.append(move(g, T(r * cos(a), r * sin(a), z, a + (pi / 2 if down else -pi / 2)))); a += sg * (w / 2 + gap * h) / r
    return union(out)
def noise(n, seed, k=5):
    """a smooth uneven number between 0 and 1 along n points"""
    g = np.random.default_rng(seed); t = np.linspace(0, 1, n); y = sum(g.normal() / (i + 1) * np.sin(2 * pi * (i + 1) * t * .9 + g.uniform(0, 6)) for i in range(k)); return (y - y.min()) / max(1e-9, y.max() - y.min())


def cup(L, D):
    rb = L.rro - L.m["magnet_t_mm"] - GLUE; j, h = L.rbd, L.r_hub; rt = L.r_tail + .01; ri = L.rri; w0, w1 = L.z_web0, L.z_web1; c = .2
    p = [(ri + c, L.z_rot0), (rb - c, L.z_rot0), (rb, L.z_rot0 + c), (rb, L.z_rot1 - c), (rb - c, L.z_rot1), (ri + c, L.z_rot1)]
    p += feed(ri, L.z_rot1 - c, w1 + .8, .25, .012) + arc(ri - .8, w1 + .8, .8, 0, -90)[1:] + face(w1, ri - .8, h + .5, .36, -.012)[1:] + arc(h + .5, w1 + .5, .5, -90, -180)[1:]            # front of the web, blended into the sleeve
    p += [(h, L.z_hub1 - .25), (h - .25, L.z_hub1), (rt + .3, L.z_hub1), (rt, L.z_hub1 - .3), (rt, L.z_brA1), (rt + .12, L.z_brA1 - .2), (rt + .12, L.z_menc1 + .5), (rt, L.z_menc1 + .3), (rt, L.z_menc0 + .2), (rt + .2, L.z_menc0)]
    e = j - .5; p += [(e - .2, L.z_menc0), (e, L.z_menc0 + .2), (e, L.z_menc1 - .25), (e - .1, L.z_menc1 - .2), (e - .1, L.z_menc1), (j - .3, L.z_menc1), (j - .02, L.z_menc1 + .12 + .1)]                          # seat of the encoder ring, with an undercut in its corner
    g, g1 = L.z_clip0 - .05, L.z_clip0 + L.c["circlip_t"] + .05; p += [(j - .02, g), (j - .2, g), (j - .2, g1), (j - .06, g1), (j, g1 + .2), (j, L.z_brA1 + .3), (j - .08, L.z_brA1 + .5), (j - .08, L.z_brB0 - .6), (j, L.z_brB0 - .3)]      # circlip groove DIN 471, lead-in, rear seat, relief, front seat
    p += [(j, L.z_brB1 - .55), (j - .12, L.z_brB1 - .4), (j - .12, L.z_brB1), (j + .44, L.z_brB1), (j + .5, L.z_brB1 + .06), (j + .5, L.z_brB1 + RUN), (L.rbD + .4, L.z_brB1 + RUN), (L.rbD + .5, w0)]                                                                                        # grinding undercut at the shoulder
    p += face(w0, L.rbD + .6, ri - .8, .36, .012)[1:]                                                                              # behind the shoulder the web is 0.1 thinner, clear of the outer race
    p += arc(ri - .8, w0 - .8, .8, 90, 0)[1:] + feed(ri, w0 - .8, L.z_rot0 + c, .25, .012)[1:]
    b = rev(p, 192); rm, rh = D.rm, D.rh
    hole = rev([(0, w0 - .1), (rh + .25, w0 - .1), (rh + .15, w0), (rh, w0 + .15), (rh, w1 - .15), (rh + .15, w1), (rh + .25, w1 + .1), (0, w1 + .1)], 64)
    dr = [rev([(0, w1 - .75), (1.5, w1 - .75 + 1.5 * .6 * .5), (1.5, w1 + 1), (0, w1 + 1)], 32).translate([*(D.drill * np.array([cos(a), sin(a)])), 0]) for a in BAL]                                                    # 3 mm drill, 118 degrees
    return less(b, [hole.translate([rm * cos(a), rm * sin(a), 0]) for a in around(8)] + dr + [letters("K17 0007", 1.25, .2, D.drill + .55, rad(121), w1 - .07)])
BAL = [rad(22.5), rad(67.5), rad(22.5 + 180)]


def magnet(L):
    a = pi / L.P * L.m["magnet_arc"]; r0, r1 = L.rro - L.m["magnet_t_mm"], L.rro
    def loop(o, z):
        q0, q1 = a - o / r0, a - o / r1; k = .10; A0, B0 = r0 + o, r1 - o; out = [(B0, t) for t in np.linspace(-q1 + k / r1, q1 - k / r1, 9)] + [(B0 - k, q1)] + [(A0 + k, q0)] + [(A0, t) for t in np.linspace(q0 - k / r0, -q0 + k / r0, 9)] + [(A0 + k, -q0), (B0 - k, -q1)]
        return pol3([x for x, _ in out], [t for _, t in out], z)
    e = [(MC * (1 - sin(t)), MC * (1 - cos(t))) for t in np.linspace(0, pi / 2, 4)]
    return loft([loop(o, L.z_mag0 + h) for o, h in e] + [loop(o, L.z_mag1 - h) for o, h in e[::-1]])


def magnet_glue(L, D, seed):
    """film under one magnet and what came out at its two long edges, uneven"""
    a = pi / L.P * L.m["magnet_arc"]; r1 = L.rro - L.m["magnet_t_mm"] - .013; r0 = r1 + .013 - GLUE + .003; k = 34; z = np.linspace(L.z_mag0 + .05, L.z_mag1 - .02, k); room = (pi / L.P - a) * r0 - D.rib / 2 - .01; lo = min(.03, room / 3)
    wl, wr = (lo + (room - lo) * noise(k, seed + i) for i in (0, 50)); hl, hr = .08 + .42 * noise(k, seed + 9), .08 + .42 * noise(k, seed + 77); m = np.linspace(-a, a, 9); Pa, Pb = [], []
    for i in range(k):
        t = np.r_[-a - wl[i] / r0, -a - .003, m, a + .003, a + wr[i] / r0]; Pb.append(pol3(r0, t, z[i])); ro = np.r_[r0 + .006, r1 + MC + hl[i], np.full(9, r1), r1 + MC + hr[i], r0 + .006]; t2 = t.copy(); t2[1], t2[-2] = -a - .0007, a + .0007; Pa.append(pol3(ro, t2, z[i]))
    return sheet(np.array(Pa), np.array(Pb))


def comb(L, D, first):
    """one piece of the comb: foot ring on the rear rim, a rib in every gap, the pole of each place moulded in. first: 0 when its own first magnet is a north, 1 when it is a south"""
    r0 = D.b - GLUE; zr, zm = L.z_rot0, L.z_mag0; p = 2 * pi / L.P; whole = 2 * pi / D.nq; zb = zr - .7; n = D.per; b = rev([(D.foot0, zb), (D.foot1 - .25, zb), (D.foot1, zr - .45), (D.foot1, zm), (r0, zm), (r0, zr), (D.foot0, zr)], 192)
    if D.nq > 1: b = b ^ sector(D.i - 6, L.rro + 2, .004, whole - .004, zr - 2, zm + 1, 48)
    rib = None
    if D.rib: w = D.rib / 2; rib = loft([np.array([(r0 + .0, -w + .1, 0), (r0 + .1, -w, 0), (r0 + 1.35, -w * .86, 0), (r0 + 1.55, -w * .5, 0), (r0 + 1.55, w * .5, 0), (r0 + 1.35, w * .86, 0), (r0 + .1, w, 0), (r0 + .0, w - .1, 0)]) * [1, q, 1] + [0, 0, z] for z, q in ((zm - .3, 1), (L.z_mag1 - 1.2, 1), (L.z_mag1 - .3, .7), (L.z_mag1, .45))])
    let = [move(move(text("NS"[(i + first) % 2], .95, .2), rx(pi)), T(D.mid * cos(i * p), D.mid * sin(i * p), zb + .07, i * p + pi / 2)) for i in range(1, n)]
    eject = [cyl(.42, zb - .1, zb + .04, D.mid * cos((i + .5) * p), D.mid * sin((i + .5) * p), 16) for i in range(0, n, 2)]; hook = [], []
    if D.nq > 1: hook = [sector(D.mid - .25, D.mid + .45, -.022, .004, zb + .15, zb + .45, 4)], [sector(D.mid - .3, D.mid + .5, whole - .028, whole, zb + .12, zb + .48, 4)]          # each piece hooks into the next
    return less(union([b] + hook[0] + ([move(rib, rz((i + .5) * p)) for i in range(n)] if rib else [])), let + eject + hook[1])


def sun(L):
    st = L.g1; w = teeth.external_wire(st["m_mm"], st["z_sun"], st["x_sun"], L.r1["sa"]); P = []
    for e in w.edges(): n = 5 if e.length > .12 else 3; P += [tuple(e.position_at(t))[:2] for t in np.linspace(0, 1, n)]
    P = np.array(P); a = np.unwrap(np.arctan2(P[:, 1], P[:, 0])); o = np.argsort(np.arctan2(P[:, 1], P[:, 0])); P = P[o]; P = P[np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > 2e-4]]
    z0, z1 = L.z_hub1 + .02, L.z_p11 + .25; sa, sf = L.r1["sa"], L.r1["sf"]; rt = L.r_tail; za = L.z_menc0 + .3; bo = L.bore
    g = poly(P).extrude(z1 - z0).translate([0, 0, z0]) ^ rev([(0, z0), (sa - .3, z0), (sa + .05, z0 + .25), (sa + .05, z1 - .25), (sa - .3, z1), (0, z1)], 192)
    gr = lambda z: [(rt, z), (rt - .1, z + .05), (rt - .1, z + .35), (rt, z + .4)]                                                # grooves that hold the retaining compound
    t = rev([(0, za), (rt - .3, za), (rt, za + 1.)] + gr(L.z_web0 - 4.) + gr(L.z_web0 - 1.) + gr(L.z_web1 + 1.) + [(rt, z0 - .5), (rt - .12, z0 - .4), (rt - .12, z0 + .01), (0, z0 + .01)], 192)
    return less(g + t, rev([(0, za - 1), (bo + .35, za - 1), (bo + .35, za), (bo, za + .35), (bo, z1 - .3), (bo + .3, z1), (bo + .3, z1 + 1), (0, z1 + 1)], 192))


def sun_glue(L):
    rt = L.r_tail; z0 = L.z_web0 - 4.3; ro = rt + .01; q = [(rt, z0)]
    for z in (L.z_web0 - 4., L.z_web0 - 1., L.z_web1 + 1.): q += [(rt, z), (rt - .1, z + .05), (rt - .1, z + .35), (rt, z + .4)]
    return rev(q + [(rt, L.z_hub1 - .3), (ro, L.z_hub1 - .3), (ro, z0)], 192)


# ------------------------------------------------------------ the 6700ZZ, its rear face on z = 0
def bearing(L):
    ri, ro, B = L.rbd, L.rbD, L.rbB; rm = (ri + ro) / 2; m = B / 2; r_i, r_o = .515 * DW, .525 * DW; c = .15; n = N_BALL; out = {}
    gi = lambda: [(rm + (r_i - DW / 2) - r_i * cos(q), m + r_i * sin(q)) for q in np.linspace(-1, 1, 13) * math.acos((rm + r_i - DW / 2 - LAND_I) / r_i)]
    go = lambda: [(rm - (r_o - DW / 2) + r_o * cos(q), m + r_o * sin(q)) for q in np.linspace(1, -1, 13) * math.acos((LAND_O - rm + r_o - DW / 2) / r_o)]
    out["inner"] = rev([(ri + c, 0), (LAND_I - .2, 0), (LAND_I - .2, .36), (LAND_I - .08, .44), (LAND_I, .5)] + gi() + [(LAND_I, B - .5), (LAND_I - .08, B - .44), (LAND_I - .2, B - .36), (LAND_I - .2, B), (ri + c, B), (ri + .04, B - .06), (ri, B - c), (ri, c), (ri + .04, .06)], 192)
    k = [(LAND_O, .52), (LAND_O + .15, .46), (LAND_O + .34, .42), (LAND_O + .34, .16), (LAND_O + .22, .10), (LAND_O + .22, 0)]        # seat and crimp groove of the shield
    out["outer"] = rev([(ro - c, 0), (ro - .04, .06), (ro, c), (ro, B - c), (ro - .04, B - .06), (ro - c, B)] + [(r, B - z) for r, z in k[::-1]] + go() + k, 192)
    out["ball"] = ball(DW / 2, 52)
    # shield: flat with a set-down rim, its edge rolled into the groove
    s = [(ri + .74, .30), (ri + .74, .30 - SH_T), (ro - .88, .30 - SH_T), (ro - .78, .13), (LAND_O + .20, .115), (LAND_O + .33, .17), (LAND_O + .33, .41), (LAND_O + .17, .45), (LAND_O + .15, .30), (ro - .90, .30)]
    out["shield"] = less(rev(s, 192), [letters(L.me["rotor_bearing"]["id"], .55, .2, rm - .07, rad(120), .30 - SH_T + .06, down=True)])
    # ribbon cage: two pressed halves, riveted between the balls
    Rp = DW / 2 + .035; ph = np.linspace(rad(168), rad(12), 21); half = pi / n * rm; si = np.r_[-half, -.99, Rp * np.cos(ph), .99]; zi = np.r_[0, 0, Rp * np.sin(ph) - .0, 0]; so = np.r_[-half, -1.02, (Rp + CG_T) * np.cos(ph), 1.02]; zo = np.r_[CG_T, CG_T, np.maximum(CG_T, (Rp + CG_T) * np.sin(ph)), CG_T]
    A_ = np.concatenate([si / rm + 2 * pi * i / n for i in range(n)]); B_ = np.concatenate([so / rm + 2 * pi * i / n for i in range(n)]); za, zb = np.tile(zi, n), np.tile(zo, n); r = np.array([LAND_I + .15, LAND_O - .15])[:, None]
    h = sheet(pol3(r, A_[None], za[None]), pol3(r, B_[None], zb[None]), True); rv = [T(rm * cos(a), rm * sin(a), 0) for a in around(n, pi / n)]; h = less(h, [cyl(.17, -.1, .5, n=16).translate([*q[:2, 3], 0]) for q in rv]); out["cage"] = h
    d = CG_T; e = [(.17, d), (.30, d), (.30, d + .08), (.22, d + .17), (.0, d + .20)]; out["rivet"] = rev([(0, -d - .2), (.22, -d - .17), (.30, -d - .08), (.30, -d), (.17, -d)] + e, 16); out["rivets"] = rv
    # grease in the corner of the outer race, thrown there and heaped between the balls
    q = np.linspace(0, 2 * pi, 12 * n + 1)[:-1]; w = .16 + .30 * (.5 - .5 * np.cos(n * (q + .1))) + .10 * noise(12 * n, 3); w[-6:] = np.linspace(w[-7], w[0], 7)[1:]
    u = np.linspace(0, pi, 10); heap = lambda r, s, w, z0, z1: [pol3(r - s * w * sin(t) ** .7, q, (z0 + z1) / 2 - (z1 - z0) / 2 * cos(t)) for t in u]
    G = heap(LAND_O, 1, w, .60 + 0 * w, 1.0 + .5 * w)
    g = loft_ring(G, q)
    bl = union([out["ball"].translate([rm * cos(a), rm * sin(a), m]) for a in around(n)]); out["grease"] = less(g, bl, out["outer"], h.translate([0, 0, m]).mirror([0, 0, 1]).translate([0, 0, 2 * m]))
    w = .10 + .16 * (.5 - .5 * np.cos(n * (q + .1) + 1.2)) + .06 * noise(12 * n, 8); w[-6:] = np.linspace(w[-7], w[0], 7)[1:]; o = 0 * w
    G = heap(LAND_I, -1, w, .64 + o, 1. + .5 * w)[::-1]
    out["grease_in"] = less(loft_ring(G, q), bl, out["inner"], h.translate([0, 0, m]).mirror([0, 0, 1]).translate([0, 0, 2 * m]))
    return out
def loft_ring(G, q):
    """closed ring from a few loops round the axis: the section is the polygon through them"""
    P = np.array(G).transpose(1, 0, 2); return loft(P, close=True)


def wave(L, z0, z1):
    """crest to crest: every turn stands half a wave against the next, so crest meets valley; between turns the wire climbs one step in a short stretch"""
    S_ = (z1 - z0) / WAVE_TURNS; amp = (S_ - WAVE_T - .004) / 2; per = 144; w = rad(20); m = int(math.ceil(w / (2 * pi / per))) + 1; a = 2 * pi * np.arange(m, WAVE_TURNS * per - m + 1) / per
    step = lambda x: np.clip((x + w) / (2 * w), 0, 1) ** 2 * (3 - 2 * np.clip((x + w) / (2 * w), 0, 1)); mean = sum(step(a - 2 * pi * k) for k in range(1, WAVE_TURNS)) * S_
    z = z0 + WAVE_T / 2 + amp + mean + amp * np.cos(WAVE_N * a); ro = L.rbD - .1; ri = ro - WAVE_W; q = np.array([ri, ri + .05, ro - .05, ro])[:, None]; h = WAVE_T / 2 * np.array([.5, 1, 1, .5])[:, None]
    return sheet(pol3(q, a[None], z[None] - h), pol3(q, a[None], z[None] + h))


def circlip(L, z1):
    """DIN 471, 10 x 1: the ring is deepest opposite its gap; ears with 1.5 mm holes for the pliers"""
    ri = L.rbd - .19; q = np.linspace(rad(16), rad(344), 80); b = 1.05 + .75 * (.5 - .5 * np.cos(q)); o = [((ri + w) * cos(t), (ri + w) * sin(t)) for t, w in zip(q, b)]; i = [(ri * cos(t), ri * sin(t)) for t in q[::-1]]; cs = poly(o + i)
    for s in (1, -1): c = rad(27) * s; cs += CrossSection.circle(1.28, 32).translate([(L.rbd + 1.72) * cos(c), (L.rbd + 1.72) * sin(c)]) + poly([(ri * cos(t), ri * sin(t)) for t in np.linspace(s * rad(16), s * rad(44), 8)] + [((L.rbd + 1.9) * cos(t), (L.rbd + 1.9) * sin(t)) for t in (s * rad(40), s * rad(30), s * rad(17))])
    cs -= CrossSection.circle(.72, 24).translate([(L.rbd + 1.72) * cos(rad(27)), (L.rbd + 1.72) * sin(rad(27))]) + CrossSection.circle(.72, 24).translate([(L.rbd + 1.72) * cos(rad(27)), -(L.rbd + 1.72) * sin(rad(27))]) + CrossSection.circle(ri, 96) + poly([(0, 0), (9 * cos(.24), 9 * sin(.24)), (9 * cos(.24), -9 * sin(.24))])
    return slab(cs, z1 - 1., z1)


def cone(L, D):
    """thin spun cone that ties the free rear edge of the cup to its web and shuts the web holes from behind; beads keep it stiff"""
    w0 = L.z_web0; ri = L.rri - .015; zc = w0 - FEET_Z - .2; t = SHEET; zb = L.z_rot0 + 3.1; n = 28 * 14
    f, rc = D.flange, D.collar; k = (f - rc) / 1.35; P = [(f, w0 - t / 2), (f - .75 * k, w0 - t / 2), (rc + .17 * k, w0 - t / 2 - .13), (rc, w0 - t / 2 - .55), (rc, zc + .55), (rc + .15, zc + .12), (rc + .65, zc - .16)]; a, b = np.array(P[-1]), np.array([ri - .9, zb + .45]); P += [tuple(a + (b - a) * u) for u in np.linspace(0, 1, 15)[1:]] + [(ri - .4, zb + .5), (ri - t / 2, zb + .95), (ri - t / 2, zb + 2.6)]
    P = np.array(P); d = np.gradient(P, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; N = np.stack([-d[:, 1], d[:, 0]], 1); q = np.linspace(0, 2 * pi, n + 1)[:-1]
    u = np.clip((P[:, 0] - rc - 1.25) / (ri - 1.2 - rc - 1.25), 0, 1); on_ = np.where((np.arange(len(P)) > 6) & (np.arange(len(P)) < len(P) - 3), np.sin(pi * u) ** .6, 0); bead = np.exp(-(((q * BEADS / (2 * pi)) % 1 - .5) / .11) ** 2)
    Z = P[:, 1][:, None] - .9 * on_[:, None] * bead[None]; R = np.broadcast_to(P[:, 0][:, None], Z.shape); off = lambda s: pol3(R + s * N[:, 0][:, None], q[None], Z + s * N[:, 1][:, None])
    c = sheet(off(-t / 2), off(t / 2), True); w1 = L.z_web1; q0, q1 = D.tab, D.tab + .3; tab = box(q0, q1, -1, 1, w0 - t, w1 + t, 0) + box(q0 - 1.87, q1, -1, 1, w1, w1 + t) + box(q0 - .27, q1, -1, 1, w0 - t, w0)
    
    c = union([c] + ([move(tab, rz(a)) for a in around(4, pi / 4)] if D.tabs else [])); i0, i1 = 9, 17; a = 2 * pi / BEADS * np.linspace(-.15, .15, 9)                             # a flat between two beads takes the label
    lab = lambda s: pol3(P[i0:i1, 0][:, None] + s * N[i0:i1, 0][:, None], a[None], P[i0:i1, 1][:, None] - .035 + s * N[i0:i1, 1][:, None])
    dots = [on((P[i, 0] - (t / 2 + .06) * N[i, 0], 0, P[i, 1] - .035 - (t / 2 + .06) * N[i, 1]), (-N[i, 0], 0, -N[i, 1])) for i in (10, 12, 14, 15)]
    return c, sheet(lab(-t / 2 - .06), lab(-t / 2)), dots, P[6:21]


def m2(l, key=.9): return kit._screw(2., .4, l, [(0., .9), (0., lambda q: kit._hex(key)(q) * 1.05), (-.05, kit._hex(key)), (-l * .5, kit._hex(key)), (-l * .55, .01)], n=24)
USED = (1, 2, 6, 10)             # threads that hold a balance screw
def screw_places(D, z0):
    """each balance screw where the hand left it: turned by h, so moved h / 2 pi of a pitch along its thread"""
    return [T(D.br * cos(a), D.br * sin(a), z0 + .2) @ rx(pi) @ T(z=.4 * h / (2 * pi)) @ rz(h) for a, h in ((around(N_BAL)[i], hand(i, 17) % (pi / 3)) for i in USED)]
def balance_ring(L, D):
    z0 = L.z_rot0 + .25; z1 = z0 + 2.1; ro = L.rri - .015; cs = CrossSection.circle(ro, 192) - CrossSection.circle(D.i - .685, 192)
    for a in around(N_BAL): cs += (CrossSection.circle(1.6, 32).translate([D.br, 0]) + rect(1.5, 3.6).translate([D.i - 1.035, 0])).rotate(deg(a))
    cs = cs ^ CrossSection.circle(ro, 192); cut_ = kit._screw(2., .4, 3.2, [(0., 1.), (.3, 1.)], n=24); num = [move(move(text(str(i + 1), .8, .2), rx(pi)), T((D.i - .355) * cos(a), (D.i - .355) * sin(a), z0 + .06, a + pi / 2)) for i, a in enumerate(around(N_BAL, pi / N_BAL))]
    return less(slab(cs, z0, z1, .12), [move(cut_, T(D.br * cos(a), D.br * sin(a), z0 - .2) @ rx(pi)) for a in around(N_BAL)] + [move(m2(1.8), M) for M in screw_places(D, z0)] + num), z0, z1


def corner_bead(r, z, sr, sz, w, q0=0., q1=None, seed=1, lo=.25):
    """glue that ran out along a corner round the axis: r, z the corner, sr and sz which way it fills, w its largest leg; uneven"""
    full = q1 is None; n = 180 if full else max(9, int(abs(q1 - q0) * r / .35)); q = np.linspace(q0, q0 + 2 * pi if full else q1, n + 1)[:-1] if full else np.linspace(q0, q1, n)
    k = np.random.default_rng(seed); f = sum(k.normal() / (i + 2) * np.sin((3 + 2 * i) * q * (1 if full else 6) + k.uniform(0, 6)) for i in range(7)); f = (f - f.min()) / (f.max() - f.min()); ww = w * (lo + (1 - lo) * f)
    if not full: ww = ww * np.clip(np.sin(np.linspace(0, pi, n)) * 2.5, .06, 1)
    G = [pol3(r + 0 * ww, q, z + 0 * ww), pol3(r + sr * ww, q, z + sz * .02 * ww), pol3(r + sr * ww * .42, q, z + sz * ww * .40), pol3(r + sr * .02 * ww, q, z + sz * ww * .95)]
    return loft(np.array(G).transpose(1, 0, 2), close=full)
def dab(w, h, seed=0, n=18):
    """a drop of glue or paint on z = 0, a little out of round"""
    k = np.random.default_rng(seed); q = np.array(around(n)); f = 1 + sum(k.uniform(-.12, .12) * np.cos((i + 1) * q + k.uniform(0, 6)) for i in range(4)); return loft([np.stack([w * s * f * np.cos(q), w * s * f * np.sin(q), np.full(n, z)], 1) for s, z in ((1, 0), (.94, h * .4), (.75, h * .75), (.4, h * .95), (.1, h))])

def tube_guide(L):
    ro = L.r_menc - .15; z0 = L.z_menc0 - 1.; rf = max(L.rbD + 1.3, ro + .5); zb = L.z_bh0; b = L.tube_ro + .75
    t = rev([(b, z0 + .1), (b + .1, z0), (ro + .8, z0), (ro + 1., z0 + .2), (ro + 1., zb - .6), (ro + 1.1, zb - .5), (rf + 1.7, zb - .5), (rf + 1.8, zb - .4), (rf + 1.8, zb), (ro + .45, zb), (ro + .45, z0 + .75), (ro + .3, z0 + .6), (b, z0 + .6), (b, z0 + .42), (b + .1, z0 + .36), (b + .1, z0 + .28), (b, z0 + .22)], 160)
    return less(t, box(ro + 1.05, ro + 7.05, -2.1, 2.1, zb - 1.5, zb + 1.5))


# ------------------------------------------------------------ the subsystem
def build(S, L):
    D = Sizes(L); rb = D.b; pole = A["poles"]; north, south = pole[::2], pole[1::2]; j = L.rbd; m0 = "motor"
    S.add("rotor_cup", cup(L, D), "steel_phosphated", job=f"low carbon steel cup in one turning: carries the {L.P} magnets, closes their flux, and its journal runs in both bearings (10 k5)", turns=m0, group="rotor", explode=(0, 0, 1), layer=3)
    S.add("magnet", magnet(L), "magnet_nickel", [rz(a) @ T(x=L.rro - 1.1) @ rz(rad(TILT * k)) @ T(x=1.1 - L.rro) for a, k in zip(pole, np.random.default_rng(4).uniform(-1, 1, len(pole)))], job=f"{L.m['magnet_grade']} magnet, {L.m['magnet_t_mm']} thick and {L.m['magnet_len_mm']} long, edges broken: the field the copper pushes against", turns=m0, layer=5)
    G = [magnet_glue(L, D, s) for s in (1, 2, 3, 4)]
    for i, g in enumerate(G): S.add("magnet_glue", g, "glue", [rz(a) for a in pole[i::4]], job=f"Loctite AA 326 under one magnet, {GLUE} mm, squeezed out along its edges: holds it at {RPM}", turns=m0, layer=4, note="assumed: thickness of the line")
    g = np.random.default_rng(11); lo, hi = D.foot1 + .55, L.rro - .65; half = pi / L.P * L.m["magnet_arc"] * rb - .75                                      # a pen in a hand: three sorts of blot, none in the middle
    pen = [dab(.36, .02, 3), dab(.50, .02, 8), move(kit.stroke(1.15, .42, .02, 5), T(x=-.57, z=.02))]
    for nm, P, mt in (("north", north, "wire_red"), ("south", south, "wire_blue")):
        for v in range(3): S.add("pole_dot_" + nm, pen[v], mt, [polar(g.uniform(lo, hi), a + g.uniform(-1, 1) * min(1., half) / hi, L.z_mag0, g.uniform(0, 6)) @ rx(pi) for a in P[v::3]], job=f"{mt[5:]} pen blot by hand: {nm} pole outside", turns=m0, layer=5)
    ribs = f"{D.per} ribs keep the magnets from jumping at each other while the glue sets, its" if D.rib else "its"; D.rib or hush(f"the comb's ribs ({D.gap:.2f} mm between two magnets)")
    for v in (0, 1):
        at4 = [rz(i * 2 * pi / D.nq) for i in range(D.nq) if (i * D.per) % 2 == v]
        if at4: S.add("magnet_comb", comb(L, D, v), "cage_polyamide", at4, job=f"one of {D.nq} pieces of the moulded comb: {ribs} foot is the magnets' stop at the rear and says N or S for each place; stays in", turns=m0, layer=6, explode=(0, 0, -1), note="assumed: stays in; build.json R2 uses it as a tool")
    S.add("front_stop_ring", ring(rb - GLUE, D.stop, L.z_mag1, L.z_rot1, 192, c=.06), "glass_fibre", job="glass laminate ring at the front end of the magnets, not magnetic, so none can creep forward", turns=m0, layer=7, note="assumed")
    # sun
    S.add("sun_shaft", sun(L), "steel_gear", job=f"first sun, {L.g1['z_sun']} teeth of module {L.g1['m_mm']}, ground through; its tail is glued into the journal", turns=m0, layer=8)
    S.add("sun_glue", sun_glue(L), "threadlock_green", job="Loctite 648 on the front half of the sun's tail, in three grooves: carries the motor's torque into the sun", turns=m0, layer=7)
    # bearings
    B = bearing(L); at2 = [T(z=L.z_brA0), T(z=L.z_brB0)]; rm = (L.rbd + L.rbD) / 2; mid = L.rbB / 2; bid = L.me["rotor_bearing"]["id"]
    S.add("bearing_inner_ring", B["inner"], "steel_ground", at2, job=f"inner race of a {bid}, 10 mm bore, turns with the journal", turns=m0, layer=2)
    S.add("bearing_outer_ring", B["outer"], "steel_ground", at2, job=f"outer race of a {bid}, 15 mm outside, stands in the housing", layer=2)
    S.add("bearing_ball", B["ball"], "steel_bright", [M @ polar(rm, a, mid) for M in at2 for a in around(N_BALL)], job=f"ball {DW:.3f} mm, {N_BALL} in each bearing", turns=ROLL, cut="whole", layer=2)
    S.add("bearing_cage_half", B["cage"], "steel_stainless", [M @ T(z=mid) @ q for M in at2 for q in (np.eye(4), rx(pi))], job="pressed half of the ribbon cage: keeps the balls apart", turns=ROLL, cut="whole", layer=2)
    S.add("cage_rivet", B["rivet"], "steel_stainless", [M @ T(z=mid) @ q for M in at2 for q in B["rivets"]], job="rivet 0.34 mm that joins the two cage halves", turns=ROLL, cut="whole", layer=2)
    S.add("bearing_shield", B["shield"], "steel_stainless", [M @ q for M in at2 for q in (np.eye(4), T(z=L.rbB) @ rx(pi))], job="shield, 0.18 mm sheet, its edge rolled into the outer ring: keeps grease in and dirt out", layer=2)
    S.add("bearing_grease", B["grease"], "grease", [M @ q for M in at2 for q in (np.eye(4), T(z=L.rbB) @ rx(pi))], job="bearing grease heaped beside the balls on the outer race, carried round with the cage", turns=ROLL, layer=2)
    S.add("inner_race_grease", B["grease_in"], "grease", [M @ q for M in at2 for q in (np.eye(4), T(z=L.rbB) @ rx(pi))], job="thin collar of grease on the shoulder of the inner race, what the balls dragged there", turns=ROLL, layer=2)
    S.add("wave_spring", wave(L, L.z_spr0, L.z_brB0), "steel_spring", job="wave spring, presses both rotor bearings with about 25 N, so no ball runs loose; Smalley CM15-L1, three turns crest to crest", layer=1, note="wire, height, force and waves from the maker's catalogue CC2013")
    S.add("circlip_washer", ring(j + .01, j + .5, L.z_brA0 - PROP, L.z_brA0, 192), "steel_spring", job=f"washer 10 x 11 x {PROP} mm between inner race and circlip: the turning ears of the circlip stood 0.02 mm from the standing outer race, with it {PROP:.2f}", turns=m0, explode=(0, 0, -1), layer=2)
    S.add("shaft_circlip", circlip(L, L.z_clip0 + L.c["circlip_t"]), "steel_spring", job="circlip DIN 471 10 x 1: stops the rotor walking forward out of its rear bearing", turns=m0, explode=(0, 0, -1), layer=2)
    # encoder end
    e = j - .5; em = less(ring(e + .03, L.r_menc, L.z_menc0 + .05, L.z_menc1 - .05, 192, c=.12), box(L.r_menc - .7, 9, -.55, .55, L.z_menc1 - .55, L.z_menc1 + 1))
    S.add("encoder_ring", em, "magnet_nickel", job="ring magnet, one pole pair across its diameter: tells the board where the rotor is", turns=m0, explode=(0, 0, -1), layer=3)
    S.add("encoder_glue", ring(e, e + .03, L.z_menc0 + .4, L.z_menc1 - .3, 192), "threadlock_green", job="Loctite 638 between encoder ring and shaft", turns=m0, explode=(0, 0, -1), layer=3)
    top = L.z_clip0 - .05 - .08; col = ring(j - .02, L.r_menc - .9, L.z_menc1, top, 192, c=.06) + box(L.r_menc - 1.2, L.r_menc - .1, -.5, .5, L.z_menc1, top - .08) + box(L.r_menc - .6, L.r_menc - .1, -.5, .5, L.z_menc1 - .4, L.z_menc1 + .1)
    S.add("encoder_holder", col, "brass", job="brass collar on the full 10 mm of the journal: seat of the encoder ring, its lug sets the pole angle", turns=m0, explode=(0, 0, -1), layer=2.5, note="assumed")
    for nm, a, mt in (("encoder_mark_north", 0., "wire_red"), ("encoder_mark_south", pi, "wire_blue")): S.add(nm, sector(L.r_menc - 2.4, L.r_menc - .3, a - .16, a + .16, L.z_menc0 + .03, L.z_menc0 + .05), mt, job="painted bar: this side of the encoder ring is " + nm.split("_")[-1], turns=m0, explode=(0, 0, -1), layer=3, cut="whole")
    S.add("tube_guide", tube_guide(L), "peek", job="still plastic cap over the turning shaft end: keeps the ankle wires off the rotor", explode=(0, 0, -1), layer=5)
    b = L.tube_ro + .75; z = L.z_menc0 - 1.; S.add("tube_guide_bush", rev([(L.tube_ro + .13, z), (b, z), (b, z + .22), (b + .1, z + .28), (b + .1, z + .36), (b, z + .42), (b, z + .6), (L.tube_ro + .13, z + .6), (L.tube_ro + .03, z + .5), (L.tube_ro + .03, z + .1)], 160), "plastic_white", job="PTFE bush snapped into the guide by its rib: rear bearing of the wire tube, which turns with the knee", explode=(0, 0, -1), layer=5, note="assumed")
    # behind the web
    C, lab, dots, line = cone(L, D)
    S.add("rear_cone", C, "alu_machined", job=f"spun aluminium cone, {SHEET} mm, {BEADS} pressed beads{', four tabs bent over the edge of the web holes' if D.tabs else ', glued to the web'}: ties the free rear edge of the cup to its web, and shuts the holes so oil from stage one stays off the winding", turns=m0, explode=(0, 0, -1), layer=2, note="assumed")
    S.add("temperature_label", lab, "silkscreen", job="paper label on the cone, its dots turn black for good at their temperature: tells later how hot the magnets were", turns=m0, explode=(0, 0, -1), layer=2, note="assumed")
    S.add("temperature_dot", rev([(0, 0), (.36, 0), (.36, .012), (0, .012)], 20), "rubber_grey", dots, job="heat dot on that label, not yet turned", turns=m0, explode=(0, 0, -1), layer=2, note="assumed")
    # foam wedge on the front of the cone, below the place the puller's feet need
    a, b = line[0], line[-3]; at_ = lambda r: b[1] + (a[1] - b[1]) * (b[0] - r) / (b[0] - a[0]) + .16; zt = L.z_web0 - FEET_Z - .12; r0, r1 = D.flange + .9, D.i - 2.335
    fo = rev([(r0, at_(r0)), (r1, at_(r1)), (r1, zt - .3), (r1 - .3, zt), (r0, zt)], 160) ^ sector(9, 30, -FOAM, FOAM, 0, 60, 10)
    S.add("foam_segment", fo, "foam_grey", [rz(q) for q in around(8, pi / 8)], job="wedge of closed cell foam on the cone behind each spoke of the web, 0.05 g/cm3: keeps the thin cone and cup from ringing at the gear mesh", turns=m0, explode=(0, 0, -1), layer=1.5, note="assumed")
    f0 = L.z_web1; fz = at_(D.i - 2.135) + .08; q = D.felt
    S.add("oil_felt", [rev([(q, f0), (max(q + .05, D.i - .835), f0), (L.rri - .27, f0 + .27), (L.rri - .02, f0 + .85), (L.rri - .02, f0 + 2.4), (q, f0 + 2.4)], 192), rev([(D.i - 2.135, fz), (L.rri - .4, fz), (L.rri - .3, fz + .3), (L.rri - .3, fz + 2.6), (D.i - 2.135, fz + 2.6)], 192)], "felt", job="felt in a corner of the cup: oil that passes the sleeve is thrown into it and stays", turns=m0, layer=4, note="assumed")
    S.add("oil_dam", ring(D.dam, L.rri, f0 + 2.4, f0 + 2.65, 192, c=.06), "alu_turned", job="ring that shuts the felt in, glued in the bore", turns=m0, layer=5, note="assumed")
    z0, z1 = L.z_rot0 + .25, L.z_rot0 + 2.35
    if D.ring:
        R, z0, z1 = balance_ring(L, D); S.add("balance_ring", R, "alu_turned", job=f"aluminium ring glued into the rear of the cup, {N_BAL} numbered threads M2: the second plane for balancing, without drill chips near the magnets", turns=m0, explode=(0, 0, -1), layer=3, note="assumed")
        S.add("balance_screw", m2(1.8), "steel_stainless", screw_places(D, z0), job="set screw M2 x 1.8 in the balance ring, about 0.03 g each, placed by the balancer", turns=m0, explode=(0, 0, -1), layer=4)
        S.add("balance_screw_lock", rev([(.93, 0), (1.18, 0), (1.12, .05), (.95, .09)], 24, 265.), "threadlock_blue", [T(M[0, 3], M[1, 3], z0) @ rx(pi) @ rz(hand(i, 5)) for i, M in enumerate(screw_places(D, z0))], job="broken ring of thread locker left at the mouth: the balance screws may not walk", turns=m0, explode=(0, 0, -1), layer=4)
        S.add("balance_ring_glue", [corner_bead(L.rri, z1, -1, 1, .3, seed=3), corner_bead(L.rri, z0, -1, -1, .16, seed=4)], "threadlock_green", job="Loctite 648 squeezed out along the balance ring", turns=m0, layer=3, explode=(0, 0, -1))
    else: hush("the balance ring and its screws")
    # glue that ran out
    gl = lambda *a, **k: corner_bead(*a, **k); sk = line[-1][1] + 2.15
    for nm, g, mt, jb in (("cone_glue", gl(L.rri, sk + .02, -1, 1, .24, seed=2), "glue", "epoxy squeezed out above the skirt of the cone, which it holds in the bore"), 
                          ("oil_dam_glue", gl(L.rri, f0 + 2.65, -1, 1, .28, seed=5), "glue", "bead that holds the ring over the felt"), ("sun_bead", gl(L.r1["sa"] + .03, L.z_hub1, 1, 1, .24, seed=6), "threadlock_green", "Loctite 648 squeezed out in front of the sleeve: proof that the joint is full"),
                          ("encoder_bead", gl(e, L.z_menc0 + .05, 1, -.5, .1, seed=7), "threadlock_green", "Loctite 638 squeezed out behind the encoder ring"), ("comb_glue", gl(D.foot0, L.z_rot0, -1, -1, .11, seed=8), "glue", "thin bead that holds the comb's foot on the rim")): S.add(nm, g, mt, job=jb, turns=m0, layer=3, explode=(0, 0, -1) if "sun" not in nm and "dam" not in nm else (0, 0, 1))
    a = pi / L.P * L.m["magnet_arc"]
    for i in range(3): S.add("magnet_end_glue", gl(D.stop, L.z_mag1, 1, 1, (.45, .3, .38)[i], q0=-a * (.9, .5, .75)[i], q1=a * (.6, .85, .8)[i], seed=20 + i), "glue", [rz(q) for q in pole[i::3]], job="drop of AA 326 where the magnet's front end meets the stop ring", turns=m0, layer=7)
    if not D.tabs: hush("the four bent tabs of the cone")
    for i in range(4 if D.tabs else 0): q = pi / 4 + i * pi / 2; S.add("tab_glue", dab(.62, .24, i), "glue", [T((D.tab - 2.55) * cos(q), (D.tab - 2.55) * sin(q), L.z_web1, q)], job="drop of epoxy at the end of one bent tab of the cone", turns=m0, layer=4)
    q = D.drill + .2; S.add("pole_one_mark", [move(kit.stroke(D.felt - .15 - q, .3, .03, 9), T(x=q, z=.02)), move(text("N1", .95, .03), T((q + .65) * cos(1.27 / q), (q + .65) * sin(1.27 / q), 0, 1.27 / q - pi / 2))], "paint_white", [T(z=L.z_web1)], job="pen line and N1: magnet number one, the angle the encoder counts from", turns=m0, layer=3)
    gr = max(L.rbD + 1.3, L.r_menc + .35) + 1.8                                          # rim of the guide's flange
    for i, q in enumerate((60, 180, 300)): S.add("guide_glue", less(dab(.75, .34, 30 + i), cyl(gr + .005, -1, 1, x=-gr - .12, n=192)), "glue", [T((gr + .12) * cos(rad(q)), (gr + .12) * sin(rad(q)), L.z_bh0, rad(q)) @ rx(pi)], job="drop of Loctite 401 between the guide's flange and the bulkhead", explode=(0, 0, -1), layer=5)
