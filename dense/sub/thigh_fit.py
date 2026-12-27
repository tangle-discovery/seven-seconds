"""thigh_fit: everything inside and on the thigh beam that is not the milled thigh: front cover with its open service hatch, tray with junction board, harness from the hip to the two XT30 halves, pads and bumpers.

Drawn in the PANEL frame, as a fitter sees the open thigh from the front: u to the right (world z), v up towards the hip (world -y), w towards the viewer (world +x). G turns it into the world.
The cover is drawn shut: it follows the thigh's front edge (rim), bows across and carries a flush hatch over the fuse. Pull the cover to see the inside."""
from kit import *

G = np.array([[0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1.]])
TB = LEG["thigh_box"]; (WB, WF), (U0, U1) = TB["x"], TB["z"]; WALL = TB["wall"]; UC = LEG["centre_z"]; HIP = LEG["hip"]; VH = -HIP["y"]
COVER = [(z, -y) for _, y, z in LEG["thigh_cover"]["bosses"]]; TRAY = [(z, -y) for _, y, z in LEG["thigh_tray"]["bosses"]]; WT = LEG["thigh_tray"]["face_x"]
XT = [(z, -y, x) for x, y, z in PORT["bus_cable"]["hand_over"]]
# own sizes, all assumed: chosen for sheet work, wire tables and the room there is
TT = 1.5                       # tray sheet
WP = WT + TT                   # top of the tray
SO = 5.5                       # board standoff
PCB = 1.6; WB0 = WP + SO; WB1 = WB0 + PCB       # board: underside, component side
PW = (182., 236.); SG = (114., 168.)            # power board and signal board along v
UL, UR = 12.8, 47.2            # board edges
R14, R16, RS = 1.75, 1.5, .5   # wire radii: 14 AWG, 16 AWG silicone, 26 AWG PTFE
BARW = 1.4; BARM = -6.0         # top of the plus bars and of the minus tabs: plus wires pass over the minus bolt
CS = 1.8                       # cover sheet
VENTS = (115.8, 246.8)         # middle of the two rows of vent slots

CV = (62., VH - HIP["ro"] - 1.7); CU = (4.0, 56.0); CW = 27.0
HATCH = (19.6, 40.4, 150., 226.)                 # window u0, u1, v0, v1
BOW = 4.5                      # how far the middle of the cover stands out over its edges
C0 = 258.; R_ELB = 22.; WC = -4.0       # the hose leaves its clip at v = C0, w = WC, goes up through the port in the hip spool (sculptor's PORT_X, PORT_R) and turns once, on this radius, into the bore
PORT_R = 10.0; TBS = 30.8      # that port: radius, and how far from the hip's middle its flat outer face lies
CI, CO = 5.1, 6.2              # conduit NW10: inner and outer radius
BLK, RED, PA, PB, PC = (-1.85, 2.2), (1.85, 2.2), (-1.25, -1.45), (1.25, -1.45), (0., -3.5)      # where each wire lies in the bundle: (right, front) of its middle
W_PLATE = LEG["hip"]["face_x"][1] + 4.0    # front of the hip coupling ring: the harness plate sits on it
def rim(v):
    """front edge of the thigh's side walls (agreed with its builder), as height w over v"""
    v = np.asarray(v, float); a, b = np.clip((v - 62) / 170, 0, 1), np.clip((v - 232) / 55, 0, 1); return WF + 8 * a * a * (3 - 2 * a) - 1.8 * b * b
def bow(u): return BOW * np.clip(1 - ((np.asarray(u, float) - UC) / 26.) ** 2, 0, 1)
def curve(s, step=3., fade=None):
    """a part of the cover drawn flat (rim at w = WF) is laid on the thigh's curve"""
    def f(q): q = np.asarray(q); return np.stack([q[:, 0], q[:, 1], q[:, 2] + rim(q[:, 1]) - WF + bow(q[:, 0]) * (1. if fade is None else fade(q[:, 1]))], 1)
    return s.refine_to_length(step).warp_batch(f)
def seat(u, v, w=0., a=0.):
    """frame on the cover's outside: z out of the surface, origin w above it"""
    h = lambda x, y: float(rim(y) + bow(x)) + CW - WF; e = .5; x = np.array([1., 0, (h(u + e, v) - h(u - e, v)) / (2 * e)]); y = np.array([0, 1., (h(u, v + e) - h(u, v - e)) / (2 * e)]); z = np.cross(x, y); z /= np.linalg.norm(z); x /= np.linalg.norm(x); m = np.eye(4); m[:3, 0], m[:3, 1], m[:3, 2], m[:3, 3] = x, np.cross(z, x), z, (u, v, h(u, v)); return m @ T(0, 0, w, a)


def build(S, L):
    def add(name, body, mat, places=None, job="", ex=(0, 0, 1), **k):
        q = [np.eye(4)] if places is None else places; q = [p @ T(z=.011) for p in q] if name.endswith(("_screw", "_bolt")) else q      # a head stands on its washer, not in it
        e = G[:3, :3] @ np.array(ex, float); S.add(name, body, mat, [G @ p for p in q], job=job, explode=tuple(e), **k)
    def P(u, v, w=0., a=0.): return T(u, v, w, a)
    def wire(name, pts, r, mat, job, n=16, step=None, **k):
        P_ = spline(pts, step or max(.5, r * .5)); add(name, sweep(P_, circle(r, n)), mat, job=job, cut="whole", **k); return P_
    def pair(name, pts, e0, e1, cols, job, r=RS, pitch=9., step=.7, ramp=6., hold=(3., 3.6), **k):
        """two wires twisted round each other along pts, opening to the terminals at +-e0 and +-e1"""
        c = spline(pts, step); _, t, U, W = frames(c); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]; ph = lambda e, i: math.atan2(np.dot(e, W[i]), np.dot(e, U[i]))
        e0, e1 = np.array(e0, float), np.array(e1, float); a0, a1 = ph(e0, 0), ph(e1, -1); sm = lambda x: x * x * (3 - 2 * x)
        k0 = sm(np.clip(1 - (s - hold[0]) / ramp, 0, 1)); k1 = sm(np.clip(1 - (s[-1] - s - hold[1]) / ramp, 0, 1)); rate = np.clip(1 - k0 - k1, 0, 1) ** 3; g_ = np.r_[0, np.cumsum(rate[1:] * np.diff(s))]      # the twist starts only once the wires have come together
        q = a0 + (2 * pi * round(g_[-1] / pitch) + (a1 - a0)) * g_ / g_[-1]; tw = (r + .045) * (np.cos(q)[:, None] * U + np.sin(q)[:, None] * W); o = (1 - k0 - k1)[:, None] * tw + k0[:, None] * e0 + k1[:, None] * e1
        for g, m in zip((1, -1), cols): add(name, sweep(c + g * o, circle(r, 8)), m, job=job, cut="whole", **k)
        return c
    def tie(c, i, r, w=2.5, spin=0., name="cable_tie", job="ties the bundle", ex=(0, 0, 1), layer=4):
        _, t, U, W = frames(c); add(name, cable_tie(r, w, .9), "plastic_black", [on(c[i], t[i], spin)], job=job, ex=ex, layer=layer, cut="whole")

    cover(add, P); tray(add, P); power(add, P, wire); signal(add, P); harness(add, P, wire, pair, tie); outside(add, P)


# ------------------------------------------------------------ cover, hatch, vents
def cover(add, P):
    J = dict(ex=(0, 0, 1), layer=9); h0, h1, q0, q1 = HATCH; hc = ((h0 + h1) / 2, (q0 + q1) / 2); win = rect(h1 - h0, q1 - q0, 4.).translate(list(hc)); off = lambda d: win.offset(d, m3.JoinType.Round)
    cs = rect(CU[1] - CU[0], CV[1] - CV[0], 9., 9).translate([UC, (CV[0] + CV[1]) / 2]); lip = WF - 4.0
    out = slab(cs, lip - 4, CW, 2.4, 5); inn = slab(cs.offset(-CS, m3.JoinType.Round), lip - 7, CW - CS, 1.2, 3); sh = out - inn - box(-50, 100, 0, 400, 0, lip)
    sh -= box(U0 - .22, U1 + .22, 0, 400, 0, WF + .02) + box(U0 + 4.3, U1 - 4.3, 50, CV[0] + 3, 0, CW - CS)                   # end walls stop above the rims; the lower end is open for the skirt
    sh -= box(0, U0 + .1, 0, -LEG["thigh_cable_door"]["y"][1] + 6., 0, WF + .3)                                               # the left lip stops above the cable door
    sh += ((cs - cs.offset(-CS, m3.JoinType.Round)) ^ rect(2 * (UC - U0 - 5.2), 40).translate([UC, 300.])).extrude(CW - WF + 13.).translate([0, 0, WF - 14.])              # upper end wall reaches down into the beam
    # half-round beads across, pressed out
    for v in (92., 97.5, 134., 139.5, 262.5, 268.):
        w2 = 15. if v < 230 else 13.; sh += _capsule(UC - w2, UC + w2, v, CW - .55, 1.2) ^ box(0, 60, 0, 400, CW - 1.5, 40); sh -= _capsule(UC - w2 + .4, UC + w2 - .4, v, CW - CS - .3, .8)
    # window: the skin is cut, a ledge under it carries the lid
    lt, lb = CW - 2.9, CW - 4.1; sh -= slab(win, CW - 9, CW + 9); sh += slab(off(1.6) - win, lb, CW - CS + .2) + slab(off(1.6) - off(-2.4), lb, lt)
    sh -= copies(slab(rect(2.6, 14., 1.29), 0, 50), [P(UC + 5.2 * i, v) for v in VENTS for i in range(-3, 4)]) + copies(cyl(1.61, CW - 6, CW + 3, n=24), [P(UC + d, 73.) for d in (-12., 0., 12.)])
    sh -= move(text("0007", 2.4, 1.), P(UC, 277., CW - .25)); sh = curve(sh); vol = curve(out)
    ps = [(u, v, float(rim(v))) for u, v in COVER]; sh += union([cyl(3.7, r, r + 14, u, v, n=40) for u, v, r in ps]) ^ vol; sh -= union([cyl(1.7, 0, 60, u, v, n=32) + cyl(3.3, r + 1.5, 60, u, v, n=40) for u, v, r in ps])
    add("cover_shell", sh, "plastic_shell", job="closes the front of the thigh: 1.8 mm shell, bowed 4.5 mm, with a lip over the side walls", note="assumed", **J)
    add("cover_screw", cap_screw("M3", 8), "steel_black_oxide", [P(u, v, r + 2.0, hand(i, 31)) for i, (u, v, r) in enumerate(ps)], job="M3 x 8, holds the cover on the thigh's bosses", ex=(0, 0, 1), layer=11, cut="whole")
    add("captive_washer", washer(3.05, 6.2, .5), "steel_stainless", [P(u, v, r + 1.5) for u, v, r in ps], job="spreads the screw head on the shell and stays with the screw", ex=(0, 0, 1), layer=10, cut="whole")
    # bulb seal on both rims: foot on the rim, bulb against the bowed shell
    d = [(-1.2, 0), (1.2, 0), (1.2, 1.2)] + [(1.2 * cos(a), 1.95 + 1.2 * sin(a)) for a in np.linspace(0, pi, 9)] + [(-1.2, 1.2)]
    bulb = (poly(d).extrude(CV[1] - CV[0] - 14).rotate([90, 0, 0]).translate([0, CV[1] - 6, 0]) - box(-.45, .45, 0, 400, .9, 2.0)).refine_to_length(4.); kz = (CW - CS - WF + float(bow(U0 + 2.)) - .05) / 3.15
    add("rim_seal", bulb.warp_batch(lambda q: np.stack([q[:, 0], q[:, 1], .02 + q[:, 2] * kz + rim(q[:, 1])], 1)), "rubber_black", [P(u, 0) for u in (U0 + 2., U1 - 2.)], job="rubber strip between rim and cover: keeps dust out and stops rattle", ex=(0, 0, 1), layer=7)
    # mesh behind the vents
    mw, mh, pm, rm = 36., 16.5, 1.5, .16; W = []
    for i in range(int(mw / pm)): x = -mw / 2 + pm * (i + .5); y = np.linspace(-mh / 2, mh / 2, int(mh / pm) * 2 + 1); W.append(sweep(np.stack([np.full_like(y, x), y, rm * .95 * np.cos(pi * (y / pm + i))], 1), circle(rm, 5)))
    for j in range(int(mh / pm)): y = -mh / 2 + pm * (j + .5); x = np.linspace(-mw / 2, mw / 2, int(mw / pm) * 2 + 1); W.append(sweep(np.stack([x, np.full_like(x, y), -rm * .95 * np.cos(pi * (x / pm + j))], 1), circle(rm, 5)))
    fr = slab(rect(mw + 1.6, mh + 1.6, 1.5) - rect(mw - 2, mh - 2, 1.), -.45, .45); mesh = union(W) - fr; wm = CW - CS - .5
    add("vent_mesh", [curve(move(mesh, P(UC, v, wm)), 9.) for v in VENTS], "steel_stainless", job="woven steel mesh behind the vent slots: air out, stones and insects not in", ex=(0, 0, 1), layer=8, cut="whole")
    add("mesh_frame", [curve(move(fr, P(UC, v, wm))) for v in VENTS], "plastic_black", job="frame moulded round the mesh, glued behind the vent slots", ex=(0, 0, 1), layer=8)
    # skirt and knock pad: the pad's three stems button both on
    bp = slab(rect(34., 9.5, 4.), CW + .02, CW + 3.2, 1.4, 4).translate([UC, 73., 0]) - union([box(UC - 14, UC + 14, 73. + d - .4, 73. + d + .4, CW + 2.6, CW + 9, .3) for d in (-2.2, 0., 2.2)]); sk = 2.0; b0 = CW - CS - .04 - sk
    bp += union([cyl(1.56, b0 - .02, CW + .1, UC + d, 73., n=24) + rev([(0, b0 - 2.2), (1.2, b0 - 2.2), (2.5, b0 - .9), (2.5, b0 - .02), (0, b0 - .02)], 24).translate([UC + d, 73., 0]) for d in (-12., 0., 12.)])
    add("front_bumper", curve(bp, 2.), "rubber_black", job="rubber pad buttoned through three holes of the cover: takes the knock when the robot falls on its knees", note="assumed", ex=(0, 0, 1), layer=12)
    c_ = spline([(77.5, b0 + sk / 2), (70., b0 + sk / 2), (62., b0 + sk / 2), (55., WF + 2.0), (48., WF + 1.15), (42., WF + 1.03), (37.8, WF + 1.03)], 1.); e = np.gradient(c_, axis=0); e /= np.linalg.norm(e, axis=1)[:, None]; n_ = np.c_[e[:, 1], -e[:, 0]]; L_ = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c_, axis=0), axis=1))]
    up = 1. if n_[0][1] > 0 else -1.; fl = box(10.3, 40.1, 0, L_[-1], -sk / 2, sk / 2, 0, .3) + union([box(12., 38.4, x - .8, x + .8, 0, sk / 2 + .9, 0, .4) for x in (8., 12., 16.)]) - union([cyl(1.62, -5, 5, UC + d, L_[-1] - 4.5, n=24) for d in (-12., 0.)])
    def lay(q):
        q = np.asarray(q); s_ = L_[-1] - q[:, 1]; I = lambda A_: np.stack([np.interp(s_, L_, A_[:, k]) for k in (0, 1)], 1); m_ = I(c_) + up * q[:, 2:3] * I(n_); f_ = np.clip((m_[:, 0] - 44.) / 18., 0, 1); f_ = f_ * f_ * (3 - 2 * f_); return np.stack([q[:, 0], m_[:, 0], m_[:, 1] + rim(m_[:, 0]) - WF + bow(q[:, 0]) * f_], 1)
    add("cover_skirt", fl.refine_to_length(1.6).warp_batch(lay), "rubber_black", job="rubber skirt from the cover down to the thigh's saddle: stones and water stay away from the bus cables", note="assumed", ex=(0, 0, 1), layer=9)
    # hatch: flush lid, two hooks on the left, a quarter-turn catch on the right
    H = dict(ex=(0, 0, 1), layer=13); lu, lv = h1 - 6.2, hc[1]; lid = slab(off(-.35), CW - 1.5, CW, .3) + slab(off(-3.2) - off(-4.4), CW - 2.6, CW - 1.4)
    for v in (166., 210.): lid += box(h0 + 2.7, h0 + 4.0, v - 6, v + 6, CW - 5.6, CW - 1.4) + box(h0 + .8, h0 + 4.0, v - 6, v + 6, CW - 5.6, CW - 4.3)
    lid += cyl(3.75, CW - 2.8, CW - 1.4, lu, lv, n=40); lid -= move(text("FUSE", 3.2, 1.), P(UC - 3.4, 200., CW - .25, pi / 2)); lid = curve(lid); N = seat(lu, lv)
    lid -= move(cyl(2.05, -9, 9, n=32) + cyl(3.45, -1.05, 9, n=48), N); add("hatch_lid", lid, "plastic_shell", job="hatch over fuse and capacitors, flush with the cover: hooks under its left edge, a catch on the right", note="assumed", **H)
    add("hatch_seal", curve(slab(off(-.6) - off(-2.2), lt + .04, CW - 1.56, .15), 2.5), "rubber_black", job="rubber frame between lid and ledge: keeps spray out", ex=(0, 0, 1), layer=12)
    st = cyl(3.35, -1.03, -.05, n=48, c=.12) + (cyl(2.0, -5.85, -1., n=32) - (cyl(3., -5.9, -4.5, n=24) - box(-9, 9, -1.6, 1.6, -9, 0))) + cyl(1.42, -7.9, -5.8, n=28, c=.2) - box(-4, 4, -.5, .5, -.7, 3)
    add("latch_stud", st, "steel_stainless", [N @ rz(pi / 2)], job="quarter-turn stud with a coin slot; slot along the lid means shut", cut="whole", **H)
    add("latch_pawl", slab(rect(9.0, 5.4, 1.8).translate([1.7, 0]), -5.78, -4.52, .15) - (cyl(2.03, -9, 9, n=32) ^ box(-1.64, 1.64, -9, 9, -9, 9)), "steel_stainless", [N], job="catch that swings under the ledge", cut="whole", **H)
    add("latch_washer", ring(2.05, 3.6, -3.5, -2.88, n=40) + ring(2.05, 3.0, -4.48, -3.45, n=40), "plastic_white", [N], job="nylon washer: the stud turns stiffly and stays where it is put", cut="whole", **H)
    add("latch_nut", nut("M3").translate([0, 0, -8.28]), "steel_stainless", [N @ rz(.3)], job="M3 nut, holds the catch on the stud", cut="whole", **H)
    K = seat(UC, 207.2) @ T(0, 0, -6.2); fb, fs = strip_fuse(); add("spare_clip", move(box(-4.1, 4.1, -4, 4, -2.0, 5.2, .8, .2) - box(-3.28, 3.28, -9, 9, -2.63, 4.23) - box(-2.4, 2.4, -9, 9, -9, 0), K) - lid, "plastic_black", job="clip glued in the lid for the spare fuse", **H)
    add("spare_fuse", fb, "ceramic_tan", [K], job="spare strip fuse, at hand where it is needed; same rating as the one below it", cut="whole", note="assumed", **H); add("spare_strip", fs, "copper_tinned", [K], job="link of the spare fuse", cut="whole", **H)


def _capsule(u0, u1, v, w, r): return Manifold.hull(ball(r, 20).translate([u0, v, w]) + ball(r, 20).translate([u1, v, w]))


# ------------------------------------------------------------ tray
STAND_P = [(u, v) for v in (PW[0] + 4, PW[1] - 4) for u in (25.7, 44.6)]
STAND_S = [(u, v) for v in (SG[0] + 3.6, SG[1] - 9.8) for u in (23. + 3.2, UR - 3.2)]
RES = (39.4, 264.)              # pre-charge resistor
POST = (13.4, 255.6)            # post of the conduit clip
QUAD = (24.5, 123., 0.)        # the four knee power wires meet here, two by two
HOLD = (12.1, 31.9)            # screws of the plug holder
def tray(add, P):
    v0, v1 = 101., 283.; J = dict(ex=(0, 0, 1), layer=1)
    cs = rect(38.0, v1 - v0, 3.).translate([UC, (v0 + v1) / 2]); t = slab(cs + rect(23.4, 20., 2.).translate([22.4, 101.]), WT, WP, .25)
    for u in (11.0, 47.8): t += box(u, u + 1.2, v0 + 10, v1 - 6, WT + .3, WT + 7.0)
    t -= box(10, 13, POST[1] - 6, POST[1] + 6, WP - .001, 0)
    t -= union([cyl(1.7, -30, 0, u, v, n=32) for u, v in TRAY] + [cyl(1.5, -30, 0, *POST, n=28)] + [cyl(1.0, -30, 0, h, 97.1, n=24) for h in HOLD] + [cyl(1.25, -30, 0, RES[0] + a * 5.7, RES[1] + b * 5.5, n=24) for a, b in ((1, 1), (-1, -1))])
    for v in (128., 142., 156.): t -= slab(rect(18., 8., 3.).translate([34.5, v]), -30, 0)
    for v in (196., 209., 222.): t -= slab(rect(24., 7., 3.).translate([UC, v]), -30, 0)
    add("tray", t, "alu_machined", job="1.5 mm sheet with bent edges: carries both boards and the harness, comes out as one unit", note="assumed", **J)
    add("tray_screw", cap_screw("M3", 6), "steel_black_oxide", [P(u, v, WP + .5 + (.8 if (u, v) == TRAY[5] else 0.), hand(i, 33)) for i, (u, v) in enumerate(TRAY)], job="M3 x 6, tray to the bosses on the back wall", ex=(0, 0, 1), layer=3, cut="whole")
    add("tray_washer", washer(3.1, 7., .5), "steel_stainless", [P(u, v, WP + (.8 if (u, v) == TRAY[5] else 0.)) for u, v in TRAY], job="under the tray screw", ex=(0, 0, 1), layer=2, cut="whole")
    lb = P(16.0, 275.2, WP); add("tray_label", slab(rect(6.6, 11.4, .8), 0, .12), "plastic_yellow", [lb], job="warning label: the capacitors stay live after the plug is pulled", ex=(0, 0, 1), layer=2, cut="whole")
    fl = poly([(-.5, 1.9), (.9, 1.9), (.25, .45), (1.05, .45), (-.75, -2.1), (-.15, -.25), (-1.05, -.25)]).extrude(.03); add("tray_label_print", union(move(fl, T(0, 2.9, .12)), move(text("48 V", 1.7, .03), T(0, -1.2, .12)), move(text("F1  30 A", .95, .03), T(0, -4.0, .12))), "wire_black", [lb], job="print on the warning label", ex=(0, 0, 1), layer=2, cut="whole", note="assumed")
    so = poly([(2.6 * cos(a), 2.6 * sin(a)) for a in around(6)]).extrude(SO) - cyl(1.25, -1, 9, n=32)
    add("standoff", so, "brass", [P(u, v, WP) for u, v in STAND_P + STAND_S], job="M2.5 hexagon spacer pressed into the tray, holds the board 5.5 mm off", ex=(0, 0, 1), layer=2)
    add("board_screw", cap_screw("M2.5", 5), "steel_stainless", [P(u, v, WB1 + .4, hand(i, 34)) for i, (u, v) in enumerate(STAND_P + STAND_S)], job="M2.5 x 5, board to spacer", ex=(0, 0, 1), layer=4, cut="whole")
    add("board_washer", washer(2.6, 5., .4), "plastic_white", [P(u, v, WB1) for u, v in STAND_P + STAND_S], job="nylon washer, keeps the screw head off the tracks", ex=(0, 0, 1), layer=4, cut="whole")


# ------------------------------------------------------------ power board
FU = (186., 208.)              # the two bolts of the strip fuse
def strip_fuse():
    """middle at the origin, length along y, strip in the plane z = 0"""
    d = (FU[1] - FU[0]) / 2; st = slab(rect(6.2, 2 * d + 6., 1.) - CrossSection.circle(1.6, 28).translate([0, d]) - CrossSection.circle(1.6, 28).translate([0, -d]) - rect(4.4, 2.2, .6).translate([-2.6, 0]) - CrossSection.circle(.8, 20).translate([1.6, 0]), -.4, .4)
    b = box(-3.25, 3.25, -6.9, 6.9, -2.6, 4.2, .7, .35) - box(-2.6, 2.6, -5.6, 5.6, -1.9, 3.2, .4) - box(-3.12, 3.12, -9, 9, -.41, .41) - move(text("30", 2.8, 1.), T(0, 0, 3.95, pi / 2)); return b, st
def ring_lug(core, wide=6.0, l=12., rh=1.6):
    """crimp lug: hole at the origin, tongue on z = 0, barrel along +x, its axis at z = core + 1.25. core: radius of the bare wire in it"""
    t = .8; ro = core + .7; z = ro + .02; b = slab(CrossSection.circle(wide / 2, 32) + CrossSection([[(0, -wide / 2 * .8), (l - 6, -ro), (l - 6, ro), (0, wide / 2 * .8)]]), 0, t)
    c = cyl(ro, 0, 6.6, n=28).rotate([0, 90, 0]).translate([l - 6.6, 0, z]); c = (c ^ box(-9, 99, -9, 9, 0, 99)) - rbox(2.2, 1.1, 1.4, .3).translate([l - 3.4, 0, z + core + .25]); c -= cyl(core, 1.0, 9, n=24).rotate([0, 90, 0]).translate([l - 6.6, 0, z])
    return b + c - cyl(rh, -2, 9, n=28)
def lug_axis(u, v, w, a, core, l=12.): z = w + core + .72; return lambda x: (u + cos(a) * x, v + sin(a) * x, z)
K14, K16 = 1.0, .8                                                                # bare wire radius, 14 and 16 AWG
CAPS = [(35.8, 189. + 13.5 * i) for i in range(4)]; UM, UP_ = 13.95, 18.75
HL = [(18.3, 232., BARM, 1.42), (18.75, 219.5, BARW, 1.22)]                 # hip lugs: minus, plus (u, v, top of bar, direction)
def power(add, P, wire):
    B = dict(ex=(0, 0, 1), layer=3); C = dict(ex=(0, 0, 1), layer=4); K = dict(ex=(0, 0, 1), layer=5)
    b = slab(rect(UR - UL, PW[1] - PW[0], 1.5).translate([UC, sum(PW) / 2]), WB0, WB1) - union([cyl(1.35, -30, 0, u, v, n=28) for u, v in STAND_P] + [cyl(.45, -30, 0, u + a, v, n=12) for u, v in CAPS for a in (-2.5, 2.5)]); add("power_board", b, "pcb_black", job="shares the 48 V bus out: fuse, bulk capacitors, pre-charge", **B)
    # capacitors standing in a row
    r, h = 6.25, 25.; sleeve = rev([(r - 1.2, 0.8), (r, .8), (r, 2.0), (r - .45, 2.6), (r - .45, 3.0), (r, 3.6), (r, h - .5), (r - .5, h), (r - 1.4, h), (r - 1.4, h - .25), (r - .75, h - .25), (r - .25, h - .8), (r - .25, 3.7), (r - .7, 3.1), (r - .7, 2.5), (r - .25, 1.9), (r - .25, 1.05), (r - 1.2, 1.05)], 48)
    can = rev([(0, 1.1), (r - .27, 1.1), (r - .27, 1.9), (r - .72, 2.5), (r - .72, 3.1), (r - .27, 3.7), (r - .27, h - .82), (r - .77, h - .27), (0, h - .27)], 48) - union([box(-3.6, 3.6, -.2, .2, h - .5, h) + box(-.2, .2, -3.6, 3.6, h - .5, h)])
    stripe = (sector(r + .005, r + .06, -.35, .35, 4.2, h - 2.) - union([box(5, 8, -.9, .9, z, z + .45) for z in np.arange(6, 22, 3.2)]))
    pl = [P(u, v, WB1, a) for (u, v), a in zip(CAPS, (0, .04, -.05, .02))]
    add("capacitor_can", can - cyl(4.6, 0, 1.5, n=40), "alu_turned", pl, job="electrolytic can: feeds the current peaks of the knee, its scored top opens before it bursts. It must stand 80 V or more, the bus rises to 64 V when the knee brakes; a requirement, no part number on file", note="assumed", **C); add("capacitor_sleeve", sleeve, "heatshrink", pl, job="shrunk sleeve, insulates the can", **C)
    add("capacitor_bung", rev([(0, .25), (4.0, .25), (4.55, .5), (4.55, 1.5), (0, 1.5)], 40) - union([cyl(.35, 0, 3, x, 0, n=12) for x in (-2.5, 2.5)]), "rubber_black", pl, job="rubber bung that seals the can round the leads", **C); add("capacitor_stripe", stripe, "silkscreen", pl, job="marks the minus side", **C)
    lead = cyl(.34, -2.3, 1.49, n=12) + rev([(0, -2.2), (.7, -1.9), (1.1, -PCB - .01), (0, -PCB - .01)], 16); add("capacitor_lead", union([lead.translate([x, 0, 0]) for x in (-2.5, 2.5)]) , "copper_tinned", pl, job="leads through the board with their solder cones", cut="whole", **C)
    # strap over the row
    hull = CrossSection.batch_hull([CrossSection.circle(r + .07, 48).translate([u, v]) for u, v in CAPS]); st = hull.offset(.6, m3.JoinType.Round) - hull; sw0 = WB1 + 13.; sb = slab(st, sw0, sw0 + 6)
    add("capacitor_strap", sb, "plastic_black", job="band round the four capacitors: they stay upright when the leg stamps", **K)
    gl = [union([(cyl(2.2, WB1, WB1 + 2.4 + .5 * (i % 2), 35.8 + s * 4.6, (CAPS[i][1] + CAPS[i + 1][1]) / 2, n=20) - union([cyl(r + .01, -30, 30, u, v, n=48) for u, v in CAPS])) for s in (-1, 1)]) for i in range(3)]
    add("capacitor_glue", gl, "rubber_grey", job="silicone bead at the foot of the row, takes the shake off the leads", **C)
    # bus bars: tinned copper, 1.5 mm
    tabs = [(146., 157.), (226., 237.)]; wt = BARM
    minus = box(UM - .75, UM + .75, 146., 237., -9.2, wt, 0) + union([box(UM - .75, 22., a, b_, wt - 1.5, wt, .6) for a, b_ in tabs]) - union([cyl(1.6, -20, 9, 18.3, v, n=28) for v in (151.5, 232.)])
    hb = lambda *v: union([cyl(1.6, -20, 9, UP_, q, n=28) for q in v]); p_in = box(15.5, 22., FU[1] - 3.4, 224., BARW - 1.5, BARW, .8) - hb(219.5, FU[1]); p_out = box(15.5, 22., 160.5, FU[0] + 3.2, BARW - 1.5, BARW, .8) - hb(166., FU[0])
    add("bus_bar_minus", minus, "copper_tinned", job="minus bar, 1.5 mm tinned copper on edge, tabs bent over for the lugs", ex=(0, 0, 1), layer=5); add("bus_bar_plus_in", p_in, "copper_tinned", job="plus bar from the hip to the fuse", ex=(0, 0, 1), layer=5); add("bus_bar_plus_out", p_out, "copper_tinned", job="plus bar from the fuse to the two knee cables", ex=(0, 0, 1), layer=5)
    posts = [(18.3, 232., WB1, wt - 1.5), (UP_, 219.5, WB1, BARW - 1.5), (UP_, FU[1], WB1, BARW - 1.5), (UP_, FU[0], WB1, BARW - 1.5), (18.3, 151.5, WP, wt - 1.5), (UP_, 166., WP, BARW - 1.5)]
    for i, (u, v, a, b_) in enumerate(posts): add("bar_post", (cyl(2.9, 0, b_ - a, n=36, c=.3) - union([ring(2.45, 4, z, z + .7, n=36) for z in np.arange(1.1, b_ - a - 1.2, 1.5)]) - cyl(1.5, max(-1., b_ - a - 6), 20, n=28)) , "plastic_black", [P(u, v, a)], job="ribbed insulating post with an M3 thread, holds a bus bar off board and tray", ex=(0, 0, 1), layer=4)
    bolts = [(18.3, 232., wt + .8, 0), (UP_, 219.5, BARW + .8, 0), (18.3, 151.5, wt + 1.6, 1), (UP_, 166., BARW + 1.6, 1), (UP_, FU[1], BARW + .8, 2), (UP_, FU[0], BARW + .8, 2)]
    add("bar_bolt", cap_screw("M3", 6), "steel_stainless", [P(u, v, w + 1.1, hand(i, 32)) for i, (u, v, w, _) in enumerate(bolts)], job="M3 x 6, clamps lug and bus bar", ex=(0, 0, 1), layer=8, cut="whole")
    sw = ring(1.6, 3.3, 0, .5, n=36); add("bar_washer", sw, "steel_stainless", [P(u, v, w) for u, v, w, _ in bolts], job="flat washer on the lug", ex=(0, 0, 1), layer=7, cut="whole")
    spw = rev([(1.6, .14), (3.2, 0), (3.2, .44), (1.6, .59)], 40); add("cone_washer", spw, "steel_spring", [P(u, v, w + .5) for u, v, w, _ in bolts], job="cone spring washer: keeps the joint pressed as the copper settles", ex=(0, 0, 1), layer=7, cut="whole")
    lug = ring_lug(K14); add("hip_lug", lug, "copper_tinned", [P(u, v, w, a) for u, v, w, a in HL], job="crimped ring lug, 14 AWG, M3 hole", ex=(0, 0, 1), layer=6, cut="whole")
    # strip fuse, bolted from bar to bar
    Mf = P(UP_, sum(FU) / 2, BARW + .4); fb, fs = strip_fuse(); add("fuse_body", fb, "ceramic_tan", [Mf], job="body of the bolt-down strip fuse, 30 A: opens when a knee cable is crushed. It must break 70 V or more, the bus rises to 64 V when the knee brakes; that rating is a requirement, no part number on file", note="assumed", ex=(0, 0, 1), layer=6, cut="yes"); add("fuse_strip", fs, "copper_tinned", [Mf], job="link of that fuse with a bolt hole at each end and a neck in the middle that melts", note="assumed", ex=(0, 0, 1), layer=6, cut="whole")
    add("power_print", union([move(text(q_, h_, .03), P(u, v, WB1, a)) for q_, h_, u, v, a in (("C1", 1.1, 28.4, 234.4, 0), ("C4", 1.1, 28.4, 184.2, 0), ("Q1 Q2", 1.0, 44.8, 211.1, 0), ("D1", 1.0, 43.0, 197.2, pi / 2), ("PWR 0007", 1.2, 23.3, 214.4, pi / 2))]), "silkscreen", job="names of the parts on the power board", cut="whole", **C)
    # three link wires to the signal board, and a heat sensor on the second capacitor
    for i, col in enumerate(("wire_white", "wire_yellow", "wire_blue")):
        a_, b_ = (43.7 + 1.35 * i, 190.0), (45.0, 162.0 + 1.75 * (2 - i)); xx = 46.0 + .55 * i; wire("link_wire", [(*a_, WB1 + .85), (a_[0], a_[1] - .4, WB1 + 2.2), (a_[0], a_[1] - 1.8, WB1 + 4.), (a_[0], 185.6, WB1 + 4.6 + .4 * i), (46.4 + .0 * i, 177. - 1.2 * i, WB1 + 4.4 + 1.2 * (i - 1)), (46.4, 170. - .6 * (2 - i), WB1 + 3.4 + 1.15 * (i - 1)), (b_[0] + .6, b_[1] + 1.4, WB1 + 2.2), (*b_, WB1 + .85)], .4, col, ("fuse", "voltage", "heat")[i] + " signal from power board to signal board, 28 AWG", n=8, ex=(0, 0, 1), layer=6)
        add("link_joint", rev([(0, 0), (.62, 0), (.55, .25), (.42, .6), (0, .8)], 14), "solder", [P(*a_, WB1), P(*b_, WB1)], job="solder joint of a link wire", cut="whole", **C)
    # small parts: right lane and under the bundle
    so8 = ic_so(3., 3., 1.1, 4, .65) - ic_leads(3., 3., 4, .65); add("mosfet", so8, "ic_black", [P(44.5, v, WB1) for v in (214.6, 218.5)], job="switches the pre-charge resistor off the bus once the capacitors are full", **C); add("mosfet_leads", ic_leads(3., 3., 4, .65), "copper_tinned", [P(44.5, v, WB1) for v in (214.6, 218.5)], job="leads of the switch, soldered", cut="whole", **C)
    add("tvs_diode", rbox(2.6, 4.3, 2.2, .25), "ic_black", [P(44.9, v, WB1 + .12) for v in (194., 200.5)], job="clips voltage spikes when the knee brakes", **C); add("tvs_foot", union([box(-.75, .75, s * 2.5 - .55, s * 2.5 + .55, 0, .12), box(-.75, .75, s * 2.36 - .18, s * 2.36 + .18, 0, 1.1)]) if False else union([box(-.75, .75, s * 2.35 - .7, s * 2.35 + .7, 0, .12) for s in (-1, 1)]), "copper_tinned", [P(44.9, v, WB1) for v in (194., 200.5)], job="solder feet of the clamp diode", cut="whole", **C)
    ch = [(25.7 + dx, v, a) for v, dx, a in ((192, -1.5, pi / 2), (192, 1.2, pi / 2), (197., 0, 0), (199.2, 0, 0), (216.5, -1.5, pi / 2), (216.5, 1., pi / 2), (222, 0, 0), (224.4, 0, 0))] + [(44.9, v, 0) for v in (206., 208.2)]; passives(add, P, ch, C)


def ic_so(l, w, h, n, p): return rbox(w, l, h - .1, .12).translate([0, 0, .1])
def ic_leads(l, w, n, p):
    a = union([box(-.2, .2, -.0, 1.15, 0, .16) + box(-.2, .2, -.05, .14, 0, .75) + box(-.2, .2, -.4, .1, .6, .75) for _ in (0,)]); y = [(i - (n - 1) / 2) * p for i in range(n)]
    return union([move(a, T(s * (w / 2 + .02), q, 0, -s * pi / 2)) for q in y for s in (1, -1)])
def passives(add, P, places, C):
    M = [P(u, v, WB1, a) for u, v, a in places]; A_, B_ = M[::2], M[1::2]
    end = union([rbox(.35, .82, .62, .05).translate([s * .64, 0, .02]) for s in (-1, 1)]) + union([Manifold.hull_points(np.array([(s * .8, y, 0) for y in (-.45, .45)] + [(s * 1.15, y, 0) for y in (-.45, .45)] + [(s * .81, y, .4) for y in (-.4, .4)])) for s in (-1, 1)])
    add("chip_capacitor", rbox(.94, .8, .6, .05).translate([0, 0, .03]), "ceramic_tan", A_, job="0603 ceramic capacitor, smooths a supply pin", **C); add("chip_resistor", rbox(.94, .8, .42, .04).translate([0, 0, .03]), "ic_black", B_, job="0603 resistor, sets a level", **C)
    add("chip_ends", end, "solder", M, job="end caps and solder fillets of a chip part", cut="whole", **C)


# ------------------------------------------------------------ signal board
def jst(add, P, places, n, job):
    """side entry header 1.25 mm pitch with its plug pushed in. Local: mouth and wires to +y, board edge at y = 0"""
    w = 1.25 * (n - 1) + 4.5; X = [(i - (n - 1) / 2) * 1.25 for i in range(n)]; hd = box(-w / 2, w / 2, -4.6, .2, .05, 4.1, .2, .15) - box(-w / 2 + .8, w / 2 - .8, -3.4, 3, .8, 3.5) - box(-w / 2 + 1.6, w / 2 - 1.6, -2.4, 3, 3, 9)
    pg = box(-w / 2 + .85, w / 2 - .85, -3.3, 1.8, .85, 3.45, .15) + box(-w / 2 + 1.7, w / 2 - 1.7, -2.2, 1.2, 3.4, 4.0, .2) - union([box(x - .57, x + .57, -1., 3, 1.45, 2.75) for x in X]) - box(-w / 2 + 2, w / 2 - 2, .2, .6, 3.7, 5)
    ft = union([box(x - .2, x + .2, -5.7, -4.6, 0, .25) for x in X] + [box(s * (w / 2 - .5) - .5, s * (w / 2 - .5) + .5, -2.6, -.6, 0, .05) for s in (-1, 1)])
    add("header", hd, "plastic_white", places, job=job + ": header on the board", ex=(0, 0, 1), layer=4); add("header_feet", ft, "solder", places, job="soldered feet of the header", cut="whole", ex=(0, 0, 1), layer=4); add("plug", pg, "plastic_black", places, job=job + ": plug with a latch", ex=(0, 0, 1), layer=5)
J_TOP = (30.4, 39.8); J_SIDE = (141., 131.); JZ = WB1 + 2.1                     # J1, J2 on the upper edge (u); J3, J4 on the left edge (v); height of their wires
MC = (37.6, 142.6); TRX = [(42.2, 151.2), (42.4, 125.6)]; ACC = (34.6, 131.4)
def signal(add, P):
    B = dict(ex=(0, 0, 1), layer=3); C = dict(ex=(0, 0, 1), layer=4); u0 = 23.
    b = slab(rect(UR - u0, SG[1] - SG[0], 1.5).translate([(UR + u0) / 2, sum(SG) / 2]), WB0, WB1) - union([cyl(1.35, -30, 0, u, v, n=28) for u, v in STAND_S]); add("signal_board", b, "pcb_green", job="reads fuse, voltage, heat and shake of the thigh and passes the bus on", **B)
    q = 7.; mc = MC; body = rbox(q, q, 1.4, .12).translate([0, 0, .1]) - cyl(.45, 1.42, 3, -2.6, 2.6, n=20) - move(text("32", 1.6, 1.), T(0, 0, 1.45)); a = union([box(-.11, .11, .2, 1.0, 0, .14), box(-.11, .11, .14, .28, 0, .75), box(-.11, .11, -.2, .2, .62, .75)])
    leads = union([move(a, T(0, 0, 0, s * pi / 2) @ T((i - 5.5) * .5, q / 2)) for s in range(4) for i in range(12)])
    add("microcontroller", body - leads, "ic_black", [P(*mc, WB1, .0)], job="48 leg controller: watches the bus and talks to the head", note="assumed", **C); add("microcontroller_leads", leads, "copper_tinned", [P(*mc, WB1)], job="48 legs at 0.5 mm, soldered", cut="whole", **C)
    add("accelerometer", rbox(3., 2.5, .9, .06) - cyl(.18, .88, 3, -1.1, .85, n=12), "ic_black", [P(*ACC, WB1 + .06)], job="three axis accelerometer: tells which way the thigh leans", note="assumed", **C); add("accelerometer_pads", union([box(x - .15, x + .15, s * 1.15 - .25, s * 1.15 + .25, 0, .06) for x in (-1.1, -.37, .37, 1.1) for s in (-1, 1)]), "solder", [P(*ACC, WB1)], job="solder under the sensor", cut="whole", **C)
    tr = TRX; add("bus_transceiver", ic_so(4.9, 3.9, 1.5, 4, 1.27) - ic_leads(4.9, 3.9, 4, 1.27), "ic_black", [P(u, v, WB1, pi / 2) for u, v in tr], job="drives one CAN pair", note="assumed", **C); add("transceiver_leads", ic_leads(4.9, 3.9, 4, 1.27), "copper_tinned", [P(u, v, WB1, pi / 2) for u, v in tr], job="legs of the driver, soldered", cut="whole", **C)
    add("crystal", rbox(3.2, 2.5, .75, .15) + rbox(2.7, 2., .85, .2), "steel_stainless", [P(31.4, 149.6, WB1)], job="16 MHz clock", note="assumed", **C); add("inductor", rbox(5., 5., 2.9, .5) - copies(cyl(.6, -1, 4, n=16), [T(2.7 * sx, 2.7 * sy) for sx in (-1, 1) for sy in (-1, 1)]), "ceramic_grey", [P(33.0, 120.8, WB1)], job="stores energy of the 48 V to 5 V step-down supply", **C)
    add("regulator", rbox(3., 3., .9, .06), "ic_black", [P(38.4, 120.6, WB1)], job="step-down converter", **C)
    ch = [(35.2, 150.6, 0), (38., 150.6, 0), (31.2, 145.8, pi / 2), (31.2, 142.8, pi / 2), (31.2, 139.8, pi / 2), (31.2, 136.6, pi / 2), (36., 136.2, 0), (39., 136.2, 0), (38.2, 131.6, pi / 2), (34.4, 128., 0), (31., 131., pi / 2), (31., 127.6, pi / 2), (37.6, 124.6, 0), (29.2, 121., pi / 2), (35.4, 116.4, 0), (38.8, 116.4, 0), (31.4, 153.6, 0), (34.6, 153.6, 0), (45.6, 146.4, pi / 2), (40., 129.2, 0)]; passives(add, P, ch, C)
    hx_ = [((i - 2) * 1.27, (j - .5) * 1.27) for i in range(5) for j in (0, 1)]; add("debug_header", box(-3.4, 3.4, -1.7, 1.7, .05, 2.4, .2, .15) - box(-3.0, 3.0, -1.3, 1.3, 1.2, 9) - box(-.6, .6, 1., 3, 1.2, 9), "plastic_black", [P(43.2, 132., WB1)], job="10 way 1.27 mm header: program and listen, hatch open", **C); add("debug_pins", union([box(x - .2, x + .2, y - .2, y + .2, 1.21, 2.3) for x, y in hx_] + [box(x - .2, x + .2, sg * 1.71 - (0 if sg > 0 else .6), sg * 1.71 + (.6 if sg > 0 else 0), 0, .2) for x, _ in hx_[::2] for sg in (-1, 1)]), "gold", [P(43.2, 132., WB1)], job="pins and feet of that header", cut="whole", **C)
    led = rbox(1.6, .8, .7, .08); add("led", led, "plastic_yellow", [P(45.4, v, WB1) for v in (136.6, 139.2, 141.8)], job="lamp seen through the hatch: bus on, fuse blown, controller alive", **C)
    add("test_pad", cyl(.55, 0, .035, n=20), "gold", [P(24.6 + 1.9 * i, 149.4, WB1) for i in range(3)] + [P(33.4 + 1.9 * i, 158.2, WB1) for i in range(4)], job="gold pad for a test needle", cut="whole", **C)
    jst(add, P, [P(u, SG[1], WB1) for u in J_TOP] + [P(u0, v, WB1, pi / 2) for v in J_SIDE], 4, "4 way 1.25 mm connector")
    # text: printed
    tx = union([move(text(s, h, .03), P(u, v, WB1, a)) for s, h, u, v, a in (("J1 HIP", 1.1, 30.6, 160.8, 0), ("J2 SENS", 1.1, 38.8, 160.8, 0), ("J3 KNEE", 1.0, 26.6, 146.6, 0), ("J4 ANKLE", 1.0, 26.6, 125.4, 0), ("IO 0007", 1.2, 46.2, 124.8, pi / 2))])
    add("board_print", tx, "silkscreen", job="names the plugs", cut="whole", **C)


# ------------------------------------------------------------ harness
def conduit_path():
    """clip at (25, .., WC), over to the middle, straight up through the port, one quarter arc into the bore, then forward to the connector"""
    v = np.arange(C0 - 16, VH - R_ELB, 1.); f = np.clip((v - C0) / 36., 0, 1); a = np.linspace(0, pi / 2, 28)
    c = [(25. + (UC - 25.) * k * k * (3 - 2 * k), x, WC) for x, k in zip(v, f)] + [(UC, VH - R_ELB + R_ELB * sin(q), WC + R_ELB * (1 - cos(q))) for q in a]; return np.array(c + [(UC, VH, WC + R_ELB + d) for d in (1., 2.)])
AX = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1.]])          # local x = u, y = w, z = -v: for things drawn across the bundle
def tie_mount(r, h, w=2.4):
    """saddle for one tie: base on z = 0, the bundle (radius r) runs along y at height h"""
    b = slab(rect(6.2, 8.4, 1.4), 0, 1.5, .3) + box(-3.1, 3.1, -2.9, 2.9, 0, h - .3, .5); b -= cyl(r + .02, -9, 9, n=40).rotate([90, 0, 0]).translate([0, 0, h]); return b - ring(r - .1, r + 1.0, -w / 2 - .12, w / 2 + .12, n=40).rotate([90, 0, 0]).translate([0, 0, h]) if h - r - 1.0 > .4 else b
def pclip(r, w=7., foot=7.1):
    """steel band round radius r (axis z), foot to -x at the bottom"""
    t = .9; b = cyl(r + t, -w / 2, w / 2, n=64) + box(-r - foot, 0, -r - t, -r + t, -w / 2, w / 2) - cyl(r, -9, 9, n=64); f = box(-r - foot - 1, 0, -r - 9, 9, -w / 2 - 1, w / 2 + 1); return b - box(-r - foot - 2, -r * .1, -r - .02, -r + .02, -9, 9) - cyl(1.6, -20, 20, n=28).rotate([90, 0, 0]).translate([-r - 4.3, 0, 0])


def harness(add, P, wire, pair, tie):
    H = dict(ex=(0, 0, 1), layer=5); c = conduit_path(); _, t, U, W = frames(c, up=(1, 0, 0)); at = lambda v: int(np.argmin(np.abs(c[:50, 1] - v))); e = len(c) - 1
    off = lambda o, lo, st=6: [tuple(c[i] + o[0] * U[i] - o[1] * W[i]) for i in list(range(lo, e, st)) + [e]]                        # W looks to the back
    # conduit and what holds it
    i0 = at(C0 - 7); d = spline(c[i0:], .5); q = np.arange(len(d)) % 6; k = np.where(q < 3, 1., .88); up = (1, 0, 0)
    add("conduit", sweep(d, circle(CO, 28), up=up, scale=k) - sweep(np.vstack([c[i0 - 2:i0], spline(c[i0:], 1.), c[-1:] + (0, 0, 2)]), circle(CI, 24), up=up), "plastic_black", job=f"ribbed hose, 10 mm bore: takes the harness up inside the beam, through the hip spool into its bore, bend radius {R_ELB:.0f} mm", cut="yes", ex=(0, 0, 1), layer=6)
    add("conduit_bush", rev([(CI - .2, -1.), (CO + .5, -1.), (CO + .5, -.02), (CI - .07, -.02), (CI - .07, 1.8), (CI - .2, 1.8)], 48), "rubber_black", [P(25., C0 - 7, WC) @ np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 1.]])], job="rubber bush in the mouth of the hose: no sharp edge on the wires", ex=(0, 0, 1), layer=6)
    r = CO + 1.1; M = P(25., POST[1], WC) @ AX; add("conduit_clip", pclip(r), "steel_stainless", [M], job="P-clip, 0.9 mm band: holds the hose where the bend begins", ex=(0, 0, 1), layer=7, cut="whole")
    ln = rev([(CO + .04, -3.6), (r - .02, -3.6), (r - .02, 3.6), (CO + .04, 3.6)], 64) + rev([(r - .5, -4.5), (r + .8, -4.5), (r + .8, -3.55), (r - .5, -3.55)], 64) + rev([(r - .5, 3.55), (r + .8, 3.55), (r + .8, 4.5), (r - .5, 4.5)], 64); add("clip_rubber", ln - box(-30, 0, -r - 3, -r + 1.6, -9, 9), "rubber_black", [M], job="rubber lining of the clip: grips the hose without cutting it", ex=(0, 0, 1), layer=7)
    fz = WC - r - .9; add("clip_post", poly([(3.1 * cos(a), 3.1 * sin(a)) for a in around(6)]).extrude(fz - WP) - cyl(1.5, .5, 20, n=28), "alu_turned", [P(*POST, WP, .5)], job="hexagon post, carries the clip above the tray", ex=(0, 0, 1), layer=5); add("clip_screw", cap_screw("M3", 6), "steel_black_oxide", [P(*POST, fz + 1.8, hand(0, 35))], job="M3 x 6, closes the clip", ex=(0, 0, 1), layer=8, cut="whole")
    # grommet in the port of the hip spool: flat flange outside, inside a flange that follows the bore
    turn = lambda b: move(b, P(UC, VH, WC) @ np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1.]])); core = cyl(PORT_R - .04, 23.0, TBS + .1, n=64) + cyl(12., TBS + .02, TBS + 1.5, n=64, c=.3); R1 = HIP["ri"]
    gm = turn(core) + (turn(cyl(12., 15., 26., n=64)) ^ move(ring(R1 - 1.5, R1 - .02, -30, 30, n=160), P(UC, VH, WC))); gm -= turn(cyl(CO + .02, 0, 60, n=64)) + move(cyl(R1 - 1.5, -30, 30, n=160), P(UC, VH, WC)); add("port_grommet", gm, "rubber_black", job="rubber grommet in the port of the hip spool: the hose does not rub on metal", ex=(0, 1, 0), layer=3, note="assumed")
    # power pair, hip to bus bars
    ax = [lug_axis(*h, K14) for h in HL]; j = at(248.); z = [a(0)[2] for a in ax]
    blk = [ax[0](12.2), ax[0](14.5)] + off(BLK, j + 4); red = [ax[1](12.2), ax[1](14.5), (25.2, 238.5, 2.2)] + off(RED, j)
    pb = wire("hip_wire_minus", blk, R14, "wire_black", "minus of the 48 V bus, 14 AWG silicone wire, hip to bus bar", **H); pr = wire("hip_wire_plus", red, R14, "wire_red", "plus of the 48 V bus, 14 AWG silicone wire, hip to bus bar", **H)
    ends(add, P, [(h, K14, R14, 12., q_) for h, q_ in zip(HL, (pb, pr))])
    side = lambda v: 1.4 * (lambda x: x * x * (3 - 2 * x))(np.clip((253. - v) / 9., 0, 1))                      # the thin wires step to the right, clear of the minus lug
    # three signal pairs: CAN, sensor, supply of the sensor
    top = lambda u: [(u, SG[1] - .9, JZ), (u, SG[1] + 1.2, JZ), (u, SG[1] + 2.9, JZ)]; low = {0: (24.75, -3.3), 1: (27.05, -3.3), 2: (25.9, -5.35)}; paths = []
    for g, (o, u, col, jb) in enumerate(((PA, J_TOP[0] - 1.25, ("wire_white", "wire_blue"), "CAN pair from the head, twisted"), (PB, J_TOP[1] - 1.25, ("wire_yellow", "wire_white"), "pair of the hip sensor, twisted"), (PC, J_TOP[1] + 1.25, ("wire_red", "wire_black"), "5 V supply of the hip sensor, twisted"))):
        lu, lw = low[g]; via = [((26.4, 176.5, -5.2), (31.6, 176.5, -5.0), (34.2, 176.0, -7.7))[g]]; pts = top(u) + via + [(lu, v, lw) for v in (186., 200., 214., 226., 235.)] + [(q_[0] + side(q_[1]), *q_[1:]) for q_ in off(o, at(244.), 4)]; paths.append(pair("signal_wire", pts, (-.625, 0, 0), (.5, 0, 0), col, jb + ", 26 AWG", **H))
    B = np.array([(25.9, v, -4.05) for v in np.arange(180., 236., 1.)]); rb = 2.49
    for v, base, tm in ((209., WB1, 0), (190.5, None, 0), (228., None, 0)):
        add("cable_tie", cable_tie(rb, 2.4, .8), "plastic_black", [on((25.9, v, -4.05), (0, 1, 0), -pi / 2)], job="ties the signal bundle, every 20 mm", ex=(0, 0, 1), layer=7, cut="whole")
        if base is not None: add("tie_mount", tie_mount(rb, -4.05 - base - .25), "plastic_white", [P(25.9, v, base + .25)], job="saddle for a cable tie", ex=(0, 0, 1), layer=5); add("mount_tape", slab(rect(6.0, 8., 1.2), 0, .25), "foam_grey", [P(25.9, v, base)], job="adhesive foam under the saddle", ex=(0, 0, 1), layer=5)
    # wire numbers on shrunk sleeves
    for nm, a, b_, rr, tx in (("hose_label", 268.5, 276., CO, "W105"),):
        i1, i2 = [int(np.argmin(np.abs(np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))] - (q_ - c[0][1])))) for q_ in (a, b_)]; g_ = c[i1:i2 + 1]; add(nm, sweep(g_, circle(rr + .42, 40), up=(1, 0, 0)) - sweep(c[i1 - 1:i2 + 2], circle(rr + .02, 40), up=(1, 0, 0)), "plastic_white", job="sleeve with the harness number", ex=(0, 0, 1), layer=7, cut="whole")
        ss = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]; sm_ = (ss[i1] + ss[i2]) / 2; bt = text(tx, 2.2, .05).refine_to_length(.5)
        def bend(v): v = np.asarray(v); q_ = sm_ + v[:, 0]; I = lambda A_: np.stack([np.interp(q_, ss, A_[:, k_]) for k_ in range(3)], 1); a_ = v[:, 1] / rr; h_ = (rr + .425 + v[:, 2])[:, None]; return I(c) + h_ * (np.cos(a_)[:, None] * -I(W) + np.sin(a_)[:, None] * -I(U))
        add("hose_label_print", bt.warp_batch(bend), "wire_black", job="harness number W105", ex=(0, 0, 1), layer=7, cut="whole")
    # shield: braid round the three pairs, its tail to the earth lug on the tray screw
    m = np.array(PA) + PB + PC; m = m / 3; sc = c[at(243.5):at(258.)] + np.array([m[0], 0, m[1]]); sc[:, 0] += side(sc[:, 1]); sc = spline(sc, .6); sh = []
    for sg in (1, -1):
        for a in around(9): sh.append(sweep(lay_along(sc, 2.6, sg * 13., a, up=(1, 0, 0)), [(-.3, -.05), (.3, -.05), (.3, .05), (-.3, .05)], up=(1, 0, 0)))
    add("shield_braid", union(sh), "copper_tinned", job="shield round the signal pairs: keeps the noise of the power pair out", ex=(0, 0, 1), layer=5, cut="whole")
    lt = TRAY[5]; an = math.atan2(3.6, -7.2); lx_ = lug_axis(*lt, WP, an, .9, 10.6); tl = [(28.3, 245.2, -7.6), (29.4, 245.9, -10.6), lx_(11.6), lx_(9.6), lx_(7.4)]
    T_ = spline(tl, .5); add("shield_tail", union([sweep(lay_along(T_, .42, 6., a), circle(.4, 8)) for a in around(5)] + [sweep(T_, circle(.3, 8))]), "copper_tinned", job="tail of the shield, twisted together", ex=(0, 0, 1), layer=5, cut="whole")
    add("earth_lug", ring_lug(.9, 5.8, 10.6), "copper_tinned", [P(*lt, WP, an)], job="earth lug under a tray screw: shield to thigh", ex=(0, 0, 1), layer=3, cut="whole")
    knee_wires(add, P, wire, pair); hip_plug(add, P, c); precharge(add, P, wire)


def ends(add, P, L_):
    """what sits in and on the barrels of crimp lugs: bare strands, and a shrunk sleeve that runs on over the first stretch of the wire"""
    for (u, v, w, a), core, r, l, path in L_:
        z = w + core + .72; M = P(u, v, z, a) @ ry(pi / 2); st = union([cyl(core * .32, l - 5.5, l + .17, core * .64 * cos(q), core * .64 * sin(q), n=10) for q in around(6)] + [cyl(core * .32, l - 5.5, l + .17, n=10)])
        add("bare_strands", st, "copper_tinned", [M], job="bare strands pressed in the barrel of the lug", ex=(0, 0, 1), layer=6, cut="whole")
        q = path if np.linalg.norm(path[0] - (M[:3, 3])) < np.linalg.norm(path[-1] - M[:3, 3]) else path[::-1]; k = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; q = q[k < 5.5]
        b = move(rev([(core + .72, l - 2.4), (core + 1.0, l - 2.4), (core + 1.0, l - .3), (r + .3, l + .5), (r + .3, l + .9), (r + .03, l + .9), (r + .03, l + .5), (core + .72, l + .1)], 24), M); add("lug_sleeve", b + (sweep(q, circle(r + .3, 16)) - sweep(np.vstack([2 * q[:1] - q[1:2], q, 2 * q[-1:] - q[-2:-1]]), circle(r + .03, 16))), "heatshrink", job="shrink sleeve over barrel and wire: takes the shake off the crimp", ex=(0, 0, 1), layer=6, cut="whole")


def knee_wires(add, P, wire, pair):
    H = dict(ex=(0, 0, 1), layer=5); PINS = ((5., 1.0, 1.35), (0., 1.0, 1.35), (-3.6, .45, .68), (-5.6, .45, .68)); C1, C2 = 10., 13.2
    ins = [cyl((R16 if r > .9 else RS + .06) + .06, C1 - .4, 20, x, 0, n=24) for x, r, _ in PINS]; ribs = [box(x - .3, x + .3, s_ * 2.5 - .25, s_ * 2.5 + .25, 3.2, 8.4) for x in np.arange(-6, 6.6, 1.5) for s_ in (-1, 1)]
    b = slab(rect(13.9, 3.4, .5), -5.9, .2, .25) + slab(rect(15.5, 5., .8), 0, C1, .25) - union([cyl(o + .01, -4.9, C1 - .3, x, 0, n=28) + cyl(r + .02, -7, -4, x, 0, n=28) for x, r, o in PINS] + ins + ribs)
    F = [np.array([[1, 0, 0, u], [0, 0, 1, v], [0, -1, 0, w], [0, 0, 0, 1.]]) for u, v, w in XT]                                    # local x = u, z = v, y = -w
    add("knee_plug", b, "plastic_yellow", F, job="XT30(2+2) socket half on the live side: its nose goes into the shroud of the knee cable, no finger meets 48 V", **H); add("knee_plug_cap", slab(rect(14.7, 4.6, .8), C1 + .02, C2, .3) - union(ins), "plastic_yellow", F, job="cap over the solder cups", **H)
    def sock(r, o, c_): return cyl(o, -4.8, C1 - .4, n=28, c=.06) - cyl(r + .01, -6, 1.4, n=24) - cyl(c_, 5.4, 20, n=20) - box(-3, 3, -3, 0, 7.4, 20) - box(-.1, .1, -3, 3, -6, 0) - box(-3, 3, -.1, .1, -6, 0)
    add("power_socket", sock(1., 1.35, K16 + .02), "gold", [f @ T(x, 0) for f in F for x in (5, 0)], job="split spring socket for a 2 mm pin, solder cup behind", cut="whole", **H); add("signal_socket", sock(.45, .68, .3), "gold", [f @ T(x, 0) for f in F for x in (-3.6, -5.6)], job="split socket for a 0.9 mm pin", cut="whole", **H)
    add("cup_solder", union([cyl(K16 - .02, 5.5, C1 - .12, n=16), rbox(1.7, 1.5, 1.9, .5).translate([0, -.2, 7.5]) ^ cyl(1.3, 0, 20, n=24)]), "solder", [f @ T(x, 0) for f in F for x in (5, 0)], job="wire soldered into the cup", cut="whole", **H)
    # holder of the two plugs: three printed parts on two long screws
    v0, v1 = 93.6, 100.6; hu = [u for u in HOLD]; pk = [box(XT[0][0] - 7.8, XT[0][0] + 7.8, 80, 120, w - 2.53, w + 2.53, 0) for w in (-7., 7.)]; bl = lambda a, b_, u0=10.25, u1=33.75: box(u0, u1, v0, v1, a, b_, .8, .25) - union(pk + [cyl(1.05, -40, 40, h, 97.1, n=24) + cyl(2.12, 8.6, 40, h, 97.1, n=32) for h in hu])
    add("plug_holder_base", bl(WP, -7.03) - box(15.5, 28.5, 80, 120, WP - 1, -13.), "plastic_black", job="lower part of the plug holder, stands on the tray", ex=(0, 0, 1), layer=2, note="assumed"); add("plug_holder_middle", bl(-6.97, 6.97) - union([slab(rect(3.4, 9., 1.2), -20, 20).transform((np.array([[1, 0, 0, u], [0, 0, 1, 97], [0, -1, 0, 0], [0, 0, 0, 1.]]))[:3]) for u in (17.5, 22., 26.5)]), "plastic_black", job="spacer between the two plugs", ex=(0, 0, 1), layer=5, note="assumed")
    add("plug_holder_cap", (bl(7.03, 8.6) + (box(13.8, 30.2, v0, v1, 7.03, 11.2, .8, .4) - union(pk))) - move(text("KNEE  ANKLE", 1.7, 1.), P(22., 97.1, 10.95)) - union([cyl(2.12, 8.6, 40, h, 97.1, n=32) for h in hu]), "plastic_black", job="cap that clamps both plugs: a pull on the cable ends here", ex=(0, 0, 1), layer=7, note="assumed")
    add("holder_washer", washer(2.1, 4.1, .3), "steel_stainless", [P(h, 97.1, 8.6) for h in hu], job="under the holder screw", ex=(0, 0, 1), layer=8, cut="whole"); add("holder_screw", cap_screw("M2", 30, 22.), "steel_stainless", [P(h, 97.1, 8.9, hand(i, 36)) for i, h in enumerate(hu)], job="M2 x 30, through all three parts of the holder", ex=(0, 0, 1), layer=9, cut="whole")
    add("clinch_nut", cyl(1.9, WT - 2.2, WT, n=36, c=.2) - cyl(1.0, -40, 0, n=28), "steel_stainless", [P(h, 97.1) for h in hu], job="M2 nut pressed into the tray from behind", ex=(0, 0, -1), layer=1)
    # four power wires: plug, two by two through the ties, lug. The pin at +5 is minus, the middle one plus (as the board has it)
    LU = {("minus", 0): (18.3, 151.5, BARM, -.28), ("minus", 1): (18.3, 151.5, BARM + .8, -1.06), ("plus", 0): (UP_, 166., BARW, -pi / 2 - .05), ("plus", 1): (UP_, 166., BARW + .8, -pi / 2 + .74)}; en = []
    for i, (u, v, w) in enumerate(XT):
        for nm, x, qx, col in (("minus", 5., 1.6, "wire_black"), ("plus", 0., -1.6, "wire_red")):
            lu = LU[(nm, i)]; ax = lug_axis(*lu, K16, 11.); qz = 1.62 if w > 0 else -1.62; far = [(31.9, 144.2, -4.4), (30.0, 137., -3.4)][::-1] if (nm, i) == ("minus", 0) else [(26.6, 133.5, .2)] if (nm, i) == ("minus", 1) else []
            pts = [(u + x, v + C1 - .1, w), (u + x, v + 15.5, w * .97)] + [(QUAD[0] + qx, QUAD[1] + d, qz) for d in (-2., 1.5, 5.)] + far + [ax(12.6 if (nm, i) == ("minus", 0) else 13.6), ax(11.4)]
            en.append((lu, K16, R16, 11., wire(f"knee_wire_{nm}", pts, R16, col, f"{nm} of the 48 V bus to a knee plug, 16 AWG silicone wire", **H)))
    ends(add, P, en); add("knee_lug", ring_lug(K16, 5.8, 11.), "copper_tinned", [P(u, v, w, a) for u, v, w, a in LU.values()], job="crimped ring lug, 16 AWG, M3 hole", ex=(0, 0, 1), layer=6, cut="whole")
    for d in (-1., 3.4): add("cable_tie", cable_tie(3.2, 2.4, .9, square=(6.7, 6.7)), "plastic_black", [on((QUAD[0], QUAD[1] + d, 0), (0, 1, 0), -pi / 2)], job="ties the four knee power wires in a square", ex=(0, 0, 1), layer=7, cut="whole")
    # CAN pairs from the left edge of the signal board into the thin sockets
    for i, (u, v, w) in enumerate(XT):
        jv = J_SIDE[1 - i]; x = 17.4 if i == 0 else 14.6; pts = [(23.9, jv, JZ), (20.6, jv, JZ)] + [(x + 1.1, jv - 2.6, JZ - .1), (x, jv - 6.4, JZ - .1)] + ([(17.4, 114., -7.4)] if i == 0 else [(14.6, 126., JZ + 1.), (16., 118., 0.6)]) + [(u - 4.6, v + 15., w), (u - 4.6, v + C1 - .1, w)]
        pair("knee_signal_wire", pts, (0, .625, 0), (1., 0, 0), ("wire_white", "wire_blue"), "CAN pair to one knee plug, twisted, 26 AWG", ramp=4., pitch=8., **H)


def precharge(add, P, wire):
    """25 ohm in an aluminium case, screwed to the tray, which takes the heat"""
    u, v = RES; H = dict(ex=(0, 0, 1), layer=4); b = box(-7.2, 7.2, -7.6, 7.6, 0, 1.7, .6, .15) + slab(rect(10.4, 15.2, .8), 0, 8.0, .4); b += union([box(x - .45, x + .45, -7.4, 7.4, 7.5, 8.9, 0, .1) for x in np.arange(-4.2, 4.3, 1.68)])
    b -= union([cyl(1.4, -1, 9, sx * 5.7, sy * 5.5, n=24) + cyl(2.6, 1.7, 20, sx * 5.7, sy * 5.5, n=24) for sx, sy in ((1, 1), (-1, -1))]) + cyl(3.0, -20, 20, n=32).rotate([90, 0, 0]).translate([0, 0, 4.2]); add("precharge_case", b, "alu_anodised_black", [P(u, v, WP)], job="case of the pre-charge resistor: fills the capacitors slowly, so the plug does not spark", note="assumed", **H)
    core = cyl(2.98, -7.7, 7.7, n=32).rotate([90, 0, 0]).translate([0, 0, 4.2]); add("precharge_core", core, "ceramic_tan", [P(u, v, WP)], job="wound ceramic core, set in cement", **H)
    tg = union([cyl(.6, 7.7, 9.6, n=14).rotate([-90, 0, 0]).translate([0, 0, 4.2]), slab(rect(2.6, 4.2, .8) - CrossSection.circle(.65, 16).translate([0, .8]), 3.8, 4.4).translate([0, 11.2, 0])]); add("precharge_tag", tg, "copper_tinned", [P(u, v, WP), P(u, v, WP, pi)], job="solder tag of the resistor", cut="whole", **H)
    add("precharge_screw", cap_screw("M2.5", 4), "steel_stainless", [P(u + sx * 5.7, v + sy * 5.5, WP + 1.7, hand(int(sx) + 1, 37)) for sx, sy in ((1, 1), (-1, -1))], job="M2.5 x 4, resistor to the tray", ex=(0, 0, 1), layer=5, cut="whole")
    z = WP + 5.3; L5 = dict(ex=(0, 0, 1), layer=5); p1, p2 = (41.5, 234.4), (45.0, 224.6)
    wire("precharge_wire", [(u, v - 11.6, z), (u, v - 14., z), (u + .2, v - 19., z + 1.2), (p1[0], p1[1] + 5.4, WB1 + 3.4), (p1[0], p1[1] + 1.2, WB1 + 2.8), (*p1, WB1 + 1.31)], .8, "wire_red", "from the capacitors to the resistor, 20 AWG", **L5)
    wire("precharge_wire", [(u, v + 11.6, z), (u, v + 14., z), (u + 3.2, v + 16.6, z + 2.4), (48.5, v + 11.5, -8.6), (48.7, v + 2., -7.8), (48.6, 246., -7.2), (47.0, 236., -6.4), (45.8, 229., -6.3), (p2[0], p2[1] + .6, WB1 + 2.7), (*p2, WB1 + 1.31)], .8, "wire_red", "from the resistor to its switch, 20 AWG", **L5)
    add("tag_joint", rev([(0, .02), (1.3, .02), (1.2, .4), (.9, 1.1), (0, 1.4)], 20) - cyl(.64, -9, 9, n=16).rotate([90, 0, 0]).translate([0, 0, -.2]), "solder", [P(u, v - 10.4, WP + 4.4), P(u, v + 10.4, WP + 4.4)], job="solder on the resistor tag", cut="whole", **L5)
    add("wire_joint", rev([(0, 0), (1.35, 0), (1.25, .3), (.95, 1.), (0, 1.3)], 20), "solder", [P(*p1, WB1), P(*p2, WB1)], job="solder joint of a pre-charge wire", cut="whole", **L5)


def hip_plug(add, P, c):
    """plate on the hip actuator's coupling ring with a round receptacle in it; the hose ends behind it, in the bore. Local: axis w through the hip, z = 0 on the coupling ring"""
    M = P(UC, VH, W_PLATE); R_ = lambda a: P(UC + 25.6 * sin(a), VH - 25.6 * cos(a), W_PLATE); lob = [pi / 6, 5 * pi / 6, 1.5 * pi]; F = dict(ex=(0, 0, 1)); t = 2.0; xy = lambda a: (25.6 * sin(a), -25.6 * cos(a))
    cs = (CrossSection.circle(24.2, 120) + CrossSection.batch_boolean([CrossSection.circle(3.3, 32).translate(xy(a)) for a in lob], m3.OpType.Add)).offset(1.5, m3.JoinType.Round).offset(-1.5, m3.JoinType.Round); pl = slab(cs, 0, t, .3) - cyl(8.05, -1, 9, n=64) - union([cyl(1.6, -1, 9, *xy(a), n=28) for a in lob]) - union([sector(12.8, 20., a - .36, a + .36, -1, 9) for a in around(6)])
    add("harness_plate", pl, "alu_anodised_black", [M], job="2 mm plate on the coupling ring: carries the harness connector in the middle of the hip", note="assumed", layer=7, **F)
    add("plate_screw", cap_screw("M3", 6), "steel_stainless", [R_(a) @ T(z=t + .5, a=hand(i, 38)) for i, a in enumerate(lob)], job="M3 x 6, plate to the coupling ring", cut="whole", layer=9, **F); add("plate_washer", washer(3.1, 6., .5), "steel_stainless", [R_(a) @ T(z=t) for a in lob], job="under the plate screw", cut="whole", layer=8, **F)
    saw = lambda r, z0, z1, p, h: [q for z in np.arange(z0, z1 - p + 1e-6, p) for q in ((r - h, z), (r - h * .1, z + p * .4), (r - h * .1, z + p * .6), (r - h, z + p * .98))]
    sh = rev([(6.6, -7.5), (7.45, -7.5)] + saw(8.0, -7.3, -.2, 1., .55) + [(8.0, -.1), (8.0, t), (10.4, t), (10.4, t + 1.6), (7.4, t + 1.6)] + saw(7.5, t + 1.7, t + 7.8, 1., .55) + [(7.0, t + 8.), (6.6, t + 8.)], 72) + box(-.7, .7, 5.9, 6.9, t + 1, t + 7.6)
    add("receptacle_shell", sh, "alu_turned", [M], job="round receptacle with an M16 thread at both ends: the hip actuator's plug screws on in front", note="assumed", layer=8, **F)
    nt = (poly([(10.2 * cos(a), 10.2 * sin(a)) for a in around(6)]).extrude(3.) ^ rev([(0, 0), (9.0, 0), (10.4, .8), (10.4, 2.2), (9., 3.), (0, 3.)], 60)) - cyl(8.02, -1, 9, n=64); add("receptacle_nut", nt, "alu_turned", [M @ T(z=-3.35)], job="nut behind the plate, holds the receptacle", ex=(0, 0, 1), layer=6); add("receptacle_seal", ring(8.1, 9.9, -.34, -.02, n=60), "rubber_black", [M], job="flat seal under the nut", ex=(0, 0, 1), layer=6)
    pins = [(2.6 * cos(a), 2.6 * sin(a), 1.0) for a in (0, pi)] + [(4.7 * cos(a), 4.7 * sin(a), .5) for a in around(8, pi / 8)]
    ins = cyl(6.59, -5.0, t + 2.2, n=60) - union([cyl(r, -20, 20, x, y, n=20) for x, y, r in pins]) - box(-1, 1, 5.7, 7, t - 1, 9); add("receptacle_insert", ins, "plastic_black", [M], job="insulator that holds the pins", layer=8, **F)
    pin = lambda r: cyl(r - .01, -6.6, t + 6.6, n=20, c=r * .4) + cyl(r * 1.35, -8.2, -5.05, n=20) - cyl(r * .85, -9, -6.4, n=16); add("receptacle_pin", pin(1.0), "gold", [M @ T(x, y) for x, y, r in pins if r > .9], job="2 mm pin for the 48 V bus, solder cup behind", cut="whole", layer=8, **F); add("receptacle_signal_pin", pin(.5), "gold", [M @ T(x, y) for x, y, r in pins if r < .9], job="1 mm pin for signals", cut="whole", layer=8, **F)
    bs = rev([(CO + .03, -13.4), (8.3, -13.4), (8.3, -11.9), (9.9, -9.4), (9.9, -3.9), (9.5, -3.45), (8.03, -3.45), (8.03, -7.55), (7.2, -8.6), (7.2, -10.6), (CO + .03, -10.9)], 64) - copies(cyl(.45, -8.6, -4.2, n=8), [T(10.05 * cos(a), 10.05 * sin(a)) for a in around(32)])
    add("back_shell", bs, "alu_anodised_black", [M], job="back shell: screws on the receptacle, ends the hose and covers the solder cups", note="assumed", layer=6, **F)
    ga = rev([(CO + .45, -15.2), (8.6, -15.2), (9.3, -14.6), (9.3, -13.42), (CO + .1, -13.42)], 48) - copies(box(-.5, .5, 9.0, 10, -14.7, -13.), [rz(a) for a in around(12)]); add("hose_gland", ga, "plastic_black", [M], job="gland nut that clamps the hose in the back shell", layer=5, **F)
    # the hip actuator's half: its plug, screwed on, and its cable cut square where this drawing ends
    G_ = dict(ex=(0, 0, 1)); z1, z2 = t + 1.9, 28.8
    add("hip_plug_nut", rev([(7.62, z1), (9.0, z1), (9.4, z1 + .4), (9.4, 11.6), (9.0, 12.), (7.0, 12.), (7.0, 11.07), (7.62, 11.07)], 72) - copies(cyl(.42, z1 + .8, 11.2, n=8), [T(9.55 * cos(a), 9.55 * sin(a)) for a in around(36)]), "alu_turned", [M], job="knurled nut of the hip actuator's plug, pulls both halves together", layer=10, **G_)
    add("hip_plug_shell", rev([(6.55, 10.03), (7.55, 10.03), (7.55, 11.02), (6.95, 11.02), (6.95, 12.1), (8.3, 12.1), (8.6, 12.4), (8.6, 16.4), (8.0, 17.0), (5.75, 17.0), (5.75, 15.4), (6.55, 14.6)], 64), "alu_anodised_black", [M], job="shell of that plug", layer=11, note="assumed", **G_)
    add("hip_plug_insert", cyl(6.5, t + 2.35, t + 9.8, n=60) - union([cyl(r * 1.36, 0, 40, x, y, n=20) for x, y, r in pins]) - box(-.85, .85, 5.7, 7, 0, t + 7.8), "plastic_black", [M], job="insulator of that plug", layer=11, **G_)
    so = lambda r: cyl(r * 1.35, t + 2.6, t + 9.6, n=20) - cyl(r + .01, 0, t + 7.2, n=20) - box(-.1, .1, -3, 3, 0, t + 5.4)
    add("hip_plug_socket", so(1.0), "gold", [M @ T(x, y) for x, y, r in pins if r > .9], job="split socket on a 2 mm pin", cut="whole", layer=11, **G_); add("hip_plug_signal_socket", so(.5), "gold", [M @ T(x, y) for x, y, r in pins if r < .9], job="split socket on a 1 mm pin", cut="whole", layer=11, **G_)
    add("hip_cable_gland", rev([(5.8, 17.03), (8.0, 17.03), (8.5, 17.5), (8.5, 20.6), (7.6, 21.6), (5.8, 21.6)], 48) - copies(box(-.5, .5, 8.1, 9, 17.6, 20.4), [rz(a) for a in around(10)]), "plastic_black", [M], job="gland nut, grips the cable of the hip actuator", layer=12, **G_)
    lie = [BLK, RED, PA, PB, PC]; add("hip_cable_jacket", ring(5.14, 5.74, 15.5, z2 - 3.2, n=60), "rubber_black", [M], job="jacket of the cable to the hip actuator, cut back at the end", cut="whole", layer=12, **G_)
    zs = np.linspace(15.5, z2 - 1.8, 26); br = [sweep(np.stack([(4.96 + .05 * sg) * np.cos(sg * zs / 7. + a), (4.96 + .05 * sg) * np.sin(sg * zs / 7. + a), zs], 1), [(-.32, -.05), (.32, -.05), (.32, .05), (-.32, .05)], up=(-sin(sg * zs[0] / 7. + a), cos(sg * zs[0] / 7. + a), 0), twist=sg * (zs[-1] - zs[0]) / 7.) for sg in (1, -1) for a in around(16)]; add("hip_cable_shield", union(br), "copper_tinned", [M], job="braided shield of that cable", cut="whole", layer=12, **G_)
    for (x, y), m_, n_ in ((BLK, "wire_black", "minus"), (RED, "wire_red", "plus")):
        add("hip_cable_core", ring(K14 + .02, R14, 15.5, z2, n=28), m_, [M @ T(x, y)], job=f"{n_} core of that cable, 14 AWG", cut="whole", layer=12, **G_)
    add("hip_cable_strands", union([cyl(K14 * .325, 15.5, z2 + .02, K14 * .66 * cos(a), K14 * .66 * sin(a), n=12) for a in around(6)] + [cyl(K14 * .325, 15.5, z2 + .02, n=12)]), "copper_tinned", [M @ T(*o) for o in (BLK, RED)], job="cut strands of a power core", cut="whole", layer=12, **G_)
    for (x, y), cols in ((PA, ("wire_white", "wire_blue")), (PB, ("wire_yellow", "wire_white")), (PC, ("wire_red", "wire_black"))):
        for g, m_ in zip((0, pi), cols): zz = np.linspace(15.5, z2, 30); q = 2 * pi * zz / 9. + g; add("hip_cable_wire", sweep(np.stack([x + (RS + .04) * np.cos(q), y + (RS + .04) * np.sin(q), zz], 1), circle(RS, 10)), m_, [M], job="one wire of a twisted signal pair in that cable", cut="whole", layer=12, **G_)
    add("hip_cable_filler", [cyl(.95, 15.5, z2 - 1.0, x, y, n=16) for x, y in ((-3.35, -1.35), (3.35, -1.35))], "plastic_white", [M], job="filler cord, keeps the cable round", cut="whole", layer=12, **G_)


def outside(add, P):
    # foam strips between tray and side walls
    add("side_foam", box(-.49, .49, -17., 17., -15.5, -13.2, .15), "foam_grey", [P(u, v) for u in (U0 + WALL + .5, U1 - WALL - .5) for v in (134., 209.)], job="foam strip between tray edge and side wall: the tray cannot hum", ex=(0, 0, 1), layer=1)
