"""Gear housing K42: one 7075 part with ring 2's seat, the bearing seat and twelve mounting ears, and everything that sits in it.

The solid follows cad/parts.py gear_housing(L) face by face; new here: pockets between the ears, spot faces, undercuts, lead-ins, puller threads, grease fill, seal groove, marks."""
from kit import *

# ---- small sizes of this file, each with its reason. Assumed unless a name of L stands in it.
N = 240                 # facets of the big turned faces: divides by 12, 10 and 24
EAR_W = 3.6             # half width of an ear: 2 mm of metal beside the insert
RC, RF = 1.15, 0.45     # corner radius and floor radius of the pockets between the ears: 2.3 mm end mill, fed in from outside
RIM = 1.60              # flange left behind the pockets, closes the motor joint all round
PLATE = 1.20            # flange left in front of the pockets: it carries the landing face, the whole heat path to the thigh
WALL_LOW = 0.40         # pocket floor stands this far outside the spigot's bore: clears lug slots and cup screws
WALL_FLEX = 0.66        # wall between the pocket's floor and the deeper slot of the gauge flex
GAP_FLARE = 2.2         # how far each ear's outer corner rolls back from the gap
GAP_W, GAP_IN = 1.4, 0.65   # the narrow gap that parts two ears in the landing face: width, and how far inside R_EAR its round end sits
SKIN = 0.03             # depth of a masked bare face (drawn as its own thin part)
CORD_D = 0.60; GR_W, GR_D = 0.70, 0.45   # silicone cord and its groove at the motor joint: 25 percent squeeze
UC = 0.15               # undercut depth at both seats, DIN 509 form F is 0.2
INS_L = 3.75            # wire thread insert 1.5 d
CHAMF = 0.25            # broken edge
DOWEL_L, DOWEL_IN = 8.0, 4.3   # ISO 8734 3 x 8, 4.3 of it pressed in
END = 0.4               # round at the blind end of the lug slots, where the stress peaks; the slot is this much deeper, so the lug never rides on it (ring 2 stops on its shoulder, not here)
SCALLOP = 2.0           # room round the heads of stage one's six cup screws, 3.8 mm wide; 0.8 mm of spigot stays outside; 1.8 lower down, where two joint screws need the thread
MARK = 0.04             # depth of a laser mark
FILL_Z = L.z_r21 + 1.78 # grease fill hole, between ring 2's shoulder and the bearing
MARK_W = 5.9            # widest line of text an ear's outer face takes
NK = len(A["keeper"]); A_NOSE = around(NK, A["keeper"][0] - pi / NK)          # middles between the keeper screws
A_FILL = [A_NOSE[2], A_NOSE[2 + NK // 2]]; A_PULL = [A_NOSE[1 + round(k * NK / 3)] for k in range(3)]; R_PULL = L.obD + 2.45      # 1.2 mm of metal to the bearing seat
EARS = sorted(A["ears_screws"] + A["ears_dowels"]); A_CUP = [a + pi / 6 for a in A["lugs"]]    # stage one's six cup screws stand between the lugs
LEAD_LUG = min(A["lugs"], key=lambda a: abs(a - L.lead_groove))                               # the lug the gauge flex passes
Z_JOINT_SCREW = L.z_joint - .95 - SCREW["M2"]["cd"] / 2                                       # as cad/parts.py front_joint and motor_housing
NOTCH = max(.05, 1.95 / L.r_sp_i)                                                             # half angle of the flex notch beyond the flex's middle


def rrect(w, h, rc, d, n=6):
    """loop of a rounded rectangle shrunk by d, always 4n points"""
    r = max(rc - d, .02); return [(sx * (w / 2 - rc) + r * cos(q), sy * (h / 2 - rc) + r * sin(q)) for sx, sy, q0 in ((1, 1, 0), (-1, 1, pi / 2), (-1, -1, pi), (1, -1, 1.5 * pi)) for q in np.linspace(q0, q0 + pi / 2, n)]


def ear_pocket(r0, half, z0, z1):
    """pocket milled from outside between two ears, middle on angle 0: floor on radius r0, half its half angle, corners RC, floor radius RF, broken outer edge"""
    w = 2 * half * r0; m = 8
    def loop(d):
        q = rrect(w, z1 - z0, RC, d); a, b, c, e = (q[6 * i:6 * i + 6] for i in range(4)); mid = lambda p, o: [tuple(np.array(p) + (np.array(o) - p) * k / m) for k in range(1, m)]; return a + mid(a[-1], b[0]) + b + c + mid(c[-1], e[0]) + e
    lev = [(RF * (1 - cos(t)), RF * (1 - sin(t))) for t in np.linspace(0, pi / 2, 5)] + [(L.R - .15 - r0, 0.), (L.R + .6 - r0, -.75)]
    return wrap(loft([[(u, v + (z0 + z1) / 2, h) for u, v in loop(d)] for h, d in lev]), r0)


def nose_pocket(x0, w, z0, z1, y=0., rc=1.2, rf=.6):
    """pocket milled from outside into the nose, flat floor at x0"""
    lev = [(x0 + rf * (1 - cos(t)), rf * (1 - sin(t))) for t in np.linspace(0, pi / 2, 5)] + [(L.r_front + 1, 0.)]
    return loft([[(x, y + p, (z0 + z1) / 2 + q) for p, q in rrect(w, z1 - z0, rc, d)] for x, d in lev])


def slot(r1, w, z0, z1, rc=.5):
    """lug slot, open to the bore: long corners rounded rc, blind end rounded END where flank and end face meet"""
    lev = [(z0, 0.), (z1 - END, 0.)] + [(z1 - END * (1 - sin(t)), END * (1 - cos(t))) for t in np.linspace(.3, pi / 2, 5)]; ln = r1 - (L.r_ring2 - 1.5) + 2
    return loft([[(x + (r1 + L.r_ring2 - 1.5) / 2 - 1, y, z) for x, y in rrect(ln, w, rc, d)] for z, d in lev])


def mouth(z0, z1):
    """the slot's mouth, wider where the lug grows out of ring 2, its blind end rounded like the slot's"""
    a = L.r_ring2; q = poly([(a - 1.5, 3.05), (a, 3.05), (a + .55, 2.5), (a + .55, -2.5), (a, -3.05), (a - 1.5, -3.05)]); lay_ = lambda d: q.offset(-d, m3.JoinType.Miter, 4.).to_polygons()[0] if d > 1e-6 else q.to_polygons()[0]
    lev = [(z0, 0.), (z1 - END, 0.)] + [(z1 - END * (1 - sin(t)), END * (1 - cos(t))) for t in np.linspace(.3, pi / 2, 5)]; R = [np.c_[lay_(d), np.full(len(lay_(d)), z)] for z, d in lev]
    return union([Manifold.hull_points(np.vstack([a_, b_])) for a_, b_ in zip(R, R[1:])])


def coil_path(l): return helix(L.S("thigh")["d"] / 2 + .15, SCREW["M2.5"]["p"], l / SCREW["M2.5"]["p"] - 1, -l + SCREW["M2.5"]["p"] / 2, per=26)
def coil(l, g=0.): return sweep(coil_path(l), [(.15 + g, 0), (0, .19 + g), (-.15 - g, 0), (0, -.19 - g)])


def housing():
    c = L.c; R = L.R; zs = L.z_st1 + 0.35; zn = L.z_ob1 - c["proud"]; e = .004; rp = L.rso - .02
    b = rev([(L.r_sp_i, zs + .15), (L.r_sp_i + .15, zs), (rp - .4, zs), (rp, zs + 1.2), (rp, L.z_joint + GR_D), (rp + GR_W, L.z_joint + GR_D), (rp + GR_W, L.z_joint), (R - .15, L.z_joint), (R, L.z_joint + .15), (R, L.z_th1 - .15), (R - .15, L.z_th1), (L.r_front, L.z_th1),
             (L.r_front, zn - .4), (L.r_front - .4, zn), (L.obD + .35, zn), (L.obD + e, zn - .9), (L.obD + e, L.z_ob0 + .75), (L.obD + UC, L.z_ob0 + .5), (L.obD + UC, L.z_ob0 - .1), (L.obD - .35, L.z_ob0 - .1), (L.obD - .6, L.z_ob0), (L.ob_out + .15, L.z_ob0), (L.ob_out, L.z_ob0 - .15),
             (L.ob_out, L.z_r21 + 1.0), (L.ob_out + 1.0, L.z_r21), (L.r_ring2 - .6, L.z_r21), (L.r_ring2 - .35, L.z_r21 + .1), (L.r_ring2 + UC, L.z_r21 + .1), (L.r_ring2 + UC, L.z_r21 - .4), (L.r_ring2 + e, L.z_r21 - .8), (L.r_ring2 + e, L.gauge_z1 + .55), (L.r_ring2 + .25, L.gauge_z1 + .15),
             (L.r_ring2 + .25, L.gauge_z0 - .15), (L.r_ring2 + e, L.gauge_z0 - .15), (L.r_ring2 + e, L.z_rim1 + .2), (L.r_ring2 + .2, L.z_rim1), (L.r_sp_i, L.z_rim1)], N)
    t = [ring(L.r_front, L.r_front + .2, L.z_th1 - .3, L.z_th1 + 1, N)]                                    # relief at the root of the nose: the thigh ring's edge never rides on a corner
    # lug slots of ring 2, as in cad
    for a in A["lugs"]:
        M = T(a=a); t += [move(slot(L.r_sp_i + .9, 5.0, zs - 1, L.z_rim1 + .05 + END), M), move(slot(L.r_lug_o + .25, 5.0, L.z_rim1, L.z_neck0 + .02 + END), M)]
        t.append(move(mouth(L.z_rim1 - .1, L.z_neck0 + .02 + END), M))
    t += [cyl(1.004, L.z_rim1 - .1, L.z_rim1 + 2.4, L.r_lug * cos(a), L.r_lug * sin(a), 72) + rev([(0, L.z_rim1 - .1), (1.25, L.z_rim1 - .1), (1.25, L.z_rim1), (1.0, L.z_rim1 + .25), (0, L.z_rim1 + .25)], 32).translate([L.r_lug * cos(a), L.r_lug * sin(a), 0]) + rev([(0, zs - 1), (1.8, zs - 1), (1.8, L.z_rim0 - .35), (SCALLOP, L.z_rim0 - .15), (SCALLOP, L.z_rim1), (0, L.z_rim1)], 48).translate([L.r_lug * cos(a), L.r_lug * sin(a), 0]) for a in A_CUP]
    # gauge flex: notch in the spigot's end, deeper lug slot
    a, q = L.lead_groove, LEAD_LUG; t.append(sector(L.r_sp_i - 1, L.rso + 1, min(a, q) - NOTCH, max(a, q) + NOTCH, zs - 1, zs + 1.0)); t.append(move(slot(L.r_sp_i + .9, 3.6, L.z_rim1 - .1, L.z_neck0 + .45 + END / 2), T(a=q)))
    # between the ears: a pocket from outside under the landing face, and a narrow gap through it
    r1 = R_EAR - GAP_IN + .4; flare = [(r1 + (R + .3 - r1) * k, GAP_W / 2 + GAP_FLARE * k ** 2.4) for k in np.linspace(0, 1, 12)]         # the ears' corners roll away from the gap
    zlow, zup = L.z_joint + RIM, L.z_th1 - PLATE; gap = poly([(GAP_W / 2 * cos(k) - GAP_IN + R_EAR, GAP_W / 2 * sin(k)) for k in np.linspace(pi / 2, 1.5 * pi, 13)] + [(x, -y) for x, y in flare] + flare[::-1]).extrude(PLATE + 1.3).translate([0, 0, zup - .3]); tools = {}
    for a, e2 in zip(EARS, EARS[1:] + [EARS[0] + 2 * pi]):
        mid = (a + e2) / 2; flex = abs((mid - q + pi) % (2 * pi) - pi) < .15; r0 = L.r_sp_i + (.9 + WALL_FLEX if flex else WALL_LOW); half = (e2 - a) / 2 - EAR_W / r0; key = (round(half, 4), round(r0, 3))
        if half * r0 < RC + .3: print("gear_housing: left out a pocket between two ears, no room"); continue
        if key not in tools: tools[key] = ear_pocket(r0, half, zlow, zup)
        t += [move(tools[key], T(a=mid)), move(gap, T(a=mid))]
    # holes in the ears: thread of the wire insert, dowel bores
    d = L.S("thigh")["d"]; zb = L.z_th1 - c["thigh_t"] + .6; h = rev([(0, zb), (d / 2 + .1, zb), (d / 2 + .15, zb + .05), (d / 2 + .15, L.z_th1 - .22), (d / 2 + .37, L.z_th1), (d / 2 + .37, L.z_th1 + 1), (0, L.z_th1 + 1)], 40) + coil(INS_L, .012).translate([0, 0, L.z_th1 - .35])
    t += [move(h, polar(R_EAR, a)) for a in A["ears_screws"]]
    rd = L.me["thigh_dowels"]["d_mm"] / 2 + .004; h = rev([(0, L.z_th1 - 4.55), (rd - .3, L.z_th1 - 4.4), (rd, L.z_th1 - 4.4), (rd, L.z_th1 - .25), (rd + .15, L.z_th1), (rd + .15, L.z_th1 + 1), (0, L.z_th1 + 1)], 48); t += [move(h, polar(R_EAR, a)) for a in A["ears_dowels"]]
    # nose: twelve keeper threads, pockets between them, three puller threads on their own columns
    h = rev([(0, zn - 5.6), (.8, zn - 5.1), (1.0, zn - 5.0 + .043), (1.0, zn - .25), (1.25, zn), (1.25, zn + 1), (0, zn + 1)], 32); t += [move(h, polar(R_KEEPER, a)) for a in A["keeper"]]
    w = 2 * L.r_front * sin(pi / NK) - 5.6; x0 = L.obD + 2.1; z0, z1 = max(L.z_th1 + 3.0, L.z_r21 + .6), L.z_ob1 - 1.6; whole = nose_pocket(x0, w, z0, z1); ph = (w - 5.0) / 2; halves = nose_pocket(x0, ph, z0, z1, (w - ph) / 2) + nose_pocket(x0, ph, z0, z1, -(w - ph) / 2)
    t += [move(halves if min(abs(a - p) for p in A_PULL) < .01 else whole, T(a=a)) for a in A_NOSE]
    h = rev([(0, zn - 5.1), (1.02, zn - 4.5), (1.25, zn - 4.4), (1.25, zn - .3), (1.55, zn), (1.55, zn + 1), (0, zn + 1)], 36); t += [move(h, polar(R_PULL, a)) for a in A_PULL]
    # grease fill: M2 to the step, 1.2 through
    h = rev([(0, L.ob_out - .5), (.6, L.ob_out - .5), (.6, L.ob_out + 1.1), (1.0, L.ob_out + 1.1), (1.0, x0 - .2), (1.2, x0), (1.2, x0 + 2), (0, x0 + 2)], 32); t += [move(h, radial(0, a, FILL_Z)) for a in A_FILL]
    # motor joint: ten radial threads, pry notches
    h = rev([(0, L.r_sp_i - 1), (1.0, L.r_sp_i - 1), (1.0, rp - .08), (1.08, rp), (1.08, rp + 1), (0, rp + 1)], 32); t += [move(h, radial(0, a, Z_JOINT_SCREW)) for a in A["joint"]]
    t += [move(box(R - .6, R + 1, -4, 4, L.z_joint - 1, L.z_joint + 1.0), T(a=a)) for a in (0., pi)]
    return b - union(t), x0, zn


def mark(s, h, a, z, r=None):
    """one line of laser text on the outside, angle a, middle height z; a long word gets smaller, never wider than its ear"""
    r = r or L.R; t = text(s, 10., 1.); q = np.array(t.bounding_box()).reshape(2, 3); w = q[1, 0] - q[0, 0]; h = min(h, 10. * MARK_W / w); t = t.scale([h / 10., h / 10., MARK + .02]); return move(wrap(t, r - MARK), T(z=z, a=a))


def arrow(a, z0, z1, w):
    p = poly([(-.18 * w, z0), (.18 * w, z0), (.18 * w, z1 - .55 * w), (.5 * w, z1 - .55 * w), (0, z1), (-.5 * w, z1 - .55 * w), (-.18 * w, z1 - .55 * w)]).extrude(MARK + .02); return move(wrap(p, L.R - MARK), T(a=a))


def flip(m, a, z): """the same mark pointing the other way, on angle a and height z""" ; return move(m, T(z=z, a=a) @ rx(pi))


def locker(sc, z0, z1, seed):
    """thread locker as it stays: torn patches in the thread roots and a broken ring at the inner mouth. z0, z1: the thread's inner and outer end in the screw's own frame"""
    g = np.random.default_rng([42, seed]); roots = rev([(0, z0), (.993, z0), (.993, z1), (0, z1)], 48) - sc; blobs = [ball(g.uniform(.32, .6), 16).scale([1, 1, g.uniform(.6, 1.1)]).translate([.93 * cos(q), .93 * sin(q), z0 + (z1 - z0) * f]) for q, f in zip(g.uniform(0, 2 * pi, 6), (np.arange(6) + g.uniform(0, 1, 6)) / 6)]
    rim = rev([(.9, z0 - .09), (1.1, z0 - .085), (1.2, z0 - .03), (.9, z0 - .03)], 48) - sc; k = g.uniform(0, 2 * pi); arcs = [sector(.5, 1.6, k + u0, k + u1, z0 - .2, z0 + .1) for u0, u1 in ((0, g.uniform(1.6, 2.4)), (3.0, g.uniform(3.6, 4.4)), (5.0, 5.5))]
    return union(roots ^ union(blobs), rim ^ union(arcs))


def build(S, L):
    b, x0, zn = housing(); zj = Z_JOINT_SCREW; rp = L.rso - .02; R = L.R
    # ------------------------------------------------ marks: cut into the body, filled by the laser mark
    zt = (L.z_joint + L.z_th1) / 2; ear = lambda want: min(EARS, key=lambda e: abs((e - rad(want) + pi) % (2 * pi) - pi))
    M = dict(mark_part=union(mark("K42", 1.5, ear(315), zt + .95), mark("SN 0007", 1.15, ear(315), zt - 1.0)), mark_thigh=union(mark("THIGH", 1.35, ear(285), zt - 1.35), arrow(ear(285), zt - .4, zt + 2.2, 2.6)),
             mark_datum=union(mark("DATUM", 1.3, ear(105), zt + 1.5), mark(f"{2 * L.rso:.2f} g6", 1.15, ear(105), zt), flip(arrow(0, -.2, 1.5, 2.4), ear(105), zt - .8)))
    jobs = dict(mark_part="laser mark: part K42, serial 0007", mark_thigh="laser arrow: this face goes to the thigh", mark_datum="laser mark: the spigot below is the face all sizes start from")
    # ------------------------------------------------ bare faces: masked before hard anodising, cut out of the body as thin parts of their own
    bare = {}
    def face(name, region):
        nonlocal b; q = b ^ region; b = b - region; bare[name] = q
    face("bare_ring2_seat", ring(L.r_ring2 - .5, L.r_ring2 + .004 + SKIN, L.gauge_z1 + .4, L.z_r21 - .8, N)); face("bare_bearing_seat", union(ring(L.obD - .3, L.obD + .004 + SKIN, L.z_ob0 + .7, zn - .5, N), ring(L.ob_out - .2, L.obD - .6, L.z_ob0 - SKIN, L.z_ob0 + .2, N)))
    face("bare_landing_face", ring(L.r_front - .1, R, L.z_th1 - SKIN, L.z_th1 + .1, N)); land = bare["bare_landing_face"].slice(L.z_th1 - SKIN / 2).area(); print(f"  landing face to the thigh: {land:.0f} mm2 of bare metal"); face("bare_joint_face", ring(rp + GR_W, R - .15, L.z_joint - .1, L.z_joint + SKIN, N)); face("bare_spigot", ring(rp - SKIN, rp + .2, L.z_st1 + 1.6, L.z_joint, N))
    face("bare_nose_face", ring(L.obD + .35, L.r_front - .4, zn - SKIN, zn + .1, N))
    # index line: tells where the flex groove is
    idx = move(box(R - .15, R + .2, -.15, .15, L.z_joint + .2, L.z_joint + RIM - .1), T(a=L.lead_groove)); line = idx ^ b ^ ring(R - .15, R - .03, L.z_joint, L.z_th1, N); b = b - idx
    marks = {k: v ^ b for k, v in M.items()}; b = b - union(list(M.values())); marks = {k: v ^ ring(R - MARK - .02, R - .01, L.z_joint, L.z_th1, N) for k, v in marks.items()}
    S.add("gear_housing", b, "alu_anodised_black", job="carries ring 2, the crossed roller bearing and the thigh: the whole knee torque goes through its twelve ears; EN AW-7075-T6, hard anodised outside", layer=0)
    txt = dict(bare_ring2_seat="seat of ring 2, 67.7 mm F7, kept free of anodise so the greased ring sits on size", bare_bearing_seat="seat and shoulder of the 50 x 66 x 5 crossed roller bearing, kept bare for the N6 fit", bare_landing_face=f"landing face of the {len(EARS)} ears, turned flat in one cut, {land:.0f} mm2 of bare metal: all heat for the thigh goes through it", bare_joint_face="land on the motor housing's end face, bare for heat and squareness", bare_spigot="spigot g6 that centres the housing in the stator bore, bare to keep its size", bare_nose_face="face under the bearing keeper, bare so the clamp gap is true")
    for k, q in bare.items(): S.add(k, q, "alu_machined", job=txt[k], layer=0, note=f"computed: {land:.0f} mm2" if k == "bare_landing_face" else "")
    for k, q in marks.items(): S.add(k, q, "engraving", job=jobs[k], layer=0, cut="yes")
    S.add("index_line", line, "paint_white", job="index line over the flex groove: housing and motor meet in one position only", note="assumed")
    # ------------------------------------------------ ears
    S.add("thread_insert", coil(INS_L), "steel_stainless", [polar(R_EAR, a, L.z_th1 - .35) for a in A["ears_screws"]], job="wire thread insert M2.5 x 1.5 d: the thigh can come off many times without wearing the aluminium thread", cut="whole", explode=(0, 0, 1), layer=2, note="assumed")
    rd = L.me["thigh_dowels"]["d_mm"]; S.add("thigh_dowel", dowel(rd, DOWEL_L) - box(rd / 2 - .12, rd, -2, 2, -1, DOWEL_IN + .3), "steel_ground", [polar(R_EAR, a, L.z_th1 - DOWEL_IN, a + pi) for a in A["ears_dowels"]], job="hardened dowel 3 x 8, carries the knee torque into the thigh in shear; the flat lets the air out when it is pressed in", cut="whole", layer=3)
    rh = rd / 2; S.add("dowel_sealant", rev([(rh + .002, L.z_th1 - .24), (rh + .012, L.z_th1 - .235), (rh + .1, L.z_th1 - .07), (rh + .07, L.z_th1 - .035), (rh + .002, L.z_th1 - .025)], 48), "rubber_grey", [polar(R_EAR, a) for a in A["ears_dowels"]], job="ring of sealant in the chamfer round the dowel: steel in aluminium, no water between them", layer=2, note="assumed")
    # ------------------------------------------------ motor joint
    sc = csk_screw("M2", L.me["joint_screws"].get("length", 3) if isinstance(L.me["joint_screws"], dict) else 3); P = [radial(R - .06, a, zj) @ T(a=hand(i, 42)) for i, a in enumerate(A["joint"])]
    S.add("joint_screw", sc, "steel_black_oxide", P, job=f"M2 x 3 countersunk, six-lobe, one of {len(P)}: holds the motor housing on the gear housing's spigot; it uses the whole {rp - L.r_sp_i:.2f} mm wall, a longer one would reach the winding", cut="whole", explode=(0, 0, 0), layer=1)
    for v in range(3): S.add("thread_locker", locker(sc, L.r_sp_i - R + .06, rp - R - .08, v), "threadlock_blue", P[v::3], job="medium thread locker: patches left in the turns of the joint screw and a broken ring where it came out", cut="whole", explode=(0, 0, 0), layer=1)
    r0 = rp + GR_W / 2; k = 36; sec = [(r0 + (GR_W / 2 - .012) * np.sign(cos(q)) * abs(cos(q)) ** .75, L.z_joint + GR_D / 2 + (GR_D / 2 - .004) * np.sign(sin(q)) * abs(sin(q)) ** .75) for q in around(16)]
    gap = .012; S.add("seal_cord", rev(sec, N, 360 - gap * 57.3), "rubber_grey", [T(a=rad(195))], job="0.6 mm silicone cord in the joint face: keeps dust and wash water out of the motor", layer=1, note="assumed")
    S.add("cord_joint", rev([(x * 1. , z) for x, z in sec], 720, gap * 57.3 * .98), "glue", [T(a=rad(195) - gap * .99)], job="glued butt of the seal cord, turned away from the plugs", layer=1)
    # ------------------------------------------------ nose
    S.add("puller_plug", set_screw(2.5, .45, 3.0, 1.3), "steel_black_oxide", [polar(R_PULL, a, zn - .25, hand(i, 7)) for i, a in enumerate(A_PULL)], job="M2.5 set screw that keeps the puller thread clean; out it comes when the housing must be drawn off the motor", cut="whole", layer=2, note="assumed")
    ln = x0 - L.ob_out - 1.1 - .55 - .15; F = [radial(x0 - .15, a, FILL_Z) @ T(a=hand(i, 8)) for i, a in enumerate(A_FILL)]
    S.add("grease_plug", set_screw(2.0, .4, ln, 1.0), "steel_stainless", F, job="M2 plug of the grease port: fill at one, the other lets the air out", cut="whole", explode=(0, 0, 0), layer=2, note="assumed")
    S.add("grease_plug_seal", rev([(0, -ln - .54), (.9, -ln - .54), (.97, -ln - .45), (.97, -ln - .1), (.9, -ln - .01), (0, -ln - .01)], 32), "viton_brown", F, job="FKM pellet pressed on the port's step by the plug: keeps the grease in", cut="yes", layer=2, note="assumed")
    gl = x0 - .15 - L.ob_out; S.add("port_grease", rev([(0, -gl + .3), (.3, -gl + .24), (.52, -gl + .1), (.592, -gl + .06), (.592, -gl + 1.08), (0, -gl + 1.08)], 24), "grease", F, job="grease left standing in the filling hole, up to the room of the second stage", cut="yes", layer=2)
    # ------------------------------------------------ ring 2 in its slots
    lug, hw = A["lugs"][1], 2.49; z0, z1 = L.z_r20, L.z_neck0; one = move(b, T(a=-lug)); near = box(L.r_ring2 + .5, L.r_lug_o + .247, -3.2, 3.2, z0 + .02, z1 + .1) - box(0, L.r_lug_o + .003, -hw - .002, hw + .002, 0, 99) - rev([(0, 0), (L.r_ring2 + .56, 0), (L.r_ring2 + .56, 99), (0, 99)], N)
    S.add("lug_retainer", max((near - one).decompose(), key=lambda m: m.volume()), "threadlock_green", [T(a=a) for a in A["lugs"]], job="retaining adhesive round ring 2's lug: takes the last 0.01 mm of play out of the torque path", layer=1)
    g = np.random.default_rng(5)
    for v in range(2):                                                    # what came out in front of the lug, into the relief between sleeve and housing (behind it stands the disc of stage one, tight)
        z = np.linspace(L.gauge_z0 - .1, z1 - .06, 9); y = 3.28 + .1 * np.sin(z * 5 + 2 * v) + g.normal(0, .03, 9); y[[0, -1]] -= .12; ro_, ri_ = L.r_ring2 + .24, L.r_ring2 - L.c["relief"] + .008; sd = 1 - 2 * v; rs = L.r_ring2
        S.add("retainer_bead", loft([[(rs - .9, 2.965 * sd, zz), (rs + 1.2, 2.965 * sd, zz), (rs + 1.2, (yy + .07) * sd, zz), (rs + .05, yy * sd, zz), (rs - .9, (yy + .06) * sd, zz)] for zz, yy in zip(z, y)]) ^ ring(ri_, ro_, 0, 99, N), "threadlock_green", [T(a=a) for a in A["lugs"]], job="bead of retaining adhesive pushed out beside the lug, sign that the slot is full", layer=1)
    S.add("seat_grease", rev([(L.r_ring2 + .06, L.gauge_z1 + .12), (L.r_ring2 + .1, L.gauge_z1 - .1), (L.r_ring2 + .19, L.gauge_z1 - .45), (L.r_ring2 + .235, L.gauge_z1 - .5), (L.r_ring2 + .235, L.gauge_z1 + .12)], N), "grease", job="grease pushed out of ring 2's seat: the ring must slide, never fret", layer=1)
    # ------------------------------------------------ gauge flex exit
    zs = L.z_st1 + .35; a, qa = L.lead_groove, LEAD_LUG; x = L.r_sp_i + .62; zc = L.z_st1 + .59; wa = 1.52 / x        # wiring's flex: down past the lug at r = x, across to the groove at z = zc to zc + 0.1
    zk = zc + .05; bend = Manifold.hull_points(np.array([(u, y_, v) for y_ in (-1.52, 1.52) for u, v in ((x, zk), (x, zk + .45), (x + .07, zk + .45), (x + .45, zk + .07), (x + .45, zk))]))
    fl = union(bend, box(x - .07, x + .07, -1.52, 1.52, zc - .02, L.z_neck0 + .5), sector(L.r_sp_i + .32, L.rso + .23, min(a, qa) - wa, max(a, qa) + wa, zc - .02, zc + .12)); tape = sector(L.r_sp_i + .42, rp - .2, min(a, qa) - .03, max(a, qa) + .03, zc - .085, zc - .025)
    lo, hi = min(a, qa), max(a, qa); PT = NOTCH - .0095; prof = [(L.r_sp_i + .02, zs - .02), (rp - .03, zs - .02), (rp - .16, zs + .3), (rp - .16, zs + .65), (rp - .02, zs + .985), (L.r_sp_i + .02, zs + .985), (L.r_sp_i + .2, zs + .6), (L.r_sp_i + .22, zs + .3)]
    pot = union(move(rev(prof, 720, deg(hi - lo + 2 * PT)), T(a=lo - PT)), box(L.r_sp_i + .17, L.r_sp_i + .88, -1.66, 1.66, zs + .1, L.z_rim1 + .1), box(L.r_lug_o + .27, L.r_sp_i + .88, -1.66, 1.66, L.z_rim1 + .03, L.z_neck0 - .12)) - fl - cyl(1.8, 0, 99, L.r_lug * cos(A_CUP[0]), L.r_lug * sin(A_CUP[0]))
    dams = union([move(rev([(L.r_sp_i + .03, zs + .02), (rp - .05, zs + .02), (rp - .02, zs + .5), (rp - .05, zs + .985), (L.r_sp_i + .03, zs + .985), (L.r_sp_i - .02, zs + .5)], 720, deg(.0082)), T(a=q - .0041)) for q in (lo - NOTCH + .0048, hi + NOTCH - .0048)])
    pot = max((pot - dams - tape - b - box(0, L.r_lug_o + .262, -3, 3, 0, 99)).decompose(), key=lambda m: m.volume())
    S.add("flex_potting", pot, "resin", job="epoxy round the gauge flex where it leaves the housing: no pull reaches the gauges", layer=1)
    S.add("resin_dam", sorted(dams.decompose(), key=lambda m: m.bounding_box()[1]), "rubber_grey", job="strip of silicone foam that stopped the potting from running along the notch", layer=1, note="assumed")
    S.add("flex_tape", tape, "kapton", job="polyimide tape under the flex, held it up while the potting cured", layer=1)
