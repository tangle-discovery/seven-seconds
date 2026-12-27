"""First planetary stage, 19-30-80 teeth, module 0.5: three planets on needles, the welded carrier, ring 1 in its cup, the grease shield and what keeps grease where it belongs.
Working faces, bores, teeth and planes come from cad/parts.py and cad/layout.py; the sizes typed below are small ones of this file, each with its reason."""
from kit import *
# ------------------------------------------------------------ small sizes of this file, mm
C_TOOTH = .10       # break of the tooth ends, so no grinding burr reaches the mesh
R_TIP = .05         # rounded tooth tips: relief against scuffing at entry
C_EDGE = .25        # broken edges of turned parts
RECESS = .25        # depth of the turned recess in the planet web, room for grease beside the washer
D_OIL = 1.0         # cross drilled oil holes in the pins
D_KEY = 1.0         # keys on a joint line (half in each part), against creep; the glue or the press fit carries the torque
Z_FELT = .75        # felt height in the shield's collar
SNAP = .16          # how far the shield's snap noses stand into the cup's groove
WASH_RUN = .12      # end play of carrier 1 against the shield's thrust washer, set with the shims
T_SHIM = (.10, .05, .03)       # shim set, stock foil thicknesses
T_THRUST = .30      # bronze thrust washer on the shims
SUNK = .10          # paint dots lie this far under the planet's face: the washer's tang passes over them
NP = 96             # sides of the pin and everything that fits it
NR = 256            # sides of ring 1 and its cup, one number so that both walls lie on each other


# ------------------------------------------------------------ helpers
def loops(m, z): return sorted((np.asarray(p, float) for p in m.slice(z).to_polygons()), key=lambda p: -abs(area(p)))
def area(p): return .5 * float(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]))
def ccw(p): return p if area(p) > 0 else p[::-1]
def inset(P, c):
    """the same loop with every point moved inward by c (outward for c < 0), point for point"""
    e = np.roll(P, -1, 0) - P; e /= np.maximum(1e-9, np.linalg.norm(e, axis=1))[:, None]; n = np.stack([-e[:, 1], e[:, 0]], 1); m = n + np.roll(n, 1, 0); l = np.linalg.norm(m, axis=1); m /= np.maximum(l, 1e-6)[:, None]; return P + m * (c / np.clip(l / 2, .6, 1))[:, None]
def thin(p, d): return ccw(max((np.asarray(q, float) for q in CrossSection([p]).simplify(d).to_polygons()), key=lambda q: abs(area(q))))
def toothed(P, z0, z1, c, over=0.):
    """a gear body: loop P with its ends broken by c (c < 0 widens them, for the tool that cuts a ring gear; over: how far the tool stands out of the ring)"""
    q = inset(P, c); return loft([np.c_[p, np.full(len(p), z)] for p, z in ([(q, z0 - over)] if over else []) + [(q, z0), (P, z0 + abs(c)), (P, z1 - abs(c)), (q, z1)] + ([(q, z1 + over)] if over else [])])
def rounded_tips(P, r, d=.0015): return ccw(max((np.asarray(p, float) for p in CrossSection([P]).offset(-r, m3.JoinType.Round, 2., 24).offset(r, m3.JoinType.Round, 2., 24).simplify(d).to_polygons()), key=lambda p: abs(area(p))))
def blob(p, s, seed=0, a=0., rough=.12, n=20):
    """a drop of grease: an uneven ellipsoid with half sizes s at p, turned by a about z"""
    g = np.random.default_rng(seed); k = g.normal(size=(5, 3)) * 2.2; f = g.uniform(0, 6.28, 5)
    def w(v): v = np.asarray(v); d = 1 + rough * np.sin(v @ k.T + f).mean(1)[:, None] * 2; return v * d
    return move(Manifold.sphere(1., n).warp_batch(w).scale(list(s)), T(*p, a))
def rim(r, z, c, up=1, out=1): """cutter that breaks the edge at (r, z): up=+1 top edge, out=+1 outer edge""" ; return rev([(r - out * c, z), (r - out * c, z + up * .2), (r + out * .2, z + up * .2), (r + out * .2, z - up * c), (r, z - up * c)], NR)
def lathe(f, z_of, n=NR):
    """ring of grease: closed section f(angle) -> [(r, z)...] carried round the axis"""
    R = []
    for a in np.linspace(0, 2 * pi, n, endpoint=False): q = np.array(f(a)); R.append(np.c_[q[:, 0] * cos(a), q[:, 0] * sin(a), q[:, 1]])
    return loft(R, close=True)
def wave(seed, k=(3, 5, 8, 13, 21)):
    g = np.random.default_rng(seed); A_ = g.uniform(.3, 1, len(k)) / np.sqrt(k); F = g.uniform(0, 6.28, len(k)); return lambda a: float(np.sum(A_ * np.sin(np.array(k) * a + F)) / np.sum(A_))


def build(S, L):
    g1, r1 = L.g1, L.r1; p1 = g1["centre_mm"]; ph = A["planets"]; face = g1["face_mm"]; rg = np.random.default_rng(7); ctr = [T(p1 * cos(a), p1 * sin(a), 0, a) for a in ph]      # local x points away from the axis
    zp0, zp1 = L.z_p10, L.z_p11; zm = (zp0 + zp1) / 2; w1 = L.c["w1"]

    # ======================================================== planets
    pl, loc = CAD.planet(L, 1); body = occ(pl, .004, .1); P = rounded_tips(ccw(loops(body, face / 2)[0]), R_TIP); pitch = 2 * pi / g1["z_planet"]; bore = L.pin1 + L.nd1 + .01
    pg = toothed(P, 0, face, C_TOOTH); rw = r1["pf"]; rc0 = min(bore + .80, rw - .62); rd = r1["pa"] - .71                       # recess from rc0 to the root; the dots at rd
    tools = [cyl(bore, -1, face + 1, n=NP)] + [rev([(bore - .1, z - s * .1), (bore + .22, z - s * .1), (bore + .22, z), (bore, z + s * .22), (bore - .1, z + s * .22)], NP) for z, s in ((0, 1), (face, -1))]
    tools += [rev([(rc0, z - s * .1), (rw - .22, z - s * .1), (rw - .22, z), (rw - .32, z + s * RECESS), (rc0 + .10, z + s * RECESS), (rc0, z)], NP) for z, s in ((0, 1), (face, -1))]
    tools += [rev([(r1["pa"] + .34, z - s * .01), (r1["pa"] - .28, z - s * .01), (r1["pa"] - .28, z), (r1["pa"] + .02, z + s * .16), (r1["pa"] + .34, z + s * .16)], 120) for z, s in ((0, 1), (face, -1))]          # turned chamfer over the tooth tips
    dot = [cyl(.2, face - .18, face + 1, rd, 0, 16), cyl(.2, -1, .18, rd, 0, 16)]
    planet = pg - union(tools + dot)
    PL = []
    for a, l in zip(ph, loc):
        rot = rad(l.orientation.Z); k = round((a - rot) / pitch); PL.append(T(*list(l.position)[:3], rot + k * pitch))                                                                       # tooth 0, the one with the dot, stands next to the ring
    for i, M in enumerate(PL): S.add("planet", less(planet, [cyl(.17, face - .18, face + 1, rd - .05, 0, 14).rotate([0, 0, deg(pitch * k)]) for k in range(-1, -1 - i, -1)]), "steel_gear", [M], job=f"planet {i + 1} of stage one, 30 teeth module 0.5, 18CrNiMo7-6 case hardened and ground: carries a third of the torque from sun 1 to ring 1", turns="planet1", group="planets", layer=2)
    S.add("match_dot", cyl(.165, face - .18, face - SUNK, rd - .05, 0, 14), "paint_white", [M @ rz(pitch * k) for i, M in enumerate(PL) for k in range(-1, -1 - i, -1)], job="paint in drill points beside the timing dot, 0.1 mm below the face so nothing rubs it off: none, one or two, so each planet goes back on its own pin", turns="planet1", cut="whole", group="planets", layer=2)
    S.add("timing_dot", cyl(.195, face - .18, face - SUNK, rd, 0, 16), "paint_white", PL, job="paint in a drill point on tooth 1, 0.1 mm below the face so nothing rubs it off: the three planets go in with their dots outward, so the carrier closes without force", turns="planet1", cut="whole", group="planets", layer=2)

    # ======================================================== needles, washers, pins
    nd = L.nd1; Z = int(pi / math.asin(nd / (2 * L.pin1 + nd))); rn = nd / 2 - .004; ln = face - .4; rp = L.pin1 + nd / 2 + .005; e = .28
    ndl = rev([(0, -ln / 2)] + [(rn - e + e * sin(t), -ln / 2 + e - e * cos(t)) for t in np.linspace(.25, pi / 2, 5)] + [(rn - e + e * cos(t), ln / 2 - e + e * sin(t)) for t in np.linspace(0, pi / 2 - .25, 5)] + [(0, ln / 2)], 28)
    NL = [M @ polar(rp, b, zm) for M in ctr for b in around(Z)]
    S.add("needle", ndl, "steel_bright", NL, job=f"needle roller {nd:g} x {ln:g} mm, 100Cr6, rounded ends, {Z} to a planet, full set without a cage: lets the planet roll on its pin", turns="middle", cut="whole", group="needles", layer=2)
    ro = min(r1["pf"] - .2, L.pin1 + nd + 1.3); ri = L.pin1 + .05
    ws = ring(ri, ro, 0, w1, NP, c=.04) + slab(rect(1.3, 1.28, .25), 0, w1, .04).translate([0, -(ro + .21), 0]) + box(-.45, .45, -(ro + .85), -(ro + .25), 0, w1 + .30)
    ws = ws - union([box(ri + .35, ro + 1, -.35, .35, -1, .1).rotate([0, 0, 45 + 90 * i]) for i in range(4)] + [cyl(.35, -1, .1, (ri + .5) * cos(rad(45 + 90 * i)), (ri + .5) * sin(rad(45 + 90 * i)), 16) for i in range(4)])
    flip = np.diag([1., -1, -1, 1])
    WP = [M @ T(z=zp1 + .02) for M in ctr] + [M @ T(z=zp0 - .02) @ flip for M in ctr]
    for W, l in ((WP[:3], 3), (WP[3:], 1)): S.add("planet_washer", ws, "steel_ground", W, job="hardened thrust washer 0.3 mm, four oil grooves toward the planet, its tang sits in the carrier so that only the ground face rubs", turns="middle", group="washers", layer=l)
    h0, h1 = L.z_c1r0, L.z_c1f1 - .4; rb = L.pinb1
    pin = rev([(rb + .25, h0), (L.pin1 - .3, h0), (L.pin1, h0 + .3), (L.pin1, h1 - .8), (L.pin1 - .21, h1), (rb + .25, h1), (rb, h1 - .25), (rb, h0 + .25)], NP)
    drill = move(cyl(D_OIL / 2, -5, 5, n=20), T(z=zm) @ ry(pi / 2)); sink = [move(rev([(0, 0), (.5, 0), (.85, .5), (0, .5)], 20), T(z=zm) @ rz(q) @ ry(pi / 2) @ T(z=L.pin1 - .22)) for q in (0, pi)]
    scoop = box(-(L.pin1 + 1), -rb + .3, -.5, .5, h0 - 1, h0 + .5, 0); keyp = (0., L.pin1); key = cyl(D_KEY / 2, h0, h0 + 1.2, *keyp, n=24)
    flat = box(L.pin1 - .18, L.pin1 + 1, -1.2, 1.2, h0 - 1, h0 + .75)
    pin = pin - union([drill, scoop, key, flat] + sink)
    S.add("pin", pin, "steel_ground", ctr, job="hollow planet pin 6.5 mm, 100Cr6, ground: race of the needles; grease comes in at the notch behind, along the bore and out of two cross holes", turns="middle", group="pins", layer=3)
    kb = rev([(.18, 0), (D_KEY / 2 - .12, 0), (D_KEY / 2, .15), (D_KEY / 2, 1.05), (D_KEY / 2 - .12, 1.2), (.18, 1.2)], 24) - box(0, 1, -.09, .09, -1, 2)
    S.add("pin_lock", kb, "steel_spring", [M @ T(*keyp, h0) for M in ctr], job="slotted spring pin 1 x 1.2 mm, half in the planet pin and half in the carrier: the pin cannot turn if the press fit lets go", turns="middle", cut="whole", group="pins", layer=1, note="assumed")

    # ======================================================== carrier, two halves and three welds
    fr = occ(CAD.carrier1_front(L), .01, .15); re = occ(CAD.carrier1_rear(L), .01, .15); ten = [ccw(p) for p in loops(fr, (L.z_c1r0 + L.z_c1r1) / 2) if abs(area(p)) > 3][:3]; tcs = [CrossSection([p]) for p in ten]; ten = [thin(ccw(np.asarray(c.offset(-.55).offset(.55, m3.JoinType.Round, 2., 24).to_polygons()[0], float)), .003) for c in tcs]
    nip = [(c - CrossSection([p])).extrude(3).translate([0, 0, L.z_c1r0]) ^ ring(1, L.r_c1 + 5, L.z_c1r0, L.z_c1r1, NR) for c, p in zip(tcs, ten)]; fr = fr - union(nip); re = re + union(nip); r1c = L.r_c1; zf0, zf1 = L.z_c1f0, L.z_c1f1; zr0, zr1 = L.z_c1r0, L.z_c1r1
    pinsol = [move(cyl(L.pin1, h0 - 1, h1, n=NP), M) for M in ctr]; post = A["posts"]
    slotf = [move(box(-.5, .5, -(ro + .90), -(ro + .20), zf0 - .1, zf0 + .35), M) for M in ctr]; slotr = [move(box(-.5, .5, ro + .20, ro + .90, zr1 - .35, zr1 + .1), M) for M in ctr]
    go = L.r2["sa"] + .8; grooves = [move(box(go, p1 + .9, -.4, .4, zf1 - .14, zf1 + 1, 0), T(a=b + .35)) for b in ph] + [move(box(go, p1 + .1, -.4, .4, zf1 - .14, zf1 + 1, 0), T(a=b - .35)) for b in ph]
    lead = [move(rev([(0, zf0 - .1), (L.pin1 + .35, zf0 - .1), (L.pin1, zf0 + .25), (0, zf0 + .25)], NP), M) for M in ctr]
    marks = [move(text(str(i + 1), 1.3, .3), polar(r1c - .8, b, zf1 - .1, b - pi / 2)) for i, b in enumerate(ph)] + [move(cyl(.3, 0, 1, n=16), polar(r1c - .95, ph[0] + .14, zf1 - .15))]
    bal = [move(box(r1c - .45, r1c + 1, -2.6, 2.6, zf0 + .35, zf1 + 1), T(a=post[1]))]                                                                                                    # one milled flat on the heavy side
    fr = fr - union(pinsol + slotf + grooves + lead + marks + bal + [rim(r1c, zf1, C_EDGE), rim(r1c, zf0, .15, -1)])
    S.add("carrier_front", fr, "steel_gear", job="front half of carrier 1 with its three hollow posts, 18CrNiMo7-6: takes the planets' push and turns sun 2 in its toothed bore", turns="middle", group="carrier", layer=4)
    stake = [move(rev([(0, zr0 + .28), (0, zr0 - .1), (.34, zr0 - .1), (.28, zr0)], 12), M @ T((L.pin1 + .42) * cos(q), (L.pin1 + .42) * sin(q))) for M in ctr for q in (rad(38), rad(-40), rad(-105))]
    rh0, rh1 = L.r_hub + .35, p1 - .3; rho = (rh0 + rh1) / 2; qh = min(1.5, (rh1 - rh0) / 2 - .9)                # grease holes stand half way between hub and tenon
    holes = [cyl(qh, zr0 - 1, zr1 + 1, rho * cos(b), rho * sin(b), 40) for b in post] + [rev([(0, -.3), (qh + .25, -.3), (qh, .25), (0, .25)], 40).translate([rho * cos(b), rho * sin(b), zr0]) for b in post]
    scoops = [move(slab(poly([(rh0 - .55, -.95), (rh0 + 1.25, -.5), (p1 - rb + .2, -.5), (p1 - rb + .2, .5), (rh0 + 1.25, .5), (rh0 - .55, .95)]), zr0 - 1, zr0 + .5), M @ T(-p1)) for M in ctr]
    keys = [move(key, M) for M in ctr]; tr = (rho + qh + .1, rh1 - .4); th_ = min(.9, (tr[1] - tr[0]) * .9); mr = [arc_text("K31 0007", th_, sum(tr) / 2, post[0], zr0 + .08, back=True)] if th_ > .55 else []
    mr or print("stage_one: left out the number on the rear carrier plate, no room between grease hole and weld")
    re = re - union(pinsol + slotr + stake + holes + scoops + keys + mr + [rim(r1c, zr0, C_EDGE, -1), rim(L.r_hub + .35, zr0, .2, -1, -1)])
    S.add("carrier_rear", re, "steel_gear", job="rear half of carrier 1: sits on the posts' tenons and holds the pins at their other end; three slots catch grease at the hub and lead it into the hollow pins", turns="middle", group="carrier", layer=1)
    beads = []
    for p in ten:
        q = np.vstack([p, p[:1]]); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; n = int(d[-1] / .17); t = np.arange(n) * d[-1] / n; x, y = np.interp(t, d, q[:, 0]), np.interp(t, d, q[:, 1]); f = 1 + .10 * np.sin(np.arange(n) * 2.1) + .08 * rg.normal(size=n)
        beads.append(union([Manifold.sphere(1., 12).scale([.36 * k, .36 * k, .06 * k]).translate([u, v, zr0]) for u, v, k in zip(x, y, f)]))
    carr = [fr, re]
    S.add("weld_seam", [b - union(carr) for b in beads], "hot_blue", job="laser weld round a post's tenon, 0.7 mm wide, dark from the heat: the only thing that keeps the two carrier halves together", turns="middle", cut="whole", group="carrier", layer=1)
    cap = rev([(0, h1 - .75), (rb - .28, h1 - .75), (rb - .01, h1 - .48), (rb - .01, h1 - .05 - .2), (rb - .2, h1 - .25), (rb - .30, h1 - .45), (0, h1 - .55)], 48)
    S.add("pin_cap", cap, "steel_stainless", ctr, job="dished steel cap pressed into the front of the hollow pin: its grease goes to the needles and not to stage two", turns="middle", group="pins", layer=5, note="assumed")

    # ======================================================== ring 1, keys, glue, cup
    rr = L.r_ring1; zg0, zg1 = L.z_sh1, L.z_ring1f; R1 = occ(CAD.ring1(L), .004, .1); hole = thin(ccw(loops(R1, (zg0 + zg1) / 2)[1]), .002); tool = toothed(hole, zg0, zg1, -C_TOOTH, over=.3)
    kp = [polar(rr, b, zg0) for b in (rad(30), rad(150), rad(270))]; bands = [(zg0 + 1.5, zg0 + 2.3), (zg1 - 2.1, zg1 - 1.3)]
    rin = r1["ra"] - 1.6; blank = rev([(rin, zg0), (rr - .3, zg0), (rr, zg0 + .3), (rr, zg1 - .3), (rr - .3, zg1), (rin, zg1)], NR) - union([ring(rr - .1, rr + 1, *b, NR) for b in bands] + [move(cyl(D_KEY / 2, -1, 2.5, n=24), M) for M in kp])
    tipc = [rev([(rin + .8, z - s * .01), (r1["ra"] + .3, z - s * .01), (r1["ra"] - .02, z + s * .18), (rin + .8, z + s * .18)], NR) for z, s in ((zg0, 1), (zg1, -1))]
    marksr = [arc_text("K21 0007", .72, (r1["rf"] + rr) / 2, rad(75), zg0 + .06, back=True), move(cyl(.22, -1, .15, n=16), polar((r1["rf"] + rr) / 2, ph[0], zg0))]
    ringg = blank - union([tool] + tipc + marksr)
    S.add("ring1", ringg, "steel_gear", job="first ring gear, 80 teeth, 31CrMoV9 gas nitrided: stands still and makes the planets walk round", group="ring1", layer=0, explode=(0, 0, -1))
    S.add("ring1_key", dowel(D_KEY, 2.5), "steel_ground", kp, job="pin on the joint line, half in the ring and half in the cup: a second lock behind the glue", cut="whole", group="ring1", layer=1, explode=(0, 0, -1), note="assumed")
    S.add("ring1_glue", [ring(rr - .1, rr, *b, NR) - union([move(cyl(D_KEY / 2, -1, 2.52, n=24), M) for M in kp]) for b in bands], "threadlock_green", job="Loctite 648 in a turned groove: holds ring 1 in its cup, 2 MPa needed in a fall", group="ring1", layer=0, explode=(0, 0, -1))
    ro_ = L.r_cup; z1 = L.z_rim0; z2 = L.z_rim1; ri_ = r1["rf"] + .1; rs = L.r_sp_i - .02; zc0 = L.z_sh0; disc = CAD.disc_angles(L); zsn = (zc0 + .30, zc0 + .62)
    cup = rev([(rr, zc0 + .25), (rr + .25, zc0), (ro_ - .2, zc0), (ro_, zc0 + .2), (ro_, z1 - .8), (ro_ + .8, z1), (rs - .2, z1), (rs, z1 + .2), (rs, z2 - .15), (rs - .15, z2), (ri_ + .15, z2), (ri_, z2 - .15), (ri_, zg1), (rr, zg1)], NR)
    cup += union([move(slab(rect(1.1, 4.9, .15), z1, z2, .12), polar(L.r_sp_i + .2, a)) for a in A["lugs"]])
    # blind bosses behind it hold the baffle's screws and stay tight toward the magnets
    rbw = L.r_c2r + .75; rbs = min(L.r_cup + 2.3, rbw - 2.45); ba = around(6, 0.0); RB = 1.75; zbs = z1 - 1.45
    cup += union([rev([(0, zbs), (RB - .2, zbs), (RB, zbs + .2), (RB, z1 - .3), (RB + .4, z1 + .1), (0, z1 + .1)], 40).translate([rbs * cos(a), rbs * sin(a), 0]) for a in ba])
    rse = (L.r_ring2 + .20, L.r_ring2 + .75); seal = ring(rse[0], rse[1], z2 - .32, z2 + 1, NR)
    cup = cup - union([move(csk_cut(L), polar(L.r_lug, a, z1) @ flip) for a in disc] + [cyl(1.0, zbs + .30, z2 + 1, rbs * cos(a), rbs * sin(a), 36) for a in ba] + [seal] + [move(cyl(D_KEY / 2, -1, 2.5, n=24), M) for M in kp] + [rev([(rr - .1, zsn[0]), (rr, zsn[0]), (rr + SNAP + .04, zsn[0] + .12), (rr + SNAP + .04, zsn[1]), (rr - .1, zsn[1])], NR)]
                      + [move(box(-.15, .75, -1.7, 1.7, -1, 3), polar(L.r_sp_i + .3, CAD.lead_lug(L), z1)), arc_text("K22 0007", 1.3, rbs + 1.8, rad(-90), z1 + .08, back=True)])
    S.add("ring1_cup", cup, "alu_machined", job="7075 cup that carries ring 1 inside the rotor; its disc closes the gearbox off from the motor, its rim centres in the housing and six lugs take the torque", group="ring1", layer=0, explode=(0, 0, -1))
    SC = [polar(L.r_lug, a, z1) @ flip @ T(a=hand(i, 11)) for i, a in enumerate(disc)]; scr = csk_screw("M2", 3)
    S.add("cup_screw", scr, "steel_black_oxide", SC, job="M2 x 3 countersunk, ISO 14581, T6 from behind: holds the cup and ring 2 in the gear housing", cut="whole", group="ring1", layer=2, explode=(0, 0, -1))
    S.add("disc_seal", ring(rse[0] + .01, rse[1] - .01, z2 - .32, z2 - .005, NR), "rubber_grey", job="cured sealing bead in a groove of the disc: no grease creeps along the joint to the magnets", group="ring1", layer=1, note="assumed")
    tm = -(z2 - z1); S.add("cup_screw_lock", lock(scr, -2.9, tm - .05, 1.09, tm, 1), "threadlock_blue", SC[::2], job="Loctite 243 cured in patches in the roots of the thread, with a broken ring at the mouth of the hole", cut="whole", group="ring1", layer=2, explode=(0, 0, -1))
    S.add("cup_screw_lock", lock(scr, -2.9, tm - .05, 1.09, tm, 2), "threadlock_blue", SC[1::2], job="Loctite 243 cured in patches in the roots of the thread, with a broken ring at the mouth of the hole", cut="whole", group="ring1", layer=2, explode=(0, 0, -1))

    # ======================================================== grease shield, felt, shims, thrust washer, magnet plug
    zs0, zs1 = L.z_sh0 + .02, L.z_sh1 - .02; rh = L.r_hub; rsi = rh + .15; zc = L.z_sh0 - L.c["shield_collar"] + .2; rco = rh + 2.6; rf = rh + 1.3; zf = zc + .3; rso_ = rr - .03; tst = sum(T_SHIM); zft = zr0 - WASH_RUN; zfl = zft - T_THRUST - tst; rt0, rt1 = rh + 1.0, p1 - L.pin1 - .15          # the washer runs inside the pins, clear of welds and stakes
    sh = rev([(rsi, zc), (rco - .2, zc), (rco, zc + .2), (rco, zs0 - .25), (rco + .25, zs0), (rso_ - .25, zs0), (rso_, zs0 + .2), (rso_, zs1), (rsi, zs1)], NR)
    mpr, mpa = rso_ - 3.67, rad(180); sh += union([box(rco - .3, rso_ - 1.5, -.35, .35, zs0 - .45, zs0 + .1).rotate([0, 0, 15 + 30 * i]) for i in range(12)] + [ring(rso_ - 1.87, rso_ - 1.07, zs0 - .45, zs0 + .1, NR)] + [cyl(3.35, zc + .02, zs1, mpr * cos(mpa), mpr * sin(mpa), 48)])
    snaps = [move(slab(poly([(rso_ - .3, -1.4), (rso_ + SNAP, -1.2), (rso_ + SNAP, 1.2), (rso_ - .3, 1.4)]), zsn[0] + .10, zsn[1] - .02, .06), T(a=b)) for b in around(8, pi / 8)]
    grv = [rev([(rsi - .1, z), (rsi + .22, z + .08), (rsi + .22, z + .24), (rsi - .1, z + .30)], 96) for z in (zf + Z_FELT + .22, zf + Z_FELT + .60)]
    tab = move(rect(1.9, 1.9, .3).extrude(1.), polar(rt1 + .3, rad(40), zfl)); mg = polar(mpr, mpa, 0)
    M4 = SCREW["M4"]; sh = (sh + union(snaps)) - union(grv + [ring(rh - .5, rf, zf, zf + Z_FELT, 96), ring(rt0 - .04, rt1 + .04, zfl, zs1 + 1, NR), tab, move(cyl(2.0, zc - 1, zs1 + 1, n=36) + cyl(2.76, zc - 1, zc + .06 + .75, n=48), mg), arc_text("K24", 1.3, rco + 6.5, rad(-90), zs0 + .1, back=True)] + [move(cyl(.6, -1, .06, n=20), polar(rco + 2.9, b, zs0)) for b in around(4)] + [move(cyl(.8, -1, .12, n=24), polar(rco + 6.0, 0, zs0))])
    sh = sh - union([move(box(rso_ - .95, rso_ - .8, -1.6, 1.6, zs0 - 1, zs1 + 1), T(a=b)) for b in around(8, pi / 8)])
    S.add("grease_shield", sh, "peek", job="moulded PEEK disc behind the gears, eight noses snap into a groove of the cup: keeps grease out of the air gap and carries the thrust washer", group="shield", layer=6, explode=(0, 0, -1))
    fl = lathe(lambda a: [(rh + .02, zf + .04), (rf - .03, zf + .02), (rf - .03, zf + Z_FELT - .02), (rh + .02, zf + Z_FELT - .03 + .015 * sin(9 * a))], 0, 96)
    S.add("felt_ring", fl - box(0, 9, -.04, .04, 0, 50), "felt", job="wool felt soaked in oil, 0.75 mm, rubs on the rotor's sleeve: the last stop for grease before the magnets", group="shield", layer=7, explode=(0, 0, -1), note="assumed")
    z = zfl
    for t in T_SHIM:
        s = ring(rt0, rt1, z, z + t, NR) + move(rect(1.6, 1.6, .25).extrude(t), polar(rt1 + .35, rad(40), z)); s = s - union([move(text(f"{t:.2f}", .62 * (rt1 - rt0), 1), polar((rt0 + rt1) / 2, b, z + t * .6, b - pi / 2)) for b in (rad(100), rad(280))])
        S.add("end_play_shim", s, "steel_stainless", job=f"shim {t:.2f} mm, thickness etched on: the set is chosen until carrier 1 has {WASH_RUN:.2f} mm of end play", group="shield", layer=5 - T_SHIM.index(t), explode=(0, 0, -1), note="assumed"); z += t
    th = ring(rt0, rt1, z, z + T_THRUST, NR, c=.05) + move(rect(1.6, 1.6, .25).extrude(T_THRUST - .1), polar(rt1 + .35, rad(40), z)); th = th - union([move(box(rt0 - 1, rt1 - .4, -.3, .3, z + .18, z + 1), T(a=b)) for b in around(8, .2)])
    S.add("thrust_washer", th, "brass", job="bronze washer with eight oil grooves and a tang: the face carrier 1 leans on when sun 1 pushes it back", group="shield", layer=2, explode=(0, 0, -1), note="assumed")
    S.add("shield_glue", (blob((rso_ + .02, 0, zc0 + .22), (.42, .8, .2), 1) ^ ring(rso_ - .4, rr, zc0 - .05, zc0 + .30, NR)) - sh, "glue", [T(a=b) for b in around(8, 0.)], job="drop of Loctite 401 between shield and cup, half way between two snap noses", group="shield", layer=6, explode=(0, 0, -1))
    plug = _plug(zs1 - zc - .12); S.add("magnet_plug", plug - cyl(1.26, zs1 - zc - .12 - 1.0, 9, n=32), "brass", [mg @ T(z=zc + .06)], job=f"M4 fine plug with a slot, screwed in from the motor side: comes out with the wear dust at every service; it stands {zr0 - zs1 + .06:.1f} mm behind the turning carrier on purpose, which has only {WASH_RUN:.2f} mm of end play", cut="whole", group="shield", layer=8, explode=(0, 0, -1), note="assumed")
    S.add("plug_oring", sweep([(2.25 * cos(q), 2.25 * sin(q), .55) for q in around(48)], circle(.2, 8), close=True), "viton_brown", [mg @ T(z=zc + .06)], job="O-ring 4.1 x 0.4 mm pressed under the plug's rim: no grease leaves along the thread", cut="whole", group="shield", layer=8, explode=(0, 0, -1), note="assumed")
    fz = [Manifold.cylinder(.07 + .08 * q, .035, .006, 5).transform((T(r_ * cos(b), r_ * sin(b), 0) @ ry(.5 * r_ * cos(b)) @ rx(-.5 * r_ * sin(b)))[:3]) for q, b, r_ in zip(rg.random(70), rg.uniform(0, 6.28, 70), 1.15 * np.sqrt(rg.random(70)))]
    S.add("wear_dust", union(fz), "steel_phosphated", [mg @ T(z=zs1 - .06 + .001)], job="fine steel dust from running in, stood up along the magnet's field", cut="whole", group="shield", layer=7, explode=(0, 0, -1))
    S.add("dust_magnet", cyl(1.25, 0, 1.0, n=32, c=.12), "magnet_nickel", [mg @ T(z=zs1 - 1.06)], job="neodymium disc 2.5 x 1 mm glued into the plug: catches steel dust before the needles do", cut="whole", group="shield", layer=7, explode=(0, 0, -1), note="assumed")

    # ======================================================== between the stages: baffle on the front of the disc
    zb = z2; bi = r1c + .6; T_B = .7; T_W = .7
    bf = rev([(bi, zb + .55), (bi + .5, zb), (rbw + .2, zb), (rbw + T_W, zb + .5), (rbw + T_W, zb + 4.3), (rbw + T_W - .2, zb + 4.5), (rbw + .2, zb + 4.5), (rbw, zb + 4.2), (rbw, zb + T_B + .5), (rbw - .5, zb + T_B), (bi + 1.0, zb + T_B), (bi + .55, zb + 1.35), (bi, zb + 1.35)], NR)
    bf += union([move(poly([(0, 0), (1.3, 0), (.25, 3.4), (0, 3.4)]).extrude(.7).translate([0, 0, -.35]), T(a=b) @ T(rbw + T_W - .1, 0, zb + .05) @ rx(pi / 2)) for b in around(18, rad(10))])
    bf = bf - union([cyl(1.55, zb - 1, zb + 9, rbs * cos(a), rbs * sin(a), 36) for a in ba] + [move(box(rbw - .5, rbw + 2.5, -1.6, 1.6, zb + 2.4, zb + 9, .0), T(a=b)) for b in around(6, pi / 6)] + [slab(sec(bi + 1.85, rbs - 2.4, b - .36, b + .36, .6), zb - 1, zb + .4) for b in around(6, pi / 6)])
    S.add("grease_baffle", bf, "plastic_black", job="moulded ring in the empty place between the stages: its wall keeps grease at the second planets, its inner lip keeps stage one's grease at stage one", group="baffle", layer=6, note="assumed")
    BL = [T(rbs * cos(a), rbs * sin(a), zb, a) for a in ba]
    S.add("baffle_bush", ring(1.05, 1.5, 0, T_B, 36, c=.06), "brass", BL, job="brass bush through the plastic: the screw clamps metal on metal and the plastic cannot creep", cut="whole", group="baffle", layer=7, note="assumed")
    hd = rev([(0, 0), (1.7, 0), (1.85, .12), (1.75, .75), (1.5, .95), (0, .95)], 40) - move(poly([_torx(1.7)(q) * np.array([cos(q), sin(q)]) for q in around(36)]).extrude(2), T(z=.35))
    bs = hd + _screw(2.0, .4, 3.0, [(0., 1.0), (.05, .01)])
    BS = [M @ T(z=T_B, a=hand(i, 12)) for i, M in enumerate(BL)]; S.add("baffle_screw", bs, "steel_black_oxide", BS, job="M2 x 3 low head, T6: holds the baffle on the disc, in a blind thread so that no grease finds the motor", cut="whole", group="baffle", layer=8, note="assumed")

    for k in (0, 1): S.add("baffle_screw_lock", lock(bs, -2.8, -T_B - .05, 1.04, -T_B, 3 + k), "threadlock_blue", BS[k::2], job="Loctite 243 cured in patches in the thread of the blind boss, with a broken ring at its mouth", cut="whole", group="baffle", layer=8, note="assumed")

    # ======================================================== grease
    sun = occ(CAD.sun1(L), .01, .15); sunx = sun.scale([1.006, 1.006, 1.]); gears = [move(planet, M) for M in PL]; gap = lambda k: math.atan2(*hole[np.argmax(np.hypot(*hole.T))][::-1]) + 2 * pi * k / g1["z_ring"]
    # thin and wet: a film in the roots, a few small beads, nothing that a finger could lift off
    rfz, raz = r1["rf"], r1["ra"]; hs = CrossSection([hole]); skin = lambda t: hs - CrossSection([inset(hole, t)]); ringroot = skin(.055).extrude(zg1 - zg0 - .1).translate([0, 0, zg0 + .05]); b1, b2 = [], []
    for k in range(g1["z_ring"]):
        a = gap(k); at_ = lambda z: (rfz * cos(a), rfz * sin(a), z)
        if rg.random() < .75: b2.append(blob(at_(rg.uniform(zp0 + .4, zp1 - .4)), (.42, .42, rg.uniform(.6, 1.9)), k + 100, a, n=12))
        if rg.random() < .55: b2.append(blob(at_(zg0 + rg.uniform(.4, 1.3)), (.5, .45, rg.uniform(.4, .9)), k + 200, a, n=12))
        if rg.random() < .14: q = rg.uniform(.13, .22); b1.append(blob(at_(zp0 - rg.uniform(.35, .9)), (q * 1.3, q, q * 1.5), k, a, .06, n=14))
    S.add("grease_ring_ends", union(b1) - ringg, "grease", job="small beads the mesh pushed out behind the planets", group="grease", layer=0, explode=(0, 0, -1)); beads_ = S.parts[-1]["body"]
    S.add("grease_ring_roots", (ringroot ^ union(b2)) - union([ringg, beads_] + gears), "grease", job="wet film left in the roots of ring 1", group="grease", layer=0, explode=(0, 0, -1)); roots_ = S.parts[-1]["body"]
    w = wave(3, (3, 7, 13, 29)); w2 = wave(5, (4, 9, 17, 31))
    S.add("grease_fillet", [keep(smear(rfz + .15, zs1 + .02, c, h, lambda a: .20 + .09 * w(a), lambda a: .75 + .28 * w2(a), corner=True, n=60) - union([ringg, beads_, roots_]), .001) for c, h in ((.5, .42), (1.75, .6), (3.3, .35), (4.7, .7))], "grease", job="thin fillet of grease thrown against the corner of shield and ring, Klüberplex BEM 34-132", group="grease", layer=1, explode=(0, 0, -1))
    wb = wave(8, (2, 5, 11, 23)); S.add("grease_baffle_bead", [smear(rbw + .02, zb + T_B, c, h, lambda a: .62 + .06 * wb(a), lambda a: .66 + .07 * wb(a + 2), corner=True) - bf for c, h in ((1.1, .22), (2.6, .35), (4.9, .16))], "grease", job="thin line of grease in the baffle's corner, where the second carrier throws it", group="grease", layer=6)
    # planets: streaks in the roots, smears where the teeth end, a wet film on a few flanks; each planet its own
    pr = r1["pf"]; ga = [pitch * (k + .5) for k in range(g1["z_planet"])]; film = CrossSection([inset(P, -.014)]) - CrossSection([P]); coat = (CrossSection([inset(P, -.055)]) - CrossSection([P])).extrude(face - .3).translate([0, 0, .15])
    ends = CrossSection([inset(P, .1)]).extrude(1); ends = ends.translate([0, 0, face]) + ends.translate([0, 0, -1])                      # smears lie on the end faces of the teeth, they do not span the gaps
    for i, M in enumerate(PL):
        inv = np.linalg.inv(M); near = [move(x, inv) for x in (ringg, sun)]; wv = wave(20 + i, (2, 3, 7, 13, 29)); wu = wave(30 + i, (2, 4, 9, 17, 31)); C = ctr[i]
        bb = [blob((pr * cos(a), pr * sin(a), rg.uniform(.5, 3.5)), (.4, .42, rg.uniform(.5, 1.7)), 300 + 40 * i + k, a, n=12) for k, a in enumerate(ga) if rg.random() < .7]
        ee = [smear(ro + .93, z, rg.uniform(0, 6.28), rg.uniform(.18, .55), lambda a: .045 + .025 * wv(a), lambda a: (r1["pa"] - .27 - ro - .93) * (.75 + .25 * wu(a)), up=u) for z, u in ((0, -1), (face, 1)) for _ in range(3)]
        S.add("grease_planet", ((coat ^ union(bb)) + (union(ee) ^ ends)) - union([planet] + near + [move(ws, inv @ W) for W in WP] + [move(x, inv) for x in (fr, re)]), "grease", [M], job="streaks in the tooth roots of a planet and smears where the mesh has pushed grease past the tooth ends", turns="planet1", group="grease", layer=2)
        mask = union([sector(pr - .4, r1["pa"] + 1, q, q + rg.uniform(.5, 1.0), .25 + .3 * rg.random(), face - .25 - .3 * rg.random()) for q in rg.uniform(0, 6.28, 4)])
        S.add("oil_film_planet", (film.extrude(face) ^ mask) - union(near + [S.parts[-1]["body"], move(roots_, inv)]), "oil_film", [M], job="wet film on flanks that have just left the mesh", turns="planet1", group="grease", layer=2)
        nn = [move(ndl.scale([1.004, 1.004, 1.0]), polar(rp, q, zm)) for q in around(Z)]
        gn = lathe(lambda a: [(rp + .60 + .08 * wu(a), zp0 + .27), (bore - .03, zp0 + .25), (bore - .03, zp1 - .30 + .05 * wv(a)), (rp + .60 + .08 * wv(a), zp1 - .30 + .05 * wu(a))], 0, 104) + lathe(lambda a: [(L.pin1 + .02, zp0 + .25), (rp - .60 + .07 * wv(a), zp0 + .27), (rp - .60 + .07 * wu(a), zp1 - .27), (L.pin1 + .02, zp1 - .25)], 0, 104)
        gaps = [q for q in (gn - union(nn)).decompose() if q.volume() > .01]                                  # one piece in each gap, some gaps stay dry
        S.add("grease_needles", union([q for k, q in enumerate(gaps) if k % 7 == 0 or rg.random() < .7]), "grease", [C], job="grease in the gaps of the needle set, fed from the hollow pin", turns="middle", group="grease", layer=2)
        a = ph[i]; nip_ = lambda r: math.acos((r * r + p1 * p1 - r1["pa"] ** 2) / (2 * r * p1)); x = [blob((r * cos(a + d), r * sin(a + d), zp0 + rg.uniform(1.2, 2.8)), (.45, .5, rg.uniform(.4, .8)), 700 + 20 * n + i, a + d) for n, (r, d) in enumerate(((r1["sa"] + .15, nip_(r1["sa"] + .02) + .05), (raz - .15, nip_(raz - .02) + .015)))]
        S.add("grease_wedge", keep((union(x) ^ ring(r1["sa"] + .025, raz - .025, zp0, zp1, NR)) - move(cyl(r1["pa"] + .025, -1, face + 1, n=NR), M), .001), "grease", job="small wedges of grease in the nips where teeth go into mesh; they lie between the tip circles and travel with the carrier", turns="middle", group="grease", layer=2)
        wp = wave(40 + i, (1, 2, 3)); wq = wave(50 + i, (1, 2, 4)); zz = np.linspace(h0 + .7, h1 - .8, 15); lump = lambda a, u: .03 + min(1., 6 * u, 6 * (1 - u)) * (.10 + .05 * wp(a + 1.6 * u) + .03 * wq(a - 2 * u))          # a coat of uneven thickness, thin at both ends
        pc = lathe(lambda a: [(rb - .01, zz[0]), (rb - .01, zz[-1])] + [(rb - .02 - max(.03, lump(a, (z - zz[0]) / (zz[-1] - zz[0]))), z) for z in zz[::-1]], 0, 72)
        S.add("grease_pin", pc - pin, "grease", [C], job="store of grease on the wall of the hollow pin, enough for the needles between two services", turns="middle", group="grease", layer=3)
    fr_ = skin(.014); mask = union([sector(raz - .6, rr - .4, q, q + rg.uniform(.15, .4), zp0 + .3 * rg.random(), zp1 - .3 * rg.random()) for q in rg.uniform(0, 6.28, 9)])
    S.add("oil_film_ring", (fr_.extrude(7).translate([0, 0, zg0]) ^ mask) - union(gears + [move(p["body"], M) for p in S.parts if p["name"] in ("grease_ring_roots", "grease_wedge", "grease_planet") for M in (p["places"] or [np.eye(4)])]), "oil_film", job="wet film left on ring flanks by the last mesh", group="grease", layer=0, explode=(0, 0, -1))


def arc_text(s, h, r, a, z, back=False, depth=.3):
    """engraving tool for letters that follow the turn at radius r round angle a, tops outward; back: read from behind. It starts at z and stands depth into the free side"""
    w = .74 * h; n = len(s); out = []; W = {" ": .55, "1": .75, "-": .75, ".": .5, "I": .5, "m": 1.25, "K": 1., "M": 1.2}; x = np.cumsum([0] + [w * W.get(c, 1.) for c in s]); d = -1 if back else 1
    for c, x0, x1 in zip(s, x, x[1:]):
        if c != " ": q = a - d * ((x0 + x1) / 2 - x[-1] / 2) / r; out.append(move(text(c, h, depth), T(r * cos(q), r * sin(q), z, q - pi / 2) @ (np.diag([-1., 1, -1, 1]) if back else np.eye(4))))
    return union(out)
def keep(m, v): return union([q for q in m.decompose() if q.volume() > v])
def smear(r, z, a, half, h, w, up=1, corner=False, n=26):
    """streak of grease along the turn: centre a, half its length in radians, height h(angle) and width w(angle), thin at both ends. corner: it leans against a wall at r and grows inward"""
    R = []
    for t in np.linspace(-1, 1, n):
        b = a + half * t; k = max(.04, 1 - abs(t) ** 2.4); hh, ww = max(.03, h(b)) * k, max(.08, w(b)) * k
        q = [(r, z - .0), (r - ww, z), (r - .6 * ww, z + .35 * hh), (r - .25 * ww, z + .7 * hh), (r, z + hh)] if corner else [(r - .06 * k, z - up * .25 * k), (r + ww, z - up * .25 * k), (r + ww * 1.02, z + up * .2 * hh), (r + .7 * ww, z + up * hh), (r + .25 * ww, z + up * .9 * hh), (r - .06 * k, z + up * .3 * hh)]
        R.append([(x * cos(b), x * sin(b), y) for x, y in q])
    return loft(R)
def sec(ri, ro, a0, a1, r): """sector outline with corners of radius r""" ; t = np.linspace(a0, a1, 14); return poly([(ro * cos(q), ro * sin(q)) for q in t] + [(ri * cos(q), ri * sin(q)) for q in t[::-1]]).offset(-r).offset(r, m3.JoinType.Round, 2., 24)
def lock(screw, z0, z1, rm, zm, seed):
    """thread locker as it looks after a screw is taken out: patches in the roots between z0 and z1, and a broken ring of radius rm at the mouth zm"""
    g = np.random.default_rng([seed, 77]); wedge = lambda a, w, u, v: sector(.3, 1.6, a, a + w, u, v, 8); q = g.uniform(z0, z1 - .35, 6)
    root = (cyl(.86, z0, z1, n=36) - screw) ^ union([wedge(g.uniform(0, 2 * pi), g.uniform(.6, 1.9), u, min(z1, u + g.uniform(.3, .7))) for u in q])
    lip = (cyl(rm, zm + .005, zm + .11, n=36) - screw) ^ union([wedge(a + g.uniform(0, .5), w, zm - .1, zm + .3) for a, w in zip((0., 2.2, 4.3), g.uniform(.7, 1.5, 3))])
    return keep(root + lip, 2e-4)
def csk_cut(L):
    s = SCREW["M2"]; return cyl(s["clear"] / 2, -4, .5, n=32) + rev([(0, .5), (s["cd"] / 2 + .05, .5), (s["cd"] / 2 + .05, -.12), (s["clear"] / 2, -s["ch"] - .02), (0, -s["ch"] - .02)], 48)
def _plug(h):
    """M4 x 0.5 plug, its rim with the slot at z = 0, the thread toward +z"""
    return move(_screw(4.0, .5, h - .35, [(0., 2.7), (.28, 2.7), (.35, 2.6), (.35, .01)]), T(z=.35) @ rx(pi)) - box(-3, 3, -.35, .35, -1, .22)
from kit import _screw, _torx
