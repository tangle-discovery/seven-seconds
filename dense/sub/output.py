"""The output side: crossed roller bearing RAU5005, its keeper with twelve M2 screws, lip seal with garter spring, output flange with shim, dowels, inserts and seals.
Turning ("knee"): inner ring, flange, shim, flange screws, dowels, inserts, spigot ring, tube ring. Standing: outer ring, plug, keeper, lip seal, bearing seals. Rollers and spacers turn at half the angle.
The angle scale is on the shin hub and its pointer on the thigh ring; grease goes in through the two ports in the gear housing's side: this face lies under the shin."""
from kit import *

# ---- sizes of this file, each with its reason
N = 240                 # facets of every big ring, the same for all, so that touching faces share their facets
FIT = .013              # what a round face stands back from the neighbour's: half the chord error, so facets do not cut each other
BRG = L.me["output_bearing"]
D_ROLL = 2.0; N_ROLL = 2 * round(24 * BRG["pitch_mm"] / 54.7)              # analysis/bearing/report.json: 48 rollers of 2.0 mm on 54.7 mm give THK's ratings and tilt back; the same spacing on another pitch, always even
GAP = .25               # half the slot between the two rings
UC = .16, .12           # race undercut: half width, depth; lets the grinding wheel run out and holds grease
R_PLUG = 1.45           # filling hole: a roller goes through it on the slant
SG = .84, .20, .45      # seal groove in the outer ring: distance of its middle from the ring face, half width, depth
R_CASE = L.obD - 1.08   # lip seal outside: leaves 1.1 mm of keeper to the screw heads
SPR = .24, .17, .25     # garter spring: coil mean radius, wire, pitch
J0 = rad(-32)           # where the garter spring's ends are screwed together
R_WEB_IN = L.r_hub3 - 1.35                # inside of the flange spigot: 0.55 mm behind the O-ring groove
RELIEF = .22            # face relief of the flange, so the shin hub lands on the band of the bolts and does not rock
R_BORE_BOSS = L.tube_ro + 1.9             # boss round the wire tube with the bore ring
NK = len(A["keeper"]); A_MID = around(NK, A["keeper"][0] - pi / NK)          # middles between the keeper screws, as in gear_housing.py
PORTS = (A_MID[2], A_MID[2 + NK // 2]), L.z_r21 + 1.78, .70                # the gear housing's two grease ports open here (its A_FILL and FILL_Z): angles, z, radius of my notch
ROOM = 1.0              # metal left between two holes
WORD = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 8: "eight", 10: "ten", 12: "twelve"}
MARK = .035             # depth of laser marks


def csk(size, t, extra=.015):
    """seat for a flat head flush with z = 0, through a plate t thick"""
    s = SCREW[size]; r = s["cd"] / 2 + extra
    return rev([(0, .5), (r + .03, .5), (r + .03, 0), (r, -.12), (s["d"] / 2 + extra, -s["ch"]), (s["clear"] / 2, -s["ch"]), (s["clear"] / 2, -t - 1), (0, -t - 1)], 40)
def bore(r, z0, z1, c=.2, n=40):
    """through hole from z0 to z1 with both edges broken by c"""
    return rev([(0, z0 - .5), (r + c, z0 - .5), (r + c, z0), (r, z0 + c), (r, z1 - c), (r + c, z1), (r + c, z1 + .5), (0, z1 + .5)], n)
def wavy(sec, amp, seed, n=N, k=7):
    """a ring of grease or sealant: section [(r, z), ...] closed, its size swelling and shrinking round the turn"""
    g = np.random.default_rng(seed); q = np.array(around(n)); w = sum(g.normal() / (1 + .15 * j) * np.cos(j * q + g.uniform(0, 6.28)) for j in range(1, k)); w = 1 - amp * (w - w.min()) / (w.max() - w.min()); s = np.asarray(sec, float); c = s.mean(0)
    return loft([np.stack([(c[0] + (s[:, 0] - c[0]) * f) * cos(a), (c[0] + (s[:, 0] - c[0]) * f) * sin(a), c[1] + (s[:, 1] - c[1]) * f], 1) for a, f in zip(q, w)], close=True)
def garter(R, zc, r, d, pitch, n=10, m=6):
    """coil spring closed to a ring; the last 5 turns are wound narrower and screwed into the first ones"""
    k = round(2 * pi * R / pitch); t = np.linspace(0, 2 * pi * k, k * n, endpoint=False); a = t / k; e = np.stack([np.cos(a), np.sin(a), 0 * a], 1); z = np.array([0, 0, 1.]); u = np.cos(t)[:, None] * e + np.sin(t)[:, None] * z
    j = np.abs((a - J0 + pi) % (2 * pi) - pi) * R / pitch; r = r * (1 - .16 * np.clip(3.5 - np.abs(j - 4.5), 0, 1))[:, None]; r = r * (1 - .10 * np.clip(1.5 - j, 0, 1))[:, None]
    P = R * e + r * u + zc * z; g = np.roll(P, -1, 0) - np.roll(P, 1, 0); g /= np.linalg.norm(g, axis=1)[:, None]; v = np.cross(g, u); v /= np.linalg.norm(v, axis=1)[:, None]; w = np.cross(v, g)
    return loft([p + d / 2 * (np.cos(q)[:, None] * w0 + np.sin(q)[:, None] * v0) for q in [np.array(around(m))] for p, w0, v0 in zip(P, w, v)], close=True)
def arc_text(s, r, a, h, depth=MARK, inward=False, gap=.0):
    """letters along a circle, centred on angle a, read from outside in (tops outward), or from the middle (inward)"""
    adv = {" ": .42, ".": .34, "1": .5, "I": .36, "-": .46, ":": .34, "x": .62, "M": .92, "·": .34, "W": 1.0, "m": .92}; w = [h * (adv.get(c, .74) + gap) for c in s]; x = -sum(w) / 2; out = []
    for c, wi in zip(s, w):
        q = (x + wi / 2) / r; x += wi
        if c == " ": continue
        b = a + q if inward else a - q; out.append(move(text(c, h, depth), T(r * cos(b), r * sin(b), 0, b + pi / 2 if inward else b - pi / 2)))
    return union(out)


def bearing(S, L):
    z0, z1 = L.z_ob0, L.z_ob1; zm = (z0 + z1) / 2; pr = L.me["output_bearing"]["pitch_mm"] / 2; h = D_ROLL / sqrt(2); u, ud = UC; b = h - GAP; e = .05; c = .2; sg, sw, sd = SG
    ri, ro = pr - GAP, pr + GAP; bi, bo = L.obd + FIT, L.obD - FIT
    inner = rev([(bi + c, z0), (ri - .1, z0), (ri, z0 + .1), (ri, zm - b - e), (ri - e, zm - b + e), (pr - h + u, zm - u), (pr - h - ud, zm - u), (pr - h - ud, zm + u), (pr - h + u, zm + u), (ri - e, zm + b - e), (ri, zm + b + e), (ri, z1 - .1), (ri - .1, z1), (bi + c, z1), (bi, z1 - c), (bi, z0 + c)], N)
    groove = lambda z: [(ro, z - sw), (ro + sd, z - sw), (ro + sd, z + sw), (ro, z + sw)]
    outer = rev([(ro + .1, z0), (bo - c, z0), (bo, z0 + c), (bo, z1 - c), (bo - c, z1), (ro + .1, z1), (ro, z1 - .1)] + groove(z1 - sg)[::-1] + [(ro, zm + b + e), (ro + e, zm + b - e), (pr + h - u, zm + u), (pr + h + ud, zm + u), (pr + h + ud, zm - u), (pr + h - u, zm - u), (ro + e, zm - b + e), (ro, zm - b - e)] + groove(z0 + sg)[::-1] + [(ro, z0 + .1)], N)
    ap = rad(75 + 15); M = radial(0, ap, zm); hole = move(cyl(R_PLUG, ro - 1, bo + 1, n=48) + rev([(0, bo - .06), (R_PLUG, bo - .06), (R_PLUG + .08, bo + .03), (0, bo + .03)], 48), M); rp = L.obD - .88
    plug = (outer ^ move(cyl(R_PLUG - .012, ro - 1, bo - .025, n=48), M)); pin = rev([(0, z0 + .12), (.36, z0 + .12), (.366, z0 + .16), (.448, z1 - .1), (.40, z1 - .05), (0, z1 - .05)], 24).translate([rp * cos(ap), rp * sin(ap), 0]); ph = rev([(0, z0 - .1), (.37, z0 - .1), (.465, z1 + .1), (0, z1 + .1)], 24).translate([rp * cos(ap), rp * sin(ap), 0])
    code = arc_text(BRG["id"] + " C0", L.obD - 1.3, rad(-90), 1.0).translate([0, 0, z1 - MARK]); outer = less(outer, hole, ph, code); plug = plug - ph
    S.add("bearing_inner_ring", inner, "steel_ground", job=f"inner ring of the crossed roller {BRG['id']}, {2 * L.obd:g} mm bore: sits on carrier 2 and carries the shin", turns="knee", layer=4)
    S.add("bearing_outer_ring", outer, "steel_ground", job=f"outer ring of the crossed roller {BRG['id']}, {2 * L.obD:g} mm outside: sits in the gear housing, clamped by the keeper", layer=2)
    S.add("filling_plug", plug, "steel_ground", job="closes the hole the rollers went in through; its inner end carries the race on", explode=(cos(ap), sin(ap), 0), layer=1, cut="whole", note="assumed")
    S.add("taper_pin", pin, "steel_turned", job="taper pin 0.8 x 5 that keeps the filling plug from turning or coming out", layer=4, cut="whole", note="assumed")
    # rollers: alternate ones turned by 90 degrees, all at 45 degrees to the axis
    l = .94 * D_ROLL / 2; r = D_ROLL / 2 - .006; roll = rev([(0, -l + .03), (r * .45, -l), (r - .13, -l), (r - .04, -l + .04), (r, -l + .13), (r, l - .13), (r - .04, l - .04), (r - .13, l), (r * .45, l), (0, l - .03)], 36)
    at = [(2 * pi * i / N_ROLL, 1 if i % 2 else -1) for i in range(N_ROLL)]; S.add("crossed_roller", roll, "steel_bright", [polar(pr, a, zm) @ ry(s * pi / 4) for a, s in at], job="roller 2.0 mm, every second one turned the other way, so one row takes push, pull and tipping", turns="knee*0.5", cut="whole", layer=3, note="count and size from analysis/bearing: they give the maker's ratings back")
    H = pi / N_ROLL; k = .92
    for s in (1, -1):
        body = move(slab(rect(2 * k, 2 * k, .12), -1.38, 1.38), T(pr, 0, zm) @ rx(-pi / 2) @ rz(pi / 4)); cuts = [move(cyl(D_ROLL / 2 + .025, -3, 3, n=48), polar(pr, q * H, zm) @ ry(q * s * pi / 4)) for q in (-1, 1)]; oil = union([move(cyl(.3, -2, 2, n=16), T(pr, 0, zm) @ rx(pi / 2))] + [move(cyl(.26, -2, 2, n=12), T(pr, 0, zm) @ rx(-pi / 2) @ rz(j * pi / 2 + pi / 4) @ T(x=k + .12)) for j in range(4)])
        S.add("roller_spacer", less(body, cuts, oil), "cage_polyamide", [T(a=a + H) for a, q in at if q == -s], job="keeps two crossed rollers from rubbing on each other and carries grease in its middle hole", turns="knee*0.5", cut="whole", layer=3, note="assumed")
    g = np.random.default_rng(12); tubes = []
    for i in range(3):                                                  # smears of grease left on the row between roller and spacer: a skin 0.045 thick on the spacer's faces with a ragged edge
        q = move(slab(rect(2 * k + .09, 2 * k + .09, .1) - rect(2 * k + .004, 2 * k + .004, .12), -.8, 1.0), T(pr, 0, zm) @ rx(-pi / 2) @ rz(pi / 4)); f = pi / 4 + pi / 2 * g.integers(0, 4, 3)
        lumps = union([move(ball(1., 14).scale([.34 + .5 * g.random(), .22 + .35 * g.random(), .3]), T(pr, 0, zm) @ rx(-pi / 2) @ rz(a + .02) @ T(x=.94, y=g.uniform(-.6, .6)) @ ry(pi / 2) @ T(x=g.uniform(-.75, .75))) for a in f for _ in range(2)]); tubes.append((q ^ lumps) - union(cuts))
    [S.add("roller_grease", q, "grease", [T(a=a + H) for j, (a, q_) in enumerate(at) if q_ == 1 and (j // 2) % 3 == i], job="grease squeezed out between rollers and race, left on the spacers", turns="knee*0.5", cut="whole", layer=3) for i, q in enumerate(tubes)]
    S.add("plug_mark", stroke(.95, .55, .045, 3), "paint_green", [polar(L.obD - 2.6, ap, z1 + .021)], job="paint dot over the filling plug, so the fitter turns that spot away from the load", cut="whole", layer=4)
    for nm, z, ly in (("front", z1 - sg, 5), ("rear", z0 + sg, 1.5)): S.add("bearing_seal", rev([(ri + .04, z - .05), (ri + .24, z - .16), (ro + sd - .01, z - sw + .01), (ro + sd - .01, z + sw - .01), (ri + .24, z + .16), (ri + .04, z + .05)], N), "rubber_black", job=f"{nm} seal strip of the bearing, snapped into its groove, 0.04 mm clear of the inner ring", layer=ly)
    S.add("race_grease", wavy([(pr - h - ud + .005, zm - u + .01), (pr - h + .03, zm - u + .01), (pr - h + .1, zm), (pr - h + .03, zm + u - .01), (pr - h - ud + .005, zm + u - .01)], .25, 1), "grease", job="grease held in the undercut of the inner race", turns="knee", layer=4)
    S.add("race_grease", wavy([(pr + h + ud - .005, zm + u - .01), (pr + h - .03, zm + u - .01), (pr + h - .1, zm), (pr + h - .03, zm - u + .01), (pr + h + ud - .005, zm - u + .01)], .25, 2), "grease", job="grease held in the undercut of the outer race", layer=2)
    S.add("gap_grease", [wavy([(ri + .01, z - .07), (ro - .01, z - .07), (ro - .01, z + .07), (pr, z + .03), (ri + .01, z + .07)], .45, 3 + i) for i, z in enumerate((zm + b + .215, zm - b - .215))], "grease", job="collar of grease behind the seal strip, first fill 0.3 g", layer=3)
    # what stands behind and beside it
    rb = L.ob_out - FIT; rs = max(L.ob_in, L.g2["centre_mm"] + L.pin2) + L.c["air_radial"]; S.add("rear_grease_shield", less(rev([(rs, z0 - .55), (rb - .3, z0 - .55), (rb - .3, z0 - 1.4), (rb - .1, z0 - 1.5), (rb, z0 - 1.3), (rb, z0 - .13), (rb - .15, z0 - .02), (rb - .35, z0 - .02), (rb - .55, z0 - .3), (rs, z0 - .3)], N), [move(cyl(PORTS[2], L.ob_out - 1, L.ob_out + 1, n=32), radial(0, a, PORTS[1])) for a in PORTS[0]]), "cage_polyamide", job="keeps wear dust of the second gear stage out of the bearing; two notches let grease in from the housing's ports", layer=1, note="assumed")
    S.add("retainer_bead", wavy([(L.obD + .01, z1 - L.c["proud"] + .01), (L.obD + .32, z1 - L.c["proud"] + .01), (L.obD + .2, z1 - .05), (L.obD + .01, z1 - .03)], .5, 5), "threadlock_green", job="bearing retainer squeezed out of the seat of the outer ring", layer=2)


def lip_seal(S, L):
    z0, z1 = L.z_ob1, L.z_ob1 + L.c["keeper_t"]; rf = L.r_flange; ro = R_CASE; zt = z1 - .22; t = .2; w = .22
    case = rev([(ro - w, z0 + .06), (ro - .05, z0 + .06), (ro, z0 + .14), (ro, zt - .12), (ro - .12, zt), (rf + 1.12, zt), (rf + 1.12, zt - t), (ro - w - .08, zt - t), (ro - w, zt - t - .08)], N)
    zs, rs, rg = z0 + .50, rf + .70, SPR[0] + SPR[1] / 2                                    # middle of the garter spring, its outside radius
    body = poly([(rf, z0 + .60), (rf + .16, z0 + .20), (rf + .30, z0 + .13), (rf + .86, z0 + .13), (rf + .92, z0 + .20), (rf + .92, z0 + .34), (rf + .70, z0 + .50), (rf + .92, z0 + .70), (rf + .92, z0 + .84), (rf + .80, z0 + .92), (rf + .86, zt - t - .14), (rf + 1.0, zt - t - .10), (ro - w - .22, zt - t - .10), (ro - w - .12, zt - t - .01), (rf + 1.05, zt - t - .01),
                 (rf + 1.05, zt + .01), (rf + 1.30, zt + .01), (rf + 1.26, zt + .12), (rf + .60, zt + .12), (rf + .16, zt + .30), (rf + .04, zt + .27), (rf + .03, zt + .22), (rf + .34, zt - .12), (rf + .30, z0 + .95)]) - CrossSection.circle(rg + .012, 28).translate([rs, zs])
    rub = max(body.decompose(), key=lambda q: q.area()).revolve(N); rub = rub - case; rub = rub + (union([sector(rf + .66, rf + 1.24, a + q - .0035, a + q + .0035, zt + .05, zt + .19) for a in around(36, .04) for q in (-.018, .018)]))
    case = less(case, *[arc_text(f"{2 * rf:.0f} x {2 * ro:.0f} x {zt - z0:.1f}  NBR", rf + 1.62, rad(a), .42, .06, inward=sin(rad(a)) > 0).translate([0, 0, zt - .03]) for a in (-140, -20, 90)])
    S.add("seal_case", case, "steel_stainless", job="pressed steel case of the lip seal, trapped between the keeper's lip and the bearing", layer=5)
    S.add("seal_lip", rub, "rubber_black", job="rubber bonded to the case: main lip on the polished flange rim, dust lip in front of it", layer=5)
    S.add("garter_spring", garter(rs, zs, *SPR), "steel_spring", job="coil spring closed to a ring; keeps the lip on the rim when the rubber ages", cut="whole", layer=5)
    S.add("seal_grease", wavy([(rf + .03, z0 + .78), (rf + .16, z0 + .82), (rf + .28, zt - .14), (rf + .17, zt + .02), (rf + .03, zt + .16)], .3, 8), "grease", job="grease between main lip and dust lip, so the lip never runs dry", layer=5)


def keeper(S, L):
    z0, z1 = L.z_ob1, L.z_ob1 + L.c["keeper_t"]; ro = L.r_front; rk = R_KEEPER; sp = .06; ap = rad(-90)
    b = rev([(R_CASE + .16, z0), (L.obD + .4, z0), (L.obD + .4, z0 + .02), (ro - .15, z0 + .02), (ro, z0 + .17), (ro, z1 - .4), (ro - .4, z1), (R_CASE - .30, z1), (R_CASE - .40, z1 - .1), (R_CASE - .40, z1 - .2), (R_CASE + .01, z1 - .2), (R_CASE + .01, z0 + .15)], N)
    sz = L.me["keeper_screws"]["size"]; q = SCREW[sz]; holes = [move(csk(sz, 3) + cyl(q["cd"] / 2 + .28, 0, 1, n=48), polar(rk, a, z1 - sp)) for a in A["keeper"]]; jack = [polar(rk, a, z0) for a in (A_MID[0], A_MID[NK // 2])]
    num = arc_text("DWG 22", rk, A_MID[NK // 6], 1.1, inward=True).translate([0, 0, z1 - MARK])
    k = less(b, holes, [move(bore(1.0, 0, z1 - z0, .15), M) for M in jack], num); S.add("bearing_keeper", k, "alu_machined", job="ring that clamps the bearing's outer ring and holds the lip seal, 7075, turned and drilled", layer=6)
    M = [polar(rk, a, z1 - sp - .01, hand(i, 21)) for i, a in enumerate(A["keeper"])]; scr = csk_screw(sz, 6); d = q["d"] / 2
    S.add("keeper_screw", scr, "steel_black_oxide", M, job=f"{sz} x 6 flat head, six-lobe T6: {WORD.get(NK, NK)} of them clamp the outer ring", cut="whole", layer=8)
    S.add("keeper_thread_locker", wavy([(d, -1.72), (d + .09, -1.72), (d + .09, -1.3), (d, -1.25)], .3, 6, 24, 4), "threadlock_blue", M, job="medium thread locker under the head, 243 or alike", cut="whole", layer=7)
    S.add("jack_hole_cap", rev([(0, .25), (.7, .25), (.98, .45), (.98, 1.58), (1.45, 1.62), (1.4, 1.8), (1.1, 1.93), (0, 1.97)], 32), "rubber_grey", jack, job="soft cap that keeps dirt out of the M2 thread used to lift the keeper off", cut="whole", layer=8)
    S.add("keeper_sealant", wavy([(ro - .80, z0 - .14), (ro - .46, z0 - .14), (ro - .42, z0 + .012), (ro - .84, z0 + .012)], .35, 7), "glue", job="bead of flange sealant in the 0.17 mm slot between keeper and housing, outside the screws", layer=5)


def flange(S, L):
    z0, z1 = L.z_ob1, L.z_front; ro = L.r_flange; rs = R_SHANK; rh = L.r_hub3; ti = L.tube_ro; web = z1 - 1.1; zr = z1 - RELIEF; zo = z0 - 2.0; bi = R_BORE_BOSS; zb = z1 - 2.94; ge = z1 - 2.04; rr = ti + 4.6
    sk, dw, fs = A["shank_screws"], A["shank_dowels"], A["flange_screws"]; sz = L.me["shank_screws"]["size"]; m4 = SCREW[sz]; dd = L.me["shank_dowels"]["d_mm"] / 2; ff = SCREW["M2.5"]; sf = .12
    # two threads that press the flange off, in the middle between two holes, where the metal allows it
    hole = sorted([(a % (2 * pi), m4["clear"] / 2) for a in sk] + [(a % (2 * pi), dd) for a in dw] + [(a % (2 * pi), ff["cd"] / 2) for a in fs]); mid = [((a + b) / 2, 2 * rs * sin((b - a) / 4) - 1.25 - max(p, q)) for (a, p), (b, q) in zip(hole, hole[1:])]
    jk = [mid[0][0], mid[0][0] + pi] if mid[0][1] > ROOM else []
    if not jk: print(f"output: left out the two M2.5 threads that press the flange off, no room ({mid[0][1]:.2f} mm of metal beside them)")
    ws = min(3.1, 2 * rs * sin((hole[1][0] - hole[0][0]) / 2) - m4["clear"] / 2 - .5)                        # spot face of a flange screw: as wide as its neighbours allow, so the paint has a place to cross to
    b = rev([(ti + .02, zb), (bi - .2, zb), (bi, zb + .2), (bi, web - .4), (bi + .4, web), (R_WEB_IN - .5, web), (R_WEB_IN, web - .5), (R_WEB_IN, z0 - 2.45), (rh - .4, z0 - 2.45), (rh - .1, z0 - 2.2), (rh - .1, zo), (rh - .78, zo), (rh - .78, zo + 1.2), (rh - .02, zo + 1.2), (rh - .02, z0 - .2), (rh - .2, z0 - .2), (rh - .2, z0),
             (L.ob_in + .3, z0), (L.ob_in + .4, z0 + .1), (L.ob_in + .4, z0 + .3), (ro - .1, z0 + .3), (ro, z0 + .4), (ro, z1 - .35), (ro - .2, z1), (R_WEB_IN + 1.0, z1), (R_WEB_IN + .85, zr), (rr, zr), (rr - .15, z1), (ti + .02, z1)], N)
    b = b + union([move(box(bi - .2, R_WEB_IN + .1, -.4, .4, web - .55, web + .2), T(a=a)) for a in list(L.ph2) + A["posts"]])
    t = [move(bore(m4["clear"] / 2, z0, z1, .3, 48), polar(rs, a)) for a in sk] + [move(bore(dd, z0, z1, .2, 48), polar(rs, a)) for a in dw] + [move(csk("M2.5", 4) + cyl(ws, 0, 1, n=48), polar(rs, a, z1 - sf)) for a in fs] + [move(bore(1.25, z0, z1, .2), polar(rs, a)) for a in jk]
    t += [cyl(ti + 1.02, z1 - .8, z1 + 1) - box(ti + .68, ti + 1.36, -4.5, 4.5, z1 - 2, z1 + 2), rev([(ti - .5, ge - .45), (ti + .67, ge - .45), (ti + .67, ge + .45), (ti - .5, ge + .45)], 64)]
    rt = (rr + R_WEB_IN + .85) / 2; tl = union([arc_text(f"{len(sk)} x {sz}", rt, -pi / 2, 1.3), arc_text("DWG 21  SN 0007", rt, pi / 2, 1.0, inward=True)]).translate([0, 0, zr - MARK])
    f = less(b, t, tl); S.add("output_flange", f, "alu_anodised_black", job="clamps the bearing's inner ring and gives the shin its face, 7075, hard anodised, rim polished for the lip", turns="knee", layer=9)
    S.add("flange_lettering", tl ^ ring(rr, R_WEB_IN + .85, zr - 1, zr - .01, N), "engraving", job="laser marked: screws of the shin, drawing number and serial", turns="knee", layer=9)
    # screws, dowels, inserts, rings
    M = [polar(rs, a, z1 - sf - .01, hand(i, 22)) for i, a in enumerate(fs)]; scr = csk_screw("M2.5", 6); d = ff["d"] / 2; S.add("flange_screw", scr, "steel_black_oxide", M, job="M2.5 x 6 flat head, T8: holds the flange on carrier 2 until the shin's screws go in", turns="knee", cut="whole", layer=11)
    S.add("flange_thread_locker", wavy([(d, -2.4), (d + .09, -2.4), (d + .09, -1.6), (d, -1.55)], .3, 11, 24, 4), "threadlock_blue", M, job="medium thread locker round the shank", turns="knee", cut="whole", layer=10); dabs = []
    for i, (a, m) in enumerate(zip(fs, M)): x = 1.28; q = move(stroke(ws - x - .1, .85, .10, 70 + i), polar(rs, a, z1 - sf + .004, a + hand(i, 23)) @ T(x=x)) - f - move(scr, m); dabs.append(max(q.decompose(), key=lambda v: v.volume()))
    S.add("flange_witness_paint", dabs, "torque_stripe", job="paint across head and flange, below the face so the shin's hub never touches it", turns="knee", cut="whole", layer=11)
    dl = L.dowel_in + L.c["flange_t"] + 3.0; e = dd - .005; S.add("shank_dowel", rev([(0, 0), (e - .45, 0), (e, .55), (e, dl - .35), (e - .1, dl - .12), (e - .3, dl), (0, dl)], 48), "steel_ground", [polar(rs, a, z0 - L.dowel_in) for a in dw], job=f"{2 * dd:g} mm dowel, ISO 8734: {WORD.get(len(dw), len(dw))} of them carry the whole knee torque into the shin", turns="knee", cut="whole", layer=11)
    # stock lengths are 1.5 and 1 times the diameter; where a planet pin stands beside the hole, the insert must end in front of it
    p = m4["p"]; w = .386 * p; near = min(sqrt(rs ** 2 + L.g2["centre_mm"] ** 2 - 2 * rs * L.g2["centre_mm"] * cos(a - b)) for a in sk for b in L.ph2) < L.pin2 + m4["d"] / 2 + 2 * w + .3; deep = L.z_hubf - .35 - (L.z_c2f0 + L.pin2_in) - .4 if near else L.shank_depth - .35
    f_ = next((q for q in (1.5, 1.0) if q * m4["d"] <= deep), 0); l = f_ * m4["d"]
    if f_ < 1.5: print(f"output: wire inserts {sz} " + (f"{f_:g} times the diameter long instead of 1.5" if f_ else "left out") + f", the planet pins leave {deep:.1f} mm")
    if f_: S.add("thread_insert_" + sz.lower(), sweep(helix(m4["d"] / 2 + w, p, l / p - 1, -l + p / 2, per=30), [(w, 0), (0, w), (-w, 0), (0, -w)]), "steel_stainless", [polar(rs, a, L.z_hubf - .35) for a in sk], job=f"wire thread insert {sz}, {f_:g} times its diameter long: the shin's screws may go in and out of the 7075 hub often", turns="knee", layer=4)
    if jk: S.add("jack_plug_screw", set_screw(2.5, .45, 2.0, 1.3), "steel_black_oxide", [polar(rs, a, z1 - .25, hand(i, 24)) for i, a in enumerate(jk)], job="M2.5 x 2 set screw: closes the thread that presses the flange off", turns="knee", cut="whole", layer=11)
    oval = lambda r, z, a, c, n=20: CrossSection([[(r + a * np.sign(cos(q)) * abs(cos(q)) ** .8, z + c * np.sign(sin(q)) * abs(sin(q)) ** .8) for q in around(n)]])
    S.add("spigot_oring", oval(rh - .395, zo + .6, .37, .52).revolve(N), "viton_brown", job=f"O-ring {2 * (rh - 1.3):.0f} x 1 on the flange spigot: keeps the gear grease in the hub", turns="knee", layer=8, note="assumed"); S.add("tube_oring", oval(ti + .34, ge, .325, .40).revolve(64), "viton_brown", job="O-ring 5.5 x 0.8 between flange and wire tube: no grease along the wires", turns="knee", layer=8, note="assumed")
    sh = ring(rh + .1, L.obd - .5, z0 - L.c["proud"], z0, N); sh = less(sh, [cyl(r, z0 - 2, z0 + 2, rs * cos(a), rs * sin(a), 40) for r, q in ((m4["clear"] / 2 + .3, sk), (dd + .1, dw), (1.4, fs), (1.4, jk)) for a in q], arc_text(f"{L.c['proud']:.2f}", L.obd - 1.6, mid[2][0], 1.1).translate([0, 0, z0 - .04]))
    S.add("flange_shim", sh, "steel_spring", job="spring steel shim, thickness etched on it, picked after measuring: lets the flange clamp the inner ring and the hub at once", turns="knee", layer=7)

def build(S, L): bearing(S, L); lip_seal(S, L); keeper(S, L); flange(S, L)
