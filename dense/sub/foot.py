"""The ankle joint and the foot: universal cross, two yokes, two horns for the push rods, milled frame, four force cells, carbon leaf with a rubber sole.
Drawn in the foot's own frame: u = x (front), v = z - 30 (across), w = 420 - y (height above the ground). FT turns that into the shared frame.
Load path: ground, rubber, carbon leaf, four M4 screws into the hubs of the force cells, cells, frame, yokes, roll bearings, cross, pitch bearings, shin plates."""
from kit import *

K = LEG["ankle"]; SO = LEG["sole"]; PL = LEG["shin_plates"]; RD = LEG["rods"]
G, ZC = SO["y"], K["z"]
FT = np.array([[1, 0, 0, 0], [0, 0, -1, G], [0, 1, 0, ZC], [0, 0, 0, 1.]])
WA = G - K["y"]                                                      # 48: ankle axis above the ground
VP0, VP1 = PL[1][0] - ZC, PL[1][1] - ZC                              # 18, 22: inside and outside of a shin plate
HU, HV, HW = RD["x"], RD["z"][0] - ZC, G - RD["y1"]                  # -26, 32, 44: ball of a push rod
RP = K["pin_d"] / 2                                                  # 4: both pins

# heights above the ground, chosen here (assumed): tread 3, rubber 3, glue 0.4, carbon 2.6, gap 1.5 so that only the cells carry
W_TR, W_RB, W_GL, W_CF, W_F0 = 3.0, 6.0, 6.4, 9.0, 10.5
W_TOP, W_HEEL, W_TOE = 28.0, 22.0, 22.0                              # top of the frame under the ankle (the plates' ends dip to 30 at 12 degrees of roll), at the heel, at the toe
W_FL = 13.0                                                          # floor of the top pockets
B688 = dict(d=8.0, D=16.0, B=5.0, fl=9.0, ft=1.1, n=11, rb=1.0, pr=6.0)   # F688ZZ: flange 18 x 1.1; ball set assumed
V_BR = 15.2                                                          # inner end of the pitch bearings: plain 688 at z 45.2..50.2 and 9.8..14.8, pushed in from outside against the shin's inner lip (the shin builder's sizes)
LIP_R = 6.8                                                          # bore of that lip in the shin plates: what of the cross passes it stays inside this
CLIP = dict(t=1.0, ro=8.4, w=2.0, lug=5.7)                           # circlip DIN 472 for a 16 mm bore, in the shin's groove of 1.1; lugs cut short to clear the sleeve
V_SL = 1.4                                                           # sleeves on the inner rings reach out past the circlips
U_BR = 9.2                                                           # inner end of the roll bearings
U_YI, U_YO = U_BR + B688["ft"], 16.5                                 # the yokes' faces
VF = 14.0                                                            # half width of a yoke's foot
ROLL, PITCH = 15.0, (-50.0, 30.0)                                    # degrees free, both at once, checked with the solids of the shin turned about both pins; at 35 toe down with full roll a horn touches the plate
BOSS = (12.6, 14.2); SAFE = 0.6                                      # the shin's bearing bosses: radius, and distance of their inner faces from the middle (measured on the saved shin)
SK = 0.03                                                            # thickness of a machined face drawn on a blasted part, and of a laser mark
YH = 11.5                                                            # half side of a yoke head, square, so that four screws hold the cap
CELLS = [(-57.3, -17.0), (-57.3, 17.0), (78.0, -21.0), (78.0, 21.0)]; RC = 11.0
YS = [(33.0, 10.0), (33.0, -10.0), (23.2, 4.4), (23.2, -4.4)]; YD = [(28.0, 0.0), (35.0, 0.0)]          # yoke screws and dowels, front yoke
HS = [(-42.5, 31.0), (-9.5, 31.0)]; HSS = [(u, v, s) for u, v in HS for s in (1, -1)]; HD = [(-42.5, 25.2), (-9.5, 25.2)]                                    # horn screws and dowels, horn on the +v side
TOE_S = [(116.0, 18.0), (116.0, -18.0), (131.0, 11.0), (131.0, -11.0)]
U_REAR = -70.0                                                       # flat back of the frame, 4 mm of rubber behind it
W_CH = 25.0                                                          # floor of the cable channels in the pad under the ankle
BOX = (43.0, 64.0, 12.0, 15.0, 9.5)                                  # amplifier: u0, u1, half width, floor, height
OUTL = [(-75, 0), (-73.6, 14), (-68, 27), (-54, 36.5), (-26, 39.4), (12, 38.2), (50, 39.2), (86, 39.8), (112, 36), (132, 25), (142, 12), (145, 0)]


def outline():
    p = spline(OUTL, 2.0); q = np.vstack([p, (p * [1, -1])[::-1][1:-1]])
    return poly(q[:, :2]) ^ poly([(SO["x"][0], -40), (SO["x"][1], -40), (SO["x"][1], 40), (SO["x"][0], 40)])
def circ(r, u=0., v=0., n=48): return CrossSection.circle(r, n).translate([u, v])
def strip(p, q, w):
    p, q = np.array(p, float), np.array(q, float); d = (q - p) / np.linalg.norm(q - p); n = np.array([-d[1], d[0]]) * w / 2; return poly([p - n, q - n, q + n, p + n])
def rct(u0, u1, v0, v1, r=0.): return rect(u1 - u0, v1 - v0, r).translate([(u0 + u1) / 2, (v0 + v1) / 2])
def csum(L_): return CrossSection.batch_boolean(L_, m3.OpType.Add)
def soft(cs, r): return cs.offset(-r, m3.JoinType.Round, quality=24).offset(r, m3.JoinType.Round, quality=24)   # corners as a cutter of radius r leaves them
def both(pts): return [(u, s * v) for u, v in pts for s in (1, -1)]
def swept():
    """all the room the shin's bosses and plate ends pass through while the foot rolls, with SAFE round it (foot's frame, axis of roll along u)"""
    one = union(cyl(BOSS[0] + SAFE, BOSS[1] - SAFE, VP0 + 1, n=64), cyl(14 + SAFE, VP0 - SAFE, VP1 + SAFE, n=64)); q = [on((0, 0, 0), (0, s, 0)) for s in (1, -1)]
    return move(union([move(move(one, M), rx(rad(a))) for M in q for a in np.linspace(-ROLL - .5, ROLL + .5, 14)]), T(0, 0, WA))


def bearing(S, places, group, what, flange=True):
    b = B688; ri, ro, B, pr, rb = b["d"] / 2, b["D"] / 2, b["B"], b["pr"], b["rb"]; g = rb * 1.03; m = B / 2; li, lo = 5.35, 6.65; c = .2
    ai = math.asin((pr - li) / g); arc = lambda s: [(pr + s * g * cos(t), m + g * sin(t)) for t in np.linspace(-1, 1, 13) * math.acos((pr - li) / g)]
    inner = rev([(ri + c, 0), (li - .1, 0), (li, .1)] + [(r, z) for r, z in arc(-1)] + [(li, B - .1), (li - .1, B), (ri + c, B), (ri, B - c), (ri, c)])
    sh = .62; outer = rev([(lo + .25, 0), (b["fl"] - .15, 0), (b["fl"], .15), (b["fl"], b["ft"]), (ro - .08, b["ft"]), (ro - .08, b["ft"] + .15), (ro, b["ft"] + .15), (ro, B - c), (ro - c, B), (lo + .25, B), (lo + .25, B - sh), (lo, B - sh)] + arc(1)[::-1] + [(lo, sh), (lo + .25, sh)])
    if not flange: ro -= .006; outer = rev([(lo + .25, 0), (ro - c, 0), (ro, c), (ro, B - c), (ro - c, B), (lo + .25, B), (lo + .25, B - sh), (lo, B - sh)] + arc(1)[::-1] + [(lo, sh), (lo + .25, sh)])
    kind = "F688ZZ, 8 x 16 x 5, flange 18" if flange else "688ZZ, 8 x 16 x 5"
    a = [2 * pi * i / b["n"] for i in range(b["n"])]
    cage = less(ring(5.62, 6.38, m - .95, m + 1.25), [ball(rb + .05, 20).translate([pr * cos(q), pr * sin(q), m]) for q in a], [box(-.6, .6, -.72, .72, m, m + 2).transform(move_(polar(pr, q))) for q in a])
    shield = rev([(5.42, 0), (5.9, 0), (6.1, .12), (lo + .24, .12), (lo + .24, .34), (6.0, .34), (5.85, .22), (5.42, .22)])
    S.add("bearing_outer", outer, "steel_ground", places, job=f"outer ring of a {kind}: {what}", group=group, layer=3, note="ball set assumed")
    S.add("bearing_inner", inner, "steel_ground", places, job="inner ring, turns with the cross", group=group, layer=3)
    S.add("bearing_ball", ball(rb, 24), "steel_bright", [M @ polar(pr, q, m) for M in places for q in a], job="ball of 2 mm, eleven in each bearing", cut="whole", group=group, layer=3, note="assumed")
    S.add("bearing_cage", cage, "cage_polyamide", places, job="snap cage, keeps the balls apart", group=group, layer=3)
    S.add("bearing_grease", rev([(5.42, .56), (5.9, .5), (6.45, .58), (6.55, .9), (6.2, 1.3), (5.8, 1.2), (5.5, 1.35), (5.4, .9)]), "grease", places, job="grease packed behind the inner shield", group=group, layer=3)
    S.add("bearing_shield", shield, "steel_stainless", [M @ T(z=.14) for M in places] + [M @ T(z=B - .14) @ rx(pi) for M in places], job="pressed shield, keeps grit out and grease in", group=group, layer=3)
def move_(M): return np.asarray(M, float)[:3, :4]


def castle_nut(af, h, r, slots=6, depth=1.6, wid=1.4):
    b = poly([(af / 2 / cos(pi / 6) * cos(a), af / 2 / cos(pi / 6) * sin(a)) for a in around(6)]).extrude(h) ^ rev([(0, 0), (af * .47, 0), (af * .6, h * .14), (af * .6, h - depth), (af * .49, h - depth), (af * .47, h), (0, h)], 48)
    return less(b, cyl(r, -1, h + 1), [box(0, af, -wid / 2, wid / 2, h - depth + .2, h + 1).transform(move_(rz(a))) for a in around(slots, pi / 6)])
def coil(size, l, top, seat):
    """thread insert whose turns lie in the grooves of the screw: top of the coil and seat of the head on the same axis"""
    p = SCREW[size]["p"]; f = 2 * pi * (((top - l + p / 2 - seat) / p) % 1); return insert_coil(size, l).translate([0, 0, top]).transform(move_(rz(f)))


def build(S, L):
    add = lambda n, b, m, pl=None, **k: S.add(n, b, m, [FT @ M for M in (pl if pl is not None else [np.eye(4)])], **({"turns": "knee"} | k))
    class _S:                                                        # the bearing helper adds through the foot's frame too
        def add(s, n, b, m, pl, **k): add(n, b, m, pl, **k)
    out = outline(); fr = soft(out.offset(-2.6, m3.JoinType.Round, quality=48) ^ rct(U_REAR, 200, -45, 45), 3)
    C0 = T(0, 0, WA)

    # ------------------------------------------------ the cross
    V_B = V_BR - .3; U_B = U_BR - .2                                  # ends of the bosses: shims of 0.3 and 0.2 stand between them and the inner rings
    blk = box(-8, 8, -8, 8, -9.5, 9.5, r=3, c=.4).transform(move_(rx(-pi / 2)))
    tub = move(rev([(0, -V_B), (5.1, -V_B), (5.3, -V_B + .2), (5.3, -12.4), (7.2, -12.4), (7.6, -12.0), (7.6, 12.0), (7.2, 12.4), (5.3, 12.4), (5.3, V_B - .2), (5.1, V_B), (0, V_B)]), rx(-pi / 2))
    tr = move(rev([(0, -14.1), (3.7, -14.1), (RP, -13.8), (RP, -U_B - .25), (RP - .2, -U_B - .1), (RP - .2, -U_B), (5.1, -U_B), (5.3, -U_B + .2), (5.3, U_B - .2), (5.1, U_B), (RP - .2, U_B), (RP - .2, U_B + .1), (RP, U_B + .25), (RP, 13.8), (3.7, 14.1), (0, 14.1)]), ry(pi / 2))
    pock = slab(rect(9.5, 13, 2), 0, 3, 0)
    cross = less(union(blk, tub, tr), move(cyl(RP + .012, -40, 40), rx(-pi / 2)), move(cyl(2.0, 5.4, 20), ry(pi / 2)), move(cyl(2.0, 5.4, 20), ry(-pi / 2)), [move(cyl(1.5, 0, 12), T(0, v, 0)) for v in (-10.6, 10.6)], pock.translate([0, 0, 6.8]), pock.translate([0, 0, -9.8]))
    add("ankle_cross", cross, "steel_turned", [C0], job=f"heart of the universal joint: roll journals of 8 mm along the foot, a bore of 8 mm for the pitch pin across it; free of the shin through {ROLL:.0f} degrees of roll to each side with {-PITCH[0]:.0f} degrees toe up and {PITCH[1]:.0f} toe down", layer=1, explode=(0, -1, 0))
    add("cross_mark", union(text("F05", 2.0, .03).translate([0, .6, 0]), text("0007", 2.0, .03).translate([0, -2.8, 0])), "engraving", [C0 @ T(0, 0, 6.8, pi / 2)], job="laser mark in the pocket of the cross: drawing number and serial", layer=1, explode=(0, -1, 0))
    e1 = V_BR + B688["B"] + V_SL                                     # 21.6: outer end of the sleeves that stand on the inner rings
    pin = less(rev([(0, -e1 - 3.2), (4.9, -e1 - 3.2), (5.3, -e1 - 2.8), (5.3, -e1 - .2), (5.1, -e1), (RP, -e1), (RP, e1 + .6)] + [(RP - .46 * (i % 2), e1 + .6 + .375 * i) for i in range(1, 13)] + [(RP - .5, e1 + 5.5), (0, e1 + 5.5)]), cyl(2.1, -60, 60), slab(CrossSection.circle(2.9, 6), -e1 - 4, -e1 - 1.2))
    add("pitch_pin", pin, "steel_ground", [C0 @ rx(-pi / 2)], job="pitch pin, 8 mm, bored hollow, through the cross and both bearings of the shin plates", layer=4, explode=(0, 0, -1))
    add("pin_set_screw", set_screw(3, .5, 4.2, 1.5), "steel_black_oxide", [C0 @ T(0, v, 8.3, hand(int(v > 0), 46)) for v in (-10.6, 10.6)], job="M3 set screw, holds the pitch pin in the cross", cut="whole", layer=2)
    nutp = less(ring(RP, 7.0, 0, 3.6, c=.3), [box(5.4, 9, -1, 1, -1, 5).transform(move_(rz(a))) for a in around(4)])
    add("preload_nut", nutp, "steel_black_oxide", [C0 @ on((0, e1 + .7, 0), (0, 1, 0))], job="slotted nut M8 x 0.75, draws the pitch bearings together without play", layer=5, explode=(0, 0, 1))
    add("pitch_sleeve", ring(RP + .01, 5.2, 0, V_SL, c=.15), "steel_ground", [C0 @ on((0, s * (V_BR + B688["B"]), 0), (0, s, 0)) for s in (1, -1)], job="sleeve 8 x 10.4 x 1.4, carries the clamping force through the circlip on to the inner ring", layer=4)
    cw = CLIP; clip = less(ring(cw["ro"] - cw["w"], cw["ro"], 0, cw["t"]), sector(0, 12, -rad(19), rad(19), -1, 3)); lug = less(union(circ(1.25, 7.0, 0).extrude(cw["t"])), cyl(.6, -1, 3, 7.0, 0))
    clip = union(clip, [lug.transform(move_(rz(s * rad(26)))) for s in (1, -1)]) ^ ring(cw["lug"], cw["ro"], -1, 3)
    add("circlip_16", clip, "steel_spring", [C0 @ on((0, s * (V_BR + B688["B"]), 0), (0, s, 0), 1.1) for s in (1, -1)], job="circlip 16 x 1 in the shin plate's groove, holds a pitch bearing against its lip", layer=4, explode=(0, 0, 1))
    tab = union(ring(RP, 5.3, 0, .7), box(4.8, 7.6, -.9, .9, 0, .7), box(7.1, 7.7, -.9, .9, 0, 2.6))
    add("tab_washer", tab, "steel_spring", [C0 @ on((0, e1, 0), (0, 1, 0))], job="tab washer, its tongue is bent into a slot of the preload nut", layer=5, explode=(0, 0, 1))
    pb = [C0 @ on((0, s * V_BR, 0), (0, s, 0)) for s in (1, -1)]; rb = [C0 @ on((s * U_BR, 0, 0), (s, 0, 0)) for s in (1, -1)]
    bearing(_S(), pb, "pitch_bearings", "sits in a shin plate, lip inside, circlip outside", flange=False); bearing(_S(), rb, "roll_bearings", "sits in a yoke of the foot")
    add("shim_0_2", ring(RP + .02, 5.2, 0, .2), "steel_spring", [M @ T(z=-.2) for M in pb + rb], job="shim 8 x 10.4 x 0.2, sets the free play", layer=2)
    add("shim_0_1", ring(RP + .02, 5.2, 0, .1), "steel_spring", [M @ T(z=-.3) for M in pb], job="shim 8 x 10.4 x 0.1, the fine step", layer=2)
    vr = rev([(5.31, -2.7), (6.5, -2.7), (6.7, -2.5), (6.6, -1.5), (6.2, -1.2), (LIP_R - .08, -.02), (LIP_R - .3, -.02), (5.9, -1.0), (5.31, -1.0)])
    add("v_ring", vr, "rubber_black", pb, job="V ring, turns with the cross and wipes the face of the outer ring, inside the lip", layer=2)
    add("felt_ring", ring(5.32, 7.9, 0, 1.15, c=.15), "nomex", [M @ T(z=-1.17) for M in rb], job="felt ring, soaked in oil, keeps dust out of the roll bearing", layer=2)
    # what holds the roll bearings on the journals
    U2 = B688["B"]
    add("journal_washer", ring(2.05, 5.2, 0, .8, c=.1), "steel_stainless", [M @ T(z=U2) for M in rb], job="washer on the inner ring at the end of a roll journal", layer=4)
    add("disc_spring", rev([(2.1, .45), (2.3, .65), (4.0, .2), (4.0, 0), (3.8, 0)]), "steel_spring", [M @ T(z=U2 + .8) for M in rb], job="disc spring 8 x 4.2 x 0.4, keeps the roll bearings loaded when the joint warms", layer=4)
    add("journal_screw", button_screw("M4", 7), "steel_stainless", [M @ T(z=U2 + 1.45) @ rz(hand(i, 53)) for i, M in enumerate(rb)], job="M4 x 7, draws washer and spring on to the roll journal", cut="whole", layer=5)

    # ------------------------------------------------ yokes (front one drawn, the back one turned by half a turn)
    toX = np.array([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, WA], [0, 0, 0, 1.]])                                  # local z along u, x along v, y up
    head = move(slab(rect(2 * YH, 2 * YH, 4), U_YI, U_YO, .35), np.array([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, WA], [0, 0, 0, 1.]]))
    webp = poly([(-VF, W_TOP - WA + 1), (VF, W_TOP - WA + 1), (VF, -9), (YH, -3), (-YH, -3), (-VF, -9)]).extrude(U_YO - U_YI).translate([0, 0, U_YI])
    side = lambda cs, v0, v1: cs.extrude(v1 - v0).transform(np.array([[1., 0, 0, 0], [0, 0, 1, v0], [0, 1, 0, 0]]))
    base = box(U_YI, 38, -VF, VF, W_TOP, W_TOP + 5, r=3, c=.35)
    gus = poly([(U_YO - .5, W_TOP + 4), (29, W_TOP + 4), (29, W_TOP + 6), (U_YO + 1.5, WA - 9.5), (U_YO - .5, WA - 9)])
    cap_s = [(a, b) for a in (-8.3, 8.3) for b in (-8.3, 8.3)]
    yoke = less(union(head, move(webp, toX), base, side(gus, YH + .4, VF), side(gus, -VF, -YH - .4)), move(cyl(8.012, 0, 30), toX), move(rev([(8.0, U_YO - .3), (8.3, U_YO + .01), (8.3, 30), (0, 30), (0, U_YO - .3)]), toX),
                [cyl(2.15, 20, 40, u, v) for u, v in YS], [cyl(1.5, 20, 40, u, v) for u, v in YD], [move(cyl(1.25, U_YO - 5, 30, a, b), toX) for a, b in cap_s], slab(rect(14, 12, 3), 0, 3).transform(move_(toX @ T(0, -14.6, U_YI - 2))))
    TWO = [np.eye(4), rz(pi)]; room = swept(); yoke = yoke - room
    add("yoke", yoke, "alu_blasted", TWO, job=f"carries a roll bearing and hands the load to the frame, EN AW-7075, four M4 and two dowels; its inner corners are cut back so that the shin clears it through {ROLL:.0f} degrees of roll to each side", layer=2, explode=(0, -1, 0))
    capb = move(union(slab(rect(2 * YH, 2 * YH, 4), 0, 1.6, .25), rev([(0, 1), (7.6, 1), (7.6, 1.5), (6.4, 2.7), (0, 2.7)]), ring(6.9, 7.97, -2.2, .2)) - union(cyl(6.6, -5, 1.2), cyl(5.6, -5, 1.9), *[cyl(1.35, -5, 5, a, b) for a, b in cap_s]) - ring(8.25, 9.35, -1, .76), toX @ T(z=U_YO))
    add("end_cap", capb, "alu_anodised_black", TWO, job="closes the yoke over the end of the roll journal", layer=6, explode=(1, 0, 0))
    add("cap_o_ring", move(sweep(helix(8.8, 0, 1, per=48)[:-1], circle(.5, 10), close=True), toX @ T(z=U_YO + .22)) ^ move(cyl(20, .002, 5), toX @ T(z=U_YO)), "viton_brown", TWO, job="O ring 16.6 x 1 under the end cap", layer=5, explode=(1, 0, 0))
    add("cap_screw_m2_5", cap_screw("M2.5", 6), "steel_black_oxide", [M @ toX @ T(a, b, U_YO + 1.612, hand(i + 4 * k, 42)) for k, M in enumerate(TWO) for i, (a, b) in enumerate(cap_s)], job="M2.5 x 6, holds an end cap", cut="whole", layer=7)
    add("yoke_screw", cap_screw("M4", 12), "steel_black_oxide", [M @ T(u, v, W_TOP + 5.012 + SK, hand(i + 4 * k, 43)) for k, M in enumerate(TWO) for i, (u, v) in enumerate(YS)], job="M4 x 12, 12.9, yoke on to the frame", cut="whole", layer=3)
    add("yoke_dowel", dowel(3, 9), "steel_ground", [M @ T(u, v, W_TOP - 4.5) for M in TWO for u, v in YD], job="dowel 3 x 9, places the yoke so that both roll bearings line up", cut="whole", layer=1)
    add("insert_m4", coil("M4", 6.4, W_TOP - .4, W_TOP + 5.012 + SK), "steel_stainless", [M @ T(u, v, 0, hand(i + 4 * k, 43)) for k, M in enumerate(TWO) for i, (u, v) in enumerate(YS)] + [T(u, s * v, 0, hand(i, 44)) for i, (u, v, s) in enumerate(HSS)], job="wire thread insert M4 x 6.4 in the aluminium frame", cut="whole", layer=0)

    # ------------------------------------------------ horns
    vi0, vi1, vo0, vo1 = HV - 8.6, HV - 4.6, HV + 4.6, HV + 7.6      # ears: 4 and 3 thick, 0.6 of cone washer on each side of the ball (8 wide)
    ear = CrossSection.batch_hull([circ(7, HU, HW), rct(HU - 11, HU + 11, W_TOP + 2, W_TOP + 4.6)])
    hb = union(side(ear, vi0, vi1), side(ear, vo0, vo1), box(-47.5, -4.5, 22.0, vo1, W_TOP, W_TOP + 5, r=3, c=.35))
    hb = less(hb, move(cyl(3.5, 0, 60, HU, HW), np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1.]])), [cyl(2.15, 20, 40, u, v) for u, v in HS], [cyl(1.5, 20, 40, u, v) for u, v in HD], side(circ(9.6, HU, HW), vi1, vo0),
              cyl(2.1, 0, 60, HU, HV), rev([(0, W_TOP + 2.6), (2.06, W_TOP + 2.6), (2.06, W_TOP + 2.7), (3.8, W_TOP + 4.86), (3.8, W_TOP + 9), (0, W_TOP + 9)]).translate([HU, HV, 0]))
    hb = hb - room; horns = [hb, hb.mirror([0, 1, 0])]
    add("rod_horn", horns, "alu_blasted", job="clevis for a push rod of the ankle: both rods together pitch the foot, one against the other rolls it", layer=2, explode=(0, -1, 0))
    add("horn_screw", cap_screw("M4", 12), "steel_black_oxide", [T(u, s * v, W_TOP + 5.012 + SK, hand(i, 44)) for i, (u, v, s) in enumerate(HSS)], job="M4 x 12, horn on to the frame", cut="whole", layer=3)
    add("horn_csk_screw", csk_screw("M4", 12), "steel_black_oxide", [T(HU, s * HV, W_TOP + 5, hand(s + 1, 45)) for s in (1, -1)], job="M4 x 12 flat head, under the rod end where no other head has room", cut="whole", layer=3)
    add("horn_dowel", dowel(3, 9), "steel_ground", [T(u, s * v, W_TOP - 4.5) for u, v in HD for s in (1, -1)], job="dowel 3 x 9, takes the push of the rod in shear", cut="whole", layer=1)
    yb, hbx = rct(U_YI, 38, -VF, VF, 3), rct(-47.5, -4.5, 22.0, vo1, 3); face = lambda cs: cs.extrude(SK)
    spot = lambda pts, ri, ro, lim: face(csum([circ(ro, u, v) - circ(ri, u, v) for u, v in pts]) ^ lim)
    add("yoke_spotface", spot(YS, 2.16, 3.95, yb.offset(-.45, m3.JoinType.Round)), "alu_machined", [M @ T(0, 0, W_TOP + 5) for M in TWO], job="bright faces cut under the four screw heads of a yoke", layer=2, explode=(0, -1, 0))
    hs = spot(HS, 2.16, 3.95, hbx.offset(-.45, m3.JoinType.Round)); add("horn_spotface", [hs, hs.mirror([0, 1, 0])], "alu_machined", [T(0, 0, W_TOP + 5)], job="bright faces cut under the screw heads of a horn", layer=2, explode=(0, -1, 0))
    pad = (rct(9.0, 39.6, -15.6, 15.6, 1.5) - yb.offset(.05, m3.JoinType.Round)); add("yoke_pad_face", face(pad), "alu_machined", [M @ T(0, 0, W_TOP) for M in TWO], job="flat pad milled after blasting, a yoke lands on it; its rim shows round the yoke", layer=0)
    add("bearing_land", ring(B688["fl"] + .02, 10.2, 0, SK), "alu_machined", [M @ toX @ T(z=U_YI) @ rx(pi) for M in TWO], job="turned face round the bore of a yoke, where the bearing's flange lies on", layer=2)
    H = [on((HU, s * HV, HW), (0, s, 0)) for s in (1, -1)]             # local z outward, 0 at the ball's middle
    add("horn_bush", ring(2.508, 3.5, 0, 1, c=0).scale([1, 1, 4.0]), "steel_ground", [M @ T(z=-8.6) for M in H], job="hardened bush in the inner ear", layer=2)
    add("horn_bush_outer", ring(2.508, 3.5, 0, 3.0), "steel_ground", [M @ T(z=4.6) for M in H], job="hardened bush in the outer ear", layer=2)
    cone = rev([(2.52, 0), (3.5, 0), (5.4, .5), (5.4, .6), (2.52, .6)])
    add("cone_washer", cone, "steel_stainless", [M @ T(z=4.0) for M in H] + [M @ T(z=-4.0) @ rx(pi) for M in H], job="cone washer, stands off the ball so that the rod end can tilt", layer=3)
    bl = 8.6 + 11.9; bolt = _bolt(bl)
    add("clevis_bolt", bolt, "steel_stainless", [M @ T(z=-8.6) @ rx(pi) @ rz(-pi / 6) for M in H], job="M5 clevis bolt, ground shank in both ears, head on the inside", cut="whole", layer=4, explode=(0, 0, 1))
    add("ear_face", ring(5.45, 6.7, 0, SK), "alu_machined", [M @ T(z=4.6) @ rx(pi) for M in H] + [M @ T(z=-4.6) for M in H], job="face of an ear cut flat for the cone washer", layer=2)
    add("clevis_washer", washer(5.04, 9.4, .4), "steel_stainless", [M @ T(z=7.6) for M in H], job="washer M5 under the castle nut", layer=5)
    add("castle_nut", castle_nut(8, 4.0, 2.5), "steel_stainless", [M @ T(z=8.0) for M in H], job="castle nut M5, low, locked by a split pin", cut="whole", layer=5)
    add("split_pin", _split(), "steel_stainless", [M @ T(z=8.0 + 3.1) @ rz(pi / 6) for M in H], job="split pin 1 x 12, the nut cannot walk off", cut="whole", layer=6)

    frame(S, add, side, out, fr)
    sole(S, add, side, out, fr)
    sensors(S, add, side)


def _bolt(l):
    """shank down from z = 0, low round head up, hole for the split pin near the end"""
    s = _screw_shank(l); h = rev([(0, 0), (4.1, 0), (4.3, .2), (4.3, 1.9), (3.6, 2.6), (0, 2.6)]); return less(union(s, h), slab(CrossSection.circle(3 / 2 / cos(pi / 6), 6), .9, 5), move(cyl(.55, -5, 5), T(z=-(l - .8)) @ ry(pi / 2)))
def _screw_shank(l):
    from kit import _screw
    return _screw(5, .8, l, [(0., 2.5), (.02, 2.5), (.02, .01)], grip=l - 4.6).scale([.994, .994, 1])
def _split():
    a = sweep(spline([(5.4, .0, 0), (4.0, 0, 0), (0, .0, 0), (-3.6, 0, 0), (-4.8, .9, 0), (-4.6, 2.6, 0)], .4), [(.42 * cos(t), .42 * sin(t)) for t in around(8)]); b = sweep(spline([(-3.6, -.0, -.0), (-4.6, -.9, 0), (-4.4, -2.1, 0)], .3), circle(.36, 8))
    eye = sweep(np.array([(6.2 + 1.0 * cos(t), 1.0 * sin(t), 0) for t in around(20)]), circle(.4, 8), close=True); return union(a, b, eye)


# ---------------------------------------------------------------- the milled frame
TOPL = [(-80, W_HEEL), (-47.8, W_HEEL), (-47.6, W_TOP), (42, W_TOP), (54, W_HEEL), (91, W_TOE), (97, 16.5)]       # top line of the frame, along u
def under_top(cs, depth, c=0., lift=0.):
    """what stands on section cs from depth under the top line up to the top line (+ lift), its upper long edges broken by c"""
    q = []
    for (u0, w0), (u1, w1) in zip(TOPL, TOPL[1:]):
        k = (w1 - w0) / (u1 - u0)
        if abs(k) > 5: continue
        sh = np.array([[1., 0, 0, 0], [0, 1, 0, 0], [k, 0, 1, w0 - k * u0]]); q.append((slab(cs, -depth, lift, c).transform(sh)) ^ box(u0 - .01, u1 + .01, -60, 60, 0, 60))
    return union(q)
HOLE = [(CELLS[i][0] + a, CELLS[i][1] + b) for i, (a, b) in enumerate([(5.4, 0), (5.4, 0), (-5.4, 0), (-5.4, 0)])]                                             # where a cell's lead comes up through the frame
LEADS = [[(HOLE[0][0], HOLE[0][1]), (-49.5, -18.4), (42, -18.4), (50, -BOX[2])], [(HOLE[1][0], HOLE[1][1]), (-49.5, 18.4), (42, 18.4), (50, BOX[2])], [HOLE[2], (66.5, -20.2), (61.0, -17.0), (58.5, -BOX[2])], [HOLE[3], (66.5, 20.2), (61.0, 17.0), (58.5, BOX[2])]]
def frame(S, add, side, out, fr):
    U1 = 97.0; ft = fr ^ rct(-80, U1, -45, 45)
    env = under_top(ft, 30, .4) ^ box(-90, 120, -60, 60, W_F0, 60)
    inn = fr.offset(-2.3, m3.JoinType.Round, quality=32) ^ rct(-80, U1 - 2.6, -45, 45)
    yp = csum([rct(8.5, 40, -16.5, 16.5, 2), rct(-40, -8.5, -16.5, 16.5, 2)]); hp = csum([rct(-49.5, -2.8, 20.2, 45, 2), rct(-49.5, -2.8, -45, -20.2, 2)]); chan = csum([rct(-49.5, 41, 16, 21), rct(-49.5, 41, -21, -16)])
    cells = csum([circ(RC + 2.2, u, v) for u, v in CELLS]); bx = rct(BOX[0] - 2.0, BOX[1] + 2.0, -BOX[2] - 2.0, BOX[2] + 2.0, 2)
    ribs = csum([strip((-75, 0), (100, 0), 2.0), strip((5, 19), (62, 38), 2.0), strip((5, -19), (62, -38), 2.0), strip((40, 19), (22, 40), 2.0), strip((40, -19), (22, -40), 2.0), strip((63, 13), (52, 40), 2.0), strip((63, -13), (52, -40), 2.0), strip((86, 14), (96, 0), 2.0), strip((86, -14), (96, 0), 2.0)])
    solid_ = csum([yp, hp, chan, cells, bx, ribs]); top = soft(inn - solid_, 1.6)
    f = env - top.extrude(40).translate([0, 0, W_FL + .5]) - top.offset(-.5, m3.JoinType.Round).extrude(40).translate([0, 0, W_FL])
    f -= union([under_top(top.offset(d, m3.JoinType.Round), h, 0, 1) for d, h in ((.3, .1), (.2, .2), (.1, .3))])                    # broken edge round every pocket
    f -= soft(top.offset(-2.2, m3.JoinType.Round), 1.2).extrude(40)
    screws = [(s * u, s * v) for u, v in YS + YD for s in (1, -1)] + both(HS + HD) + both([(HU, HV)])
    und = csum([yp, hp, chan]) ^ inn; und -= csum([circ(3.9, u, v) for u, v in screws] + [strip((-60, 0), (60, 0), 2.0), strip((24, -40), (24, 40), 1.8), strip((-24, -40), (-24, 40), 1.8)]); und -= cells; und -= bx; und = soft(und.offset(-.6, m3.JoinType.Round), 1.5)
    f -= und.extrude(W_TOP - 4.2 - W_F0 + 1).translate([0, 0, W_F0 - 1])
    f -= soft((und - csum([circ(6.2, u, v) for u, v in screws] + [strip((-60, s * 18.4), (60, s * 18.4), 5.6) for s in (1, -1)])).offset(-1.2, m3.JoinType.Round), 1.5).extrude(W_TOP - 2.6 - W_F0).translate([0, 0, W_F0])
    f -= union([cyl(2.48, W_TOP - 8.2, 40, u, v) for u, v in [(s * u, s * v) for u, v in YS for s in (1, -1)] + both(HS)] + [cyl(2.0, W_TOP - 8, 40, u, v) for u, v in both([(HU, HV)])] + [cyl(1.5, W_TOP - 4.6, 40, u, v) for u, v in [(s * u, s * v) for u, v in YD for s in (1, -1)] + both(HD)])
    f -= union([cyl(RC, 0, 18.5, u, v) for u, v in CELLS] + [cyl(1.35, 0, 40, u + 9 * cos(a), v + 9 * sin(a)) for u, v in CELLS for a in around(4, pi / 4)])
    f -= box(BOX[0], BOX[1], -BOX[2], BOX[2], BOX[3], 60, r=2.5)
    # channels for the leads of the cells: open grooves, 2.4 wide
    f -= union([side(poly([(-54, 19.3), (-48.5, 19.3), (-43, W_CH), (38, W_CH), (45, 19.3), (45, 60), (-54, 60)]), s * 18.4 - 1.2, s * 18.4 + 1.2) for s in (1, -1)])
    f -= union([strip(a, b, 2.6).extrude(40).translate([0, 0, 19.3]) for a, b in [(LEADS[0][0], (-49, -18.4)), (LEADS[1][0], (-49, 18.4)), *[((a, s * b), (c, s * d)) for s in (1, -1) for a, b, c, d in ((42, 18.4), (48, 16.2), (50, 13.4), (50, 11)) and [(42, 18.4, 48, 16.2), (48, 16.2, 50, 13.6), (50, 13.6, 50, 11)]], *[(L_[i], L_[i + 1]) for L_ in LEADS[2:] for i in range(3)]]] + [cyl(1.7, 15, 40, u, v) for u, v in HOLE] + [cyl(1.3, 19.3, 60, u, s * v) for u, v in ((43.4, 18.2), (48, 16.2), (50, 13.6), (66.5, 20.2), (62.6, 18.4), (61, 17), (59.6, 15.4), (58.5, 13.2)) for s in (1, -1)])
    f -= union([cyl(1.0, BOX[3] - 3.6, 40, u, 0) for u in (BOX[0] + 4, BOX[1] - 4)])
    # windows in the side walls, heel screws
    f -= union([side(rct(a, b, 13.6, 18.8, 2.2), -60, -30) + side(rct(a, b, 13.6, 18.8, 2.2), 30, 60) for a, b in ((8, 21), (26, 41), (56, 64))])
    f -= union([move(cyl(1.5, 0, 5.0), on((U_REAR - .01, v, HB_W), (1, 0, 0))) for v in HB_V])
    add("foot_frame", f, "alu_blasted", job="milled from one plate of EN AW-7075: ribs, pockets, seats for the yokes, the horns and four force cells", layer=0)
    add("lead_clip", less(rbox(3.4, 5.4, 1.5, .3).translate([0, 0, -.35]), box(-3, 3, -2.8, 2.8, -1, 0), move(cyl(.8, -5, 5), T(0, 0, -.45) @ ry(pi / 2))) + union([box(-1.5, 1.5, s * .98 - .16, s * .98 + .16, -1.6, .2) for s in (1, -1)]), "plastic_black", [T(u, s * 18.4, W_TOP) for u in (-37.5, -17.5, 17.5, 36.5) for s in (1, -1)], job="snap clip over a channel, keeps the lead of a heel cell down", cut="whole", layer=3)
    shell = (fr.offset(.03, m3.JoinType.Round) - fr).extrude(40)
    tx = lambda t, h, u, w, s: text(t, h, 40).transform(np.array([[-s, 0, 0, u], [0, 0, s, 0], [0, 1., 0, w - h / 2]]))              # letters on a side wall, read from outside
    add("side_mark", tx("F01  0007", 2.6, -26, 19.2, 1) ^ shell, "engraving", job="laser mark on the wall of the frame: drawing number and serial", layer=0)
    add("cell_mark", [text(f"{i + 1}", 3.0, .03).transform(np.array([[0, -1., 0, u + du], [1, 0, 0, v], [0, 0, 1, W_HEEL]])) for i, ((u, v), du) in enumerate(zip(CELLS, (1.2, 1.2, 1.2, 1.2)))], "engraving", job="laser mark over a force cell: its number", layer=0)
HB_V, HB_W = (-9.0, 9.0), 14.4                                       # screws of the heel bumper


# ---------------------------------------------------------------- carbon leaf, rubber, toe, heel
def sole(S, add, side, out, fr):
    hol = [(u, v, 4) for u, v in CELLS] + [(u, v, 3) for u, v in TOE_S]
    csk = lambda u, v, d: (lambda R, C: rev([(0, W_GL - .1), (R + .03, W_GL - .1), (R + .03, W_GL + .15), (d / 2 + .06, W_GL + C + .03), (d / 2 + .06, 20), (0, 20)]).translate([u, v, 0]))(SCREW[f"M{d}"]["cd"] / 2, SCREW[f"M{d}"]["ch"])
    leaf = slab(out.offset(-1.2, m3.JoinType.Round), W_GL, W_CF, .2) - union([csk(*h) for h in hol]) - box(99, 108, -50, 50, W_CF - .8, 20) - box(98.6, 108.4, -50, 50, W_CF - .4, 20)
    add("carbon_leaf", leaf, "carbon", job="carbon plate of 2.6 mm: carries the rubber, hangs on the four force cells, and bends in front of the frame as the toe's spring", layer=-2, explode=(0, 1, 0))
    add("sole_glue", out.offset(-.5, m3.JoinType.Round).extrude(W_GL - W_RB).translate([0, 0, W_RB]) - union([cyl(5.0, 0, 20, u, v) for u, v, _ in hol]), "rubber_grey", job="bond layer between rubber and carbon, 0.4 mm, seen as a pale line round the edge", layer=-3, explode=(0, 1, 0))
    chev = [(u0, s) for u0 in np.arange(-84, 140, 11.5) for s in (1, -1)]
    g = [strip((u0 + 13, 0), (u0 - 5, s * 45), 2.2) for u0, s in chev] + [strip((-80, 0), (150, 0), 2.6), rct(99.5, 103, -45, 45)] + [circ(6.4, u, v) for u, v, _ in hol] + [rct(3, 41, -12, 12, 3)]
    rim = out.offset(-8, m3.JoinType.Round) - out.offset(-9.8, m3.JoinType.Round); tr = soft(out.offset(-.8, m3.JoinType.Round) - csum(g + [rim]), .5)
    tr = csum([poly(q) for q in tr.to_polygons() if len(q) > 2 and poly(q).area() > 14]) if all(len(c.to_polygons()) == 1 for c in tr.decompose()) else csum([c for c in tr.decompose() if c.area() > 14])
    tread = slab(tr, 0, W_TR + .1, .3)
    # sipes: thin slits, 1.7 deep, across the middle of each block; wear bars: low bridges in the grooves
    sip = csum([strip((u0 + 13 - 5.75 - 2.0, s * 4.5), (u0 - 5 - 5.75 + 5.4, s * 27.5), .55) for u0, s in chev]) - csum([circ(8.5, u, v) for u, v, _ in hol] + [rct(1, 43, -14, 14)])
    tread -= sip.extrude(2.7).translate([0, 0, -1])
    bars = csum([strip((u, -2), (u, 2), 3) for u in (-46, -20, 58, 84, 124)]); pan = rct(6, 38, -10, 10, 2)
    rubber = union(out.extrude(W_RB - W_TR).translate([0, 0, W_TR]), tread, pan.extrude(1.3).translate([0, 0, W_TR - 1.2]), bars.extrude(1.4).translate([0, 0, W_TR - 1.3])) - union([cyl(5.0, -1, 20, u, v) for u, v, _ in hol]) - box(100, 102.5, -50, 50, 0, W_TR + 1.2)
    low = lambda t, h, u, v, d: text(t, h, d + .1).transform(np.array([[0, 1., 0, u - h / 2 * 0], [1, 0, 0, v], [0, 0, -1, W_TR - 1.2 + .1]]))       # raised letters read from below, their foot in the panel
    rubber = union(rubber, low("F20  0007", 2.3, 26.5, 0, .5), low("70 SH A", 2.3, 17.5, 0, .5), (rct(8.6, 9.2, -8, 8)).extrude(.6).translate([0, 0, W_TR - 1.7]))
    rubber -= side(poly([(-76, -1), (-54, -1), (-54, 0), (-76, 1.3)]), -50, 50); rubber -= side(poly([(118, -1), (146, -1), (146, 1.1), (118, 0)]), -50, 50)
    rubber -= union([(out - out.offset(-.45, m3.JoinType.Round)).extrude(.5).translate([0, 0, w]) for w in (3.7, 4.8)])                # two lines of the mould round the edge
    add("rubber_sole", rubber, "rubber_black", job="vulcanised sole with chevron tread, worn at heel and toe, a deep groove where the toe bends", layer=-4, explode=(0, 1, 0))
    add("sole_screw", csk_screw("M4", 11), "steel_stainless", [T(u, v, W_GL) @ rx(pi) @ rz(hand(i, 47)) for i, (u, v) in enumerate(CELLS)], job="M4 x 11 flat head from below, leaf on to the hub of a force cell", cut="whole", layer=-5, explode=(0, 1, 0))
    add("toe_screw", csk_screw("M3", 6), "steel_stainless", [T(u, v, W_GL) @ rx(pi) @ rz(hand(i, 48)) for i, (u, v) in enumerate(TOE_S)], job="M3 x 6 flat head from below into the toe plate", cut="whole", layer=-5, explode=(0, 1, 0))
    plug = less(rev([(0, 2.2), (4.6, 2.2), (4.95, 2.5), (4.95, 5.0), (4.7, 5.6), (0, 5.6)]), box(-2.4, 2.4, -.5, .5, 1, 3.2))
    add("sole_plug", plug, "rubber_grey", [T(u, v, 0, hand(i, 49)) for i, (u, v, _) in enumerate(hol)], job="rubber plug, keeps dirt out of a screw's socket", layer=-6, explode=(0, 1, 0))
    toe = out.offset(-3.6, m3.JoinType.Round) ^ rct(108.5, 150, -50, 50); tp = slab(toe, W_CF, W_CF + 5, .4); tk = soft(toe.offset(-2.2, m3.JoinType.Round) - csum([circ(4.2, u, v) for u, v in TOE_S] + [strip((100, 0), (150, 0), 2), strip(TOE_S[0], TOE_S[2], 2), strip(TOE_S[1], TOE_S[3], 2), strip(TOE_S[2], TOE_S[3], 2)]), 1.2)
    add("toe_plate", less(tp, tk.extrude(9).translate([0, 0, W_CF + 1.6]), [cyl(1.5, 0, 30, u, v) for u, v in TOE_S]), "alu_blasted", job="stiffens the toe in front of the bending line, clamps the leaf", layer=1, explode=(0, -1, 0))
    seal = fr.offset(-.6, m3.JoinType.Round) - fr.offset(-2.1, m3.JoinType.Round); add("gap_seal", (seal ^ rct(-80, 96.4, -50, 50)).extrude(W_F0 - W_CF).translate([0, 0, W_CF]), "foam_grey", job="soft foam strip in the 1.5 mm gap round the frame: keeps grit from the cells and carries next to nothing", layer=-1, explode=(0, 1, 0))
    hb = (out.offset(-.4, m3.JoinType.Round) - fr.offset(.02, m3.JoinType.Round)) ^ rct(-80, -56, -50, 50); b = slab(hb, W_CF + .3, 19.6, .3)
    b -= union([(out - out.offset(-1.0, m3.JoinType.Round)).extrude(1.0).translate([0, 0, w]) for w in (11.4, 16.6)])                 # two grooves let it give
    sx = lambda u, v: on((u, v, HB_W), (-1, 0, 0)); u_s = -73.0
    b = less(b, [move(cyl(1.7, -10, 10), sx(-74, v)) for v in HB_V], [move(cyl(3.75, 0, 10), sx(u_s + 1.0, v)) for v in HB_V])
    add("heel_bumper", b, "rubber_black", job="rubber bumper round the heel, takes the first knock of a step", layer=2, explode=(-1, 0, 0))
    add("bumper_cup", rev([(1.62, 0), (3.6, 0), (3.6, 1.5), (3.35, 1.5), (3.35, .48), (1.62, .48)]), "steel_stainless", [sx(u_s + 1.0, v) for v in HB_V], job="cup washer, spreads the screw's force on the rubber", layer=3, explode=(-1, 0, 0))
    add("bumper_screw", button_screw("M3", 6.5), "steel_stainless", [sx(u_s + .5, v) @ rz(hand(int(v > 0), 50)) for v in HB_V], job="M3 x 6 button head, bumper on to the back of the frame", cut="whole", layer=4, explode=(-1, 0, 0))


# ---------------------------------------------------------------- force cells, amplifier, cables
def sensors(S, add, side):
    c = union(ring(7.2, RC - .03, W_F0 + .4, 18.5, c=.2), cyl(3.6, W_CF, 18.35, c=.2), [box(3, 7.6, -1.1, 1.1, 12.6, 16.2).transform(move_(rz(a))) for a in around(4, pi / 4)]); c = less(c, cyl(2.0, 0, 30), [cyl(1.25, 12.5, 30, 9 * cos(a), 9 * sin(a)) for a in around(4, pi / 4)], ring(5, 7.9, 17.6, 30))
    CP = [T(u, v) for u, v in CELLS]
    add("force_cell", c, "alu_machined", CP, job="force cell: hub on the sole, ring on the frame, four spokes between them bend by hundredths under a step; the hub stops on the frame after 0.15 mm", layer=-1, explode=(0, 1, 0), note="sized by eye, assumed")
    q = around(4, pi / 4)
    add("strain_gauge", union(box(4.1, 6.9, -.85, .85, 0, .06), box(4.5, 5.9, -.55, .55, .05, .09), box(6.2, 6.7, -.6, -.1, .05, .16), box(6.2, 6.7, .1, .6, .05, .16)), "foil_gauge", [M @ rz(a) @ T(z=16.2) for M in CP for a in q] + [M @ rz(a) @ T(z=12.6) @ rx(pi) for M in CP for a in q], job="foil strain gauge on a spoke, one above and one below, eight to a cell in a full bridge", cut="whole", layer=-1, explode=(0, 1, 0))
    add("gauge_flex", less(ring(5.6, 7.85, 17.62, 17.8), []), "flex_kapton", CP, job="flex ring, joins the eight gauges of a cell to its lead", layer=-1, explode=(0, 1, 0))
    jw = tube([(6.45, .35, 16.36), (6.6, .35, 16.7), (6.75, .4, 17.2), (6.7, .5, 17.62)], .09, 6, step=.25); add("gauge_jumper", [jw, jw.mirror([0, 1, 0])], "copper_enamel", [M @ rz(a) for M in CP for a in q], job="jumper of enamelled wire from a gauge to the flex", cut="whole", layer=-1, explode=(0, 1, 0))
    add("cell_membrane", rev([(3.62, 10.0), (5.0, 10.0), (5.6, 10.35), (6.4, 10.35), (7.0, 10.0), (7.0, 10.58), (10.9, 10.58), (10.9, 10.88), (6.7, 10.88), (6.4, 10.65), (5.6, 10.65), (4.8, 10.3), (3.62, 10.3)]), "rubber_grey", CP, job="silicone membrane under a force cell, lets the hub move and keeps dust out", layer=-1, explode=(0, 1, 0))
    cs_ = [(u + 9 * cos(a), v + 9 * sin(a)) for u, v in CELLS for a in around(4, pi / 4)]
    add("cell_spotface", ring(1.37, 2.9, 0, SK), "alu_machined", [T(u, v, W_HEEL) for u, v in cs_], job="bright face cut under the head of a cell screw", layer=0)
    add("cell_screw", cap_screw("M2.5", 8), "steel_black_oxide", [T(u, v, W_HEEL + SK + .012, hand(i, 41)) for i, (u, v) in enumerate(cs_)], job="M2.5 x 8, holds a force cell from above", cut="whole", layer=3)
    # amplifier
    u0, u1, hv, w0, h = BOX; g = .12; ps = [(u, v) for u in (u0 + 2.9, u1 - 2.9) for v in (-hv + 2.9, hv - 2.9)]; um = (u0 + u1) / 2; W_L = 20.6
    ent = [((50, s * hv, W_L), (0, s, 0)) for s in (-1, 1)] + [((58.5, s * hv, W_L), (0, s, 0)) for s in (-1, 1)]
    b = box(u0 + g, u1 - g, -hv + g, hv - g, w0, w0 + h - 1.6, r=2.4, c=.2) - box(u0 + 1.4, u1 - 1.4, -hv + 1.4, hv - 1.4, w0 + 1.2, 60, r=1.6); b = union(b, [cyl(1.9, w0 + .5, w0 + h - 1.6, u, v) ^ box(u0 + .4, u1 - .4, -hv + .4, hv - .4, 0, 60) for u, v in ps])
    b = less(b, [cyl(1.0, w0 + 2, 60, u, v) for u, v in ps], [move(cyl(1.25, -3, 3), on(p, d)) for p, d in ent], [rev([(0, w0 - 1), (1.06, w0 - 1), (1.06, w0 + .05), (2.0, w0 + 1.12), (2.0, w0 + 2), (0, w0 + 2)]).translate([u, 0, 0]) for u in (u0 + 4, u1 - 4)])
    ex = dict(explode=(0, -1, 0))
    add("amplifier_box", b, "alu_anodised_black", job="box of the force amplifier, sunk in the frame", layer=1, **ex)
    add("box_screw", csk_screw("M2", 4), "steel_stainless", [T(u, 0, w0 + 1.2, hand(int(u), 51)) for u in (u0 + 4, u1 - 4)], job="M2 x 4 flat head, box on to the frame", cut="whole", layer=1, **ex)
    lid = less(box(u0 + g, u1 - g, -hv + g, hv - g, w0 + h - 1.6, w0 + h, r=2.4, c=.25), [cyl(1.1, 0, 60, u, v) for u, v in ps], [cyl(2.0, w0 + h - .7, 60, u, v) for u, v in ps], cyl(2.3, 0, 60, um, 0)); W_Q = w0 + h
    add("amplifier_lid", lid, "alu_anodised_black", job="lid of the amplifier, with the mouth of the ankle cable", layer=3, **ex)
    add("lid_screw", button_screw("M2", 5), "steel_stainless", [T(u, v, W_Q - .688, hand(i, 52)) for i, (u, v) in enumerate(ps)], job="M2 x 5, holds the lid", cut="whole", layer=4, **ex)
    LM = lambda t, hh, u, v: text(t, hh, .03).transform(np.array([[0, -1., 0, u + hh / 2], [1, 0, 0, v], [0, 0, 1, W_Q]]))
    add("lid_mark", union(LM("F31  0007", 1.6, u1 - 3.6, 0)), "engraving", job="laser mark on the lid: drawing number and serial", layer=3, **ex)
    pcb = less(slab(rect(u1 - u0 - 3.2, 2 * hv - 3.2, 1.2), 0, 1.0).translate([um, 0, w0 + 2.6]), [cyl(2.0, 0, 60, u, v) for u, v in ps], [cyl(2.1, 0, 60, u, 0) for u in (u0 + 4, u1 - 4)]); WP = w0 + 3.6
    add("amplifier_board", pcb, "pcb_green", job="board of the force amplifier: four bridges in, one digital line out", layer=2, **ex)
    add("board_post", ring(1.02, 1.6, 0, 1.4, 20), "brass", [T(u, v, w0 + 1.2) for u, v in ((um - 3, -8), (um + 3, 8))], job="spacer under the amplifier board, soldered to it", layer=1, **ex)
    add("bridge_amplifier", rbox(3.0, 3.0, .9, .08), "ic_black", [T(um + a, b, WP) for a in (-3.4, 3.4) for b in (-5.6, 5.6)], job="24 bit bridge amplifier, one for each force cell", cut="whole", layer=2, note="assumed", **ex)
    add("board_controller", rbox(4.0, 4.0, .85, .08), "ic_black", [T(um, 3.0, WP, .0) @ T(0, -3.0)], job="controller that reads the four cells and talks to the leg", cut="whole", layer=2, note="assumed", **ex)
    add("board_capacitor", rbox(1.0, .55, .5, .05), "ceramic_tan", [T(um + a, b, WP, c) for a, b, c in [(-6.2, 4.6, pi / 2), (-6.2, -4.6, pi / 2), (6.2, 4.6, pi / 2), (6.2, -4.6, pi / 2), (0, 3.6, 0), (0, -3.6, 0), (-3.4, 3.45, 0), (3.4, 3.45, 0), (-3.4, -3.45, 0), (3.4, -3.45, 0)]], job="capacitor beside a chip, takes the ripple", cut="whole", layer=2, **ex)
    # leads of the four cells
    CR = .75; paths = []
    for i, L_ in enumerate(LEADS):
        (u, v), rest = L_[0], L_[1:]; s = 1 if v > 0 else -1
        if i < 2: P = [(u - .2, v, 17.95), (u - .1, v, 19.2), (u + .9, v + s * .3, 20.9), (-49.4, s * 18.0, 21.7), (-46.6, s * 18.4, 24.0), (-43, s * 18.4, 26.0), (-30, s * 18.4, 26.1), (-10, s * 18.4, 26.0), (12, s * 18.4, 26.1), (32, s * 18.4, 26.0), (38, s * 18.4, 25.9), (43.4, s * 18.2, 22.6), (48.0, s * 16.2, W_L), (50, s * 13.6, W_L), (50, s * 11.0, W_L), (50.2, s * 9.4, WP + .95)]
        else: P = [(u + .2, v, 17.95), (u + .1, v, 19.2), (u - .9, v, 20.8), (69.4, s * 20.7, 20.9), (66.2, s * 20.1, 20.7), (62.6, s * 18.4, W_L), (59.6, s * 15.4, W_L), (58.5, s * 13.2, W_L), (58.5, s * 11.0, W_L), (58.4, s * 9.4, WP + .95)]
        paths.append(P)
    add("cell_lead", [tube(P, CR, 10, step=.9) for P in paths], "braid_black", job="screened lead of a force cell to the amplifier, four wires in it", cut="whole", layer=3, **ex)
    add("lead_grommet", rev([(.86, 0), (1.66, 0), (1.66, .7), (1.3, .9), (.86, .9)]), "rubber_grey", [T(u, v, 18.5 - .05) for u, v in HOLE], job="grommet where a cell's lead comes up through the frame", layer=2, **ex)
    add("lead_gland", rev([(.86, -1.2), (1.22, -1.2), (1.22, .1), (.86, .1)]), "rubber_grey", [on(p, d) @ T(z=-.1) for p, d in ent], job="seal of a lead in the wall of the amplifier box", layer=2, **ex)
    add("lead_solder", rbox(1.5, 1.0, .75, .3), "solder", [T(u, s * 8.8, WP, pi / 2) for u in (50.2, 58.4) for s in (1, -1)], job="solder joint of a cell's lead on the board", cut="whole", layer=2, **ex)
    # ankle cable: from the lid in a free loop over the front yoke to the socket
    y0 = PORT.get("foot_cable", {}).get("y", 356.0); WS = G - y0; zs = (-3.75, -1.25, 1.25, 3.75); rj = 1.45
    J = spline([(um, 0, w0 + 5.6), (um, 0, W_Q + 1), (um, 0, W_Q + 3.5), (um, 0, W_Q + 6), (50.5, -1.5, 40), (43, -4, 53), (32, -5, 62), (22, -3.6, 65), (14, -1.2, 64.0)], .7)
    add("ankle_cable", tube(J, rj, 14, smooth=False), "braid_black", job="cable from the foot to the shin's harness, supply and signal; its loop lets the ankle turn", cut="whole", layer=4, **ex)
    add("cable_gland", rev([(rj + .04, -2.4), (2.28, -2.4), (2.28, .0), (3.5, .0), (3.5, .9), (3.0, 1.4), (2.6, 4.6), (2.2, 5.4), (rj + .16, 5.4), (rj + .04, 2.5)]), "rubber_black", [T(um, 0, W_Q)], job="boot, holds the cable in the lid and keeps it from kinking", layer=4, **ex)
    ends = [spline([tuple(J[-3]), tuple(J[-1] + np.array([0, .0, 0])), (10.6, -.6 + z * .45, 62.6), (7.4, z * .85, 60.75), (5.0, z, 60.15), (2.4, z, 60.1)], .5) for z in zs]
    st = [np.array([0, a, b]) * .62 for a, b in ((-1, -1), (-1, 1), (1, 1), (1, -1))]; ends = [spline([tuple(J[-1] + o + (J[-1] - J[-2]) * .6), (11.6, -.8 + o[1] * 1.6, 63.0 + o[2] * 1.4), (8.4, z * .72, 61.4 + o[2]), (5.6, z, 60.2), (4.0, z, 60.1), (1.3, z, 60.1)], .5) for z, o in zip(zs, st)]
    for k, (P, m) in enumerate(zip(ends, ("wire_red", "wire_black", "wire_white", "wire_blue"))): add(f"socket_wire_{k + 1}", tube(P, .48, 8, step=.5), m, job=("supply plus", "supply minus", "signal A", "signal B")[k] + " from the cable into the socket", cut="whole", layer=5, **ex)
    add("cable_sleeve", tube(J[-8:] , rj + .3, 14, smooth=False) - tube(np.vstack([J[-10:], J[-1] + (J[-1] - J[-2])]), rj + .02, 14, smooth=False), "heatshrink", job="shrink sleeve where the braid ends", layer=5, **ex)
    WB = WS - 4.8; sk = less(box(-3.5, 3.5, -5.8, 5.8, WB, WS, r=.4, c=.25), [cyl(.75, WB + .5, WS + 1, 0, z) for z in zs], [move(cyl(.52, 1.2, 5), T(0, z, 60.1) @ ry(pi / 2)) for z in zs]); sk = union(sk, box(3.45, 3.59, -1.2, 1.2, WS - 1.9, WS - .5))
    add("foot_socket", sk, "plastic_black", job="four way socket of the foot, takes the pins of the shin's plug", layer=6, **ex)
    add("socket_contact", less(ring(.42, .74, 0, 3.9, 16), box(-.12, .12, -1, 0, .8, 5)), "gold", [T(0, z, WB + .52) for z in zs], job="spring contact in the foot's socket", cut="whole", layer=6, **ex)
