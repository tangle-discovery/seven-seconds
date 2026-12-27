"""What the shin carries: two ankle motors, their cranks and push rods, the harness to the foot, the guard in front and the bumper behind. All of it turns with the knee.
Motor frame: output axis +z, z = 0 on the plate the motor sits on, body down to z = -34, crank at 4.6..10, rod plane at 14. Motor 2 is the same motor turned over (rx(pi)), so its lead leaves the other way."""
import kit
from kit import *
G = LEG
# ---- sizes of my own (assumed, each with its reason)
FIN = dict(root=23.0, pitch=2.2, w=1.0)          # turned fins: 2 mm deep, tool 1.2 mm wide
MOD = 0.5; ZS, ZP, ZR = 15, 15, 45               # both gear stages of the ankle motor: 4 to 1 each, one planet part for both
ROD = dict(ball=5.55, bw=8.0, ew=6.0, eye=8.6, neck=13.0, end=33.0, face=20.0, ro=5.0, ri=4.0)      # M5 rod end: ball 11.1, 8 wide; eye 6 wide; shank to 33; insert face at 20 from the ball
X_SPINE = -30.0                                  # the harness runs behind the motors, between the two rods
R_MAIN, R_THIN = 2.33, 1.47                      # bundle radii: two supply wires 1.15 and two signal wires 0.6; four wires 0.6
SLV = 5.0                                        # distance sleeve under the P-clip: brings the thin run in line with the anchors
CLIP = 12.0                                      # spacer axis to harness axis in the snap clip
R_SPACER = 5.0


# ------------------------------------------------------------ small tools
def gear2d(z, m, add=1.0, ded=1.25, thin=.03, internal=False):
    """involute spur gear, 20 degrees, tooth on angle 0. internal: the shape to cut out of a ring"""
    r = z * m / 2; rb = r * cos(rad(20)); ra = r + (ded if internal else add) * m; rf = r - (add if internal else ded) * m; inv = lambda q: math.tan(q) - q
    th = pi / (2 * z) + (thin if internal else -thin) / r; pts = []; s = max(rf, rb)
    side = [(R, th + inv(rad(20)) - inv(math.acos(min(1, rb / R)))) for R in np.linspace(s, ra, 6)]; side = ([(rf, side[0][1])] if rf < s else []) + side
    for i in range(z):
        a = 2 * pi * i / z; pts += [(R * cos(a - q), R * sin(a - q)) for R, q in side] + [(R * cos(a + q), R * sin(a + q)) for R, q in side[::-1]]
    return poly(pts)
def torus(R, r, z=0., n=16): return rev([(R + r * cos(a), z + r * sin(a)) for a in around(n)])
def bearing(d, D, B, nb, rb):
    """deep groove ball bearing standing on z = 0: inner ring, outer ring, ball places, ball, cage, shield"""
    ri, ro, rp = d / 2, D / 2, (d + D) / 4; w = rb * .62; c = .2; g = torus(rp, rb * 1.02, B / 2, 20)
    inner = ring(ri, rp - w, 0, B, c=c) - g; outer = ring(rp + w, ro, 0, B, c=c) - g; pl = [polar(rp, a, B / 2) for a in around(nb, .2)]
    cage = less(ring(rp - .28 * rb, rp + .28 * rb, B / 2 - rb * 1.15, B / 2 + rb * .5), copies(ball(rb * 1.04, 16), pl)); sh = ring(rp - w + .05, rp + w, .18, .42)
    return dict(inner=inner, outer=outer, ball=ball(rb, 20), balls=pl, cage=cage, shield=sh, sh=[T(z=0), T(z=B - .6)])
def along(P, r, n=12, scale=None): return sweep(P, circle(r, n), scale=scale)
def twisted(P, r, pitch, a0): return lay_along(P, r, pitch, a0)
def union_cs(q): return CrossSection.batch_boolean(list(q), m3.OpType.Add)
def cutlen(P, s0, s1): s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; return P[(s >= s0) & (s <= (s1 if s1 > 0 else s[-1] + s1))]
def at_len(P, s0):
    """frame on a path at length s0: z along the path"""
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; i = min(len(P) - 2, max(1, int(np.searchsorted(s, s0)))); return P[i], P[i + 1] - P[i - 1]
def near(P, y): i = int(np.argmin(np.abs(P[:, 1] - y))); i = min(len(P) - 2, max(1, i)); return P[i], P[i + 1] - P[i - 1]


def strap(inner, w, t, x, y, a):
    """cable tie round any section: inner is what it goes round, its lock sits at (x, y) on the outside, turned by a"""
    lk = rbox(1.9, 3.0, 2.2, .2).transform(T(x, y, 0, a)[:3, :4] @ np.vstack([np.array([[1., 0, 0, .55], [0, 1, 0, 0], [0, 0, 1, -1.1]]), [0, 0, 0, 1]])); tail = box(.2, .8, 1.4, 3.4, -w / 2 + .1, w / 2 - .1).transform(T(x, y, 0, a)[:3, :4])
    return union((inner.offset(t, m3.JoinType.Round) - inner).extrude(w).translate([0, 0, -w / 2]), less(union(lk, tail), inner.extrude(9).translate([0, 0, -4.5])))
XZ = lambda x, y, z: np.array([[1., 0, 0, x], [0, 0, -1, y], [0, 1, 0, z], [0, 0, 0, 1]])                                     # section drawn in x and z, axis along -y


# ------------------------------------------------------------ the ankle motor
def motor(S, W):
    """W: places of the motor. Every part here is built once and stands in both motors"""
    J = G["ankle_motor_joint"]; bolts = around(J["n"], J["a0"]); gp = "ankle_motor"
    def add(n, b, m, pl=None, **k): S.add(n, b, m, [w @ p for w in W for p in (pl or [np.eye(4)])], turns="knee", group=gp, explode=k.pop("explode", (-1, 0, 0)), layer=k.pop("layer", 3), **k)
    # housing: turned, finned, open at the back
    out = [(0, 0.), (13.9, 2.6), (14.4, 2.2), (14.4, 0.), (24.6, 0.), (25., -.4), (25., -8.)]; z = -8.
    while z - FIN["pitch"] > -26.0: out += [(FIN["root"], z - .1), (FIN["root"], z - FIN["pitch"] + FIN["w"] + .1), (24.9, z - FIN["pitch"] + FIN["w"]), (25., z - FIN["pitch"] + FIN["w"] - .1), (25., z - FIN["pitch"] + .1)]; z -= FIN["pitch"]
    out += [(25., -30.7), (24.7, -31.), (0, -31.)]; out[0] = (0, 2.6)
    zc = -25.5; pad = box(-26.4, -18., -10.6, 10.6, zc - 4.6, zc + 4.6, r=1.0, c=.3)
    hs = rev(out, 128) + pad
    hs = less(hs, rev([(0, 3.), (10.7, 3.), (10.5, 2.4), (10.5, -2.6), (9.7, -2.6), (9.7, -3.4), (14., -3.4), (14., -5.6), (16.8, -5.6), (16.8, -14.8), (21.2, -14.8), (21.2, -30.8), (21.4, -31.2), (0, -31.2)], 128),
              copies(cyl(1.5, -7.2, .1, n=20) + rev([(0, -.3), (1.5, -.3), (1.85, .05), (0, .05)], 20), [polar(J["r"], a) for a in bolts]), copies(cyl(1.0, -15.2, -10.4, n=16), [polar(18.95, a) for a in around(6, pi / 6)]), copies(cyl(.8, -3.2, 3, n=14), [polar(12.4, a) for a in around(6, pi / 6)]),
              copies(cyl(1.0, -31.2, -27.2, n=16), [polar(22.8, a) for a in around(6, pi / 6)]), copies(cyl(1.0, 0, 5.4, n=16), [on((-26.5, y, zc), (1, 0, 0)) for y in (-8.4, 8.4)]), box(-27, -18, -5.0, 5.0, zc - 2.4, zc + 2.4, r=.8))
    add("ankle_motor_housing", hs, "alu_anodised_black", job="Turned and finned housing of the ankle motor, 50 mm wide: carries stator, gear ring and output bearing, sheds the heat between the plates.")
    # output side
    b = bearing(12, 21, 5, 13, 1.35); z0 = -2.6
    add("output_bearing_inner", b["inner"], "steel_ground", [T(z=z0)], job="Inner ring of the 6801 output bearing (12 x 21 x 5), glued on the output shaft."); add("output_bearing_outer", b["outer"], "steel_ground", [T(z=z0)], job="Outer ring of the 6801 output bearing, held in the housing by the bearing cap.")
    add("output_bearing_ball", b["ball"], "steel_bright", [T(z=z0) @ p for p in b["balls"]], job="Ball of the 6801 output bearing: carries the push rod force.", cut="whole"); add("output_bearing_cage", b["cage"], "cage_polyamide", [T(z=z0)], job="Keeps the balls of the output bearing apart.")
    add("output_bearing_shield", b["shield"], "steel_stainless", [T(z=z0) @ p for p in b["sh"]], job="Shield that keeps the grease in the output bearing.")
    cap = less(rev([(8.2, 2.6), (9.4, 2.6), (9.4, 2.4), (10.4, 2.4), (10.4, 2.6), (14.1, 2.6), (14.1, 3.7), (13.8, 4.0), (8.5, 4.0), (8.2, 3.8)]), copies(cyl(.85, 0, 5, n=14) + rev([(0, 3.0), (.8, 3.0), (1.6, 3.97), (1.6, 4.1), (0, 4.1)], 20), [polar(12.4, a) for a in around(6, pi / 6)]))
    add("output_bearing_cap", cap, "alu_turned", job="Ring that clamps the output bearing in the housing and holds the shaft seal.", explode=(-1, 0, 0)); add("bearing_cap_screw", csk_screw("M1.6", 4.0, torx=False), "steel_stainless", [polar(12.4, a, 4.0, spin=hand(i, 31)) for i, a in enumerate(around(6, pi / 6))], job="M1.6 x 4 flat head: holds the bearing cap.", cut="whole")
    add("shaft_seal", rev([(8.2, 2.75), (8.2, 3.75), (7.2, 3.75), (6.35, 3.95), (6.0, 3.6), (6.35, 3.3), (6.9, 3.2), (7.1, 2.75)]), "rubber_black", job="Lip seal on the 12 mm output shaft: keeps dust out of the bearing.")
    shaft = less(rev([(0, -5.45), (10.8, -5.45), (11., -5.25), (11., -4.0), (10.8, -3.8), (7., -3.8), (7., -2.6), (5.99, -2.6), (5.99, 4.4), (5.8, 4.6), (4.85, 4.6), (4.85, 4.8), (5., 4.95), (5., 9.4), (4.6, 9.8), (0, 9.8)]), cyl(1.5, 1.5, 10, n=20), rev([(0, 9.3), (1.5, 9.3), (2.0, 9.85), (0, 9.85)], 20), box(-1.5, 1.5, 3.2, 7, 5.0, 10), copies(cyl(1.25, -6, -4.2, n=20), [polar(7.5, a) for a in around(3)]))
    add("output_shaft", shaft, "steel_turned", job="Output shaft and planet carrier of the second stage in one piece, 12 mm in the bearing, 10 mm with a 3 mm keyway in the crank.")
    # gears: two stages of 4 to 1, one ring for both
    zb = -14.8; add("ankle_gear_ring", cyl(16.75, zb, -5.6, n=128, c=.2) - gear2d(ZR, MOD, internal=True).extrude(12).translate([0, 0, -16]), "steel_gear", job=f"Fixed ring gear, {ZR} teeth, module {MOD}: both stages roll in it.", note="assumed")
    pg = less(gear2d(ZP, MOD).extrude(3.3), cyl(1.66, -1, 5)); q1 = [polar(7.5, a, -14.5, spin=a) for a in around(3)]; q2 = [polar(7.5, a, -9.3, spin=a) for a in around(3)]
    add("ankle_planet", pg, "steel_gear", q1 + q2, job=f"Planet gear, {ZP} teeth, module {MOD}: one part for both stages."); add("planet_bush", ring(1.25, 1.65, 0, 3.3), "brass", q1 + q2, job="Bronze coloured bush in the planet gear, runs on its pin.")
    add("planet_pin", cyl(1.24, 0, 5.0, n=24, c=.15), "steel_ground", [T(z=0) @ polar(7.5, a, -9.2) for a in around(3)] + [polar(7.5, a, -14.5) for a in around(3)], job="Pin 2.5 mm: a planet gear turns on it.")
    add("ankle_sun_1", less(gear2d(ZS, MOD).extrude(3.5).translate([0, 0, -14.6]), cyl(2.0, -20, 0, n=24)), "steel_gear", job=f"Sun gear of the first stage, {ZS} teeth, pressed on the rotor shaft.")
    add("ankle_carrier_1", less(union(cyl(9.6, -11.0, -9.5, c=.15), gear2d(ZS, MOD).extrude(3.7).translate([0, 0, -9.6])), copies(cyl(1.25, -12, -9.5, n=20), [polar(7.5, a) for a in around(3)])) , "steel_gear", job="First planet carrier with the sun gear of the second stage cut on it.")
    # electric side
    mb = bearing(5, 11, 4, 8, 1.1)
    add("motor_mid_plate", less(rev([(0, -14.8), (21.15, -14.8), (21.15, -17.2), (7.6, -17.2), (7.2, -18.8), (0, -18.8)]), cyl(5.5, -19, -15.2), cyl(4.3, -19, 0), copies(union(cyl(1.05, -20, 0, n=16), rev([(0, -17.4), (1.95, -17.4), (1.95, -17.15), (1.05, -16.0), (0, -16.0)], 24)), [polar(18.95, a) for a in around(6, pi / 6)])), "alu_turned", job="Plate between gears and motor: holds the front rotor bearing and the gear ring in place.")
    add("mid_plate_screw", csk_screw("M2", 6.0), "steel_stainless", [polar(18.95, a, -17.2, spin=hand(i, 34)) @ rx(pi) for i, a in enumerate(around(6, pi / 6))], job="M2 x 6 flat head: holds the middle plate, and with it the gear ring, in the housing.", cut="whole")
    bp = [T(z=-19.2), T(z=-31.4)]
    for k, m, j in (("inner", "steel_ground", "Inner ring of a rotor bearing 5 x 11 x 4."), ("outer", "steel_ground", "Outer ring of a rotor bearing 5 x 11 x 4."), ("cage", "cage_brass", "Cage of a rotor bearing.")): add(f"rotor_bearing_{k}", mb[k], m, bp, job=j)
    add("rotor_bearing_ball", mb["ball"], "steel_bright", [p @ q for p in bp for q in mb["balls"]], job="Ball of a rotor bearing.", cut="whole"); add("rotor_bearing_shield", mb["shield"], "steel_stainless", [p @ q for p in bp for q in mb["sh"]], job="Shield of a rotor bearing.")
    add("ankle_rotor_shaft", rev([(0, -31.6), (2.3, -31.6), (2.49, -31.4), (2.49, -14.9), (1.99, -14.7), (1.99, -11.5), (1.8, -11.3), (0, -11.3)]), "steel_ground", job="Rotor shaft, 5 mm: carries the rotor and the first sun gear.")
    zr0, zr1 = -26.3, -20.0; add("ankle_rotor_core", less(rev([(2.5, zr0 - .8), (4., zr0 - .8), (4., zr0 + 1.6), (7.4, zr0 + 1.6), (7.4, zr0), (10.15, zr0), (10.15, zr1), (7.4, zr1), (7.4, zr1 - 1.6), (4., zr1 - 1.6), (4., zr1 + .4), (2.5, zr1 + .4)]), copies(cyl(1.1, -30, -15, n=16), [polar(5.7, a) for a in around(7)])), "steel_turned", job="Rotor body of soft steel: carries the magnets and closes their field.")
    add("ankle_magnet", sector(10.17, 12.15, -rad(11.4), rad(11.4), zr0 + .1, zr1 - .1, 7), "magnet_nickel", [T(a=a) for a in around(14)], job="One of 14 magnets of the ankle motor, glued on the rotor body.")
    st = CrossSection.circle(21.2, 128) - CrossSection.circle(18.9, 96); hub = CrossSection.circle(13.6, 96) - CrossSection.circle(12.55, 96); tth = poly([(12.7, -1.7), (19.2, -1.7), (19.2, 1.7), (12.7, 1.7)]); core = st
    for a in around(12): core = core + tth.rotate(deg(a)) + (hub ^ poly([(0, 0), (30 * cos(.215), -30 * sin(.215)), (30 * cos(.215), 30 * sin(.215))])).rotate(deg(a))
    add("ankle_stator_stack", core.extrude(zr1 - zr0).translate([0, 0, zr0]), "lamination", job="Stator of 12 teeth, glued sheet stack, shrunk into the housing.")
    ins = move((rect(6.9, 4.0, .75) - rect(6.32, 3.42, .05)).extrude(5.1), np.array([[0, 0, 1, 13.7], [0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1.]])); add("ankle_tooth_liner", ins, "plastic_white", [polar(0, a, (zr0 + zr1) / 2) for a in around(12)], job="Insulating sleeve on a stator tooth, keeps the winding off the sheet.")
    def turn_path(n0, nt, off, r0, dr):
        P = []; hy, hz = 2.02 + off, 3.47 + off; k = .7
        for i in range(n0 * 16, (n0 + nt) * 16 + 1):
            c_ = i % 16; e = [(hy, -hz + k), (hy, -1), (hy, 1), (hy, hz - k), (hy - .2, hz - .2), (hy - k, hz), (0, hz + .1), (-hy + k, hz), (-hy + .2, hz - .2), (-hy, hz - k), (-hy, 1), (-hy, -1), (-hy, -hz + k), (-hy + .2, -hz + .2), (0, -hz - .1), (hy - .2, -hz + .2)][c_]; P.append((r0 + dr * (i - n0 * 16) / 16, *e))
        return P
    cp = np.array(turn_path(0, 8, .26, 14.05, .55) + turn_path(8, 6, .78, 17.9, -.55)[1:])
    add("ankle_coil", sweep(cp, circle(.25, 6)), "copper_enamel", [polar(0, a, (zr0 + zr1) / 2) for a in around(12)], job="Coil of 14 turns of 0.5 mm wire on one stator tooth.", cut="whole", note="assumed")
    # back end: board, cover
    pcb = less(ring(9.2, 20.9, -30.0, -29.2), copies(cyl(.62, -31, -28, n=16), [polar(19.9, a) for a in around(3, pi / 12)])); add("ankle_drive_board", pcb, "pcb_black", job="Ring board in the back of the ankle motor: switches the motor and reads its angle.")
    add("board_post", rev([(0, -30.6), (.45, -30.6), (.6, -30.4), (.6, -29.2), (1.0, -29.2), (1.0, -26.3), (0, -26.3)], 20), "plastic_white", [polar(19.9, a) for a in around(3, pi / 12)], job="Post between stator and board: its pin locates the board.", cut="whole"); add("hall_sensor", union(rbox(3.0, 1.6, 1.0, .1), [box(x - .2, x + .2, .7, 1.5, 0, .35) for x in (-.95, .95)], box(-.2, .2, -1.5, -.7, 0, .35)), "ic_black", [polar(11.4, a, -29.2) for a in around(3, .55)], job="Hall sensor: feels the rotor magnets pass and tells the board the angle.", cut="whole")
    add("ankle_board_chip", rbox(3.6, 3.6, .85, .08), "ic_black", [polar(15., a, -30.) @ rx(pi) for a in around(6, .1)], job="Power switch on the ankle board.", cut="whole"); add("ankle_board_capacitor", rbox(1.6, 3.0, .9, .1), "ceramic_tan", [polar(18.4, a, -30.) @ rx(pi) for a in around(18, .3)], job="Capacitor on the ankle board, takes the switching current.", cut="whole")
    BR = (13.6 * cos(.35), 13.6 * sin(.35)); cv = less(rev([(0, -34.), (24.6, -34.), (25., -33.6), (25., -31.), (21.1, -31.), (21.1, -30.), (20.6, -30.), (20.6, -31.), (8.2, -31.), (7.8, -27.6), (0, -27.6)], 128), cyl(5.5, -31.4, -27), cyl(3.2, -32.4, -27), PK := [move(slab(CrossSection.batch_boolean([poly([(9.2 * cos(q), 9.2 * sin(q)) for q in (-.2, .2)] + [(17.4 * cos(q), 17.4 * sin(q)) for q in np.linspace(.27, -.27, 9)])], m3.OpType.Add).offset(-.9, m3.JoinType.Round).offset(.9, m3.JoinType.Round, 2, 24), -34.6, -32.7, .0), T(a=a)) for a in around(9, .35)], cyl(1.5, -33, -30.9, *BR, n=20), copies(cyl(1.1, -35, -30, n=16) + rev([(0, -34.1), (1.95, -34.1), (1.95, -33.95), (1.05, -32.8), (0, -32.8)], 24), [polar(22.8, a) for a in around(6, pi / 6)]), copies(box(24.2, 26, -1.5, 1.5, -31.6, -30.9), [T(a=a) for a in (0, pi)]))
    cv = less(cv, torus(20.95, .26, -30.5)); add("ankle_motor_cover", cv, "alu_anodised_black", job="Screwed end cover: closes the ankle motor and holds the rear rotor bearing; two slots in the rim to pry it off.")
    add("ankle_cover_screw", csk_screw("M2", 5.5), "steel_stainless", [polar(22.8, a, -34., spin=hand(i, 32)) @ rx(pi) for i, a in enumerate(around(6, pi / 6))], job="M2 x 6 flat head: holds the end cover.", cut="whole")
    add("ankle_cover_oring", torus(20.95, .25, -30.5), "viton_brown", job="O-ring 0.5 mm between the end cover's spigot and the housing.")
    add("ankle_breather", less(union(cyl(1.5, -32.7, -31.2, n=20), rev([(0, -34.1), (2.3, -34.1), (2.6, -33.8), (2.6, -32.7), (0, -32.7)], 32)), cyl(.5, -33.2, -31, n=12), box(-1.6, 1.6, -.3, .3, -34.2, -33.6), [cyl(.3, -35, -33, x=1.5 * cos(a), y=1.5 * sin(a), n=8) for a in around(5, .9)]), "plastic_black", [T(*BR, 0, .5)], job="Breather with a membrane: lets the ankle motor's air expand, keeps water out.")
    add("ankle_cover_mark", text("S31", 2.4, .04).translate([0, 1.8, 0]), "engraving", [T(z=-34.) @ rx(pi) @ rz(pi / 2)], job="Laser mark on the end cover: drawing number of the motor.")
    for i, (r, a0) in enumerate(((14.6, .3), (15.8, 2.4), (17.0, 4.5))): add(f"coil_link_{'uvw'[i]}", tube([(r * cos(a0 + q), r * sin(a0 + q), -28.45) for q in np.linspace(0, 4.4, 24)] + [(r * cos(a0 + 4.5), r * sin(a0 + 4.5), -28.7), (r * cos(a0 + 4.52), r * sin(a0 + 4.52), -29.18)], .3, 8, 1.2), "copper_enamel", job=f"Wire ring that joins the coils of phase {'UVW'[i]} and ends on the board.", cut="whole")
    for i, (y, m) in enumerate(zip((-3.75, -1.25, 1.25, 3.75), ("wire_red", "wire_black", "wire_white", "wire_blue"))): add(f"socket_lead_{i + 1}", tube([(-23.4, y, zc), (-22.6, y, zc - .2), (-21.2, y, zc - 1.7), (-20.2, y, zc - 2.4), (-19.9, y, -29.15)], .42, 8), m, job="Short lead from the socket to the board inside the ankle motor.", cut="whole")
    # screws into the plate
    add("ankle_mount_screw", csk_screw("M3", 10.0), "steel_black_oxide", [polar(J["r"], a, 4.0, spin=hand(i, 33)) for i, a in enumerate(bolts)], job="M3 x 10 flat head from outside the plate: holds the ankle motor, flush so the crank passes over it.", cut="whole", explode=(-1, 0, 0))
    # socket and plug
    sk = less(union(box(-28.0, -26.4, -10.3, 10.3, zc - 4.3, zc + 4.3, r=1.2, c=.2), box(-32.5, -28.0, -6.5, 6.5, zc - 3.9, zc + 3.9, r=1.0, c=.2)), box(-33, -27.4, -5.5, 5.5, zc - 2.9, zc + 2.9, r=.6), copies(cyl(1.12, -5, 5, n=16), [on((-27, y, zc), (1, 0, 0)) for y in (-8.4, 8.4)]), copies(cyl(.4, -5, 5, n=12), [on((-27, y, zc), (1, 0, 0)) for y in (-3.75, -1.25, 1.25, 3.75)]), box(-33, -31, -1.6, 1.6, zc + 2, zc + 5))
    add("motor_socket", sk, "plastic_black", job="Four way socket of the ankle motor, screwed on the milled pad of the housing.", explode=(-1, 0, 0), layer=4); add("motor_socket_pin", cyl(.4, 0, 8.2, n=12, c=.12), "gold", [on((-31.6, y, zc), (1, 0, 0)) for y in (-3.75, -1.25, 1.25, 3.75)], job="Contact pin 0.8 mm: supply or signal into the ankle motor.", cut="whole", layer=4)
    add("motor_socket_screw", cap_screw("M2", 6.0), "steel_stainless", [on((-28.0, y, zc), (-1, 0, 0), hand(i, 35)) for i, y in enumerate((-8.4, 8.4))], job="M2 x 6: holds the socket on the housing.", cut="whole", layer=4)
    pl = less(union(box(-33.0, -28.2, -5.4, 5.4, zc - 2.8, zc + 2.8, r=.5), box(-38.2, -32.7, -6.6, 6.2, zc - 3.9, zc + 3.9, r=1.4, c=.5), box(-37.9, -32.0, -1.5, 1.5, zc + 3.7, zc + 4.6, c=.2), slab(rect(5.0, 5.4, 1.6), 0, 3.2, .3).transform(on((-35.3, -6.4, zc), (0, -1, 0))[:3, :4])), copies(cyl(.42, -6, 6, n=12), [on((-26, y, zc), (1, 0, 0)) for y in (-3.75, -1.25, 1.25, 3.75)]), cyl(1.5, 0, 6, n=24).transform(on((-35.3, -4.5, zc), (0, -1, 0))[:3, :4]), *[box(-39, -37.9, y - .35, y + .35, zc - 2.5, zc + 2.5) for y in (-3, -1.5, 0, 1.5, 3)])
    add("motor_plug", pl, "plastic_black", job="Right angle plug on the motor branch of the harness, with latch and finger ribs.", explode=(-1, 0, 0), layer=5)


# ------------------------------------------------------------ crank
def crank(S, W):
    gp = "ankle_crank"; lc = G["crank_l"]; z0, z1 = 4.6, 10.0; zm = (z0 + z1) / 2
    def add(n, b, m, pl=None, **k): S.add(n, b, m, [w @ p for w in W for p in (pl or [np.eye(4)])], turns="knee", group=gp, explode=(-1, 0, 0), layer=5, **k)
    c = lambda r, x=0., y=0.: CrossSection.circle(r, 64).translate([x, y])
    arm = poly([(-2, 8.6), (-12, 5.6), (-lc, 5.4), (-lc, -5.4), (-12, -5.6), (-2, -8.6)]); out = (c(9.6) + c(6.2, -lc) + arm).offset(2.5, m3.JoinType.Round).offset(-2.5, m3.JoinType.Round) + poly([(0, -6.6), (13.2, -6.6), (13.8, -6.0), (13.8, 6.0), (13.2, 6.6), (0, 6.6)])
    pk = (poly([(-11.6, 4.0), (-lc + 6.8, 3.4), (-lc + 6.8, -3.4), (-11.6, -4.0)])).offset(-1.2, m3.JoinType.Round).offset(1.2, m3.JoinType.Round)
    b = slab(out, z0, z1, .45, 2); xp = 9.4
    b = less(b, cyl(5.0, 0, 20, n=64), rev([(0, z1 - .4), (5.0, z1 - .4), (5.45, z1 + .05), (0, z1 + .05)]), box(-1.5, 1.5, 0, 6.35, 0, 20), box(3, 20, -.55, .55, 0, 20), slab(pk, z1 - 1.5, z1 + 1), slab(pk, z0 - 1, z0 + 1.5), cyl(2.5, 0, 20, x=-lc, n=32), rev([(0, z1 - .4), (2.5, z1 - .4), (2.95, z1 + .05), (0, z1 + .05)], 32).translate([-lc, 0, 0]),
             cyl(1.5, -8, 0.0, n=20).transform(on((xp, 0, zm), (0, -1, 0))[:3, :4]), cyl(1.6, 0., 8, n=20).transform(on((xp, 0, zm), (0, -1, 0))[:3, :4]), cyl(3.0, 5.6, 9, n=32).transform(on((xp, 0, zm), (0, -1, 0))[:3, :4]))
    add("ankle_crank", b, "alu_machined", job=f"Crank, {lc:.0f} mm from shaft to ball, milled from plate, split hub: turns the motor's angle into the push of the rod.")
    add("crank_key", box(-1.5, 1.5, 3.2, 6.2, 5.05, 9.75, c=.2), "steel_bright", job="Key 3 x 3 x 5: carries the torque from shaft to crank if the clamp slips.")
    add("crank_pinch_screw", cap_screw("M3", 11.0, grip=5.6), "steel_black_oxide", [on((xp, -5.6, zm), (0, -1, 0), .3)], job="M3 x 12: closes the slit and clamps the crank on the shaft.", cut="whole")
    add("crank_end_washer", washer(3.2, 13., 1.0), "steel_stainless", [T(z=z1)], job="Thick washer: keeps the crank from walking off the shaft."); add("crank_end_screw", button_screw("M3", 8.), "steel_black_oxide", [T(z=z1 + 1.0, a=.4)], job="M3 x 8 in the end of the output shaft: holds the washer.", cut="whole")
    add("crank_mark", union(text("26", 2.4, .04).transform(T(-15.4, 0, z1 - 1.5, 0)[:3, :4]), box(-9.3, -7.2, -.12, .12, z1, z1 + .04)), "engraving", job="Laser mark: crank length in mm and the zero line that is set against the shaft.")
    zb = G["ankle_motors"][0]["rod_z"] - G["shin_plates"][1][0]; h = ROD["bw"] / 2
    add("ball_bolt", button_screw("M5", 14.2), "steel_black_oxide", [T(-lc, 0, zb + h + 1.0, .2)], job="M5 x 14: bolts the ball of the rod end to the crank.", cut="whole"); add("ball_bolt_washer", washer(5.3, 10., 1.0), "steel_stainless", [T(-lc, 0, zb + h)], job="Washer 5.3 x 10: spreads the bolt's force on the ball's face, wide enough to catch the rod if the race fails.")
    add("thread_lock_ring", rev([(2.5, 0), (3.25, 0), (3.0, .16), (2.52, .28)], 28), "threadlock_blue", [T(-lc, 0, z0, 0) @ rx(pi)], job="Dried thread locker squeezed out under the ball bolt.")


# ------------------------------------------------------------ push rods
def rods(S):
    g = G["rods"]; x = g["x"]; y1 = g["y1"]; R = ROD; gp = "push_rod"
    ends = [(T(x, m["c"][1], m["rod_z"]), T(x, y1, m["rod_z"], pi)) for m in G["ankle_motors"]]            # shank along local +y
    top, bot = [e[0] for e in ends], [e[1] for e in ends]; both = top + bot
    def add(n, b, m, pl, **k): S.add(n, b, m, pl, turns="knee", group=gp, explode=(-1, 0, 0), layer=6, **k)
    bl = (ball(R["ball"], 48) ^ box(-9, 9, -9, 9, -R["bw"] / 2, R["bw"] / 2)) - cyl(2.51, -9, 9, n=32); add("rod_end_ball", bl, "steel_bright", both, job="Ball 11.1 mm of the rod end, bored 5 mm: lets the rod swing and tilt.", cut="whole")
    e = R["ew"] / 2; add("rod_end_race", ring(R["ball"] - 1.6, 6.79, -e + .35, e - .35, 64) - ball(R["ball"] + .015, 48), "brass", both, job="Race with a slip lining: the ball turns in it without grease.")
    eye = union(rev([(6.8, -e + .3), (7.1, -e), (R["eye"] - .7, -e), (R["eye"], -e + .7), (R["eye"], e - .7), (R["eye"] - .7, e), (7.1, e), (6.8, e - .3)], 72), less(rev([(0, 6.2), (5.2, 6.2), (4.3, 9.5), (4.0, 11.4), (3.6, R["neck"] - .4), (3.2, R["neck"]), (0, R["neck"])], 48).transform(on((0, 0, 0), (0, 1, 0))[:3, :4]) ^ box(-9, 9, 0, 20, -e, e, c=.4), cyl(7.2, -9, 9)))
    sh = kit._screw(5., .8, R["end"] - R["neck"], [(0., 2.5), (.3, 2.5), (.3, .01)], 1.0)
    def body(hand): t = sh if hand > 0 else sh.mirror([1, 0, 0]); return eye + t.transform(on((0, R["neck"] - .05, 0), (0, -1, 0))[:3, :4])
    add("rod_end_right", body(1), "steel_phosphated", top, job="Rod end M5, right hand thread, at the crank."); add("rod_end_left", body(-1), "steel_phosphated", bot, job="Rod end M5, left hand thread, at the foot: turning the rod changes its length without taking it off.")
    for nm, pl_, tx in (("right", top, "M5 RH"), ("left", bot, "M5 LH")): add(f"rod_end_mark_{nm}", wrap(text(tx, 1.9, .03), R["eye"]), "engraving", [m @ T(a=a) for m in pl_ for a in (pi if nm == "right" else 0,)], job="Laser mark on the rod end: thread and its hand.")
    boot = rev([(4.72, 3.0), (7.7, 3.0), (7.9, 3.25), (7.0, 3.7), (4.6, 3.95), (4.0, 3.95), (4.05, 3.8), (4.45, 3.4)], 48); add("rod_end_boot", boot, "rubber_black", both + [m @ rx(pi) for m in both], job="Rubber ring on the ball's shoulder: keeps grit out of the race.")
    hx = poly([(4 / cos(pi / 6) * cos(a), 4 / cos(pi / 6) * sin(a)) for a in around(6)]).extrude(2.7) ^ rev([(0, 0), (3.8, 0), (4.8, .5), (4.8, 2.2), (3.8, 2.7), (0, 2.7)], 48); hx = hx - cyl(2.5, -1, 4, n=32)
    f = R["face"]; nt = lambda m, a: m @ on((0, f - 2.7, 0), (0, 1, 0), a)
    add("jam_nut_right", hx, "steel_stainless", [nt(m, a) for m, a in zip(top, (.2, .5))], job="Thin nut M5: locks the rod end in the rod."); add("jam_nut_left", less(hx, ring(4.15, 6, 1.15, 1.55, 48)), "steel_stainless", [nt(m, a) for m, a in zip(bot, (.35, .1))], job="Thin nut M5, left hand; the groove round its corners says so.")
    ins = less(rev([(0, 0), (4.7, 0), (5.2, .5), (5.2, 6.6), (4.9, 7.0), (3.95, 7.0), (3.95, 7.6), (3.8, 7.8), (3.8, 9.6), (3.95, 9.8), (3.95, 12.2), (3.8, 12.4), (3.8, 14.4), (3.95, 14.6), (3.95, 18.6), (3.6, 19.), (0, 19.)], 64), cyl(2.5, -1, 16, n=32), rev([(0, 0), (2.9, -.01), (2.5, .4), (0, .4)], 32), *[box(s * 4.0, s * 7, -7, 7, 1.0, 5.6) if s > 0 else box(-7, -4.0, -7, 7, 1.0, 5.6) for s in (-1, 1)])
    ip = [m @ on((0, f, 0), (0, 1, 0), a) for m, a in zip(both, (.3, 1.2, .9, .1))]; add("rod_insert", ins, "alu_machined", ip, job="Threaded insert M5 with flats for an 8 mm spanner, bonded 12 mm deep into the tube.")
    add("rod_insert_glue", less(rev([(3.7, 7.3), (3.99, 7.3), (3.99, 20.2), (3.8, 19.6), (3.3, 19.25), (3.3, 18.0), (3.7, 18.0)], 48), ins), "glue", ip, job="Epoxy between insert and tube, with the bead that ran out inside.")
    for k, (m, md) in enumerate(zip(ends, G["ankle_motors"])):
        y0 = md["c"][1]; L_ = y1 - y0 - 2 * (f + 7.0); tb = ring(R["ri"], R["ro"], 0, L_, 64, c=.15); W = T(x, y0 + f + 7.0, md["rod_z"]) @ on((0, 0, 0), (0, 1, 0)); add(f"rod_tube_{k + 1}", tb, "carbon", [W], job=f"Carbon tube 10 x 8 mm of push rod {k + 1}, {y1 - y0:.0f} mm from ball to ball.")
        lb = ring(R["ro"], R["ro"] + .12, 0, 20, 64); add(f"rod_label_{k + 1}", lb, "paint_white", [W @ T(z=30)], job="Printed shrink label round the rod."); tx = wrap(text(f"S5{k + 1}  {y1 - y0:.0f}.0", 2.2, .03).transform(rz(pi / 2)[:3, :4]), R["ro"] + .12); add(f"rod_label_text_{k + 1}", tx, "ic_black", [W @ T(z=40, a=pi)], job="Rod number and length from ball to ball in mm.")


# ------------------------------------------------------------ harness
def harness(S):
    gp = "ankle_harness"; hx, hy, hz = PORT["ankle_cable"]["hand_over"]; COL = [("wire_red", 1.15), ("wire_black", 1.15), ("wire_white", .6), ("wire_blue", .6)]; ROLE = ["supply plus", "supply minus", "signal A", "signal B"]
    def add(n, b, m, pl=None, **k): S.add(n, b, m, pl, turns="knee", group=gp, explode=k.pop("explode", (-1, 0, 0)), layer=k.pop("layer", 4), **k)
    zb0 = G["shin_plates"][1][0]
    # plug at the hub cable
    zp = [hz - 5.25, hz - 1.75, hz + 1.75, hz + 5.25]; my = hy + 3.8
    pl = less(union(box(hx - 4, hx + 4, hy, hy + 7.4, hz - 7, hz + 7, c=.5), box(hx + 4, hx + 5.2, hy - 4, hy + 5, hz - 1.5, hz + 1.5, c=.2)), *[box(hx + 3.7, hx + 5, hy + 5.2 + .0, hy + 7, hz + d - .3, hz + d + .3) for d in (-5, -3.5, 3.5, 5)], *[cyl(1.2 if i < 2 else .65, 0, 9, n=16).transform(on((hx + 1.5, my, z), (-1, 0, 0))[:3, :4]) for i, z in enumerate(zp)], *[cyl(.5, 0, 6, n=14).transform(on((hx, hy + 3, z), (0, -1, 0))[:3, :4]) for z in zp])
    add("ankle_plug", pl, "plastic_black", job="Four way plug: takes supply and signal over from the cable through the knee; its leads leave sideways because the motor stands close.", explode=(0, -1, 0)); add("ankle_plug_pin", cyl(.5, -2.2, 5.0, n=14, c=.15), "gold", [on((hx, hy, z), (0, -1, 0)) for z in zp], job="Pin 1.0 mm of the ankle plug.", cut="whole", explode=(0, -1, 0))
    # main bundle: plug to the second branch
    P = spline([(-9, 99.8, 37.4), (-13, 100, 36.1), (-17, 100, 36), (-20.5, 100.3, 35.8), (-25.6, 102.9, 33.2), (-29, 108.2, 30.6), (X_SPINE, 116, 30), (X_SPINE, 132, 30), (X_SPINE, 161, 30), (X_SPINE, 190, 30), (X_SPINE, 209, 30)], .9)
    main = []; WAY = [(0, 0), (.09, .3), (2.23, -3.55), (-.99, -.05)]
    for i, ((col, r), z) in enumerate(zip(COL, zp)):
        q = lay_along(P, 1.17 if i < 2 else 1.36, 46, [rad(180), 0, rad(90), rad(270)][i]); dy, dz = WAY[i]; w = np.vstack([[(hx + 1.4, my, z), (hx - 2, my, z), (hx - 4.4, my, z), (hx - 8.5, my + dy, z + dz)], q[5:]]); w = along(spline(w, .9), r, 9); main.append(w)
        add(f"main_wire_{['plus', 'minus', 'a', 'b'][i]}", w, col, job=f"{ROLE[i].capitalize()} wire from the knee's plug down behind the motors, {2 * r:.1f} mm over the insulation.", cut="whole")
    # branches to the motors and the thin run to the foot
    def four(name, P, r, pitch, post=None, job=""):
        out = []; od = (0, 1, 2, 3) if post is None else (0, 1, 3, 2); a0 = .3 if post is None else max(np.linspace(0, 2 * pi, 48), key=lambda a: sum((lay_along(P, .87, pitch, o * pi / 2 + a)[-5][2]) * (j - 1.5) for j, o in enumerate(od)))
        for i, col in enumerate(("wire_red", "wire_black", "wire_white", "wire_blue")):
            q = lay_along(P, .87, pitch, od[i] * pi / 2 + a0); q = np.vstack([q[:-4], post[i]]) if post is not None else q; w = along(spline(q, .7), r, 8); out.append(w); add(f"{name}_{['plus', 'minus', 'a', 'b'][i]}", w, col, job=f"{ROLE[i].capitalize()} wire, 1.2 mm over the insulation, {job}.", cut="whole")
        return out
    m1, m2 = G["ankle_motors"]; zc1, zc2 = G["shin_plates"][1][0] - 25.5, G["shin_plates"][0][1] + 25.5; y1, y2 = m1["c"][1], m2["c"][1]
    b1 = four("branch_1", spline([(-34.0, y1 - 24, 29.2), (-34.2, y1 - 18, 27.6), (-35.0, y1 - 12.5, 24.0), (-35.3, y1 - 8.5, zc1), (-35.3, y1 - 4.7, zc1)], .7), .6, 24, job="from the first branch to ankle motor 1")
    b2 = four("branch_2", spline([(-34.0, y2 + 23, 30.8), (-34.2, y2 + 17, 32.4), (-35.0, y2 + 12.5, 36.0), (-35.3, y2 + 8.5, zc2), (-35.3, y2 + 4.7, zc2)], .7), .6, 24, job="from the second branch to ankle motor 2")
    PCL = (-9.6 + SLV + R_THIN + 1.6, 238 + 6.8, 43.1); ANCH = [(0, 254), (0, 285), (6, 318)]; ZANC = zb0 - 3.78 - R_THIN; fy = 356.0; fz = G["ankle"]["z"]; Q = spline([(X_SPINE, 209.5, 30), (X_SPINE + .4, 216, 30), (-26, 222.6, 30), (-21, 225.7, 30), (-17, 226, 30), (-12.5, 226.1, 30.2), (-7, 227.9, 31.6), (-3, 232, 35.6), (-1.6, 236.6, 40.6), (PCL[0], PCL[1] - 4, PCL[2]), (PCL[0], PCL[1], PCL[2]), (PCL[0], PCL[1] + 3.6, PCL[2]), (-.3, 252, ZANC), (0, 257, ZANC), (0, 270, ZANC - .4), (0, 281, ZANC), (0, 288, ZANC), (2.6, 300, ZANC - .6), (5.6, 311, ZANC - .05), (6, 316, ZANC), (6, 322, ZANC), (4.4, 329.5, 41.6), (-3.6, 335.5, 39.8), (-12, 328, 37.6), (-6.4, 318.6, 35.4), (2.6, 324, 32.8), (3.4, 332.5, 31), (0.6, 340, 30), (0, 343.4, 30)], .8)
    zf = [fz + d for d in (-3.75, -1.25, 1.25, 3.75)]; b3 = four("foot_wire", Q, .6, 26, post=[[(0, fy - 9.9, z), (0, fy - 8.4, z), (0, fy - 5.4, z)] for z in (zf[0], zf[1], zf[2], zf[3])], job="to the sensor in the foot")
    fp = less(union(box(-3.6, 3.6, fy - 9.4, fy, fz - 5.8, fz + 5.8, c=.45), box(3.6, 4.6, fy - 6, fy + 3, fz - 1.4, fz + 1.4, c=.2)), *[cyl(.65, 0, 5, n=12).transform(on((0, fy - 10, z), (0, 1, 0))[:3, :4]) for z in zf], *[cyl(.4, 0, 9, n=12).transform(on((0, fy - 5.2, z), (0, 1, 0))[:3, :4]) for z in zf], box(-3.8, -3.2, fy - 7.8, fy - 7.2, fz - 4, fz + 4), box(-3.8, -3.2, fy - 6.4, fy - 5.8, fz - 4, fz + 4))
    add("foot_plug", fp, "plastic_black", job="Four way plug for the foot's sensor: the foot's half meets it here.", layer=5); add("foot_plug_pin", cyl(.4, 0, 9.4, n=12, c=.12), "gold", [on((0, fy - 5.2, z), (0, 1, 0)) for z in zf], job="Pin 0.8 mm of the foot plug.", cut="whole", layer=5)
    # sleeves over the branches: shrunk boots with the wires cut out of them
    def boot(c0, c1, r0, r1): return lambda n: None
    def yboot(yc, L_, side):
        a = spline([(X_SPINE, yc - L_ / 2, 30), (X_SPINE, yc, 30), (X_SPINE, yc + L_ / 2, 30)], .8); s = np.linspace(0, 1, len(a)); k = 1 - .16 * np.clip(np.abs(2 * s - 1) * 4 - 3, 0, 1); body = sweep(a, circle(R_MAIN + .55, 20), scale=k)
        return a, body
    for k, (yc, br, zz) in enumerate(((y1 - 20, b1, 28.8), (y2 + 19, b2, 31.2))):
        s = 1 if k == 0 else -1; a, body = yboot(yc, 15, s); arm = spline([(-32.2, yc - s * 4.5, 30), (-34.0, yc - s * 2.5, 30 - s * .8), (-34.15, yc + s * 2.5, 30 - s * 2.6), (-34.6, yc + s * 6.2, 30 - s * 4.8)], .6); ar = along(arm, R_THIN + .8, 16)
        body = less(union(body, ar), *main, *br, *b3); body = max(body.decompose(), key=lambda q: q.volume()); add(f"branch_boot_{k + 1}", body, "heatshrink", job=f"Glue lined shrink boot over the splices where the lead of ankle motor {k + 1} leaves the bundle.")
    # ties and lacing
    tm = cable_tie(R_MAIN + .03, 1.8, .7); tt = cable_tie(R_THIN + .03, 1.6, .6); pose = lambda A_, y, sp: on(*near(A_, y), sp); PM, PT = P[P[:, 1] > 108], Q[Q[:, 1] > 230]
    add("bundle_tie", tm, "plastic_black", [pose(PM, y, a) for y, a in ((123, 2.6), (145.5, 1.1), (174, 2.2), (199.3, 2.8))], job="Cable tie 1.8 mm round the main bundle.", cut="whole")
    lc = union(*[sweep(helix(R_MAIN + .16, .42, 4, -.84, a0), circle(.17, 6)) for a0 in (0,)], ball(.42, 10).translate([R_MAIN + .3, .1, .2]), along(spline([(R_MAIN + .3, 0, .2), (R_MAIN + 1.0, .6, .9), (R_MAIN + 1.2, 1.5, 1.8)], .3), .14, 6)); add("lacing_knot", lc, "glass_cord", [pose(PM, y, a) for y, a in ((128.5, .3), (134, 2.7), (140.4, 1.0), (168, .7), (181, 3.6), (187.5, 1.9), (194, .2))], job="Lacing cord, four turns and a knot: keeps the bundle round where no tie fits between the plugs.", cut="whole")
    lt = union(sweep(helix(R_THIN + .15, .4, 4, -.8), circle(.16, 6)), ball(.38, 10).translate([R_THIN + .28, .1, .1])); add("lacing_knot_thin", lt, "glass_cord", [pose(PT, y, a) for y, a in ((262, 1.1), (269, .2), (292, 2.), (305.5, 1.4))], job="Lacing cord on the thin run to the foot.", cut="whole")
    # braided sleeve on the service loop
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]; i0 = int(np.argmin(np.abs(Q[:, 1] - 306) + 100 * (s > s[-1] * .75))); i0 = int(np.argmin(np.abs(Q[:, 1] - 325) + 100 * (Q[:, 2] < 41))); lp = Q[i0:-8]
    sl = along(lp, R_THIN + .42, 14) - along(lp[:], R_THIN + .03, 14); add("loop_sleeve", sl, "braid_black", job="Braided sleeve over the service loop: the ankle bends here all day.")
    en = lambda P_, i: on(P_[i], P_[min(i + 1, len(P_) - 1)] - P_[max(0, i - 1)]); add("loop_sleeve_end", [less(along(lp[a:b], R_THIN + .8, 20), along(lp[max(0, a - 2):b + 2], R_THIN + .43, 14)) for a, b in ((1, 8), (len(lp) - 9, len(lp) - 2))], "heatshrink", job="Shrink collar on the end of the braid, stops it from fraying.")
    # labels
    for nm, A_, y, r, tx in (("main", PM, 151.2, R_MAIN, "W1"), ("foot", PT, 299, R_THIN, "W4")):
        W = pose(A_, y, 0) if False else on(*near(A_, y), pi if nm == "main" else 0.); add(f"label_{nm}", ring(r + .04, r + .24, -4.5, 4.5, 28), "paint_white", [W], job="Printed shrink label on the bundle."); add(f"label_{nm}_text", wrap(text(tx, 1.5, .03).transform(rz(pi / 2)[:3, :4]), r + .24), "ic_black", [W @ T(a=a) for a in (0, pi)], job="Wire number on the label.")
    # what holds it: snap clips on the spacers, a bridge between the plates, a glued saddle
    def snap(r):
        cs = CrossSection.circle(R_SPACER + 1.7, 48) - CrossSection.circle(R_SPACER + .01, 64) - poly([(0, 0), (-12, -7.5), (-12, 7.5)]); a = cs.extrude(5.6).translate([0, 0, -2.8]); a = a + copies(cyl(.85, -2.8, 2.8, n=16), [polar(R_SPACER + .85, q) for q in (pi - .72, pi + .72)])
        cr = (CrossSection.circle(r + 1.3, 40) - CrossSection.circle(r + .02, 40) - poly([(0, 0), (9, -5.5), (9, 5.5)])).extrude(6).translate([0, 0, -3]).transform(np.array([[1., 0, 0, CLIP], [0, 0, 1, 0], [0, -1, 0, 0]])); web = box(R_SPACER + 1, CLIP - r - .5, -3, 3, -1.6, 1.6) + box(R_SPACER + 1, CLIP - r - .5, -1, 1, -2.7, 2.7); return less(a + cr + web, box(CLIP - r - 1.25, CLIP - r - .45, -.95, .95, -9, 9))
    sp = G["shin_spacers"]; add("spacer_clip", snap(R_MAIN), "plastic_black", [T(-17, 88, 36, pi / 2)], job="Snap clip on the rear spacer: carries the bundle 12 mm off the bar."); add("spacer_clip_thin", snap(R_THIN), "plastic_black", [T(-17, 238, 30, -pi / 2)], job="Snap clip on the spacer behind the second motor: turns the thin run in between the plates.")
    xe = G["shin_x"][0]; za, zb_ = G["shin_plates"][0], G["shin_plates"][1]
    jaw = lambda z0, z1: poly([(xe - 2.2, z0 - 1.3), (xe + 4.6, z0 - 1.1), (xe + 5., z0 - .6), (xe + 4.6, z0), (xe, z0), (xe, z1), (xe + 4.6, z1), (xe + 5., z1 + .6), (xe + 4.6, z1 + 1.1), (xe - 2.2, z1 + 1.3)])
    br = (jaw(*za) + jaw(*zb_) + rect(1.6, 42).translate([xe - .8, 30])).extrude(10).translate([0, 0, -5]).transform(np.array([[1., 0, 0, 0], [0, 0, -1, 161], [0, 1, 0, 0]]))
    br = union(br, [box(xe - 3.6, xe - .2, y, y + 1.3, 7.2, 52.8, c=.3) for y in (156, 164.7)], [box(xe - 3.4, xe - .2, 156.5, 165.5, z - .6, z + .6) for z in (14.5, 23., 37., 45.5)], [cyl(2.6, xe - 3.4, xe, n=24).transform(on((0, 161, z), (1, 0, 0))[:3, :4]) for z in (18.75, 41.25)], less(box(X_SPINE - .4, xe - 1, 156.5, 165.5, 26.2, 33.8, c=.3), cyl(R_MAIN + .03, -9, 9, n=32).transform(on((X_SPINE, 161, 30), (0, 1, 0))[:3, :4])))
    br = less(br, box(X_SPINE - 1, xe - 1.2, 159.9, 162.1, 26, 27.1), box(X_SPINE - 1, xe - 1.2, 159.9, 162.1, 32.9, 34), box(xe - 2.15, xe - 1.2, 159.9, 162.1, 26, 34), copies(cyl(1.25, -60, 60, n=16), [on((0, 161, z), (1, 0, 0)) for z in (18.75, 41.25)]))
    ax, bx = X_SPINE - R_MAIN - .05, xe - 1.95; add("bridge_tie", strap(rect(bx - ax, 6.0, .5), 1.8, .6, -(bx - ax) / 2, 0, pi), "plastic_black", [XZ((ax + bx) / 2, 161, 30)], job="Cable tie through the bridge: pulls the bundle into its cradle.", cut="whole")
    add("harness_bridge", br, "plastic_black", job="Bridge snapped on the rear edges of both shin plates: holds the bundle in the middle, clear of motors and rods.")
    hl = CrossSection.hull(rect(9.1, 1.9, .2).translate([0, -3.95]) + CrossSection.circle(R_THIN + .05, 32).translate([0, ZANC - zb0])); zl = ZANC - zb0 - R_THIN - .05
    add("anchor_tie", strap(hl, 1.6, .6, 0, zl, -pi / 2), "plastic_black", [XZ(x, y, zb0) for x, y in ANCH], job="Cable tie round the thin run and through the shin's cable anchor.", cut="whole")
    r = R_THIN + 1.0; ps = ring(r, r + .6, -3, 3, 40) - box(-r - 1, 0, -9, 0, -9, 9); zs = PCL[2] - 36.2; tab = box(-r - .6, -r, -zs - 2.8, .4, -3, 3); hole = cyl(1.35, -9, 9, n=20).transform(on((-r, -zs, 0), (1, 0, 0))[:3, :4]); M_ = np.array([[1., 0, 0, PCL[0]], [0, 0, -1, PCL[1]], [0, 1, 0, PCL[2]], [0, 0, 0, 1]])
    add("p_clip", less(union(ps, tab, box(-r - .1, -r + .6, -.6, .5, -3, 3)), hole, cyl(r, -9, 9, n=40)), "steel_stainless", [M_], job="P-clip under a screw of the bumper clamp: holds the thin run off the plate.") ; add("p_clip_sleeve", ring(1.27, 2.4, 0, SLV, c=.15), "alu_turned", [on((-9.6, PCL[1], 36.2), (1, 0, 0))], job="Distance sleeve 5 mm: holds the P-clip off the clamp so the bundle runs straight on to the anchors."); add("p_clip_cushion", ring(R_THIN + .02, r, -3.4, 3.4, 32), "rubber_black", [M_], job="Rubber lining of the P-clip.")
    add("thin_tie", tt, "plastic_black", [pose(PT, 276, .5), pose(PT, 310, 2.)], job="Cable tie 1.6 mm round the thin run.", cut="whole")


# ------------------------------------------------------------ guard in front
GT = 2.0; WR = .8; Y_PART = 213.6                # wall of a printed PA12 shell; rubber washer; the two shells part between the second window and the third pair of screws
def smooth(y, P): q = spline([(a, b, 0) for a, b in P], .5); return np.interp(y, q[:, 0], q[:, 1])
def guard_form(d, y0=88., y1=348.):
    """the guard's outer form shrunk by d: a bow that stands furthest forward over the motors, goes in below them like a shin and opens again over the ankle; its sides reach back past both plate edges"""
    R = []; n = 26; th = np.linspace(0, pi, 2 * n + 1); sg = lambda v, e: np.sign(v) * np.abs(v) ** e
    for y in np.linspace(y0, y1, 66):
        W = smooth(y, [(80, 27.6), (120, 28.4), (165, 28.6), (215, 27.4), (262, 26.5), (305, 26.4), (350, 27.4)]) - d; N = smooth(y, [(80, 31.2), (115, 33.6), (158, 35.4), (205, 33.8), (260, 30.8), (310, 29.9), (350, 30.8)]) - d; k = 2 / smooth(y, [(80, 3.4), (150, 3.0), (215, 3.6), (260, 4.4), (350, 4.4)]); xs = 15.0
        R.append([(5.0, y, 30 + W)] + [(xs + (N - xs) * sg(sin(t), k), y, 30 + W * sg(cos(t), k)) for t in th] + [(5.0, y, 30 - W)])
    return loft(R)
def guard(S):
    g = G["shin_cover"]; gp = "shin_guard"; xf = g["x"]; u0 = G["centre_z"] - g["z"][0]; seat = xf + WR + GT
    def add(n, b, m, pl=None, **k): S.add(n, b, m, pl, turns="knee", group=gp, explode=(1, 0, 0), layer=k.pop("layer", 4), **k)
    FR = np.array([[0, 0, 1., 0], [0, 1., 0, 0], [1., 0, 0, 30], [0, 0, 0, 1]]); J = m3.JoinType.Round                                                      # front view: across is z, down is y, drawn on x
    edge = [(x, y) for y, x, _ in spline([(y, x, 0) for y, x in ((84, 20.5), (100, 19.2), (118, 18.0), (134, 17.4), (190, 17.4), (208, 18.6), (228, 21.0), (250, 20.0), (269, 18.6), (288, 20.0), (306, 21.0), (326, 18.8), (350, 19.4))], 2.)]
    kept = poly(edge + [(70, 350), (70, 84)]) ^ rect(140, 247.5).translate([0, 218.2]); kept = kept.offset(-7, J, 2, 48).offset(7, J, 2, 48); side = rect(160, 300).translate([-10, 218]) - kept - rect(60, 300).translate([62, 218]) + union_cs([CrossSection.circle(5.0, 48).translate(p) for p in G["shin_spacers"] if p[0] > 0 and p[1] > 200])
    win = [poly([(-15.8 * q, m["c"][1] - 17.5), (15.8 * q, m["c"][1] - 17.5), (15.0 * q, m["c"][1] + 17.5), (-15.0 * q, m["c"][1] + 17.5)]).offset(-7, J).offset(7, J, 2, 40) for q, m in zip((1., .98), G["ankle_motors"])]
    lou = [poly([(-w, y + 1.6), (w, y - 1.6), (w, y + 1.4), (-w, y + 4.6)]).offset(-1.2, J).offset(1.2, J, 2, 16) for w, y in ((11.5, 233), (11.2, 242), (10.4, 251), (9.2, 260), (7.6, 269), (5.6, 278))]
    top = poly([(-40, 80), (40, 80)] + [(u, 95.5 + 6.5 * (1 - (u / 29) ** 2)) for u in np.linspace(29, -29, 41)]); bot = poly([(-29, 341 - 9.5 * (1 - 1.0))] + [(u, 341 - 9.5 * (1 - (u / 29) ** 2)) for u in np.linspace(-29, 29, 41)] + [(40, 352), (-40, 352)])
    snap = rect(4.2, 2.0, .5).translate([23.2, Y_PART - 2.7]); kp = [(0, 294), (0, 314)]
    pl = [on((xf, y, z), (1, 0, 0)) for y in g["y"] for z in g["z"]]
    def cutters(e):
        """everything that opens the shell, grown by e: outer and inner skins are cut a little wider, which breaks the edges"""
        o = lambda c: c.offset(e, J, 2, 24) if e else c
        return [o(side).extrude(90).translate([0, 0, -15]), move(o(union_cs(win + lou + [top, bot, rect(80, .5).translate([0, Y_PART])])).extrude(60), FR), move(o(union_cs([CrossSection.circle(1.6, 20).translate(q) for q in kp])).extrude(60), FR), o(snap).extrude(90).translate([0, 0, -15])] + [p @ T(z=WR + GT) for p in ()]
    dep = [(0, .16, .42), (.16, .42, .16), (.42, GT - .3, 0.), (GT - .3, GT, .3)]; F = {d: guard_form(d) for d in {q for a, b, _ in dep for q in (a, b)}}
    sh = union([less(F[a], F[b], *cutters(e)) for a, b, e in dep])
    wells = less(union([move(cyl(4.7, WR, 14, n=48), p) for p in pl]) ^ F[.42], *cutters(0.)); ribs = less(union([box(18, 40, 224, 330, z - .8, z + .8) for z in (16.5, 43.5)], [box(18, 40, y - .8, y + .8, 16.5, 43.5) for y in (161, 224, 286)]) ^ less(F[GT - .3], guard_form(GT + 2.2)), *cutters(1.0))
    tongue = less(less(guard_form(GT + .03), guard_form(GT + 1.2)) ^ box(5, 50, Y_PART - 4.4, Y_PART + 4, -10, 70), side.offset(1.2, J).extrude(90).translate([0, 0, -15]), *[move(q.offset(.6, J).extrude(60), FR) for q in win], *[move(cyl(5.2, 0, 14), p) for p in pl])
    hook = less(F[.42], guard_form(GT + .4)) ^ snap.offset(-.18, J).extrude(90).translate([0, 0, -15])
    bore = [move(cyl(3.15, WR + GT, 20, n=40) + cyl(1.4, -1, 9, n=20), p) for p in pl] + [cyl(m["r"] + .4, 0, 60, *m["c"], n=160) for m in G["ankle_motors"]] + [move(rev([(0, 3.4), (3.15, 3.4), (3.9, 20), (0, 20)], 40), p @ T(z=WR + GT)) for p in ()]
    low = box(0, 60, Y_PART, 360, -20, 80); a = less(union(sh, wells, ribs), low, *bore); b = less(union(union(sh, wells, ribs) ^ low, tongue, hook), *bore); keep = lambda q: max(q.decompose(), key=lambda v: v.volume())
    add("guard_upper", keep(a), "plastic_shell", job="Upper shell of the shin guard, printed, 2 mm: wraps both plate edges in front of the ankle motors, two windows let their heat out."); add("guard_lower", keep(b), "plastic_shell", job="Lower shell of the shin guard: slides its tongue under the upper one, snaps in on both sides, louvres let air through.", layer=5)
    add("guard_rubber_washer", washer(2.6, 6.0, WR), "rubber_black", pl, job="Rubber washer between guard and plate edge: stops rattle and lets the print grow with heat."); add("guard_washer", washer(2.7, 6.0, .5), "steel_stainless", [p @ T(z=WR + GT) for p in pl], job="Steel washer under the screw head, so the print is not crushed.")
    add("guard_screw", cap_screw("M2.5", 8.), "steel_black_oxide", [p @ T(z=WR + GT + .5, a=hand(i, 41)) for i, p in enumerate(pl)], job="M2.5 x 8 at the bottom of its well: holds the guard on the front edge of the shin plate.", cut="whole")
    fm = less(guard_form(GT + .02), guard_form(GT + 3.4), *[move(cyl(5.4, 0, 14), p) for p in pl]); add("guard_foam", [fm ^ box(20, 50, a_, b_, 18.2, 41.8, r=2) for a_, b_ in ((216.5, 222.8), (320, 329))], "foam_grey", job="Foam strip glued in the guard: damps its drumming.")
    kc = rect(15, 34, 6).translate([0, 304]); kn = less(union([less(guard_form(-h), F[0]) ^ move(kc.offset(-i, J).extrude(60), FR) for h, i in ((1.0, 0.), (1.5, .35), (1.8, .8))]), *[box(20, 50, y - .7, y + .7, 0, 60) ^ less(guard_form(-3), guard_form(-.9)) for y in np.arange(292, 318, 4.0)])
    pin = union([move(cyl(1.55, 24.5, 32, n=20), FR @ T(u, v)) ^ F[0] for u, v in kp] + [move(rev([(0, 0), (1.3, 0), (2.3, 1.5), (2.3, 1.9), (0, 1.9)], 24), FR @ T(u, v, smooth(v, [(80, 31.2), (115, 33.6), (158, 35.4), (205, 33.8), (260, 30.8), (310, 29.9), (350, 30.8)]) - GT - 1.95)) for u, v in kp]); add("guard_knock_pad", union(kn, pin), "rubber_black", job="Rubber pad pulled through two holes of the guard: takes the knock when the robot kneels.", layer=6)


# ------------------------------------------------------------ bumper behind
def bumper(S):
    gp = "calf_bumper"; sp = [p for p in G["shin_spacers"] if p[0] < 0 and p[1] > 200]; zz = (23.8, 36.2); xs = sp[0][0]; hy = 8.6; xb = -29.0; pl = [T(xs, y, z) for _, y in sp for z in zz]
    def add(n, b, m, p=None, **k): S.add(n, b, m, p, turns="knee", group=gp, explode=(-1, 0, 0), layer=k.pop("layer", 3), **k)
    h = 3.2
    bk = less(box(xb - xs, -.2, -hy, hy, -h, h, c=.4), cyl(R_SPACER + .01, -9, 9, n=64), *[cyl(1.25, 0, 20, n=16).transform(on((-9.6, s * 6.8, 0), (1, 0, 0))[:3, :4]) for s in (-1, 1)], cyl(1.5, -9, 1, n=16).transform(on((xb - xs + .0, 0, 0), (-1, 0, 0))[:3, :4]).translate([0, 0, 0]))
    cp = less(box(.2, 7.4, -hy, hy, -h, h, c=.5), cyl(R_SPACER + .01, -9, 9, n=64), *[cyl(1.4, -9, 20, n=16).transform(on((0, s * 6.8, 0), (1, 0, 0))[:3, :4]) for s in (-1, 1)])
    add("bumper_block", bk, "alu_machined", pl, job="Clamp block on the rear spacer: carries the calf bumper."); add("bumper_cap", cp, "alu_machined", pl, job="Front half of the clamp round the spacer.")
    scr = [p @ on((7.4, s * 6.8, 0), (1, 0, 0), hand(2 * i + (s > 0), 36)) for i, p in enumerate(pl) for s in (-1, 1) if (i, s) != (1, 1)]; add("bumper_cap_screw", cap_screw("M2.5", 14.), "steel_black_oxide", scr, job="M2.5 x 14: closes the clamp on the spacer.", cut="whole")
    add("p_clip_screw", cap_screw("M2.5", 14. + SLV + .6, grip=SLV), "steel_black_oxide", [pl[1] @ on((7.4 + SLV + .6, 6.8, 0), (1, 0, 0), .4)], job="M2.5 x 20: closes the clamp and holds the P-clip with its sleeve.", cut="whole")
    ya, yb = sp[0][1] - 9, sp[1][1] + 9; ym = (ya + yb) / 2; M = np.array([[0, 0, -1., xb], [0, 1, 0, ym], [1, 0, 0, 30.], [0, 0, 0, 1]]); loc = [(z - 30, y - ym) for _, y in sp for z in zz]
    c = rect(38, yb - ya, 5) - rect(12, 38, 4)
    for u, v in loc: c = c - CrossSection.circle(1.6, 20).translate([u, v])
    add("bumper_plate", less(slab(c, 0, 2.0, .3), copies(rev([(0, .3), (1.6, .3), (2.75, 1.45), (2.75, 3), (0, 3)], 28), [T(u, v) for u, v in loc])), "alu_anodised_black", [M], job="Back plate of the calf bumper, 2 mm, screwed on the four clamp blocks.")
    add("bumper_plate_screw", csk_screw("M3", 9.), "steel_stainless", [M @ T(u, v, 2.0, hand(i, 37)) for i, (u, v) in enumerate(loc)], job="M3 x 9 flat head: holds the plate on its clamp block.", cut="whole")
    cs = rect(36, yb - ya - 4, 6) - CrossSection.circle(3.4, 24).translate(loc[0]) - CrossSection.circle(3.4, 24).translate(loc[1]) - CrossSection.circle(3.4, 24).translate(loc[2]) - CrossSection.circle(3.4, 24).translate(loc[3])
    pd = less(slab(cs, 2.0, 11.0, 1.8, 4), *[box(-30, 30, v - 1.2, v + 1.2, 7.6, 12) for v in np.arange(-32, 33, 8.0)], slab(rect(10, 36, 3), 1, 6)); add("bumper_pad", pd, "rubber_grey", [M], job="Moulded rubber pad: the calf hits it when the robot kneels or falls back; ribs let it give 3 mm.")


def build(S, L):
    m1, m2 = G["ankle_motors"]; W = [T(*m1["c"], m1["body"][1]), T(*m2["c"], m2["body"][0]) @ rx(pi)]
    motor(S, W); crank(S, W); rods(S); harness(S); guard(S); bumper(S)
