"""Motor housing and rear cover: the skin of the machine. Barrel, bulkhead, bearing boss, cover, plate, vent, seals, marks.
The turned shape follows cad/parts.py motor_housing() and rear_cover() size by size; what is added here is relief, seats' undercuts, marks and the small parts that close, seal and name the machine."""
from kit import *

N = 240                      # facets round the big diameters; 24 teeth and 12 webs divide it
K = 1 / cos(pi / N)          # a bore is drawn round its circle, not in it, so a round part of the same size goes in without a cut
MARK, FILL = 0.06, 0.05      # laser mark: depth of the burnt groove, thickness of the pale oxide in it (assumed)
GROOVE = dict(w=0.9, d=0.32, pitch=1.75, z=(L.z_bh1 + 1.4, L.z_st1 - 1.14))                       # cooling grooves: 0.9 end mill on the fourth axis, 1.05 mm of wall stays under them
KEY = dict(r=0.51, l=11.0)     # groove for the stator core builder's 1 x 10 pin; 0.86 mm of wall is left there, so nothing is cut outside within 4 mm of angle 0
POCKET = 0.30                # depth of the shallow outside pockets: 1.07 mm of wall stays
U = L.R / 40                 # places on the cover and the marks shrink with the machine
RIB = dict(n=6, t=1.2, r1=L.rri - 4.4, z1=min(L.z_bh1 + 4.8, L.z_rot0 + 1.6), a0=rad(10))        # six ribs behind the bulkhead; the rotor's cone starts 1.8 mm above them, its balance ring 1.2 mm outside
CORD = dict(d=0.8, w=0.85, deep=0.62, z=1.72)                                   # cover seal cord and its groove
RIM, DOME = L.R - 1.32, L.c["dome_r"]                                            # spigot radius and dome of the cover, as in cad/parts.py
def _plate():
    """data plate on the cover's lower half: 30 x 13.4, or as much of it as lies between dome and rim"""
    for k in np.arange(1., .5, -.02):
        y1 = sqrt((RIM - 1.7) ** 2 - (15 * k) ** 2)
        if y1 - 13.4 * k > DOME + 1.: return dict(w=30. * k, h=13.4 * k, t=.3, y=y1 - 6.7 * k, k=float(k))
PLATE = _plate()
VENT = (21.0, 0.0)           # cad/parts.py vent()
GND = (27.6 * U, rad(207)); GND_D = .4                                               # ground screw on the cover: radius, angle, depth of the milled seat
SKIN = 0.02                  # bare seats: the anodise is masked off there; drawn as a thin inlay flush with the wall
RUB = 0.012                  # rubbed edges: the black is worn through
EDGE = 0.35                  # chamfer on the barrel's ends
def on_board(name, default):
    """middle of a part of the board as it was last built, so that port and pad follow it; default: where it stands today"""
    f = OUT / "board" / "manifest.json"; r_ = [r for r in json.loads(f.read_text())["parts"] if r["kind"] == name] if f.exists() else []
    if not r_: return default
    V = np.load(f.parent / r_[0]["mesh"])["V"]; M = np.array(r_[0]["places"][0]).reshape(4, 4); V = V @ M[:3, :3].T + M[:3, 3]; return tuple(float(x) for x in ((V.min(0) + V.max(0)) / 2)[:2])
SERVICE = dict(zip("xy", on_board("debug_header", (5.0 * U, -19.7 * U)))) | dict(w=8.2, h=5.4)          # port in the cover over the board's debug header
def _port_fits():
    q = SERVICE; c = [(q["x"] + i * (q["w"] / 2 + .9), q["y"] + j * (q["h"] / 2 + .9)) for i in (-1, 1) for j in (-1, 1)]; ribs_ = [rad(15 + 30 * i) for i in range(12)]
    near = min(abs((math.atan2(y, x) - p + pi) % (2 * pi) - pi) for x, y in c for p in L.plug_angles)
    return min(math.hypot(x, y) for x, y in c) > DOME and max(math.hypot(x, y) for x, y in c) < RIM - 2.6 and near < rad(35)
PORT_OK = _port_fits()
FILM = 0.07                  # polyimide film with its glue, inside the cover
AL = 2.70e-3                 # g/mm3, EN AW-6082-T6 (the colour key alu_anodised_black carries the density of 7075)
from lay import DESIGN
_j = lambda n: json.loads((pathlib.Path(DESIGN) / n).read_text()) if (pathlib.Path(DESIGN) / n).exists() else {}
KNEE, SPEC, HEAD = _j("knee.json"), _j("spec.json"), _j("headline.json").get("numbers", {})
GEAR, VOLTS, TORQUE = KNEE["gear"]["ratio"], SPEC["bus_V"], round(SPEC["peak_torque_Nm"]); SERIAL = "0007"
NAME = f'{KNEE["name"].split()[-1].upper()}-{TORQUE}'; CODE = f"{NAME} {SERIAL}"      # KNEE-140


# ------------------------------------------------------------ helpers
def back(x, y, z, spin=0.):
    """place for a thing drawn flat and read from behind the machine: its x runs to +x, its y up (to -y), its z out of the cover"""
    return T(x, y, z) @ rx(pi) @ rz(spin)
def bend(s, r, low=False):
    """bend flat writing (read from outside) round a circle of radius r in its own plane; low: at the bottom of the circle, still read from left to right"""
    s = s.refine_to_length(.5); k = -1 if low else 1
    def f(v): v = np.asarray(v); q = v[:, 0] / r; p = r + k * v[:, 1]; return np.stack([p * np.sin(q), k * p * np.cos(q), v[:, 2]], 1)
    return s.warp_batch(f)
def slot2(l, w): return rect(l, w, w / 2 - 1e-3, 8)
def skin(cs, deep, r, over=.4):
    """cutter from a flat outline, wrapped on radius r: takes `deep` off the outside"""
    return wrap(cs.extrude(deep + over).translate([0, 0, -deep]), r)
def datamatrix(s):
    """ECC 200 symbol, 16 x 16 modules, 12 data words, as a boolean matrix (row 0 on top). Checked with a reader: dense/sub/motor_housing.py --code"""
    d = []; i = 0
    while i < len(s):
        if s[i:i + 2].isdigit() and len(s[i:i + 2]) == 2: d.append(130 + int(s[i:i + 2])); i += 2
        else: d.append(ord(s[i]) + 1); i += 1
    if len(d) > 12: raise ValueError("too long for 16 x 16")
    if len(d) < 12: d.append(129)
    while len(d) < 12: q = 129 + (149 * (len(d) + 1)) % 253 + 1; d.append(q if q <= 254 else q - 254)
    ex, lg = [0] * 512, [0] * 256; x = 1
    for i in range(255): ex[i] = x; lg[x] = i; x <<= 1; x ^= 301 if x & 256 else 0
    for i in range(255, 512): ex[i] = ex[i - 255]
    mul = lambda a, b: ex[lg[a] + lg[b]] if a and b else 0; g = [1]
    for k in range(1, 13): h = g + [0]; h = [a ^ b for a, b in zip(h, [0] + [mul(c, ex[k]) for c in g])]; g = h
    r = [0] * 12
    for c in d: q = c ^ r[0]; r = [a ^ mul(q, b) for a, b in zip(r[1:] + [0], g[1:])]
    w = d + r; n = 14; A_ = -np.ones((n, n), int)
    def mod(rw, c, ch, bit):
        if rw < 0: rw += n; c += 4 - (n + 4) % 8
        if c < 0: c += n; rw += 4 - (n + 4) % 8
        A_[rw, c] = w[ch] >> (8 - bit) & 1
    def utah(rw, c, ch):
        for b, (dr, dc) in enumerate(((-2, -2), (-2, -1), (-1, -2), (-1, -1), (-1, 0), (0, -2), (0, -1), (0, 0)), 1): mod(rw + dr, c + dc, ch, b)
    def corner(cells, ch):
        for b, (rw, c) in enumerate(cells, 1): mod(rw % n, c % n, ch, b)
    ch = 0; rw, c = 4, 0
    while rw < n or c < n:
        if rw == n and c == 0: corner([(n - 1, 0), (n - 1, 1), (n - 1, 2), (0, n - 2), (0, n - 1), (1, n - 1), (2, n - 1), (3, n - 1)], ch); ch += 1
        if rw == n - 2 and c == 0 and n % 4: corner([(n - 3, 0), (n - 2, 0), (n - 1, 0), (0, n - 4), (0, n - 3), (0, n - 2), (0, n - 1), (1, n - 1)], ch); ch += 1
        if rw == n - 2 and c == 0 and n % 8 == 4: corner([(n - 3, 0), (n - 2, 0), (n - 1, 0), (0, n - 2), (0, n - 1), (1, n - 1), (2, n - 1), (3, n - 1)], ch); ch += 1
        if rw == n + 4 and c == 2 and n % 8 == 0: corner([(n - 1, 0), (n - 1, n - 1), (0, n - 3), (0, n - 2), (0, n - 1), (1, n - 3), (1, n - 2), (1, n - 1)], ch); ch += 1
        while True:
            if rw < n and c >= 0 and A_[rw, c] < 0: utah(rw, c, ch); ch += 1
            rw -= 2; c += 2
            if not (rw >= 0 and c < n): break
        rw += 1; c += 3
        while True:
            if rw >= 0 and c < n and A_[rw, c] < 0: utah(rw, c, ch); ch += 1
            rw += 2; c -= 2
            if not (rw < n and c >= 0): break
        rw += 3; c += 1
    if A_[n - 1, n - 1] < 0: A_[n - 1, n - 1] = A_[n - 2, n - 2] = 1; A_[n - 1, n - 2] = A_[n - 2, n - 1] = 0
    M = np.zeros((16, 16), bool); M[1:15, 1:15] = A_ > 0; M[:, 0] = True; M[15, :] = True; M[0, :] = [i % 2 == 0 for i in range(16)]; M[:, 15] = [i % 2 == 1 for i in range(16)]; return M


def modules(s, u):
    M = datamatrix(s); return CrossSection.batch_boolean([rect(u + .004, u + .004).translate([(i - 7.5) * u, (7.5 - k) * u]) for k in range(16) for i in range(16) if M[k, i]], m3.OpType.Add)


class Marks:
    """laser marks and paint: every one is a pocket in the body and a thin fill in the pocket"""
    def __init__(s): s.cut, s.fill = [], []
    def flat(s, cs_solid, place, name, material="engraving", job="", deep=MARK, thick=FILL, **k):
        """cs_solid(depth) gives the drawing standing on z = 0; place has z out of the surface"""
        s.cut.append(move(cs_solid(deep + .3), place @ T(z=-deep))); s.fill.append((name, move(cs_solid(thick), place @ T(z=-deep)), material, job, k))
    def round(s, cs_solid, r, a, z, name, material="engraving", job="", deep=MARK, thick=FILL, **k):
        for h, out in ((deep + .3, 0), (thick, 1)):
            q = move(wrap(cs_solid(h), r - deep), T(z=z, a=a))
            if out: s.fill.append((name, q, material, job, k))
            else: s.cut.append(q)
    def put(s, S, **kw):
        for name, q, mat, job, k in s.fill: S.add(name, q, mat, job=job, **{**kw, **k})


# ------------------------------------------------------------ the housing
def housing(L, marks):
    c = L.c; R = L.R; sk = R - 1.3; bo = L.rbD + c["boss_wall"]; led = L.r_sp_i + 1.25; z0 = L.z_cov0; b0, b1 = L.z_bh0, L.z_bh1; lip = L.rbD - 1.0; zf = L.z_brB1 - 0.3; rc = L.rbD + 1.3
    u = .12                                                                    # undercut at the foot of a ground or bored seat, so the corner of the part that sits there stays free
    out = [(sk * K + .25, z0), (R - EDGE, z0), (R, z0 + EDGE), (R, L.z_joint - EDGE), (R - EDGE, L.z_joint)]
    bore = [(L.rso * K + .18, L.z_joint), (L.rso * K, L.z_joint - .5), (L.rso * K, L.z_st0 + .55), (L.rso * K + u, L.z_st0 + .4), (L.rso * K + u, L.z_st0), (led * K, L.z_st0), (led * K, b1 + .15), (led * K - .15, b1)]              # 0.15: the tool's nose; the winding's lacing lies in this corner
    boss = [(bo + 1.6, b1), (bo + .5, b1 + .45), (bo, b1 + 1.6), (bo, zf - .25), (bo - .25, zf), (L.rbD * K + .3, zf), (L.rbD * K, zf - .35), (L.rbD * K, L.z_spr0 + .4), (L.rbD * K + u, L.z_spr0 + .3), (L.rbD * K + u, L.z_spr0),
            (lip + .15, L.z_spr0), (lip, L.z_spr0 - .15), (lip, L.z_brA1 + .15), (lip + .15, L.z_brA1), (L.rbD * K + u, L.z_brA1), (L.rbD * K + u, L.z_brA1 - .3), (L.rbD * K, L.z_brA1 - .4), (L.rbD * K, L.z_brA0 + .2), (L.rbD * K + .2, L.z_brA0),
            (rc, L.z_brA0), (rc, b0 + .2), (rc + .2, b0), (R - .9, b0), (R - .9, L.z_cov1 + 3.6), (sk * K, L.z_cov1 + 3.2), (sk * K, z0 + .25)]
    b = rev(out + bore + boss, N); add = []; t = []
    add += [cyl(2.6, L.z_pcb1, b0 + .01, *pol(L.r_board_screw, a)) for a in A["board_screws"]]
    r1, zt = RIB["r1"], RIB["z1"]; rm_ = (bo + r1) / 2 - .6
    for a in around(RIB["n"], RIB["a0"]):                                      # six ribs from the boss out over the plate, under the rotor's cone, and a low ring that ties them
        p = poly([(bo - .3, b1 - .2), (r1, b1 - .2), (r1, b1 + .5), (r1 - 1.2, b1 + 1.1), (rm_ + 1.6, zt - .9), (bo + 2., zt), (bo + .5, zt + 1.4), (bo - .3, zt + 1.7)]).extrude(RIB["t"]).translate([0, 0, -RIB["t"] / 2]); add.append(move(p, T(a=a) @ rx(pi / 2)))
    add.append(rev([(rm_ - .7, b1 - .1), (rm_ + .7, b1 - .1), (rm_ + .45, b1 + .4), (rm_ + .4, b1 + 2.3), (rm_ + .25, b1 + 2.45), (rm_ - .25, b1 + 2.45), (rm_ - .4, b1 + 2.3), (rm_ - .45, b1 + .4)], N))
    b = union([b] + add)
    t += [cyl(1.35, L.z_pcb1 - 1, b1 + .1, *pol(L.r_board_screw, a), n=24) for a in A["board_screws"]]        # reamed for the brass inserts
    for q in ("joint", "cover"):                                               # flush countersunk holes for the radial screws; the ten of the joint belong to gear_housing
        z = L.z_joint - .95 - SCREW["M2"]["cd"] / 2 if q == "joint" else L.z_cov1 + 1.6; s = SCREW["M2"]
        h = rev([(0, .5), (s["cd"] / 2 + .05, .5), (s["cd"] / 2 + .05, -.12), (s["clear"] / 2, -s["ch"] - .02), (s["clear"] / 2, -4), (0, -4)], 36); t += [move(h, radial(R - .06, a, z)) for a in A[q]]
    t += [box(L.R * .855 - 1.5, L.R * .855 + 1.5, -3, 3, b0 - 1, b1 + 1, r=.8).rotate([0, 0, deg(a)]) for a in A["motor_leads"]]
    w = L.flex_w / 2 / L.rso + .006; t.append(sector(L.rso - 1, L.rso + L.flex_d, L.lead_groove - w, L.lead_groove + w, L.z_pcb0 - .8, L.z_joint + 1))
    t.append(box(L.r_board_i - .2, L.r_board_i + 4.2, -2.2, 2.2, b0 - .3, b0 + .9, r=.4))                    # over the motor's encoder chip
    w = L.me["bus_plug"]["wide_mm"] + .8
    t += [move(box(R - 5.5, R + 3.5, -w / 2, w / 2, z0 - 1, L.z_pcb0 + .3), T(a=a)) for a in A["plugs"]]
    t += [move(box(R - 1, R + 1, -4, 4, L.z_joint - .5, L.z_joint + .5), T(a=a)) for a in (0., pi)]          # pry notches
    t += [move(box(lip - 1, L.rbD - .1, -1.25, 1.25, L.z_brA1 - .1, L.z_spr0 + .1), T(a=a)) for a in around(3, rad(30))]      # extraction slots: a hooked puller reaches the outer rings through the lip
    t += [cyl(1.1, b0 - 1, b1 + 1, *pol(R_FILL, a), n=28) for a in FILLERS]
    t.append(cyl(KEY["r"], L.z_st1 - KEY["l"], L.z_joint + 1, L.rso, 0, n=32))                                # half-round groove for the stator's locking pin, open to the front; the other half is in tooth 1
    t.append(rev([(0, b0 - 1), (1.007, b0 - 1), (1.007, b1 - .15), (1.157, b1), (1.157, b1 + 1), (0, b1 + 1)], 28).translate([*pol(*GLAND), 0]))
    b = less(b, t); t = []
    bs = L.rbD * K; zs = dict(                                                 # masked seats: name: (region, why it is bare)
        bare_stator_bore=(ring(L.rso - 1, L.rso * K + SKIN, L.z_st0 + .56, L.z_joint - .5, N), "stator bore 77.25 H7, bare: the shrink fit and the gear housing's spigot need the true size"),
        bare_stator_ledge=(ring(led - .2, L.rso + .5, L.z_st0 - SKIN, L.z_st0 + .1, N), "ledge the stator lands on, bare so that it sits flat"),
        bare_bearing_seat_rear=(ring(bs - 1, bs + SKIN, L.z_brA0 + .2, L.z_brA1 - .4, N), "seat 15 H6 of the rear rotor bearing, bare"),
        bare_bearing_seat_front=(ring(bs - 1, bs + SKIN, L.z_spr0 + .4, zf - .35, N), "seat 15 H6 of the front rotor bearing, bare: the outer ring slides here under the spring"),
        bare_joint_face=(ring(L.rso, R + 1, L.z_joint - SKIN, L.z_joint + .1, N), "joint face to the gear housing, bare: metal on metal passes heat and earth"),
        bare_cover_seat=(ring(sk - 1, sk * K + SKIN, z0 + .25, L.z_cov1 + 3.2, N), "bore for the cover's spigot, bare: the cover's earth path"),
        bare_heat_face=(sector(L.r_board_i + 6.2, min(30.9 * U, L.r_board_screw - 2.9), rad(5), rad(175), b0 - .1, b0 + SKIN), "face under the heat pad, bare: the board's heat enters the housing here"))
    seats = [(n, b ^ q, why) for n, (q, why) in zs.items()]; b = less(b, [q for q, _ in zs.values()])
    # outside
    z0g, z1g = GROOVE["z"]; n = int((z1g - z0g) / GROOVE["pitch"]) + 1
    for a0, a1 in GROUPS:
        l = (a1 - a0) * R; am = (a0 + a1) / 2
        for i in range(n):
            s = slab(slot2(l - (1.6 if i % 2 else 0), GROOVE["w"]), -GROOVE["d"], .3) ^ poly([(-l / 2, .4), (-l / 2 - .01, 0), (-l / 2 + 2.2, -GROOVE["d"]), (l / 2 - 2.2, -GROOVE["d"]), (l / 2 + .01, 0), (l / 2, .4)]).extrude(4).transform(np.array([[1., 0, 0, 0], [0, 0, 1, -2], [0, 1, 0, 0]]))
            t.append(move(wrap(s, R), T(z=z0g + i * GROOVE["pitch"], a=am)))
    for a0, a1, za, zb in POCKETS:                                              # the cutter walked inwards: a second pass 0.02 deeper leaves its edge on the floor
        t.append(move(skin(rect((a1 - a0) * R - 4.4, zb - za - 4.4, 1.5), POCKET + .015, R), T(z=(za + zb) / 2, a=(a0 + a1) / 2))); t.append(move(skin(rect((a1 - a0) * R, zb - za, 1.5), POCKET, R), T(z=(za + zb) / 2, a=(a0 + a1) / 2)))
    for z in (L.z_bh0 + .3, L.z_st1 + .2): t.append(ring(R - .06, R + 1, z, z + .12, N))                    # scribed lines: where the bulkhead and the end of the stator lie
    return less(b, t + marks.cut), seats
def rubs(b, L):
    """where the machine has stood on a bench and been held, the outermost edge is worn bright: six thin lines, 0.15 mm wide in the middle, that run out to nothing"""
    R = L.R; g = np.random.default_rng(7); out = []
    for z, a, w in ((L.z_cov0 + EDGE, 88, 26), (L.z_cov0 + EDGE, 41, 11), (L.z_cov0 + EDGE, 137, 15), (L.z_cov0 + EDGE, 332, 9), (L.z_joint - EDGE, 78, 17), (L.z_joint - EDGE, 214, 12)):
        t = np.linspace(-.5, .5, int(w * 3) + 1); q = rad(a) + rad(w) * t; k = np.clip(1 - (2 * t) ** 2, .0004, 1) ** .7 * np.interp(t, np.linspace(-.5, .5, 9), g.uniform(.55, 1.1, 9)); out.append(sweep(np.stack([(R + .035) * np.cos(q), (R + .035) * np.sin(q), np.full(len(q), z + (-.035 if z < 20 else .035))], 1), circle(.095, 10), up=(0, 0, 1), scale=np.maximum(k, .05)))
    r_ = [max((b ^ q).decompose(), key=lambda v: v.volume()) for q in out]; return r_, less(b, r_)


LEADS = "WUV"                # phase of the leads at 54, 90 and 126 degrees, as the winding lays them
GLAND = (34.2 * L.R / 40, rad(328))                                             # one hole for the six hair wires of the three thermistors (asked for by the winding): clear bore 1.3 mm
def pol(r, a): return r * cos(a), r * sin(a)
D = lambda *v: tuple(rad(x) for x in v)
R_FILL = 33.2 * U; FILLERS = D(200, 340)                                                           # potting ports through the bulkhead, clear of the gap pad's half
GROUPS = [D(20, 76), D(104, 160), D(200, 236)]                                  # cooling grooves, from, to
PZ = (L.z_bh1 + 2.0, L.z_st1 - 2.14); PM = sum(PZ) / 2; POCKETS = [(*D(296, 344), *PZ), (*D(164, 196), *PZ), (*D(80, 100), *PZ), (*D(244, 288), PZ[0] + 1.2, PZ[1])]         # shallow pockets: name, serial, arrow, lightening


# ------------------------------------------------------------ the cover
def cover(L, marks):
    c = L.c; sk = L.R - 1.32; z0, z1 = L.z_cov0, L.z_cov1; t = c["cover_t"]; rd = c["dome_r"]; co = CORD
    b = rev([(0, 0), (rd - 3.2, 0), (rd - 2.8, .1), (rd, z0), (sk - .2, z0), (sk, z0 + .2), (sk, co["z"] - co["w"] / 2), (sk - co["deep"], co["z"] - co["w"] / 2), (sk - co["deep"], co["z"] + co["w"] / 2), (sk, co["z"] + co["w"] / 2), (sk, z1 + 2.7), (sk - .3, z1 + 3.),
             (sk - 1.45, z1 + 3.), (sk - 1.6, z1 + 2.85), (sk - 1.6, z1 + .3), (sk - 1.9, z1), (rd - .3, z1), (rd - 3.3, t), (0, t)], N)
    add = []; cut = []
    w = L.me["bus_plug"]["wide_mm"] + 1.; wa = math.asin((w - .5) / 2 / L.R)
    for a in around(12, rad(15)):                                              # stiffening ribs inside, from the dome to the rim
        if min(abs((a - p + pi) % (2 * pi) - pi) for p in A["plugs"]) > rad(18): add.append(move(box(rd - 3, sk - 1.2, -.45, .45, z1 - .3, z1 + .8, c=.12), T(a=a)))
    add.append(ring(rd - 1, rd + .2, z1 - .4, z1 + .8, N, c=.12))
    add += [move(box(sk - 2.3, sk - 1., -2.6, 2.6, z1 - .1, z1 + 2.95, r=.3), T(a=a)) for a in A["cover"]]                 # pads that give the radial screws two more turns of thread
    b = union([b] + add)
    cut += [move(box(sk - 4.5, sk + 4.5, -w / 2, w / 2, z1, z1 + 10), T(a=a)) for a in A["plugs"]]
    b = less(b, cut); cut = []
    b = union([b] + [sector(sk - .5, L.R - .02, a - wa, a + wa, z0, z1) for a in A["plugs"]])
    q = union(cyl(.8, -5, .5, n=24), csk_screw("M2", 3).scale([1.012, 1.012, 1]), cyl(1.13, -1.42, .5, n=24)); cut += [move(q, M) for M in cover_screws()]             # tapped by the screw's own shape, so the turns stand in each other
    # vent: seven holes under the grille, a seat for it
    cut += [cyl(4.05, z0 - 1, z0 + .3, *VENT, n=48)] + [cyl(.42, z0 - 1, z1 + 1, VENT[0] + r * cos(q), VENT[1] + r * sin(q), n=16) for r, m in ((0, 1), (1.4, 6)) for q in around(m)]
    x, y = pol(*GND); cut += [cyl(2.9, z0 - 1, z0 + GND_D, x, y, n=48), move(box(0, 9.8, -1.4, 1.4, -GND_D, 1, r=.4), back(x, y, z0, rad(150))), cyl(1.6, z0, z1 + .1, x, y, n=36)]
    cut += [cyl(.51, 0, 3, x, y, n=24) for x, y in rivet_places()]
    q = SERVICE; cut += [] if not PORT_OK else [slab(rect(q["w"], q["h"], 1.4), z0 - 1, z1 + 2).translate([q["x"], q["y"], 0]), slab(rect(q["w"] + 1.7, q["h"] + 1.7, 2.2), z0 - 1, z0 + .3).translate([q["x"], q["y"], 0])]
    cut += [rev([(0, -.1), (.55, -.1), (.35, .1), (.18, .3), (0, .36)], 24)]                                               # centre drill mark of the lathe
    b = less(b, cut); x, y = pol(*GND)
    zs = dict(bare_ground_spot=(cyl(2.88, z0 + GND_D - .1, z0 + GND_D + SKIN, x, y, n=48), "milled spot under the ground lug, bare: the bond needs clean metal"), bare_cover_spigot=(ring(sk - SKIN, sk + 1, z1 + .4, z1 + 2.7, N), "outside of the cover's spigot, bare: closes the earth path to the barrel"))
    seats = [(n, b ^ q, why) for n, (q, why) in zs.items()]; return less(b, [q for q, _ in zs.values()] + marks.cut), seats
def cover_screws(): return [radial(L.R - .06, a, L.z_cov1 + 1.6) @ rz(hand(i, 41)) for i, a in enumerate(A["cover"])]          # each at the angle the hand left it
def rivet_places(): return [(sx * (PLATE["w"] / 2 - 1.3), PLATE["y"] + sy * (PLATE["h"] / 2 - 1.3)) for sx in (-1, 1) for sy in (-1, 1)]


def build(S, L):
    R = L.R; z0, z1, b0, b1 = L.z_cov0, L.z_cov1, L.z_bh0, L.z_bh1; B = (0, 0, -1)
    # ---- marks on the barrel
    m = Marks(); say = lambda s, h, **k: (lambda d: text(s, h, d, **k)); R1 = R - POCKET; j = "names the machine; burnt pale into the black anodise by laser"
    def left(q, x0, y0): return q.translate([x0 - q.bounding_box()[0], y0, 0])
    half = rad(24) * R; x0 = -half + 2.9; u = .32; hn = 2.8 * U
    while x0 + text(NAME, hn, 1).bounding_box()[3] * 2 + 3 + 16 * u > half - 1: hn -= .1                      # the code stands 3 mm clear of the last figure
    for nm, st, h, y, why in (("engraving_name", NAME, hn, 4.2, j), ("engraving_serial", "SERIAL " + SERIAL, 1.7 * U, .4, "says which machine this is"), ("engraving_supply", f"{VOLTS} V DC", 1.7 * U, -2.3, "says what feeds it"), ("engraving_drawing", "DRG 03  MOTOR HOUSING", 1.15 * U, -5., "drawing number, sheet 3 of 28")):
        m.round(lambda d, st=st, h=h, y=y: left(text(st, h, d), x0, y * U), R1, rad(320), PM, nm, job=why)
    xc = x0 + text(NAME, hn, 1).bounding_box()[3] * 2 + 3 + 8 * u; code = modules(CODE, u); m.round(lambda d: code.extrude(d).translate([xc, 2.6 * U, 0]), R1, rad(320), PM, "engraving_code", job=f"square code that reads {CODE}, for the shop's scanner")
    for a, st in ((180, "180"), (90, "90"), (270, "270")): m.round(say(st, 1.9), R1, rad(a), PM + (5.1 if a == 270 else 3.6) * U, "engraving_datum_" + st, job="angle of the housing, for turning the stator's leads to their windows")
    m.round(say("EN AW-6082-T6", 1.25), R1, rad(180), PM - 5.3 * U, "engraving_alloy", job="says what the barrel is made of")
    m.round(say("-".join(LEADS), 1.9 * U), R1, rad(90), PM - 1.3 * U, "engraving_phase_order", job="order of the phase leads behind this spot, seen with rising angle")
    m.round(say("M2 x 3  T6  0.33 N\u00b7m", 1.15), R, rad(90), z1 + 4.5, "engraving_screw_note", job="size, key and torque of the six cover screws, from build.json")
    tk = union([box(-.07, .07, -(.95 if i % 9 == 0 else .65 if i % 3 == 0 else .45), 0, 0, 1).translate([R * rad(10 * i), 0, 0]) for i in range(1, 36) if all(abs((10 * i - g_ + 180) % 360 - 180) > 6.5 for g_ in (0, 180))])
    m.round(lambda d: tk.scale([1, 1, d]), R, 0, L.z_joint - EDGE - .06, "engraving_degree_scale", job="mark every ten degrees round the joint, for setting stator and gear housing to each other")
    for a, st in zip(A["motor_leads"], LEADS): m.flat(say(st, 1.5), back(*pol((L.r_board + R - 1.1) / 2, a), b0), "engraving_phase", job=f"phase {st} comes through this window")
    arrow = CrossSection.batch_boolean([rect(9, .55).translate([-1.2, 0]), poly([(2.8, -1.4), (6, 0), (2.8, 1.4)])], m3.OpType.Add)
    m.round(lambda d: arrow.scale([.8, .8]).extrude(d), R1, rad(266), PM - .4, "engraving_arrow", job="turning sense: the way the output turns when the controller counts up")
    m.round(say("+", 2.6), R1, rad(275), PM - .4, "engraving_plus", job="plus sign of the turning sense")
    hs, seats = housing(L, m); worn, hs = rubs(hs, L)
    S.add("motor_housing", hs, "alu_anodised_black", job="barrel, bulkhead and rotor bearing boss in one piece of EN AW-6082-T6: holds stator and both rotor bearings on one axis and carries the heat out", mass=hs.volume() * AL)
    m.put(S, explode=(0, 0, 1), group="marks", cut="yes")
    for n, q, why in seats: S.add(n, q, "alu_turned" if "face" not in n else "alu_machined", job=why)
    S.add("rubbed_edge", worn, "alu_machined", job="edge worn bright where the machine is stood down and held")
    # ---- bulkhead: inserts, bushes, glands, dam, plugs
    ins = rev([(1.0, 0), (1.2, 0), (1.35, .15), (1.35, .55), (1.22, .6), (1.22, .85), (1.35, .9), (1.35, 1.5), (1.2, b1 - L.z_pcb1), (1.12, b1 - L.z_pcb1), (1.0, b1 - L.z_pcb1 - .12)], 24)
    S.add("board_insert", ins, "brass", [polar(L.r_board_screw, a, L.z_pcb1) for a in A["board_screws"]], job="M2 brass thread insert pressed into the board boss, so the board can come off many times", cut="yes", note="assumed")
    rl = L.R * .855; e = 1.25 / 34 * rl
    near_ = [move(cyl(2.7, 0, b0, *pol(L.r_board_screw, b_ - a), n=48), T(-rl)) for a in A["motor_leads"] for b_ in A["board_screws"] if abs(b_ - a) * rl < 8]             # room for the board bosses
    bush = union(box(-1.45, 1.45, -2.95, 2.95, b0 - .05, b1, r=.75), box(-1.9, 1.9, -3.4, 3.4, b0 - .38, b0, r=1.1, c=.1)) - union([rev([(0, b0 - 1), (.83, b0 - 1), (.83, b0 - .33), (.68, b0 - .18), (.68, b1 - .25), (.93, b1), (.93, b1 + 1), (0, b1 + 1)], 24).translate([0, s * e, 0]) for s in (-1, 1)] + near_)
    S.add("lead_bush", bush, "lcp", [polar(rl, a) for a in A["motor_leads"]], job="moulded bush: keeps the enamel of the phase leads off the edge of the bulkhead")
    rd_ = L.rsi - .065; zd = L.z_rot0 - .49; dam = rev([(rd_ - .85, b1), (rd_, b1), (rd_, zd - .2), (rd_ - .15, zd), (rd_ - .5, zd), (rd_ - .6, b1 + .6), (rd_ - .85, b1 + .5)], N)
    S.add("potting_dam", dam, "lcp", job="ring glued to the bulkhead: keeps the winding's resin out of the room where the rotor turns", note="assumed")
    plug = rev([(0, b0 + .1), (1.0, b0 + .1), (1.1, b0 + .2), (1.1, b1 - .1), (1.0, b1), (0, b1)], 28)
    S.add("potting_plug", plug, "alu_machined", [T(*pol(R_FILL, a)) for a in FILLERS], job="blind plug in the port through which the winding was potted", note="assumed")
    S.add("stator_glue_ring", ring(L.rso + .01, L.rso * K + .11, L.z_st0 + .01, L.z_st0 + .39, N) - sector(L.rso - 1, L.rso + 1, L.lead_groove - .045, L.lead_groove + .045, L.z_st0 - 1, L.z_st0 + 1), "threadlock_green", job="Loctite 648 squeezed into the undercut under the stator: with the shrink fit it stops the stack from turning")
    w = L.flex_w / 2 / L.rso - .002; S.add("flex_cover_strip", sector(L.rso + .005, L.rso + .045, L.lead_groove - w, L.lead_groove + w, b1 + .3, L.z_st1 - .1), "kapton", job="film strip over the gauge flex in its groove, so the stator's edge cannot rub it")
    S.add("dam_glue", rev([(rd_ - 1.2, b1), (rd_ - .85, b1), (rd_ - .85, b1 + .42), (rd_ - .95, b1 + .2)], N), "glue", job="bead of adhesive that holds and seals the potting dam", note="assumed")
    gd = rev([(.8, b0 - .3), (1.5, b0 - .3), (1.6, b0 - .2), (1.6, b0), (1.0, b0), (1.0, b1 - .15), (1.13, b1 - .02), (1.13, b1), (.85, b1), (.65, b1 - .2), (.65, b0 - .15)], 28) - box(0, 3, -.85, .85, b0 - 1, b0 + .02)                   # mouth toward the rim: the wires leave this way
    S.add("sensor_gland", gd, "lcp", [polar(*GLAND)], job="smooth bush, 1.3 mm clear: the six hair wires of the three thermistors pass the bulkhead here", note="assumed")
    # ---- cover
    c = Marks()
    c.flat(lambda d: bend(text(f"DRG 27  REAR COVER  {SERIAL}", 1.3, d), 9.8, low=True), back(0, 0, 0), "cover_drawing_mark", job="drawing number of the cover and the serial number of its machine", explode=B)
    for a, s in zip(A["plugs"], ("J1", "J2")): x, y = pol(28.5 * U, a); c.flat(say(s, 2.2), back(x, y, z0), "plug_mark", job="names the bus plug beside it", explode=B)
    gs = CrossSection.batch_boolean([rect(.18, 1.1).translate([0, .75])] + [rect(w_, .18).translate([0, y_]) for w_, y_ in ((1.6, .2), (1.05, -.22), (.5, -.64))], m3.OpType.Add); c.flat(lambda d: gs.extrude(d), back(*pol(33.6 * U, rad(199)), z0), "ground_symbol", job="protective earth sign beside the ground screw", explode=B)
    cv = cover(L, c); cv, seats = cv; S.add("rear_cover", cv, "alu_anodised_black", mass=cv.volume() * AL, job="closes the board in; spigot in the barrel, six radial screws", explode=B, layer=5)
    c.put(S, layer=5, group="marks")
    for n, q, why in seats: S.add(n, q, "alu_machined", job=why, explode=B, layer=5)
    pc = cover_screws(); scr = csk_screw("M2", 3)
    S.add("cover_screw", scr, "steel_black_oxide", pc, job="M2 x 3 ISO 14581, T6: holds the cover, 0.33 N m", cut="whole", explode=B, layer=6)
    gl = rev([(0, -3.3), (.5, -3.28), (.79, -3.16), (.79, -2.7), (0, -2.7)], 24) - scr
    S.add("cover_screw_locker", gl, "threadlock_blue", pc, job="thread locker pushed ahead of the cover screw, set in the end of its hole", cut="whole", explode=B, layer=6)
    tp = move(rev([(0, -.75), (.95, -.75), (1.05, .02), (.8, .16), (.4, .22), (0, .23)], 28), pc[-2]) - move(scr, pc[-2]); S.add("tamper_paint", tp, "paint_green", job="drop of lacquer in one screw's socket: the cover has not been opened since the last test", cut="whole", explode=B, layer=6)
    # cord in two runs, broken by the plug windows
    wp = L.me["bus_plug"]["wide_mm"] + 1.; wa = math.asin(wp / 2 / (R - 1.3)) + .012; p1, p2 = A["plugs"]; rm = R - 1.32 - CORD["deep"] / 2 + .005
    def cord(a0, a1): t = np.linspace(a0, a1, max(8, int((a1 - a0) * 90))); return sweep(np.stack([rm * np.cos(t), rm * np.sin(t), np.full(len(t), CORD["z"])], 1), [(.4 * cos(q), CORD["deep"] / 2 * sin(q) * .98) for q in around(12)], up=(0, 0, 1))
    S.add("cover_cord", [cord(p2 + wa, p1 - wa + 2 * pi), cord(p1 + wa, p2 - wa)], "viton_brown", job="0.8 mm seal cord in the spigot's groove, squeezed by the barrel", explode=B, layer=5)
    # vent
    x, y = VENT; hx = [(0, 0)] + [(r * cos(q), r * sin(q)) for r, n in ((1.05, 6), (2.1, 12)) for q in around(n)]
    gr = rev([(0, -.32), (2.6, -.3), (3.3, -.1), (3.98, -.1), (3.98, .1), (3.2, .1), (2.5, -.1), (0, -.12)], 48) - union([cyl(.32, -2, 2, *q, n=12) for q in hx])
    S.add("vent_grille", gr, "steel_stainless", [T(x, y, z0 + .2)], job="pressed grille: keeps fingers and mud off the vent membrane", explode=B, layer=7, note="assumed")
    S.add("vent_membrane", cyl(3.5, z1 + .06, z1 + .3, x, y, n=48), "plastic_white", job="ePTFE membrane: lets the air breathe as it warms and keeps water out", explode=B, layer=4)
    S.add("vent_adhesive", ring(2.2, 3.5, z1, z1 + .06, 48).translate([x, y, 0]), "rubber_grey", job="adhesive ring that holds the membrane on the cover", explode=B, layer=4)
    # data plate
    d = Marks(); P = PLATE; pf = back(0, P["y"], z0); pl = pf @ T(z=P["t"]); black = dict(material="plastic_black", explode=B, layer=8)
    body = slab(rect(P["w"], P["h"], .8), 0, P["t"], .04)
    k_ = P["k"]; sec = HEAD.get("hold_safe_s", {}).get("value"); mass = HEAD.get("mass_g", {}).get("value")          # read, never typed; a design without its headline.json shows no seconds and no mass
    if sec is None or mass is None: print("motor_housing: left out the seconds and the mass on the data plate, this design has no headline.json")
    rows = [(NAME, 2.3, "bold"), (f"PEAK {TORQUE} N·m" + (f", {sec:.0f} s" if sec else ""), 1.25, "medium")] + ([(f"MASS {mass:.0f} g", 1.25, "medium")] if mass else []) + [(f"RATIO {GEAR:.2f} : 1", 1.25, "medium"), (f"SUPPLY {VOLTS} V DC", 1.25, "medium"), ("SERIAL " + SERIAL, 1.25, "medium")]
    rows = [(s, h * k_, (4.4 if i == 0 else 2.1 - 1.8 * (i - 1)) * k_, wt) for i, (s, h, wt) in enumerate(rows)]
    for s, h, yy, wt in rows:
        q = text(s, h, 1, weight=wt); xo = -P["w"] / 2 + 2.6 * k_ - q.bounding_box()[0]; d.flat(lambda dd, s=s, h=h, wt=wt, xo=xo, yy=yy: text(s, h, dd, weight=wt).translate([xo, yy, 0]), pl, "plate_text", job="etched line of the data plate: values of the design, nothing here has been measured", deep=.05, thick=.045, **black)
    cells = modules(CODE, .36 * k_)
    d.flat(lambda dd: cells.extrude(dd).translate([9.6 * k_, -.2, 0]), pl, "plate_code", job=f"square code that reads {CODE}", deep=.05, thick=.045, **black)
    S.add("data_plate", less(move(body, pf), d.cut + [cyl(.51, -1, 3, *q, n=24) for q in rivet_places()]), "label_plate", job="etched plate: type, design torque, mass, serial and code", explode=B, layer=8); d.put(S, group="marks")
    rv = rev([(0, -.62), (.45, -.55), (.8, -.3), (.8, 0), (.5, 0), (.5, z1 - z0 + P["t"]), (.72, z1 - z0 + P["t"] + .02), (.6, z1 - z0 + P["t"] + .3), (0, z1 - z0 + P["t"] + .36)], 24)
    S.add("plate_rivet", rv, "alu_machined", [T(*q, z0 - P["t"]) for q in rivet_places()], job="1 mm rivet that holds the data plate", cut="whole", explode=B, layer=9)
    # hot surface mark
    h = 8.4; tri = lambda k: poly([(k * h * .5 * cos(q) * 1.1547, k * h * .5 * sin(q) * 1.1547) for q in (pi / 2, pi / 2 + 2 * pi / 3, pi / 2 + 4 * pi / 3)]).offset(.35, m3.JoinType.Round); wave = lambda x: sweep(spline([(x, -1.1, 0), (x + .28, -.5, 0), (x - .28, .3, 0), (x, .95, 0)], .15), rect(.36, .06).to_polygons()[0], up=(1, 0, 0))
    sym = union([tri(1).extrude(.03) - tri(.8).extrude(1).translate([0, 0, -.1]), box(-1.9, 1.9, -1.75, -1.4, 0, .03)] + [wave(x).translate([0, 0, .0]) ^ box(-5, 5, -5, 5, 0, .03) for x in (-1.1, 0, 1.1)])
    ph = back(*pol(27.2 * U, rad(177)), z0); S.add("hot_mark_ground", move(tri(1).extrude(.04), ph), "torque_stripe", job="yellow ground of the hot surface mark", explode=B, layer=6)
    S.add("hot_mark_sign", move(sym, ph @ T(z=.04)), "plastic_black", job="hot surface sign: after hard work the housing burns fingers", explode=B, layer=6)
    # plug windows
    pw = L.me["bus_plug"]; w, hh = pw["wide_mm"], pw["high_mm"]; xg = sqrt(R**2 - (w / 2 + .4)**2) - .25
    gk = box(xg - 1.8, xg, -w / 2 - .38, w / 2 + .38, z1 + .02, L.z_pcb0 + .28) - box(xg - 3, xg + 1, -w / 2, w / 2, L.z_pcb0 - hh, L.z_pcb0) - box(xg - 3, L.r_board + .15, -20, 20, L.z_pcb0 - .1, L.z_pcb0 + 1)
    S.add("plug_gasket", gk, "rubber_grey", [T(a=a) for a in A["plugs"]], job="closed-cell silicone frame: closes the gap round the plug", explode=(0, -1, 0), layer=2)
    q = rect(18.4, 9.3, 1.1).translate([0, 3.9]) - rect(16.5, 20, .3).translate([0, -2.45]); q = q ^ rect(40, 7.9).translate([0, 4.95 + z0 + .05 - 1.05])
    S.add("plug_bezel", wrap(slab(q, 0, .26, .06), R + .01), "plastic_black", [T(a=a) for a in A["plugs"]], job="thin moulded frame round the plug window: the plug's shell slides on it and not on the anodise", explode=(0, -1, 0), layer=3, note="assumed")
    # ground screw
    x, y = pol(*GND); gz = z0 + GND_D
    lug = ring(1.1, 2.7, 0, .4, 48) + box(2.3, 6.6, -1.2, 1.2, 0, .4, r=.3) - cyl(.5, -1, 1, 5.4, 0, n=20)
    S.add("ground_lug", move(lug, back(x, y, gz, rad(150)) ), "copper_tinned", job="solder lug: the ground wire to the thigh ends here, so housing and leg stand at one potential", explode=B, layer=7)
    star = (ring(1.1, 1.75, 0, .25, 48) + union([move(box(1.6, 2.25, -.18, .18, 0, .22), T(a=a) @ rx(.5)) for a in around(12)])) ^ cyl(3, 0, .3, n=24)
    S.add("ground_star_washer", move(star, back(x, y, gz - .4)), "steel_spring", job="toothed washer: bites through the anodise and keeps the bond", explode=B, layer=8)
    S.add("ground_screw", move(button_screw("M2", 4), back(x, y, gz - .7)), "steel_stainless", job="M2 x 4 button head: ground point of the housing", cut="whole", explode=B, layer=9)
    gs_ = move(button_screw("M2", 4), back(x, y, gz - .7)); nt = rev([(.82, gz + .3), (1.12, gz), (1.6, gz), (1.6, z1), (2.3, z1), (2.3, z1 + 1.5), (2.1, z1 + 1.7), (1.12, z1 + 1.7), (.82, z1 + 1.4)], 36).translate([x, y, 0]) - gs_; S.add("ground_clinch_nut", nt, "steel_stainless", job="M2 clinch nut pressed into the cover from inside: gives the ground screw its thread", explode=B, layer=4)

    c2 = CrossSection; rv_ = rivet_places()
    # ---- inside of the cover: film in the bays between the ribs, foam under the tall parts
    ang = [a for a in around(12, rad(15)) if min(abs((a - p + pi) % (2 * pi) - pi) for p in A["plugs"]) > rad(18)]; sk = R - 1.32; q = SERVICE; r0 = c2.circle(sk - 2.5, 160) - c2.circle(L.c["dome_r"] + .45, 96)
    no = [rect(RIM - 14, .9 + .5).translate([15.5 + (RIM - 14) / 2, 0]).rotate(deg(a)) for a in ang] + [c2.circle(3.85, 32).translate(VENT), c2.circle(2.6, 32).translate(pol(*GND))] + ([rect(q["w"] + 1., q["h"] + 1., 1.6).translate([q["x"], q["y"]])] if PORT_OK else []) + [c2.circle(.95, 20).translate(p) for p in rv_]
    fl = (r0 - c2.batch_boolean(no, m3.OpType.Add)).offset(-.45, m3.JoinType.Round).offset(.45, m3.JoinType.Round)
    films = [f.extrude(FILM).translate([0, 0, z1]) for f in fl.decompose() if f.area() > 4] + [cyl(12.35, L.c["cover_t"], L.c["cover_t"] + FILM, n=96)]
    S.add("insulation_film", films, "kapton", job="polyimide film glued into the cover: a loose strand on the board cannot reach the metal", explode=B, layer=3)
    over = union([cv] + films + [move(rv, T(*p, z0 - P["t"])) for p in rv_]); t0 = z1 - .4
    rf = 32.4 * L.r_board / 36.6; ix, iy = on_board("inductor_core", (28. * U, -8.9 * U)); foam = [sector(rf, rf + 1.9, rad(62), rad(83.5), t0, L.z_pcb0 - 2.53), sector(rf, rf + 1.9, rad(96.5), rad(118), t0, L.z_pcb0 - 2.53), box(ix - 2.1, ix + 2.1, iy - 2.1, iy + 2.1, t0, L.z_pcb0 - 2.42, r=.4)]
    S.add("foam_pad", [max((f - over).decompose(), key=lambda q: q.volume()) for f in foam], "foam_grey", job="soft foam: holds the tall capacitors and the coil still when the leg lands", explode=B, layer=2, note="assumed")
    # ---- numbers the fitter wrote with a paint pen, so that cover and barrel of one machine stay together
    rm_ = (L.rbD + L.c["boss_wall"] + RIB["r1"]) / 2 - .6; pen = union([sweep(np.pad(spline(q, .25), ((0, 0), (0, 1))), circle(.17, 8), up=(0, 0, 1)).scale([1, 1, .4]) for q in ([(-.9, 1.6), (-1.7, .9), (-1.75, -.7), (-.9, -1.5), (-.1, -.6), (-.15, .9), (-.95, 1.55)], [(.5, 1.35), (1.3, 1.45), (2.1, 1.3)], [(2.05, 1.3), (1.5, .1), (1.2, -1.6)])])
    for p, l_ in ((T(*pol(26.5 * U, rad(30)), z1 + FILM + .065, rad(118)), 3), (T(*pol((rm_ + .5 + RIB["r1"]) / 2, rad(220)), b1 + .065, rad(130)), 0)): S.add("fitter_number", pen, "paint_white", [p], job="number 07 in paint pen: cover and barrel of one machine stay together on the bench", explode=B, layer=l_, note="assumed")
    # ---- service port over the debug header
    w, h = q["w"], q["h"]; ps = back(q["x"], q["y"], z0)
    sp = union(slab(rect(w + 1.5, h + 1.5, 2.1), -.3, .1, .1), slab(rect(w - .08, h - .08, 1.36), -.82, -.25), slab(rect(w + .55, h + .55, 1.6), -1.25, -.8, .12), slab(rect(w - .3, h - .3, 1.3), -1.5, -1.1, .15), text("SERVICE", 1.1, .22).translate([0, .1, 0])) - slab(rect(w - 1.7, h - 1.7, .8), -3, -.35) - cyl(.8, -.12, 1, 0, h / 2 + 1.1, n=20)
    if not PORT_OK: print("motor_housing: left out the service port, no room over the board's header")
    else: S.add("service_plug", move(sp, ps), "rubber_grey", job="silicone blind plug: closes the port over the board's debug header, comes out with a finger nail", explode=B, layer=7, note="assumed")
    near = [move(p["body"], M) for p in S.parts if p["kind"] in ("bare_cover_seat", "bare_cover_spigot", "cover_cord", "plug_gasket") for M in p["places"]]
    # ---- sealant: the V between cover and barrel, and the ends of the cord
    wa = math.asin(wp / 2 / (R - 1.3)) + .02; bead = rev([(sk - .24, z0 + .06), (sk + .3, z0 + .03), (sk + .3, z0 + .26), (sk - .05, z0 + .28)], N) - hs - cv - union(near)
    S.add("cover_sealant", [bead ^ sector(30, 41, p2 + wa, p1 - wa + 2 * pi, 0, 3), bead ^ sector(30, 41, p1 + wa, p2 - wa, 0, 3)], "rubber_black", job="bead of neutral silicone in the ring between cover and barrel, wiped flush", explode=B, layer=5)
    dab = []
    for i, (a, sg) in enumerate(((p2 + wa, 1), (p1 - wa, -1), (p1 + wa, 1), (p2 - wa, -1))): dab.append((ball(.42 + .04 * i, 20).scale([.72, 1.3, .95]).transform(polar(sk - .3, a - sg * .012, CORD["z"])[:3, :4]) - hs - cv - union(near)))
    S.add("cord_end_dab", [max(q.decompose(), key=lambda v: v.volume()) for q in dab if not q.is_empty()], "rubber_black", job="dab of silicone that seals the end of the cord against the plug's gasket", explode=B, layer=5)
    # ---- magnet warning beside the vent, ground symbol, inspector's dots
    h = 8.4; bow = (c2.circle(1.35, 40) - c2.circle(.6, 32)) ^ rect(4, 2).translate([0, -1.]); leg = [rect(.75, 1.3).translate([x, .65]) for x in (-.975, .975)]; tip = [rect(1.0, .13).translate([x, .82]) for x in (-.975, .975)]
    mg = c2.batch_boolean([bow] + leg, m3.OpType.Add) - c2.batch_boolean(tip, m3.OpType.Add); arcs = c2.batch_boolean([(c2.circle(k + .09, 40) - c2.circle(k - .09, 40)) ^ rect(6, 3).translate([0, 1.62 + .15 * k]) for k in (.62, 1.05)], m3.OpType.Add).translate([0, 1.3])
    pm = back(*pol(27.2 * U, rad(-24)), z0); S.add("magnet_mark_ground", move(tri(1).extrude(.04), pm), "torque_stripe", job="yellow ground of the magnet mark", explode=B, layer=6)
    S.add("magnet_mark_sign", [move(q.extrude(.03), pm @ T(y=-.55, z=.04)) for q in (mg, arcs)] + [move((tri(1) - tri(.8)).extrude(.03), pm @ T(z=.04))], "plastic_black", job="strong magnet sign: the rotor pulls tools and chips when the motor is opened", explode=B, layer=6)
    g = np.random.default_rng(11)
    for (r_, a), mat, why in (((35.4 * U, rad(222)), "paint_green", "inspector's dot: air gap checked"), ((35.6 * U, rad(226.4)), "paint_white", "inspector's dot: insulation tested at 500 V"), ((34.9 * U, rad(231)), "torque_stripe", "inspector's dot: six screws at torque")):
        n = 8; k = .72 * (1 + g.normal(0, .06, n)); q = np.array(around(n)); S.add("inspection_dot", move(slab(poly(spline(np.stack([k * np.cos(q), k * np.sin(q)], 1), .12, close=True)), -.05, .07, .05, 2) - cv.transform(np.linalg.inv(back(*pol(r_, a), z0))[:3, :4]), back(*pol(r_, a), z0)), mat, job=why, explode=B, layer=6, note="assumed")


if __name__ == "__main__" and "--code" in sys.argv:                              # python dense/sub/motor_housing.py --code: writes the code as a picture for a reader
    from PIL import Image
    M = np.pad(datamatrix(CODE), 3); Image.fromarray(np.where(np.kron(M, np.ones((12, 12), bool)), 0, 255).astype(np.uint8)).save("mh_code.png")
