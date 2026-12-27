"""The round drive board: 48 V in, three phases out, all sensing. Everything is drawn in the REAR VIEW: u right, v up (up is the thigh, -y in the machine), h out of the board toward the cover.
Rear view angle f = minus the machine's angle. B(u, v, rot) places a rear part, F(x, y, rot) a front one (machine x, y, h toward the bulkhead)."""
import collections, functools
from kit import *
import shapely
from shapely.geometry import Point, Polygon, box as sbox, LineString, MultiPolygon
from shapely.ops import unary_union
from shapely import affinity as af

# ------------------------------------------------------------ small sizes of the board itself, mm
CU = .07                                                             # copper, 2 oz, all six layers
MASK = .02                                                           # solder mask over copper
REL = .03                                                            # how far the mask stands up where copper is under it
GAP = .16                                                            # air between two nets
OPEN = .05                                                           # mask opening beyond the pad, each side
WIRE_H = L.z_pcb0 - 4.8                                              # the thick ankle wires run level here, their middle 2.4 off the board (z 4.8): the turning target passes over them
FILM = .008                                                          # tin that has wetted a whole pad
INK = .012                                                           # legend ink
VIA_D, VIA_R = .30, .30                                              # drill, radius of the ring
WALL = .025                                                          # plating in a hole
D0 = CU + MASK + .0                                                  # copper's inner face below the mask's top
Z0, Z1 = L.z_pcb0, L.z_pcb1

def B(u, v, rot=0., h=0.): c, s = cos(rot), sin(rot); return np.array([[c, -s, 0, u], [-s, -c, 0, -v], [0, 0, -1, Z0 - h], [0, 0, 0, 1.]])
def F(x, y, rot=0., h=0.): return T(x, y, Z1 + h, rot)
OWN = abs(L.r_board - 36.6) < .05                                     # the 80 mm machine the floor plan was drawn for
RL = 34.2 * L.R / 40                                                  # circle of the phase leads, as cad/parts.py has it
RIN = 14.1                                                            # inside this radius the target disc turns 1.3 mm over the board: tracks only
def G(u, v): r = math.hypot(u, v); k = (RIN + (r - RIN) * (L.r_board - RIN) / (36.6 - RIN)) / r; return u * k, v * k          # floor plan drawn for r 36.6, drawn in for a smaller board
def P(r, f): return r * cos(f), r * sin(f)                            # polar in the view
R0 = B(0, 0)
def cs(g): return CrossSection.even_odd([np.asarray(r.coords)[:-1] for p in (g.geoms if hasattr(g, "geoms") else [g]) if p.geom_type == "Polygon" and p.area > 1e-5 for r in [p.exterior, *p.interiors]])
def ext(g, h0, h1): return cs(g).extrude(h1 - h0).translate([0, 0, h0])
def rr(x, y, w, h, r=.06, rot=0.):
    r = r if min(w, h) > .89 else 0
    g = sbox(x - w / 2 + r, y - h / 2 + r, x + w / 2 - r, y + h / 2 - r).buffer(r, 1 if r < .2 else 3) if r else sbox(x - w / 2, y - h / 2, x + w / 2, y + h / 2); return af.rotate(g, deg(rot), origin=(x, y)) if rot else g
def disc(x, y, r, n=6): return Point(x, y).buffer(r, n)
MI = dict(join_style='mitre', mitre_limit=1.6)
def arc(ri, ro, a, b, n=24): t = np.linspace(a, b, n); return Polygon([P(ro, q) for q in t] + [P(ri, q) for q in t[::-1]])
def bx(x0, x1, y0, y1, z0, z1): return Manifold.cube([x1 - x0, y1 - y0, z1 - z0]).translate([x0, y0, z0])
def cbx(x0, x1, y0, y1, z0, z1, c):
    """box with all edges broken by c, 44 triangles"""
    q = []
    for sx in (0, 1):
        for sy in (0, 1):
            for sz in (0, 1):
                X, Y, Z = (x1, x0)[sx], (y1, y0)[sy], (z1, z0)[sz]; a, b, d = (c * (1 if s else -1) for s in (sx, sy, sz)); q += [(X, Y + b, Z + d), (X + a, Y, Z + d), (X + a, Y + b, Z)]
    return Manifold.hull_points(np.array(q))
def fillet(w, l, h, x=0., y=0., rot=0., base=-MASK, flare=.0):
    """solder fillet: stands against a wall at x = 0 with height h, runs out over l with a hollow face"""
    p = [(0, base), (l, base), (l, base + .025), (l * .45, h * .22), (l * .17, h * .52), (0, h)]; n = len(p)
    R = [[(q, s * (w / 2 + (flare if s else 0)), z) for q, z in p] for s in (-1, 1)]
    return move(loft([R[1], R[0]]), T(x, y, 0, rot))
def prism_y(pts, y0, y1):
    """profile in x, h run along y"""
    m = np.eye(4); m[:3, :3] = [[1, 0, 0], [0, 0, 1], [0, 1, 0]]; q = poly(pts).extrude(y1 - y0); V = q.to_mesh(); v = np.asarray(V.vert_properties)[:, :3]; return solid(np.stack([v[:, 0], v[:, 2] + y0, v[:, 1]], 1), np.asarray(V.tri_verts)[:, ::-1])

# ------------------------------------------------------------ stroke letters, as board software draws them (grid 4 wide, 6 high)
_G = {"0": ["1 0 3 0 4 1 4 5 3 6 1 6 0 5 0 1 1 0"], "1": ["1 5 2 6 2 0", "1 0 3 0"], "2": ["0 5 1 6 3 6 4 5 4 4 0 0 4 0"], "3": ["0 6 4 6 2 4 3 4 4 3 4 1 3 0 1 0 0 1"], "4": ["3 0 3 6 0 2 4 2"], "5": ["4 6 0 6 0 3.4 3 3.4 4 2.6 4 1 3 0 1 0 0 1"], "6": ["3.6 6 2 6 0 4 0 1 1 0 3 0 4 1 4 2.4 3 3.4 1 3.4 0 2.6"], "7": ["0 6 4 6 1.4 0"], "8": ["1 3.2 0 4 0 5 1 6 3 6 4 5 4 4 3 3.2 1 3.2 0 2.4 0 1 1 0 3 0 4 1 4 2.4 3 3.2"], "9": ["0.4 0 2 0 4 2 4 5 3 6 1 6 0 5 0 3.6 1 2.6 3 2.6 4 3.4"],
      "A": ["0 0 2 6 4 0", ".7 2 3.3 2"], "B": ["0 0 0 6 3 6 4 5 4 4 3 3.2 0 3.2", "3 3.2 4 2.4 4 1 3 0 0 0"], "C": ["4 1 3 0 1 0 0 1 0 5 1 6 3 6 4 5"], "D": ["0 0 0 6 2.6 6 4 4.6 4 1.4 2.6 0 0 0"], "E": ["4 0 0 0 0 6 4 6", "0 3.2 3 3.2"], "F": ["0 0 0 6 4 6", "0 3.2 3 3.2"], "G": ["4 5 3 6 1 6 0 5 0 1 1 0 3 0 4 1 4 3 2.4 3"], "H": ["0 0 0 6", "4 0 4 6", "0 3.2 4 3.2"], "I": ["2 0 2 6"], "J": ["3 6 3 1 2 0 1 0 0 1"], "K": ["0 0 0 6", "4 6 0 2.4", "1.4 3.6 4 0"], "L": ["0 6 0 0 3.6 0"], "M": ["0 0 0 6 2 2.6 4 6 4 0"], "N": ["0 0 0 6 4 0 4 6"], "O": ["1 0 3 0 4 1 4 5 3 6 1 6 0 5 0 1 1 0"], "P": ["0 0 0 6 3 6 4 5 4 3.6 3 2.8 0 2.8"], "Q": ["1 0 3 0 4 1 4 5 3 6 1 6 0 5 0 1 1 0", "2.4 1.6 4.2 -.4"], "R": ["0 0 0 6 3 6 4 5 4 3.8 3 3 0 3", "2 3 4 0"], "S": ["0 1 1 0 3 0 4 1 4 2.2 3 3 1 3.2 0 4 0 5 1 6 3 6 4 5"], "T": ["2 0 2 6", "0 6 4 6"], "U": ["0 6 0 1 1 0 3 0 4 1 4 6"], "V": ["0 6 2 0 4 6"], "W": ["0 6 1 0 2 4 3 0 4 6"], "X": ["0 0 4 6", "0 6 4 0"], "Y": ["2 0 2 3 0 6", "2 3 4 6"], "Z": ["0 6 4 6 0 0 4 0"],
      "-": ["0.4 3 3.6 3"], "+": ["0.2 3 3.8 3", "2 1.2 2 4.8"], ".": ["1.9 0 2.1 0"], "/": ["0 -.6 4 6.6"], " ": [], ":": ["2 1.4 2 1.6", "2 4.4 2 4.6"], "_": ["0 -.6 4 -.6"]}
@functools.lru_cache(None)
def letters(s, h=.8, w=.12, res=2):
    """words as one flat shape, centred"""
    k = h / 6; x = 0; out = []
    for c in s:
        for q in _G[c]: a = [float(t) for t in q.split()]; out.append(LineString([(x + a[i] * k, a[i + 1] * k) for i in range(0, len(a), 2)]))
        x += (4 if c not in "1I.: " else 3) * k + w * 1.6
    g = unary_union(out).buffer(w / 2, res if h > .8 else 1, join_style="mitre", mitre_limit=1.3).simplify(.004 if h > .8 else .012); b = g.bounds; return af.translate(g, -(b[0] + b[2]) / 2, -h / 2)
def at(g, u, v, rot=0.): return af.translate(af.rotate(g, deg(rot), origin=(0, 0)), u, v)

# ------------------------------------------------------------ footprints: pads, room and solids of one part, built once
class Kind:
    """pads: [(x, y, w, h, net)], room: rectangle (w, h) nothing else may enter, solids: [(name, solid, material, job, options)]"""
    def __init__(s, pads, room, solids, silk=None, ref=None, thermal=()): s.pads, s.room, s.solids, s.silk, s.ref, s.thermal, s.places, s._w, s.front, s.tnet = pads, room, solids, silk, ref, thermal, [], None, 0, None

    def nets_(s, *n): s.tnet = n; return s
    def wet(s):
        """the ground the solder covers"""
        if s._w is None: q = [b.project() for n, b, *_ in s.solids if n.endswith("_solder")]; s._w = unary_union([Polygon(r) for c in q for r in c.to_polygons()]).buffer(.004, 1).simplify(.004) if q else False
        return s._w
def hexa(x, y, r): return Polygon([(x + r * cos(q), y + r * sin(q)) for q in around(6)])
def grid(x, y, w, h, p): n, m = int(w / p), int(h / p); return [(x - n * p / 2 + i * p, y - m * p / 2 + j * p) for i in range(n + 1) for j in range(m + 1)]
def chip2(name, l, w, h, t, body, job, pad=None, mark=None, glass=False):
    """two-ended part l x w x h with end caps t long. pad = (length, width, centre)"""
    pl, pw, pc = pad; c = min(.05, w * .1); ov = l / 2 - t
    S = [(name, bx(-ov, ov, -w / 2 + .02, w / 2 - .02, .02, h - .015), body, job, {})]
    S.append((name + "_ends", union([cbx(x0, x1, -w / 2, w / 2, 0, h, c) for x0, x1 in ((-l / 2, -ov), (ov, l / 2))]), "copper_tinned", f"tinned end caps of the {name.replace('_', ' ')}, what the solder wets", {}))
    out = pc + pl / 2 - l / 2; hh = min(h * .62, .55); wf = min(pw, w)
    j = [fillet(wf, out, hh, s * l / 2, 0, 0 if s > 0 else pi, flare=(pw - wf) / 2) for s in (1, -1)] + [bx(s * (pc) - pl / 2, s * (pc) + pl / 2, -pw / 2, pw / 2, -MASK, 0) ^ bx(*sorted((s * (pc - pl / 2), s * l / 2)), -pw / 2, pw / 2, -MASK, 0) for s in (1, -1)]
    S.append((name + "_solder", union(j), "solder", f"solder fillets that hold the {name.replace('_', ' ')} and carry its current", {}))
    if glass: S.append((name + "_glass", bx(-ov + .01, ov - .01, -w / 2 + .03, w / 2 - .03, h - .015, h + .005), "ic_black", "glass over the resistor film", {}))
    if mark: S.append((name + "_code", marks([mark], h + .005, w * .5, wide=2 * ov * .84), "silkscreen", f"value printed on the part: {mark}", {}))
    return Kind([(-pc, 0, pl, pw, 0), (pc, 0, pl, pw, 1)], (2 * pc + pl + .16, max(pw, w) + .16), S)

def marks(lines, h, size, dot=None, wide=99.):
    """laser mark on a package: lines of text, a pin 1 ring"""
    big = max((lambda q: q[2] - q[0])(letters(t, size, size * .1, 1).bounds) for t in lines); size *= min(1, wide / big)
    g = [at(letters(t, size, size * .1, 1), 0, (len(lines) / 2 - .5 - i) * size * 1.6) for i, t in enumerate(lines)] + ([disc(*dot[:2], dot[2], 5).difference(disc(*dot[:2], dot[2] - .05, 5))] if dot else [])
    return ext(unary_union(g), h, h + .006)

def qfn(name, a, h, n, pitch, lead, ep, job, text, pw=.28, plen=.75):
    """square no-lead package, n leads a side"""
    s = (np.arange(n) - (n - 1) / 2) * pitch; H = a / 2; body = cbx(-H, H, -H, H, .02, h, .04); ld, so, pads = [], [], []
    for k in range(4):
        q = k * pi / 2
        for i, t in enumerate(s):
            ld.append(move(bx(-H - .004, -H + lead, -t - pw * .43, -t + pw * .43, .0, .2), rz(q))); so.append(fillet(pw, .28, .17, 0, 0).transform((rz(q) @ T(-H - .004, -t, 0, pi))[:3, :4])); so.append(move(bx(-H - .004, -H + lead, -t - pw / 2, -t + pw / 2, -MASK, 0), rz(q)))
            x, y = -H - .28 + plen / 2, -t; w, d = (plen, pw) if k % 2 == 0 else (pw, plen); pads.append((x * cos(q) - y * sin(q), x * sin(q) + y * cos(q), w, d, f"{k * n + i + 1}"))
    L_ = union(ld); body = body - L_; e = ep / 2; pads.append((0, 0, ep, ep, "GND"))
    return Kind(pads, (a + .62, a + .62), [(name, body, "ic_black", job, {}), (name + "_leads", L_, "copper_tinned", f"{4 * n} lands of the {name.replace('_', ' ')} on {pitch} mm", {}), (name + "_solder", union(so + [bx(-e, e, -e, e, -MASK, .02)]), "solder", "solder on every land and under the middle pad", {}), (name + "_mark", marks(text, h, a * .12, (-H + a * .13, H - a * .13, a * .055), a * .72), "engraving", "laser mark: " + " ".join(text), {})], thermal=[(0, 0, ep * .82, ep * .82, .85)], silk=[LineString([(sx * (H + .2), sy * (H - .15)), (sx * (H + .2), sy * (H + .2)), (sx * (H - .15), sy * (H + .2))]) for sx in (1, -1) for sy in (1, -1)] + [Point(-H - .16, H + .16)])

def gull(name, bw, bl, h, n, pitch, span, lw, foot, job, text, skip=(), ep=None, th=.16, off=.08, size=None):
    """package with gull wing leads: body bw x bl, leads on both long sides (left and right), pin 1 top left"""
    X, zb = span / 2, h * .48; prof = [(X, 0), (X, th), (X - foot * .8, th), (bw / 2 + .16, zb + th / 2), (bw / 2 - .1, zb + th / 2), (bw / 2 - .1, zb - th / 2), (bw / 2 + .08, zb - th / 2), (X - foot, 0)]
    d = .1 * h; body = Manifold.hull_points(np.array([(sx * (bw / 2 - i), sy * (bl / 2 - i), z) for z, i in ((off, d), (zb - .02, 0), (zb + .02, 0), (h, d)) for sx in (-1, 1) for sy in (-1, 1)])); ld, so, pads, k = [], [], [], 0
    for side in (-1, 1):
        for i in range(n):
            y = ((n - 1) / 2 - i) * pitch * (1 if side < 0 else -1); k += 1
            if k in skip: continue
            m = rz(0) if side > 0 else rz(pi); ld.append(move(prism_y(prof, -lw / 2, lw / 2), T(0, y) @ m)); pl = foot + .45; pw = min(lw + .12, pitch - .18)
            so += [fillet(lw + .04, .3, th * .85, side * X, y, 0 if side > 0 else pi), bx(*sorted((side * (X - foot - .1), side * X)), y - lw / 2 - .02, y + lw / 2 + .02, -MASK, 0), fillet(foot * .9, (pw - lw) / 2, th * .5, side * (X - foot / 2), y + lw / 2, pi / 2), fillet(foot * .9, (pw - lw) / 2, th * .5, side * (X - foot / 2), y - lw / 2, -pi / 2)]
            pads.append((side * (X + .3 - pl / 2), y, pl, pw, f"{k}"))
    L_ = union(ld); th_ = []; tz = size or min(bw * .17, bl * .16)
    S = [(name, body - L_, "ic_black", job, {}), (name + "_leads", L_, "copper_tinned", f"tinned gull wing leads of the {name.replace('_', ' ')}", {}), (name + "_solder", union(so) - L_, "solder", "solder at every foot", {})]
    if text: tx = marks(text, h, tz, wide=bl * .8 if bw < 1.7 else bw * .74); S.append((name + "_mark", tx + ext(disc(-bw / 2 + d + bw * .1, bl / 2 - d - bw * .1, bw * .045, 4), h, h + .006), "engraving", "laser mark: " + " ".join(text), {}))
    if ep: pads.append((0, 0, *ep, "GND")); S[2] = (S[2][0], S[2][1] + bx(-ep[0] / 2, ep[0] / 2, -ep[1] / 2, ep[1] / 2, -MASK, off), *S[2][2:]); th_ = [(0, 0, ep[0] * .8, ep[1] * .8, .8)]
    return Kind(pads, (span + .75, max(bl, (n - 1) * pitch + lw) + .44), S, thermal=th_, silk=[LineString([(-bw / 2, y), (bw / 2, y)]) for y in (bl / 2 + .15, -bl / 2 - .15)] + [Point(-X, bl / 2 + .1)])

def powerpak(name, l, w, h, pitch, lw, job, text, tab):
    """5x6 or 3x3 power package. Source and gate on -x (gate is the last, at -y), drain tab on +x"""
    ys = [1.5 * pitch - i * pitch for i in range(4)]; H = l / 2; body = cbx(-H + .12, H - .12, -w / 2, w / 2, .02, h, .06); ld = [bx(-H, -H + .55, y - lw / 2, y + lw / 2, 0, .25) for y in ys] + [bx(H - .5, H, y - lw / 2, y + lw / 2, 0, .25) for y in ys] + [bx(H - tab, H - .3, -w * .42, w * .42, 0, .25)]; L_ = union(ld)
    so = [fillet(lw + .1, .32, .23, -H, y, pi) for y in ys] + [fillet(lw + .1, .3, .23, H, y) for y in ys] + [bx(-H, -H + .6, y - lw / 2, y + lw / 2, -MASK, 0) for y in ys] + [bx(H - tab, H + .3, -w * .44, w * .44, -MASK, 0)]
    pads = [(-H + .12, y, .85, lw + .2, "G" if i == 3 else "S") for i, y in enumerate(ys)] + [(H - tab / 2 + .15, 0, tab + .32, w * .9, "D")]
    return Kind(pads, (l + .75, w + .12), [(name, body - L_, "ic_black", job, {}), (name + "_leads", L_, "copper_tinned", "tinned copper frame: source and gate lands, drain tab", {}), (name + "_solder", union(so), "solder", "solder at the lands and under the drain tab, where the heat leaves", {}), (name + "_mark", at_mark(text, h, w * .13, -H + .55, -w / 2 + .45), "engraving", "laser mark: " + " ".join(text), {})], thermal=[(H - tab / 2 - .1, 0, tab * .8, w * .72, .85)]).nets_("D")
def at_mark(text, h, size, dx, dy): return ext(unary_union([at(at(letters(t, size, size * .1, 1), 0, (len(text) / 2 - .5 - i) * size * 1.6), 0, 0, pi / 2) for i, t in enumerate(text)] + [disc(dx, dy, .17, 4)]), h, h + .006)

def kinds():
    K = {}
    K["cap_0402"] = chip2("decoupling_cap_0402", 1.0, .5, .5, .25, "ceramic_tan", "100 nF X7R 0402: feeds a chip's supply pin during its fast edges", (.55, .58, .52))
    K["cap_0603"] = chip2("decoupling_cap_0603", 1.6, .8, .8, .35, "ceramic_tan", "2.2 uF X7R 0603: local store beside each chip and half bridge", (.8, .85, .85))
    K["cap_0805"] = chip2("bulk_cap_0805", 2.0, 1.25, 1.25, .45, "ceramic_tan", "10 uF 25 V X7R 0805: holds the 5 V and 12 V rails", (1.0, 1.3, 1.05))
    K["cap_1210"] = chip2("bus_capacitor", 3.2, 2.5, 2.5, .5, "ceramic_tan", "GRM32EC72A106KE05L, 10 uF 100 V 1210: feeds the bridge between two pulses", (1.15, 2.55, 1.5))
    K["res_0402"] = chip2("resistor_0402", 1.0, .5, .35, .22, "plastic_white", "0402 thick film resistor: gate, filter and pull-up values", (.55, .55, .52), glass=True)
    K["res_0603"] = chip2("resistor_0603", 1.6, .8, .45, .3, "plastic_white", "0603 resistor: bus divider and gate source bleed, 60 V across it", (.8, .85, .85), mark="1003", glass=True)
    K["bead_0603"] = chip2("ferrite_bead_0603", 1.6, .8, .8, .35, "ceramic_grey", "ferrite bead: keeps switching noise off the analog supply", (.8, .85, .85))
    K["mosfet"] = powerpak("bridge_switch", 6.15, 5.15, 1.0, 1.27, .42, "ISC016N08NM8, 80 V 1.6 mOhm: one of twelve switches that turn the battery into three phases, two in parallel", ["16N08NM8", "2614"], 4.1)
    K["brake"] = powerpak("brake_switch", 3.3, 3.3, 1.0, .65, .32, "BSZ075N08NS5, 80 V: joins the motor wires when the battery is gone, so the knee sinks and does not drop; their gate line has a processor pin of its own", ["075N08N", "2609"], 2.1)
    K["mcu"] = qfn("microcontroller", 7., .55, 12, .5, .4, 5.6, "STM32G431CBU6: runs the current loop, reads encoders and torque", ["STM32G431", "CBU6", "GH2A 614"])
    K["driver"] = qfn("gate_driver", 7., .9, 12, .5, .4, 5.1, "DRV8353RS: drives the six gates and guards them, three current amplifiers inside", ["DRV8353RS", "TI 62I", "A7KJ G4"])
    K["menc"] = qfn("motor_encoder_chip", 3., .85, 4, .5, .4, 1.6, "MA732, QFN-16: reads the magnet ring on the rotor's tail from the side, so current goes in at the right angle", ["MA732", "614"]); K["menc"].thermal = ()
    K["can"] = gull("can_transceiver", 3.9, 4.9, 1.4, 4, 1.27, 6.0, .42, .6, "TCAN3414: two wires to the rest of the robot, 3.3 V part, SOIC-8", ["TN3414", "TI 61K"])
    K["adc"] = gull("torque_chip", 4.4, 5.0, 1.1, 8, .65, 6.4, .24, .6, "ADS1220: reads the torque bridge, a signal of a few millivolts, TSSOP-16", ["ADS1220", "TI 63I"], th=.13)
    K["ind"] = gull("output_encoder_chip", 4.4, 5.0, 1.1, 8, .65, 6.4, .24, .6, "inductive position chip, TSSOP-16: feeds the coils etched round the bore and reads the half-moon on the wire tube, the knee's own angle", ["IPS2550", "616A"], th=.13, ep=(2.7, 3.0))
    K["buck"] = gull("buck_converter", 3.9, 4.9, 1.45, 4, 1.27, 6.0, .42, .6, "LM5164, 100 V 1 A buck converter, SO-8 with heat pad: makes the low rails from 48 V", ["LM5164", "TI 62J"], ep=(2.4, 3.1))
    K["sot23"] = gull("esd_guard", 1.3, 2.9, 1.0, 3, .95, 2.4, .4, .4, "PESD2CAN, SOT-23: takes static shocks off the two CAN wires", ["6P"], skip=(2, 4, 6), th=.12, size=.5)
    K["sot235"] = gull("ldo_3v3", 1.6, 2.9, 1.1, 3, .95, 2.8, .4, .45, "3.3 V linear regulator, SOT-23-5: quiet supply for controller and sensors", ["L33"], skip=(5,), th=.12, size=.5)
    K["div"] = chip2("bus_divider_0603", 1.6, .8, .45, .3, "plastic_white", "bus divider: brings 64 V down to the level at which the processor's own fast comparator trips; its timer then closes the three low switches without waiting for software, so a braking knee cannot push the bus to 80 V", (.8, .85, .85), mark="1003", glass=True)
    K["pull"] = chip2("pull_up_0402", 1.0, .5, .35, .22, "plastic_white", "pull-up on one of the gate driver's three INL inputs: a dead processor lets its pins float, and floating must mean low switches closed", (.55, .55, .52), glass=True)
    return K

# ------------------------------------------------------------ the drawing board: places parts, keeps the room, collects copper, openings, ink
class Room:
    """what is taken, kept in 2 mm cells so that asking is quick"""
    def __init__(s): s.c = collections.defaultdict(list)
    def cells(s, g): a, b, c, d = g.bounds; return [(i, j) for i in range(int((a + 60) // 2), int((c + 60) // 2) + 1) for j in range(int((b + 60) // 2), int((d + 60) // 2) + 1)]
    def append(s, g):
        shapely.prepare(g); [s.c[k].append(g) for k in s.cells(g)]
    def free(s, g):
        seen = set()
        for k in s.cells(g):
            for q in s.c.get(k, ()):
                if id(q) not in seen and q.intersects(g): return False
                seen.add(id(q))
        return True
class Side:
    def __init__(s, rear): s.rear, s.taken, s.pads, s.ink, s.vias, s.wet, s.dry, s.tin, s.hold = rear, Room(), [], [], [], [], [], set(), []
    def free(s, g): return s.taken.free(g)
class Bench:
    def __init__(b): b.K = kinds(); b.parts = []; b.rng = np.random.default_rng(3); b.rear, b.front = Side(True), Side(False); b.n = collections.Counter(); b.area = disc(0, 0, L.r_board - .35, 64).difference(disc(0, 0, L.r_board_i + .3, 32)); b.drop = collections.Counter(); b.id = 0; b.tags = []; b.fid = []; b.pours = []; b.lines = []; b.out = []; b.flines = []; b.l2 = []; b.l3 = []; b.force = []
    def put(b, kind, u, v, rot=0., ref=None, front=False, must=False, tag=True, reach=0., nets=None, quiet=False):
        """one part. reach: may slide this far to find room. nets: pad name -> net"""
        K = b.K[kind]; s = b.front if front else b.rear; tries = [(0, 0)] + [(d * cos(a), d * sin(a)) for d in np.arange(.25, reach + .01, .25) for a in around(12)]
        for du, dv in tries:
            g = af.translate(af.rotate(sbox(-K.room[0] / 2, -K.room[1] / 2, K.room[0] / 2, K.room[1] / 2), deg(rot), origin=(0, 0)), u + du, v + dv)
            if must or (b.area.contains(g) and s.free(g)): u += du; v += dv; break
        else: b.drop[kind] += not quiet; return None
        flip = (lambda g: af.scale(g, 1, -1, origin=(0, 0))) if front else (lambda g: g); b.id += 1; nm = lambda n: (nets or {}).get(n, n if n in ("GND", "VBUS") else f"{b.id}.{n}"); s.taken.append(g); big = kind in ("mosfet", "brake"); w_ = b.rng.choice((-1, 1)) * b.rng.uniform(.3, 1.5) if big else b.rng.normal() * .7; eu, ev = (b.rng.normal(size=2) * .016).clip(-.03, .03); eu, ev, er = (0, 0, 0) if kind in ("jst6", "header", "menc") else (eu, ev, rad(np.clip(w_, -1.5, 1.5) * (1 if big or K.room[0] < 4 else .4))); K.places.append(F(u + eu, -v - ev, -rot - er) if front else B(u + eu, v + ev, rot + er)); K.front += front
        for x, y, w, h, net in K.pads: q = at(flip(rr(x, y, w, h) if w > 0 else disc(x, y, -w, 5)), u, v, rot); s.pads.append((q, nm(net))); w > 0 and K.solids and s.tin.add(id(q)); s.hold.append(q)
        kind == "mosfet" and b.front.pads.append((at(sbox(K.pads[-1][0] - 2.1, -2.35, K.pads[-1][0] + 2.0, 2.35), u, v, rot), nm("D"))); w = K.wet(); w and s.wet.append(at(flip(w), u, v, rot)); b.parts.append((kind, u, v, rot, front, b.id)); K.real = getattr(K, "real", []) + [(u + eu, v + ev, rot + er)]
        for (x, y, w, h, p), net in zip(K.thermal, K.tnet or ["GND"] * 9):
            for X, Y in grid(x, y, w, h, p): VIA_D and s.vias.append((at(sbox(X - .13, Y - .13, X + .13, Y + .13), u, v, rot), nm(net), True))
        for g in K.silk or (): s.ink.append(at(flip(g.buffer(.055 if g.geom_type == 'LineString' else .17, 2)), u, v, rot))
        if ref:
            b.n[ref] += 1
            if tag: b.tags.append((s, f"{ref}{b.n[ref]}", u, v, rot, K.room))
        return u, v, rot
    def tag(b, s, name, u, v, rot, room, h=.6):
        """reference name beside the part, upright as far as it can be"""
        g0 = letters(name, h, .09); g0 = g0 if s.rear else af.scale(g0, -1, 1, origin=(0, 0)); q = (rot + pi / 2) % pi - pi / 2; best = None
        for turn in (q, q + pi / 2 if q < 0 else q - pi / 2):
            for d in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                e = at(Point(*d), 0, 0, rot); w = (room[0] / 2 if d[0] else room[1] / 2) + (h / 2 + .1 if abs(cos(turn - math.atan2(e.y, e.x))) < .5 else (g0.bounds[2] - g0.bounds[0]) / 2 + .1); g = at(g0, u + e.x * w, v + e.y * w, turn); bb = g.minimum_rotated_rectangle.buffer(.04)
                if b.area.contains(bb) and s.free(bb): s.ink.append(g); s.taken.append(bb); return
    def word(b, t, u, v, rot, h, w, reach=0., front=False):
        s = b.front if front else b.rear
        for du, dv in [(0, 0)] + [(d * cos(a), d * sin(a)) for d in np.arange(.25, reach + .01, .25) for a in around(12)]:
            g = at(af.scale(letters(t, h, w), -1, 1, origin=(0, 0)) if front else letters(t, h, w), u + du, v + dv, rot); bb = g.minimum_rotated_rectangle.buffer(.08)
            if b.area.contains(bb) and s.free(bb): s.ink.append(g); s.taken.append(bb); return True
    def keep(b, g, front=False): (b.front if front else b.rear).taken.append(g)

ang = lambda a: -a                                                    # machine angle to view angle
PHASE = "WUV"                                                       # phases at the leads 54, 90, 126 degrees, as the winding brings them out
def nearest(q, pts): return min(range(len(pts)), key=lambda i: math.hypot(pts[i][0] - q[0], pts[i][1] - q[1]))

# ------------------------------------------------------------ the special parts
def shunt_kind():
    l, w, h = 6.35, 3.18, .6; e = 1.25; H = l / 2; e_w = l - 2 * e; body = cbx(-H + e, H - e, -w / 2, w / 2, .08, h, .08); ends = [cbx(x0, x1, -w / 2, w / 2, 0, .46, .04) for x0, x1 in ((-H, -H + e + .3), (H - e - .3, H))]
    return Kind([(-H + .62, 0, 1.75, 3.3, 0), (H - .62, 0, 1.75, 3.3, 1)], (l + .7, w + .25), [("shunt", body, "ic_black", "CSS2H-2512R-L500F, 0.5 mOhm: measures phase current, which is how torque is known", {}), ("shunt_ends", union(ends) - body, "copper_tinned", "copper ends of the shunt, welded to its alloy strip", {}),
        ("shunt_solder", union([fillet(w - .1, .26, .34, s * H, 0, 0 if s > 0 else pi) for s in (1, -1)] + [bx(*sorted((s * H, s * (H - 1.45))), -1.62, 1.62, -MASK, 0) for s in (1, -1)]), "solder", "solder under both ends, the whole phase current passes it", {}), ("shunt_mark", marks(["R0005"], h, .9, wide=e_w * .86), "silkscreen", "value printed on the shunt: 0.5 mOhm", {})])
def inductor_kind():
    """drum core on a square foot, wound with flat turns of round wire, 5 x 5 x 2.4"""
    a, h = 5.0, 2.4; f = ext(rr(0, 0, a, a, .5).difference(unary_union([rr(s * a / 2, 0, .3, 1.7, 0) for s in (1, -1)])), .035, .55); core = f + cyl(1.25, .5, 1.95) + rev([(0, 1.85), (2.42, 1.85), (2.45, 1.9), (2.45, h - .06), (2.38, h), (0, h)], 48)
    d = .21; wire = []; pts = []; z0 = .55 + d / 2 + .01; n = 6; pit = (1.85 - .55 - d - .02) / (n - 1)
    for k in range(4):
        r = 1.25 + d / 2 + .005 + k * (d + .008); t = np.linspace(0, 2 * pi * (n - 1), 24 * (n - 1) + 1); zz = z0 + pit * t / (2 * pi); zz = zz if k % 2 == 0 else zz[::-1]; pts.append(np.stack([r * np.cos(t), r * np.sin(t), zz], 1))
    wire = [sweep(q, circle(d / 2 - .004, 6)) for q in pts]; outer = 1.25 + 4 * d + .03
    tails = [tube([(s * .4, -s * outer * .97, z0 + .3 * (s < 0)), (s * 1.5, -s * 1.75, .7), (s * 2.2, -s * 1.1, .62), (s * 2.42, -s * .5, .34), (s * 2.42, s * .3, .16)], .09, 6) for s in (1, -1)]
    ends = [bx(*sorted((s * 2.35, s * 2.5)), -.8, .8, .0, .4) for s in (1, -1)] + [bx(*sorted((s * 1.2, s * 2.5)), -.8, .8, 0, .03) for s in (1, -1)]
    return Kind([(-2.0, 0, 1.8, 2.0, 0), (2.0, 0, 1.8, 2.0, 1)], (5.9, 5.3), [("inductor_core", core, "ceramic_grey", "nickel zinc ferrite drum core 5 x 5 x 2.4 of the 5 V converter, 47 uH", {}), ("inductor_winding", union(wire), "copper_enamel", "four layers of enamelled wire on the drum: the coil that stores each pulse", {}), ("inductor_tail", union(tails) - f, "copper_enamel", "ends of the coil, led down to the lands", {}), ("inductor_ends", union(ends) - union(tails), "copper_tinned", "silver lands burnt on the ferrite", {}),
        ("inductor_solder", union([fillet(1.7, .38, .36, s * 2.5, 0, 0 if s > 0 else pi, flare=.12) for s in (1, -1)] + [bx(*sorted((s * 1.15, s * 2.5)), -.95, .95, -MASK, 0) for s in (1, -1)]), "solder", "solder at both lands of the inductor", {}), ("inductor_glue", ring(outer - .02, 2.28, 1.3, 1.83, 40) ^ union([sector(0, 3, q, q + 1.1, 0, 3) for q in (.4, 2.4, 4.5)]), "glue", "drops of adhesive that stop the coil from singing", {}), ("inductor_mark", ext(at(letters("470", .9, .14), 0, 0), h, h + .008), "silkscreen", "value: 47 uH", {})])
def crystal_kind():
    a, w = 3.2, 2.5; pads = [(sx * 1.1, sy * .8, 1.3, 1.1, i) for i, (sx, sy) in enumerate(((-1, -1), (1, -1), (1, 1), (-1, 1)))]; base = cbx(-a / 2, a / 2, -w / 2, w / 2, .02, .45, .06) - union([cyl(.14, -1, 1, sx * a / 2, sy * w / 2, 10) for sx in (-1, 1) for sy in (-1, 1)]); lid = slab(rect(a - .34, w - .34, .35), .45, .78, .05)
    return Kind(pads, (3.7, 2.9), [("crystal_base", base, "ceramic_grey", "ceramic tub of the 16 MHz crystal, 3.2 x 2.5", {}), ("crystal_can", lid, "steel_stainless", "seam welded lid: keeps the quartz in dry gas", {}), ("crystal_solder", union([bx(sx * 1.1 - .55, sx * 1.1 + .55, sy * .8 - .45, sy * .8 + .45, -MASK, .02) for sx in (-1, 1) for sy in (-1, 1)] + [fillet(.8, .15, .3, sx * a / 2, sy * .78, 0 if sx > 0 else pi) for sx in (-1, 1) for sy in (-1, 1)]), "solder", "solder at the four lands of the crystal", {}), ("crystal_mark", marks(["16.000", "TSX 6B"], .78, .42), "engraving", "laser mark: 16.000 MHz", {})])
def diode_kind(name, l, w, h, span, lw, job, text, cath=True):
    """moulded two-lead diode, leads bent under or flat"""
    d = .08 * h; zb = h * .42; body = Manifold.hull_points(np.array([(sx * (l / 2 - i), sy * (w / 2 - i), z) for z, i in ((.06, d), (zb, 0), (zb + .04, 0), (h, d)) for sx in (-1, 1) for sy in (-1, 1)])); t = min(.2, h * .14); X = span / 2; prof = [(X, 0), (X, zb + t), (l / 2 - .05, zb + t), (l / 2 - .05, zb), (X - t, zb), (X - t, t), (l / 2 - .5, t), (l / 2 - .5, 0)]
    ld = union([move(prism_y(prof, -lw / 2, lw / 2), rz(q)) for q in (0, pi)]); so = union([fillet(lw, .42, h * .3, s * X, 0, 0 if s > 0 else pi, flare=.12) for s in (1, -1)] + [bx(*sorted((s * X, s * (l / 2 - .6))), -lw / 2 - .1, lw / 2 + .1, -MASK, 0) for s in (1, -1)])
    S = [(name, body - ld, "ic_black", job, {}), (name + "_leads", ld, "copper_tinned", f"tinned leads of the {name.replace('_', ' ')}, bent round the body", {}), (name + "_solder", so, "solder", "solder at both leads", {})]
    g = [sbox(-l / 2 + d + .1, -w / 2 + d, -l / 2 + d + .1 + l * .11, w / 2 - d)] + [at(letters(t_, w * .2, w * .03, 1), l * .07, (len(text) / 2 - .5 - i) * w * .32) for i, t_ in enumerate(text)]; S.append((name + "_mark", ext(unary_union(g), h, h + .006), "engraving", "cathode band and type code " + " ".join(text), {}))
    pc = X + .42 - (.42 + (X - l / 2 + .6)) / 2; return Kind([(-pc, 0, X - l / 2 + 1.05, lw + .24, "K"), (pc, 0, X - l / 2 + 1.05, lw + .24, "A")], (span + 1.05, max(w, lw + .24) + .2), S)
def led_kind():
    k = chip2("led", 1.6, .8, .3, .3, "plastic_white", "0603 lamp: shows supply, link and fault while the cover is off", (.8, .85, .85)); dome = rbox(1.0, .72, .42, .1, 2).translate([0, 0, .3]); k.solids.append(("led_lens", dome, "plastic_yellow", "clear resin with yellow phosphor over the lamp's die", {})); k.solids[0] = ("led", *k.solids[0][1:]); return k
def jst_kind(n):
    """side entry socket, 1 mm pitch, low: housing, contacts, two hold-down tabs. mouth at +y"""
    w = n + 2.0; d = 4.25; h = 2.95; hw = w / 2; hs = cbx(-hw, hw, -d / 2, d / 2, .02, h, .1); cav = bx(-hw + .45, hw - .45, -d / 2 + 1.0, d / 2 + 1, .55, h - .5); key = union([bx(s * (hw - 1.0) - .3, s * (hw - 1.0) + .3, d / 2 - 1.6, d / 2 + 1, h - .6, h + 1) for s in (1, -1)] + [bx(*sorted((s * hw, s * (hw - .28))), -d / 2 + .7, d / 2 - .9, .0, 1.1) for s in (1, -1)]); xs = np.arange(n) - (n - 1) / 2
    slots = union([bx(x - .13, x + .13, -d / 2 - 1, -d / 2 + 1.05, .02, 1.75) for x in xs]); pr = [(-d / 2 - .62, 0), (-d / 2 - .62, .18), (-d / 2 - .1, .18), (-d / 2 + .1, .5), (-d / 2 + .1, 1.62), (d / 2 - .9, 1.62), (d / 2 - .7, 1.5), (d / 2 - .9, 1.38), (-d / 2 + .35, 1.38), (-d / 2 + .35, .2), (-d / 2 + .1, 0)]
    pin = prism_y(pr, -.1, .1).transform(rz(pi / 2)[:3, :4]).rotate([0, 0, 0]); pins = union([pin.translate([x, 0, 0]) for x in xs]); tabs = union([cbx(*sorted((s * (hw - .27), s * (hw - .03))), -d / 2 + .75, d / 2 - .95, .0, 1.05, .02) for s in (1, -1)])
    house = less(hs, cav, key, slots) - pins; Y = -d / 2 - .62
    so = [fillet(.3, .28, .16, x, Y, -pi / 2, flare=.05) for x in xs] + [bx(x - .16, x + .16, Y, -d / 2, -MASK, 0) for x in xs] + [fillet(1.9, .3, .55, s * hw - s * .03, -.1, 0 if s > 0 else pi) for s in (1, -1)]
    pads = [(x, Y + .32, .45, 1.2, i) for i, x in enumerate(xs)] + [(s * (hw + .02), -.1, .85, 2.2, "GND") for s in (1, -1)]
    nm = f"socket_{n}_way"; what = {6: "three winding thermistors", 4: "second torque bridge"}.get(n, "sensors"); return Kind(pads, (w + 1.0, d + 1.5), [(nm, house, "plastic_white", f"side entry socket, {n} contacts on 1.0 mm, 2.95 high: takes the plug of the {what}", {}), (nm + "_contacts", pins, "copper_tinned", "spring contacts of the socket, tinned bronze", {}), (nm + "_tabs", tabs, "copper_tinned", "soldered tabs that take the pull of the plug", {}), (nm + "_solder", union(so) - union([house, pins, tabs]), "solder", "solder at contacts and tabs", {})])
def header_kind():
    """2 x 5 pins on 1.27 mm, low"""
    xs = (np.arange(5) - 2) * 1.27; hs = cbx(-3.3, 3.3, -1.7, 1.7, .25, 1.6, .12) - union([bx(x + .5, x + .77, s * 1.7 - .25, s * 1.7 + .25, 0, 3) for x in xs[:-1] for s in (1, -1)]); g, so, pads = [], [], []
    for i, x in enumerate(xs):
        for s in (1, -1): g += [bx(x - .2, x + .2, *sorted((s * .635 - .2, s * .635 + .2)), .4, 3.75).__add__(Manifold.hull_points(np.array([(x + a * .2, s * .635 + c * .2, 3.75) for a in (-1, 1) for c in (-1, 1)] + [(x + a * .09, s * .635 + c * .09, 3.95) for a in (-1, 1) for c in (-1, 1)]))), bx(x - .2, x + .2, *sorted((s * .5, s * 2.65)), 0, .22), bx(x - .2, x + .2, *sorted((s * .435, s * .835)), .2, .42)]; so += [fillet(.42, .28, .2, x, s * 2.65, s * pi / 2, flare=.1), bx(x - .3, x + .3, *sorted((s * 1.5, s * 2.65)), -MASK, 0)]; pads.append((x, s * 2.15, .74, 1.7, i * 2 + (s < 0)))
    G_ = union(g); return Kind(pads, (6.9, 6.2), [("debug_header", hs - G_, "plastic_black", "2 x 5 pin header on 1.27 mm: programmer and serial trace plug in here with the cover off", {}), ("debug_header_pins", G_, "gold", "gold plated pins of the header", {}), ("debug_header_solder", union(so) - G_, "solder", "solder at the ten feet", {})])
def choke_kind():
    """common mode choke 3.2 x 2.5 x 2.2: two wires side by side on a small ferrite reel"""
    core = union([cbx(*sorted((s * 1.6, s * .95)), -1.25, 1.25, .02, 2.2, .07) for s in (1, -1)] + [bx(-1, 1, -.55, .55, .55, 1.65)]); d = .17; out = []
    for k in (0, 1):
        q = np.linspace(0, 2 * pi * 4.5, 24 * 4 + 13); w = .55 + d / 2 + .02; x = -.82 + k * d * 1.12 + .34 * q / (2 * pi); c, z = np.cos(q), np.sin(q); m = np.maximum(np.abs(c), np.abs(z)); f = np.minimum(1 / m, 1.32); out.append(sweep(np.stack([x, w * c * f, 1.1 + w * z * f], 1), circle(d / 2 - .004, 6)))
    pads = [(sx * 1.35, sy * .8, 1.1, .9, i) for i, (sx, sy) in enumerate(((-1, 1), (-1, -1), (1, -1), (1, 1)))]; e = union([bx(*sorted((sx * 1.61, sx * 1.0)), sy * .8 - .35, sy * .8 + .35, 0, .3) for sx in (1, -1) for sy in (1, -1)]); so = union([fillet(.7, .28, .27, sx * 1.61, sy * .8, 0 if sx > 0 else pi, flare=.06) for sx in (1, -1) for sy in (1, -1)] + [bx(*sorted((sx * 1.61, sx * .85)), sy * .8 - .38, sy * .8 + .38, -MASK, 0) for sx in (1, -1) for sy in (1, -1)])
    return Kind(pads, (4.0, 2.8), [("signal_choke", core - e, "ceramic_grey", "ferrite reel of the common mode choke on the two CAN wires: noise that rides on both is stopped", {}), ("signal_choke_wire", union(out), "copper_enamel", "two wires wound side by side on the reel", {}), ("signal_choke_ends", e, "copper_tinned", "four lands of the choke", {}), ("signal_choke_solder", so, "solder", "solder at the four lands", {})])
def testpoint_kind(r): return Kind([(0, 0, -r, -r, 0)], (2 * r + .2, 2 * r + .2), [])

def xt30_half():
    """socket half of the XT30PW(2+2), drawn with x along the radius (0 = the knee's axis), y counter clockwise as in the machine but seen from the rear (so y is mirrored), h from the board. Pins 2.0 and 0.9."""
    Pg = L.me["bus_plug"]; l, w, h = Pg["long_mm"], Pg["wide_mm"], Pg["high_mm"]; x1 = sqrt(L.R**2 - (w / 2)**2) - .15; x0 = x1 - l; H = w / 2; yp = [(5.0, 1.0), (0., 1.0), (-3.6, .45), (-5.6, .45)]
    sec = poly([(-H, .5), (-H + .5, .02), (H - .5, .02), (H, .5), (H, h - 1.3), (H - 1.3, h), (-H + .5, h), (-H, h - .5)]); m = np.array([[0, 0, 1., x0], [1, 0, 0, 0], [0, 1, 0, 0]])
    body = sec.extrude(l).transform(m); hole = poly([(-7.05, .7), (7.05, .7), (7.05, 3.3), (6.05, 4.3), (-7.05, 4.3)]).extrude(7).transform(np.array([[0, 0, 1., L.R - .8 - 6.1], [1, 0, 0, 0], [0, 1, 0, 0]])); lead = Manifold.hull_points(np.array([(x1 - .5, y, z) for y, z in ((-7.05, .7), (7.05, .7), (7.05, 3.3), (6.05, 4.3), (-7.05, 4.3))] + [(x1 + .3, y * 1.05, z) for y, z in ((-7.05, .45), (7.05, .45), (7.05, 3.5), (6.2, 4.6), (-7.05, 4.6))]))
    cut_ = [hole, lead]; cut_ += [bx(x0 + 3.2 + i * .9, x0 + 3.65 + i * .9, -H + 1.6, H - 2.2, h - .18, h + 1) for i in range(2)] + [cyl(.55, h - .12, h + 1, x0 + 6.6, -4.6, 20)]; cut_ += [bx(x0 - 1, x0 + 1.75, y - 1.4, y + 1.4, -1, h + 1) for y, r in yp[:2]] + [bx(x0 - 1, x0 + 1.4, y - .8, y + .8, -1, h + 1) for y, r in yp[2:]]                         # ribs on the back, room for the bends
    cut_ += [move(ext(at(letters(c, 1.6, .3), 0, 0), h - .2, h + 1), T(x1 - 2.6, y, 0, -pi / 2)) for c, y in (("+", 5.0), ("-", 0.))]; pins, holes, tails = [], [], []
    for y, r in yp:
        x = x0 + (.45 if r > .5 else .35); t = r * .62; q = [(L.R - 2.2, y, 2.5), (x + 2.6, y, 2.5), (x + 1.9, y, 2.5), (x + 1.2, y, 2.5), (x + .45, y, 2.38), (x + .08, y, 2.0), (x, y, 1.4), (x, y, -(Z1 - Z0) - .28)]; q = spline(q, .35); k = np.where(q[:, 0] > x + 1.3, r, t); k[0] = r * .6; q = np.vstack([q[0] + [-.001, 0, 0], q[0] - [.35 * r, 0, 0], q[1:]]) if False else q; k[0] = r * .55; k[1] = r
        pins.append(sweep(q, circle(1.0, 20 if r > .5 else 12), scale=k, up=(0, 0, 1.))); holes.append((x, y, t + .12)); tails.append(t)
    pins = union(pins); body = less(body, *cut_) - pins; pegs = [(x0 + 7.2, s * (H - 1.6)) for s in (1, -1)]; body += union([rev([(0, -1.1), (.55, -1.1), (.65, -.9), (.65, .1), (0, .1)], 16).translate([x, y, 0]) for x, y in pegs])
    return body, pins, holes, tails, pegs

def saddle(rw, up):
    """wire saddle: strip 0.25 thick bent over the wire, two soldered feet; the wire's middle is up above the board"""
    t = .25; r = rw + .02; q = np.linspace(0, pi, 13); a = [(r * cos(x), up + r * sin(x)) for x in q]; o = [((r + t) * cos(x), up + (r + t) * sin(x)) for x in q]; f = r + t + .85
    cs_ = poly([(f, 0), (f, t), (r + t, t)] + o + [(-r - t, t), (-f, t), (-f, 0), (-r, 0)] + a[::-1] + [(r, 0)]); w = 1.5; m = np.array([[0, 0, 1., -w / 2], [1, 0, 0, 0], [0, 1, 0, 0]]); s = cs_.extrude(w).transform(m)
    so = union([fillet(w - .1, .3, .24, 0, y, pi / 2 if y > 0 else -pi / 2, flare=.12) for y in (f, -f)] + [fillet(.8, .28, .22, x, y, 0 if x > 0 else pi) for x in (w / 2, -w / 2) for y in (f - .42, -f + .42)] + [bx(-w / 2, w / 2, *sorted((k * f, k * (r + t))), -MASK, 0) for k in (1, -1)]); return s, so, f

LISTED = {"mosfet", "brake", "shunt", "cap_1210", "driver", "adc", "mcu", "can", "menc", "inductor"}      # these stand in parts.csv
FJ3 = 32.                                                            # thermistor socket, view angle, degrees
# ------------------------------------------------------------ who stands where
class Holes: pass
def place(b):
    hw = 15.5 / 2; x1 = sqrt(L.R**2 - hw**2) - .15; H = b.H = Holes(); H.round, H.plated, H.pads, H.free, H.pnet = [], [], [], [], []; H.solder = []
    for a in A["plugs"]: b.keep(at(sbox(x1 - 12.5 - .2, -hw - .2, L.R, hw + .2), 0, 0, ang(a)))
    for a in A["board_screws"]: u, v = P(R_BOARD_SCREW, ang(a)); b.keep(disc(u, v, 2.5)); b.keep(disc(u, v, 2.7), True); H.plated.append((u, v, 1.1, 2.3)); H.pnet.append("GND"); H.solder.append(False) 
    H.leads = [[P(RL, ang(a + k * 1.25 / 34)) for k in (-1, 1)] for a in A["motor_leads"]]
    for two in H.leads: [b.keep(unary_union([disc(*q, 1.2) for q in two]).convex_hull, fr) for fr in (False, True)]; H.plated += [(*q, .75, 1.12) for q in two]; H.pnet += [PHASE[len(H.pnet) // 2 - 2]] * 2; H.solder += [True] * 2
    H.wires = []; H.feet = []
    for rw, a, x, y in CAD.wires(L):
        v = -(-x * sin(a) + y * cos(a)); f = ang(a); e = 13.5 + 6 + x * cos(a) + y * sin(a); H.wires.append((rw, f, v, e)); b.keep(at(sbox(8.8, v - rw - .3, e + rw + .55, v + rw + .3), 0, 0, f)); H.pads.append((at(rr(e - .3, v, 2.2 if rw > .5 else 1.5, 2 * rw + .9, .3), 0, 0, f), ("VBUS", "GND", "CANH", "CANL")[len(H.wires) - 1]))
        if rw > .5: b.keep(at(sbox(e - 5.1, v - 2.65, e - 2.9, v + 2.65), 0, 0, f)); H.feet += [(at(rr(e - 4.0, v + k * (rw + .92), 2.15, 1.42, .12), 0, 0, f), "GND") for k in (1, -1)]
    for f in A["plugs"]:
        for (x, y, r), n in zip(xt30_half()[2], ("GND", "VBUS", "CANH", "CANL")): u, v = at(Point(x, y), 0, 0, ang(f)).coords[0]; H.plated.append((u, v, r, r + .38)); H.pnet.append(n); H.solder.append(True); b.keep(disc(u, v, r + .6), True)
        for x, y in xt30_half()[4]: u, v = at(Point(x, y), 0, 0, ang(f)).coords[0]; H.round.append((u, v, .7)); b.keep(disc(u, v, .9), True)
    H.free.append(at(rr(L.r_board + .4, 0, 3.2, 1.4, .35), 0, 0, rad(FJ3))); b.keep(H.free[-1].buffer(.12))          # notch in the rim, 1.2 deep: the thermistors' six hair wires pass here
    g = np.random.default_rng(26); H.stub = []
    for f in (62, 119.5, -20, -160):                                    # where the maker's panel held the board: a row of small holes, and the stumps left when it was broken out
        for i in range(-2, 3): H.free.append(disc(*P(L.r_board + .05, rad(f) + i * .62 / L.r_board), .2, 2))
        t = np.linspace(-1.55, 1.55, 25) / L.r_board; H.stub.append(Polygon([P(L.r_board + q, rad(f) + x) for x, q in zip(t, np.r_[0, g.uniform(.04, .34, 23), 0])] + [P(L.r_board - .4, rad(f) + x) for x in t[::-1]]))
    for r_, f in ((34.9, 20), (34.6, 200.5), (35.0, 143.5)): u, v = P(r_ + L.r_board - 36.6, rad(f)); b.rear.free(disc(u, v, 1.05)) and (b.fid.append((u, v)), b.keep(disc(u, v, 1.05)))
    b.keep(disc(0, 0, 14.1, 32)); b.keep(arc(14, 16.6, rad(9), rad(41))); f = ang(A["gauge_lead"]); b.keep(at(sbox(L.r_board - 2.3, -2.0, L.r_board + .4, 2.0), 0, 0, f)); H.pads += [(at(rr(L.r_board - 1.05, (i - 2) * .62, 1.5, .38, .05), 0, 0, f), f"TQ{i}") for i in range(5)]
    b.keep(arc(14, min(30.9 * L.R / 40, R_BOARD_SCREW - 2.9) + .3, rad(-176), rad(-4), 48), True)                                  # the heat pad's side of the front stays free of parts
    b.keep(at(sbox(8.8, -2.3, 13.1, 2.3), 0, 0, 0), True); b.keep(sbox(14.6, -5.5, 18.7, 5.5), True); b.keep(sbox(9.5, -3.4, 14.7, -2.0), True); b.keep(sbox(9.5, 2.0, 14.7, 3.4), True); ln = lambda q, n: b.flines.append((LineString(q).buffer(.065, 1, cap_style="flat", **MI), n))
    for i, x in enumerate((10.05, 10.55, 11.05, 11.55)):                 # the motor chip's lines run out on the front, clear of the coils, and dive at r 18
        for q in (1, -1): y, ye = 2.15 + .3 * (3 - i), 2.6 + .8 * (3 - i); ln([(x, q * 1.5), (x, q * y), (15.2, q * y), (15.2 + abs(ye - y), q * ye), (18.2, q * ye)], f"M{i}{q}"); b.flines.append((disc(18.2, q * ye, .28, 2), f"M{i}{q}")); b.front.vias.append((rr(18.2, q * ye, .26, .26, 0), f"M{i}{q}", False)); b.keep(disc(18.2, q * ye, .4))
    for y, yc in ((.75, 1.5), (.25, .5), (-.25, -.5), (-.75, -1.5)): ln([(12.2, y), (12.7, y), (12.7 + abs(yc - y), yc), (13.6, yc)], "M"); ln([(14.2, yc), (17.3, yc)], "GND")
    bp = CAD.board_parts(L); K = b.K; b.put("menc", L.r_board_i + 2.0, 0, pi, "U", front=True, must=True, tag=False)
    def where(n): return [((q.bounding_box().min.X + q.bounding_box().max.X) / 2, -(q.bounding_box().min.Y + q.bounding_box().max.Y) / 2) for q in bp[n]]
    for i, (u, v) in enumerate(where("mosfet")): ph, hs = PHASE[i // 4], (i // 2) in (0, 2, 5); b.put("mosfet", u, v, math.atan2(v, u), "Q", must=True, tag=False, nets=dict(D="VBUS" if hs else ph, S=ph if hs else "SH" + ph))
    for i, (u, v) in enumerate(where("brake_switch")): b.put("brake", u, v, math.atan2(v, u), "Q", must=True, tag=False, nets=dict(D=PHASE[i], S="STAR"))
    for i, (u, v) in enumerate(where("shunt")): b.put("shunt", u, v, math.atan2(v, u) + pi / 2, "R", must=True, tag=False, nets={0: "SH" + PHASE[i], 1: "GND"} if i < 2 else {1: "SH" + PHASE[i], 0: "GND"})
    def big(n, u, v, r, ref, far=9.0):
        u, v = G(u, v); q = None
        if not OWN:                                                      # smaller board: the nearest free place, turned as it fits
            for d in np.arange(0, 22, .5):
                for a in around(max(1, int(4 * d))):
                    x, y = u + d * cos(a), v + d * sin(a); f = math.atan2(y, x)
                    if y < -3 or q: continue
                    for t in (r, f, f + pi / 2, 0, pi / 2): q = q or b.put(n, x, y, t, ref, quiet=True)
            if q is None: b.out.append(n)
            return q
        q = b.put(n, u, v, r, ref, must=OWN and n in ("mcu", "driver", "can", "adc", "ind", "buck", "inductor", "jst4", "header", "tvs"), reach=far)
        if q is None: b.out.append(n)
        return q
    q = rad(FJ3); u, v = P(L.r_board - 4.5, q); b.put("jst6", u, v, q + pi / 2, "J", must=True); b.keep(at(sbox(L.r_board - 11.2, -3.7, L.r_board - 6.7, 3.7), 0, 0, q))
    for n, u, v, r in (("mcu", -16.9, 13.4, pi / 4), ("driver", -21.2, 3.9, 0), ("can", *P(29.4, rad(158)), rad(158 + 90)), ("adc", *P(26.0, rad(46.5)), rad(46.5 + 90)), ("ind", *P(20.6, rad(27)), rad(27)), ("buck", 28.6, 2.6, 0)):
        if not OWN and n == "can": big("inductor", 28.0, 8.75, 0, "L")
        big(n, u, v, r, "U")
    b.n["J"] = 3; OWN and big("inductor", 28.0, 8.75, 0, "L"); OWN or [b.put("cap_1210", u, v, math.atan2(v, u) + pi / 2, "C", reach=7.0, tag=False, nets={0: "VBUS", 1: "GND"}) for u, v in where("capacitor")]; big("jst4", -31.9, 2.3, 0, "J"); big("header", 5.0, 19.7, 0, "J")
    for u, v in ((-26.6, -1.15), (27.2, -1.35)):
        u, v = G(u, v); q = rr(u, v, 5.0, .9, .449); w = rr(u, v, 5.3, 1.2, .3)
        if b.rear.free(w): H.free.append(q); b.keep(w); b.keep(w, True)
    big("tvs", -4.2, 20.5, pi / 2, "D"); big("crystal", -12.6, 20.1, 0, "Y"); big("choke", .4, 24.7, 0, "L", 2.0 if OWN else 9); big("sot23", 5.0, 24.6, 0, "D"); big("sot235", 23.1, 4.4, 0, "U"); [b.put("pull", *G(-16.55, 5.9 - 1.02 * k), 0, "R", reach=2 if OWN else 12) for k in range(3)]; [b.put("div", *G(*[c + k * 1.12 * d for c, d in zip(P(30.2, rad(146)), P(1, rad(236)))]), rad(146), "R", reach=3, nets={1: "GND"} if k > 0 else None) for k in (-1, 0, 1)]; q = b.put("tp", *G(-12.0, 7.8), 0, "TP", tag=False, reach=3); q and b.word("BRK", q[0], q[1] - 1.05, 0, .6, .09, reach=1.5)
    for u, v, r in ((-19.0, 26.4, 107), (-19.6, 28.2, 107), (-20.1, 30.0, 107)): b.put("led", *G(u, v), rad(r - 90), "D", reach=1.5)
    for k, u, v, r, q in (("cap_0805", 24.3, 8.2, 90, 3), ("cap_0805", 24.3, 11.6, 90, 3), ("cap_0805", -28.0, 5.5, 90, 3), ("cap_0805", -28.0, 2.5, 90, 3), ("cap_0805", -19.5, -1.6, 0, 3), ("cap_0805", 12.5, 13.5, 0, 4), ("sod", 24.5, 0.2, 0, 3), ("sod", -14.5, 6.0, 90, 4), ("sod3", -29.5, 16.0, 60, 4), ("sod3", 21.5, 24.5, 73, 4), ("sod3", 9.5, 15.0, 0, 4), ("bead_0603", 14.0, 18.5, 0, 4), ("bead_0603", 22.5, 13.8, 30, 4), ("bead_0603", -9.8, 17.5, 90, 4)): b.put(k, *G(u, v), rad(r), dict(c="C", s="D", b="L")[k[0]], reach=q, nets={1: "GND"} if k[0] == "c" else None)
    for u, v in where("capacitor") if OWN else (): b.put("cap_1210", u, v, math.atan2(v, u) + pi / 2, "C", reach=2.4, tag=False, nets={0: "VBUS", 1: "GND"})

def hem(b, i, w, h, pattern, kinds_="cr", off=1.0, sides=(0, 1, 2, 3), pitch=1.02):
    """a rank of small parts along the sides of chip number i, each facing its pin"""
    if i is None: return
    _, u, v, rot, _, _ = b.parts[i]; k = 0
    for sd in sides:
        q = sd * pi / 2; L_, D = (h, w) if sd % 2 == 0 else (w, h); n = int((L_ + .6) / pitch)
        for j in range(n):
            c = pattern[k % len(pattern)]; k += 1; t = (j - (n - 1) / 2) * pitch
            if c == " ": continue
            x, y = D / 2 + off, t; x, y = x * cos(q) - y * sin(q), x * sin(q) + y * cos(q); p = at(Point(x, y), u, v, rot); kind = {"c": "cap_0402", "r": "res_0402", "C": "cap_0603", "R": "res_0603", "b": "bead_0603", "p": "pull"}[c]; b.put(kind, p.x, p.y, rot + q, {"c": "C", "C": "C", "b": "L"}.get(c, "R"), nets={1: "GND"} if c in "cC" else None)

def more_caps(b):
    want = len(CAD.board_parts(L)["capacitor"])
    for far in (1.6, 3.2):
      for r_, f in ((29.95, -20), (29.95, -160), (29.95, -34), (29.95, -146), (20, -28), (20, -152), (29.9, -49), (29.9, -131), (33.4, -48), (33.4, -132), (33.4, -41), (33.4, -139), (30.5, -56), (20, -75), (20, -105), (30.2, -6), (30.2, -174)):
        if len(b.K["cap_1210"].places) >= want: break
        b.put("cap_1210", *P(r_, rad(f)), rad(f) + pi / 2, "C", reach=far, tag=False, nets={0: "VBUS", 1: "GND"})
def rows(b):
    """the small parts, group by group: gates, shunt filters, chip supplies, then ranks"""
    p = b.put; polar_ = lambda k, r, f, spin=0., **q: p(k, *P(r, rad(f)), rad(f) + spin, ref="C" if k[0] == "c" else "R", nets={1: "GND"} if k[0] == "c" else None, **q); ix = {k: i for i, (k, *_) in enumerate(b.parts) if k in ("mcu", "driver", "can", "adc", "ind", "buck", "header", "crystal")}
    for i in range(12): polar_("res_0402", 21.5, -(13 + 14 * i) - 5.2, pi / 2, reach=.75); polar_("res_0402", 21.5, -(13 + 14 * i) + .2, -pi / 2, reach=.5); polar_("cap_0603", 29.55, -(13 + 14 * i), pi / 2, reach=.75)
    hem(b, ix.get("driver"), 7.9, 7.4, "ccccrccrcrccr", off=.75); hem(b, ix.get("mcu"), 7.9, 7.4, "ccrcrccrccrc", off=.75); hem(b, ix.get("adc"), 7.3, 5.2, "rcrcr", off=.75); hem(b, ix.get("ind"), 7.3, 5.2, "crcrc", off=.75); hem(b, ix.get("buck"), 7.0, 5.0, "RCCRC", off=1.1, pitch=1.25); hem(b, ix.get("can"), 6.9, 5.0, "RCcRr", off=1.05, pitch=1.2); hem(b, ix.get("header"), 6.6, 6.1, "rrrrr", off=.75, sides=(3,)); hem(b, ix.get("crystal"), 3.7, 2.8, "cc", off=.7, sides=(0, 2))
    for f in np.arange(-173, -6, 3.55): polar_("res_0402" if int(f / 3.55) % 4 == 0 else "cap_0402", 16.75, f, 0)
    for f in np.arange(-174, -4, 4.35): polar_("res_0402", 15.0, f, pi / 2)
    for f in np.arange(-174, -4, 4.35): polar_("cap_0402", 18.35, f, pi / 2)
    for f in np.arange(-174, -4, 3.4): polar_("cap_0603", 19.6, f, 0)
    for r, k in ((35.4, "cap_0603"), (31.0, "cap_0603"), (33.4, "cap_0402"), (35.6, "cap_0402"), (29.6, "res_0402"), (31.0, "cap_0402"), (28.9, "cap_0402"), (24.4, "res_0402")):
        for f in np.arange(-177, -2, 1.4 if k[0] == "r" or k == "cap_0402" else 1.9): polar_(k, r + (L.r_board - 36.6 if r > 33 else 0), f, pi / 2 if k == "cap_0603" or r > 35 else 0)
    # the rest of the logic half: small blocks of equal parts in line with each other
    g = np.random.default_rng(7); U, V = np.meshgrid(np.arange(-35, 35.1, .5), np.arange(-4, 34, .5)); Q = np.stack([U.ravel(), V.ravel()], 1); Q = Q[(np.hypot(*Q.T) < 35.6) & (np.hypot(*Q.T) > 14.6)]; Q = Q[np.argsort(np.round(np.hypot(Q[:, 0] - 3, Q[:, 1] - 8) / 4) + g.random(len(Q)))]
    for kind, w, h, n, stop in (("cap_0603", 1.12, 2.5, 4, 8), ("res_0603", 1.12, 2.5, 3, 7), ("cap_0402", .82, 1.72, 6, 40), ("res_0402", .82, 1.72, 6, 34), ("cap_0402", .82, 1.72, 3, 22), ("res_0402", .82, 1.72, 2, 26)):
        got = 0
        for u, v in Q:
            if got >= stop: break
            turn = (int(u // 9) + int(v // 9)) % 2; q = pi / 2 * (1 - turn); room = sbox(u - n * w / 2, v - h / 2, u + n * w / 2, v + h / 2) if turn == 0 else sbox(u - h / 2, v - n * w / 2, u + h / 2, v + n * w / 2)
            if not (b.area.contains(room) and b.rear.free(room)): continue
            for j in range(n):
                t = (j - (n - 1) / 2) * w; got += 1; p(kind, u + (0 if turn else t), v + (t if turn else 0), pi / 2 if not turn else 0, "C" if kind[0] == "c" else "R", nets={1: "GND"} if kind[0] == "c" else None)
    for u, v in ((20.0, 27.5), (20.6, 29.4), (-24.5, 27.5), (-27.0, 20.0), (-10.5, 23.0), (12.5, 21.5), (14.5, 12.0), (-31.0, 9.0), (-14.5, 9.0), (25.5, 14.0), (33.8, 6.0), (33.9, 8.2), (-2, 16.8), (2, 16.8), (-24.8, 0), (-15.5, 1), (22.3, 21.8), (-26.5, 22.5)): p("tp", u, v, 0, "TP", reach=3.0)
    # the front, low parts only: under 0.4 mm. filters of the motor position chip, pull-ups, bleeders
    for y in (-1.5, -.5, .5, 1.5): p("cap_0402" if abs(y) < 1 else "res_0402", 13.9, y, 0, "C" if abs(y) < 1 else "R", front=True, must=True, nets={1: "GND"} if abs(y) < 1 else None)
    for r, a0, a1 in ((16.5, 12, 168), (18.7, 14, 80), (18.7, 118, 168), (20.9, 118, 168), (25.5, 62, 76), (27.4, 62, 76), (23.0, 12, 44), (25.0, 12, 40), (30.6, 14, 40), (32.6, 14, 26), (30.6, 146, 168)):
        for a in np.arange(a0, a1, deg(1.35 / r)): p("res_0402", *P(r, rad(a)), rad(a), "R", front=True)

# ------------------------------------------------------------ tracks: a small router on a 0.1 mm grid, 45 degree corners, one layer; what cannot be reached goes down a via
import heapq
if __name__ not in sys.modules: sys.modules[__name__] = type(sys)(__name__); sys.modules[__name__].heapq = heapq      # run.py loads this file without a name; the compiled router needs one to be kept between runs
try: from numba import njit
except ImportError: njit = lambda *a, **k: (lambda f: f)
CELL, NC = .1, 760; TW = .15
@njit(cache=True)
def _walk(occ, net, a, b, cap):
    N = occ.shape[0]; DX = (1, 1, 0, -1, -1, -1, 0, 1); DY = (0, 1, 1, 1, 0, -1, -1, -1); best = {}; back = {}; ax, ay = a; bx_, by = b; heap = [(0., 0., ax * N + ay, 8)]; n = 0; best[(ax * N + ay) * 9 + 8] = 0.
    while heap and n < cap:
        _, g, c, d = heapq.heappop(heap); k = c * 9 + d
        if g > best.get(k, 1e18) + 1e-9: continue
        n += 1; x, y = c // N, c % N
        if x == bx_ and y == by:
            out = [c]
            while k in back: k = back[k]; out.append(k // 9)
            return out
        for e in range(8):
            t = 0 if d == 8 else min((e - d) % 8, (d - e) % 8)
            if t > 2: continue
            X, Y = x + DX[e], y + DY[e]
            if X < 0 or Y < 0 or X >= N or Y >= N: continue
            o = occ[X, Y]
            if o != 0 and o != net: continue
            G = g + (1.41421 if e % 2 else 1.) + (0., 1.2, 5.)[t]; K = (X * N + Y) * 9 + e
            if G < best.get(K, 1e18): best[K] = G; back[K] = k; u, v = abs(X - bx_), abs(Y - by); heapq.heappush(heap, (G + max(u, v) + .41421 * min(u, v), G, X * N + Y, e))
    return [c for c in (-1,)]
def raster(occ, g, v, own=False):
    import cv2
    for p in (g.geoms if hasattr(g, "geoms") else [g]):
        if p.is_empty: continue
        m = np.zeros(occ.shape, np.uint8); x0, y0, x1, y1 = p.bounds; i0, j0, i1, j1 = [int(q / CELL + NC / 2) + k for q, k in ((x0, -2), (y0, -2), (x1, 3), (y1, 3))]; i0, j0, i1, j1 = max(0, i0), max(0, j0), min(NC, i1), min(NC, j1); w = np.zeros((i1 - i0, j1 - j0), np.uint8)
        f = lambda r: np.round((np.asarray(r.coords)[:, ::-1] / CELL + NC / 2 - [j0, i0]) * 16).astype(np.int32)
        cv2.fillPoly(w, [f(p.exterior), *[f(r) for r in p.interiors]], 1, shift=4); o = occ[i0:i1, j0:j1]; o[(w > 0)] = v if own else np.where((o[w > 0] == 0) | (o[w > 0] == v), v, -1)
def route(b):
    """who talks to whom: every chip pin to the nearest free pad of a small part, small parts among themselves, all else down a via"""
    s = b.rear; H = b.H; pads = s.pads + H.pads + H.feet; ids = {}; nid = lambda n: ids.setdefault(n, len(ids) + 1); occ = np.zeros((NC, NC), np.int32); C = NC // 2; cell = lambda q: (int(round(q[0] / CELL)) + C, int(round(q[1] / CELL)) + C); cnt = collections.Counter(n for _, n in pads)
    raster(occ, disc(0, 0, 37.9, 32).difference(disc(0, 0, L.r_board - .45, 64)), -1, True); raster(occ, disc(0, 0, 14.15, 48), -1, True); raster(occ, arc(23.6, 37, rad(-176), rad(-4), 64), -1, True)
    for u, v, r, R in H.plated: raster(occ, disc(u, v, R + .25), -1, True)
    for q in H.free: raster(occ, q.buffer(.3), -1, True)
    for u, v, r in H.round: raster(occ, disc(u, v, r + .25), -1, True)
    for q, n in pads: raster(occ, q.buffer(TW / 2 + GAP - .02, 2), nid(n))
    for q, n in pads: raster(occ, q, nid(n), True)
    for u, v, n in b.force: raster(occ, disc(u, v, .26 + TW / 2 + GAP - .02), nid(n)); raster(occ, disc(u, v, .26), nid(n), True)
    loose = [(q.centroid.x, q.centroid.y, n, i) for i, (q, n) in enumerate(pads) if cnt[n] == 1 and "." in n]; chip = {f"{i}" for k, *_, i in b.parts if k in ("mcu", "driver", "can", "adc", "ind", "buck", "sot23", "sot235", "header", "jst4", "jst6", "choke", "crystal", "mosfet")}; big = [q for q in loose if q[2].split(".")[0] in chip]; small = [q for q in loose if q[2].split(".")[0] not in chip]
    def pair(A_, B_, far):
        if not A_ or not B_: return []
        X, Y = np.array([q[:2] for q in A_]), np.array([q[:2] for q in B_]); D = np.hypot(X[:, None, 0] - Y[None, :, 0], X[:, None, 1] - Y[None, :, 1]); out, ua, ub = [], set(), set()
        for k in np.argsort(D, axis=None):
            i, j = divmod(int(k), len(B_))
            if D[i, j] > far: break
            if i in ua or j in ub or A_[i][2].split(".")[0] == B_[j][2].split(".")[0] or (A_ is B_ and (i in ub or j in ua)): continue
            ua.add(i); ub.add(j); out.append((A_[i], B_[j]))
        return out
    ends = [(u, v, n, -1 - i) for i, (u, v, n) in enumerate(b.force)]; me = {f"{i}" for k, *_, i in b.parts if k == "ind"}; jobs = pair(ends, [q for q in big if q[2].split(".")[0] in me], 12.0); used = {q[3] for j in jobs for q in j}; jobs += pair([q for q in big if q[3] not in used], small, 5.5); used = {q[3] for j in jobs for q in j}; rest = [q for q in small if q[3] not in used]; jobs += pair(rest, rest, 6.0); used = {q[3] for j in jobs for q in j}; left = [q for q in loose if q[3] not in used]; far = [q for q in left if q[2].split(".")[0] in chip]; jobs += pair(far, far, 24.0)
    jobs.sort(key=lambda j: (j[0][3] >= 0) * 100 + math.hypot(j[0][0] - j[1][0], j[0][1] - j[1][1])); done = 0; miss = [q for q in left]; ren = {}
    def lay_(P_, net): g = LineString(P_).simplify(.03).buffer(TW / 2, 1, cap_style='flat', **MI); b.lines.append((g, net)); raster(occ, g.buffer(TW / 2 + GAP - .02, 1), nid(net))
    for a, c in jobs:
        n = nid(a[2]); m = nid(c[2]); occ[occ == m] = n; ids[c[2]] = n; W = _walk(occ, n, cell(a), cell(c), 60000)
        if W[0] < 0: miss += [q for q in (a, c) if q not in miss]; occ[occ == n] = n; continue
        ren[c[2]] = a[2]; miss = [q for q in miss if q is not a and q is not c]; pts = [((k // NC - C) * CELL, (k % NC - C) * CELL) for k in W]; lay_(pts, a[2]); done += 1
    s.pads = [(q, ren.get(n, n)) for q, n in s.pads]; H.pads = [(q, ren.get(n, n)) for q, n in H.pads]
    # a via for each pin that is left: short track out, ring, hole
    vr = VIA_R + GAP; K_ = int(vr / CELL) + 1; dsk = [(i, j) for i in range(-K_, K_ + 1) for j in range(-K_, K_ + 1) if i * i + j * j <= (vr / CELL) ** 2]; ok = lambda x, y, n: all(0 <= x + i < NC and 0 <= y + j < NC and occ[x + i, y + j] in (0, n) for i, j in dsk); drop = 0; b.rings = []
    def ring_(u, v, net): b.rings.append((disc(u, v, VIA_R, 2), net)); s.vias.append((rr(u, v, .26, .26, 0), net, False)); raster(occ, disc(u, v, VIA_R + TW / 2 + GAP - .02, 3), nid(net))
    for x, y, net, _ in miss:
        n = nid(ren.get(net, net)); c = cell((x, y))
        for i, j in sorted(((i, j) for i in range(-16, 17, 2) for j in range(-16, 17, 2) if 6 <= math.hypot(i, j) <= 17), key=lambda q: math.hypot(*q)):
            t = (c[0] + i, c[1] + j)
            if ok(*t, n):
                W = _walk(occ, n, c, t, 1500)
                if W[0] < 0: continue
                pts = [((k // NC - C) * CELL, (k % NC - C) * CELL) for k in W]; lay_(pts, ren.get(net, net)); ring_(*pts[0], ren.get(net, net)); drop += 1; break
    # stitching: ground vias where the pour is open, rows in the wide copper
    fo = np.zeros((NC, NC), np.int32); [raster(fo, q.buffer(VIA_R + .1, 2), 1, True) for q, _ in b.front.pads]; [raster(fo, disc(u, v, R + .4), 1, True) for u, v, r, R in H.plated]; [raster(fo, q.buffer(.4), 1, True) for q in H.free]; [raster(fo, disc(u, v, r + .4), 1, True) for u, v, r in H.round]
    def stitch(u, v, net="GND"):
        c = cell((u, v))
        if ok(*c, 0) and fo[c] == 0: ring_(u, v, net); return 1
        return 0
    k = sum(stitch(*P(r, rad(f))) for r, st in ((L.r_board - .6, 1.5), (FREE + .5, 2.2)) for f in np.arange(3, 177, deg(st / r))); k += sum(stitch(u + .4 * (int(v * 2) % 2), v) for v in np.arange(-3, 34, 1.3) for u in np.arange(-34, 34, 1.3) if math.hypot(u, v) > FREE + .3 and math.hypot(u, v) < L.r_board - 1.2 and v > -.05 * abs(u) - 1); k += sum(stitch(*P(r, rad(f))) for r in np.arange(FREE + .35, 21.6, .85) for f in np.arange(-176, -3, deg(.95 / r)))
    # wide copper: rows in the pours between the parts
    o2 = np.zeros((NC, NC), np.int32); [raster(o2, q.buffer(VIA_R + GAP, 2), 1, True) for q, _ in s.pads + H.pads]; [raster(o2, disc(u, v, R + .45), 1, True) for u, v, r, R in H.plated]; [raster(o2, q.buffer(.5), 1, True) for q in H.free]; m = 0
    for net, g in b.pours:
        if g.area > 60: g_ = g.buffer(-.45); shapely.prepare(g_)
        else: continue
        for r in np.arange(26.8, L.r_board - .4, .72):
            for f in np.arange(-177, -2, deg(.72 / r)):
                u, v = P(r, rad(f)); c = cell((u, v))
                if o2[c] == 0 and g_.contains(Point(u, v)): s.vias.append((rr(u, v, .26, .26, 0), net, False)); m += 1
    print(f"  tracks {done} of {len(jobs)}, pins down a via {drop} of {len(miss)}, ground vias {k}, power vias {m}")

FREE = 16.9                                                            # no copper plane inside this radius on any layer: 3 mm beyond the outermost turn, or the plane eats the signal
def coils(b):
    """the position sensor's windings, etched round the bore. Sending: three turns outside, then three inside wound the other way, each on two layers in series. Receiving: sine and cosine loops of two turns, one period round, crossing under each other on layer 2. Links to the chip run on layer 3."""
    b.l2, b.l3, b.force = [], [], []; st = lambda q, w=.12: LineString(q).simplify(.003).buffer(w / 2, 1, cap_style="square", **MI)
    def via(r, f, n): u, v = P(r, f); b.lines.append((disc(u, v, .16, 2), n)); b.l2.append(disc(u, v, .16, 2)); b.rear.vias.append((rr(u, v, .2, .2, 0), n, False)); return u, v
    def spiral(r0, r1, f0, way): t = np.linspace(0, 6 * pi, 200); return [P(r0 + (r1 - r0) * x / (6 * pi), f0 + way * x) for x in t]
    f0 = rad(50); o0, o1, i0, i1 = 13.06, 13.78, 9.84, 9.12
    b.lines += [(st(spiral(o0, o1, f0, 1) + [P(13.9, f0)]), "TX"), (st([P(9.02, f0)] + spiral(i1, i0, f0, -1)), "TX")]; b.l2 += [st([P(13.9, f0)] + spiral(o1, o0, f0, 1) + [P(i0, f0)] + spiral(i0, i1, f0, -1) + [P(9.02, f0)])]; via(13.9, f0, "TX"); via(9.02, f0, "TX")
    def out(r, f, n, k): f1 = rad(12 + 5.2 * k); via(r, f, n); q = P(14.62, f1); b.l3.append(st([P(r, f), P((r + 14.6) / 2 + .4, (f + f1) / 2), q], .14)); b.force.append((*q, n)); b.lines.append((disc(*q, .26, 2), n)); b.rear.vias.append((rr(*q, .2, .2, 0), n, False))
    out(12.94, f0 - rad(1.6), "TXA", 5); b.lines.append((st([P(12.94, f0 - rad(1.6)), P(o0, f0)]), "TX")); out(9.96, f0 - rad(1.8), "TXB", 4); b.lines.append((st([P(9.96, f0 - rad(1.8)), P(i0, f0)]), "TX"))
    rm, am, tn = 11.45, 1.17, .18; R_ = lambda x, ph, sg, k: rm + k + sg * am * sin(x - rad(22.5) + ph); n_ = 0
    for nm, ph, sg in (("RS", 0, 1), ("RS", 0, -1), ("RC", pi / 2, 1), ("RC", pi / 2, -1)):
        cut_ = [] if (nm, sg) == ("RS", 1) else [22.5, 202.5] if nm == "RS" else [67.5, 157.5, 247.5, 337.5] + ([112.5, 292.5] if sg < 0 else [])          # where this loop goes under another one
        for j, k in enumerate((-tn, tn)):
            dv = rad((4.4, 5.9)[j]); c = sorted(rad(x) for x in cut_); seg_ = [(a_ + dv, (c[(i + 1) % len(c)] + (2 * pi if i == len(c) - 1 else 0)) - dv) for i, a_ in enumerate(c)] or [(0, 2 * pi)]
            for a_, z_ in seg_: x = np.linspace(a_, z_, max(6, int((z_ - a_) / rad(4)))); b.lines.append((st([P(R_(q, ph, sg, k), q) for q in x], .1), nm))
            for a_ in c: b.l2.append(st([P(R_(q, ph, sg, k), q) for q in np.linspace(a_ - dv, a_ + dv, 5)], .1)); via(R_(a_ - dv, ph, sg, k), a_ - dv, nm); via(R_(a_ + dv, ph, sg, k), a_ + dv, nm)
        f = rad((36, 40, 30, 44)[n_]); out(R_(f, ph, sg, sg * tn), f, nm + "+-"[sg < 0], n_); n_ += 1

def tidy(g, r=.05, a=.4): g = g.buffer(-r, **MI).buffer(r, **MI); return unary_union([p for p in (g.geoms if hasattr(g, "geoms") else [g]) if p.geom_type == "Polygon" and p.area > a]).simplify(.008)
def copper(s, pours, area, lines, b_rings=()):
    """copper of one face, net by net: pads, tracks, power pours in their order, and ground in all that is left, GAP apart"""
    net = collections.defaultdict(list); [net[n].append(q) for q, n in s.pads]; [net[n].append(q) for q, n in lines + (b_rings if s.rear else [])]; net = {n: unary_union(q) for n, q in net.items()}; out = {}; done = []
    for n, g in pours + [("GND", area)]:
        far = [q for m, q in net.items() if m != n] + [q for m, q in done if m != n]; g = tidy(g.intersection(area).difference(unary_union(far).buffer(GAP, **MI))); done.append((n, g)); net[n] = unary_union([g, net[n]]) if n in net else g
    return net

def stack(S, b):
    """laminate, six copper layers, mask with its openings, gold, ink, vias"""
    H = b.H; edge = unary_union([disc(0, 0, L.r_board, 64), *H.stub]).difference(disc(0, 0, L.r_board_i, 32)).difference(unary_union(H.free)); inner = edge.buffer(-.3, 4); drill = [disc(u, v, r, 8 if r > .5 else 5) for u, v, r, _ in H.plated]; bore = unary_union([q.buffer(WALL) for q in drill] + [disc(*q, 6) for q in H.round]); via = [(q, n, u) for s in (b.rear, b.front) for q, n, u in s.vias]; vh = unary_union([q for q, *_ in via]); T_ = Z1 - Z0
    b.rear.pads += H.feet; b.rear.tin |= {id(q) for q, _ in H.feet}
    for s in (b.rear, b.front):
        for i, ((u, v, r, R), n) in enumerate(zip(H.plated, H.pnet)): q = disc(u, v, R, 8); s.pads.append((q, n)); s.hold.append(q); (H.solder[i] and s.tin.add(id(q)))
    b.rear.pads += H.pads + [(disc(*q, .5, 5), f"F{i}") for i, q in enumerate(b.fid)]; mats = {}
    for s, pours, lines in ((b.rear, b.pours, b.lines), (b.front, b.fpours, b.flines)):
        rear = s.rear; flip = (lambda g: g) if rear else (lambda g: g); M = R0 if rear else np.array([[1., 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, Z1], [0, 0, 0, 1]]); side = "rear" if rear else "front"
        clearf = unary_union([disc(*q, 1.05, 5) for q in b.fid]).difference(unary_union([disc(*q, .52, 5) for q in b.fid])); net = copper(s, pours, inner.difference(clearf if rear else Polygon()).difference(bore.buffer(.12)).difference(disc(0, 0, FREE, 32)), lines, b.rings); cu = unary_union(list(net.values())).intersection(inner.buffer(.05)); holes = unary_union([bore, vh]); pads = unary_union([q for q, _ in s.pads]); opened = unary_union([pads.buffer(OPEN, **MI)] + ([disc(*q, 1.0, 5) for q in b.fid] if rear else [])); tent = unary_union([hexa(q.centroid.x, q.centroid.y, .08) for q, n, u in via if not u])
        grow = cu.buffer(.03, **MI).intersection(edge); bare = edge.difference(unary_union([cu, opened, holes])); over = grow.difference(unary_union([opened, bore, tent])); k = 1 if rear else -1
        def put(name, sol, mat, job, **o): S.add(name, sol if rear else sol.mirror([0, 1, 0]), mat, [M] if rear else [F(0, 0)], job=job, explode=(0, 0, -1 if rear else 1), layer=1, **o)
        put("copper_" + side, ext(cu.difference(holes), -.09, -MASK - FILM), "copper_bare", f"outer copper, {side} face, 70 um: pads, tracks and wide pours that carry 60 A")
        put("solder_mask_" + side, ext(bare, -.09, -REL) + ext(over, -MASK - FILM, 0), "pcb_black", f"black solder mask on the {side} face, 20 um, open at every pad: keeps solder where it belongs, the copper's edges show through it")
        dry = unary_union([q for q, n in s.pads if id(q) not in s.tin] + [q for q in s.dry]); g = tidy(dry.intersection(cu).difference(holes), .015, .05); put("pad_film_" + side, ext(unary_union([q for q, n in s.pads if id(q) in s.tin]).difference(unary_union([bore, dry])), -MASK - FILM, -MASK), "solder", f"solder that has wetted every pad on the {side} face, right to its edge"); put("gold_" + side, ext(g, -MASK - FILM, -MASK + .008), "gold", f"nickel and gold flash on the open pads of the {side} face: keeps them clean until they are soldered or probed")
        ink = unary_union(s.ink).difference(unary_union([opened.buffer(.04), bore.buffer(.1), tent.buffer(.02)])).intersection(edge.buffer(-.15)); hi = grow.buffer(.0)
        if not ink.is_empty: put("legend_" + side, ext(ink.intersection(hi), 0, INK) + ext(ink.difference(hi), -REL, INK), "silkscreen", f"white legend on the {side} face: reference names, pin 1 dots, phase letters, polarity, board number")
        mats[side] = cu
    co = edge.difference(unary_union([bore, vh])); CI = CU / 2; t = (T_ - .18 - 4 * CI) / 5; body = ext(co, -(T_ - .09), -.09); planes = []
    for i, (nm, own) in enumerate((("ground", None), ("supply", "VBUS"), ("phase", "P"), ("ground", None))):
        h1 = -.09 - (i + 1) * t - i * CI; far = unary_union([q for q, n, _ in via if (n != "GND" if own is None else n != "VBUS" if own == "VBUS" else n not in PHASE)] + [disc(u, v, r + .03, 6) for (u, v, r, _), n in zip(H.plated, H.pnet) if (n != "GND" if own is None else n != "VBUS" if own == "VBUS" else n not in PHASE)]); g = inner.difference(unary_union([far.buffer(.18, **MI), bore, vh]))
        if own == "P": g = g.difference(unary_union([LineString([P(8, rad(f)), P(38, rad(f))]).buffer(.15) for f in (-63, -118, 178, 2)]))
        g = tidy(g.difference(disc(0, 0, FREE, 32)), .04); planes.append((nm, ext(g, h1 - CI, h1)))
    lay_z = lambda i: -.09 - (i + 1) * t - i * CI; l2 = ext(unary_union(b.l2).difference(unary_union([bore, vh])), lay_z(0) - CI, lay_z(0)); l3 = ext(unary_union(b.l3).difference(unary_union([bore, vh])), lay_z(1) - CI, lay_z(1))
    S.add("coil_layer_2", l2, "copper_bare", [R0], job="second layer of the position coils: the sending turns go on in series here, the receiving loops pass under each other", explode=(0, 0, -1), layer=1); S.add("coil_layer_3", l3, "copper_bare", [R0], job="links on layer 3 from the coils out to the position chip", explode=(0, 0, -1), layer=1)
    S.add("laminate", less(body, l2, l3, *[q for _, q in planes]), "glass_fibre", [R0], job="glass epoxy core of the six layer board, 1.2 mm in all: carries parts and copper", explode=(0, 0, -1), layer=1)
    for i, (nm, q) in enumerate(planes): S.add(f"plane_{i + 2}_{nm}", q, "copper_bare", [R0], job=f"inner copper layer {i + 2}: the {nm} plane, spreads current and heat", explode=(0, 0, -1), layer=1)
    vb = [ext(unary_union([q.difference(q.buffer(-WALL)) for q, n, _ in via[i::4]]), -(T_ - MASK - FILM - .002), -MASK - FILM - .002) for i in range(4)]; S.add("via_field", vb, "copper_bare", [R0], job=f"plated holes, {len(via)} in all: take heat and current through the board", explode=(0, 0, -1), layer=1)
    S.add("plated_hole", ext(unary_union([q.buffer(WALL).difference(q) for q in drill]), -(T_ - .008), -.008), "gold", [R0], job="plated walls of the screw, lead and plug holes, gold on copper", explode=(0, 0, -1), layer=1)
    return len(via)

def last_caps(b):
    """whatever is still missing of the bus capacitors takes the first free place on the board, bridge side first"""
    want = len(CAD.board_parts(L)["capacitor"]) - len(b.K["cap_1210"].places); spots = sorted(((r_, f) for r_ in np.arange(15.6, L.r_board, .4) for f in range(-180, 180, 2)), key=lambda q: abs((q[1] + 90 + 180) % 360 - 180))
    for r_, f in spots:
        if want <= 0: return
        for t in (0, pi / 2): want -= bool(want > 0 and b.put("cap_1210", *P(r_, rad(f)), rad(f) + t, "C", tag=False, nets={0: "VBUS", 1: "GND"}, quiet=True))
def legend_first(b):
    """the words a fitter needs get their room before the small parts"""
    for i, two in enumerate(b.H.leads):
        u, v = (two[0][0] + two[1][0]) / 2, (two[0][1] + two[1][1]) / 2; f = math.atan2(v, u)
        any(b.word(PHASE[i], *P(RL + .2, f + k * 3.75 / RL), f + pi / 2, h, h * .15, reach=3.0) for h in (1.25, 1.0) for k in (1, -1))
    for (rw, f, v, e), t in zip(b.H.wires, ("+", "-", "H", "L")): u_, v_ = at(Point(e + 1.35, v), 0, 0, f).coords[0]; b.word(t, u_, v_, 0, .9, .15, reach=1.8)
    b.rear.ink.append(at(letters("DWG 26 V7  SN 0007", .75, .11), 0, 11.4))          # over the coils, where no part may stand
    for t, u, v, r, h in (("J1 IN", *P(26.0, rad(123)), rad(17), .7), ("J2 OUT", 11.5, 24.2, rad(-17), .7), ("SWD", 9.6, 19.8, pi / 2, .7), ("TH", *P(L.r_board - .9, rad(FJ3 + 7)), rad(FJ3 - 90), .75), ("48V", 25.4, -2.6 + 1.2, 0, .7)): b.word(t, u, v, r, h, h * .15, reach=3)
def code(b, u, v, m=.21):
    """square code on the front: board, version and number, light squares printed"""
    import cv2
    q = cv2.QRCodeEncoder.create().encode("DWG 26 V7 SN 0007"); n = len(q); a = n * m / 2; g = sbox(u - a, v - a, u + a, v + a)
    if b.front.free(g): b.front.taken.append(g); b.front.ink.append(unary_union([sbox(u + a - (j + 1) * m, v + a - (i + 1) * m, u + a - j * m + 1e-4, v + a - i * m + 1e-4) for i in range(n) for j in range(n) if q[i, j] > 127]))
def legend(b):
    """what the ink says"""
    code(b, 0, 31.6)
    for t, u, v, r, h in (("FRONT", 0, 21.0, 0, 1.1), ("HEAT PAD 0.5", 0, -33.0, 0, 1.0), ("J1", -24, 27.5, rad(17), 1.2), ("J2", 24, 27.5, rad(-17), 1.2)): b.word(t, u, v, r, h, h * .14, reach=4, front=True)
    for i, two in enumerate(b.H.leads): u, v = (two[0][0] + two[1][0]) / 2, (two[0][1] + two[1][1]) / 2; f = math.atan2(v, u); b.word(PHASE[i], *P(RL + .1, f + 2.9 / RL), f + pi / 2, 1.4, .2, front=True)
    q = min(30.9 * L.R / 40, R_BOARD_SCREW - 2.9) + .2; b.front.ink.append(arc(q, q + .15, rad(-175), rad(-5), 40))
    for t in sorted(b.tags, key=lambda t: -t[5][0] * t[5][1]): b.tag(*t)

def hardware(S, b):
    H = b.H; body, pins, holes, tails, pegs = xt30_half(); pl = [B(0, 0, ang(a)) for a in A["plugs"]]
    S.add("bus_plug", body, "plastic_yellow", pl, job="XT30PW(2+2) socket half: power and signal in one plug, one in from the thigh, one out to the next joint", cut="yes", explode=(0, -1, 0), layer=3); S.add("bus_plug_pins", pins, "gold", pl, job="gold plated brass pins: two of 2.0 mm for the bus, two of 0.9 mm for the signal, bent down through the board", cut="whole", explode=(0, -1, 0), layer=3)
    cone = [rev([(t, -.02), (t + .5, -.02), (t + .3, .06), (t + .12, .22), (t + .01, .4), (t, .4)], 20).translate([x, y, 0]) + ring(t, t + .1 - WALL, -(Z1 - Z0) + .02, 0, 20).translate([x, y, 0]) for (x, y, r), t in zip(holes, tails)]; S.add("bus_plug_solder", union(cone) - pins, "solder", pl, job="solder that fills the plug's holes and climbs its pins", cut="whole", explode=(0, 0, -1), layer=1)
    S.add("board_screw", cap_screw("M2", L.S("board")["len"] if False else 3.0), "steel_black_oxide", [B(*P(R_BOARD_SCREW, ang(a)), hand(i, 26), .3) for i, a in enumerate(A["board_screws"])], job="M2x3 ISO 4762: holds the board on the housing's four bosses and squeezes the heat pad", cut="whole", explode=(0, 0, -1), layer=4)
    S.add("board_washer", washer(2.2, 4.5, .3), "steel_stainless", [B(*P(R_BOARD_SCREW, ang(a)), 0, -.008) for a in A["board_screws"]], job="M2 washer: spreads the screw's push over the gold ring", cut="whole", explode=(0, 0, -1), layer=3)
    r = .62; g = np.random.default_rng(9); spots = [q for two in H.leads for q in two]; q = np.array(around(28))
    for i in range(3):                                                  # three different cones, two of each: hand work
        w = 1 + sum(g.uniform(.01, .035) * np.cos(k * q + g.uniform(0, 6)) for k in (2, 3, 5)); up = 1 + g.uniform(-.12, .2); t = g.uniform(-.05, .05, 2); R = [(1.09, -MASK), (1.09, .03), (1.02, .07), (.86, .17), (.75, .33), (r + .05, .5), (r + .004, .58)]
        cone = loft([np.stack([np.clip(x * (w if 0 < j < 6 else 1), r + .004, 1.1) * np.cos(q) + t[0] * z, np.clip(x * (w if 0 < j < 6 else 1), r + .004, 1.1) * np.sin(q) + t[1] * z, np.full(28, z * (up if z > .1 else 1))], 1) if isinstance(w, np.ndarray) else None for j, (x, z) in enumerate(R)])
        S.add("lead_solder", cone + cyl(.74, -(Z1 - Z0) + .02, 0, n=28) - cyl(r, -3, 3, n=28), "solder", [B(*p, a) for p, a in zip(spots[i::3], (0, 2.4))], job="solder cone round the end of a phase lead, through the whole hole: 60 A pass here", cut="yes", explode=(0, 0, -1), layer=2)
    for rw, f, v, e in H.wires:
        if rw < .5: continue
        s, so, foot = saddle(rw, WIRE_H); u, w = at(Point(e - 4.0, v), 0, 0, f).coords[0]; S.add("wire_saddle", s, "brass", [B(u, w, f)], job="strain clamp over an ankle wire: the pull of the wire ends here and not in its solder", cut="whole", explode=(0, 0, -1), layer=2); S.add("wire_saddle_solder", so - s, "solder", [B(u, w, f)], job="solder at both feet of the strain clamp", cut="whole", explode=(0, 0, -1), layer=2)
    m = next((q for q in b.parts if q[0] == "mcu"), None); q = np.array(around(18)); m and S.add("test_mark", loft([np.stack([k * (1 + .06 * np.cos(3 * q)) * np.cos(q), k * (.8 + .05 * np.sin(2 * q)) * np.sin(q), np.full(18, z)], 1) for k, z in ((.52, 0), (.5, .02), (.36, .035))]), "paint_green", [B(*at(Point(2.45, -2.4), m[1], m[2], m[3]).coords[0], .4, .557)], job="green ink dot, put on by hand after the bench test of the board", cut="whole", explode=(0, 0, -1), layer=3)
    S.add("heat_pad", sector(L.r_board_i + 6.2, min(30.9 * L.R / 40, R_BOARD_SCREW - 2.9), rad(5), rad(175), Z1, L.z_bh0, 64), "rubber_grey", job="silicone heat pad 0.5 mm, 6 W/mK: takes the heat of the switches into the bulkhead", explode=(0, 0, 1), layer=1)

def near(b, u, v, d): return [move(q, T(*M)) for M, q in ((( U, V, 0, rot), q) for K in b.K.values() for U, V, rot in getattr(K, "real", [])[:len(K.places) - K.front] if math.hypot(U - u, V - v) < d for n, q, *_ in K.solids if not n.endswith(("_mark", "_code", "_glass")))]
def dab(r, h, seed, n=22):
    """one drop of thick paste: uneven foot, round top"""
    g = np.random.default_rng(seed); q = np.array(around(n)); w = r * (1 + sum(g.uniform(.03, .11) * np.cos(k * q + g.uniform(0, 6)) for k in (2, 3, 5))); sh = g.uniform(-.12, .12, 2) * r
    return loft([np.stack([w * k * np.cos(q) + sh[0] * z / h, w * k * np.sin(q) + sh[1] * z / h, np.full(n, z)], 1) for k, z in ((.93, 0), (1., .12 * h), (.95, .4 * h), (.78, .72 * h), (.5, .92 * h), (.2, h))])
def wetwork(S, b):
    """what the hand leaves: silicone at the tall parts, flux round the hand soldered joints, a thin clear coat drawn up at the chips"""
    one = lambda n: next((q[1:3] for q in b.parts if q[0] == n), None); caps = [q for q in b.parts if q[0] == "cap_1210"]; spots = [(q[0] + x, q[1] + y, r, h) for n, x, y, r, h in (("inductor", 2.5, 2.3, 1.0, 1.5), ("inductor", -2.4, -2.4, .95, 1.3), ("tvs", -1.95, .3, .8, 1.5), ("tvs", 1.9, -.6, .75, 1.2), ("choke", 1.7, 1.2, .6, 1.1)) for q in [one(n)] if q]
    done = set()
    for i, a in enumerate(caps):
        for j, c in enumerate(caps[:i]):
            d = math.hypot(a[1] - c[1], a[2] - c[2])
            if d < 5.4 and i not in done and j not in done: done |= {i, j}; spots.append(((a[1] + c[1]) / 2, (a[2] + c[2]) / 2, .5 * (d - 2.4) + .35, 1.5 + .12 * (i % 4)))
    out = []
    for i, (u, v, r, h) in enumerate(spots):
        q = move(dab(r, h, i), T(u, v)); q = less(q, near(b, u, v, r + 4.5)); q = [c for c in q.decompose() if c.volume() > .05]; out += q
    out and S.add("silicone_dab", out, "plastic_white", [R0], job="dab of white silicone that ties the tall parts to each other and to the board, so shaking cannot tire their solder", cut="whole", explode=(0, 0, -1), layer=2)
    g = np.random.default_rng(5); film = []; op = unary_union([q for q, _ in b.rear.pads]).buffer(OPEN + .01, **MI); no = unary_union([at(sbox(-b.K[k].room[0] / 2 + .1, -b.K[k].room[1] / 2 + .1, b.K[k].room[0] / 2 - .1, b.K[k].room[1] / 2 - .1), u, v, rot) for k, u, v, rot, f, i in b.parts if not f] + b.H.free + [disc(0, 0, L.r_board_i + .1, 32)])
    for u, v, R in [(*q, 1.7) for two in b.H.leads for q in two] + [(*at(Point(e - .3, v), 0, 0, f).coords[0], 2.0 if rw > .5 else 1.4) for rw, f, v, e in b.H.wires]:
        q = np.array(around(26)); w = R * (1 + sum(g.uniform(.04, .13) * np.cos(k * q + g.uniform(0, 6)) for k in (2, 3, 4, 7))); film.append(Polygon(np.stack([u + w * np.cos(q), v + w * np.sin(q)], 1)))
    film = unary_union(film).intersection(disc(0, 0, L.r_board - .1, 48)).difference(unary_union([op, no] + b.rear.ink)); S.add("flux_stain", ext(tidy(film, .04), 0, .006), "oil_film", [R0], job="thin brown film of flux left round the joints soldered by hand", cut="whole", explode=(0, 0, -1), layer=1)
    skins = []
    for i, two in enumerate(b.H.leads):                                 # the coat was put on before the leads were soldered: the heat has lifted its edge, a thin clear skin that stands off the board
        u, v = (two[0][0] + two[1][0]) / 2, (two[0][1] + two[1][1]) / 2; f = math.atan2(v, u); q = np.array(around(56)); w = 1 + sum(g.uniform(.02, .07) * np.cos(k * q + g.uniform(0, 6)) for k in (2, 3, 5, 9)); up = .06 + .05 * np.cos(3 * q + i) + .03 * np.cos(7 * q); X = lambda k, z: np.stack([1.72 * w * k * np.cos(q), 2.75 * w * k * np.sin(q), z], 1)
        sk = move(loft([X(1.10, np.full(56, .001)), X(1.0, np.full(56, .012)), X(.9, .02 + up), X(.88, .034 + up), X(.99, np.full(56, .026)), X(1.10, np.full(56, .012))], close=True), T(u, v, 0, f)); sk = less(sk, near(b, u, v, 9) + [cyl(1.13, -1, 1, *p, n=24) for p in two]) ^ cyl(L.r_board - .05, -1, 2, n=128); skins += [c for c in sk.decompose() if c.volume() > .004]
    skins and S.add("coat_lifted", skins, "oil_film", [R0], job="clear coat that came up where the iron was: a loose curled edge round the phase leads", cut="whole", explode=(0, 0, -1), layer=1)
    q = np.linspace(0, 1, 4); w = .34; h = .3; prof = [(0, 0), (w, 0)] + [(w * (1 - t) ** 2, h * t ** 2) for t in q[1:]]; co = []
    for k in ("mosfet", "brake"):
        K = b.K[k]; l_, w_ = (6.15, 5.15) if k == "mosfet" else (3.3, 3.3); m = prism_y([(x, z + .001) for x, z in prof], -l_ / 2 + .45, l_ / 2 - .7); f = less(union([move(m, T(0, s_ * w_ / 2, 0, s_ * pi / 2)) for s_ in (1, -1)]), [q for n, q, *_ in K.solids if not n.endswith("_mark")]); S.add("coating_edge", f, "oil_film", K.places, job="clear protective coat, drawn up in a small hollow round where board and package meet", cut="whole", explode=(0, 0, -1), layer=2)

def power(b):
    """wide copper for bus, phases and shunts"""
    s = lambda ri, ro, a, c: arc(ri, ro, rad(a), rad(c)); ph = {PHASE[0]: [s(26.3, 36.2, -62.3, -34.2), s(20.9, 23.0, -33.4, -6)], PHASE[1]: [s(26.3, 36.2, -117.5, -90.2), s(29.0, 36.2, -94.5, -85), s(20.9, 23.0, -89.6, -62.8)], PHASE[2]: [s(26.3, 36.2, -145.8, -118), s(20.9, 23.0, -174, -146.6)]}
    b.pours = [(n, g) for n, q in ph.items() for g in q] + [("SH" + PHASE[0], s(17.6, 23.0, -62, -46)), ("SH" + PHASE[1], s(17.6, 23.0, -117.5, -98)), ("SH" + PHASE[2], s(17.6, 23.0, -134, -118.3)), ("VBUS", unary_union([s(26.3, 36.2, -33.8, -3), s(26.3, 36.2, -84, -62.8), s(26.3, 36.2, -176, -146.4)])), ("VBUS", at(sbox(24, -7.6, 30, 1.5), 0, 0, ang(A["plugs"][0]))), ("VBUS", at(sbox(24, -7.6, 30, 1.5), 0, 0, ang(A["plugs"][1])))]
    b.fpours = [(n, arc(15, 36.2, rad(a), rad(c))) for n, a, c in (("VBUS", -33.8, -3), (PHASE[0], -62.3, -34.2), ("VBUS", -89.8, -62.8), (PHASE[1], -117.5, -90.2), (PHASE[2], -145.8, -118), ("VBUS", -176, -146.4))]

def build(S, L):
    import time; t0 = [time.process_time()]; lap = lambda: (print(f'  {time.process_time() - t0[0]:.1f}', end=''), t0.__setitem__(0, time.process_time()))
    b = Bench(); K = b.K; K["shunt"] = shunt_kind(); K["inductor"] = inductor_kind(); K["crystal"] = crystal_kind(); K["led"] = led_kind(); K["jst6"] = jst_kind(6); q = jst_kind(4); K["jst4"] = Kind(q.pads, q.room, [], silk=[LineString([(-3, -1.0), (-3, -2.1), (-2.3, -2.1)]), LineString([(3, -1.0), (3, -2.1), (2.3, -2.1)]), LineString([(-2.6, 2.1), (2.6, 2.1)])]); K["header"] = header_kind(); K["tp"] = testpoint_kind(.5); K["choke"] = choke_kind()
    K["tvs"] = diode_kind("surge_clamp", 4.5, 3.6, 2.3, 5.4, 2.0, "SMBJ58A, 600 W, SMB: takes short spikes that come in on the cable. It lets 94 V through at full current, so it does not guard the 80 V switches; the trip at 64 V does", ["SMBJ", "58A"]); K["sod"] = diode_kind("diode", 2.7, 1.6, 1.1, 3.6, .9, "Schottky diode, SOD-123: gate supply and converter", ["S14"]); K["sod3"] = diode_kind("small_diode", 1.7, 1.25, .9, 2.5, .3, "signal diode, SOD-323: clamps a sense line", ["T4"])
    place(b); more_caps(b); last_caps(b); legend_first(b); lap(); rows(b); lap(); legend(b); lap(); power(b); coils(b); route(b); lap(); n = stack(S, b); lap(); hardware(S, b); wetwork(S, b); lap()
    for nm, k in K.items():
        for n, s, m, j, o in k.solids:
            if k.places: S.add(n, s, m, k.places, job=j, cut="whole", explode=(0, 0, 1 if k.front == len(k.places) else -1), layer=2, note="" if nm in LISTED else "part chosen here, not in parts.csv", **o)
    print({k: len(v.places) for k, v in K.items()}, "no room for", dict(b.drop)); print("  smaller board, left out:", ", ".join(b.out) or "nothing", f"; bus capacitors {len(K['cap_1210'].places)}, bridge switches {len(K['mosfet'].places)}") if not OWN else None
