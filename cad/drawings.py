#!/usr/bin/env python
"""python cad/drawings.py [names] [--design FILE --spec FILE --out DIR]      one A3 sheet per made part, the assembly section and the interface sheet, as SVG

Nothing is drawn by hand: the views are slices of the solids, the sizes are read off those slices, and the fits come from FITS below, so every sheet follows design/knee.json.
Diameters are measured on the solid; lengths run from the left face of the part, which is 0."""
import html, json, math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from shapely.geometry import LineString, MultiLineString, Polygon
from shapely.ops import unary_union, linemerge
import export
from look import solid
from layout import Layout, ROOT, load, mech_for, pi, cos, sin
FONT = "font-family='Inter, DejaVu Sans, Arial, sans-serif'"
STEPS = [3, 6, 10, 18, 30, 50, 80, 120]                                    # mm, upper ends of the ISO 286-1 size steps
IT = {5: [4, 5, 6, 8, 9, 11, 13, 15], 6: [6, 8, 9, 11, 13, 16, 19, 22], 7: [10, 12, 15, 18, 21, 25, 30, 35], 8: [14, 18, 22, 27, 33, 39, 46, 54]}      # um, ISO 286-1
DEV = {"f": [-6, -10, -13, -16, -20, -25, -30, -36], "g": [-2, -4, -5, -6, -7, -9, -10, -12], "h": [0] * 8}       # um, upper deviation of the shaft
LOW = {"k": [0, 1, 1, 1, 2, 2, 2, 3], "m": [2, 4, 6, 7, 8, 9, 11, 13], "r": [10, 15, 19, 23, 28, 34, None, None], "s": [14, 19, 23, 28, 35, 43, None, None]}   # um, lower deviation; r and s split above 50 mm
UPN = {6: [-4, -5, -7, -9, -11, -12, -14, -16]}                            # um, N6 holes, upper deviation

def limits(d, c):
    """(lower, upper) in um for a size and class such as 77, 'g6'."""
    i = next(k for k, s in enumerate(STEPS) if d <= s); g = int(c[1:]); w = IT[g][i]; l = c[0]
    if l == "H": return 0, w
    if l == "F": return -DEV["f"][i], -DEV["f"][i] + w
    if l == "N": return UPN[g][i] - w, UPN[g][i]
    if l in DEV: return DEV[l][i] - w, DEV[l][i]
    v = LOW[l][i]
    if v is None: v = {("r", 6): 41 if d <= 65 else 43, ("s", 6): 53 if d <= 65 else 59}.get((l, i)) or {"r": 51, "s": 71}[l]
    return v, v + w


# ------------------------------------------------------------ geometry
AX = np.array([[1, 0, 0], [0, 0, 1], [0, -1.0, 0]])
def rot(a): c, s = cos(a), sin(a); return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1.0]])
def polys(cs):
    """Manifold cross-section to one shapely shape."""
    out = []
    for p in cs.decompose():
        r = sorted((np.asarray(q) for q in p.to_polygons()), key=lambda q: -abs(Polygon(q).area)); out.append(Polygon(r[0], [q for q in r[1:]]).buffer(0))
    return unary_union(out) if out else Polygon()

class Body:
    def __init__(s, shape, tol=0.01, ang=0.12):
        ms = []
        for q in shape.solids(): v, n, t = export.mesh(q, tol, ang); ms.append((v, t))
        s.v = np.concatenate([v for v, t in ms]); k = np.cumsum([0] + [len(v) for v, t in ms]); s.t = np.concatenate([t + o for (v, t), o in zip(ms, k)])
        import manifold3d as mf
        s.m = [solid(v, t) for v, t in ms]; s.m = s.m[0] if len(s.m) == 1 else mf.Manifold.batch_boolean(s.m, mf.OpType.Add)
        s.z0, s.z1 = s.v[:, 2].min(), s.v[:, 2].max(); s.R = np.hypot(s.v[:, 0], s.v[:, 1]).max(); s.rmin = np.hypot(s.v[:, 0], s.v[:, 1]).min()
    def half(s, a):
        """Section on the half plane at angle a, as (z, r)."""
        M = np.c_[AX @ rot(a), [0, 0, 0]]; g = polys(s.m.transform(M).slice(1e-4))                   # x = r, y = z
        g = g.intersection(Polygon([(0, -500), (500, -500), (500, 500), (0, 500)])); from shapely import affinity; return affinity.affine_transform(g, [0, 1, 1, 0, 0, 0])
    def at(s, z): return polys(s.m.slice(z))

def rings(g):
    for p in getattr(g, "geoms", [g]):
        if p.is_empty or p.geom_type != "Polygon": continue
        yield np.array(p.exterior.coords)
        for q in p.interiors: yield np.array(q.coords)

def edges(g):
    """Straight edges of a (z, r) section: cylinders as (r, z0, z1), faces as (z, r0, r1)."""
    cyl, fac = [], []
    for c in rings(g.simplify(0.003)):
        for (z0, r0), (z1, r1) in zip(c[:-1], c[1:]):
            if abs(r1 - r0) < 0.004 and abs(z1 - z0) > 0.25: cyl.append((round((r0 + r1) / 2, 2), min(z0, z1), max(z0, z1)))
            if abs(z1 - z0) < 0.004 and abs(r1 - r0) > 0.15: fac.append((round((z0 + z1) / 2, 2), min(r0, r1), max(r0, r1)))
    return cyl, fac

def round_features(b, n=7):
    """Diameters and faces that are there at most angles: the turned ones."""
    S = [edges(b.half(0.137 + 2 * pi * i / n)) for i in range(n)]; out = []
    for k in (0, 1):
        got = {}
        for i, e in enumerate(S):
            for v, p, q in e[k]: got.setdefault(v, {}).setdefault(i, []).append((p, q))
        keep = []
        for v in sorted(got):
            near = {i for w in got if abs(w - v) < 0.025 for i in got[w]}
            if len(near) >= n - 2 and not (keep and abs(keep[-1][0] - v) < 0.03):
                sp = [x for i in got[v] for x in got[v][i]]; keep.append((v, min(x[0] for x in sp), max(x[1] for x in sp)))
        out.append(keep)
    return out


# ------------------------------------------------------------ paper
class Sheet:
    def __init__(s, w=420, h=297): s.w, s.h, s.o = w, h, []
    def add(s, x): s.o.append(x)
    def line(s, x0, y0, x1, y1, w=0.18, c="#111", dash=None, cap="butt"): s.add(f"<line x1='{x0:.2f}' y1='{y0:.2f}' x2='{x1:.2f}' y2='{y1:.2f}' stroke='{c}' stroke-width='{w}'{f' stroke-dasharray=\"{dash}\"' if dash else ''} stroke-linecap='{cap}'/>")
    def text(s, x, y, t, size=2.6, anchor="start", rotate=None, w=400, c="#111"): s.add(f"<text x='{x:.2f}' y='{y:.2f}' font-size='{size}' text-anchor='{anchor}' font-weight='{w}' fill='{c}'{f' transform=\"rotate({rotate} {x:.2f} {y:.2f})\"' if rotate else ''}>{html.escape(str(t))}</text>")
    def path(s, g, f, fill="none", w=0.3, c="#111"):
        d = "".join("M" + "L".join(f"{x:.2f} {y:.2f}" for x, y in (f(*p) for p in r[:-1])) + "Z" for r in rings(g))
        if d: s.add(f"<path d='{d}' fill='{fill}' fill-rule='evenodd' stroke='{c}' stroke-width='{w}' stroke-linejoin='round'/>")
    def lines(s, g, f, w=0.18, c="#111", dash=None):
        for l in getattr(g, "geoms", [g]):
            if l.is_empty or l.geom_type != "LineString": continue
            s.add(f"<path d='M{'L'.join(f'{x:.2f} {y:.2f}' for x, y in (f(*p) for p in l.coords))}' fill='none' stroke='{c}' stroke-width='{w}'{f' stroke-dasharray=\"{dash}\"' if dash else ''}/>")
    def arrow(s, x, y, a, c="#111"):
        q = lambda d, e: f"{x + d * cos(a) - e * sin(a):.2f},{y + d * sin(a) + e * cos(a):.2f}"; s.add(f"<polygon points='{x:.2f},{y:.2f} {q(-2.0, .33)} {q(-2.0, -.33)}' fill='{c}'/>")
    def wrap(s, x, y, t, width, size=2.4, lead=3.4, **k):
        """Text in lines no wider than width (mm), returns the next y."""
        n = max(8, int(width / (size * 0.53))); 
        for par in str(t).split("\n"):
            cur = ""
            for w in par.split():
                if len(cur) + len(w) + 1 > n and cur: s.text(x, y, cur, size, **k); y += lead; cur = w
                else: cur = (cur + " " + w).strip()
            s.text(x, y, cur, size, **k); y += lead
        return y
    def save(s, p, title):
        d = "<defs><pattern id='h' width='1.5' height='1.5' patternUnits='userSpaceOnUse' patternTransform='rotate(45)'><rect width='1.5' height='1.5' fill='#f2f2ef'/><line x1='0' y1='0' x2='0' y2='1.5' stroke='#777' stroke-width='0.18'/></pattern></defs>"
        p.write_text(f"<svg xmlns='http://www.w3.org/2000/svg' width='{s.w}mm' height='{s.h}mm' viewBox='0 0 {s.w} {s.h}' {FONT}><title>{html.escape(title)}</title>{d}<rect width='{s.w}' height='{s.h}' fill='#fff'/>" + "\n".join(s.o) + "</svg>")

SCALES = [(20, "20:1"), (10, "10:1"), (8, "8:1"), (5, "5:1"), (4, "4:1"), (3, "3:1"), (2, "2:1"), (1.5, "1.5:1"), (1, "1:1")]
num = lambda x: f"{x:.2f}".rstrip("0").rstrip(".")

def frame(S, L, no, total, title, sub, rows, scale):
    S.add(f"<rect x='8' y='8' width='{S.w - 16}' height='{S.h - 16}' fill='none' stroke='#111' stroke-width='0.5'/>")
    x0, y0, w = S.w - 8 - 172, S.h - 8 - 58, 172; S.add(f"<rect x='{x0}' y='{y0}' width='{w}' height='58' fill='#fff' stroke='#111' stroke-width='0.35'/>")
    S.text(x0 + 3, y0 + 7, title, 5, w=600); S.text(x0 + 3, y0 + 11.6, sub, 2.5, c="#444"); S.line(x0, y0 + 14, x0 + w, y0 + 14); y = y0 + 18
    for k, v in rows:
        S.text(x0 + 3, y, k, 2.3, c="#555"); y = max(y + 3.5, S.wrap(x0 + 25, y, v, w - 27, 2.4, 3.1) + 0.4)
    yb = S.h - 8 - 3; S.line(x0, yb - 4.4, x0 + w, yb - 4.4); S.text(x0 + 3, yb, f"Sheet {no} of {total}", 2.4); S.text(x0 + 34, yb, f"Scale {scale}", 2.4); S.text(x0 + 60, yb, f"{L.k.get('name', 'remix')}, version {L.k.get('version', '')}", 2.4); S.text(x0 + w - 3, yb, "mm. Computed drawing: nothing here has been made yet", 2.4, "end")

KNOWN = []             # radii of the layout: a diameter read off a facetted section is shown as the number it was drawn with

def nominal(r, c, fits):
    """The size to print: the nominal of its fit, else the layout's own number when it lies within 0.008 mm."""
    a = [d for d, k, *_ in fits if k == c and abs(d - 2 * r) < 0.09]
    return a[0] if c and a else 2 * min((v for v in KNOWN if abs(v - r) < 0.008), key=lambda v: abs(v - r), default=r)


def dims(S, b, f, zc, x0, x1, yt, yb, fit, fits=()):
    """Diameters stacked left and right, running lengths under the view."""
    D, F = round_features(b); mid = (b.z0 + b.z1) / 2; left, right = [], []
    D = [d for d in D if d[0] > 0.3 and (d[2] - d[1] > 0.3)]
    for r, z0, z1 in D: (left if (z0 + z1) / 2 < mid else right).append((r, z0, z1))
    while len(left) - len(right) > 1: right.append(left.pop(min(range(len(left)), key=lambda i: mid - (left[i][1] + left[i][2]) / 2)))
    while len(right) - len(left) > 1: left.append(right.pop(min(range(len(right)), key=lambda i: (right[i][1] + right[i][2]) / 2 - mid)))
    for side, sgn, X in ((left, -1, x0), (right, 1, x1)):
        for i, (r, z0, z1) in enumerate(sorted(side)):
            x = X + sgn * (6 + 6.2 * i); z = z0 if sgn < 0 else z1; zx, yu = f(z, r); _, yd = f(z, -r); S.line(zx + sgn * 0.8, yu, x + sgn * 1.2, yu, 0.09, "#667"); S.line(zx + sgn * 0.8, yd, x + sgn * 1.2, yd, 0.09, "#667")
            S.line(x, yu, x, yd, 0.13); 
            if yd - yu > 5: S.arrow(x, yu, -pi / 2); S.arrow(x, yd, pi / 2)
            c = next((q for k, q in fit.items() if abs(k - r) < 0.035), ""); t = f"⌀{num(nominal(r, c, fits))}{' ' + c if c else ''}"
            tl = len(t) * 1.45; ty = (yu + yd) / 2 if yd - yu > tl + 4 else yu - 2 - tl / 2; S.add(f"<rect x='{x - 1.5:.2f}' y='{ty - tl / 2 - .6:.2f}' width='3' height='{tl + 1.2:.2f}' fill='#fff'/>"); S.text(x + 0.9, ty, t, 2.5, "middle", -90, 600 if c else 400)
    zs = [z for z, a, c in F]; pos = []                                       # running lengths, spread so the numbers do not sit on each other
    for z in zs:
        x = f(z, 0)[0]; pos.append(max(x, pos[-1] + 3.1) if pos else x)
    if pos: sh = max(0, (pos[-1] - f(zs[-1], 0)[0]) / 2); pos = [p - sh for p in pos]; pos = [p if i == 0 else p for i, p in enumerate(pos)]
    base = yb + 5
    for z, p in zip(zs, pos): x = f(z, 0)[0]; S.line(x, yb + 0.8, x, base, 0.09, "#667"); S.line(x, base, p, base + 4, 0.09, "#667"); S.line(p, base + 4, p, base + 6, 0.09, "#667"); S.text(p + 0.9, base + 7, num(z - b.z0) if z - b.z0 > 0.004 else "0", 2.4, "end", -90)
    return base + 18

def section(S, b, a0, a1, f, w=0.32):
    """Cut view: upper half at a0, lower half at a1, with the edges of round faces seen behind."""
    from shapely import affinity
    up, dn = b.half(a0), affinity.scale(b.half(a1), 1, -1, origin=(0, 0)); g = unary_union([up, dn]); _, F = round_features(b); solid_ = g.buffer(0.01)
    for z, r0, r1 in F:
        l = LineString([(z, -r1), (z, r1)]).difference(solid_); S.lines(l, f, 0.16)
    S.path(g, f, "url(#h)", w); (x0, y), (x1, _) = f(b.z0 - 2.5, 0), f(b.z1 + 2.5, 0); S.line(x0, y, x1, y, 0.13, "#a33", "6 1 1 1")

def front(S, b, f, up=True):
    """Seen along the axis: slices from the near face to the far one, each drawn where nothing nearer covers it."""
    _, F = round_features(b); zs = {b.z0, b.z1} | {z for z, *_ in F}
    for i in range(6): zs |= {z for z, *_ in edges(b.half(i * 0.5236))[1]}
    zs = sorted(zs, reverse=up); lv = [zs[0]]
    for z in zs[1:]:
        if abs(z - lv[-1]) > 0.06: lv.append(z)
    cover = Polygon()
    for z in lv[:-1]:
        g = b.at(z - 0.03 if up else z + 0.03)
        if g.is_empty: continue
        S.lines(unary_union([LineString(r) for r in rings(g)]).difference(cover.buffer(0.02)), f, 0.25); cover = unary_union([cover, g]).buffer(0.002).buffer(-0.002)
    R = b.R + 2.5
    for p, q in (((-R, 0), (R, 0)), ((0, -R), (0, R))): (x0, y0), (x1, y1) = f(*p), f(*q); S.line(x0, y0, x1, y1, 0.13, "#a33", "6 1 1 1")

def callouts(S, f, R, items, xr, xl):
    """Notes with leaders to points (r, angle) of the axial view."""
    for side in (1, -1):
        rows = sorted((-(r * sin(a)), r, a, t) for r, a, t in items if (cos(a) >= 0) == (side > 0)); y = None
        for ny, r, a, t in rows:
            px, py = f(r * cos(a), r * sin(a)); qx, qy = f((R + 3) * cos(a), (R + 3) * sin(a)); n = -(-len(t) // 34); Y = qy if y is None else max(qy, y); X = xr if side > 0 else xl
            S.line(px, py, X - side * 1, Y - 0.8, 0.12, "#334"); S.add(f"<circle cx='{px:.2f}' cy='{py:.2f}' r='0.45' fill='#334'/>"); e = S.wrap(X, Y, t, 46, 2.3, 3.0, anchor="start" if side > 0 else "end"); y = e + 1.6


# ------------------------------------------------------------ what the solids do not say
def gear_block(st, who, L, i):
    m, z = st["m_mm"], st[f"z_{who}"]; x = st[f"x_{who}"]; r = (L.r1, L.r2)[i - 1]; tip, root = {"sun": ("sa", "sf"), "planet": ("pa", "pf"), "ring": ("ra", "rf")}[who]; al = math.radians(20)
    inv = lambda a: math.tan(a) - a
    k = max(2, round(z / 9 + 0.5 + (0.3 if x > 0 else 0))); W = m * cos(al) * (pi * (k - 0.5) + z * inv(al) + 2 * x * math.tan(al)) - 0.04 * cos(al)
    return [("Teeth", z), ("Module, pressure angle", f"{m} mm, 20 degrees, straight"), ("Profile shift", num(x) if abs(x - round(x, 2)) < 1e-9 else x), ("Tip, root diameter", f"{2 * r[tip]:.3f}, {2 * r[root]:.3f}"), ("Thinned for backlash", "0.02 per flank"),
            (f"Span over {k} teeth" if who != "ring" else f"Span over {k} gaps", f"{W if who != 'ring' else W + 0.08 * cos(al):.3f} -0.012"), ("Quality", "ISO 1328 class 5" if who != "ring" else "ISO 1328 class 6" if i == 1 else "ISO 1328 class 7")]

def shop_note(name):
    """The numbered lines under 'word for word' in analysis/gear/<name>_note.md, as gears wrote them."""
    f = ROOT / f"analysis/gear/{name}_note.md"
    if not f.exists(): return []
    t = f.read_text().split("word for word", 1)[-1].split("\n## ")[0]; return [l.strip() for l in t.splitlines() if l[:1].isdigit()]


def sheets(L):
    """name -> dict(cut angles, fits, notes on the axial view, reason). Fits: radius or width in mm, class, where, why."""
    import parts as P
    c, me = L.c, L.me; T = L.spec["peak_torque_Nm"]; js, cs, ks, ts, ss = (me[k + "_screws"] for k in ("joint", "cover", "keeper", "thigh", "shank")); td, sd = me["thigh_dowels"], me["shank_dowels"]; rb, ob = me["rotor_bearing"], me["output_bearing"]
    ja = [pi / js["count"] * (2 * i + 1) for i in range(js["count"])]; q = {}
    q["motor_housing"] = dict(cut=(ja[1], L.plug_angles[0]), view=-1, fit={L.rso: "H7", L.rbD: "H6"}, fits=[(2 * L.rso, "H7", "stator bore, also spigot of the gear housing", "one bore locates stator and gear unit, so the air gap and the sun share an axis"), (2 * L.rbD, "H6", f"two seats for {rb['id']}, coaxial within 0.01 to the stator bore", "bored in the same chucking; the outer rings must slide under the spring")],
        call=[(L.R, ja[2], f"{js['count']} x M2 countersunk 90° for the joint, radial"), (L.R, P.cover_angles(L)[1], f"{cs['count']} x M2 countersunk for the cover, radial"), (L.r_board_screw, pi / 4, "4 bosses, M2 through, for the board"), (34.2 * L.R / 40, L.lead_angles[0], "3 windows for the phase leads"), (L.R - 1, L.plug_angles[0], "2 windows for the bus plugs, open to the rear"), (L.rso, L.lead_groove, "groove for the gauge leads")],
        why=f"The barrel wall is {num(L.R - L.rso)} mm: it holds a shrunk stator and the envelope is {num(2 * L.R)} mm. Thinner would save about 7 g for each 0.3 mm and let the bore go out of round when the stator is pressed in (assumed, to be settled by a finite element run). The bulkhead is {num(c['bulkhead_t'])} mm because it carries the board's heat out to the barrel.")
    q["rotor_cup"] = dict(cut=(0, pi / 8), view=-1, fit={L.rbd: "k5", L.r_tail + 0.01: "H7", L.rro - L.m["magnet_t_mm"]: "h6"}, fits=[(2 * L.rbd, "k5", f"journal for two {rb['id']}, run-out to the magnet seat 0.01", "turned with the magnet seat in one chucking"), (2 * L.r_tail, "H7", "bore for the tail of sun 1", "sliding fit, the glue line carries the torque"), (2 * (L.rro - L.m["magnet_t_mm"]), "h6", "magnet seat", "sets the air gap")],
        call=[(((L.r_hub + L.rri) / 2 + 0.4), pi / 4, "8 holes: lightness, and the way for grease vapour and tools")], why="Low-carbon steel, because it is also the back iron. The rim is as thin as the field allows; the web only carries motor torque, so it is drilled.")
    q["sun1"] = dict(cut=(0, pi), view=1, fit={L.r_tail: "h6"}, fits=[(2 * L.r_tail, "h6", "tail, glued into the rotor journal with Loctite 648", "gap 0 to 24 um: no push on the bearing above it")], gear=gear_block(L.g1, "sun", L, 1), call=[], why=f"The tail is smaller than the root circle, so hob and grinding wheel run straight through. The bore clears the wire tube by {num(c['tube_clear'])} mm.")
    q["stator_core"] = dict(ring=True, cut=(0, pi / L.Q * 0.9), view=1, fit={L.rso: "s6"}, fits=[(2 * L.rso, "s6", "outside of the closed ring, the housing at 120 °C shrinks over it", "heat leaves through this joint; the glue fills what is left")],
        call=[(L.rso, pi / L.Q, f"{L.Q} flat radial joints at the slot middles, each face 0 to -0.01, corner R0.1 at the slot floor, no notch outside"), (L.rsi, 0.0, f"{L.Q} teeth {num(L.m['tooth_w_mm'])} wide, slot mouth {num(L.m['slot_open_mm'])}")],
        why=f"Drawn as the closed ring; the part is one tooth, {L.Q} times. Teeth closed on a mandrel of {2 * L.rsi:.2f}, housing at 120 °C shrunk over, bore then gauged to 0.05 mm total. Loose teeth, because each is wound outside the machine, which is where the copper fill comes from (analysis/assembly/stator_split.json). Flat joints without a step or V: mandrel and housing already place every tooth, and a third guide would hold the faces apart. {L.m['lam']} sheet {num(L.m['lam_t_mm'])} mm, stack {num(L.H)} mm. Tooth and yoke widths come from the field solver, not from strength.")
    q["stator_insulation"] = dict(ring=True, cut=(0, pi / L.Q * 0.9), view=1, fit={}, fits=[], call=[(L.r_sp_i, pi / L.Q, f"one set for each of the {L.Q} teeth, 0.04 mm apart")], why="Drawn as the closed ring; each tooth wears its own two end plates and film. End plates 0.40 mm in two steps, so the wire bends over a rounded edge; the slot liners are folded film. 48 V needs little: the thickness is what can be moulded and handled.")
    q["ring1"] = dict(cut=(0, pi), view=1, fit={L.r_ring1: "h6"}, fits=[(2 * L.r_ring1, "h6", "outside, glued into its 7075 cup", "Loctite 648 over the whole seat")], gear=gear_block(L.g1, "ring", L, 1), call=[], why="Steel only where the teeth are; the 7075 cup outside it carries the torque on.")
    q["ring1_cup"] = dict(cut=(P.disc_angles(L)[0], P.lead_lug(L)), view=-1, fit={L.r_ring1: "H7", L.r_sp_i - 0.02: "h6"}, fits=[(2 * L.r_ring1, "H7", "seat of ring 1", "glue line 0 to 41 um"), (2 * L.r_sp_i, "h6", "outside, in the spigot bore of the gear housing", "centres stage one on stage two")], call=[(L.r_sp_i, 0, "6 tabs 4.9 wide: carry the torque of ring 1 into the housing slots"), (L.r_lug, P.disc_angles(L)[0], "6 x M2 countersunk from the rear: hold ring 2 in, carry no torque"), (L.r_sp_i, P.lead_lug(L), "slot for the gauge leads")], why="As thick as an M2 countersunk head is tall. It also keeps grease away from the winding.")
    q["grease_shield"] = dict(cut=(0, pi), view=1, fit={}, fits=[(2 * (L.r_hub + 0.15), "H8", "running bore over the rotor sleeve, gap 0.15 at the side", "three grooves throw the grease back")], call=[], why="Plastic, because it is also the thrust face behind stage one.")
    for n in (1, 2):
        st, pin = (L.g1, L.pin1) if n == 1 else (L.g2, L.pin2); nd = (L.nd1, L.nd2)[n - 1]
        q[f"planet{n}"] = dict(cut=(0, pi), view=1, fit={pin + nd: "H6"}, fits=[(2 * (pin + nd), "H6", "bore, hardened and ground: it is the outer race", f"needles {num(nd)} mm run on it and on the pin")], gear=gear_block(st, "planet", L, n), call=[], why="The rim between needle race and tooth root is what the tooth bending leaves; the bore is as large as that rim allows.")
        q[f"pin{n}"] = dict(cut=(0, pi), view=1, fit={pin: "rs"[n - 1] + "6"}, fits=[(2 * pin, "rs"[n - 1] + "6", "outside: press fit in the carrier, race between", "ground after hardening, Ra 0.2")], call=[], why="Hollow: the middle of a pin carries nearly no bending. Bore from the gear model's stress check.")
    sl = lambda n, deep: [(x[0], (L.ph1, L.ph2)[n - 1][1] + pi / len((L.ph1, L.ph2)[n - 1]), f"{len((L.ph1, L.ph2)[n - 1])} curved slots {num(2 * x[1])} wide, {num(deep)} deep, in the posts: {num(c[f'post_wall{n}'])} of wall left") for x in [P.carrier_slot(L, n)] if x]
    q["carrier1_front"] = dict(cut=(L.ph1[0], L.ph1[0] + pi / L.g1["planets"]), view=1, fit={}, fits=[(2 * L.pin1, "H7", f"{L.g1['planets']} pin bores, position 0.02", "press fit of the first stage pins")], call=[(L.r2["sf"], 0.1, "bore wire cut to the tooth form of sun 2, 0.03 clear at the tips"), (L.g1["centre_mm"], L.ph1[0], f"{L.g1['planets']} bores for the pins, 0.4 floor with a push-out hole")] + sl(1, L.z_c1f1 - L.z_c1r1), why="Floats between the two planet sets, so it needs no bearing. Steel, because the pins of stage one are pressed into a 2 mm plate.")
    q["carrier1_rear"] = dict(cut=(L.ph1[0], L.ph1[0] + pi / L.g1["planets"]), view=1, fit={}, fits=[(2 * L.pin1, "H7", f"{L.g1['planets']} pin bores, bored together with the front plate", "both ends of a pin on one line")], call=[], why="1.4 mm is what three laser welds and a press fit need.")
    q["sun2"] = dict(cut=(0, pi), view=1, fit={}, fits=[], gear=gear_block(L.g2, "sun", L, 2), call=[], why="A plain pinion from end to end, so hob and wheel run through. Its rear 2 mm sit in the plate of carrier 1 and carry the torque there on all teeth.")
    q["ring2"] = dict(cut=(0, P.web_angles(L)[0]), view=-1, fit={L.r_ring2 - 0.01: "h6"}, fits=[(2 * L.r_ring2, "h6", "outside of the toothed part, greased, slides into the housing by hand", "guides the teeth and must never be gripped: a gripped ring sends torque past the gauges"), (5.0, "g6", "6 lugs, width 5, in housing slots 5 H7", f"carry the whole {L.spec['peak_torque_Nm'] * L.g2['z_ring'] / (L.g2['z_ring'] + L.g2['z_sun']):.0f} N·m at peak; Loctite 648 fills the play")], gear=gear_block(L.g2, "ring", L, 2),
        call=[(L.r_lug_o, pi / 3, "6 lugs 5 g6, corners R0.4"), (L.r_ring2, P.web_angles(L)[0], "12 webs between windows, one on each lug: strain gauges on the 6 between the lugs read the torque")], why=f"The rim is {num(L.r_ring2 - L.r2["rf"])} mm, {(L.r_ring2 - L.r2['rf']) / L.g2['m_mm']:.1f} modules, because the housing only guides the ring (whole-ring run, analysis/gear). The sleeve is {num(c['neck_t'] - c['relief'])} mm thick on purpose: it must twist enough to be read (cad/joints.py).")
    q["gear_housing"] = dict(cut=(P.lug_angles(L)[1], P.thigh_dowel_angles(L)[0]), view=1, fit={L.rso - 0.02: "g6", L.r_ring2: "F7", L.obD: "N6"}, fits=[(2 * L.rso, "g6", "spigot in the stator bore", "one bore for stator and gear unit"), (2 * L.r_ring2, "F7", "guide of ring 2, not anodised", "30 to 79 um with the ring: still loose at -10 °C"), (2 * L.obD, "N6", f"seat of {ob['id']}, not anodised, assembled at 70 °C", "the keeper clamps the ring because the seat goes loose when hot"), (5.0, "H7", "6 slots for the lugs of ring 2", "carry the torque")],
        call=[(P.thigh_r(L), P.thigh_angles(L)[0], f"{ts['count']} x {ts['size']} for the thigh, clamp only"), (P.thigh_r(L), P.thigh_dowel_angles(L)[1], f"{td['count']} x ⌀{num(td['d_mm'])} H7, 4.4 deep, dowels carry the torque"), (P.keeper_r(L), P.keeper_angles(L)[2], f"{ks['count']} x M2, 5 deep, for the keeper"), (L.R, ja[4], f"{js['count']} x M2 radial, for the joint")], why=f"{num(L.r_gh - L.r_ring2)} mm outside ring 2 guides the ring under three planets and carries its torque to the thigh; it is what the thigh screw heads leave (finite element run: analysis/structure/housing.json). The flange is {num(c['thigh_t'])} mm for thread and dowel length.")
    q["carrier2"] = dict(cut=(L.ph2[0], L.ph2[0] + pi / L.g2["planets"]), view=1, fit={L.obd: "f6"}, fits=[(2 * L.obd, "f6", f"hub for {ob['id']}, not anodised", "aluminium grows more than the ring: f6 leaves room at 80 °C"), (2 * L.pin2, "H7", f"{L.g2['planets']} pin bores, position 0.02", "press fit plus Loctite 638"), (sd["d_mm"], "H7", f"{sd['count']} dowel holes to the shank", f"carry {T:.0f} N·m with the screws counted for nothing")],
        call=[(P.shank_r(L), P.shank_angles(L)[0], f"{ss['count']} x {ss['size']}, {num(L.shank_depth)} deep"), (P.shank_r(L), L.dowel_angles[0], f"{sd['count']} x ⌀{num(sd['d_mm'])} H7, {num(L.dowel_in)} deep"), (P.shank_r(L), L.flange_screw_angles[0], f"{len(L.flange_screw_angles)} x M2.5 for the output flange")] + sl(2, min(L.z_c2f0, L.z_hubf - L.shank_depth - 1.5) - L.z_c2r0), why="One billet, no joint in the torque path. The hub is a ring in front of the pins, the middle is empty.")
    q["output_flange"] = dict(cut=(L.dowel_angles[0], P.shank_angles(L)[0]), view=1, fit={L.r_hub3 - 0.02: "g6"}, fits=[(2 * L.r_hub3, "g6", "pilot in the hub of carrier 2", "centres the shank on the bearing"), (sd["d_mm"], "H7", f"{sd['count']} dowel holes, reamed with carrier 2", "torque")], call=[(P.shank_r(L), P.shank_angles(L)[0], f"{ss['count']} x clear for {ss['size']}"), (P.shank_r(L), L.dowel_angles[0], f"{sd['count']} x ⌀{num(sd['d_mm'])} H7 through"), (P.shank_r(L), L.flange_screw_angles[0], "M2.5 countersunk")], why="Laps over the inner ring by 1.25 mm and clamps it through a measured shim. Its rim is the seal's running face: hard anodised 40 um, polished to Ra 0.2.")
    q["bearing_keeper"] = dict(cut=(P.keeper_angles(L)[0], P.keeper_angles(L)[0] + pi / ks["count"]), view=1, fit={}, fits=[], call=[(P.keeper_r(L), P.keeper_angles(L)[1], f"{ks['count']} x M2 countersunk 90°")], why=f"Lands on the outer ring only, which stands {num(c['proud'])} mm proud. {num(c['keeper_t'])} mm is head height plus 0.4 mm of metal under it.")
    q["wire_tube"] = dict(cut=(pi / 2, 3 * pi / 2), view=1, fit={}, fits=[(2 * L.tube_ro, "h8", "outside, runs in the tube guide", "turns with the output, so the ankle wires never twist at the gears")], call=[], why="0.5 mm is the thinnest drawn tube that stays round when pushed in. A flat on the collar stops it from turning.")
    q["encoder_target"] = dict(cut=(pi / 2, 3 * pi / 2), view=-1, fit={}, fits=[], call=[(L.c["target_r"] - 1.5, 3 * pi / 2, "half-moon of 0.035 mm copper: one electrical turn per turn of the knee")], why="G10 disc with one copper half-moon, glued on an aluminium hub. The coils etched in the board read the copper.")
    q["tube_guide"] = dict(cut=(pi / 2, 0), view=-1, fit={}, fits=[(2 * L.tube_ro + 0.06, "H8", "bush of the wire tube", "running")], call=[], why="Keeps still wires off a shaft that turns at 200 rad/s and more.")
    q["board"] = dict(cut=(pi / 4, 0), view=-1, fit={}, fits=[], call=[(L.r_board_screw, pi / 4, "4 x ⌀2.2"), (34.2 * L.R / 40, L.lead_angles[1], "6 holes for the phase leads")], why="Six layers, filled vias under the transistors to bare copper on the front, which lies on the gap pad. Copper weight and layout are not drawn.")
    q["rear_cover"] = dict(cut=(P.cover_angles(L)[1], pi / 2), view=-1, fit={}, fits=[(2 * L.R - 2.64, "f7", "spigot in the housing rim H8", "sealed with a bead, comes off without prying")], call=[(L.R - 1.5, P.cover_angles(L)[1], f"{cs['count']} x M2 radial"), (21.0, 0, "vent hole, membrane inside")], why=f"{num(c['cover_t'])} mm: a cover that only keeps water and fingers out.")
    q["flange_shim"] = dict(cut=(pi / 6, 0), view=1, fit={}, fits=[], call=[], why="Bought as foil in steps of 0.01 mm. The thickness is picked after measuring how far the inner ring stands out of the hub.")
    return q


def ring_of(it):
    from build123d import Compound
    return Compound(children=[c.moved(l) for l in it.locs for c in it.shape.solids()])


def part_sheet(L, it, d, no, total, M, out):
    S = Sheet(); b = Body(it.shape if not d.get("ring") else ring_of(it)); h = b.z1 - b.z0
    own = it.locs is not None                                                   # a repeated part is drawn about its own axis
    s, sc = next(((s, n) for s, n in SCALES if s * 2 * b.R <= 128 and s * h <= 74), (1, "1:1")); cx, cy = 118, 98; mid = (b.z0 + b.z1) / 2; w = h * s / 2
    f = lambda z, r: (cx + (z - mid) * s, cy - r * s)
    section(S, b, d["cut"][0], d["cut"][1], f); dims(S, b, f, mid, cx - w, cx + w, cy - b.R * s, cy + b.R * s, d["fit"], d["fits"])
    vx, up = 296, d["view"] > 0; g = (lambda x, y: (vx + x * s, cy - y * s)) if up else (lambda x, y: (vx - x * s, cy - y * s)); front(S, b, g, up)
    items = [(r, (a if up else a) % (2 * pi), t) for r, a, t in d["call"]]
    if items:
        gx = g if up else (lambda x, y: (vx - x * s, cy - y * s)); fl = [(r, a if up else pi - a, t) for r, a, t in items]; callouts(S, lambda x, y: (vx + x * s, cy - y * s), b.R, fl, vx + b.R * s + 7, vx - b.R * s - 7)
    S.text(cx, cy - b.R * s - 6, "Section, upper and lower half at different angles", 2.3, "middle", c="#555"); S.text(vx, cy - b.R * s - 6, "Seen from the " + ("output side" if up else "board side"), 2.3, "middle", c="#555")
    note = shop_note(it.name) if L.g2.get("ring_treatment", "carb").find("carb") >= 0 else []
    if note:
        y = 178; S.text(12, y - 2, "Shop notes", 2.8, w=600); y += 2.5
        for l in note: y = S.wrap(12, y, l, 216, 2.4, 3.1) + 0.5
    y = 219; S.line(12, y, 232, y, 0.3); S.text(12, y - 2, "Fits (limits from ISO 286-1)", 2.8, w=600); y += 4
    for r in [("size", "class", "limits, um", "where", "why")] + [(f"⌀{num(a)}" if a != 5.0 else "5 wide", k, "{:+d} / {:+d}".format(*limits(a, k)[::-1]), wh, wy) for a, k, wh, wy in d["fits"]]:
        hd = r[0] == "size"; col = "#555" if hd else "#111"
        for x, t in zip((12, 28, 39), r[:3]): S.text(x, y, t, 2.4, c=col, w=600 if not hd and x < 39 else 400)
        y = max(S.wrap(60, y, r[3], 78, 2.4, 3.0, c=col), S.wrap(142, y, r[4], 88, 2.4, 3.0, c=col)) + 0.9
    if not d["fits"]: S.text(12, y, "No fit on this part: general tolerance.", 2.4); y += 4
    if d.get("gear"):
        y0 = max(y + 2, 246); S.text(12, y0, "Teeth", 2.8, w=600); 
        for i, (k, v) in enumerate(d["gear"]): S.text(12 + 74 * (i // 3), y0 + 4 + 3.6 * (i % 3), k, 2.3, c="#555"); S.text(48 + 74 * (i // 3), y0 + 4 + 3.6 * (i % 3), v, 2.4)
        y = max(y, y0 + 16)
    y = max(y + 2, 262); S.text(12, y, "Why it is this thick", 2.8, w=600); y = S.wrap(12, y + 4, d["why"], 216, 2.4, 3.2)
    S.text(12, 285, "General tolerance ISO 2768-f. Edges broken 0.2 unless drawn. Turned faces Ra 1.6, seats Ra 0.8. Positions from the seat named first.", 2.3, c="#444")
    r = M["parts"][it.name]; n = r["count"]
    frame(S, L, no, total, it.name.replace("_", " ").capitalize(), f"{n} per machine, {r['each_g']:.2f} g each ({r['how']})", [("Material", r["material"]), ("Made by", it.make or "bought"), ("Located by", it.locate or "see assembly"), ("Held by", it.hold or "see assembly")] + ([("Tool", it.tool)] if it.tool else []), sc)
    p = out / f"{no:02d}_{it.name}.svg"; S.save(p, it.name); return p


def main(argv):
    opt = lambda n, d: pathlib.Path(argv[argv.index(n) + 1]).resolve() if n in argv else d
    import assembly, build
    k, sp = load(opt("--design", None), opt("--spec", None))
    if "mech" not in k: k["mech"] = mech_for(sp, k["motor"], k["gear"])
    L = Layout(k, sp); out = opt("--out", ROOT / "cad/drawings"); out.mkdir(parents=True, exist_ok=True); q = sheets(L); want = [a for i, a in enumerate(argv) if a[0] != "-" and (i == 0 or argv[i - 1] not in ("--design", "--spec", "--out"))]
    KNOWN[:] = [v for n, v in vars(L).items() if isinstance(v, float) and n[:2] != "z_"] + [v for g in (L.r1, L.r2) for v in g.values()]
    items = assembly.build(L); M = build.masses(L, items); by = {i.name: i for i in items}; total = len(q) + 2
    if not want or "assembly" in want: import drawings_whole as W; print(W.assembly_sheet(L, items, M, 1, total, out)); print(W.interface_sheet(L, items, M, 2, total, out))
    for i, n in enumerate(q):
        if want and n not in want: continue
        print(part_sheet(L, by[n], q[n], i + 3, total, M, out), flush=True)
if __name__ == "__main__": main(sys.argv[1:])
