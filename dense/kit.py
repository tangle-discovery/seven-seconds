"""Shared tools of the parts in dense/sub. Everything is a closed solid (manifold3d), millimetres. Rough and fast: manifold booleans take milliseconds; do not model with build123d here, only read existing solids with occ().

    from kit import *
    def build(S, L):                                     # dense/sub/NAME.py has exactly this function
        S.add("circlip", rev([(5, 0), (6, 0), (6, 1), (5, 1)]), "steel_spring", [T(z=L.z_clip0)], job="holds the rear bearing on the shaft", turns="motor")

S.add(name, solid, material, places=None, job=, turns="still", cut="yes"|"whole"|"hide", group="", explode=(0,0,1), layer=0, mass=None)
places: list of 4x4 matrices, see T() and on(). One solid, many places: build a repeated part once.
job: what the part is for, in one plain sentence, with its size or grade when it has one. No job, no part."""
import json, math, pathlib, re, sys
import numpy as np
import manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from lay import L, A, LEG, PORT, ENV, MATERIALS, SCREW, CAD, R_EAR, R_KEEPER, R_SHANK, R_BOARD_SCREW, rad, deg, pi, ROOT, OUT, DESIGN
Manifold, CrossSection = m3.Manifold, m3.CrossSection
cos, sin, sqrt = math.cos, math.sin, math.sqrt
TOL = 0.012                                                          # chord error of round things, mm


# ------------------------------------------------------------ places
def seg(r, tol=TOL, lo=12, hi=256): return int(min(hi, max(lo, 4 * math.ceil(pi / math.acos(max(-1, 1 - tol / max(r, tol * 1.01))) / 4))))
def rx(a): c, s = cos(a), sin(a); return np.array([[1, 0, 0, 0], [0, c, -s, 0], [0, s, c, 0], [0, 0, 0, 1.]])
def ry(a): c, s = cos(a), sin(a); return np.array([[c, 0, s, 0], [0, 1, 0, 0], [-s, 0, c, 0], [0, 0, 0, 1.]])
def rz(a): c, s = cos(a), sin(a); return np.array([[c, -s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.]])
def T(x=0., y=0., z=0., a=0.):
    """move to (x, y, z) after turning by a (radians) about z"""
    m = rz(a); m[:3, 3] = x, y, z; return m
def polar(r, a, z=0., spin=None):
    """at radius r and angle a; local x points outward (or turned to spin)"""
    return T(r * cos(a), r * sin(a), z, a if spin is None else spin)
def on(p, d, spin=0.):
    """local z along direction d, origin at p: a screw drawn head up goes in with d = out of the hole"""
    d = np.array(d, float); d /= np.linalg.norm(d); u = np.array([1., 0, 0]) if abs(d[0]) < .9 else np.array([0, 1., 0]); u -= d * (u @ d); u /= np.linalg.norm(u)
    m = np.eye(4); m[:3, 0] = u; m[:3, 1] = np.cross(d, u); m[:3, 2] = d; m[:3, 3] = p; return m @ rz(spin)
def radial(r, a, z): """local z outward along the radius: for radial screws""" ; return on((r * cos(a), r * sin(a), z), (cos(a), sin(a), 0))
def around(n, a0=0.): return [a0 + 2 * pi * i / n for i in range(n)]
def move(s, M): return s.transform(np.asarray(M, float)[:3, :4])


# ------------------------------------------------------------ solids
def rev(pts, n=None, deg_=360.):
    """turned part from a closed profile [(r, z), ...]"""
    p = np.array(pts, float); a = .5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]); p = p if a > 0 else p[::-1]
    return CrossSection([p]).revolve(n or seg(p[:, 0].max()), deg_)
def cyl(r, z0, z1, x=0., y=0., n=None, c=0.):
    """c: chamfer on both ends"""
    return rev([(0, z0), (r - c, z0), (r, z0 + c), (r, z1 - c), (r - c, z1), (0, z1)] if c else [(0, z0), (r, z0), (r, z1), (0, z1)], n).translate([x, y, 0])
def ring(ri, ro, z0, z1, n=None, c=0.): return rev([(ri + c, z0), (ro - c, z0), (ro, z0 + c), (ro, z1 - c), (ro - c, z1), (ri + c, z1), (ri, z1 - c), (ri, z0 + c)] if c else [(ri, z0), (ro, z0), (ro, z1), (ri, z1)], n)
def rect(w, h, r=0., n=6):
    """rounded rectangle, centred, as a CrossSection"""
    r = min(r, w / 2 - 1e-4, h / 2 - 1e-4)
    return CrossSection([[(-w / 2, -h / 2), (w / 2, -h / 2), (w / 2, h / 2), (-w / 2, h / 2)]]) if r <= 0 else CrossSection([[(sx * (w / 2 - r) + r * cos(q), sy * (h / 2 - r) + r * sin(q)) for sx, sy, q0 in ((1, 1, 0), (-1, 1, pi / 2), (-1, -1, pi), (1, -1, 1.5 * pi)) for q in np.linspace(q0, q0 + pi / 2, n)]])
def poly(pts): q = CrossSection([np.array(pts, float)]); return q if not q.is_empty() else CrossSection([np.array(pts, float)[::-1]])
def slab(cs, z0, z1, c=0., steps=1):
    """extrude a CrossSection from z0 to z1 with chamfered (steps=1) or rounded (steps>1) long edges of size c"""
    if not c: return cs.extrude(z1 - z0).translate([0, 0, z0])
    parts = []; q = [(c * (1 - sin(t)), c * (1 - cos(t))) for t in np.linspace(0, pi / 2, steps + 1)]; core = cs.extrude(z1 - z0 - 2 * c).translate([0, 0, z0 + c]); layers = [cs.offset(-i, m3.JoinType.Round) if i > 1e-6 else cs for i, _ in q]
    out = core
    for (i0, h0), (i1, h1), a, b in zip(q, q[1:], layers, layers[1:]):
        st = _frustum(a, b, h1 - h0) if h1 - h0 > 1e-6 else None
        if st is not None: out += st.translate([0, 0, z0 + h0 - 0.0]) ; out += st.mirror([0, 0, 1]).translate([0, 0, z1 - h0])
    return out
def _frustum(a, b, h):
    """from section a at 0 to the wider section b at h (hull piece by piece where it is convex, else a stair of 3)"""
    A_, B_ = a.to_polygons(), b.to_polygons()
    if len(B_) == 1 and abs(CrossSection.hull(b).area() - b.area()) < 1e-3 * b.area(): return Manifold.hull_points(np.array([(x, y, 0) for x, y in A_[0]] + [(x, y, h) for x, y in B_[0]])) if A_ else None
    out = Manifold()
    for k in range(3): s = b.offset(-(1 - (k + .5) / 3) * _gap(a, b), m3.JoinType.Round); out += s.extrude(h / 3 + 1e-3).translate([0, 0, k * h / 3])
    return out
def _gap(a, b): return max(0., (b.area() - a.area()) / max(1e-6, sum(np.linalg.norm(np.roll(p, -1, 0) - p, axis=1).sum() for p in b.to_polygons())))
def box(x0, x1, y0, y1, z0, z1, r=0., c=0.):
    """r rounds the four edges along z, c breaks all others"""
    return slab(rect(x1 - x0, y1 - y0, r), z0, z1, c).translate([(x0 + x1) / 2, (y0 + y1) / 2, 0])
def rbox(w, d, h, r=.1, n=3):
    """box centred on x, y, standing on z = 0, all edges rounded: for chips, pads, blocks"""
    q = [(sx * (w / 2 - r) + r * cos(t) * cos(p), sy * (d / 2 - r) + r * sin(t) * cos(p), (h - r if p > 0 else r) + r * sin(p)) for sx, sy, t0 in ((1, 1, 0), (-1, 1, pi / 2), (-1, -1, pi), (1, -1, 1.5 * pi)) for t in np.linspace(t0, t0 + pi / 2, n) for p in list(np.linspace(1e-3, pi / 2, n)) + list(-np.linspace(1e-3, pi / 2, n))]
    return Manifold.hull_points(np.array(q))
def sector(ri, ro, a0, a1, z0, z1, n=None):
    n = n or max(3, int(seg(ro) * (a1 - a0) / (2 * pi)) + 2); t = np.linspace(a0, a1, n)
    return poly([(ro * cos(q), ro * sin(q)) for q in t] + [(ri * cos(q), ri * sin(q)) for q in t[::-1]]).extrude(z1 - z0).translate([0, 0, z0])
def ball(r, n=None): return Manifold.sphere(r, n or seg(r, .01, 16, 64))
def union(*s):
    q = [x for y in s for x in (y if isinstance(y, (list, tuple)) else [y]) if x is not None]; return m3.Manifold.batch_boolean(q, m3.OpType.Add) if len(q) > 1 else q[0]
def less(a, *s): return a - union(*s) if s and (len(s) > 1 or not isinstance(s[0], (list, tuple)) or s[0]) else a
def copies(s, places): """one fused solid of a solid in many places""" ; return union([move(s, M) for M in places])
def loft(rings, close=False):
    """closed solid through a stack of loops: array (k, n, 3), all loops with n points, same sense (counter clockwise seen from the side they move toward). close=True joins the last loop to the first."""
    P = np.asarray(rings, float); k, n = P.shape[:2]; V = P.reshape(-1, 3); F = []; i = np.arange(n); j = (i + 1) % n
    for a in range(k if close else k - 1): b = (a + 1) % k; F += [np.stack([a * n + i, a * n + j, b * n + j], 1), np.stack([a * n + i, b * n + j, b * n + i], 1)]
    if not close: V = np.vstack([V, P[0].mean(0), P[-1].mean(0)]); F += [np.stack([np.full(n, k * n), j, i], 1), np.stack([np.full(n, k * n + 1), (k - 1) * n + i, (k - 1) * n + j], 1)]
    return solid(V, np.vstack(F))
def solid(V, F):
    q = Manifold(m3.Mesh(np.asarray(V, np.float32), np.asarray(F, np.uint32)))
    if q.status() != m3.Error.NoError: raise ValueError(f"not a closed solid: {q.status()}")
    if q.volume() < 0: q = Manifold(m3.Mesh(np.asarray(V, np.float32), np.asarray(F, np.uint32)[:, ::-1]))
    return q
def occ(shape, tol=0.02, ang=0.25):
    """an existing build123d solid of cad/ as a manifold: occ(CAD.motor_housing(L))"""
    V, F = shape.tessellate(tol, ang); V = np.array([tuple(v) for v in V]); F = np.array(F); k = np.round(V, 5); u, inv = np.unique(k, axis=0, return_inverse=True); F = inv.reshape(-1)[F]; F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
    m = m3.Mesh(u.astype(np.float32), F.astype(np.uint32)); q = Manifold(m)
    if q.status() != m3.Error.NoError: m.merge(); q = Manifold(m)
    if q.status() != m3.Error.NoError: raise ValueError(f"occ(): did not close: {q.status()}")
    return q


# ------------------------------------------------------------ wires, tubes, springs
def spline(points, step=.4, close=False):
    """smooth curve through points (centripetal Catmull-Rom), sampled about every step mm"""
    P = np.asarray(points, float)
    if len(P) < 3 and not close: n = max(2, int(np.linalg.norm(P[1] - P[0]) / step)); return P[0] + (P[1] - P[0]) * np.linspace(0, 1, n)[:, None]
    Q = np.vstack([P[-1], P, P[0], P[1]]) if close else np.vstack([2 * P[0] - P[1], P, 2 * P[-1] - P[-2]]); out = []
    for i in range(len(Q) - 3):
        p0, p1, p2, p3 = Q[i:i + 4]; d = [max(1e-6, np.linalg.norm(b - a)) ** .5 for a, b in ((p0, p1), (p1, p2), (p2, p3))]; t0, t1 = 0, d[0]; t2, t3 = t1 + d[1], t1 + d[1] + d[2]
        t = np.linspace(t1, t2, max(2, int(np.linalg.norm(p2 - p1) / step) + 1))[:, None]; t = t if i == len(Q) - 4 and not close else t[:-1]
        a1 = (t1 - t) / (t1 - t0) * p0 + (t - t0) / (t1 - t0) * p1; a2 = (t2 - t) / (t2 - t1) * p1 + (t - t1) / (t2 - t1) * p2; a3 = (t3 - t) / (t3 - t2) * p2 + (t - t2) / (t3 - t2) * p3
        b1 = (t2 - t) / (t2 - t0) * a1 + (t - t0) / (t2 - t0) * a2; b2 = (t3 - t) / (t3 - t1) * a2 + (t - t1) / (t3 - t1) * a3; out.append((t2 - t) / (t2 - t1) * b1 + (t - t1) / (t2 - t1) * b2)
    return np.vstack(out)
def frames(P, up=None, close=False):
    """turning-free frames along a path: points, tangents, two normals"""
    P = np.asarray(P, float); d = np.roll(P, -1, 0) - np.roll(P, 1, 0) if close else np.gradient(P, axis=0); t = d / np.linalg.norm(d, axis=1)[:, None]
    u = np.array(up if up is not None else ((0, 0, 1.) if abs(t[0][2]) < .9 else (1., 0, 0)), float); u -= t[0] * (u @ t[0]); u /= np.linalg.norm(u); U = [u]
    for a, b in zip(t, t[1:]):
        v = np.cross(a, b); s = np.linalg.norm(v)
        if s > 1e-9: v /= s; q = math.atan2(s, a @ b); u = u * cos(q) + np.cross(v, u) * sin(q) + v * (v @ u) * (1 - cos(q))
        u = u - b * (u @ b); u /= np.linalg.norm(u); U.append(u)
    U = np.array(U); return P, t, U, np.cross(t, U)
def sweep(P, section, up=None, close=False, scale=None, twist=0.):
    """run a 2D loop [(u, v), ...] along a path. scale: one factor per path point. twist: radians over the length."""
    P, t, U, W = frames(P, up, close); s = np.asarray(section, float); s = s if .5 * np.sum(s[:, 0] * np.roll(s[:, 1], -1) - np.roll(s[:, 0], -1) * s[:, 1]) > 0 else s[::-1]; k = np.ones(len(P)) if scale is None else np.asarray(scale, float); q = np.linspace(0, twist, len(P))
    R = np.stack([p + f * ((s[:, 0] * cos(w) - s[:, 1] * sin(w))[:, None] * u + (s[:, 0] * sin(w) + s[:, 1] * cos(w))[:, None] * v) for p, u, v, f, w in zip(P, U, W, k, q)])
    return loft(R, close)
def circle(r, n=10): return [(r * cos(a), r * sin(a)) for a in around(n)]
def tube(points, r, n=10, step=None, close=False, smooth=True): """a wire of radius r through points""" ; return sweep(spline(points, step or max(.15, r * .8), close) if smooth else np.asarray(points, float), circle(r, n), close=close)
def helix(r, pitch, turns, z0=0., a0=0., per=24): t = np.linspace(0, 2 * pi * turns, max(3, int(per * turns)) + 1); return np.stack([r * np.cos(t + a0), r * np.sin(t + a0), z0 + pitch * t / (2 * pi)], 1)
def lay_along(P, r, pitch, a0=0., up=None):
    """a path that winds round another path at radius r with this pitch: strands of a twisted bundle, a braid, a lacing cord"""
    P, t, U, W = frames(P, up); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; q = a0 + 2 * pi * s / pitch; return P + r * (np.cos(q)[:, None] * U + np.sin(q)[:, None] * W)
def spring(r, d, pitch, turns, n=8, ground=False): """coil spring of wire d on mean radius r""" ; return sweep(helix(r, pitch, turns, d / 2), circle(d / 2, n))


# ------------------------------------------------------------ hardware: head up along +z, seat of the head on z = 0, shank down. Real threads.
def _screw(d, pitch, length, head, grip=0., n=36, tip=.0):
    """head: loops (z, radius function of angle) from the seat outward, over the top and down the socket"""
    q = np.array(around(n)); H = .54 * pitch; r = d / 2; R = []
    zs = np.arange(-length, -grip + 1e-9, pitch / 6) if length - grip > pitch else np.array([-length])
    for z in zs:
        f = (z / pitch - q / (2 * pi)) % 1.0; k = np.clip(np.abs(f - .5) * 2 * 1.35 - .12, 0, 1) * H; k = k * np.clip((-grip - z) / pitch, 0, 1); lead = max(0., 1 - (z + length) / (pitch * 1.0)); rr = np.minimum(r - k, r - H * lead); R.append((z, rr))
    if grip > 0: R.append((-grip + .01, np.full(n, r)))
    R.append((-.01 if grip > 0 or length > 0 else 0., np.full(n, r)))
    R = [(R[0][0], R[0][1] * .02)] + R + [(z, np.broadcast_to(np.asarray(f(q) if callable(f) else f, float), (n,))) for z, f in head]
    return loft([np.stack([rr * np.cos(q), rr * np.sin(q), np.full(n, z)], 1) for z, rr in R])
def _hex(s): return lambda q: s / 2 / np.cos((q + pi / 6) % (pi / 3) - pi / 6)
def _torx(a): return lambda q: a / 2 * (.86 + .14 * np.cos(6 * q))
def cap_screw(size, length, grip=0.):
    """ISO 4762 with knurled head and hexagon socket. size "M2.5" ..."""
    s = SCREW.get(size) or _big(size); r = s["hd"] / 2; h = s["hh"]; k = s["key"]; b = .08 * r; kn = lambda q: r - .035 * r * (np.cos(18 * q) > 0)
    return _screw(s["d"], s["p"], length, [(0., r - b), (b, kn), (h - 2 * b, kn), (h - b * .3, r - .9 * b), (h, r - 2 * b), (h, lambda q: _hex(k)(q) * 1.07), (h - .06 * k, _hex(k)), (h * .45, _hex(k)), (h * .45 - .12 * k, k * .25), (h * .45 - .16 * k, .01)], grip)
def csk_screw(size, length, torx=True):
    """ISO 14581 flat head flush with z = 0, six-lobe socket"""
    s = SCREW.get(size) or _big(size); r = s["cd"] / 2; k = s["torx"] / 2; f = _torx(s["torx"]) if torx else _hex(s["key"]); c = s["ch"]; g = _screw(s["d"], s["p"], length - c, [(0., s["d"] / 2), (c - .12, r), (c, r - .03), (c, lambda q: f(q) * 1.04), (c - .1, f), (c * .35, f), (c * .3, .01)], 0.); return g.translate([0, 0, -c])
def button_screw(size, length):
    """ISO 7380"""
    s = SCREW.get(size) or _big(size); d = s["d"]; r = d * .95; h = d * .55; k = s["key"] * .8; return _screw(d, s["p"], length, [(0., r)] + [(h * sin(t), r - (r - k * .75) * (1 - cos(t))) for t in np.linspace(.15, pi / 2, 5)] + [(h, _hex(k)), (h * .3, _hex(k)), (h * .2, .01)])
def set_screw(d, pitch, length, key): """ISO 4026, socket end at z = 0""" ; return _screw(d, pitch, length, [(0., d / 2 - .1), (0., lambda q: _hex(key)(q) * 1.05), (-.05, _hex(key)), (-length * .5, _hex(key)), (-length * .55, .01)])
def hex_screw(size, length, grip=0.):
    s = SCREW.get(size) or _big(size); af = s["d"] * 1.7; h = s["d"] * .68; return _screw(s["d"], s["p"], length, [(0., af * .47), (.04, _hex(af)), (h - .15, _hex(af)), (h, af * .46), (h, .01)], grip)
def _big(size): d = float(size[1:]); p = {1.4: .3, 1.6: .35, 5: .8, 6: 1., 8: 1.25}.get(d, d * .2); return dict(d=d, clear=d * 1.08, hd=d * 1.65, hh=d, key=max(.9, round(d * .8 * 2) / 2 if d > 2 else .75 * d), torx=d * .95, cd=d * 1.9, ch=d * .6, p=p)
def nut(size, nyloc=False):
    s = SCREW.get(size) or _big(size); d = s["d"]; af = {2: 4, 2.5: 5, 3: 5.5, 4: 7, 5: 8, 6: 10}.get(d, 1.7 * d); h = d * .8; b = poly([(af / 2 / cos(pi / 6) * cos(a), af / 2 / cos(pi / 6) * sin(a)) for a in around(6)]).extrude(h) ^ rev([(0, 0), (af * .47, 0), (af * .6, h * .16), (af * .6, h * .84), (af * .47, h), (0, h)], 48)
    return (b + ring(d * .5, af * .45, h - .01, h * 1.35) if nyloc else b) - cyl(d / 2, -1, h * 2)
def washer(d, D, t): return ring(d / 2, D / 2, 0, t, c=min(.05, t / 4))
def dowel(d, l): """ISO 8734, bottom at z = 0""" ; return rev([(0, 0), (d / 2 - .12 * d, 0), (d / 2, .15 * d), (d / 2, l - .1 * d), (d / 2 - .06 * d, l), (0, l)])
def insert_coil(size, l): """wire thread insert (Helicoil), top at z = 0""" ; s = SCREW.get(size) or _big(size); p = s["p"]; w = .85 * p; return sweep(helix(s["d"] / 2 + w * .3, p, l / p - 1, -l + p / 2, per=30), [(w / 2, 0), (0, w / 2), (-w / 2, 0), (0, -w / 2)])
def cable_tie(r, w=2.5, t=1.0, head=True, square=None):
    """tie round a bundle of radius r (axis z, centred on z = 0), with its lock on +x. square=(a, b): round a rectangle instead"""
    cs = rect(square[0] + 2 * t, square[1] + 2 * t, min(square) * .35) - rect(*square, min(square) * .35 - .01) if square else CrossSection.circle(r + t, 40) - CrossSection.circle(r, 40)
    b = cs.extrude(w).translate([0, 0, -w / 2]); x = (square[0] / 2 if square else r) + t
    return b + rbox(w * 1.1, w * 1.7, w * 1.2, .2).transform(np.array([[1., 0, 0, x + w * .3], [0, 1, 0, 0], [0, 0, 1, -w * .6]])) + box(x + w * .2, x + w * .2 + t * .8, w * .8, w * .8 + 1.2, -w / 2, w / 2) if head else b
def text(s, h, depth, font="Inter", weight="bold", spacing=0.):
    """letters h mm high standing on z = 0, depth thick, centred on x and y. For engraving: less(body, move(text(..), M)); for a printed mark add it as its own part."""
    from matplotlib.textpath import TextPath; from matplotlib.font_manager import FontProperties
    P = [p[:-1] for p in TextPath((0, 0), s, size=100, prop=FontProperties(family=font, weight=weight)).to_polygons() if len(p) > 3]; cs = CrossSection.even_odd([np.asarray(p, float) for p in P]); b = cs.bounds(); k = h / 72.7
    return cs.translate([-(b[0] + b[2]) / 2, -36.35]).scale([k, k]).extrude(depth)
def wrap(s, r):
    """bend a solid drawn flat (x along the turn, y along the axis, z outward from 0) onto a cylinder of radius r round z; x = 0 lands on angle 0"""
    s = s.refine_to_length(max(.3, r * .02))
    def f(v): v = np.asarray(v); a = v[:, 0] / r; q = r + v[:, 2]; return np.stack([q * np.cos(a), q * np.sin(a), v[:, 1]], 1)
    return s.warp_batch(f)


def hand(i, seed=0): """the angle a fitter leaves screw number i at: no two alike, the same every time""" ; return float(np.random.default_rng([seed, i]).uniform(0, 2 * pi))
def stroke(length=3.0, width=.9, h=.12, seed=0, n=28):
    """one brush stroke of witness paint, along x from 0 to length, standing on z = 0: a dome that runs thin at its wobbling edge, thicker where the brush landed. Three or four seeds are enough for a machine."""
    g = np.random.default_rng(seed); q = np.array(around(n)); w = width / 2 * (1 + .18 * np.cos(q + .4) + sum(g.normal(0, .07) * np.cos(k * q + g.uniform(0, 6)) for k in (2, 3, 5))); X, Y = length / 2 * np.cos(q) * (1 + .04 * np.cos(3 * q + g.uniform(0, 6))), w * np.sin(q); R = [np.stack([X, Y, np.full(n, -.02)], 1)]
    for k in (1., .93, .8, .62, .42, .2): z = h * (1 - k ** 2.2) ** .8; R.append(np.stack([X * k + .16 * length * (1 - k), Y * k, np.full(n, z)], 1))
    return loft(R).translate([length / 2, 0, 0])


# ------------------------------------------------------------ the book of parts
class Sub:
    def __init__(s, name): s.name, s.parts = name, []
    def add(s, name, body, material, places=None, job="", turns="still", cut="yes", group="", explode=(0, 0, 1), layer=0, mass=None, note="", twist=None):
        """turns: a word of lay.py, or a word with a factor ("motor*0.44" for a ball cage, "knee*0.5" for crossed rollers). twist=(z0, z1): a wire that stands still at z0 and turns with the knee at z1."""
        if material not in MATERIALS: raise KeyError(f"{name}: no material {material!r} in dense/lay.py")
        if isinstance(body, Manifold): body = [body]
        for i, b in enumerate(body):                                  # a list of solids: one row each, same name with a number
            if b.is_empty() or b.volume() <= 0: raise ValueError(f"{name}: empty solid")
            q = [np.eye(4)] if places is None else [np.asarray(p, float) for p in places]
            s.parts.append(dict(name=name if len(body) == 1 else f"{name}_{i + 1}", kind=name, body=b, material=material, places=q, job=job, turns=turns, cut=cut, group=group or s.name, explode=tuple(explode), layer=layer, mass=mass, note=note, twist=twist))
        return s
    def save(s):
        d = OUT / s.name; d.mkdir(parents=True, exist_ok=True); rows = []; keep = set()
        for i, p in enumerate(s.parts):
            m = p["body"].to_mesh(); f = re.sub(r"[^A-Za-z0-9_]+", "_", p["name"])[:40] + f"_{i}.npz"; np.savez(d / f, V=np.asarray(m.vert_properties, np.float32)[:, :3], F=np.asarray(m.tri_verts, np.int32)); keep.add(f)
            rho = MATERIALS[p["material"]][0]; rows.append({k: p[k] for k in ("name", "kind", "material", "job", "turns", "cut", "group", "explode", "layer", "note", "twist")} | dict(mesh=f, places=[[round(float(x), 6) for x in M.reshape(-1)] for M in p["places"]], volume_mm3=round(p["body"].volume(), 4), mass_g=round(p["mass"] if p["mass"] is not None else p["body"].volume() * rho / 1000, 5), triangles=int(p["body"].num_tri())))
        (d / "manifest.json").write_text(json.dumps(dict(sub=s.name, parts=rows), indent=0)); [f.unlink() for f in d.glob("*.npz") if f.name not in keep]; return rows


def load(sub):
    """rows of a saved subsystem with their solids"""
    d = OUT / sub; J = json.loads((d / "manifest.json").read_text())
    for r in J["parts"]: z = np.load(d / r["mesh"]); r["V"], r["F"] = z["V"], z["F"]; r["places"] = [np.array(p).reshape(4, 4) for p in r["places"]]; r["sub"] = sub
    return J["parts"]
