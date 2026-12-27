"""Small solid-modelling kit for the robot body.

Castings are drawn as signed distance fields (mm), so every junction gets the fillet a
foundry would give it, then turned into a light triangle mesh whose shading normals come
from the field itself. Machined faces are cut afterwards with real cutters (manifold3d),
and keep the cutter's material: cast first, machined second, as in a shop.

Frame of every link: origin in its joint centre, x to the robot's left, y up, z forward.
"""
import numpy as np
import manifold3d as m3
import mopt
from skimage.measure import marching_cubes
from scipy.interpolate import PchipInterpolator

MAT = {"cast": 0, "machined": 1, "rubber": 2, "anodised": 3, "enamel": 4, "glass": 5,
       "steel": 6, "webbing": 7, "polymer": 8, "signal": 9, "knee": 10, "sawn": 11, "plug": 12}

# ---------------------------------------------------------------- fields


class Grid:
    def __init__(self, lo, hi, h):
        self.lo = np.array(lo, float); self.h = h
        n = np.ceil((np.array(hi, float) - self.lo) / h).astype(int) + 1
        ax = [self.lo[i] + h * np.arange(n[i]) for i in range(3)]
        self.x = ax[0][:, None, None].astype(np.float32)
        self.y = ax[1][None, :, None].astype(np.float32)
        self.z = ax[2][None, None, :].astype(np.float32)
        self.n = n


def smin(a, b, k):
    if k <= 0: return np.minimum(a, b)
    h = np.maximum(k - np.abs(a - b), 0) / k
    return np.minimum(a, b) - h * h * h * k / 6


def smax(a, b, k): return -smin(-a, -b, k)


def union(k, *ds):
    d = ds[0]
    for e in ds[1:]: d = smin(d, e, k)
    return d


def cut(a, b, k=0): return smax(a, -b, k)


def box(g, c, s, r=0):
    """rounded box, centre c, half sizes s, corner radius r"""
    q = [np.abs(v - c[i]) - (s[i] - r) for i, v in enumerate((g.x, g.y, g.z))]
    o = np.sqrt(np.maximum(q[0], 0) ** 2 + np.maximum(q[1], 0) ** 2 + np.maximum(q[2], 0) ** 2)
    return o + np.minimum(np.maximum(np.maximum(q[0], q[1]), q[2]), 0) - r


def cyl(g, c, r, half, axis=0, round_=0, r2=None):
    """cylinder along an axis; r2 gives a cone from -half (r) to +half (r2)"""
    v = [g.x - c[0], g.y - c[1], g.z - c[2]]
    a = v.pop(axis); rad = np.sqrt(v[0] ** 2 + v[1] ** 2)
    R = r if r2 is None else r + (r2 - r) * (a + half) / (2 * half)
    qx = rad - R + round_; qy = np.abs(a) - half + round_
    return np.sqrt(np.maximum(qx, 0) ** 2 + np.maximum(qy, 0) ** 2) + np.minimum(np.maximum(qx, qy), 0) - round_


def capsule(g, a, b, ra, rb=None):
    a = np.array(a, float); b = np.array(b, float); rb = ra if rb is None else rb
    ab = b - a; L2 = ab @ ab
    px, py, pz = g.x - a[0], g.y - a[1], g.z - a[2]
    t = np.clip((px * ab[0] + py * ab[1] + pz * ab[2]) / L2, 0, 1)
    return np.sqrt((px - t * ab[0]) ** 2 + (py - t * ab[1]) ** 2 + (pz - t * ab[2]) ** 2) - (ra + (rb - ra) * t)


def plate(g, a, b, half, axis, lo, hi):
    """flat rib from a to b (points in the plane normal to `axis`), thickness 2*half,
    running lo..hi along the axis"""
    ax = [i for i in range(3) if i != axis]
    v = (g.x, g.y, g.z)
    a = np.array(a, float); b = np.array(b, float); ab = b - a
    p, q = v[ax[0]] - a[0], v[ax[1]] - a[1]
    t = np.clip((p * ab[0] + q * ab[1]) / (ab @ ab), 0, 1)
    d = np.sqrt((p - t * ab[0]) ** 2 + (q - t * ab[1]) ** 2) - half
    w = np.abs(v[axis] - (lo + hi) / 2) - (hi - lo) / 2
    return np.maximum(d, w)


def loft(g, st, axis=1, round_=8):
    """Superellipse sections along an axis. st rows: (s, c1, c2, a, b, n): station, centre
    in the two other axes, half sizes, exponent (2 ellipse, 4 squarish)."""
    st = np.array(sorted(st), float); s = (g.x, g.y, g.z)[axis]
    v = [w for i, w in enumerate((g.x, g.y, g.z)) if i != axis]
    si = np.clip(s, st[0, 0], st[-1, 0])
    f = lambda k: PchipInterpolator(st[:, 0], st[:, k])(si).astype(np.float32)
    c1, c2, a, b, n = (f(k) for k in range(1, 6))
    p, q = np.abs(v[0] - c1) / a + 1e-6, np.abs(v[1] - c2) / b + 1e-6
    F = (p ** n + q ** n) ** (1 / n)
    k = F ** (1 - n)
    G = np.sqrt((k * p ** (n - 1) / a) ** 2 + (k * q ** (n - 1) / b) ** 2)
    d = (F - 1) / np.maximum(G, 1e-4)
    d = np.maximum(d, -np.minimum(a, b))
    return smax(d, np.maximum(st[0, 0] - s, s - st[-1, 0]), round_)


# ---------------------------------------------------------------- meshes


class Piece:
    """V vertices, F faces, N loop normals (m,3,3), M material id for each face"""
    turned = False                                              # lathe and mill work is drawn light and never decimated
    def __init__(s, V, F, N, M): s.V, s.F, s.N, s.M = V, F, N, M

    def move(s, t):
        q = Piece(s.V + np.array(t, float), s.F, s.N, s.M); q.turned = s.turned; return q

    def rot(s, R):
        R = np.array(R, float); q = Piece(s.V @ R.T, s.F, s.N @ R.T, s.M); q.turned = s.turned; return q


def join(ps):
    V, F, N, M, o = [], [], [], [], 0
    for p in ps:
        V.append(p.V); F.append(p.F + o); N.append(p.N); M.append(p.M); o += len(p.V)
    return Piece(np.vstack(V), np.vstack(F), np.vstack(N), np.concatenate(M))


def angle_normals(V, F, deg=32):
    """area-weighted normals, broken at edges sharper than deg"""
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    fn = np.cross(b - a, c - a); L = np.linalg.norm(fn, axis=1, keepdims=True)
    u = fn / np.maximum(L, 1e-12)
    # weld by position, since cutters may carry doubled points
    _, w = np.unique(np.round(V, 3), axis=0, return_inverse=True); W = w.ravel()[F]
    loops = W.ravel(); order = np.argsort(loops, kind="stable"); lf = order // 3
    st = np.flatnonzero(np.r_[True, np.diff(loops[order]) > 0, True])
    N = np.repeat(u[:, None], 3, 1).reshape(-1, 3).copy(); cs = np.cos(np.radians(deg))
    for i in range(len(st) - 1):
        fs_ = lf[st[i]:st[i + 1]]
        D = (u[fs_] @ u[fs_].T) > cs
        s = D @ (fn[fs_]); n = np.linalg.norm(s, axis=1, keepdims=True)
        N[order[st[i]:st[i + 1]]] = np.where(n > 1e-12, s / np.maximum(n, 1e-12), u[fs_])
    return N.reshape(-1, 3, 3)


def _sample(A, g, P):
    from scipy.ndimage import map_coordinates
    return map_coordinates(A, ((P - g.lo) / g.h).T, order=1, mode="nearest")


def _grad(d, g, P, e=None):
    e = e or g.h * .9; G = np.empty_like(P)
    for i in range(3):
        o = np.zeros(3); o[i] = e
        G[:, i] = _sample(d, g, P + o) - _sample(d, g, P - o)
    return G / (2 * e)


def solid(d, g, mat, tris, cuts=(), deg=32, slice_=None):
    """field -> light mesh with field normals -> machined cuts.
    cuts: list of (Manifold, material name). slice_: a cutter that parts the finished piece in two; returns [rest, slice]"""
    d = np.broadcast_to(d, tuple(g.n)).astype(np.float32).copy()
    for ax in range(3):                                        # never run off the edge of the grid
        for e in (0, -1): np.moveaxis(d, ax, 0)[e] = np.maximum(np.moveaxis(d, ax, 0)[e], g.h * .5)
    V, F, _, _ = marching_cubes(d, 0.0)
    V = V * g.h + g.lo
    for _ in range(2):
        G = _grad(d, g, V); n2 = np.maximum((G * G).sum(1), .05)
        step = (_sample(d, g, V) / n2)[:, None] * G
        V = V - np.clip(step, -g.h * .5, g.h * .5)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    if (np.cross(a, b) * c).sum() < 0: F = F[:, ::-1]
    V0, F0 = V, F
    if len(F) > tris: V, F = decimate(V0, F0, tris)
    if not cuts:
        G = _grad(d, g, V); n = G / np.maximum(np.linalg.norm(G, axis=1, keepdims=True), 1e-9)
        N = _guard(V, F, n[F])
        return Piece(V, F, N, np.full(len(F), MAT[mat]))
    for k in (1, 1.03, 1.08, .95, 1.15, .9, 1.3, 1.6, 2.2, None):
        try: body = manifold(V, F); break
        except Exception:
            if k is None: raise
            V, F = decimate(V0, F0, int(tris * k * 1.013))
    body = m3.Manifold(body.to_mesh()).as_original(); bid = body.original_id(); ids = {bid: MAT[mat]}
    for cutter, mname in cuts:
        cu = cutter.as_original(); ids[cu.original_id()] = MAT[mname]; body = body - cu
    if slice_ is None: return _from_manifold(body, ids, bid, d, g, deg)
    out = []
    for k, cu in enumerate(slice_):
        cu = cu.as_original(); ids[cu.original_id()] = MAT["sawn"]; out.append(_from_manifold(body ^ cu if k else body - cu, ids, bid, d, g, deg))
    return out


def decimate(V, F, tris):
    """edge collapse by quadric error, topology kept, so the result can still be machined"""
    F, _ = mopt.simplify(V, F, tris, 4.); u, inv = np.unique(F, return_inverse=True)
    return V[u].astype(float), inv.reshape(-1, 3).astype(np.int64)


def _guard(V, F, N):
    """a field normal that disagrees with its triangle by more than 80 degrees is noise"""
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    fn = np.cross(b - a, c - a); fn /= np.maximum(np.linalg.norm(fn, axis=1, keepdims=True), 1e-12)
    bad = (N * fn[:, None]).sum(2) < .15
    N = N.copy(); N[bad] = np.repeat(fn[:, None], 3, 1)[bad]
    return N


def _from_manifold(body, ids, bid, d, g, deg):
    ms = body.to_mesh(); V = np.asarray(ms.vert_properties)[:, :3].astype(float)
    F = np.asarray(ms.tri_verts).astype(np.int64); M = np.zeros(len(F), int); cast = np.zeros(len(F), bool)
    ri = np.asarray(ms.run_index) // 3; ro = np.asarray(ms.run_original_id)
    for k in range(len(ro)):
        M[ri[k]:ri[k + 1]] = ids.get(int(ro[k]), 1); cast[ri[k]:ri[k + 1]] = int(ro[k]) == bid
    N = angle_normals(V, F, deg)
    if d is not None and cast.any():
        G = _grad(d, g, V); n = G / np.maximum(np.linalg.norm(G, axis=1, keepdims=True), 1e-9)
        N[cast] = _guard(V, F[cast], n[F[cast]])
    return Piece(V, F, N, M)


def manifold(V, F):
    ms = m3.Mesh(vert_properties=np.asarray(V, np.float32), tri_verts=np.asarray(F, np.uint32))
    ms.merge(); b = m3.Manifold(ms)
    if b.status() != m3.Error.NoError or b.is_empty(): raise RuntimeError(f"not a closed solid: {b.status()}")
    return b


def from_manifold(body, mat="machined", deg=32, mats=None):
    """plain machined solid; mats maps original ids to material names"""
    if mats is None:
        body = body.as_original(); ids = {body.original_id(): MAT[mat]}
    else: ids = {k: MAT[v] for k, v in mats.items()}
    q = _from_manifold(body, ids, -99, None, None, deg); q.turned = True; return q


ROT = {0: np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float),   # z->x, x->y, y->z
       1: np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float),   # z->y
       2: np.eye(3)}


def _m34(R, t): return np.hstack([R, np.array(t, float)[:, None]])


def rod(c, r, half, axis=0, seg=40, r2=None):
    """cutter or turned solid: cylinder along an axis"""
    m = m3.Manifold.cylinder(2 * half, r, r if r2 is None else r2, seg, True)
    return m.transform(_m34(ROT[axis], c))


def brick(c, s): return m3.Manifold.cube([2 * v for v in s], True).translate(list(map(float, c)))


def revolve(prof, axis=0, seg=40, c=(0, 0, 0)):
    """turn a closed profile [(along, radius), ...] about an axis"""
    P = np.array([(r, s) for s, r in prof], float)
    A = np.roll(P[:, 0], -1) * P[:, 1] - P[:, 0] * np.roll(P[:, 1], -1)
    if A.sum() > 0: P = P[::-1]
    m = m3.CrossSection([P]).revolve(seg)          # about z after revolve
    return m.transform(_m34(ROT[axis], c))


def extrude(poly, h, axis, c):
    """closed 2D outline in the plane normal to axis (order: next two axes cyclic), centred"""
    P = np.array(poly, float)
    if (P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]).sum() < 0: P = P[::-1]
    m = m3.CrossSection([P]).extrude(h).translate([0, 0, -h / 2])
    return m.transform(_m34(ROT[axis], c))


def frame(d):
    d = np.array(d, float); d /= np.linalg.norm(d)
    a = np.array([0, 1, 0]) if abs(d[1]) < .9 else np.array([1, 0, 0])
    x = np.cross(a, d); x /= np.linalg.norm(x); y = np.cross(d, x)
    return np.stack([x, y, d], 1)


def bolt(p, d, r=3.2, h=3.0, seg=8, mat="steel"):
    """cap screw standing proud of its seat by h, centre p on the seat; open underneath, 22 triangles"""
    t = 2 * np.pi * np.arange(seg) / seg; c = np.stack([np.cos(t), np.sin(t), 0 * t], 1); n = np.arange(seg); m = (n + 1) % seg
    V = np.vstack([c * r + [0, 0, -.6], c * r * .97 + [0, 0, h]])
    F = np.vstack([np.stack([n, m, m + seg], 1), np.stack([n, m + seg, n + seg], 1), np.stack([np.full(seg - 2, seg), n[1:-1] + seg, n[2:] + seg], 1)])
    N = np.empty((len(F), 3, 3)); N[:2 * seg] = c[F[:2 * seg] % seg]; N[2 * seg:] = (0, 0, 1)
    q = Piece(V, F, N, np.full(len(F), MAT[mat])); q.turned = True; return q.rot(frame(d)).move(p)


def ring_bolts(c, R, n, axis, side, r=2.6, h=2.4, start=0., mat="steel", skip=(), seg=8):
    out = []; o = [i for i in range(3) if i != axis]; d = np.zeros(3); d[axis] = side
    for i in range(n):
        if i in skip: continue
        t = start + 2 * np.pi * i / n; p = np.array(c, float)
        p[o[0]] += R * np.cos(t); p[o[1]] += R * np.sin(t); out.append(bolt(p, d, r, h, seg, mat))
    return out


def sweep(pts, r, seg=8, mat="rubber", n=24, rfun=None):
    """cable or bent tube along a smooth curve through pts"""
    pts = np.array(pts, float); t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    from scipy.interpolate import CubicSpline
    cs = CubicSpline(t, pts, bc_type="natural"); s = np.linspace(0, t[-1], n)
    C = cs(s); T = cs(s, 1); T /= np.linalg.norm(T, axis=1, keepdims=True)
    u = np.cross(T[0], [0, 0, 1.]);
    if np.linalg.norm(u) < .1: u = np.cross(T[0], [1., 0, 0])
    V, NV = [], []
    for i in range(n):
        u = u - T[i] * (u @ T[i]); u /= np.linalg.norm(u); w = np.cross(T[i], u)
        R = r if rfun is None else r * rfun(s[i] / t[-1])
        for k in range(seg):
            a = 2 * np.pi * k / seg; o = np.cos(a) * u + np.sin(a) * w; V.append(C[i] + R * o); NV.append(o)
    F = []
    for i in range(n - 1):
        for k in range(seg):
            a, b = i * seg + k, i * seg + (k + 1) % seg; F += [(a, b, b + seg), (a, b + seg, a + seg)]
    V, NV = np.array(V), np.array(NV); F = np.array(F); N = NV[F]
    V = np.vstack([V, C[0], C[-1]]); e = len(V) - 2; caps = []
    for k in range(seg):
        caps += [(e, (k + 1) % seg, k), (e + 1, (n - 1) * seg + k, (n - 1) * seg + (k + 1) % seg)]
    caps = np.array(caps); cn = np.where(np.arange(len(caps))[:, None] % 2 == 0, -T[0], T[-1])
    F = np.vstack([F, caps]); N = np.concatenate([N, np.repeat(cn[:, None], 3, 1)])
    a, b, c = V[F[0]]
    if np.cross(b - a, c - a) @ N[0, 0] < 0: F = F[:, ::-1]; N = N[:, ::-1]
    return Piece(V, F, N, np.full(len(F), MAT[mat]))


def ribbon(pts, w, t, across, mat="webbing", n=12):
    """flat strap through pts, width w along `across`, thickness t"""
    from scipy.interpolate import CubicSpline
    pts = np.array(pts, float); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]; cs = CubicSpline(s, pts, bc_type="natural")
    u = np.linspace(0, s[-1], n); C = cs(u); T = cs(u, 1); T /= np.linalg.norm(T, axis=1, keepdims=True); a = np.array(across, float); B = np.cross(T, a)
    V = np.concatenate([C + a * w / 2 + B * t / 2, C - a * w / 2 + B * t / 2, C - a * w / 2 - B * t / 2, C + a * w / 2 - B * t / 2]); F = []
    for i in range(n - 1):
        for k in range(4): p, q = k * n + i, ((k + 1) % 4) * n + i; F += [(p, q, q + 1), (p, q + 1, p + 1)]
    F = np.array(F); f = V[F[0]]
    if np.cross(f[1] - f[0], f[2] - f[0]) @ B[0] < 0: F = F[:, ::-1]
    return Piece(V, F, angle_normals(V, F, 40), np.full(len(F), MAT[mat]))
