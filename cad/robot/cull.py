"""Drop triangles no eye can reach: undersides of covers, screw shanks, buried ends of motors."""
import numpy as np, numba as nb


@nb.njit(cache=True)
def _ids(P, F, W, zb, ib):
    for t in range(len(F)):
        a, b, c = P[F[t, 0]], P[F[t, 1]], P[F[t, 2]]; A = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if A <= 1e-9: continue
        for y in range(max(0, int(np.ceil(min(a[1], b[1], c[1])))), min(W - 1, int(max(a[1], b[1], c[1]))) + 1):
            for x in range(max(0, int(np.ceil(min(a[0], b[0], c[0])))), min(W - 1, int(max(a[0], b[0], c[0]))) + 1):
                u = ((b[0] - x) * (c[1] - y) - (b[1] - y) * (c[0] - x)) / A; v = ((c[0] - x) * (a[1] - y) - (c[1] - y) * (a[0] - x)) / A
                if u < 0 or v < 0 or u + v > 1: continue
                z = u * a[2] + v * b[2] + (1 - u - v) * c[2]
                if z > zb[y, x]: zb[y, x] = z; ib[y, x] = t


def seen(p, views=90, W=900):
    V = p.V; c = (V.min(0) + V.max(0)) / 2; R = np.linalg.norm(V - c, axis=1).max(); hit = np.zeros(len(p.F), int); i = np.arange(views) + .5
    ph = np.arccos(1 - 2 * i / views); th = np.pi * (1 + 5 ** .5) * i
    for d in np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1):
        u = np.cross(d, [0, 1, 0] if abs(d[1]) < .9 else [1, 0, 0]); u /= np.linalg.norm(u); v = np.cross(d, u)
        Q = np.stack([(V - c) @ u, (V - c) @ v, (V - c) @ d], 1); Q[:, :2] = (Q[:, :2] / R * .49 + .5) * W
        zb = np.full((W, W), -1e9); ib = np.full((W, W), -1); _ids(Q, p.F, W, zb, ib); k, n = np.unique(ib[ib >= 0], return_counts=True); hit[k] += n
    return hit > 1


def lighten(p, target):
    """tighten the error allowance only as far as the budget needs"""
    for err, wn in ((.35, 2.4), (.5, 1.8), (.7, 1.3), (1., 1.), (1.4, .8), (2, .6)):
        q, e = _lighten(p, target, err, wn)
        if len(q.F) <= target * 1.06: break
    return q, e


def _lighten(p, target, err, wn):
    import mopt
    from sdf import Piece
    L = np.concatenate([np.round(p.V[p.F].reshape(-1, 3), 3), np.round(p.N.reshape(-1, 3), 2), np.repeat(p.M, 3)[:, None]], 1).astype(np.float32)
    u, i = np.unique(L, axis=0, return_inverse=True); T, e = mopt.simplify_attr(u[:, :3], u[:, 3:7], [wn, wn, wn, 50], i.reshape(-1, 3), target, err)
    P = u[T][:, :, :3].astype(float); N = u[T][:, :, 3:6].astype(float); N /= np.maximum(np.linalg.norm(N, axis=2, keepdims=True), 1e-9)
    V, F = np.unique(P.reshape(-1, 3), axis=0, return_inverse=True); return Piece(V, F.reshape(-1, 3), N, u[T[:, 0], 6].astype(int)), e
