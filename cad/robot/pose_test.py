#!/usr/bin/env python3
"""Clearance of the shells in the poses that matter. For each pair of bodies that is not joined on purpose:
does any triangle of one cut a triangle of the other (exact), and if so, how deep do samples of one lie under the skin of the other?
  python pose_test.py WORK      writes analysis table to stdout, exit 1 if a pair sinks more than 2 mm"""
import sys, json, itertools
from pathlib import Path
import numpy as np, numba as nb
from scipy.spatial import cKDTree
from poses import place, motion
W = Path(sys.argv[1]); D = {f.stem: dict(np.load(f)) for f in W.glob("*.npz")}
# what is bolted together moves together: (link, its shift up into the body's frame, mm)
BODY = dict(thigh=[("thigh", 0), ("socket", -350), ("socket_cut", -350), ("seat_screws", -350), ("lead_in", -350)], shank=[("shank", 0), ("hub", 0), ("hub_screws", 0)])


def body(n):
    V, F, o = [], [], 0
    for k, up in BODY.get(n, [(n, 0)]): V.append(D[k]["V"] + [0, up, 0]); F.append(D[k]["F"] + o); o += len(V[-1])
    return dict(V=np.vstack(V), F=np.vstack(F))


@nb.njit(cache=True)
def crossings(A, B):
    """pairs of triangles that cut each other. A, B: (n, 3, 3)"""
    n = 0; lo = np.empty((len(B), 3)); hi = np.empty((len(B), 3))
    for j in range(len(B)):
        for k in range(3): lo[j, k] = min(B[j, 0, k], B[j, 1, k], B[j, 2, k]); hi[j, k] = max(B[j, 0, k], B[j, 1, k], B[j, 2, k])

    def hit(P, Q, T):                                       # does the edge P-Q pass through triangle T
        e1 = T[1] - T[0]; e2 = T[2] - T[0]; d = Q - P; p = np.cross(d, e2); det = (e1 * p).sum()
        if abs(det) < 1e-12: return False
        s = P - T[0]; u = (s * p).sum() / det
        if u < 0 or u > 1: return False
        q = np.cross(s, e1); v = (d * q).sum() / det; t = (e2 * q).sum() / det; return v >= 0 and u + v <= 1 and 0 <= t <= 1
    for i in range(len(A)):
        a0 = [min(A[i, 0, k], A[i, 1, k], A[i, 2, k]) for k in range(3)]; a1 = [max(A[i, 0, k], A[i, 1, k], A[i, 2, k]) for k in range(3)]
        for j in range(len(B)):
            if a0[0] > hi[j, 0] or a1[0] < lo[j, 0] or a0[1] > hi[j, 1] or a1[1] < lo[j, 1] or a0[2] > hi[j, 2] or a1[2] < lo[j, 2]: continue
            for k in range(3):
                if hit(A[i, k], A[i, (k + 1) % 3], B[j]) or hit(B[j, k], B[j, (k + 1) % 3], A[i]): n += 1; break
    return n


def samples(d, step=7.):
    """points and outward normals spread over the visible surface"""
    V, F = d["V"], d["F"]; a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]; ar = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    rng = np.random.default_rng(0); k = rng.poisson(ar / step ** 2 * 4) + (ar > 1); i = np.repeat(np.arange(len(F)), k); r = np.sqrt(rng.random(len(i)))[:, None]; s = rng.random(len(i))[:, None]
    fn = np.cross(b - a, c - a); fn /= np.maximum(np.linalg.norm(fn, axis=1, keepdims=True), 1e-9)
    return (1 - r) * a[i] + r * (1 - s) * b[i] + r * s * c[i], fn[i]


PARTS = {q for v in BODY.values() for q, _ in v[1:]} | {"lead_free"}; G = {k: body(k) for k in D if k not in PARTS}; S = {k: samples(d) for k, d in G.items()}
TABLE = []
JOINED = {("knee_unit", "thigh"), ("knee_unit", "shank"), ("thigh", "pelvis"), ("shank", "foot"), ("rod_a", "shank"), ("rod_a", "foot"), ("rod_b", "shank"), ("rod_b", "foot"), ("torso", "pelvis"), ("torso", "head"), ("upper_arm", "torso"), ("upper_arm", "forearm"), ("forearm", "hand"), ("thigh", "shank")}


def sink(A, B, na, nb):
    """deepest point of A below the skin of B, mm, by nearest skin sample and its normal"""
    t = cKDTree(B[0]); d, i = t.query(A[0], distance_upper_bound=25); k = np.isfinite(d)
    if not k.any(): return 0, 99., None
    v = A[0][k] - B[0][i[k]]; s = (v * B[1][i[k]]).sum(1); face = (A[1][k] * B[1][i[k]]).sum(1) < .3; j = (s < -1.) & (d[k] < 14) & (np.abs(s) > .8 * d[k]) & face
    return (float(-s[j].min()) if j.any() else 0.), float(d[k].min()), (A[0][k][j][np.argmin(s[j])] if j.any() else None)


def test(pose, name):
    M, lift = place(pose); out = []; P = {}; TRI = {}; M = {n: T for n, T in M.items() if n.rsplit("_", 1)[0] not in PARTS}
    for n, T in M.items():
        b = n[:-2] if n[-2:] in ("_l", "_r") else n; T = lift @ T; R = T[:3, :3]; s = np.sign(np.linalg.det(R)); P[n] = (S[b][0] @ R.T + T[:3, 3] * 1000, S[b][1] @ R.T); TRI[n] = (G[b]["V"] @ R.T + T[:3, 3] * 1000)[G[b]["F"]]
    for a, b in itertools.combinations(P, 2):
        ka, kb = [x[:-2] if x[-2:] in ("_l", "_r") else x for x in (a, b)]; same = a[-2:] == b[-2:] or "_" not in a[-2:] or "_" not in b[-2:]
        near = ((ka, kb) in JOINED or (kb, ka) in JOINED) and same
        if near and {ka, kb} != {"thigh", "shank"}: continue
        if (P[a][0].min(0) - 10 > P[b][0].max(0)).any() or (P[b][0].min(0) - 10 > P[a][0].max(0)).any(): continue
        d1, g1, p1 = sink(P[a], P[b], a, b); d2, g2, p2 = sink(P[b], P[a], b, a); d = max(d1, d2); g = min(g1, g2); x = 0
        if d > 1 or g < 8:
            x = crossings(TRI[a], TRI[b]); d = max(d, .1) if x else 0.
        if x or g < 4: out.append((round(d, 1), round(g, 1), a, b, np.round((p1 if d1 >= d2 else p2)).tolist() if d > 0 else None))
    out.sort(key=lambda r: (-r[0], r[1])); TABLE.append(dict(pose=name, sinks_mm=out[0][0] if out else 0, smallest_gap_mm=min([g for _, g, *_ in out], default=None))); print(f"{name:28s} deepest {out[0][0] if out else 0} mm  " + "; ".join(f"{a}/{b} {d} (gap {g}) {p}" for d, g, a, b, p in out[:5]), flush=True); return out[0][0] if out else 0


if __name__ == "__main__":
    bad = 0; bad = max(bad, test("stand", "standing"), test("squat", "squat, thighs level"), test("swing", "swing, knee 65 deg"), test("stride", "stride"))
    for c, k in (("walk", 10), ("squat", 6)):
        for f in np.arange(k) / k: bad = max(bad, test(f"{c}@{f}", f"motion.json {c} {f:.2f}"))
    import hashlib; J = Path(__file__).resolve().parents[2] / "page/assets/robot.json"; j = json.load(open(J)); glb = J.with_suffix(".glb").read_bytes()
    j["clearance"] = dict(what="how far any two links' skins sink into each other in the poses that matter, found by cutting every triangle against every other on the exported meshes (exact), depth from samples 3.5 mm apart; joints and their own seats left out. The closed knee is in place.", kind="computed", source="cad/robot/pose_test.py", glb_sha1=hashlib.sha1(glb).hexdigest(), worst_mm=bad, poses=TABLE)
    json.dump(j, open(J, "w"), indent=1); print("worst", bad, "mm"); sys.exit(bad > 2)
