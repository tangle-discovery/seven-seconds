#!/usr/bin/env python
"""Running gaps: the smallest distance between every two parts that turn against each other, over a whole turn.

python cad/running.py        writes cad/out/running_gaps.json from the solids of the last build

How. Two parts that turn about one axis touch somewhere in a turn exactly when their shadows in the (radius, height) half plane touch. So every part is cut by half planes through the axis,
one every 1.5 degrees, the cut lines are laid on one another, and the distance between the two sets of lines is the gap. A planet turns about its own pin as well: against its carrier the axis is the pin,
against everything else the planet is first widened to the ring it sweeps. Meshed to 0.01 mm, so a gap is good to about 0.02 mm. Contacts that are meant (teeth, rollers, washers, bush, seal) are left out and named."""
import json, pathlib, sys, time
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from layout import Layout, ROOT, cos, sin, pi
LIMIT, SEE, STEP = 0.15, 1.5, 240                    # mm: named when under; not listed when over; half planes in a turn
MEANT = [("sun1", "planet1", "teeth"), ("ring1", "planet1", "teeth"), ("sun2", "planet2", "teeth"), ("ring2", "planet2", "teeth"), ("output_bearing_inner", "output_bearing_outer", "crossed rollers run between them"), ("output_seal", "output_flange", "the lip runs on the rim"),
         ("thrust_ring", "carrier1_front", "thrust face"), ("thrust_ring", "sun2", "thrust ring centred on the sun's neck"), ("wire_tube", "tube_guide", "bush"), ("planet1", "carrier1_front", "thrust washer between them"), ("planet1", "carrier1_rear", "thrust washer between them"), ("planet2", "carrier2", "thrust washer between them")]
SKIP = {"needles1": "rolls", "needles2": "rolls", "output_bearing_rollers": "rolls", "washer1": "thrust washer", "washer2": "thrust washer", "wire_power_plus": "twists along its length", "wire_power_minus": "twists along its length", "wire_can_high": "twists along its length", "wire_can_low": "twists along its length"}
KNEE = {"carrier2", "pin2", "output_bearing_inner", "output_flange", "flange_shim", "flange_screw", "shank_dowel", "wire_tube", "encoder_target", "grommet", "thrust_ring"}; MIDDLE = {"carrier1_front", "carrier1_rear", "sun2", "pin1"}


def turns(name, group): return "knee" if name in KNEE else "middle" if name in MIDDLE else name if name in ("planet1", "planet2") else "motor" if group == "rotor" and name != "preload_spring" else "still"


def tris(shape):
    V, F = shape.tessellate(0.01, 0.1); return np.array([tuple(v) for v in V])[np.array(F)]


def lines(T, c=(0.0, 0.0), n=STEP):
    """cut lines of triangles T with n half planes round the axis through c: rows r1, z1, r2, z2, each once"""
    P = T - np.array([c[0], c[1], 0.0]); out = []
    for k in range(n):
        a = 2 * pi * (k + 0.137) / n; s = -P[..., 0] * sin(a) + P[..., 1] * cos(a); r = P[..., 0] * cos(a) + P[..., 1] * sin(a); up = s > 0; hit = up.any(1) & ~up.all(1)
        if not hit.any(): continue
        s, r, z, up = s[hit], r[hit], P[hit][..., 2], up[hit]; one = np.where(up.sum(1) == 1, up.argmax(1), (~up).argmax(1)); i = np.arange(len(s)); q = []
        for j in (1, 2): o = (one + j) % 3; t = s[i, one] / (s[i, one] - s[i, o]); q += [r[i, one] + t * (r[i, o] - r[i, one]), z[i, one] + t * (z[i, o] - z[i, one])]
        q = np.stack(q, 1); out.append(np.round(q[(q[:, 0] > 0) | (q[:, 2] > 0)], 3))
    return np.unique(np.vstack(out), axis=0) if out else np.zeros((0, 4))


def nearest(A, B):
    """smallest distance between two sets of lines and where it is"""
    import shapely
    lo = np.array([A[:, [0, 2]].min(), A[:, [1, 3]].min()]) - SEE; hi = np.array([A[:, [0, 2]].max(), A[:, [1, 3]].max()]) + SEE
    B = B[(np.maximum(B[:, 0], B[:, 2]) >= lo[0]) & (np.minimum(B[:, 0], B[:, 2]) <= hi[0]) & (np.maximum(B[:, 1], B[:, 3]) >= lo[1]) & (np.minimum(B[:, 1], B[:, 3]) <= hi[1])]
    if not len(B): return None
    a, b = (shapely.linestrings(x.reshape(-1, 2, 2)) for x in (A, B)); t = shapely.STRtree(b); (i, j), d = t.query_nearest(a, max_distance=SEE, return_distance=True, all_matches=False)
    if not len(d): return None
    k = d.argmin(); p = shapely.shortest_line(a[i[k]], b[j[k]]); x = shapely.get_coordinates(p).mean(0); return float(d[k]), [round(float(v), 2) for v in x]


FOUND = [  # the pairs under 0.15 mm in the first list, 07:21Z on 24 December 2026, and what was done; rows that were kept show up in "under_limit" again
    dict(parts=["rotor_bearing_front, outer race and shields", "rotor_cup"], gap_mm=0.100, done="changed: the rotor shoulder that carries the front bearing now touches it only up to 11 mm across for 0.3 mm; before it was 12 mm and reached over the standing shield"),
    dict(parts=["rotor_cup", "grease_shield"], gap_mm=0.144, done="kept: it is the gap of the return groove that holds the grease back, turning sleeve in a plastic bore"),
    dict(parts=["rotor_bearing_rear, inner race", "rotor_bearing_rear, outer race and shields"], gap_mm=0.078, done="kept: inside a bought, shielded bearing; the gap is how the bearing is drawn here, not a maker's figure"),
    dict(parts=["rotor_bearing_front, inner race", "rotor_bearing_front, outer race and shields"], gap_mm=0.078, done="kept: same as the rear bearing"),
    dict(parts=["rotor_bearing_rear, outer race and shields", "shaft_circlip"], gap_mm=0.02, done="changed before that list: a washer 0.3 mm thick, 11 mm across, stands between inner race and circlip, and the groove moved 0.3 mm back")]


def run(L, items, out=None):
    t0 = time.time(); B = {}; ax = {1: L.g1["centre_mm"], 2: L.g2["centre_mm"]}
    for it in items:
        if it.name in SKIP: continue
        if it.name.startswith("rotor_bearing_"):                             # inner race turns; outer race and shields stand; the balls roll
            for s in it.shape.solids():
                q = s.bounding_box().max.X; c = s.center()
                if abs(c.X) + abs(c.Y) < 0.3: k = "inner race" if q < (L.rbd + L.rbD) / 2 else "outer race and shields"; w = "motor" if k == "inner race" else "still"; B.setdefault((f"{it.name}, {k}", w), []).append(tris(s))
            continue
        for s in it.placed(): B.setdefault((it.name, turns(it.name, it.group)), []).append(tris(s))
    T = {k: np.concatenate(v) for k, v in B.items()}; S = {}
    for (n, w), v in T.items():
        if w in ("planet1", "planet2"):
            i = int(w[-1]); d = ax[i]; a = (L.ph1, L.ph2)[i - 1][0]; q = lines(B[n, w][0], (d * cos(a), d * sin(a))); m = q.copy(); m[:, [0, 2]] = d - q[:, [0, 2]]; q[:, [0, 2]] += d; S[n, w] = np.vstack([q, m])
        else: S[n, w] = lines(v)
    rows = []; K = list(S)
    for x, (n1, w1) in enumerate(K):
        for n2, w2 in K[x + 1:]:
            if w1 == w2 or any({n1, n2} == {p, q} for p, q, _ in MEANT): continue
            if {w1, w2} in ({"planet1", "middle"}, {"planet2", "knee"}):     # about the planet's own pin
                p, o = ((n1, w1), (n2, w2)) if w1.startswith("planet") else ((n2, w2), (n1, w1))
                if o[0].startswith("pin"): continue                          # needles between them
                i = int(p[1][-1]); d = ax[i]; a = (L.ph1, L.ph2)[i - 1][0]; c = (d * cos(a), d * sin(a)); g = nearest(lines(B[p][0], c), lines(T[o], c))
            else: g = nearest(S[n1, w1], S[n2, w2])
            if g: rows.append({"parts": [n1, n2], "turn": [w1, w2], "gap_mm": round(g[0], 3), "at_r_z_mm": g[1]})
    rows.sort(key=lambda r: r["gap_mm"]); under = [r for r in rows if r["gap_mm"] < LIMIT]
    J = dict(_about=__doc__.split("How. ")[1].strip(), kind="computed", limit_mm=LIMIT, listed_up_to_mm=SEE, pairs=len(rows), found_and_done=FOUND, under_limit=under, smallest=rows, meant_contacts=[dict(parts=[a, b], why=w) for a, b, w in MEANT], left_out=SKIP)
    ((out or ROOT / "cad/out") / "running_gaps.json").write_text(json.dumps(J, indent=1)); print(f"running gaps: {len(rows)} pairs, {len(under)} under {LIMIT} mm, {time.time() - t0:.0f} s", flush=True)
    for r in under: print(f"  {r['gap_mm']:.3f} mm  {r['parts'][0]} ({r['turn'][0]}) to {r['parts'][1]} ({r['turn'][1]}) at r {r['at_r_z_mm'][0]}, z {r['at_r_z_mm'][1]}")
    return J


if __name__ == "__main__":
    import assembly
    L = Layout(); run(L, assembly.build(L))
