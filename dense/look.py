"""A quick picture of saved parts, in seconds, for builders: python dense/look.py NAME[,NAME] [OUT.png]
  --view iso|front|back|top|side|X,Y,Z (where the eye stands)   --at x,y,z,width  (aim and width of the picture in mm)   --cut A0,A1 (take out the wedge between two angles, degrees; parts with cut="whole" stay)
  --only REGEX  --hide REGEX  --x 1.0 (pull apart along each part's explode direction by layer times 8 mm)  --px 1100  --bend DEG (turn the knee and all of the shin)
Matt colours, one lamp, soft shade in the corners: it shows shape and fit. Real pictures come from dense/render."""
import re, sys
from kit import *
from embreex import rtcore_scene as rs
from embreex.mesh_construction import TriangleMesh
from PIL import Image
def main():
    import slot; slot.take("look")
    a = sys.argv[1:]; opt = {a[i][2:]: a[i + 1] for i in range(len(a) - 1) if a[i].startswith("--")}; pos = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or not a[i - 1].startswith("--"))]
    out = pos[1] if len(pos) > 1 else str(OUT / f"look_{pos[0].split(',')[0]}.png"); px = int(opt.get("px", 1100)); ex = float(opt.get("x", 0)); bend = rad(float(opt.get("bend", 0))); wedge = None
    if "cut" in opt: a0, a1 = (rad(float(v)) for v in opt["cut"].split(",")); wedge = sector(0, 400, a0, a1, -100, 500, 24)
    VV, FF, CC, n = [], [], [], 0
    for sub in pos[0].split(","):
        for r in load(sub):
            if ("only" in opt and not re.search(opt["only"], r["name"])) or ("hide" in opt and re.search(opt["hide"], r["name"])): continue
            c = np.array([int(MATERIALS[r["material"]][1][i:i + 2], 16) / 255 for i in (1, 3, 5)]) ** 1.6; c = .06 + .94 * c; s = Manifold(m3.Mesh(r["V"], r["F"].astype(np.uint32))) if wedge is not None and r["cut"] == "yes" else None
            for M in r["places"]:
                k = float(r["turns"].split("*")[1]) if "*" in r["turns"] else 1.; M = T(a=bend * k) @ M if bend and r["turns"].split("*")[0] == "knee" and not r.get("twist") else M; V, F = r["V"], r["F"]
                if wedge is not None and r["cut"] == "hide": continue
                if s is not None:
                    q = move(s, M); b = q.bounding_box(); q = q - wedge
                    if q.is_empty(): continue
                    m = q.to_mesh(); V, F = np.asarray(m.vert_properties)[:, :3], np.asarray(m.tri_verts).astype(np.int32)
                else: V = V @ M[:3, :3].T + M[:3, 3]
                if bend and r.get("twist"): z0, z1 = r["twist"]; q = bend * np.clip((V[:, 2] - z0) / (z1 - z0), 0, 1); V = np.stack([V[:, 0] * np.cos(q) - V[:, 1] * np.sin(q), V[:, 0] * np.sin(q) + V[:, 1] * np.cos(q), V[:, 2]], 1)
                if ex: V = V + np.array(r["explode"], float) * r["layer"] * 8 * ex
                VV.append(V); FF.append(F + n); CC.append(np.repeat(c[None], len(F), 0)); n += len(V)
    V = np.vstack(VV).astype(np.float32); F = np.vstack(FF).astype(np.int32); C = np.vstack(CC); S = rs.EmbreeScene(); TriangleMesh(S, V[F])
    d = {"iso": (1, -1.1, .9), "front": (0, 0, 1), "back": (0, 0, -1), "top": (0, -1, .001), "side": (1, 0, .001), "back_iso": (.9, -1.1, -.9)}.get(opt.get("view", "iso")) or tuple(float(v) for v in opt["view"].split(",")); d = np.array(d, float); d /= np.linalg.norm(d)
    up = np.array([0, -1., 0]) if abs(d[1]) < .95 else np.array([0, 0, 1.]); u = np.cross(up, d); u /= np.linalg.norm(u); w = np.cross(d, u); lo, hi = V.min(0), V.max(0)
    if "at" in opt: *c, wd = (float(v) for v in opt["at"].split(",")); c = np.array(c)
    else: c = (lo + hi) / 2; q = V - c; wd = 2.1 * max(np.abs(q @ u).max(), np.abs(q @ w).max())
    g = (np.arange(px) + .5) / px - .5; X, Y = np.meshgrid(g * wd, -g * wd); O = (c + d * 600 + X[..., None] * u + Y[..., None] * w).reshape(-1, 3).astype(np.float32); D = np.broadcast_to(-d, O.shape).astype(np.float32)
    h = S.run(O, D, query="INTERSECT", output=True); hit = h["primID"] >= 0; img = np.ones((px * px, 3)) * np.array([.86, .87, .88]); t = h["primID"][hit]; e = V[F[t]]; N = np.cross(e[:, 1] - e[:, 0], e[:, 2] - e[:, 0]); N /= np.maximum(1e-12, np.linalg.norm(N, axis=1))[:, None]; N *= np.sign(N @ d)[:, None]
    P = O[hit] + D[hit] * h["tfar"][hit][:, None] + N * .004 * max(1, wd / 60); lamp = d * .7 + w * .9 - u * .6; lamp /= np.linalg.norm(lamp); sh = S.run(P.astype(np.float32), np.broadcast_to(lamp, P.shape).astype(np.float32), query="OCCLUDED") < 0 if False else S.run(P.astype(np.float32), np.broadcast_to(lamp, P.shape).astype(np.float32), query="INTERSECT") < 0
    rg = np.random.default_rng(0); ao = np.zeros(len(P)); k = 6
    for _ in range(k): r = rg.normal(size=P.shape); r /= np.linalg.norm(r, axis=1)[:, None]; r = r + N; r /= np.maximum(1e-9, np.linalg.norm(r, axis=1))[:, None]; dist = S.run(P.astype(np.float32), r.astype(np.float32), query="DISTANCE"); ao += np.clip(np.where(np.isfinite(dist), dist, 1e9) / (wd * .12), 0, 1)
    ao /= k; H = lamp + d; H /= np.linalg.norm(H); img[hit] = C[t] * (.62 * ao[:, None] + .75 * (np.clip(N @ lamp, 0, 1) * sh)[:, None]) + .22 * (np.clip(N @ H, 0, 1) ** 40 * sh)[:, None]
    Image.fromarray((np.clip(img, 0, 1) ** (1 / 1.9) * 255).reshape(px, px, 3).astype(np.uint8)).resize((px * 2 // 3, px * 2 // 3), Image.LANCZOS).save(out); print(out, f"{len(F):,} triangles, {wd:.1f} mm wide")
if __name__ == "__main__": main()
