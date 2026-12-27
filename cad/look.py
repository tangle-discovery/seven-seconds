"""python cad/look.py [outdir] [angle]   pictures of the last cad/out/knee.glb: half section, flat section, outside, taken apart."""
import json, pathlib, struct, sys
import numpy as np
import manifold3d as mf
OUT = pathlib.Path(__file__).resolve().parent / "out"


def load(path=OUT / "knee.glb"):
    """Every node as (name, extras, colour, vertices in mm, triangles)."""
    b = path.read_bytes(); n = struct.unpack("<I", b[12:16])[0]; js = json.loads(b[20:20 + n]); raw = b[28 + n:]
    T = {5123: np.uint16, 5125: np.uint32, 5126: np.float32}; W = {"SCALAR": 1, "VEC3": 3}
    def arr(i):
        a = js["accessors"][i]; v = js["bufferViews"][a["bufferView"]]
        return np.frombuffer(raw, T[a["componentType"]], a["count"] * W[a["type"]], v["byteOffset"]).reshape(-1, W[a["type"]])
    out = []
    for nd in js["nodes"]:
        if "mesh" not in nd or "cut_of" in nd.get("extras", {}): continue
        p = js["meshes"][nd["mesh"]]["primitives"][0]; v = arr(p["attributes"]["POSITION"]).astype(float) * 1000; t = arr(p["indices"]).reshape(-1, 3).astype(int)
        if "matrix" in nd:
            M = np.array(nd["matrix"]).reshape(4, 4).T; v = v @ M[:3, :3].T + M[:3, 3] * 1000
        m = js["materials"][p["material"]]; out.append((nd["name"], nd["extras"], np.array(m["pbrMetallicRoughness"]["baseColorFactor"][:3]) ** (1 / 2.2), v, t, m["name"]))
    return out


def solid(v, t):
    """Weld and hand to manifold."""
    q = np.round(v, 4); u, inv = np.unique(q, axis=0, return_inverse=True); t = inv.reshape(-1)[t]
    t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 0] != t[:, 2])]
    m = mf.Mesh(vert_properties=u.astype(np.float32), tri_verts=t.astype(np.uint32)); m.merge()
    return mf.Manifold(m)


def rotz(a): c, s = np.cos(a), np.sin(a); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def flat(parts, angle, ax, z=None):
    """True flat section: through the axis at `angle` (deg), or square to it at height z."""
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path
    R = np.array([[1, 0, 0], [0, 0, -1], [0, 1.0, 0]]) if z is None else np.eye(3)
    for name, ex, col, v, t, mat in parts:
        w = (v @ rotz(-np.radians(angle)).T) @ (np.array([[1, 0, 0], [0, 0, 1], [0, -1.0, 0]]).T) if z is None else v - [0, 0, z]
        if w[:, 2].min() > 0 or w[:, 2].max() < 0: continue
        s = solid(w, t); ps = s.slice(1e-4).to_polygons() if s.status() == mf.Error.NoError else []
        if not ps: print("  no section for", name, s.status()) if s.status() != mf.Error.NoError else None; continue
        vs, cs = [], []
        for p in ps:
            p = np.asarray(p)
            if z is None: p = np.c_[p[:, 0], p[:, 1]]
            vs += list(p) + [p[0]]; cs += [Path.MOVETO] + [Path.LINETO] * (len(p) - 1) + [Path.CLOSEPOLY]
        a = np.array(vs)
        if z is None: a = np.c_[a[:, 1] * 1.0, a[:, 0]]
        ax.add_patch(PathPatch(Path(a, cs), fc=np.clip(col * 0.9 + 0.1, 0, 1), ec="k", lw=0.25))
    ax.set_aspect("equal"); ax.autoscale_view()


def main(out=str(pathlib.Path(__file__).resolve().parents[1] / "scratch/look"), angle="0"):
    out = pathlib.Path(out); out.mkdir(parents=True, exist_ok=True); parts = load()
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    for a in [float(x) for x in angle.split(",")]:
        f, ax = plt.subplots(figsize=(20, 22)); flat(parts, a, ax)
        ax.set_xticks(range(0, 75, 5)); ax.set_yticks(range(-40, 41, 5)); ax.grid(alpha=0.25); f.savefig(out / f"section_{a:.0f}.png", dpi=70, bbox_inches="tight"); plt.close(f)
    if "--flat" in sys.argv: return
    views = [("cut", True, 0, (95, -150, 105), (0, 0, 27), 45), ("cut_rear", True, 0, (95, -150, -60), (0, 0, 28), 45), ("outside", False, 0, (120, -120, 140), (0, 0, 30), 45), ("rear", False, 0, (80, -120, -130), (0, 0, 28), 45), ("apart", False, 2.2, (420, -420, 150), (0, 0, 90), 50)]
    for name, cutaway, ex, cam, tgt, fov in [v for v in views if v[0] in sys.argv] or views:
        picture(tris(parts, cutaway, ex), out / f"{name}.png", cam, tgt, fov * 0.62); print(out / f"{name}.png", flush=True)


WHOLE = ("wire_", "sun1", "carrier1_front", "sun2", "planet", "pin", "needles", "output_bearing_rollers")


def tris(parts, cutaway=False, explode=0.0, whole=WHOLE):
    """All triangles with a colour each; with cutaway the front half (y < 0) is cut off and capped."""
    P, C = [], []
    for name, ex, col, v, t, mat in parts:
        w = v + [0, 0, ex["lift_mm"] * explode]
        if cutaway and not name.startswith(whole):
            m = solid(w, t)
            if m.status() == mf.Error.NoError:
                g = m.trim_by_plane((0.0, 1.0, 0.0), 0.0).to_mesh(); w, t = np.asarray(g.vert_properties)[:, :3], np.asarray(g.tri_verts).astype(int)
                if len(t) == 0: continue
        P.append(w[t]); C.append(np.repeat(col[None] * (0.95 if mat not in ("gearsteel", "bearingsteel") else 1.05), len(t), 0))
    return np.concatenate(P), np.concatenate(C)


def picture(tc, path, cam, tgt, fov=28, size=(1500, 1150), ss=2):
    """Plain software picture: one soft light, crevice shading from depth, edges where the normal turns. No graphics card needed."""
    from PIL import Image
    from scipy.ndimage import gaussian_filter
    P, C = tc; W, H = size[0] * ss, size[1] * ss; cam, tgt = np.array(cam, float), np.array(tgt, float)
    f = tgt - cam; f /= np.linalg.norm(f); r = np.cross(f, [0, 0, 1.0]); r /= np.linalg.norm(r); u = np.cross(r, f); k = H / 2 / np.tan(np.radians(fov / 2))
    q = P.reshape(-1, 3) - cam; z = q @ f; X = np.c_[W / 2 + k * (q @ r) / z, H / 2 - k * (q @ u) / z, z].reshape(-1, 3, 3)
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]); l = np.linalg.norm(n, axis=1); ok = l > 1e-9; X, n, C = X[ok], n[ok] / l[ok, None], C[ok]
    zb, tb = _raster(X, W, H); hit = tb >= 0; N = np.zeros((H, W, 3)); A = np.ones((H, W, 3)) * 0.965
    N[hit] = n[tb[hit]]; A[hit] = C[tb[hit]]
    vd = -f; flip = (N @ vd) < 0; N[flip] *= -1
    key = np.array([-0.35, -0.75, 0.75]); key /= np.linalg.norm(key); key = key if f[2] < 0 else np.array([0.3, -0.8, -0.45]) / np.linalg.norm([0.3, -0.8, -0.45])
    d = np.clip(N @ key, 0, 1); sky = 0.5 + 0.5 * (N @ np.array([0, 0, 1.0 if f[2] < 0 else -1.0])); h = key + vd; h /= np.linalg.norm(h); sp = np.clip(N @ h, 0, 1) ** 40
    I = np.where(hit, 0.30 + 0.32 * sky + 0.50 * d, 1.0); Z = np.where(hit, zb, zb[hit].max() + 25)
    for s_, g in ((6, 0.05), (20, 0.018)): I *= np.clip(1 - np.clip(Z - gaussian_filter(Z, s_ * ss / 2), 0, 12) * g, 0.45, 1.0)
    img = A * I[..., None] + (0.22 * sp * hit)[..., None]
    e = np.zeros((H, W), bool)
    for ax in (0, 1): e |= (np.abs(Z - np.roll(Z, 1, ax)) > 0.5) | ((N * np.roll(N, 1, ax)).sum(-1) < 0.8) & hit & np.roll(hit, 1, ax)
    img[e] *= 0.55
    img = (np.clip(img, 0, 1) * 255).astype(np.uint8); Image.fromarray(img).resize(size, Image.LANCZOS).save(path)


def _raster(X, W, H):
    import numba as nb
    @nb.njit(fastmath=True)
    def go(X, W, H):
        zb = np.full((H, W), 1e9); tb = np.full((H, W), -1, np.int64)
        for t in range(len(X)):
            ax, ay, az = X[t, 0]; bx, by, bz = X[t, 1]; cx, cy, cz = X[t, 2]
            if az < 1 or bz < 1 or cz < 1: continue
            D = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
            if abs(D) < 1e-12: continue
            x0, x1 = max(0, int(min(ax, bx, cx))), min(W - 1, int(max(ax, bx, cx)) + 1); y0, y1 = max(0, int(min(ay, by, cy))), min(H - 1, int(max(ay, by, cy)) + 1)
            for y in range(y0, y1 + 1):
                for x in range(x0, x1 + 1):
                    u = ((bx - x) * (cy - y) - (by - y) * (cx - x)) / D; v = ((cx - x) * (ay - y) - (cy - y) * (ax - x)) / D; w = 1 - u - v
                    if u < 0 or v < 0 or w < 0: continue
                    z = 1 / (u / az + v / bz + w / cz)
                    if z < zb[y, x]: zb[y, x] = z; tb[y, x] = t
        return zb, tb
    return go(X, W, H)


if __name__ == "__main__": main(*[a for a in sys.argv[1:3] if not a.startswith('-')])
