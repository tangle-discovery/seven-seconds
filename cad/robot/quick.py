"""Quick look at the links without Blender: a small software rasteriser (numba), soft studio
light, one shadow map and screen-space occlusion. Seconds instead of minutes on a busy machine.
  python quick.py WORK OUT.jpg stand:tq,squat:tq --size 700x950 --cols 3"""
import sys, json, argparse
from pathlib import Path
import numpy as np, numba as nb
from PIL import Image
HERE = Path(__file__).resolve().parent
from poses import place, VIEWS


@nb.njit(cache=True, fastmath=True)
def raster(P, F, N, UV, M, O, W, H, zb, nb_, ub, mb):
    for t in range(len(F)):
        a, b, c = P[F[t, 0]], P[F[t, 1]], P[F[t, 2]]
        if a[2] < .05 or b[2] < .05 or c[2] < .05: continue
        A = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if A * O[t] <= 0: continue
        x0, x1 = max(0, int(min(a[0], b[0], c[0]))), min(W - 1, int(max(a[0], b[0], c[0])) + 1)
        y0, y1 = max(0, int(min(a[1], b[1], c[1]))), min(H - 1, int(max(a[1], b[1], c[1])) + 1)
        for y in range(y0, y1 + 1):
            for x in range(x0, x1 + 1):
                u = ((b[0] - x) * (c[1] - y) - (b[1] - y) * (c[0] - x)) / A; v = ((c[0] - x) * (a[1] - y) - (c[1] - y) * (a[0] - x)) / A; w = 1 - u - v
                if u < 0 or v < 0 or w < 0: continue
                iz = u / a[2] + v / b[2] + w / c[2]
                if iz <= zb[y, x]: continue
                zb[y, x] = iz; mb[y, x] = M[t]
                k = 1 / iz
                for i in range(3): nb_[y, x, i] = N[t, 0, i] * u + N[t, 1, i] * v + N[t, 2, i] * w
                for i in range(2): ub[y, x, i] = (UV[t, 0, i] * u / a[2] + UV[t, 1, i] * v / b[2] + UV[t, 2, i] * w / c[2]) * k


def gather(D, pose):
    W, lift = place(pose); V, F, N, M, UV, O, o = [], [], [], [], [], [], 0
    for n, T in W.items():
        d = D.get(n[:-2] if n[-2:] in ("_l", "_r") else n)
        if d is None: continue
        T = lift @ T; R = T[:3, :3]; V.append(d["V"] / 1000 @ R.T + T[:3, 3]); F.append(d["F"] + o); N.append(d["N"] @ R.T); M.append(d["M"]); o += len(d["V"])
        UV.append(d["UV"] if "UV" in d else np.zeros((len(d["F"]), 3, 2))); O.append(np.full(len(d["F"]), np.sign(np.linalg.det(R))))
    fl = np.array([[-6, 0, -6], [6, 0, -6], [6, 0, 6], [-6, 0, 6]], float); V.append(fl); F.append(np.array([[0, 2, 1], [0, 3, 2]]) + o)
    N.append(np.tile([0, 1., 0], (2, 3, 1))); M.append(np.array([99, 99])); UV.append(np.zeros((2, 3, 2))); O.append(np.ones(2))
    return [np.concatenate(k) for k in (V, F, N, M, UV, O)]


def look(eye, tgt):
    f = np.array(tgt, float) - eye; f /= np.linalg.norm(f); r = np.cross(f, [0, 1, 0]); r /= np.linalg.norm(r); u = np.cross(r, f); return np.stack([r, u, f])


def box(a, r):
    for ax in (0, 1):
        k = np.pad(a, [(r + 1, r) if i == ax else (0, 0) for i in range(a.ndim)], mode="edge"); c = np.cumsum(k, ax)
        a = (np.take(c, range(2 * r + 1, c.shape[ax]), ax) - np.take(c, range(0, c.shape[ax] - 2 * r - 1), ax)) / (2 * r + 1)
    return a


def render(D, pose, view, W, H, tex=None, ss=2, bg=(226, 220, 206)):
    V, F, N, M, UV, O = gather(D, pose); eye, tgt, fr = VIEWS(view, pose); W_, H_ = W * ss, H * ss
    R = look(eye, tgt); dist = np.linalg.norm(np.array(tgt) - eye); foc = H_ / 2 / (fr / 2 / dist)
    Q = (V - eye) @ R.T; P = np.stack([W_ / 2 + foc * Q[:, 0] / np.maximum(Q[:, 2], 1e-3), H_ / 2 - foc * Q[:, 1] / np.maximum(Q[:, 2], 1e-3), Q[:, 2]], 1)
    zb = np.zeros((H_, W_)); nm = np.zeros((H_, W_, 3)); ub = np.zeros((H_, W_, 2)); mb = np.full((H_, W_), -1)
    raster(P, F, N, UV, M, -O, W_, H_, zb, nm, ub, mb)
    hit = zb > 0; z = 1 / np.maximum(zb, 1e-6); yy, xx = np.mgrid[0:H_, 0:W_]
    dirs = np.stack([(xx - W_ / 2) / foc, -(yy - H_ / 2) / foc, np.ones_like(z)], -1); pos = (dirs * z[..., None]) @ R + eye
    vdir = -(dirs @ R); vdir /= np.linalg.norm(vdir, axis=-1, keepdims=True); n = nm / np.maximum(np.linalg.norm(nm, axis=-1, keepdims=True), 1e-9)
    key = np.array([-1.7, 2.7, 2.3]); S = 1400; Rl = look(key, (0, .7, 0)); Ql = (V - key) @ Rl.T; fl = S / 2 / .36
    Pl = np.stack([S / 2 + fl * Ql[:, 0] / Ql[:, 2], S / 2 - fl * Ql[:, 1] / Ql[:, 2], Ql[:, 2]], 1); zl = np.zeros((S, S)); d_ = np.zeros((S, S, 3)); e_ = np.zeros((S, S, 2)); m_ = np.zeros((S, S), int)
    raster(Pl, F, N, UV, M, -O, S, S, zl, d_, e_, m_)
    q = (pos + n * .004 - key) @ Rl.T; sx, sy = S / 2 + fl * q[..., 0] / q[..., 2], S / 2 - fl * q[..., 1] / q[..., 2]; sh = np.zeros_like(z); zl = 1 / np.maximum(zl, 1e-6)
    for i, j in ((-3, -1), (-1, 3), (1, -3), (3, 1), (0, 0), (-6, 4), (6, -4), (4, 6), (-4, -6)):
        sh += zl[np.clip(sy + j, 0, S - 1).astype(int), np.clip(sx + i, 0, S - 1).astype(int)] > q[..., 2] - .003
    sh /= 9
    ao = np.zeros_like(z); rng = np.random.default_rng(1); k = 18                   # screen-space occlusion
    for i in range(k):
        a = i * 2.4; rad = .07 * ((i + 1) / k); dx = np.clip(xx + (np.cos(a) * rad * foc / z), 0, W_ - 1).astype(int); dy = np.clip(yy + (np.sin(a) * rad * foc / z), 0, H_ - 1).astype(int)
        v = pos[dy, dx] - pos; L = np.linalg.norm(v, axis=-1) + 1e-6; ao += np.clip((v * n).sum(-1) / L - .08, 0, 1) * (L < .16) * hit[dy, dx]
    ao = np.clip(1 - 1.9 * box(ao / k, 2), 0.05, 1)
    pal = list(json.load(open(HERE / "palette.json")).values()); lin = lambda c: (np.asarray(c, float) / 255) ** 2.2
    col = np.zeros((H_, W_, 3)); met = np.zeros_like(z); rgh = np.full_like(z, .9)
    for i, p in enumerate(pal): k_ = mb == i; col[k_] = lin(p["rgb"]); met[k_] = p["metal"]; rgh[k_] = p["rough"]
    if tex is not None:
        T, Tm = tex; k_ = (mb >= 0) & (mb != 99) & (mb != 5); s = T.shape[0]; ui = np.clip(ub[..., 0] * s, 0, s - 1).astype(int); vi = np.clip(ub[..., 1] * s, 0, s - 1).astype(int)
        col[k_] = lin(T[vi, ui][k_]); s = Tm.shape[0]; ui = np.clip(ub[..., 0] * s, 0, s - 1).astype(int); vi = np.clip(ub[..., 1] * s, 0, s - 1).astype(int); o = Tm[vi, ui][k_] / 255.; ao[k_] *= o[:, 0]; rgh[k_] = o[:, 1]; met[k_] = o[:, 2]
    k_ = mb == 99; col[k_] = lin(bg)
    ld = key - pos; ld /= np.linalg.norm(ld, axis=-1, keepdims=True); dif = np.clip((n * ld).sum(-1), 0, 1) * sh
    rim = np.array([.5, .55, -.8]); rim /= np.linalg.norm(rim); side = np.array([.93, .25, .1]); side /= np.linalg.norm(side)
    irr = dif[..., None] * np.array([1.75, 1.68, 1.55]) + ao[..., None] * ((.36 + .24 * n[..., 1:2]) * np.array([.95, .97, 1.]) + np.clip(n @ rim, 0, 1)[..., None] * .5 + np.clip(n @ side, 0, 1)[..., None] * .28)
    r = 2 * (n * vdir).sum(-1, keepdims=True) * n - vdir; al = rgh ** 2 + .003

    def lobe(d, wid):
        c = np.clip((r * d).sum(-1), -1, 1); w = wid + al * .9; return np.clip(1 - (1 - c) / w, 0, 1) ** 1.5 * wid / w
    env = .20 + .30 * np.clip(r[..., 1] * .5 + .5, 0, 1) + 3.2 * lobe(ld, .10) * (.35 + .65 * sh) + 1.6 * lobe(side, .05) + 1.9 * lobe(rim, .10)
    env = env - .16 * np.clip(-r[..., 1], 0, 1); nv = np.clip((n * vdir).sum(-1), 0, 1); f0 = .04 * (1 - met[..., None]) + col * met[..., None]
    fres = f0 + (np.maximum(1 - rgh[..., None], f0) - f0) * (1 - nv[..., None]) ** 5
    c = col * (1 - met[..., None]) * irr * .62 + fres * env[..., None] * (.25 + .75 * ao[..., None]); c[k_] = (col * irr * .47)[k_]
    fade = np.clip((np.linalg.norm(pos[..., [0, 2]], axis=-1) - .8) / 1.6, 0, 1)[..., None]; far = lin(bg) * .92; c = np.where(k_[..., None], c * (1 - fade) + far * fade, c); c[~hit] = far
    c = c * 1.05; c = (c * (2.51 * c + .03)) / (c * (2.43 * c + .59) + .14) * 1.08
    im = (np.clip(c, 0, 1) ** (1 / 2.2) * 255).astype(np.uint8); return Image.fromarray(im).resize((W, H), Image.LANCZOS)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("work"); ap.add_argument("out"); ap.add_argument("shots"); ap.add_argument("--size", default="640x860"); ap.add_argument("--cols", type=int, default=4); ap.add_argument("--tex")
    A = ap.parse_args(); W, H = map(int, A.size.split("x")); D = {f.stem: dict(np.load(f)) for f in Path(A.work).glob("*.npz")}; tex = None
    if A.tex: tex = [np.array(Image.open(f"{A.tex}_{k}.png").convert("RGB")) for k in ("base", "orm")]
    I = [render(D, *s.split(":"), W, H, tex) for s in A.shots.split(",")]; c = min(A.cols, len(I)); S = Image.new("RGB", (W * c, H * (-(-len(I) // c))))
    for i, m in enumerate(I): S.paste(m, (i % c * W, i // c * H))
    if S.width > 2000: S = S.resize((2000, round(S.height * 2000 / S.width)), Image.LANCZOS)
    S.save(A.out, quality=90); print(A.out, S.size)
