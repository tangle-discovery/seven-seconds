"""python dense/pack.py [--no-page]: the whole dense machine, small enough for one page.
Reads every dense/out/NAME/manifest.json, welds and shades each mesh, takes away the triangles nobody can see (three levels), quantises, codes, and writes
scratch/page/dense/machine.bin (geometry and places) and machine.json (rows, jobs, notes), then builds page/index.html. Meshes that did not change are remembered."""
import hashlib, json, os, pathlib, subprocess, sys, time, struct, re, math
import numpy as np, numba as nb
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT / "dense"))
import slot
OUT, KEEP = ROOT / "dense" / "out", ROOT / "scratch" / "page" / "dense"
SUBS = ["stator_core", "winding", "rotor", "stage_one", "stage_two", "output", "gear_housing", "motor_housing", "board", "wiring", "thigh", "thigh_fit", "shin", "shin_fit", "foot"]
VERSION = "11"                                                       # change it when the way of packing changes

@nb.njit(cache=True)
def crease(V, F, cosc):
    """corners round one point that are joined by edges softer than the crease share one point and one normal. Returns the group of every corner and the normals"""
    n = len(F); N = np.zeros((n, 3)); U = np.zeros((n, 3))
    for i in range(n):
        a, b, c = V[F[i, 0]], V[F[i, 1]], V[F[i, 2]]; x = np.cross(b - a, c - a); N[i] = x; l = math.sqrt((x * x).sum())
        if l > 0: U[i] = x / l
    head = np.zeros(len(V) + 1, np.int64)
    for i in range(n):
        for k in range(3): head[F[i, k] + 1] += 1
    head = np.cumsum(head); at = head.copy(); inc = np.zeros(3 * n, np.int64)
    for i in range(n):
        for k in range(3): inc[at[F[i, k]]] = i * 3 + k; at[F[i, k]] += 1
    G = np.zeros(3 * n, np.int64); S = np.zeros((3 * n, 3)); W = np.zeros(3 * n, np.int64); g = 0; par = np.zeros(4096, np.int64)
    for v in range(len(V)):
        a, b = head[v], head[v + 1]; m = b - a
        if m > 4096: par = np.zeros(m, np.int64)
        for x in range(m): par[x] = x
        for x in range(m):
            cx = inc[a + x]; i = cx // 3; k = cx % 3; nx = F[i, (k + 1) % 3]
            for y in range(m):                                      # the neighbour that shares the edge v - nx
                cy = inc[a + y]; j = cy // 3
                if y == x or F[j, (cy % 3 + 2) % 3] != nx: continue
                flat = (N[i] * N[i]).sum() < 1e-16 or (N[j] * N[j]).sum() < 1e-16
                if flat or U[i, 0] * U[j, 0] + U[i, 1] * U[j, 1] + U[i, 2] * U[j, 2] > cosc:
                    p = x
                    while par[p] != p: p = par[p]
                    q = y
                    while par[q] != q: q = par[q]
                    par[max(p, q)] = min(p, q)
        for x in range(m):
            p = x
            while par[p] != p: p = par[p]
            c = inc[a + x]
            if p == x: G[c] = g; W[g] = v; g += 1
            else: G[c] = G[inc[a + p]]
            S[G[c]] += N[c // 3]
    for i in range(g):
        l = math.sqrt((S[i] * S[i]).sum())
        if l > 0: S[i] /= l
        else: S[i, 2] = 1
    return G, S[:g], W[:g]

def shade(V, F, crease_deg=38):
    G, N, W = crease(V.astype(np.float64), F.astype(np.int64), math.cos(math.radians(crease_deg))); return V[W].astype(np.float32), N.astype(np.float32), G.reshape(-1, 3).astype(np.uint32)

def lathe(V, F):
    """axis (0 none, 1 x, 2 y, 3 z) and centre of the turned body, if more than a third of the skin is one"""
    a, b, c = V[F[:, 0]].astype(float), V[F[:, 1]].astype(float), V[F[:, 2]].astype(float); n = np.cross(b - a, c - a); l = np.linalg.norm(n, axis=1); ok = l > 1e-12
    if not ok.any(): return 0, [0, 0, 0]
    n = n[ok] / l[ok, None]; ar = l[ok] / 2; m = ((a + b + c) / 3)[ok]; mid = (V.min(0) + V.max(0)) / 2; best = (.42, 0, np.zeros(3))
    for ax in (2, 0, 1):
        for o in (np.zeros(3), mid):
            q = m - o; q[:, ax] = 0; r = np.linalg.norm(q, axis=1); e = np.zeros(3); e[ax] = 1; t = np.cross(e, q) / np.maximum(r, 1e-9)[:, None]
            good = np.abs((n * t).sum(1)) < .06; curved = np.abs((n * q).sum(1) / np.maximum(r, 1e-9)) > .2; s = ar[good].sum() / ar.sum() + .4 * ar[good & curved].sum() / ar.sum() - (.0 if (good & curved).any() else .3)
            if s > best[0] + 1e-3: best = (s, ax + 1, o)
    return best[1], [round(float(x), 4) for x in best[2]]

def digest(V, F): return hashlib.blake2b(V.tobytes() + F.tobytes() + VERSION.encode(), digest_size=9).hexdigest()

def rows():
    R = []
    for s in SUBS:
        f = OUT / s / "manifest.json"
        if not f.exists(): print("not built yet:", s); continue
        for r in json.loads(f.read_text())["parts"]:
            try: z = np.load(OUT / s / r["mesh"]); V, F = z["V"].astype(np.float32), z["F"].astype(np.int32)
            except Exception as e: print("cannot read", s, r["mesh"], e); continue
            P = np.array(r["places"], float).reshape(-1, 4, 4); neg = np.linalg.det(P[:, :3, :3]) < 0
            for side in (False, True):
                if not (neg == side).any(): continue
                q = {k: r[k] for k in ("name", "kind", "material", "job", "turns", "cut", "explode", "layer", "note", "mass_g")} | dict(twist=r.get("twist")) | dict(sub=s, V=V, F=F, P=P[neg == side])
                if side: q["V"] = V * np.float32([-1, 1, 1]); q["F"] = F[:, ::-1].copy(); q["P"] = q["P"] @ np.diag([-1., 1, 1, 1])
                R.append(q)
    return R

ROUND = re.compile(r"wire|cord|spring|knot|strand|braid|lacing|thread_tail|fibre|safety|lead|solder|glue|bead|weld|grease")
def errors(rad, name, sub, ax=0):
    """how far the drawn skin may lie from the true one, mm, for three distances; and how many triangles the finest may keep before it has to give a little more"""
    e = float(np.clip(rad * .0019, .011, .062)); cap = float(np.clip(105 * rad, 640, 7600)) * (2.2 if sub in ("stage_one", "stage_two", "winding", "rotor") else 1)
    far = 8 if ax and rad > 10 else 22                            # a big round part keeps its corners small even far away; page/live/pack.js holds the same rule
    return [e, e * 5, e * far], [.03 + e * 2, e * 9, e * far * 1.36], e / 2.2, cap

def skins():
    """the table of materials (dense/render/materials.py), read without Blender"""
    t = (ROOT / "dense/render/materials.py").read_text(); d = {}; exec(t[t.index("D = dict("):t.index("def make(")], d); keep = ("base", "metal", "rough", "aniso", "finish", "pitch", "slope", "edge", "edge_col", "coat", "coat_rough", "grain", "grain_mm", "wave", "wave_mm", "ior", "trans"); from lay import MATERIALS
    lin = lambda h: [round((int(h[i:i + 2], 16) / 255) ** 2.2, 4) for i in (1, 3, 5)]; full = {k: d["D"] | (d["T"].get(k) or dict(base=lin(m[1]), metal=float(m[2]), rough=m[3])) for k, m in MATERIALS.items()}
    return {k: {q: v for q, v in p.items() if q in keep} | dict(grade=MATERIALS[k][4], rho=MATERIALS[k][0], cut={q: v for q, v in d["cut_look"](k, dict(p)).items() if q in ("base", "metal", "rough", "aniso", "pitch", "slope")}) for k, p in full.items()}

def main():
    slot.take("look"); t = time.time(); KEEP.mkdir(parents=True, exist_ok=True); R = rows(); M = {}; jobs = []; raw = KEEP / f"raw{os.getpid()}.bin"; at = 0
    with open(raw, "wb") as fh:
        for r in R:
            r["h"] = h = digest(r["V"], r["F"])
            if h in M: continue
            M[h] = r; f = KEEP / f"{h}.bin"; g = KEEP / f"{h}.json"
            if f.exists() and g.exists() and ((o := json.loads(g.read_text())).get("far") or not o["ax"] or o["rad"] <= 10): continue
            ax, c = lathe(r["V"], r["F"]); lo, hi = r["V"].min(0), r["V"].max(0); mid = (lo + hi) / 2; rad = float(np.linalg.norm(r["V"] - mid, axis=1).max()); soft = 72 if ROUND.search(r["name"]) and "screw" not in r["name"] else 38; g.write_text(json.dumps(dict(far=1, soft=soft, ax=ax, c=c, mid=mid.round(4).tolist(), rad=round(rad, 4), half=((hi - lo) / 2).round(4).tolist())))
            V, N, F = shade(r["V"], r["F"], soft); e, w, st, cap = errors(rad, r["name"], r["sub"], ax); j = dict(cap=cap, soft=soft, nv=len(V), nf=len(F), v=at, err=e, w=w, step=st, out=str(f)); at += V.nbytes; j["n"] = at; at += N.nbytes; j["f"] = at; at += F.nbytes; fh.write(V.tobytes()); fh.write(N.tobytes()); fh.write(F.tobytes()); jobs.append(j)
    if jobs:
        q = KEEP / f"jobs{os.getpid()}.json"; q.write_text(json.dumps(dict(raw=str(raw), jobs=jobs))); print(f"{len(jobs)} meshes are new, {time.time() - t:.0f} s so far", flush=True); subprocess.run(["node", str(ROOT / "page/tools/shrink.mjs"), str(q)], check=True); q.unlink()
    raw.unlink(); C, F, I0, I1, H, idx = [], [], [], [], [], {}; lev = [0, 0, 0]; pts = 0
    for h in M:                                                     # the coarsest level of every mesh goes into the first file, all the rest into the second
        b = (KEEP / f"{h}.bin").read_bytes(); n = struct.unpack("<I", b[:4])[0]; J = json.loads(b[4:4 + n]); o = 4 + n; C.append(b[o:o + J["vc"]]); o += J["vc"]; F.append(b[o:o + J["vb"]]); o += J["vb"]
        for k in range(3): (I0 if k == J["kc"] else I1).append(b[o:o + J["ib"][k]]); o += J["ib"][k]; lev[k] += (J["ni"][k] or J["ni"][k - 1] or J["ni"][0]) // 3
        g = json.loads((KEEP / f"{h}.json").read_text()); idx[h] = len(H); H.append([J["n"], J["nc"], J["g"], J["gc"], J["kc"], *[round(x, 4) for x in J["lo"]], round(J["step"], 7), *J["ni"], J["vc"], J["vb"], *J["ib"], g["ax"], *g["c"], *g["mid"], g["rad"], *g["half"], g["soft"]]); pts += J["n"]
    places = np.concatenate([r["P"][:, :3, :].reshape(-1, 12) for r in R]).astype(np.float32); one, two = [places.T.tobytes(), b"".join(C), b"".join(I0)], [b"".join(F), b"".join(I1)]
    head = dict(sizes=[[len(s) for s in one], [len(s) for s in two]], meshes=H, skins=skins(), rows=[[r["sub"], r["name"], r["kind"], r["material"], r["job"], r["turns"], r["cut"], r["explode"], r["layer"], r["mass_g"], idx[r["h"]], len(r["P"]), r["note"], r["twist"]] for r in R])
    (KEEP / "machine0.bin").write_bytes(b"".join(one)); (KEEP / "machine1.bin").write_bytes(b"".join(two)); (KEEP / "machine.json").write_text(json.dumps(head, separators=(",", ":"))); import zlib
    print(f"{len(places)} pieces, {len(R)} rows, {len(H)} meshes; triangles kept {lev[0]:,} / {lev[1]:,} / {lev[2]:,} of {sum(len(r['F']) for r in M.values()):,}, placed at the finest {sum(H[idx[r['h']]][9] // 3 * len(r['P']) for r in R):,}; points {pts:,}")
    print("gzipped:", [len(zlib.compress(b"".join(x), 9)) for x in (one, two)], "words", len(zlib.compress((KEEP / "machine.json").read_bytes(), 9)), f"{time.time() - t:.1f} s")
    live = {f"{h}.{x}" for h in M for x in ("bin", "json")}; [f.unlink() for f in KEEP.glob("*.*") if len(f.stem) == 18 and f.name not in live and time.time() - f.stat().st_mtime > 7200]
    if "--no-page" not in sys.argv and (ROOT / "page/build.mjs").exists(): subprocess.run(["node", str(ROOT / "page/build.mjs")], check=True)
if __name__ == "__main__": main()
