"""python dense/build.py            builds every subsystem in dense/sub/, tests the whole machine, writes the list of parts and the GLB files
python dense/build.py --quick    without the overlap test (about three minutes)
For another machine: DENSE_DESIGN=machines/elbow/design python dense/build.py --quick
Results: dense/out/NAME/ (meshes and manifest), dense/state.json (counts, mass, overlaps, loose parts), dense/parts.csv (every kind of part: count, material, mass, job), dense/out/glb/ (one GLB for each subsystem and one for the whole)."""
import csv, json, os, struct, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from kit import *
import assemble
def one(n):
    t = time.time(); p = subprocess.run([sys.executable, str(ROOT / "dense" / "run.py"), n, "--fast"], capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"}); return n, p.returncode, (p.stdout + p.stderr).strip().splitlines(), time.time() - t
def glb(path, subs):
    """binary glTF: one mesh for each kind, one node for each piece, millimetres turned into metres by the root node"""
    acc, views, blob, meshes, nodes, mats, mid, kids, off = [], [], [], [], [], [], {}, [], 0
    def put(a, target, ctype, typ, **k):
        nonlocal off; b = a.tobytes(); b += b"\0" * (-len(b) % 4); views.append(dict(buffer=0, byteOffset=off, byteLength=len(b), target=target)); blob.append(b); off += len(b); acc.append(dict(bufferView=len(views) - 1, componentType=ctype, count=len(a) if typ != "SCALAR" else a.size, type=typ, **k)); return len(acc) - 1
    for s in subs:
        group = []
        for r in load(s):
            if r["material"] not in mid: d, c, metal, rough, grade = MATERIALS[r["material"]]; mid[r["material"]] = len(mats); mats.append(dict(name=r["material"], pbrMetallicRoughness=dict(baseColorFactor=[round((int(c[i:i + 2], 16) / 255) ** 2.2, 4) for i in (1, 3, 5)] + [1.0], metallicFactor=metal, roughnessFactor=rough), extras=dict(grade=grade, density_g_cm3=d)))
            V, F = r["V"].astype(np.float32), r["F"].astype(np.uint32).reshape(-1); meshes.append(dict(name=r["name"], primitives=[dict(attributes=dict(POSITION=put(V, 34962, 5126, "VEC3", min=V.min(0).tolist(), max=V.max(0).tolist())), indices=put(F, 34963, 5125, "SCALAR"), material=mid[r["material"]])]))
            for k, M in enumerate(r["places"]): nodes.append(dict(name=f"{s}.{r['name']}" + (f".{k + 1}" if len(r["places"]) > 1 else ""), mesh=len(meshes) - 1, matrix=[round(float(x), 6) for x in M.T.reshape(-1)], extras=dict(job=r["job"], turns=r["turns"]))); group.append(len(nodes) - 1)
        nodes.append(dict(name=s, children=group)); kids.append(len(nodes) - 1)
    nodes.append(dict(name="knee", scale=[.001] * 3, children=kids)); J = json.dumps(dict(asset=dict(version="2.0", generator="dense/build.py"), scene=0, scenes=[dict(nodes=[len(nodes) - 1])], nodes=nodes, meshes=meshes, materials=mats, accessors=acc, bufferViews=views, buffers=[dict(byteLength=off)])).encode(); J += b" " * (-len(J) % 4)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f: f.write(struct.pack("<4sII", b"glTF", 2, 28 + len(J) + off) + struct.pack("<I4s", len(J), b"JSON") + J + struct.pack("<I4s", off, b"BIN\0")); [f.write(b) for b in blob]
def table(subs):
    with open(ROOT / "dense" / ("parts.csv" if OUT.name == "out" else f"parts_{OUT.name[4:]}.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["subsystem", "part", "count", "material", "grade", "mass_each_g", "mass_all_g", "turns_with", "job", "note"])
        for s in subs:
            kinds = {}
            for r in json.loads((OUT / s / "manifest.json").read_text())["parts"]: k = kinds.setdefault(r["kind"], dict(r=r, n=0, m=0.0)); k["n"] += len(r["places"]); k["m"] += r["mass_g"] * len(r["places"])
            for k, v in kinds.items(): r = v["r"]; w.writerow([s, k, v["n"], r["material"], MATERIALS[r["material"]][4], f"{v['m'] / v['n']:.4f}", f"{v['m']:.3f}", r["turns"], r["job"], r["note"]])
def main():
    a = sys.argv[1:]; t = time.time(); subs = [s for s in assemble.ACT + assemble.LEGS if (ROOT / "dense" / "sub" / f"{s}.py").exists()]; bad = []
    with ThreadPoolExecutor(2) as pool:
        for n, code, out, dt in pool.map(one, subs): print(f"  {n:14s} {'done' if not code else 'FAILED'} {dt:4.0f} s  " + (out[0].split(': ', 1)[-1] if out and not code else ""), flush=True); code and (bad.append(n), print("      " + "\n      ".join(out[-5:])))
    good = [s for s in subs if s not in bad]; table(good); glb(OUT / "glb" / "whole.glb", good); [glb(OUT / "glb" / f"{s}.glb", [s]) for s in good]; print(f"  list of parts and GLB written, {time.time() - t:.0f} s", flush=True)
    code = subprocess.call([sys.executable, str(ROOT / "dense" / "assemble.py")] + (["--fast"] if "--quick" in a else [])); print(f"  {time.time() - t:.0f} s." + (f" FAILED: {', '.join(bad)}" if bad else " Every subsystem was built.")); return 1 if bad or code else 0
if __name__ == "__main__": sys.exit(main())
