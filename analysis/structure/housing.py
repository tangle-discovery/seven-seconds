"""The 7075 gear housing under the hard cases, on the drawing's own solid (cad/parts.py gear_housing), in two codes with two meshers.

landing   one foot, 0.10 m, on the edge of the sole: gear torque and knee force of knee.motion.impact, sideways moment of knee.bearing.knee_loads
torque    210 Nm at the output (1.5 times the peak), nothing else
Loads: torque as even pressure on one flank of each of the six lug slots, over the length where the lugs of ring 2 and the tabs of ring 1's cup stand. Leg force as a cosine push on the bearing seat. Tilt half on the seat's shoulder, half on the face the
keeper is screwed to, both as a cosine. Held: the ring-shaped face the thigh bracket is bolted to, which is stiffer than a real bracket. Stress within 0.6 mm of that face's edge is left out.
python analysis/structure/housing.py        writes housing.json"""
import json, math, os, pathlib, subprocess, sys, time
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]; HERE = pathlib.Path(__file__).resolve().parent
TMP = pathlib.Path(__file__).resolve().parents[2] / "build/fem"; TMP.mkdir(parents=True, exist_ok=True); STEP = TMP / "gear_housing_now.step"; ROUND = .5
E0, NU = 71.5e3, .33


def problem():
    from layout import Layout
    from knee import bearing, motion, structure
    L = Layout(); T0 = structure._spec()["peak_torque_Nm"]; h = bearing.knee_loads()["hard"]["edge"]; imp = motion.impact(case="landing")["torque_Nm"]; both = structure.ring_torque(None, 1.0)["both_Nm"]
    return dict(rob=L.obD, roo=L.ob_out, zo0=L.z_ob0, zf=L.z_ob1 - L.c["proud"], rfr=L.r_front, R=L.R, zt=L.z_th1, r2=L.r_ring2, zs=L.z_st1 + .35, zl=L.z_rim0, zn=L.z_neck0 + .02, slot=2.5, rs=L.r_lug_o + .25, rq=L.r_sp_i + .9, zstep=L.z_rim1 + .05,
                landing=dict(T=imp * both, Fr=h["Fr_N"], M=h["M_Nm"]), torque=dict(T=1.5 * T0 * both, Fr=0.0, M=0.0))


def make(r=ROUND):
    """The drawing's solid. The lug slots' inside corners get radius r here if the drawing left them sharp: an end mill leaves one anyway, and at a sharp corner the stress has no value, only a mesh size."""
    from layout import Layout
    import parts as P
    from build123d import Axis, export_step, fillet
    L = Layout(); b = P.gear_housing(L); e = [q for q in corners(b.edges().filter_by(Axis.Z), L)]
    if r and e: b = fillet(e, r)
    export_step(b, str(STEP)); print("slot corners rounded here:", len(e), "with", r, "volume", round(b.volume, 1), "valid", b.is_valid)


def corners(edges, L):
    """Sharp axial edges where a flank of a lug slot meets its outer wall."""
    out = []
    for q in edges:
        c = q.center(); a = round(math.atan2(c.Y, c.X) / math.radians(60)) * math.radians(60); u, v = c.X * math.cos(a) + c.Y * math.sin(a), -c.X * math.sin(a) + c.Y * math.cos(a)
        if min(abs(u - L.r_lug_o - .25), abs(u - L.r_sp_i - .9)) < .01 and abs(abs(v) - 2.5) < .01 and c.Z < L.z_neck0 + .1: out.append(q)
    return out


LUGS = [math.radians(60 * k) for k in range(6)]


def tag(p, c, box, normal_z=None):
    """Which load face is this? c centre of the face, box its bounds."""
    x, y, z = c; r = math.hypot(x, y); flat = abs(box[5] - box[2]) < 1e-3
    if flat and abs(z - p["zt"]) < 1e-3: return "fix"
    if flat and abs(z - p["zo0"]) < 1e-3: return "lip"
    if flat and abs(z - p["zf"]) < 1e-3: return "face"
    if abs(box[2] - p["zo0"]) < 1e-2 and abs(box[5] - p["zf"]) < 1e-2 and max(abs(box[k]) for k in (0, 1, 3, 4)) < p["rob"] + .01: return "seat"
    for a in LUGS:
        u, v = x * math.cos(a) + y * math.sin(a), -x * math.sin(a) + y * math.cos(a)
        if u > p["r2"] - 1 and abs(v - p["slot"]) < .02 and box[5] <= p["zn"] + .05: return "slot"
    return None


def round_corner(p, c, box):
    """Rounded corner of a loaded flank, in the length that carries load."""
    for a in LUGS:
        u, v = c[0] * math.cos(a) + c[1] * math.sin(a), -c[0] * math.sin(a) + c[1] * math.cos(a)
        if 2.5 - ROUND < v < 2.5 and min(abs(u - p["rs"]), abs(u - p["rq"])) < ROUND and box[5] < p["zn"] + .1 and box[5] - box[2] > .5: return True
    return False


def pressures(p, load, I):
    """Peak values of the assumed shapes. I: integrals over the faces found by each code itself, so both carry exactly the same resultant."""
    return dict(slot=load["T"] * 1000 / I["slot_r"], seat=load["Fr"] / I["seat_c"], lip=load["M"] * 500 / I["lip_xc"], face=load["M"] * 500 / I["face_xc"])


def ngs(p, load, h=2.4, order=2, fine=.8, tip=.2):
    from netgen.occ import OCCGeometry
    from netgen.meshing import MeshingParameters
    from ngsolve import Mesh, VectorH1, H1, L2, BilinearForm, LinearForm, GridFunction, grad, CF, x, y, z, ds, dx, InnerProduct, SetNumThreads, Sym, Trace, Id, sqrt, IfPos, Integrate, specialcf, Preconditioner, CGSolver, SetVisualization
    SetNumThreads(1); t0 = time.time(); geo = OCCGeometry(str(STEP)); s = geo.shape
    for f in s.faces:
        b = f.bounding_box; f.name = tag(p, (f.center.x, f.center.y, f.center.z), (b[0].x, b[0].y, b[0].z, b[1].x, b[1].y, b[1].z)) or "free"
    mp = MeshingParameters(maxh=h, grading=.35)
    for a in LUGS:
        for v in (-2.5, 2.5):
            for zz in np.linspace(p["zs"] + 1.5, p["zn"], 5): mp.RestrictH((p["r2"] + 1.5) * math.cos(a) - v * math.sin(a), (p["r2"] + 1.5) * math.sin(a) + v * math.cos(a), zz, fine)
    for a in LUGS:                                                                                                            # the loaded flank's corner is where the peak sits
        for u in (.1, .25, .4):
            for zz in np.arange(p["zl"], p["zn"] + tip, tip * 1.5): v = 2.5 - ROUND + math.sqrt(ROUND**2 - (ROUND - u)**2); w = (p["rs"] if zz > p["zstep"] else p["rq"]) - u; mp.RestrictH(w * math.cos(a) - v * math.sin(a), w * math.sin(a) + v * math.cos(a), zz, tip)
    for a in np.linspace(0, 2 * math.pi, 90): mp.RestrictH(p["rob"] * math.cos(a), p["rob"] * math.sin(a), p["zo0"], fine * 1.3)
    mesh = Mesh(OCCGeometry(s).GenerateMesh(mp=mp)); mesh.Curve(2); V = VectorH1(mesh, order=order, dirichlet="fix"); u, v = V.TnT()
    mu, lam = E0 / 2 / (1 + NU), E0 * NU / (1 + NU) / (1 - 2 * NU); eps = lambda w: Sym(grad(w)); sig = lambda w: 2 * mu * eps(w) + lam * Trace(eps(w)) * Id(3); r = sqrt(x * x + y * y); c = x / r; cp = IfPos(c, c, 0); cm = IfPos(c, 0, -c)
    on = IfPos(z - p["zl"], 1, 0); J = lambda f, n: Integrate(CF(f) * ds(n, bonus_intorder=6), mesh); I = dict(slot_r=J(on * sqrt(r * r - 6.25), "slot"), seat_c=J(cp, "seat"), lip_xc=J(x * cp, "lip"), face_xc=J(-x * cm, "face")); q = pressures(p, load, I); n = specialcf.normal(3)
    a = BilinearForm(V, symmetric=True); a += InnerProduct(sig(u), eps(v)) * dx; L = LinearForm(V); L += -q["slot"] * on * (n * v) * ds("slot", bonus_intorder=6); L += q["seat"] * cp * v[0] * ds("seat")
    L += -q["lip"] * cp * v[2] * ds("lip"); L += q["face"] * cm * v[2] * ds("face")                                          # shoulder pushed back on +x, keeper pulls forward on -x
    pre = Preconditioner(a, "bddc"); a.Assemble(); L.Assemble(); g = GridFunction(V); g.vec.data = CGSolver(a.mat, pre.mat, tol=1e-8, maxiter=1500) * L.vec
    S = sig(g); vm = sqrt(.5 * ((S[0, 0] - S[1, 1])**2 + (S[1, 1] - S[2, 2])**2 + (S[2, 2] - S[0, 0])**2) + 3 * (S[0, 1]**2 + S[1, 2]**2 + S[0, 2]**2)); W = GridFunction(H1(mesh, order=1)); w1, w2 = W.space.TnT(); W.Set(vm)
    P = np.array([v_.point for v_ in mesh.vertices]); val = np.array([W.vec[v_.nr] for v_ in mesh.vertices])
    A = J(1, "seat"); push = J(g[0], "seat") / A; al = J(1, "lip"); tilt = J(g[2] * x, "lip") / J(x * x, "lip"); rot = J((x * g[1] - y * g[0]) / r / r, "slot") / J(1, "slot")
    return summary(p, load, P, val, push, tilt, rot) | dict(code="NGSolve", slot_pressure_MPa=q["slot"], dof=V.ndof, h=h, order=order, tip=tip, s=round(time.time() - t0))


def summary(p, load, P, val, push, tilt, rot):
    r = np.hypot(P[:, 0], P[:, 1]); keep = ~((np.abs(P[:, 2] - p["zt"]) < .6) & (r > p["rfr"] - .6)); lug = P[:, 2] < p["zt"] - .6; out = {}
    for nm, m in (("slots_and_flange", keep & lug), ("tube_and_seat", keep & ~lug)):
        k = np.argmax(np.where(m, val, 0)); out[nm] = dict(vm_MPa=float(val[k]), at_r_deg_z=[round(float(r[k]), 1), round(math.degrees(math.atan2(P[k, 1], P[k, 0])), 1), round(float(P[k, 2]), 1)], vm_999_MPa=float(np.quantile(val[m], .999)))
    return dict(out, seat_shift_um=float(push * 1000), seat_tilt_mrad=float(abs(tilt) * 1000), twist_Nm_per_rad=float(load["T"] / rot) if load["T"] else None)


def ccx(p, load, h=2.2, fine=.7, tip=.2, name="house"):
    import gmsh
    t0 = time.time(); gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 0); gmsh.model.add("h"); gmsh.model.occ.importShapes(str(STEP)); gmsh.model.occ.synchronize(); T = {}
    for d, f in gmsh.model.getEntities(2):
        t = tag(p, gmsh.model.occ.getCenterOfMass(d, f), gmsh.model.occ.getBoundingBox(d, f))
        if t: T.setdefault(t, []).append(f)
    F = gmsh.model.mesh.field; ed = sorted({e for d, e in gmsh.model.getBoundary([(2, f) for f in T["slot"]], combined=False, oriented=False)} | {e for d, e in gmsh.model.getBoundary([(2, f) for f in T["seat"]], combined=False, oriented=False)})
    F.add("Distance", 1); F.setNumbers(1, "CurvesList", ed); F.setNumber(1, "Sampling", 40); F.add("Threshold", 2)
    for k, v in dict(InField=1, SizeMin=fine, SizeMax=h, DistMin=.4, DistMax=5).items(): F.setNumber(2, k, v)
    rnd = [f for d, f in gmsh.model.getEntities(2) if round_corner(p, gmsh.model.occ.getCenterOfMass(d, f), gmsh.model.occ.getBoundingBox(d, f))]
    F.add("Distance", 3); F.setNumbers(3, "SurfacesList", rnd); F.setNumber(3, "Sampling", 40); F.add("Threshold", 4)
    for k, v in dict(InField=3, SizeMin=tip, SizeMax=h, DistMin=.15, DistMax=5).items(): F.setNumber(4, k, v)
    F.add("Min", 5); F.setNumbers(5, "FieldsList", [2, 4]); F.setAsBackgroundMesh(5)
    for o in ("MeshSizeFromPoints", "MeshSizeFromCurvature", "MeshSizeExtendFromBoundary"): gmsh.option.setNumber("Mesh." + o, 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10); gmsh.model.mesh.generate(3); gmsh.model.mesh.setOrder(2); gmsh.model.mesh.optimize("HighOrder")
    nt, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); ids = nt.astype(int); ix = {i: k for k, i in enumerate(ids)}
    el = np.concatenate([n.reshape(-1, 10) for ty, n in zip(*[gmsh.model.mesh.getElements(3)[k] for k in (0, 2)]) if ty == 11]).astype(int)[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]
    tri = {t: np.array([[ix[i] for i in q] for f in fs for q in np.concatenate([n.reshape(-1, 6) for ty, n in zip(*[gmsh.model.mesh.getElements(2, f)[k] for k in (0, 2)])]).astype(int)]) for t, fs in T.items()}; gmsh.finalize()
    def faces(t):
        q = tri[t]; a, b, c = X[q[:, 0]], X[q[:, 1]], X[q[:, 2]]; n = np.cross(b - a, c - a); A = np.linalg.norm(n, axis=1) / 2; m = (a + b + c) / 3; return q, A, m, n / np.linalg.norm(n, axis=1)[:, None], np.hypot(m[:, 0], m[:, 1])
    I = {}; D = {t: faces(t) for t in ("slot", "seat", "lip", "face")}; q, A, m, n, r = D["slot"]; I["slot_r"] = float(np.sum(A * (m[:, 2] > p["zl"]) * np.sqrt(r**2 - 6.25))); q, A, m, n, r = D["seat"]; c = m[:, 0] / r; I["seat_c"] = float(np.sum(A * np.maximum(c, 0)))
    for t in ("lip", "face"): q, A, m, n, r = D[t]; c = m[:, 0] / r; I[t + "_xc"] = float(np.sum(A * np.abs(m[:, 0]) * np.maximum(c if t == "lip" else -c, 0)))
    pr = pressures(p, load, I); N = np.zeros((len(ids), 3)); th = np.arctan2(X[:, 1], X[:, 0])
    def put(t, vec):                                                                                          # even traction on a 6-node triangle sits on its three middle nodes
        q, A, m, n, r = D[t]; f = vec(m, r, n) * (A / 3)[:, None]
        for k in (3, 4, 5): np.add.at(N, q[:, k], f)
    lug = lambda m: np.array([LUGS[int(k) % 6] for k in np.round(np.degrees(np.arctan2(m[:, 1], m[:, 0])) / 60)]); put("slot", lambda m, r, n: pr["slot"] * (m[:, 2] > p["zl"])[:, None] * np.c_[-np.sin(lug(m)), np.cos(lug(m)), 0 * r]); put("seat", lambda m, r, n: pr["seat"] * np.c_[np.maximum(m[:, 0] / r, 0), 0 * r, 0 * r])
    put("lip", lambda m, r, n: -pr["lip"] * np.c_[0 * r, 0 * r, np.maximum(m[:, 0] / r, 0)]); put("face", lambda m, r, n: pr["face"] * np.c_[0 * r, 0 * r, np.maximum(-m[:, 0] / r, 0)])
    fix = np.unique(tri["fix"]); name = f"{name}_{os.getpid()}"
    with open(TMP / f"{name}.inp", "w") as o:
        o.write("*NODE,NSET=ALL\n" + "".join(f"{i},{a[0]:.9g},{a[1]:.9g},{a[2]:.9g}\n" for i, a in zip(ids, X)) + "*ELEMENT,TYPE=C3D10,ELSET=E\n" + "".join(f"{k + 1}," + ",".join(map(str, e)) + "\n" for k, e in enumerate(el)))
        o.write(f"*MATERIAL,NAME=A\n*ELASTIC\n{E0},{NU}\n*SOLID SECTION,ELSET=E,MATERIAL=A\n*NSET,NSET=FIX\n" + "\n".join(f"{ids[k]}," for k in fix) + "\n*BOUNDARY\nFIX,1,3\n*STEP\n*STATIC,SOLVER=ITERATIVE CHOLESKY\n*CLOAD\n")
        o.write("".join(f"{ids[k]},{j + 1},{N[k, j]:.9g}\n" for k in np.flatnonzero(np.abs(N).sum(1)) for j in range(3) if N[k, j]) + "*NODE FILE\nU\n*EL FILE\nS\n*END STEP\n")
    run = subprocess.run(["ccx", "-i", name], cwd=TMP, capture_output=True, text=True, env=os.environ | {"OMP_NUM_THREADS": "1"}); R, mode = {}, None
    for l in open(TMP / f"{name}.frd"):
        if l.startswith(" -4"): mode = l.split()[1]; R[mode] = {}; continue
        if l.startswith(" -3"): mode = None; continue
        if l.startswith(" -1") and mode: R[mode][int(l[3:13])] = [float(l[13 + 12 * j:25 + 12 * j]) for j in range((len(l.rstrip()) - 13) // 12)]
    S = np.array([R["STRESS"][i] for i in ids]); U = np.array([R["DISP"][i][:3] for i in ids]); vm = np.sqrt(.5 * ((S[:, 0] - S[:, 1])**2 + (S[:, 1] - S[:, 2])**2 + (S[:, 2] - S[:, 0])**2) + 3 * (S[:, 3]**2 + S[:, 4]**2 + S[:, 5]**2))
    mean = lambda t, f: float(sum(np.sum(D[t][1] / 3 * f[D[t][0][:, k]]) for k in (3, 4, 5))); rr = np.hypot(X[:, 0], X[:, 1]); one = np.ones(len(ids))
    push = mean("seat", U[:, 0]) / mean("seat", one); tilt = mean("lip", U[:, 2] * X[:, 0]) / mean("lip", X[:, 0]**2); rot = mean("slot", (X[:, 0] * U[:, 1] - X[:, 1] * U[:, 0]) / rr**2) / mean("slot", one)
    for e in ("inp", "frd", "dat", "sta", "cvg"): (TMP / f"{name}.{e}").unlink(missing_ok=True)
    return summary(p, load, X, vm, push, tilt, rot) | dict(code="CalculiX", slot_pressure_MPa=pr["slot"], nodes=len(ids), h=h, fine=fine, tip=tip, rounded_faces=len(rnd), carried_N=[round(float(v), 1) for v in N.sum(0)], s=round(time.time() - t0), log=None if run.returncode == 0 else run.stdout[-300:])


RUNS = {"n": lambda p, l: ngs(p, l, 3.0, 2, 1.0, .25), "N": lambda p, l: ngs(p, l, 2.6, 2, .9, .15), "c": lambda p, l: ccx(p, l, 2.8, 1.0, .25), "C": lambda p, l: ccx(p, l, 2.6, .9, .16)}
if __name__ == "__main__":
    if sys.argv[1:2] == ["make"]: make(); sys.exit()
    if sys.argv[1:2] == ["one"]: p = problem(); print("ROW " + json.dumps(dict(case=sys.argv[2], **RUNS[sys.argv[3]](p, p[sys.argv[2]])), default=float)); sys.exit()
    old = json.loads((HERE / "housing.json").read_text()) if (HERE / "housing.json").exists() else {}; sharp = old.get("sharp_corner_rows") or old.get("rows", [])
    subprocess.run([sys.executable, __file__, "make"], check=True); rows = []; p = problem()
    for case, k in (("torque", "n"), ("torque", "c"), ("landing", "n"), ("landing", "c"), ("torque", "N"), ("torque", "C"), ("landing", "N"), ("landing", "C")):
        o = subprocess.run([sys.executable, __file__, "one", case, k], capture_output=True, text=True); t = [l for l in o.stdout.splitlines() if l.startswith("ROW ")]
        if not t: print("failed", case, k, o.stderr[-400:], flush=True); continue
        rows.append(json.loads(t[-1][4:])); print(json.dumps(rows[-1])[:700], flush=True)
        (HERE / "housing.json").write_text(json.dumps(dict(_about=__doc__, slot_corner_radius_mm=ROUND, loads={c: p[c] for c in ("landing", "torque")}, yield_assumed_MPa=460.0, rows=rows, sharp_corner_rows=sharp, kind="computed"), indent=1))
