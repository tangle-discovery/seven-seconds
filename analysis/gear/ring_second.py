"""The guided ring 2 again in a second code: Gmsh mesh, FEniCSx, second order triangles, own contact loop. Shares only the tooth outline and the load points with ring_rim.py (Netgen, NGSolve, third order).
python analysis/gear/ring_second.py            worst case of ring_rim.json and the gripped ring, writes ring_second.json"""
import json, math, os, pathlib, subprocess, sys
import numpy as np
FEM = pathlib.Path(__import__("os").environ.get("FENICSX_PYTHON", sys.executable)); HERE = pathlib.Path(__file__).resolve().parent; TMP = pathlib.Path(__file__).resolve().parents[2] / "build/fem"
K_GUIDE = 2.4e4      # N/mm3, one-sided spring of the housing, the same as in tooth_fe.ngs


def solve(q):
    """q: outline of one tooth, count, outside radius, gap (None = gripped), loads. Returns loaded root tension and the swing at one root place over all teeth."""
    import gmsh, ufl, basix.ufl
    from mpi4py import MPI
    from dolfinx import fem, geometry
    from dolfinx.io import gmsh as gio
    from dolfinx.fem import petsc
    z, m, R, half = q["z"], q["m"], q["outer"], [tuple(p) for p in q["half"]]; rot = lambda p, t: (p[0] * math.cos(t) - p[1] * math.sin(t), p[0] * math.sin(t) + p[1] * math.cos(t))
    gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 0); g = gmsh.model.occ; full = {k for k, _, _ in q["loads"]}; h = m / q["div"]; cur = []; prev = first = None; nh = len(half)
    for k in range(z):
        t = 2 * math.pi * k / z; a = h if k in full else 1.6 * h; right = [rot((-x, y), t) for x, y in half]; left = [rot(p, t) for p in half][::-1]; size = lambda i: a if i < nh - 6 else 1.5 * a
        pr = [g.addPoint(*p, 0, size(i)) for i, p in enumerate(right)]
        if prev is not None: g.remove([(0, pr[0])]); pr[0] = prev
        else: first = pr[0]
        pl = [g.addPoint(*p, 0, size(nh - 1 - i)) for i, p in enumerate(left)]
        if k == z - 1: g.remove([(0, pl[-1])]); pl[-1] = first
        cur += [g.addSpline(pr[:6]), g.addSpline(pr[5:]), g.addLine(pr[-1], pl[0]), g.addSpline(pl[:nh - 5]), g.addSpline(pl[nh - 6:])]; prev = pl[-1]
    c = g.addCircle(0, 0, 0, R); s = g.addPlaneSurface([g.addCurveLoop([c]), g.addCurveLoop(cur)]); g.synchronize(); gmsh.model.mesh.setSize([(0, p[1]) for p in gmsh.model.getBoundary([(1, c)])], 2.5 * h)
    f = gmsh.model.mesh.field; f.add("MathEval", 1); near = [f"{.02}+0.35*Sqrt((x-({P[0]}))^2+(y-({P[1]}))^2)" for _, P, _ in q["loads"]]; f.setString(1, "F", "Min(" + near[0] + ",Min(" + near[1] + "," + near[2] + "))"); f.setAsBackgroundMesh(1)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 3 * h); gmsh.model.addPhysicalGroup(2, [s], 1); gmsh.model.addPhysicalGroup(1, [c], 2); gmsh.model.addPhysicalGroup(1, cur, 3)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2); gmsh.model.mesh.optimize("HighOrder"); md = gio.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=2); gmsh.finalize(); mesh, ft = md.mesh, md.facet_tags
    V = fem.functionspace(mesh, ("Lagrange", 2, (2,))); u, v = ufl.TrialFunction(V), ufl.TestFunction(V); E, nu = 206e3, .3; mu, lam = E / 2 / (1 + nu), E * nu / (1 + nu) / (1 - 2 * nu)
    eps = lambda w: ufl.sym(ufl.grad(w)); sig = lambda w: 2 * mu * eps(w) + lam * ufl.tr(eps(w)) * ufl.Identity(2); X = ufl.SpatialCoordinate(mesh); ds = ufl.Measure("ds", domain=mesh, subdomain_data=ft); nr = X / R
    a0 = ufl.inner(sig(u), eps(v)) * ufl.dx; L0 = 0; Mt = 0.0; hw = .05 * m; dd = ds(3, metadata=dict(quadrature_degree=20))
    for _, P, n in q["loads"]:
        r2 = ((X[0] - P[0])**2 + (X[1] - P[1])**2) / hw**2; shp = ufl.conditional(ufl.lt(r2, 1), ufl.sqrt(ufl.max_value(1 - r2, 1e-12)), 0.0); tot = fem.assemble_scalar(fem.form(shp * dd)); L0 += q["w_n"] / tot * shp * (n[0] * v[0] + n[1] * v[1]) * dd; Mt += q["w_n"] * (P[0] * n[1] - P[1] * n[0])
    uh = fem.Function(V); opts = {"ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"}; steps = []; gap = q["gap"]
    if gap is None:
        dofs = fem.locate_dofs_topological(V, 1, ft.find(2)); pr_ = petsc.LinearProblem(a0, L0, bcs=[fem.dirichletbc(np.zeros(2), dofs, V)], petsc_options=opts, petsc_options_prefix="g", u=uh); pr_.solve()
    else:
        old = fem.Function(V); L0 += -Mt / (2 * math.pi * R**3) * (X[0] * v[1] - X[1] * v[0]) * ds(2); a0 += .02 * ufl.dot(u, v) * ufl.dx; first_ = fem.Constant(mesh, 0.0); on = ufl.conditional(ufl.gt(ufl.dot(old, nr) - gap, 0), 1.0, 0.0) * first_; w4 = ds(2, metadata=dict(quadrature_degree=6))
        pr_ = petsc.LinearProblem(a0 + K_GUIDE * on * ufl.dot(u, nr) * ufl.dot(v, nr) * w4, L0 + K_GUIDE * on * gap * ufl.dot(v, nr) * w4, bcs=[], petsc_options=opts, petsc_options_prefix="g", u=uh)
        for it in range(40):
            pr_.solve(); first_.value = 1.0; steps.append(float(np.abs(uh.x.array - old.x.array).max())); old.x.array[:] = uh.x.array if it < 3 else .5 * (old.x.array + uh.x.array)
            if steps[-1] < 3e-4: break
    W = fem.functionspace(mesh, ("DG", 1, (3,))); S = fem.Function(W); T = sig(uh); S.interpolate(fem.Expression(ufl.as_vector([T[0, 0], T[1, 1], T[0, 1]]), W.element.interpolation_points))
    pts = np.array(q["sample"]); rows = []; tree = geometry.bb_tree(mesh, 2); own = None
    allp = np.array([[*rot((sg * x, y), 2 * math.pi * k / z), 0.0] for k in range(z) for sg in (-1, 1) for x, y in pts]); cand = geometry.compute_collisions_points(tree, allp); hit = geometry.compute_colliding_cells(mesh, cand, allp); val = np.zeros(len(allp)); miss = 0; good, cells = [], []
    for i in range(len(allp)):
        l = hit.links(i)
        if len(l): good.append(i); cells.append(l[0])
        else: miss += 1
    t3 = S.eval(allp[good], np.array(cells, dtype=np.int32)); c0, rr = .5 * (t3[:, 0] + t3[:, 1]), np.hypot(.5 * (t3[:, 0] - t3[:, 1]), t3[:, 2]); val[good] = np.where(np.abs(c0 + rr) > np.abs(c0 - rr), c0 + rr, c0 - rr)
    A = val.reshape(z, -1); raw = float((A.max(0) - A.min(0)).max()); own = float(max(A[k].max() for k in full)); A = np.median(np.array([[A[(k + kt) % z] for kt, _, _ in q["loads"]] for k in range(-(z // 6), z // 6 + 1)]), axis=1); hi, lo = A.max(0), A.min(0); j = int(np.argmax(hi - lo))
    return dict(loaded_root_MPa=own, raw_swing_MPa=raw, swing_MPa=float(hi[j] - lo[j]), at_max=float(hi[j]), at_min=float(lo[j]), teeth_from_planet_of_max=int(np.argmax(A[:, j])) - z // 6, teeth_from_planet_of_min=int(np.argmin(A[:, j])) - z // 6, dofs=V.dofmap.index_map.size_global * 2, div=q["div"], steps=len(steps), last_step_mm=steps[-1] if steps else None, places_missed=miss)


def ask(rim, gap, over, div):
    import tooth_fe as t
    from scipy.interpolate import interp1d
    from knee import structure
    d = structure._design(); st = dict(d["gear"]["stage2"]); m, z = st["m_mm"], st["z_ring"]; cp, I = t.contact_points(st); T = structure.ring_torque(d)["ring2_Nm"]; wn = T * 1000 / st["planets"] / (m * z / 2) / st["face_mm"] / t.CA * over; thin = .5 * (.018 + .012 * m)
    half, info = t.gear.tooth_half(z, m, st["x_ring"], True, thin_mm=thin, tip_cut_mm=t.gear.tip_cut(st, "ring"), n=30); loads = []
    for k in range(st["planets"]):
        kt = round(k * z / st["planets"]); P, n = t.flank_point(z, m, st["x_ring"], cp["ring"], True, thin); c, s = math.cos(2 * math.pi * kt / z), math.sin(2 * math.pi * kt / z); loads.append((kt, [float(P[0] * c - P[1] * s), float(P[0] * s + P[1] * c)], [float(n[0] * c - n[1] * s), float(n[0] * s + n[1] * c)]))
    fa = np.array([p for p in half if math.hypot(*p) > info["r_form_mm"] - 1e-9]); s = np.r_[0, np.cumsum(np.hypot(*np.diff(fa, axis=0).T))]; pts = interp1d(s, fa, axis=0, kind="cubic")(np.linspace(0, s[-1], 400))[::8]; pts = pts * (1 + 5e-4 * m / np.hypot(*pts.T))[:, None]
    q = dict(z=z, m=m, outer=I["ring"]["rf_mm"] + rim if rim else st["od_mm"] / 2, gap=gap, w_n=wn, half=[[float(a) for a in p] for p in half], sample=pts.tolist(), loads=loads, div=div); f = TMP / f"second_{os.getpid()}.json"; f.write_text(json.dumps(q))
    o = subprocess.run([str(FEM), __file__, "solve", str(f)], capture_output=True, text=True); r = [l for l in o.stdout.splitlines() if l.startswith("ROW ")]; f.unlink()
    if not r: raise RuntimeError(o.stderr[-1500:])
    return dict(rim_mm=rim, gap_um=None if gap is None else gap * 1000, torque_out_Nm=140 * over, code="FEniCSx", **json.loads(r[0][4:]))


if __name__ == "__main__":
    if sys.argv[1:2] == ["solve"]: print("ROW " + json.dumps(solve(json.loads(pathlib.Path(sys.argv[2]).read_text())))); sys.exit()
    f = HERE / "ring_second.json"; rows = json.loads(f.read_text())["rows"] if f.exists() and "more" in sys.argv else []
    todo = [(None, None, 1, 14), (2.1, .063, 1, 6), (2.1, .063, 1, 8), (2.1, .063, 1, 11), (2.1, .063, 1.5, 8), (2.1, .063, 1.5, 6)]
    for rim, gap, over, div in todo:
        if any(q["div"] == div and q["rim_mm"] == rim and abs(q["torque_out_Nm"] - 140 * over) < 1 for q in rows): continue
        rows.append(ask(rim, gap, over, div)); print({k: round(v, 4) if isinstance(v, float) else v for k, v in rows[-1].items()}, flush=True)
        f.write_text(json.dumps(dict(_about=__doc__, rows=rows, kind="computed, no K factors"), indent=1))
