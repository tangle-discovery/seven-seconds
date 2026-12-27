"""Tooth root stress of one stage, three ways: ISO 6336-3 by hand (knee.gear), CalculiX (quadratic triangles, tooth sector, point load at the outer point of
single contact), NGSolve (own mesher, 4th order curved elements, whole gears, Hertz-shaped traction, needles as a cosine pressure).
Plane strain, 1 mm of face, line load w = Ft/b in N/mm WITHOUT load factors, so the three compare the same thing. The factors K are applied afterwards.
python analysis/gear/tooth_fe.py [stage]      writes tooth_fe_<stage>.json
python analysis/gear/tooth_fe.py --check     exit 1 when the saved files no longer belong to the design"""
import json, math, os, pathlib, subprocess, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import gear
HERE = pathlib.Path(__file__).resolve().parent
TMP = pathlib.Path(__file__).resolve().parents[2] / "build/fem"; TMP.mkdir(parents=True, exist_ok=True)
E0, NU = 206e3, 0.3
CA = math.cos(gear.ALPHA)


def contact_points(st):
    """Radius of the outer point of single contact (load carried by one pair) and of the tip, for each gear and mesh. mm"""
    m, a = st["m_mm"], st["centre_mm"]; pb = math.pi * m * CA
    I = {p: gear.tooth_half(st[f"z_{p}"], m, st[f"x_{p}"], p == "ring", tip_cut_mm=gear.tip_cut(st, p))[1] for p in ("sun", "planet", "ring")}
    T = lambda p, r: math.sqrt(max(r * r - I[p]["rb_mm"]**2, 0))
    a1 = math.acos(min(1, (st["z_sun"] + st["z_planet"]) / 2 * m * CA / a)); a2 = math.acos(min(1, (st["z_ring"] - st["z_planet"]) / 2 * m * CA / a))
    gA = a * math.sin(a1) - T("planet", I["planet"]["ra_mm"]); gE = T("sun", I["sun"]["ra_mm"])
    R = lambda p, g: math.hypot(I[p]["rb_mm"], g)
    out = dict(sun=R("sun", gA + pb), planet_sun=R("planet", a * math.sin(a1) - (gE - pb)))
    pA = T("ring", I["ring"]["ra_mm"]) - a * math.sin(a2); pE = T("planet", I["planet"]["ra_mm"])
    out |= dict(planet_ring=R("planet", pA + pb), ring=R("ring", pE - pb + a * math.sin(a2)))
    return out, I


def flank_point(z, m, x, r, internal, thin):
    """Point on the +x flank of the tooth centred on +y at radius r, and the inward unit normal (the direction a mating tooth pushes)."""
    rb = m * z / 2 * CA; t0 = (math.pi / 2 + 2 * x * math.tan(gear.ALPHA)) / z
    inv = lambda t: math.tan(t) - t
    ar = math.acos(rb / r); ps = t0 + inv(gear.ALPHA) - inv(ar)
    if internal: ps = math.pi / z - ps
    ps -= thin / (m * z)
    P = np.array([r * math.sin(ps), r * math.cos(ps)])
    # the normal is tangent to the base circle: rotate the radius direction
    er = np.array([math.sin(ps), math.cos(ps)]); et = np.array([math.cos(ps), -math.sin(ps)])      # et points to +x at the top
    if internal: n = -et * math.cos(ar) + er * math.sin(ar)       # pushes the tooth sideways and outward (away from the axis)
    else: n = -et * math.cos(ar) - er * math.sin(ar)
    return P, n


def stress_max(s):
    return 0.5 * (s[:, 0] + s[:, 1]) + np.sqrt((0.5 * (s[:, 0] - s[:, 1]))**2 + s[:, 2]**2)


# -------------------------------------------------------------------------------- CalculiX
def ccx(st, part, rload, w_n, h_div, name, inner=None, outer=None, teeth=3):
    import gmsh
    m, z, x = st["m_mm"], st[f"z_{part}"], st[f"x_{part}"]; ring = part == "ring"; thin = 0.5 * (0.018 + 0.012 * m)
    half, info = gear.tooth_half(z, m, x, ring, thin_mm=thin, tip_cut_mm=gear.tip_cut(st, part), n=60)
    P, n = flank_point(z, m, x, rload, ring, thin)
    gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 0); gmsh.model.add("t"); g = gmsh.model.occ
    k2 = (teeth - 1) // 2
    curves, first, last = [], None, None
    rot = lambda p, t: (p[0] * math.cos(t) - p[1] * math.sin(t), p[0] * math.sin(t) + p[1] * math.cos(t))
    lcp = None
    for k in range(-k2, k2 + 1):
        t = 2 * math.pi * k / z                                  # step anticlockwise, build each tooth from its +x side to its -x side
        right = [(-px, py) for px, py in half]                    # +x side from root to tip
        # split the +x flank at the load point so a node sits there
        rr = [math.hypot(*p) for p in right]
        q = [rot(p, t) for p in right]
        if k == 0:
            iL = min(range(len(rr)), key=lambda i: abs(rr[i] - rload) + (1e3 if abs(math.atan2(right[i][0], right[i][1])) > math.pi / z * .95 else 0))
            q[iL] = tuple(P)
        else: iL = None
        pts = [g.addPoint(*p, 0) for p in q]
        if last is not None: g.remove([(0, pts[0])]); pts[0] = last
        else: first = pts[0]
        # root arc (5 points), fillet and flank as splines
        segs = [(0, 5), (5, None)] if iL is None else [(0, 5), (5, iL), (iL, None)]
        for a, b in segs:
            pp = pts[a:(b + 1) if b is not None else None]
            curves.append(g.addSpline(pp)); 
            if k == 0 and a == 5: tens = curves[-1]
        if iL is not None: lcp = pts[iL]
        ql = [rot(p, t) for p in half][::-1]
        pl = [g.addPoint(*p, 0) for p in ql]
        if abs(half[-1][0]) < 1e-9: g.remove([(0, pl[0])]); pl[0] = pts[-1]
        else: curves.append(g.addLine(pts[-1], pl[0]))
        nn = len(pl); curves.append(g.addSpline(pl[: nn - 5])); curves.append(g.addSpline(pl[nn - 6:]))
        last = pl[-1]
    # back boundary
    t1, t2 = -math.pi / z * (2 * k2 + 1), math.pi / z * (2 * k2 + 1)
    rb = outer if ring else inner
    pa, pb_ = g.addPoint(*rot((0, rb), t1), 0), g.addPoint(*rot((0, rb), t2), 0); c0 = g.addPoint(0, 0, 0)
    l1 = g.addLine(last, pb_); arc = g.addCircleArc(pb_, c0, pa); l2 = g.addLine(pa, first)
    g.remove([(0, c0)])
    s = g.addPlaneSurface([g.addCurveLoop(curves + [l1, arc, l2])]); g.synchronize()
    # refine at the two root fillets of the middle tooth and at the load
    f = gmsh.model.mesh.field
    f.add("Distance", 1); f.setNumbers(1, "CurvesList", [curves[0 + (0 if k2 == 0 else k2 * 5)], tens, curves[k2 * 5 + 3 if k2 else 3], curves[k2 * 5 + 4 if k2 else 4]]); f.setNumber(1, "Sampling", 200)
    h = m / h_div
    f.add("Threshold", 2); f.setNumber(2, "InField", 1); f.setNumber(2, "SizeMin", h); f.setNumber(2, "SizeMax", m * .35); f.setNumber(2, "DistMin", .15 * m); f.setNumber(2, "DistMax", 2.2 * m)
    f.setAsBackgroundMesh(2)
    for o in ("MeshSizeFromPoints", "MeshSizeFromCurvature", "MeshSizeExtendFromBoundary"): gmsh.option.setNumber("Mesh." + o, 0)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2); gmsh.model.mesh.optimize("HighOrder")
    nt, xyz, _ = gmsh.model.mesh.getNodes(); xyz = xyz.reshape(-1, 3)
    et, etag, enod = gmsh.model.mesh.getElements(2); el = enod[0].reshape(-1, 6).astype(int)
    ix = {int(i): j for j, i in enumerate(nt)}; bent = 0
    q = xyz[[ix[i] for i in el[0]], :2]
    if (q[0, 0] - q[2, 0]) * (q[1, 1] - q[2, 1]) < (q[0, 1] - q[2, 1]) * (q[1, 0] - q[2, 0]): el = el[:, [0, 2, 1, 5, 4, 3]]
    for e in el:                                                     # a curved edge can fold a flat triangle: straighten the middle nodes of those few
        q = xyz[[ix[i] for i in e], :2]
        def jac(a, b):
            c = 1 - a - b
            dNa = np.array([4 * a - 1, 0, 1 - 4 * c, 4 * b, -4 * b, 4 * (c - a)]); dNb = np.array([0, 4 * b - 1, 1 - 4 * c, 4 * a, 4 * (c - b), -4 * a])
            J = np.array([dNa @ q, dNb @ q]); return J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]
        J0 = (q[0, 0] - q[2, 0]) * (q[1, 1] - q[2, 1]) - (q[0, 1] - q[2, 1]) * (q[1, 0] - q[2, 0])
        if min(jac(a, b) / J0 for a, b in ((1, 0), (0, 1), (0, 0), (.5, .5), (.5, 0), (0, .5))) < .15:
            bent += 1
            for k, (a, b) in ((3, (0, 1)), (4, (1, 2)), (5, (2, 0))): xyz[ix[e[k]], :2] = (q[a] + q[b]) / 2
    fixed = set()
    for cv in (l1, arc, l2): fixed |= set(int(i) for i in gmsh.model.mesh.getNodes(1, cv, True)[0])
    ln = int(gmsh.model.mesh.getNodes(0, lcp)[0][0])
    gmsh.finalize()
    f = TMP / f"{name}.inp"
    with open(f, "w") as o:
        o.write("*NODE,NSET=ALL\n"); [o.write(f"{int(i)},{p[0]:.9g},{p[1]:.9g},0\n") for i, p in zip(nt, xyz)]
        o.write("*ELEMENT,TYPE=CPE6,ELSET=E\n"); [o.write(f"{i+1}," + ",".join(map(str, e)) + "\n") for i, e in enumerate(el)]
        o.write(f"*MATERIAL,NAME=S\n*ELASTIC\n{E0},{NU}\n*SOLID SECTION,ELSET=E,MATERIAL=S\n1.0\n*NSET,NSET=FIX\n" + "\n".join(f"{i}," for i in sorted(fixed)))
        o.write(f"\n*BOUNDARY\nFIX,1,2\n*STEP\n*STATIC\n*CLOAD\n{ln},1,{w_n*n[0]:.9g}\n{ln},2,{w_n*n[1]:.9g}\n*NODE FILE,OUTPUT=2D\nU\n*EL FILE,OUTPUT=2D\nS\n*END STEP\n")
    r = subprocess.run(["ccx", "-i", name], cwd=TMP, capture_output=True, text=True, env=os.environ | {"OMP_NUM_THREADS": "1"})
    X, S, mode = {}, {}, None
    for line in open(TMP / f"{name}.frd"):
        if line.startswith("    2C"): mode = "X"; continue
        if line.startswith(" -4"): mode = "S" if "STRESS" in line else None; continue
        if line.startswith(" -3"): mode = None; continue
        if line.startswith(" -1") and mode:
            i = int(line[3:13]); v = [float(line[13 + 12 * j:25 + 12 * j]) for j in range((len(line.rstrip()) - 13) // 12)]
            (X if mode == "X" else S)[i] = v
    ids = [i for i in S if i in X]; xy = np.array([X[i][:2] for i in ids]); sg = np.array([[S[i][0], S[i][1], S[i][3]] for i in ids])
    p1 = stress_max(sg); rr = np.hypot(*xy.T); ang = np.arctan2(xy[:, 0], xy[:, 1])
    rfo, rf = info["r_form_mm"], info["rf_mm"]
    zone = (rr < rfo + .1 * m) & (rr > rf - .25 * m) if not ring else (rr > rfo - .1 * m) & (rr < rf + .25 * m)
    zone &= (np.abs(ang) < math.pi / z * 1.05) & (ang > 0)                                     # tension side = the loaded side
    k = np.argmax(np.where(zone, p1, -1e9))
    return dict(sigma=float(p1[k]), at_mm=[float(v) for v in xy[k]], nodes=len(nt), straightened=bent, h_mm=h, log=None if r.returncode == 0 else r.stdout[-300:])


# -------------------------------------------------------------------------------- NGSolve
def ngs(st, part, loads, h_div, order=4, inner=None, outer=None, al_outer=None, w_n=1.0, pin_support=False, sweep=False, guided=None, k_guide=2.4e4):
    """guided: radial gap in mm to the housing for a ring that is only guided; the twist is then taken off evenly round the outside and the housing is a one-sided spring of k_guide N/mm3.
    Whole gear. loads: list of (tooth angle from +y clockwise in teeth, radius, +1/-1 flank side). Tooth 0 is refined."""
    from netgen.occ import Pnt, SplineApproximation, Segment, Wire, Face, Circle, Glue, gp_Dir, OCCGeometry, X, Y
    from netgen.occ import WorkPlane
    import netgen.occ as occ
    from ngsolve import Mesh, H1, VectorH1, BilinearForm, LinearForm, GridFunction, grad, Sym, Id, Trace, InnerProduct, ds, dx, CF, x, y, exp, sqrt, IfPos, Integrate, specialcf, BND, SetNumThreads, atan2, cos, sin
    SetNumThreads(1)
    m, z, xs = st["m_mm"], st[f"z_{part}"], st[f"x_{part}"]; ring = part == "ring"; thin = 0.5 * (0.018 + 0.012 * m)
    half, info = gear.tooth_half(z, m, xs, ring, thin_mm=thin, tip_cut_mm=gear.tip_cut(st, part), n=30)
    edges = []
    rot = lambda p, t: (p[0] * math.cos(t) - p[1] * math.sin(t), p[0] * math.sin(t) + p[1] * math.cos(t))
    prev = None; start = None
    for k in range(z):
        t = 2 * math.pi * k / z
        R = [rot((-px, py), t) for px, py in half]; Lf = [rot(p, t) for p in half][::-1]
        if prev is not None: R[0] = prev
        else: start = R[0]
        if k == z - 1: Lf[-1] = start
        a = SplineApproximation([Pnt(*p, 0) for p in R[:6]], tol=1e-7); b = SplineApproximation([Pnt(*p, 0) for p in R[5:]], tol=1e-7)
        tip = Segment(Pnt(*R[-1], 0), Pnt(*Lf[0], 0)); nn = len(Lf)
        c = SplineApproximation([Pnt(*p, 0) for p in Lf[:nn - 5]], tol=1e-7); d = SplineApproximation([Pnt(*p, 0) for p in Lf[nn - 6:]], tol=1e-7)
        edges += [a, b, tip, c, d]; prev = Lf[-1]
    prof = Face(Wire(edges))
    if ring:
        disk = Face(Wire([Circle(Pnt(0, 0, 0), gp_Dir(0, 0, 1), outer)])); disk.edges.name = "outer"
        body = disk - prof; body.faces.name = "steel"
        if al_outer:
            d2 = Face(Wire([Circle(Pnt(0, 0, 0), gp_Dir(0, 0, 1), al_outer)])); d2.edges.name = "house"
            al = d2 - Face(Wire([Circle(Pnt(0, 0, 0), gp_Dir(0, 0, 1), outer)])); al.faces.name = "al"; body = Glue([body, al])
    else:
        hole = Face(Wire([Circle(Pnt(0, 0, 0), gp_Dir(0, 0, 1), inner)])); hole.edges.name = "bore"
        body = prof - hole; body.faces.name = "steel"
    from netgen.meshing import MeshingParameters
    geo = OCCGeometry(body, dim=2); O = np.array([rot(q, 2 * math.pi * k / z) for k in range(z) for q in [(-px, py) for px, py in half] + [(px, py) for px, py in half[::-1]]])
    prof_area = 0.5 * abs(np.sum(O[:, 0] * np.roll(O[:, 1], -1) - np.roll(O[:, 0], -1) * O[:, 1]))
    area = math.pi * (al_outer or outer)**2 - prof_area if ring else prof_area - math.pi * inner**2
    for gr, mh in ((.3, 1.2), (.4, 1.0), (.25, .8), (.5, .7), (.35, .6), (.2, .5)):
        mp = MeshingParameters(maxh=m * mh, grading=gr)
        for px, py in half:                                              # fine along both flanks and roots of tooth 0
            mp.RestrictH(px, py, 0, m / h_div); mp.RestrictH(-px, py, 0, m / h_div)
        if sweep:                                                        # a sweep reads every tooth: loaded ones as fine as tooth 0, the others at two thirds of that. Without this one coarse loaded tooth set the whole result
            full = {kt % z for kt, _, _ in loads}
            for k in range(1, z):
                for px, py in half[::1 if k in full else 2]:
                    for q in ((px, py), (-px, py)): Q = rot(q, 2 * math.pi * k / z); mp.RestrictH(Q[0], Q[1], 0, m / h_div * (1 if k in full else 1.5))
        for kt, rl, side in loads:                                        # and where a load stands
            P, _ = flank_point(z, m, xs, rl, ring, thin); P = rot(P if side > 0 else P * [-1, 1], 2 * math.pi * kt / z); mp.RestrictH(P[0], P[1], 0, min(.06 * m, m / h_div))
        mesh = Mesh(geo.GenerateMesh(mp=mp)); mesh.Curve(min(order, 3))
        if abs(Integrate(CF(1) * dx, mesh) / area - 1) < 2e-3: break
    else: raise RuntimeError("netgen could not fill the section")
    V = VectorH1(mesh, order=order, dirichlet="" if guided is not None else "bore" if (not ring and not pin_support) else ("house" if al_outer else "outer") if ring else "")
    fes = V; u, v = V.TnT()
    Ec = mesh.MaterialCF({"steel": E0, "al": 71e3}, default=E0); nu = NU
    lam, mu = Ec * nu / ((1 + nu) * (1 - 2 * nu)), Ec / (2 * (1 + nu))
    eps = lambda w: Sym(grad(w)); sig = lambda w: 2 * mu * eps(w) + lam * Trace(eps(w)) * Id(2)
    B = BilinearForm(fes, symmetric=True); B += InnerProduct(sig(u), eps(v)) * dx
    if pin_support: B += 0.5 * (u[0] * v[0] + u[1] * v[1]) * dx          # weak foundation, 0.5 N/mm3: holds the free body, carries the residue reported below
    L = LinearForm(fes)
    Ftot = np.zeros(2); force_err = []
    for kt, rl, side in loads:
        P, n = flank_point(z, m, xs, rl, ring, thin)
        if side < 0: P, n = P * [-1, 1], n * [-1, 1]
        t = 2 * math.pi * kt / z; P, n = np.array(rot(P, t)), np.array(rot(n, t))
        hw = 0.05 * m                                              # half width of the traction patch: about the Hertz half width at peak load
        r2 = ((x - P[0])**2 + (y - P[1])**2) / hw**2; shp = IfPos(1 - r2, sqrt(IfPos(1 - r2, 1 - r2, 0) + 1e-12), 0)
        reg = mesh.Boundaries(".*")
        tot = Integrate(shp * ds(definedon=reg, bonus_intorder=30), mesh)
        L += w_n / tot * shp * (n[0] * v[0] + n[1] * v[1]) * ds(definedon=reg, bonus_intorder=30); Ftot += w_n * n
    if guided is not None:
        Mt = 0.0
        for kt, rl, side in loads:
            P, n = flank_point(z, m, xs, rl, ring, thin); P, n = (P, n) if side > 0 else (P * [-1, 1], n * [-1, 1]); Mt += w_n * (P[0] * n[1] - P[1] * n[0])
        L += -Mt / (2 * math.pi * outer**3) * (x * v[1] - y * v[0]) * ds("outer"); B += 0.02 * (u[0] * v[0] + u[1] * v[1]) * dx
    if pin_support:                                                  # needles: cosine pressure on the side of the bore the pin stands on
        th = math.atan2(-Ftot[1], -Ftot[0]); nx, ny = math.cos(th), math.sin(th)            # reaction direction; pressure acts on the bore wall facing it
        c = (x * nx + y * ny) / inner; pr = IfPos(c, c, 0)                   # the pin pushes the bore wall outward on the side that faces the reaction
        # traction = p * (outward from bore centre into the metal = radial direction (x,y)/r) ; the reaction pushes along -(contact side)
        tot = Integrate(pr * pr * ds("bore", bonus_intorder=10), mesh); R = np.hypot(*Ftot)
        L += R / tot * pr * (x * v[0] + y * v[1]) / inner * ds("bore", bonus_intorder=10)
    B.Assemble(); L.Assemble(); gfu = GridFunction(fes)
    if guided is None: gfu.vec.data = B.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * L.vec
    else:                                                            # which part of the outside touches: repeat until it stops changing
        nr = [x / outer, y / outer]; old = GridFunction(fes); vec = L.vec.CreateVector(); steps = []
        for it in range(40):
            on = IfPos(old[0] * nr[0] + old[1] * nr[1] - guided, 1, 0) if it else CF(0.0)
            C = BilinearForm(fes, symmetric=True); C += 1e-12 * InnerProduct(grad(u), grad(v)) * dx; C += k_guide * on * (u[0] * nr[0] + u[1] * nr[1]) * (v[0] * nr[0] + v[1] * nr[1]) * ds("outer", bonus_intorder=4); C.Assemble()
            G = LinearForm(fes); G += k_guide * on * guided * (v[0] * nr[0] + v[1] * nr[1]) * ds("outer", bonus_intorder=4); G.Assemble()
            C.mat.AsVector().data += B.mat.AsVector(); vec.data = L.vec + G.vec; gfu.vec.data = C.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * vec
            vec.data = gfu.vec - old.vec; steps.append(max(abs(q) for q in vec)); old.vec.data = gfu.vec if it < 3 else 0.5 * old.vec + 0.5 * gfu.vec
            if steps[-1] < 3e-4: break
    uh = gfu
    S = sig(uh); p1 = 0.5 * (S[0, 0] + S[1, 1]) + sqrt((0.5 * (S[0, 0] - S[1, 1]))**2 + S[0, 1]**2)
    # sample the fillet of tooth 0, both sides
    res = {}
    pitch = 2 * math.pi / z
    fil = [p for p in half if (math.hypot(*p) < info["r_form_mm"] + 1e-9 if not ring else math.hypot(*p) > info["r_form_mm"] - 1e-9)]
    from scipy.interpolate import interp1d
    fa = np.array(fil); s = np.r_[0, np.cumsum(np.hypot(*np.diff(fa, axis=0).T))]; f = interp1d(s, fa, axis=0, kind="cubic"); pts = f(np.linspace(0, s[-1], 400))
    for sd, sg in (("R", -1), ("L", 1)):
        best = (-1e9, None)
        for px, py in pts:
            q = np.array([sg * px, py]); r = np.hypot(*q); q = q * (1 + (1 if ring else -1) * 2e-5 * m / r)
            try: val = p1(mesh(*q))
            except Exception: continue
            if val > best[0]: best = (val, q.tolist())
        res[sd] = dict(sigma=float(best[0]), at_mm=best[1])
    if sweep:                                                        # a planet turns, so every tooth passes every place: take the root stress of all teeth
        T = []
        for k in range(z):
            row = []
            clear = [rl for kt, rl, sd in loads] if ring else []             # a ring's fillet starts next to the contact: leave out what lies under the load patch, on every tooth alike
            for sg in (-1, 1):
                for px, py in pts[::8]:
                    if any(math.hypot(px, py) < rl + 0.15 * m for rl in clear): continue
                    q = np.array(rot((sg * px, py), 2 * math.pi * k / z)); q *= 1 + (1 if ring else -1) * 5e-4 * m / np.hypot(*q)
                    try: v3 = S(mesh(*q))
                    except Exception: row.append(0.0); continue
                    c0 = .5 * (v3[0] + v3[3]); rr_ = math.hypot(.5 * (v3[0] - v3[3]), v3[1]); row.append(c0 + rr_ if abs(c0 + rr_) > abs(c0 - rr_) else c0 - rr_)
            T.append(row)
        T = np.array(T); raw = float((T.max(0) - T.min(0)).max()); n3 = len(loads)
        if ring and n3 == 3:                                         # the load repeats three times round: of three teeth that stand alike take the middle one, so one badly meshed tooth cannot set the result
            T = np.median(np.array([[T[(k + kt) % z] for kt, _, _ in loads] for k in range(-(z // 6), z // 6 + 1)]), axis=1)
        hi, lo = T.max(0), T.min(0); j = int(np.argmax(hi - lo))
        res["sweep"] = dict(raw_swing_MPa=raw, max_MPa=float(T.max()), min_MPa=float(T.min()), worst_range_MPa=float(hi[j] - lo[j]), at_max=float(hi[j]), at_min=float(lo[j]), tooth_of_max=int(np.argmax(T[:, j])), tooth_of_min=int(np.argmin(T[:, j])), per_tooth_max=[round(float(v), 1) for v in T.max(1)], per_tooth_min=[round(float(v), 1) for v in T.min(1)])
    umax = max(abs(v) for v in uh.vec)
    lag = [0.5 * float(Integrate(uh[i] * dx, mesh)) for i in (0, 1)] + [0.5 * float(Integrate((x * uh[1] - y * uh[0]) * dx, mesh))] if pin_support else None
    ext = {} if guided is None else dict(gap_mm=guided, contact_steps=len(steps), last_step_mm=steps[-1])
    return dict(res, **ext, dofs=fes.ndof, h_mm=m / h_div, order=order, net_force=[float(v) for v in Ftot], foundation_N_and_Nmm=lag, umax_mm=float(umax))


def iso_F0(st, part, which, cp, I):
    """Nominal root stress per ISO 6336-3 with the load at the tip and Yeps, and with the load at the outer single contact point (form factor from the 30 degree tangent)."""
    m, z, x = st["m_mm"], st[f"z_{part}"], st[f"x_{part}"]
    g = gear.geometry_check(st); eps = g["eps_sun"] if which == "sun" else g["eps_ring"]
    if part == "ring": return gear.YFS_RING * (.25 + .75 / eps) / m
    YF, YS = gear._form(z, x)
    return float(YF * YS) * (.25 + .75 / eps) / m


def run(tag="stage2", quick=False):
    d = json.loads((ROOT / "design" / "knee.json").read_text()); g = dict(d["gear"]); sp = json.loads((ROOT / "design" / "spec.json").read_text())
    g["T_peak_Nm"] = sp["peak_torque_Nm"]; ev = gear.evaluate(g); st = g[tag]; e = ev[tag]
    cp, I = contact_points(st); wt = e["Ft_N"] / st["face_mm"]; wn = wt / CA
    print(tag, "line load N/mm tangential", round(wt, 1), "radii of outer single contact", {k: round(v, 3) for k, v in cp.items()})
    out = dict(_about=__doc__, stage=st, line_load_t_N_mm=wt, Ft_N=e["Ft_N"], single_contact_radii_mm=cp, parts={})
    root_s = I["sun"]["rf_mm"]; bore_s = (g["sun_bore_mm"] + (2.0 if tag == "stage2" and "stage1" in g else 0)) / 2
    bore_p = e["planet_bore_mm"] / 2; ro = st["od_mm"] / 2
    divs = (6, 12, 24, 48) if not quick else (12,)
    nd = (4, 8, 16) if not quick else (8,)
    zp, zs, zr = st["z_planet"], st["z_sun"], st["z_ring"]
    cases = dict(sun=("sun", "sun", dict(inner=bore_s), [(round(k * zs / st["planets"]), cp["sun"], 1) for k in range(st["planets"])], {}),
                 planet=("planet", "sun", dict(inner=bore_p), [(0, cp["planet_sun"], 1), (zp // 2, cp["planet_ring"], -1)], dict(pin_support=True)),
                 ring=("ring", "ring", dict(outer=ro), [(round(k * zr / st["planets"]), cp["ring"], 1) for k in range(st["planets"])], dict(al_outer=ro + 1.8)))
    for nm, (part, which, bnd, loads, kw) in cases.items():
        c = [ccx(st, part, loads[0][1], wn, dv, f"{tag}_{nm}_{dv}", **bnd) for dv in divs]
        n = [ngs(st, part, loads, dv, w_n=wn, **bnd, **kw) for dv in nd]
        iso = iso_F0(st, part, which, cp, I) * wt
        a, b = c[-1]["sigma"], n[-1]["R"]["sigma"]
        KF = e["sigma_F_MPa"][nm] / (iso if nm != "planet" else iso)
        out["parts"][nm] = dict(hand_ISO_MPa=iso, calculix=c, ngsolve=n, calculix_MPa=a, ngsolve_MPa=b, gap_fe_pct=(b / a - 1) * 100, gap_iso_ccx_pct=(iso / a - 1) * 100,
                                conv_ccx_pct=(c[-1]["sigma"] / c[-2]["sigma"] - 1) * 100 if len(c) > 1 else None, conv_ngs_pct=(n[-1]["R"]["sigma"] / n[-2]["R"]["sigma"] - 1) * 100 if len(n) > 1 else None)
        print(nm, "ISO", round(iso), "ccx", [round(v["sigma"]) for v in c], "ngs", [(round(v["R"]["sigma"]), round(v["L"]["sigma"])) for v in n], "mult", n[-1]["foundation_N_and_Nmm"], [v["log"] for v in c if v["log"]])
    return out


def check(limit_pct=3.0, div=12):
    """Do the saved files still belong to design/knee.json? Every root stress is computed again in CalculiX on the second coarsest saved mesh and laid beside the saved one of the same mesh; line loads and rims of the
    two rim studies are compared as well. Under a minute. Exit 1 when anything is more than limit_pct away."""
    d = json.loads((ROOT / "design/knee.json").read_text()); g = dict(d["gear"]); g["T_peak_Nm"] = json.loads((ROOT / "design/spec.json").read_text())["peak_torque_Nm"]; ev = gear.evaluate(g); bad = 0
    def say(what, now, saved):
        nonlocal bad
        off = (now / saved - 1) * 100; miss = abs(off) > limit_pct; bad += miss; print(f"{'MISS' if miss else 'ok  '} {what}: now {now:.4g}, saved {saved:.4g}, {off:+.2f} %", flush=True)
    pr = json.loads((HERE / "planet_rim.json").read_text()); rr = json.loads((HERE / "ring_rim.json").read_text())
    for tag in ("stage1", "stage2"):
        f = json.loads((HERE / f"tooth_fe_{tag}.json").read_text()); st, e = g[tag], ev[tag]; cp, I = contact_points(st); wt = e["Ft_N"] / st["face_mm"]
        bnd = dict(sun=dict(inner=(g["sun_bore_mm"] + (2.0 if tag == "stage2" and "stage1" in g else 0)) / 2), planet=dict(inner=e["planet_bore_mm"] / 2), ring=dict(outer=st["od_mm"] / 2))
        for nm, r in (("sun", cp["sun"]), ("planet", cp["planet_sun"]), ("ring", cp["ring"])):
            k = min(range(len(f["parts"][nm]["calculix"])), key=lambda i: abs(f["parts"][nm]["calculix"][i]["h_mm"] - st["m_mm"] / div)); say(f"{tag} {nm} root stress, MPa", ccx(st, nm, r, wt / CA, div, f"check_{tag}_{nm}", **bnd[nm])["sigma"], f["parts"][nm]["calculix"][k]["sigma"])
        say(f"{tag} line load of the planet rim study, N/mm", wt, pr[tag]["line_load_t_N_mm"]); say(f"{tag} planet rim, mm", I["planet"]["rf_mm"] - e["planet_bore_mm"] / 2, pr[tag]["rims"][0]["rim_mm"])
    say("ring 2 line load of the rim study, N/mm", ev["stage2"]["Ft_N"] / g["stage2"]["face_mm"], rr["line_load_t_N_mm"])
    rim = g["stage2"]["od_mm"] / 2 - contact_points(g["stage2"])[1]["ring"]["rf_mm"]; say("ring 2 rim, mm, against the nearest one run", rim, min((q["rim_mm"] for q in rr["guided"]), key=lambda x: abs(x - rim)))
    print("tooth_fe check:", "FAILED, run tooth_fe.py, planet_rim.py, ring_rim.py and tooth_table.py again" if bad else "all within", "" if bad else f"{limit_pct:.0f} %"); return 1 if bad else 0


if __name__ == "__main__":
    if "--check" in sys.argv: sys.exit(check())
    for tag in (sys.argv[1:] or ["stage2", "stage1"]):
        q = tag.endswith("!"); tag = tag.rstrip("!")
        r = run(tag, q)
        (HERE / f"tooth_fe_{tag}.json").write_text(json.dumps(r, indent=1))
