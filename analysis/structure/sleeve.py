"""The slotted sleeve on ring 2 that carries its torque and lets strain gauges read it. Pure twist, a 30 degree piece: from the middle of a lug to halfway to the next one.

The part repeats 6 times and is its own mirror image about both cut planes, while the load is a twist. So on both planes nothing moves along r or z and only the twist is free.
Two codes, two meshers: ngs() Netgen + NGSolve, curved 3rd order; ccx() Gmsh + CalculiX, 10-node tetrahedra. Same drawing sizes from cad/layout.py.
Load: ring 2's torque spread evenly on the tooth root circle over the planet's width. Held: the lug's flank against sliding round. The three planets' lumpiness is a separate study.
python analysis/structure/sleeve.py [more]     writes sleeve.json"""
import json, math, os, pathlib, subprocess, sys, time
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]; HERE = pathlib.Path(__file__).resolve().parent
TMP = pathlib.Path(__file__).resolve().parents[2] / "build/fem"; TMP.mkdir(parents=True, exist_ok=True)
from layout import Layout
import parts as P
from knee import structure
E0, NU = 206e3, .3
PATCH = (2.4, 2.7)          # gauge foot on the web, mm round x along


def size(T_out=None, wall=None, corner=.4):
    L = Layout(); c = L.c; T = T_out or structure._spec()["peak_torque_Nm"]; t = structure.ring_torque(None, T)
    ro = L.r_ring2 - .15; w = c["neck_t"] - .15 if wall is None else wall; wh = 2 * math.pi * L.r_ring2 / 12 * c["neck_open"]
    web = [math.degrees(a) % 30 for a in P.web_angles(L)][0]; lug = [math.degrees(a) % 60 for a in P.lug_angles(L)][0]
    return dict(rf=L.r2["rf"], ro=L.r_ring2, so=ro, si=ro - w, wall=w, z0=L.z_r20, zn0=L.z_neck0, zn1=L.z_neck1, z1=L.z_r21, zp0=L.z_p20, zp1=L.z_p21, rl=L.r_sp_i + .72, lug_w=4.98, win_w=wh, win_l=c["neck_l"] - .5, corner=corner,
                web_deg=web, lug_deg=lug, T_ring=t["ring2_Nm"], T_out=T)


def solid(p, occ):
    """The 30 degree piece, lug centred on the x axis, built by either kernel wrapper."""
    a0, zc = 0.0, (p["zn0"] + p["zn1"]) / 2
    win = [(p["web_deg"] + 15 - p["lug_deg"]) % 30]; win = [win[0] + k for k in (-30, 0, 30)]
    return zc, win


def ngs(p, h=.45, order=3, h_corner=.09, push=False, guide_um=None):
    """push: the slot only pushes, an even pressure on the lug's flank, nothing stops the lug from tilting. guide_um: radial gap to the housing on the outside of the rear ring and of the toothed part, one-sided."""
    import netgen.occ as occ
    from netgen.meshing import MeshingParameters
    from ngsolve import Mesh, VectorH1, BilinearForm, LinearForm, GridFunction, grad, CF, x, y, z, ds, dx, InnerProduct, SetNumThreads, Sym, Trace, Id, sqrt, Integrate, Preconditioner, CGSolver, specialcf, IfPos, atan2, H1, BND
    SetNumThreads(1); t0 = time.time(); Z, O = occ.Z, occ.Pnt(0, 0, 0)
    tube = lambda a, b, z0, z1: occ.Cylinder(occ.Pnt(0, 0, z0), Z, b, z1 - z0) - occ.Cylinder(occ.Pnt(0, 0, z0 - 1), Z, a, z1 - z0 + 2)
    zc, win = solid(p, None)
    s = tube(p["si"], p["so"], p["zn0"] - .01, p["zn1"] + .01) + tube(p.get("rear_ri", p["si"]), p["ro"], p["z0"], p["zn0"]) + tube(p["rf"], p["ro"], p["zn1"], p["z1"])
    s = s + (occ.Box(occ.Pnt(p["si"] + .3, -p["lug_w"] / 2, p["z0"]), occ.Pnt(p["rl"], p["lug_w"] / 2, p["zn0"])))
    for a in win:
        b = occ.Box(occ.Pnt(p["si"] - 1.5, -p["win_w"] / 2, zc - p["win_l"] / 2), occ.Pnt(p["so"] + 1.5, p["win_w"] / 2, zc + p["win_l"] / 2))
        if p["corner"]: b = b.MakeFillet([e for e in b.edges if abs(e.end.x - e.start.x) > 1], p["corner"])
        s = s - b.Rotate(occ.Axis(O, Z), a)
    wedge = occ.WorkPlane(occ.Axes(occ.Pnt(0, 0, p["z0"] - 2), Z, occ.X)).MoveTo(0, 0).LineTo(60, 0).LineTo(60, 60 * math.tan(math.radians(30))).LineTo(0, 0).Face().Extrude(p["z1"] - p["z0"] + 4)
    s = s * wedge
    n1 = np.array([-math.sin(math.radians(30)), math.cos(math.radians(30))])
    for f in s.faces:
        c = f.center; r = math.hypot(c.x, c.y)
        if abs(c.y) < 1e-6: f.name = "sym0"
        elif abs(c.x * n1[0] + c.y * n1[1]) < 1e-6: f.name = "sym1"
        elif abs(c.y - p["lug_w"] / 2) < 1e-6 and c.x > p["ro"]: f.name = "flank"
        elif r < p["rf"] + .02 and c.z > p["zn1"]: f.name = "root"
        elif abs(r - p["ro"]) < .5 and r > p["so"] + .01 and (c.z < p["zn0"] - .3 or c.z > p["zn1"] + 1): f.name = "outside"
    mp = MeshingParameters(maxh=h, grading=.35)
    if p["corner"]:
        for a in win:
            for sy in (-1, 1):
                for sz in (-1, 1):
                    q = (p["win_w"] / 2 - .12, zc + sz * (p["win_l"] / 2 - .12)); aa = math.radians(a)
                    for rr in np.linspace(p["si"], p["so"], 6): mp.RestrictH(rr * math.cos(aa) - sy * q[0] * math.sin(aa), rr * math.sin(aa) + sy * q[0] * math.cos(aa), q[1], h_corner)
    mesh = Mesh(occ.OCCGeometry(s).GenerateMesh(mp=mp)); mesh.Curve(2)
    V = VectorH1(mesh, order=order, dirichletz="sym0|sym1", dirichletx="sym0"); u, v = V.TnT()
    mu, lam = E0 / 2 / (1 + NU), E0 * NU / (1 + NU) / (1 - 2 * NU); eps = lambda w: Sym(grad(w)); sig = lambda w: 2 * mu * eps(w) + lam * Trace(eps(w)) * Id(3)
    r = sqrt(x * x + y * y); et = CF((-y / r, x / r, 0)); er = CF((x / r, y / r, 0)); er1 = CF((math.cos(math.radians(30)), math.sin(math.radians(30)), 0)); pen = 1e7
    a = BilinearForm(V, symmetric=True); a += InnerProduct(sig(u), eps(v)) * dx; a += pen * (u * er1) * (v * er1) * ds("sym1"); a += (1e6 * (u * CF((0, 1, 0))) * (v * CF((0, 1, 0))) * ds("flank") if not push else 1e-1 * u * v * dx)
    area = Integrate(CF(1) * ds("root"), mesh); tq = p["T_ring"] * 1000 / 12 / p["rf"] / area
    L = LinearForm(V); L += tq * (et * v) * ds("root")
    if push:
        af = Integrate(CF(1) * ds("flank"), mesh); rmom = Integrate(x * ds("flank"), mesh); L += -p["T_ring"] * 1000 / 12 / rmom * v[1] * ds("flank")
    a.Assemble(); L.Assemble(); g = GridFunction(V); g.vec.data = a.mat.Inverse(V.FreeDofs(), "sparsecholesky") * L.vec
    if guide_um is not None:                                                                                                    # housing on the outside, touched only where the ring comes that far
        for it in range(12):
            old = GridFunction(V); old.vec.data = g.vec; on = IfPos(old * er - guide_um / 1000, 1, 0)
            C = BilinearForm(V, symmetric=True); C += InnerProduct(sig(u), eps(v)) * dx; C += pen * (u * er1) * (v * er1) * ds("sym1"); C += (1e6 * u[1] * v[1] * ds("flank") if not push else 1e-1 * u * v * dx); C += 5e4 * on * (u * er) * (v * er) * ds("outside", bonus_intorder=4); C.Assemble()
            G = LinearForm(V); G += 5e4 * on * guide_um / 1000 * (er * v) * ds("outside", bonus_intorder=4); G.Assemble(); w_ = L.vec.CreateVector(); w_.data = L.vec + G.vec; g.vec.data = C.mat.Inverse(V.FreeDofs(), "sparsecholesky") * w_
            w_.data = g.vec - old.vec; 
            if max(abs(q) for q in w_) < 2e-4: break
    S = sig(g); vm = sqrt(.5 * ((S[0, 0] - S[1, 1])**2 + (S[1, 1] - S[2, 2])**2 + (S[2, 2] - S[0, 0])**2) + 3 * (S[0, 1]**2 + S[1, 2]**2 + S[0, 2]**2))
    ez = CF((0, 0, 1)); gam = InnerProduct(eps(g) * et, ez)                                                                      # half the shear angle = strain at 45 degrees
    ev = lambda f, q: f(mesh(q[0] * math.cos(q[1]), q[0] * math.sin(q[1]), q[2])); webs = {}                                      # the two webs of a piece are not alike when one stands over a lug
    for wd in sorted({round((p["web_deg"] - p["lug_deg"]) % 30, 3), round((p["web_deg"] - p["lug_deg"]) % 30, 3) + 30}):
        if wd > 30 + 1e-6: continue
        aw = math.radians(wd); q = [(p["so"] - 1e-3, aw + s1 / p["so"], zc + zz) for s1 in np.linspace(-.5, .5, 17) * PATCH[0] for zz in np.linspace(-.5, .5, 9) * min(PATCH[1], p["win_l"])]
        v1 = np.array([ev(gam, k) for k in q if 2e-4 < k[1] < math.pi / 6 - 2e-4]); webs[f"{wd:g} deg from the lug"] = dict(patch_ue=float(v1.mean() * 1e6), min_ue=float(v1.min() * 1e6), max_ue=float(v1.max() * 1e6))
    peak = [0, None]                                                                                                            # window edge: walk round every fillet on both skins
    for wa in win:
        for sy in (-1, 1):
            for sz in (-1, 1):
                cx, cz = p["win_w"] / 2 - p["corner"], p["win_l"] / 2 - p["corner"]
                for th in np.linspace(0, 90, 19):
                    ss, zz = sy * (cx + (p["corner"] + 1e-3) * math.cos(math.radians(th))), zc + sz * (cz + (p["corner"] + 1e-3) * math.sin(math.radians(th)))
                    for rr in np.linspace(p["si"] + .004, p["so"] - .004, 7):
                        X = rr if False else math.sqrt(max(rr * rr - ss * ss, 0)); aa = math.radians(wa); q = (X * math.cos(aa) - ss * math.sin(aa), X * math.sin(aa) + ss * math.cos(aa), zz)
                        if q[1] < 1e-3 or q[0] * n1[0] + q[1] * n1[1] > -1e-3: continue
                        try: val = vm(mesh(*q))
                        except Exception: continue
                        if val > peak[0]: peak = [float(val), [round(math.degrees(math.atan2(q[1], q[0])), 2), round(zz - zc, 3), round(rr, 3)]]
    tw = lambda zz, rr: ev(g[1] * x / r - g[0] * y / r, (rr, math.radians(15), zz)) / rr
    base = [0, None]                                                                                                              # foot of the lug and the ring beside it, 0.25 mm off the sharp corner
    for yy in np.linspace(.05, p["lug_w"] / 2 + 2.5, 26):
        for rr in np.linspace(p.get("rear_ri", p["si"]) + .05, p["ro"] - .06, 7):
            for z_ in np.linspace(p["z0"] + .1, p["zn0"] - .1, 6):
                if abs(yy - p["lug_w"] / 2) < .25 and rr > p["ro"] - .3: continue
                try: val = vm(mesh(math.sqrt(rr * rr - yy * yy), yy, z_))
                except Exception: continue
                if val > base[0]: base = [float(val), [round(float(yy), 2), round(float(rr), 2), round(float(z_ - p["z0"]), 2)]]
    urs = [float(1000 * ev(g[0] * x / r + g[1] * y / r, (p["ro"] - .02, math.radians(t_), p["z0"] + 1.1))) for t_ in (2, 6, 10, 15, 22, 28)]
    rot = Integrate((g * et) * ds("root"), mesh) / area / p["rf"]; lug_react = Integrate(1e6 * g[1] * ds("flank"), mesh)
    return dict(webs=webs, peak_vm_MPa=peak[0], peak_at=peak[1], lug_foot_MPa=base[0], lug_foot_at_y_r_z=base[1], rear_ring_out_um=urs, twist_rad=float(rot), stiffness_Nm_rad=float(p["T_ring"] / rot),
                lug_force_N=2 * float(abs(lug_react)), lug_force_wanted_N=p["T_ring"] * 1000 / 6 / ((p["ro"] + p["rl"]) / 2), dof=V.ndof, h=h, order=order, s=round(time.time() - t0, 1))


def ccx(p, h=.8, h_corner=.1, name="sleeve", push=False):
    """Same piece, Gmsh solid and mesh, CalculiX C3D10. Nodes on the two cut planes and the tooth root turn in cylinder coordinates."""
    import gmsh
    t0 = time.time(); zc, win = solid(p, None); gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 0); gmsh.model.add("s"); g = gmsh.model.occ; A = math.radians(30)
    def tube(a, b, z0, z1):
        o = g.addCylinder(0, 0, z0, 0, 0, z1 - z0, b, angle=A); i = g.addCylinder(0, 0, z0 - 1, 0, 0, z1 - z0 + 2, a, angle=2 * math.pi); return g.cut([(3, o)], [(3, i)])[0]
    body = tube(p["si"], p["so"], p["zn0"] - .01, p["zn1"] + .01) + tube(p.get("rear_ri", p["si"]), p["ro"], p["z0"], p["zn0"]) + tube(p["rf"], p["ro"], p["zn1"], p["z1"])
    lug = g.addBox(p["si"] + .3, 0, p["z0"], p["rl"] - p["si"] - .3, p["lug_w"] / 2, p["zn0"] - p["z0"]); f = g.fuse(body[:1], body[1:] + [(3, lug)])[0]
    tools = []
    for a in win:
        b = g.addBox(p["si"] - 1.5, -p["win_w"] / 2, zc - p["win_l"] / 2, p["wall"] + 3, p["win_w"], p["win_l"]); g.synchronize()
        ed = [e[1] for e in gmsh.model.getBoundary([(3, b)], combined=False, oriented=False, recursive=False) for e in gmsh.model.getBoundary([e], oriented=False)]
        ed = sorted({e for e in ed if (lambda q: abs(q[3] - q[0]) > 1 and abs(q[4] - q[1]) < 1e-5 and abs(q[5] - q[2]) < 1e-5)(gmsh.model.getBoundingBox(1, e))})
        b = g.fillet([b], ed, [p["corner"]])[0][1]; g.rotate([(3, b)], 0, 0, 0, 0, 0, 1, math.radians(a)); tools.append((3, b))
    f = g.cut(f, tools)[0]; g.synchronize(); assert len(f) == 1, f
    corners = []
    for d, e in gmsh.model.getEntities(1):
        q = gmsh.model.getBoundingBox(d, e); c = gmsh.model.occ.getCenterOfMass(d, e); r = math.hypot(c[0], c[1])
        if p["si"] - .1 < r < p["so"] + .1 and abs(abs(c[2] - zc) - p["win_l"] / 2) < .25 and q[5] - q[2] > .3 * p["corner"] and q[5] - q[2] < 1.2 * p["corner"]: corners.append(e)
    F = gmsh.model.mesh.field; F.add("Distance", 1); F.setNumbers(1, "CurvesList", corners); F.setNumber(1, "Sampling", 20); F.add("Threshold", 2)
    for k, v in dict(InField=1, SizeMin=h_corner, SizeMax=h, DistMin=.25, DistMax=3).items(): F.setNumber(2, k, v)
    F.setAsBackgroundMesh(2)
    for o in ("MeshSizeFromPoints", "MeshSizeFromCurvature", "MeshSizeExtendFromBoundary"): gmsh.option.setNumber("Mesh." + o, 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10); gmsh.model.mesh.generate(3); gmsh.model.mesh.setOrder(2); gmsh.option.setNumber("Mesh.HighOrderOptimize", 2); gmsh.model.mesh.optimize("HighOrder")
    nt, xyz, _ = gmsh.model.mesh.getNodes(); xyz = xyz.reshape(-1, 3); ix = {int(i): k for k, i in enumerate(nt)}
    el = np.concatenate([n.reshape(-1, 10) for ty, n in zip(*[gmsh.model.mesh.getElements(3)[k] for k in (0, 2)]) if ty == 11]).astype(int)[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]      # Gmsh and CalculiX swap the last two
    ty, _, nn = gmsh.model.mesh.getElements(2); tri = np.concatenate([n.reshape(-1, 6) for t, n in zip(ty, nn) if t == 9]).astype(int); gmsh.finalize()
    r, th = np.hypot(xyz[:, 0], xyz[:, 1]), np.arctan2(xyz[:, 1], xyz[:, 0]); ids = nt.astype(int)
    s0, s1 = np.abs(xyz[:, 1]) < 1e-5, np.abs(th - A) < 1e-6; root = (np.abs(r - p["rf"]) < 1e-4) & (xyz[:, 2] > p["zn1"] - 1e-6); fl = (np.abs(xyz[:, 1] - p["lug_w"] / 2) < 1e-5) & (r > p["ro"] - 1e-6) & (xyz[:, 2] < p["zn0"] + 1e-6)
    F_ = np.zeros(len(ids)); ar = 0.0
    for t in tri:
        k = [ix[i] for i in t]
        if root[k].all(): a_ = .5 * np.linalg.norm(np.cross(xyz[k[1]] - xyz[k[0]], xyz[k[2]] - xyz[k[0]])); F_[k[3:]] += a_ / 3; ar += a_
    P_ = np.zeros(len(ids)); mom = 0.0                                                          # the slot's even push on the flank, balanced against the teeth
    for t in tri:
        k = [ix[i] for i in t]
        if fl[k].all(): a_ = .5 * np.linalg.norm(np.cross(xyz[k[1]] - xyz[k[0]], xyz[k[2]] - xyz[k[0]])); P_[k[3:]] += a_ / 3; mom += a_ * xyz[k[:3], 0].mean()
    P_ *= -p["T_ring"] * 1000 / 12 / mom; one = ids[s1 & (np.abs(r - p["ro"]) < 1e-4)][:1]
    F_ *= p["T_ring"] * 1000 / 12 / p["rf"] / ar; cyl = s0 | s1 | root; setw = lambda n, m: f"*NSET,NSET={n}\n" + "\n".join(f"{i}," for i in ids[m]) + "\n"
    with open(TMP / f"{name}.inp", "w") as o:
        o.write("*NODE,NSET=ALL\n" + "".join(f"{i},{q[0]:.9g},{q[1]:.9g},{q[2]:.9g}\n" for i, q in zip(ids, xyz)) + "*ELEMENT,TYPE=C3D10,ELSET=E\n" + "".join(f"{k + 1}," + ",".join(map(str, e)) + "\n" for k, e in enumerate(el)))
        o.write(f"*MATERIAL,NAME=S\n*ELASTIC\n{E0},{NU}\n*SOLID SECTION,ELSET=E,MATERIAL=S\n" + setw("CYL", cyl) + setw("SYM", s0 | s1) + setw("FL", fl & ~s0) + "*TRANSFORM,NSET=CYL,TYPE=C\n0,0,0,0,0,1\n*BOUNDARY\nSYM,1\nSYM,3\n" + ("FL,2\n" if not push else f"{one[0]},2\n") + "*STEP\n*STATIC,SOLVER=SPOOLES\n*CLOAD\n")
        o.write("".join(f"{i},2,{v:.9g}\n" for i, v in zip(ids, F_) if v) + ("".join(f"{i},2,{v:.9g}\n" for i, v in zip(ids, P_) if v) if push else "") + "*NODE FILE\nU\n*EL FILE\nS,E\n*END STEP\n")
    run = subprocess.run(["ccx", "-i", name], cwd=TMP, capture_output=True, text=True, env=os.environ | {"OMP_NUM_THREADS": "1"}); D, mode = {}, None
    for l in open(TMP / f"{name}.frd"):
        if l.startswith(" -4"): mode = l.split()[1]; D[mode] = {}; continue
        if l.startswith(" -3"): mode = None; continue
        if l.startswith(" -1") and mode: D[mode][int(l[3:13])] = [float(l[13 + 12 * j:25 + 12 * j]) for j in range((len(l.rstrip()) - 13) // 12)]
    S = np.array([D["STRESS"][i] for i in ids]); E = np.array([D["TOSTRAIN"][i] for i in ids]); U = np.array([D["DISP"][i][:3] for i in ids])
    vm = np.sqrt(.5 * ((S[:, 0] - S[:, 1])**2 + (S[:, 1] - S[:, 2])**2 + (S[:, 2] - S[:, 0])**2) + 3 * (S[:, 3]**2 + S[:, 4]**2 + S[:, 5]**2)); neck = (xyz[:, 2] > p["zn0"] - .2) & (xyz[:, 2] < p["zn1"] + .2) & (r < p["so"] + .01) & ~fl; k = np.argmax(np.where(neck, vm, 0))
    half = -np.sin(th) * E[:, 5] + np.cos(th) * E[:, 4]                                        # frd order xx yy zz xy yz zx, tensor values: twist strain between round and along
    webs = {}
    for wd in sorted({round((p["web_deg"] - p["lug_deg"]) % 30, 3), round((p["web_deg"] - p["lug_deg"]) % 30, 3) + 30}):
        if wd > 30 + 1e-6: continue
        w = (np.abs(r - p["so"]) < 1e-3) & (np.abs(th - math.radians(wd)) * p["so"] < PATCH[0] / 2) & (np.abs(xyz[:, 2] - zc) < min(PATCH[1], p["win_l"]) / 2); webs[f"{wd:g} deg from the lug"] = dict(patch_ue=float(half[w].mean() * 1e6), nodes=int(w.sum()))
    ut = -np.sin(th) * U[:, 0] + np.cos(th) * U[:, 1]; rot = float(np.sum(ut * F_) / F_.sum() / p["rf"])
    return dict(webs=webs, peak_vm_MPa=float(vm[k]), peak_at=[round(math.degrees(th[k]), 2), round(xyz[k, 2] - zc, 3), round(r[k], 3)], stiffness_Nm_rad=p["T_ring"] / rot, nodes=len(ids), h=h, h_corner=h_corner, s=round(time.time() - t0, 1), log=None if run.returncode == 0 and "error" not in run.stdout.lower() else run.stdout[-300:])


def cases():
    b = size(); long, rear = dict(rl=b["ro"] + 3.97, rear_ri=b["si"]), dict(rl=b["ro"] + 2.25, rear_ri=b["rf"])
    return b, {"asked for, slot only pushes": (dict(b, web_deg=0.0, **rear), True, "nCNc"), "windows turned, slot only pushes": (dict(b, web_deg=0.0, **long), True, "nC"), "windows turned, lug clamped": (dict(b, web_deg=0.0, **long), False, "NC"),
               "asked for, wall 0.70, slot only pushes": (dict(b, web_deg=0.0, wall=.70, si=b["so"] - .70, **rear), True, "Cn"), "asked for, wall 1.0, slot only pushes": (dict(b, web_deg=0.0, wall=1.0, si=b["so"] - 1.0, **rear), True, "C")}


def one(nm, k):
    p, push, _ = cases()[1][nm]; r = {"n": lambda: ngs(p, .8, 2, .15, push=push), "N": lambda: ngs(p, .6, 3, .1, push=push), "c": lambda: ccx(p, .9, .15, push=push), "C": lambda: ccx(p, .7, .08, push=push)}[k]()
    q = {a: r[a] for a in ("webs", "peak_vm_MPa", "peak_at", "lug_foot_MPa", "dof", "nodes", "h", "order", "h_corner", "stiffness_Nm_rad", "log") if r.get(a) is not None}
    if push: q.pop("stiffness_Nm_rad")                                                                  # a pushed piece floats, its twist means nothing
    return dict(case=nm, code="NGSolve" if k in "nN" else "CalculiX", **q)


def study():
    """What the drawing had and what we asked for, two codes each. Every run in its own process: Netgen and Gmsh bring two copies of the same geometry kernel. T = 140 Nm at the output; stresses scale with torque."""
    b, C = cases(); f = HERE / "sleeve.json"; rows = [r for r in json.loads(f.read_text())["rows"] if r["case"] in C] if f.exists() and sys.argv[1:2] == ["more"] else []          # "more": keep what is there, add what is missing
    for nm, (p, push, runs) in C.items():
        for k in runs[sum(r["case"] == nm for r in rows):]:
            o = subprocess.run([sys.executable, __file__, "one", nm, k], capture_output=True, text=True); t = [l for l in o.stdout.splitlines() if l.startswith("ROW ")]
            if not t: print("failed", nm, k, o.stderr[-300:], flush=True); continue
            r = json.loads(t[-1][4:]); rows.append(r); print(nm, r["code"], {a: round(w["patch_ue"]) for a, w in r["webs"].items()}, round(r["peak_vm_MPa"]), flush=True)
            f.write_text(json.dumps(dict(_about=__doc__, torque_out_Nm=140, sizes_asked_for=C["asked for, slot only pushes"][0], rows=rows, yield_assumed_MPa=structure.YIELD["31CrMoV9"], kind="computed"), indent=1, default=float))


if __name__ == "__main__":
    if sys.argv[1:2] == ["one"]: print("ROW " + json.dumps(one(sys.argv[2], sys.argv[3]), default=float))
    else: study()
