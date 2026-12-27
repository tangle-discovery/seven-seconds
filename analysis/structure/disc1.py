"""Ring 1, its 7075 cup and the flat disc that carries them: does that cup hold the ring round, and what does the disc see? NGSolve, solid of revolution from cad/layout.py, teeth left off, bond taken as stiff.
Three planets push at 140 N·m: outward and round, over the planet's face. Held at the disc's rim between ring 2 and the housing. For comparison the same steel ring with nothing round it.
python analysis/structure/disc1.py       writes disc1.json"""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from netgen.occ import WorkPlane, Axes, Axis, OCCGeometry, Glue, Z, X, gp_Dir
from netgen.meshing import MeshingParameters
from ngsolve import Mesh, H1, VectorH1, BilinearForm, LinearForm, GridFunction, grad, Sym, Id, Trace, InnerProduct, ds, dx, x, y, z, sqrt, exp, SetNumThreads, Integrate, CF, atan2, cos, sin, IfPos, Preconditioner, CGSolver
from layout import Layout
from knee import gear, structure
SetNumThreads(1); L = Layout(); PI = math.pi


def rev(p, name, mat):
    w = WorkPlane(Axes((0, 0, 0), n=(0, -1, 0), h=(1, 0, 0))).MoveTo(*p[0])
    for q in p[1:]: w = w.LineTo(*q)
    s = w.Close().Face().Revolve(Axis((0, 0, 0), Z), 360); s.mat(mat); return s


def run(cup=True, h=1.6, order=2, T=140.0):
    rf, r1, ro, zs, z0, z1, zf = L.r1["rf"], L.r_ring1, L.r_cup, L.z_sh1, L.z_rim0, L.z_rim1, L.z_ring1f; ring = rev([(rf, zs), (r1, zs), (r1, zf), (rf, zf)], "ring", "steel")
    parts = [ring]
    if cup: parts.append(rev([(r1, L.z_sh0), (ro, L.z_sh0), (ro, z1 - 2.0), (ro + .8, z0), (L.r_sp_i - .02, z0), (L.r_sp_i - .02, z1), (rf + .1, z1), (rf + .1, zf), (r1, zf)], "cup", "alu"))
    s = Glue(parts) if cup else ring
    for f in s.faces:
        c = f.bounding_box; R = max(abs(c[0].x), abs(c[1].x)); f.name = "bore" if abs(R - rf) < 1e-3 and c[1].z - c[0].z > 1 else "held" if cup and abs(R - L.r_sp_i + .02) < 1e-3 and c[1].z - c[0].z > .5 and abs(c[1].z - c[0].z - (z1 - z0)) < 1e-3 else "free"
    mesh = Mesh(OCCGeometry(s).GenerateMesh(mp=MeshingParameters(maxh=h, grading=.4))); mesh.Curve(2); V = VectorH1(mesh, order=order, dirichlet="held" if cup else ""); u, v = V.TnT()
    E = mesh.MaterialCF({"steel": 206e3, "alu": 71.5e3}, default=206e3); nu = .32; mu, lam = E / 2 / (1 + nu), E * nu / (1 + nu) / (1 - 2 * nu); eps = lambda w: Sym(grad(w)); sig = lambda w: 2 * mu * eps(w) + lam * Trace(eps(w)) * Id(3); r = sqrt(x * x + y * y); n = CF((x / r, y / r, 0)); t = CF((-y / r, x / r, 0))
    g = L.g1; Ft = structure.ring_torque(None, T)["ring1_Nm"] * 1000 / 3 / (g["m_mm"] * g["z_ring"] / 2); Fr = Ft * math.tan(gear.ALPHA); th = atan2(y, x); f = LinearForm(V); on = IfPos((z - L.z_p10) * (L.z_p11 - z), 1, 0)
    for k in range(3):
        a = 2 * PI * k / 3; d = 2 * PI / 3 * 0 + (cos(th) * math.cos(a) + sin(th) * math.sin(a)); w = on * IfPos(d, exp((d - 1) / (0.035**2)), 0); A = Integrate(w * ds("bore", bonus_intorder=8), mesh); f += w / A * (Fr * (v * n) + Ft * (v * t)) * ds("bore", bonus_intorder=8)
    a = BilinearForm(V, symmetric=True); a += InnerProduct(sig(u), eps(v)) * dx
    if not cup: S = Integrate(CF(1) * ds("bore"), mesh); a += .05 * (u * v) * dx; f += -3 * Ft / S * (v * t) * ds("bore")
    a.Assemble(); f.Assemble(); q = GridFunction(V); q.vec.data = a.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky") * f.vec; S = sig(q); hoop = GridFunction(H1(mesh, order=1)); hoop.Set(InnerProduct(S * t, t), definedon=mesh.Materials("steel")); zz = np.linspace(zs + .2, zf - .2, 6); an = np.radians(np.arange(0, 360, 2.5)); rr = rf + .03
    U = np.array([[q(mesh(rr * math.cos(b), rr * math.sin(b), c))[0] * math.cos(b) + q(mesh(rr * math.cos(b), rr * math.sin(b), c))[1] * math.sin(b) for b in an] for c in zz]); H = np.array([[hoop(mesh(rr * math.cos(b), rr * math.sin(b), c)) for b in an] for c in zz])
    out = dict(out_of_round_um=float((U.max(1) - U.min(1)).max() * 1000), at_the_disc_end_um=float((U[-1].max() - U[-1].min()) * 1000), hoop_swing_at_root_circle_MPa=float((H.max(1) - H.min(1)).max()), dof=V.ndof, h=h, order=order)
    if cup:
        D = GridFunction(H1(mesh, order=1)); D.Set(sqrt(.5 * ((S[0, 0] - S[1, 1])**2 + (S[1, 1] - S[2, 2])**2 + (S[2, 2] - S[0, 0])**2) + 3 * (S[0, 1]**2 + S[1, 2]**2 + S[0, 2]**2)), definedon=mesh.Materials("alu")); P = [(D.vec[p.nr], p.point) for p in mesh.vertices if math.hypot(*p.point[:2]) < L.r_sp_i - .8]; b = max(P); out |= dict(cup_and_disc_peak_MPa=float(b[0]), peak_at_r_z=[round(math.hypot(*b[1][:2]), 1), round(b[1][2], 1)], twist_urad=float(np.mean([q(mesh(rr * math.cos(b_), rr * math.sin(b_), zz[2]))[1] * math.cos(b_) - q(mesh(rr * math.cos(b_), rr * math.sin(b_), zz[2]))[0] * math.sin(b_) for b_ in an]) / rr * 1e6))
    return out


if __name__ == "__main__":
    rows = []
    for nm, kw in (("in its cup, coarse", dict(h=1.8)), ("in its cup, fine", dict(h=1.1)), ("bare ring", dict(cup=False, h=1.1))):
        rows.append(dict(case=nm, **run(**kw))); print({k: round(v, 2) if isinstance(v, float) else v for k, v in rows[-1].items()}, flush=True)
    ev = gear.evaluate(structure._design()["gear"], 140.0)["stage1"]; g = L.g1; KF = gear.K["KV"] * float(gear.khb(g["face_mm"], g["m_mm"] * g["z_sun"])) * gear.K["KHa"] * gear.K["Kg"][g["planets"]]; m_ = gear.MATERIALS[gear.RING_MATERIAL]
    swing = ev["Ft_N"] / g["face_mm"] * 3.07 / g["m_mm"] + 1.6 * rows[1]["hoop_swing_at_root_circle_MPa"]; both = 0.7 * 2 * m_["sFlim"] * m_["yst"] / (KF * swing / 2)      # teeth as in gear.ring_swing, plus this rim times 1.6 for the root's notch (assumed)
    (ROOT / "analysis/structure/disc1.json").write_text(json.dumps(dict(_about=__doc__, torque_out_Nm=140, rows=rows, ring1_root_swing_MPa=swing, ring1_factor_at_140_judged_like_ring2=both, notch_assumed=1.6, yield_assumed_MPa=structure.YIELD["7075-T6"], factor_at_140=structure.YIELD["7075-T6"] / rows[1]["cup_and_disc_peak_MPa"], factor_at_210=structure.YIELD["7075-T6"] / rows[1]["cup_and_disc_peak_MPa"] / 1.5, kind="computed, one code, two meshes"), indent=1))
