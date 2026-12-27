"""The motor housing's thin wall (6082-T6), shrunk over the stator, where the groove for the torque gauges' flex leaves the least metal. Flat section, 60 degrees either side of the groove, plane stress, NGSolve.
The stator is taken as stiff and slippery: it holds the bore out by half the interference wherever they touch, so the figures are on the high side. The groove's bottom is free.
Interference: H7 bore on s6 stator (cad/assembly.py), cold adds what aluminium shrinks more than steel. python analysis/structure/barrel.py      writes barrel.json"""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from netgen.occ import WorkPlane, Axes, OCCGeometry, X, Y, Circle, Pnt, gp_Dir, Face, Wire
from ngsolve import Mesh, H1, VectorH1, BilinearForm, LinearForm, GridFunction, grad, Sym, Id, Trace, InnerProduct, ds, dx, x, y, sqrt, SetNumThreads, BND, CF
from layout import Layout
SetNumThreads(1); L = Layout(); E, NU, YIELD = 70e3, .33, 250.0          # handbook; yield assumed


def run(d_um, groove, corner=.1, h=.12, order=4):
    ri, ro = L.rso, L.R; disk = lambda r: Face(Wire([Circle(Pnt(0, 0, 0), gp_Dir(0, 0, 1), r)])); s = disk(ro) - disk(ri); A = math.radians(60); w = L.flex_w / 2 + .006 * L.rso
    half = lambda a: WorkPlane(Axes((0, 0, 0), n=(0, 0, 1), h=(math.cos(a), math.sin(a), 0)))
    wedge = WorkPlane().MoveTo(0, 0).LineTo(2 * ro * math.cos(A), -2 * ro * math.sin(A)).LineTo(4 * ro, 0).LineTo(2 * ro * math.cos(A), 2 * ro * math.sin(A)).LineTo(0, 0).Face(); s = s * wedge
    if groove:
        g = WorkPlane().MoveTo(ri - 1, -w).Rectangle(1 + L.flex_d, 2 * w).Face(); s = s - g
    for e in s.edges:
        c = e.center; r = math.hypot(c.x, c.y); an = abs(math.atan2(c.y, c.x))
        e.name = "cut" if abs(an - A) < 1e-3 else "bore" if r < ri + .02 and not (groove and an < w / ri * .98) else "free"
        if groove and an < 1.1 * w / ri and r < ri + L.flex_d + .05: e.maxh = h / 2
    mesh = Mesh(OCCGeometry(s, dim=2).GenerateMesh(maxh=.4, grading=.3)); mesh.Curve(3); V = VectorH1(mesh, order=order); u, v = V.TnT(); mu, lam = E / 2 / (1 + NU), E * NU / (1 - NU**2); eps = lambda q: Sym(grad(q)); sig = lambda q: 2 * mu * eps(q) + lam * Trace(eps(q)) * Id(2)
    r = sqrt(x * x + y * y); n = CF((x / r, y / r)); t = CF((-y / r, x / r)); big = 1e8; a = BilinearForm(V); a += InnerProduct(sig(u), eps(v)) * dx; a += big * (u * n) * (v * n) * ds("bore"); a += big * (u * t) * (v * t) * ds("cut"); f = LinearForm(V); f += big * d_um / 2000 * (v * n) * ds("bore")
    a.Assemble(); f.Assemble(); g = GridFunction(V); g.vec.data = a.mat.Inverse(V.FreeDofs()) * f.vec; S = sig(g); vm = sqrt(S[0, 0]**2 + S[1, 1]**2 - S[0, 0] * S[1, 1] + 3 * S[0, 1]**2); hoop = InnerProduct(S * t, t); th = math.radians(0.02)
    if not groove: return float(hoop(mesh((ri + ro) / 2, 0)))
    b = ri + L.flex_d; return dict(plain_hoop_MPa=float(hoop(mesh((ri + ro) / 2 * math.cos(A / 2), (ri + ro) / 2 * math.sin(A / 2)))), groove_bottom_MPa=float(hoop(mesh(b + .01, 0.0))), outside_over_groove_MPa=float(hoop(mesh(ro - .01, 0.0))), mean_through_wall_MPa=sum(float(hoop(mesh(b + (ro - b) * (k + .5) / 20, 0.0))) for k in range(20)) / 20,
                corner_sharp_max_MPa=max(float(vm(mesh(b + .06 * math.sin(q), w - .3 * w * 0 - .06 * math.cos(q) - .0)))for q in [k * math.pi / 40 for k in range(1, 20)]), dof=V.ndof)


if __name__ == "__main__":
    from tolerances.stack import IT
    D = 2 * L.rso; s6 = (59.0 if D > 65 else 53.0); lo, hi = s6 - IT(7, D), s6 + IT(6, D); cold = 1000 * D * (23.4e-6 - 11.5e-6) * 30; rows = []
    for nm, d in (("loosest, 20 C", lo), ("tightest, 20 C", hi), ("tightest, -10 C", hi + cold)):
        q = run(d, True); q |= dict(case=nm, interference_um=round(d, 1), factor_wall=YIELD / max(q["groove_bottom_MPa"], q["outside_over_groove_MPa"])); rows.append(q); print({k: round(v, 2) if isinstance(v, float) else v for k, v in q.items()}, flush=True)
    hand = lambda d: E * d / 1000 / (2 * L.rso); print("hand, no groove", [round(hand(r["interference_um"])) for r in rows], "same by the model", round(run(rows[1]["interference_um"], False)))
    (ROOT / "analysis/structure/barrel.json").write_text(json.dumps(dict(_about=__doc__, wall_mm=L.R - L.rso, wall_under_groove_mm=L.R - L.rso - L.flex_d, groove_wide_mm=L.flex_w + .012 * L.rso, yield_assumed_MPa=YIELD, rows=rows, hand_no_groove_MPa=[hand(r["interference_um"]) for r in rows], kind="computed, stator stiff"), indent=1))
