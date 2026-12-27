"""How hard the rotor is pulled, sideways and along the axis, while it goes into the stator. Two ways.
    python analysis/assembly/pull.py            reads design/knee.json, writes analysis/assembly/pull.json
    python analysis/assembly/pull.py --quick    the two field solves the build steps need, on a coarse mesh; pull.json then says so
Way 1, by hand: surface magnet ring with an uneven gap, pressure B^2/2mu0 round the bore.
Way 2, finite elements in the plane (NGSolve, order 2, own mesh and own iron curve): the true slotted section with the rotor pushed
off centre, force from the stress in the air gap; axial pull from the field energy with and without the iron, per mm of length.
Limits: plane field, no ends (the ends lower both forces), magnets at 20 C (build temperature, stronger than at 80 C), no current."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]
MU0 = 4e-7 * math.pi; PI = math.pi
BR20 = {"N48H": 1.39, "N48SH": 1.39, "N45SH": 1.35, "N42UH": 1.31}     # nominal, Arnold sheets, analysis/buyable.json
MUR = 1.05

def hand(m, e_mm):
    """N per mm of iron length at eccentricity e, and axial pull in N."""
    g, h = m["gap_mm"], m["magnet_t_mm"]; br = BR20.get(m["magnet_grade"], 1.35); r = (m["stator_id_mm"] / 2 - g / 2) / 1000
    t_s = PI * m["stator_id_mm"] / m["slots"]; b0 = m["slot_open_mm"]; gam = (b0 / g) ** 2 / (5 + b0 / g); kc = t_s / (t_s - gam * g)       # Carter
    ge = kc * g + h / MUR
    B = br * (h / MUR) / ge; B2 = B * B * m["magnet_arc"]                    # flat-topped wave, mean square
    th = np.linspace(0, 2 * PI, 721)[:-1]; p = B2 * (ge / (ge - e_mm * np.cos(th))) ** 2 / (2 * MU0)
    side = float(np.mean(p * np.cos(th)) * 2 * PI * r)                        # N per m
    # axial: energy per metre of bore with the iron there and with the iron gone. Flat field solution, one space harmonic at a time:
    # surface poles at height h over the rotor iron, stator iron at height D or nowhere. dem = mean demagnetising field in the magnet over M.
    k1 = m["poles"] / 2 / r; hm = h / 1000; D = hm + kc * g / 1000; axial = 0.0
    for n in range(1, 40, 2):
        k = n * k1; Mn = br / MU0 * 4 / (n * PI) * math.sin(n * PI * m["magnet_arc"] / 2); near = math.sinh(k * hm) * math.sinh(k * (D - hm)) / math.sinh(k * D) / (k * hm); far = math.sinh(k * hm) * math.exp(-k * hm) / (k * hm)
        axial += MU0 * Mn ** 2 / 4 * hm * (far - near) * 2 * PI * r
    return side / 1000, float(axial), B

def fe(m, e_mm, iron=True, h_gap=None, order=2, saturate=True, coarse=1.0):
    import ngsolve as ng
    from netgen.occ import WorkPlane, Axes, Circle, Glue, OCCGeometry, Pnt, X, Y
    from ngsolve import CoefficientFunction as CF
    mm = 1.0                                                                  # geometry in mm, field in tesla: A in T mm
    rsi, rso, rro, rri = (m[k] / 2 for k in ("stator_id_mm", "stator_od_mm", "rotor_od_mm", "rotor_id_mm")); t = m["magnet_t_mm"]
    Q, P = m["slots"], m["poles"]; rmi = rro - t; g = rsi - rro
    disk = lambda r, x=0.0: WorkPlane().MoveTo(x, 0).Circle(r).Face()
    outer = disk(rso * 1.35)
    st = disk(rso) - disk(rsi)
    ry = rso - m["yoke_t_mm"]; r1 = rsi + m["tip_h_mm"]; r2 = r1 + m["tip_taper_mm"]; tw = m["tooth_w_mm"] / 2; so = m["slot_open_mm"] / 2
    slot = None
    for i in range(Q):
        a = 2 * PI * (i + 0.5) / Q; wp = WorkPlane(); d = PI / Q
        # slot, symmetric about angle a, drawn on +x then turned
        def edge(r): return r * math.sin(d) - tw * math.cos(d)               # half width of the slot at radius r beside a parallel tooth
        def rr(x_r): return math.sqrt(max(ry ** 2 - x_r ** 2, 0))
        y1 = max(edge(r2) / 1.0, so); y2 = edge(ry * 0.995) / 1.0
        pts = [(rsi * 0.985, -so), (r1, -so), (r2, -y1), (rr(y2), -y2), (ry, 0), (rr(y2), y2), (r2, y1), (r1, so), (rsi * 0.985, so)]
        c, s = math.cos(a), math.sin(a); pts = [(c * x - s * y, s * x + c * y) for x, y in pts]
        wp.MoveTo(*pts[0])
        for q in pts[1:]: wp.LineTo(*q)
        f = wp.Close().Face(); slot = f if slot is None else slot + f
    st = st - slot; st.faces.name = "iron_s"
    e = e_mm; mags = disk(rro, e) - disk(rmi, e); alpha = 2 * PI / P
    ring_m = []; arc = m["magnet_arc"]
    for i in range(P):
        a0, a1 = alpha * (i - arc / 2), alpha * (i + arc / 2); L = rro * 1.2
        wedge = WorkPlane().MoveTo(e, 0).LineTo(e + L * math.cos(a0), L * math.sin(a0)).LineTo(e + L * math.cos(a1), L * math.sin(a1)).Close().Face()
        f = mags * wedge; f.faces.name = "mag%d" % i; f.faces.maxh = t / 2.0 * coarse; ring_m.append(f)
    back = disk(rmi, e) - disk(rri, e); back.faces.name = "iron_r"; bore = disk(rri, e); bore.faces.name = "bore"
    rotor_disk = disk(rro, e)
    air = outer - st - rotor_disk; air.faces.name = "air"
    between = rotor_disk - disk(rmi, e)
    for f in ring_m: between = between - f
    between.faces.name = "air_r"
    sh = Glue([air, st, back, bore, between] + ring_m)
    for ed in sh.edges:
        p = ed.start; r = math.hypot(p.x, p.y)
        if abs(r - rso * 1.35) < 1e-3: ed.name = "far"
        elif abs(math.hypot(p.x, p.y) - rsi) < 1e-3 or abs(math.hypot(p.x - e, p.y) - rro) < 1e-3: ed.maxh = h_gap or max((g - e_mm) * 0.9, 0.12)
    mesh = ng.Mesh(OCCGeometry(sh, dim=2).GenerateMesh(maxh=2.2 * coarse, grading=0.25 if coarse == 1 else 0.45)); mesh.Curve(2)
    V = ng.H1(mesh, order=order, dirichlet="far"); u, v = V.TnT(); br = BR20.get(m["magnet_grade"], 1.35)
    x, y = ng.x, ng.y; Mx, My = {}, {}
    for i in range(P):
        a = alpha * i; s = 1 if i % 2 == 0 else -1
        if m.get("magnet_shape") == "parallel": ux, uy = math.cos(a), math.sin(a)
        else: rho = ng.sqrt((x - e) ** 2 + y ** 2); ux, uy = (x - e) / rho, y / rho
        Mx["mag%d" % i] = s * br * ux; My["mag%d" % i] = s * br * uy
    Brx, Bry = mesh.MaterialCF(Mx, default=0), mesh.MaterialCF(My, default=0)
    magmask = mesh.MaterialCF({k: 1 for k in Mx}, default=0)
    irons = mesh.MaterialCF({"iron_r": 1, **({"iron_s": 1} if iron else {})}, default=0)
    A = ng.GridFunction(V); nu0 = 1.0                                          # reluctivity in units of 1/mu0
    nur = ng.GridFunction(ng.L2(mesh, order=0)); nur.Set(irons / 5000 + magmask / MUR + (1 - irons - magmask))
    gA = lambda w: ng.grad(w)
    for it in range(16 if saturate else 1):
        a = ng.BilinearForm(nur * gA(u) * gA(v) * ng.dx).Assemble()
        f = ng.LinearForm((magmask / MUR) * (Brx * gA(v)[1] - Bry * gA(v)[0]) * ng.dx).Assemble()
        old = A.vec.CreateVector(); old.data = A.vec; A.vec.data = a.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky") * f.vec
        if not saturate: break
        B = ng.sqrt(gA(A)[0] ** 2 + gA(A)[1] ** 2 + 1e-12)
        gB = ng.GridFunction(ng.L2(mesh, order=0)); gB.Set(B); b = np.array(gB.vec); n = np.array(nur.vec)
        # NO20 class iron: mu_r 6000 at the start, polarisation saturates at 1.95 T
        # B = H + J(H), units of tesla: J = Js*2/pi*atan(pi*(mur-1)*H/(2 Js)); solve nu = H/B by bisection
        Js, mur = 1.95, 6000.0; lo, hi = np.zeros_like(b), b.copy()
        for _ in range(60):
            mid = (lo + hi) / 2; val = mid + Js * 2 / PI * np.arctan(PI * (mur - 1) * mid / (2 * Js)); lo = np.where(val < b, mid, lo); hi = np.where(val < b, hi, mid)
        new = np.clip(hi / np.maximum(b, 1e-9), 1 / mur, 1.0)
        gi = ng.GridFunction(ng.L2(mesh, order=0)); gi.Set(irons); isfe = np.array(gi.vec) > 0.5
        n2 = np.where(isfe, np.exp(0.45 * np.log(n) + 0.55 * np.log(new)), n); chg = np.max(np.abs(n2 / n - 1)); nur.vec.FV().NumPy()[:] = n2
        if it > 3 and chg < 0.03 * coarse ** 2: break
    Bx, By = gA(A)[1], -gA(A)[0]
    # stress in the gap, weighted: w = 1 on the rotor, 0 on the stator bore
    W = ng.H1(mesh, order=1); w = ng.GridFunction(W); r_s = ng.sqrt(x * x + y * y); r_r = ng.sqrt((x - e) ** 2 + y * y)
    w.Set(ng.IfPos(r_r - rro, ng.IfPos(rsi - r_s, (rsi - r_s) / (rsi - r_s + r_r - rro + 1e-9), 0), 1)); gw = ng.grad(w)
    B2 = Bx * Bx + By * By; dom = mesh.Materials("air")
    Fx = -ng.Integrate(((Bx * Bx - B2 / 2) * gw[0] + Bx * By * gw[1]) * ng.dx(definedon=dom), mesh)
    Fy = -ng.Integrate((Bx * By * gw[0] + (By * By - B2 / 2) * gw[1]) * ng.dx(definedon=dom), mesh)
    # field energy: air and magnet nu B^2/2 - Br B, iron integral H dB taken as nu B^2/2 (small)
    W_ = ng.Integrate((nur * B2 / 2 - magmask / MUR * (Brx * Bx + Bry * By)) * ng.dx, mesh)
    return dict(Fx_N_per_mm=float(Fx) / MU0 * 1e-3 * 1e-3, Fy_N_per_mm=float(Fy) / MU0 * 1e-6, W_J_per_m=float(W_) / MU0 * 1e-6, elements=mesh.ne, iters=it + 1)

SHAPE = ("slots", "poles", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "magnet_arc", "magnet_shape", "magnet_grade", "tooth_w_mm", "yoke_t_mm", "slot_open_mm", "tip_h_mm", "tip_taper_mm")


def longer(old, k):
    """Same cross-section, other stack: sideways force grows with the length, the axial pull does not. Nothing is solved again."""
    r = k["motor"]["stack_mm"] / old["stack_mm"]; new = json.loads(json.dumps(old)); new["stack_mm"] = k["motor"]["stack_mm"]; new["_about"] = old["_about"].split(" from design")[0] + f" from design/knee.json version {k['version']}."; new["scaled_from_stack_mm"] = old.get("scaled_from_stack_mm", old["stack_mm"])
    for x in new["side"]: x.update({a: round(x[a] * r, 1) for a in ("hand_N", "fe_N", "fe_cross_N")})
    new["mesh_check"]["N"] = round(new["mesh_check"]["N"] * r, 1); new["axial"]["centred_side_N"] = round(new["axial"]["centred_side_N"] * r, 2)
    for a in ("touching_hand_N", "touching_fe_extrapolated_N", "stiffness_N_per_mm"): new[a] = round(new[a] * r, 1 if "hand" in a else 0)
    return new


if __name__ == "__main__":
    k = json.loads((ROOT / "design/knee.json").read_text()); m = k["motor"]; L = m["stack_mm"]; g = m["gap_mm"]; F = ROOT / "analysis/assembly/pull.json"; was = json.loads(F.read_text()) if F.exists() else {}; shape = {a: m.get(a) for a in SHAPE}
    quick = "--quick" in sys.argv
    if was.get("section") == shape and was.get("axial") and (quick or not was.get("quick")): F.write_text(json.dumps(longer(was, k) if was["stack_mm"] != L else dict(was, _about=was["_about"].split(" from design")[0] + f" from design/knee.json version {k['version']}."), indent=1)); print("same cross-section, scaled to the stack"); sys.exit()
    out = {"_about": "Pull of the magnets on the rotor during assembly. Computed, analysis/assembly/pull.py, from design/knee.json version %s." % k["version"], "section": shape, "stack_mm": L, "gap_mm": g, "side": [], "kind": "computed"}
    if quick:                                                                # one offset, its energy with and without the stator iron; the pull along the axis hardly minds 0.1 mm
        e = 0.1; h1, ax, B = hand(m, e); f, f0 = fe(m, e, coarse=1.8), fe(m, e, iron=False, coarse=1.8); touch = round(hand(m, g * 0.999)[0] * L, 1); s = f["Fx_N_per_mm"] * L; a = f0["W_J_per_m"] - f["W_J_per_m"]
        out["_about"] += " QUICK RUN: one offset on a coarse mesh, no mesh check; run it without --quick before quoting a number."
        out.update(quick=True, side=[dict(offset_mm=e, hand_N=round(h1 * L, 1), fe_N=round(s, 1), fe_cross_N=round(f["Fy_N_per_mm"] * L, 1), elements=f["elements"])], touching_hand_N=touch, mesh_check=dict(offset_mm=e, N=round(s, 1), elements=f["elements"], not_done="quick run"),
                   axial=dict(hand_N=round(ax, 1), fe_N=round(a, 1), centred_side_N=0.0), touching_fe_extrapolated_N=round(touch * s / (h1 * L), 0), stiffness_N_per_mm=round(s / e, 0))
        F.write_text(json.dumps(out, indent=1)); print("quick run:", out["side"][0], out["axial"], out["touching_fe_extrapolated_N"]); sys.exit()
    for e in (0.1, 0.25 * g / 0.5, 0.4 * g / 0.5, 0.45 * g / 0.5):
        h1, ax, B = hand(m, e); f = fe(m, e); out["side"].append(dict(offset_mm=round(e, 3), hand_N=round(h1 * L, 1), fe_N=round(f["Fx_N_per_mm"] * L, 1), fe_cross_N=round(f["Fy_N_per_mm"] * L, 1), elements=f["elements"])); print(out["side"][-1], flush=True)
    h1, ax, B = hand(m, g * 0.999); out["touching_hand_N"] = round(h1 * L, 1)
    fine = fe(m, 0.25 * g / 0.5, h_gap=0.09); out["mesh_check"] = dict(offset_mm=0.25 * g / 0.5, N=round(fine["Fx_N_per_mm"] * L, 1), elements=fine["elements"])
    w1, w0 = fe(m, 0.0), fe(m, 0.0, iron=False); l1, l0 = fe(m, 0.0, saturate=False), fe(m, 0.0, iron=False, saturate=False)
    out["axial"] = dict(hand_N=round(ax, 1), fe_iron_never_saturates_N=round(l0["W_J_per_m"] - l1["W_J_per_m"], 1), fe_N=round(w0["W_J_per_m"] - w1["W_J_per_m"], 1), centred_side_N=round(w1["Fx_N_per_mm"] * L, 2)); print(out["axial"], out["mesh_check"], out["touching_hand_N"])
    s = out["side"]; r = s[-1]["fe_N"] / s[-1]["hand_N"]; out["touching_fe_extrapolated_N"] = round(out["touching_hand_N"] * r, 0); out["stiffness_N_per_mm"] = round(s[0]["fe_N"] / s[0]["offset_mm"], 0)
    (ROOT / "analysis/assembly/pull.json").write_text(json.dumps(out, indent=1))
