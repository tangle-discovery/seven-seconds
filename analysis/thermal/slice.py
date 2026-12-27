#!/usr/bin/env python3
"""The headline temperature in a second code: 140 N·m dead still, in a two-dimensional slice through the stator, solved with FEniCSx finite elements.

  python analysis/thermal/slice.py   (a Python that has FEniCSx)        one to five minutes, by how busy the machine is; writes slice.json

Own mesh, own slot shape, own loads: knee/thermal.py gives the start temperatures, the losses (own ones in `own_loads`) and the answer to compare with.
The slice: 24 slots carry coils in the order A A B B C C. With phase A at its peak current the other two carry half, a quarter of the heat each and equal, so the plane through the
middle of the A A slot and the plane through the middle of the B C slot are mirrors. Three teeth between them (one A, two at a quarter) are the whole machine.
Regions: tooth, tip and yoke (sheet), liner with its resin film, winding (bare copper and resin mixed, conductivity after Hashin and Shtrikman), slot mouth (air), glue line, barrel wall.
Not in it: rotor (its face to the tooth tips is a film to a magnet held at its start temperature) and the rest of the housing. End turns: left out in the flat slice, folded in as the second case.
"""
import json, math, pathlib, sys, time
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import basix.ufl, dolfinx, ufl
from dolfinx import fem, mesh
from dolfinx.fem import petsc as fp
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]; mm = 1e-3
IRON, LINER, WIND, MOUTH, GLUE, WALL = range(6); FOLD = "end turns folded in"
P = dict(k_resin=(1.9, "W/m/K", "published", "CoolTherm EP-2000, sheet DS4323 (analysis/assembly/resin.json, maker), the same as in the network, so that the two codes differ in method and not in opinion"), k_paper=(.139, "W/m/K", "published", "Nomex 410 data sheet, as in knee/thermal.py"),
         film_mm=(.05, "mm", "assumed", "resin film beside the liner, as in the network"), k_iron=(25. * .95, "W/m/K", "published", "thin 3 % silicon sheet in its plane, 95 % iron"), glue_mm=(.03, "mm", "assumed", "as in the network"), k_glue=(.15, "W/m/K", "assumed", "as in the network"),
         k_wall=(130., "W/m/K", "published", "7075-T6"), k_air=(.0285, "W/m/K", "published", "air at 60 C"), rc_cu=(8960. * 385., "J/m3/K", "published", "copper"), rc_resin=(2730. * 970., "J/m3/K", "computed", "same file: density published, specific heat from the filler share"),
         rc_paper=(1.0e3 * 1.2e3, "J/m3/K", "assumed", "Nomex 410: about 1,000 kg/m3, 1,200 J/kg/K"), rc_iron=(7650. * .95 * 460., "J/m3/K", "published", "sheet"), rc_wall=(2810. * 960., "J/m3/K", "published", "7075"), rho20=(1.724e-8, "ohm m", "published", "copper at 20 C"), alpha=(.00393, "1/K", "published", "copper"),
         wire_over_enamel_mm=(.559, "mm", "published", "24 AWG heavy build, remingtonindustries.com magnet wire page, found by the maker"), k_enamel=(.26, "W/m/K", "published", "polyamide-imide, Torlon 4203L in Solvay's design guide (ASTM C177), taken for the wire's enamel of the same family"), filled=(.80, "-", "assumed", "share of the room between the wires that the resin fills, taken from knee/thermal.py at run time; settled by weighing one stator before and after"))
V = {k: v[0] for k, v in P.items()}

def phases(S, N):
    """Which phase each tooth carries (star of slots, 60 degree belts)."""
    a = (180. * N * np.arange(S) / S + 30 + 1e-6) % 360; return np.array([0, 2, 1, 0, 2, 1])[(a // 60).astype(int)]

def grid(m, od_mm, q, sw):
    """Quadrilaterals on arcs, row by row from the bore outward, half a slot at a time. Returns points, cells, material, tooth number, and whether the cell belongs to a winding."""
    S = m["slots"]; tau = 2 * math.pi / S; rs, rb, Ro = m["stator_id_mm"] / 2, m["stator_od_mm"] / 2, od_mm / 2; w, rq = m["tooth_w_mm"] / 2, rb - m["yoke_t_mm"]; t = m["slot_liner_mm"] + V["film_mm"]
    r1, r2 = rs + m["tip_h_mm"], rs + m["tip_h_mm"] + m["tip_taper_mm"]; n = lambda k: max(1, int(round(k * q))); lin = lambda a, b, k: np.linspace(a, b, k + 1)
    bands = [("mouth", rs, r1, n(2)), ("wedge", r1, r2, n(2)), ("top", r2, r2 + t, n(2)), ("coil", r2 + t, rq - t, n(12)), ("bottom", rq - t, rq, n(2)), ("yoke", rq, rb, n(4)), ("glue", rb, rb + V["glue_mm"], n(1)), ("wall", rb + V["glue_mm"], Ro, n(3))]
    R, kind = [rs], []
    for name, a, b, k in bands: R += list(lin(a, b, k)[1:]); kind += [name] * k
    R = np.array(R); half_open = math.asin(m["slot_open_mm"] / 2 / rs); edge = lambda r, y: tau / 2 - math.asin(y / r); nc, nl, ni = n(8), n(2), n(4)
    def half(r):                                                                 # angles from the slot centre to the tooth centre at radius r
        if r <= r1 + 1e-9: e = half_open; l = e * edge(r2, w + t) / edge(r2, w)
        elif r < r2 - 1e-9: x = (r - r1) / (r2 - r1); e = half_open * (1 - x) + edge(r2, w) * x; l = e * edge(r2, w + t) / edge(r2, w)
        else: rr = min(r, rq); e, l = edge(rr, w), edge(rr, w + t)
        return np.r_[lin(0, l, nc), lin(l, e, nl)[1:], lin(e, tau / 2, ni)[1:]]
    H = np.array([half(r) for r in R]); K = H.shape[1] - 1; rows = [k // 2 * tau + H if k % 2 == 0 else (k + 1) // 2 * tau - H[:, ::-1] for k in range(6)]      # three teeth: copy, mirror, copy ...
    TH = np.concatenate([rows[0]] + [x[:, 1:] for x in rows[1:]], axis=1); nr, nt = TH.shape; X = np.stack([R[:, None] * np.cos(TH), R[:, None] * np.sin(TH)], -1).reshape(-1, 2) * mm
    cells, mat, tooth, body = [], [], [], []
    for i in range(nr - 1):
        for j in range(nt - 1):
            h, jj = divmod(j, K); jj = K - 1 - jj if h % 2 else jj; zone = "coil" if jj < nc else ("liner" if jj < nc + nl else "tooth"); k = kind[i]
            if k in ("yoke",): a = IRON
            elif k == "glue": a = GLUE
            elif k == "wall": a = WALL
            elif zone == "tooth": a = IRON
            elif k == "mouth": a = MOUTH
            elif k == "coil" and zone == "coil": a = WIND
            else: a = LINER
            cells.append((i * nt + j, i * nt + j + 1, (i + 1) * nt + j, (i + 1) * nt + j + 1)); mat.append(a); tooth.append(h // 2); body.append(k in ("top", "coil", "bottom") and zone != "tooth")
    return X, np.array(cells, dtype=np.int64), np.array(mat), np.array(tooth), np.array(body), (rs * mm, Ro * mm)

class Slice:
    k_net = None
    def __init__(s, m, od_mm, q=1., sw=()):
        s.m, s.sw = m, set(sw); X, cells, mat, tooth, body, (s.rs, s.Ro) = grid(m, od_mm, q, s.sw); s.d = mesh.create_mesh(MPI.COMM_WORLD, cells, basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)), X)
        o = s.d.topology.original_cell_index; s.mat, s.tooth, body = mat[o], tooth[o], body[o]; D0 = fem.functionspace(s.d, ("DG", 0)); s.D0 = D0; s.W = fem.functionspace(s.d, ("Lagrange", 2)); one = fem.Function(D0); dx = ufl.dx(domain=s.d); s.dx = dx
        area = lambda mask: (one.x.array.__setitem__(slice(None), mask.astype(float)), fem.assemble_scalar(fem.form(one * dx)))[1]
        s.A_wind = area(s.mat == WIND) / 6; strands = m.get("turns") and m.get("strand_mm") and m["turns"] * m["strands"] * math.pi / 4 * m["strand_mm"] ** 2 * 1e-6
        slot_half = area(body) / 6; s.A_cu = m["fill"] * slot_half; s.f = s.A_cu / s.A_wind; s.info = dict(dofs=int(s.W.dofmap.index_map.size_global), cells=len(mat), winding_window_mm2=round(s.A_wind * 1e6, 3), slot_half_mm2=round(slot_half * 1e6, 3), copper_mm2=round(s.A_cu * 1e6, 3), copper_from_drawn_wires_mm2=round(strands * 1e6, 3) if strands else None, copper_share_inside_the_liner=round(s.f, 3))
        mix = lambda f_, ki, kc: ki * ((1 + f_) * kc + (1 - f_) * ki) / ((1 - f_) * kc + (1 + f_) * ki); kr = V["k_resin"] * V["filled"] / (2 - V["filled"]); en = min(s.A_wind - s.A_cu, s.A_cu * ((V["wire_over_enamel_mm"] / m.get("strand_mm", .511)) ** 2 - 1)); coated = mix(s.A_cu / (s.A_cu + en), V["k_enamel"], 390.)
        kw = s.k_net if "winding conducts as in the network" in s.sw else mix((s.A_cu + en) / s.A_wind, kr, coated)                                            # wire in its enamel, then coated wires in resin with holes: the same rule (Hashin and Shtrikman) three times
        tl = m["slot_liner_mm"]; kl = (tl + V["film_mm"]) / (tl / V["k_paper"] + V["film_mm"] / kr)
        full = lambda name: name not in s.sw; tau = 2 * math.pi / m["slots"]; rm = (m["stator_id_mm"] / 2 + m["tip_h_mm"] + m["stator_od_mm"] / 2 - m["yoke_t_mm"]) / 2; s.le = (m["tooth_w_mm"] + math.pi / 2 * (rm * tau - m["tooth_w_mm"]) / 2) * mm; s.L = m["stack_mm"] * mm; s.r = s.le / s.L if FOLD in s.sw else 0.   # end turn length: over the tooth and round two corners
        s.gap = s.A_wind - s.A_cu; s.en = en = min(s.gap, s.A_cu * ((V["wire_over_enamel_mm"] / m.get("strand_mm", .511)) ** 2 - 1)); counted = full("resin holds no heat")
        rcw = (1 + s.r) * (s.A_cu * V["rc_cu"] + counted * (en * 1.4e3 * 1.1e3 + (s.gap - en) * V["filled"] * V["rc_resin"])) / s.A_wind; s.rcw = rcw / (1 + s.r); rcl = V["rc_paper"] * full("liner holds no heat") + 1.; s.kw = kw
        kv = {IRON: V["k_iron"], LINER: kl, WIND: kw, MOUTH: V["k_air"], GLUE: V["k_glue"], WALL: V["k_wall"]}; cv = {IRON: V["rc_iron"], LINER: rcl, WIND: rcw, MOUTH: 1.2e3, GLUE: 1.4e6, WALL: V["rc_wall"]}
        if "nothing leaves the winding" in s.sw: kv[LINER] = 1e-6
        if "perfect iron and glue" in s.sw: kv[IRON] = kv[GLUE] = 1e4
        s.k, s.rc = fem.Function(D0), fem.Function(D0)
        for a in range(6): s.k.x.array[s.mat == a] = kv[a]; s.rc.x.array[s.mat == a] = cv[a]
        fd = s.d.topology.dim - 1; s.d.topology.create_connectivity(fd, fd + 1); r = lambda x: np.hypot(x[0], x[1]); inn = mesh.locate_entities_boundary(s.d, fd, lambda x: r(x) < s.rs * 1.0005); out = mesh.locate_entities_boundary(s.d, fd, lambda x: r(x) > s.Ro * .9995); s.out = out; s.fd = fd
        ent = np.r_[inn, out]; tag = np.r_[np.full(len(inn), 1, np.int32), np.full(len(out), 2, np.int32)]; o = np.argsort(ent); s.ds = ufl.Measure("ds", domain=s.d, subdomain_data=mesh.meshtags(s.d, fd, ent[o].astype(np.int32), tag[o]))
        dm = s.W.dofmap.list; s.wind_dofs = {k: np.unique(dm[(s.mat == WIND) & (s.tooth == k)]) for k in range(3)}
    def loads(s, J2):
        """J2 = mean square current density in bare copper (A2/m2) for the three teeth: heat at 0 C-extrapolated and its slope with temperature, per volume of winding."""
        q = fem.Function(s.D0)
        for k in range(3): q.x.array[(s.mat == WIND) & (s.tooth == k)] = V["rho20"] * J2[k] * s.f * (1 + s.r)
        return q
    def wires(s, M):
        """A turn runs through both sides of its coil, at the same depth: ties each point of the winding to its mirror image across the tooth by the copper of the two end turns."""
        dm, X = s.W.dofmap.list, s.W.tabulate_dof_coordinates(); r_, th = np.hypot(X[:, 0], X[:, 1]), np.arctan2(X[:, 1], X[:, 0]); tau = 2 * math.pi / s.m["slots"]; one, v = fem.Function(s.D0), ufl.TestFunction(s.W); g = 2 * 390. * s.f / ((s.le + s.L) * s.L)
        M.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
        for k in range(3):
            one.x.array[:] = ((s.mat == WIND) & (s.tooth == k)).astype(float); w = fem.assemble_vector(fem.form(one * v * s.dx)).array; i = s.wind_dofs[k]; key = lambda t: np.round(np.stack([r_[i] * 1e7, (t - (k + .5) * tau) * 1e6], 1)).astype(np.int64); a, b = key(th[i]), key((2 * k + 1) * tau - th[i]); oa, ob = np.lexsort(a.T), np.lexsort(b.T); assert np.abs(a[oa] - b[ob]).max() <= 2, "the two sides of a coil do not mirror"
            for x, y in zip(i[oa].astype(np.int32), i[ob].astype(np.int32)): z = g * w[x] ; M.setValue(x, x, z, PETSc.InsertMode.ADD); M.setValue(x, y, -z, PETSc.InsertMode.ADD)
        M.assemble()
    def solver(s, A, bcs=()):
        M = fp.assemble_matrix(fem.form(A), bcs=list(bcs)); M.assemble(); s.wires(M) if FOLD in s.sw and len(bcs) == 0 else None; k = PETSc.KSP().create(s.d.comm); k.setOperators(M); k.setType("preonly"); k.getPC().setType("lu"); return k, M
    def hold(s, J2, T0, limit, dt=.02, h_gap=None, T_mag=None, t_max=60., T_ring=None):
        """Seconds until the hottest point of the winding of tooth 0 reaches the limit. T0 = (winding, tooth, yoke, wall) start temperatures."""
        u, v = ufl.TrialFunction(s.W), ufl.TestFunction(s.W); T, Tm = fem.Function(s.W), fem.Function(s.W); q = s.loads(J2); a, dx = V["alpha"], s.dx; dt_ = fem.Constant(s.d, dt)
        dm = s.W.dofmap.list
        for mats, val in (((WALL, GLUE), T0[3]), ((IRON,), T0[1]), ((LINER, MOUTH), (T0[0] + T0[1]) / 2), ((WIND,), T0[0])): T.x.array[np.unique(dm[np.isin(s.mat, mats)])] = val
        h_ = h_gap or 0.; K = s.k * ufl.dot(ufl.grad(u), ufl.grad(v)) * dx - a * q * u * v * dx + h_ * u * v * s.ds(1); F = q * (1 - 20 * a) * v * dx + h_ * (T_mag or 0.) * v * s.ds(1)
        be, _m1 = s.solver(s.rc / dt_ * u * v * dx + K); bd, _m2 = s.solver(1.5 * s.rc / dt_ * u * v * dx + K); L1, L2 = fem.form(s.rc / dt_ * T * v * dx + F), fem.form(s.rc / dt_ * (2 * T - .5 * Tm) * v * dx + F)
        t, x, hot, path = 0., s.wind_dofs[0], [T0[0]], [(0., float(T0[0]))]; new = fem.Function(s.W); b = fp.create_vector(s.W)
        while t < t_max:
            L, ks = (L1, be) if t == 0 else (L2, bd)
            with b.localForm() as lo: lo.set(0)
            fp.assemble_vector(b, L); ks.solve(b, new.x.petsc_vec); Tm.x.array[:] = T.x.array; T.x.array[:] = new.x.array; t += dt; hot.append(float(T.x.array[x].max())); path.append((round(t, 4), hot[-1]))
            if hot[-1] >= limit: break
        s.T = T; f = (limit - hot[-2]) / (hot[-1] - hot[-2]); s.path = path; return (t - dt) + f * dt if hot[-1] >= limit else math.inf
    def steady(s, J2, q_iron, T_wall):
        """Even load, wall held at T_wall. Returns the temperature field; q_iron W/m3 = (tooth, yoke)."""
        u, v = ufl.TrialFunction(s.W), ufl.TestFunction(s.W); q = s.loads(J2); g = fem.Function(s.D0); cx = s.d.geometry.x; mid = np.hypot(*[cx[s.d.geometry.dofmap][:, :, i].mean(1) for i in (0, 1)]); yo = mid > (s.m["stator_od_mm"] / 2 - s.m["yoke_t_mm"]) * mm
        g.x.array[(s.mat == IRON) & ~yo] = q_iron[0]; g.x.array[(s.mat == IRON) & yo] = q_iron[1]; a = V["alpha"]
        bc = fem.dirichletbc(PETSc.ScalarType(T_wall), fem.locate_dofs_topological(s.W, s.fd, s.out), s.W); A = s.k * ufl.dot(ufl.grad(u), ufl.grad(v)) * s.dx - a * q * u * v * s.dx; L = fem.form(q * (1 - 20 * a) * v * s.dx + g * v * s.dx)
        ks, _m = s.solver(A, [bc]); b = fp.assemble_vector(L); fp.apply_lifting(b, [fem.form(A)], [[bc]]); bc.set(b.array_w); T = fem.Function(s.W); ks.solve(b, T.x.petsc_vec); return T, q, g

def main():
    t00 = time.time(); sys.path.insert(0, str(ROOT)); from knee import motion, thermal as net                  # the network, only to compare with, for the start temperatures and for the losses
    d = net.load(); f = HERE / "results.json"
    if not str(d["_from"].get("em", "")).startswith("knee.em"):                             # the field solver does not run in this environment: take build.py's solve of the same machine, never placeholder numbers
        b = json.loads(f.read_text()) if f.exists() else {}
        if (b.get("design"), b.get("version")) != (d.get("name"), d.get("version", 0)) or not str(b["inputs_from"].get("em", "")).startswith("knee.em"): sys.exit("no solved motor for this design: run analysis/thermal/build.py first")
        d["em"] = b["em"]
    if not str(d["_from"].get("gear", "")).startswith("knee.gear"): sys.exit("knee.gear did not answer: " + str(d["_from"].get("gear")))
    m, sp = d["motor"], json.loads((ROOT / "design/spec.json").read_text()); assert m["type"] == "in", "the slice is drawn for a rotor inside"
    ph = phases(m["slots"], m["poles"]); assert all((ph[k] == ph[k - 1]) != (ph[k] == ph[(k + 1) % len(ph)]) for k in range(len(ph))), "coils do not come in pairs: the mirror planes are wrong for this winding"
    c = net.columns([d]); g = net.geometry(c); Ta, lim, peak, od = sp["ambient_C"], sp["copper_limit_C"], sp["peak_torque_Nm"], sp["od_mm"]; say = lambda *a: print(f"[{time.time() - t00:4.0f} s]", *a, flush=True)
    low = net.lower_field_code(); V["filled"] = float(net.INPUTS["resin_filled"][0]); num = lambda x: float(np.ravel(x)[0]); h_gap = V["k_air"] / (m["gap_mm"] * mm); vol = num(g["m_slot"] + g["m_end"]) / 8960.; ratio = num(c["ratio"]); Pf, Pg = (float(v) for v in walk_loss(net, c, motion)[1:])
    HOLD = dict(epoxy=dict(resin={}, V={}), full=dict(resin=dict(resin_filled=.95), V=dict(filled=.95)), plain=dict(resin=net.PLAIN_EPOXY, V=dict(k_resin=.35, rc_resin=1150. * 1200.)))
    NAME = dict(epoxy=f"EP-2000, {100 * V['filled']:.0f} % filled", full="EP-2000, 95 % filled", plain=f"plain unfilled epoxy, {100 * V['filled']:.0f} % filled")
    class Case:
        """One machine on one torque factor and one resin: the network's start temperatures and answer, and the copper heat the slice gets."""
        def __init__(s, k=1., resin="epoxy", heat=True):
            th = dict(HOLD[resin]["resin"], **({} if heat else dict(resin_J_kgK=0., enamel_share=0.))); x = net.columns([dict(d, thermal=th)]); s.c = dict(x, kM20=x["kM20"] * k, sat_T=x["sat_T"] * k); s.S = net.run(s.c, motion.duty("bent"), Ta, 2., dt=4., record=5)["end"]; s.at = {n: float(s.S[i]) for n, i in net.IX.items()}; s.T0 = tuple(s.at[q] for q in ("slot", "teeth", "yoke", "housing")); s.Tm = s.at["rotor"]; s.fld = 1 / (1 + net.ALPHA_BR * (s.Tm - 20)) ** 2; s.resin = resin
        def P20(s, T=peak): return num(net.copper20(s.c, np.array([[T / ratio]]))) * s.fld
        def J2(s, T=peak): P = s.P20(T) / (V["rho20"] * vol); return 2 * P, .5 * P, .5 * P              # one phase at its peak makes 2/3 of the heat, the others 1/6 each
        def network(s, T=peak): return float(net.hold_time(s.c, T, s.S, Ta))
    Slice.k_net = num(net.winding_k(c)[0]); runs, dry, W = {}, ("resin holds no heat", "liner holds no heat"), (FOLD,)
    def go(name, z, sw=(), q=1., dt=.02, J=None, T=peak, **k):
        t1 = time.time(); old = dict(V); V.update(HOLD[z.resin]["V"])
        try: x = Slice(m, od, q, sw); t = x.hold(J or z.J2(T), dt=dt, **{**dict(T0=z.T0, limit=lim, h_gap=h_gap, T_mag=z.Tm), **k})
        finally: V.clear(); V.update(old)
        runs[name] = dict(s=round(t, 3), unknowns=x.info["dofs"], step_s=dt, wall_s=round(time.time() - t1, 1)); say(name, runs[name]); return x, t
    full = Case(); n_all = full.network(); say("network", round(n_all, 3))
    # ---- mesh, step, end turns
    A, flat = go("flat slice, coarse mesh", full); B, flat2 = go("flat slice, fine mesh", full, q=2.); _, flat3 = go("flat slice, half the time step", full, dt=.01); F, wound = go("with end turns, coarse mesh", full, W); _, wound2 = go("with end turns, finer mesh", full, W, q=1.4)
    # ---- the same without the resin's heat in either code
    cold = Case(heat=False); _, wound_dry = go("with end turns, resin and liner hold no heat", cold, W + dry); n_dry = cold.network()
    # ---- one thing at a time, from the slice with end turns
    one = {x: round(go("with end turns, " + x, full, W + (x,))[1] - wound, 2) for x in ("resin holds no heat", "liner holds no heat", "winding conducts as in the network", "perfect iron and glue")}
    one["no heat across the air gap"] = round(go("with end turns, no heat across the air gap", full, W, h_gap=0.)[1] - wound, 2); one["both sides of a coil on their own, no end turns (the flat slice)"] = round(flat - wound, 2)
    # ---- checks: a winding that loses nothing has a closed form; a second torque
    z, tight = go("nothing leaves the winding", full, ("nothing leaves the winding",)); a = V["alpha"]; closed = z.rcw / (a * V["rho20"] * full.J2()[0] * z.f) * math.log((1 + a * (lim - 20)) / (1 + a * (full.T0[0] - 20)))
    _, w100 = go("100 N·m, with end turns", full, W, T=100.); n100 = full.network(100.)
    # ---- the printed torque: the lower of two field codes, every resin
    table = {}
    for r_ in HOLD: z = Case(low, r_); table[r_] = dict(resin=NAME[r_], slice_s=round(go(f"lower field code, with end turns, {NAME[r_]}", z, W)[1], 2), network_s=round(z.network(), 2), start_C=round(z.at["hot"], 1))
    zl, zd = Case(low), Case(low, heat=False); s_dry = go("lower field code, with end turns, resin and liner hold no heat", zd, W + dry)[1]
    # ---- own outside film, own ampere-turns
    iron = num(g["m_teeth"] + g["m_yoke"]) / 7650. / .95; board = float(net.INPUTS["board_W"][0]); G_out, film = outside(sp, motion.duty("bent")["v_air"])
    def walk(T_wall, Pc): T = F.steady((Pc / (V["rho20"] * vol),) * 3, (.9 * Pf / iron,) * 2, T_wall)[0].x.array[F.wind_dofs[0]]; return float(T.max()), float(T.mean())
    def settle(z):
        hot, Pc = Ta + 15., float(walk_loss(net, z.c, motion)[0]) * z.fld
        for _ in range(12): tot = Pc * (1 + a * (hot - 20)) * (1 + num(z.c["R_phase_fet_frac"])) + Pf + Pg + board; Tw = float(Ta + tot / G_out); hot, mean = walk(Tw, Pc)
        return hot, mean, Tw, tot, walk(z.T0[3], Pc)[0] - z.T0[3]
    hot, mean, Tw, tot, rise = settle(zl); own = dict(walk_two_hours=dict(hottest_C=round(hot, 1), wall_C=round(Tw, 1), network_hottest_C=round(zl.at["hot"], 1), network_wall_C=round(zl.T0[3], 1), rise_over_wall_K=dict(slice=round(rise, 2), network=round(zl.at["hot"] - zl.T0[3], 2)), heat_W=round(tot, 2), outside_W_per_K=round(float(G_out), 3), film=film, note="settled state on the lower field code, losses from the network's loss functions, own film outside; gears, rotor and board are not in the slice, their heat is only added at the wall")); f2 = ROOT / "analysis/second/final2d_check.json"
    if f2.exists():
        r_ = json.loads(f2.read_text())["rows"]; x, y = [0.] + [q["ampere_turns"] for q in r_], [0.] + [q["second_2d_Nm"] for q in r_]; warm = (1 + net.ALPHA_BR * (zl.Tm - 20)) / (1 + net.ALPHA_BR * 60); NI = float(np.interp(peak / ratio / warm, y, x)); J = NI / A.A_cu; sh = Tw - zl.T0[3]
        own.update(still_s=round(go("own ampere-turns and own start temperature, with end turns", zl, W, J=(J * J, J * J / 4, J * J / 4), T0=(mean, zl.T0[1] + sh, zl.T0[2] + sh, Tw), T_mag=zl.Tm + sh)[1], 2), ampere_turns=round(NI, 1), peak_A_per_mm2=round(J * 1e-6, 1), note="ampere-turns read between the second field code's two solved points (analysis/second/final2d_check.json), magnets brought from 80 C to walking temperature at 0.11 % per K, plain two-dimensional: nothing for the longer magnets, nothing for the ends")
    R = lambda x: round(float(x), 2); pct = lambda x, y: round(100 * (x / y - 1), 1); long = 2 * m["slots"] * (F.L + F.le) * 1e6; T = table["epoxy"]
    why = f"Both codes count the heat that copper, enamel and epoxy take up, and they differ by {abs(pct(T['slice_s'], T['network_s'])):.0f} %, the {'slice' if T['slice_s'] > T['network_s'] else 'network'} being the longer. With the epoxy's heat left out of both, the hold drops to {s_dry:.1f} s in the slice and {zd.network():.1f} s in the network, so that heat is what the long hold rests on."
    out = dict(still_s=T["slice_s"], still_s_same_footing=T["slice_s"], network_s=T["network_s"], still_s_epoxy_heat_left_out=R(s_dry), network_s_epoxy_heat_left_out=R(zd.network()), walk_rise_K=round(hot - Ta, 1), network_walk_rise_K=round(zl.at["hot"] - Ta, 1), why=why, torque_factor=round(low, 4),
        keys=f"140 N·m dead still from the G1's walk to {lim} C at the hottest copper, on the lower of the two field codes ({low:.3f} of our torque from the same current), {NAME['epoxy']}, slice with end turns. The network counts the epoxy's heat too, so still_s and still_s_same_footing are the same number. walk_rise_K: hottest copper over the air after two hours of that walk.",
        by_resin=table, what=__doc__.strip().split("\n")[0], kind="computed: analysis/thermal/slice.py (dolfinx " + dolfinx.__version__ + ", quadratic elements, own mesh)", design=f"{d.get('name')} v{d.get('version', 0)}",
        our_own_field_code=dict(network_s=R(n_all), slice_flat_s=R(flat2), slice_with_end_turns_s=R(wound2), gap_pct=pct(wound2, n_all), epoxy_heat_left_out=dict(network_s=R(n_dry), slice_s=R(wound_dry), gap_pct=pct(wound_dry, n_dry)), at_100_Nm=dict(network_s=R(n100), slice_s=R(w100), gap_pct=pct(w100, n100))),
        one_at_a_time_s=dict(one, note="seconds the hold changes when one thing is switched in the slice with end turns, on our own field code"),
        end_turns=dict(what="A flat slice has none. They carry a third of the copper with the same current density and lose almost nothing, and they join the two sides of a coil. Here every point of the winding gets its share of end turn (heat and heat capacity) and is tied to its mirror point across the tooth through the copper of the two end turns.", why="In the slot shared by two hot coils the middle has no cooler neighbour; the other side of the same coil has one. Copper evens that out in about half a second, a flat slice cannot.", still_left_out="heat from the end turns to the air and to the housing, and the difference along a wire"),
        resin=dict(space_between_wires_cm3=R(F.gap * long), enamel_fills_cm3=R(F.en * long), epoxy_between_the_wires_g=round(2.73 * V["filled"] * (F.gap - F.en) * long, 1), winding_conducts_W_mK=dict(slice=round(F.kw, 2), network=R(num(net.winding_k(full.c)[0]))), measured_elsewhere_W_mK=dict(value=[1.56, 1.63, 2.04], kind="published", source="impregnated windings of enamelled round wire, 60 % packed, doi 10.1049/joe.2018.8198, table 3"), says="Resin in the slot mouths and on the outside of the end turns is counted in neither code. The grain size of the filler is not on its sheet; if it does not pass between the wires, the plain epoxy line holds."),
        own_loads=own, checks=dict(mesh_pct=[pct(flat2, flat), pct(wound2, wound)], time_step_pct=pct(flat3, flat), nothing_leaves_the_winding=dict(slice_s=R(tight), closed_form_s=R(closed))), runs=runs,
        size=dict(coarse=A.info, fine=B.info), start_C=dict(zip(("winding", "teeth", "yoke", "wall"), map(R, zl.T0))), inputs={k: dict(value=v[0], unit=v[1], kind=v[2], source=v[3]) for k, v in P.items()}, seconds=round(time.time() - t00))
    (HERE / "slice.json").write_text(json.dumps(out, indent=1, ensure_ascii=False)); say(json.dumps({k: v for k, v in out.items() if k not in ("runs", "inputs", "size", "end_turns")}, ensure_ascii=False))

def walk_loss(net, c, motion):
    """Mean copper (20 C), iron and gear loss over the walk."""
    w = motion.duty("bent"); tau, wj, acc = (np.asarray(w[k], float) for k in ("torque_Nm", "speed_rad_s", "acc_rad_s2")); Tm, wm, pg = net.joint_to_loss(c, tau, wj, acc); return net.copper20(c, Tm).mean(), net.iron(c, wm).mean(), pg.mean()
def outside(sp, v):
    """Heat off the case and the thigh tube per kelvin, W/K. Film after Churchill and Bernstein (1977) for a cylinder across the wind, radiation at 35 C, thigh as a fin."""
    k, nu, Pr = .0265, 1.63e-5, .71; ray = .85 * 5.67e-8 * 4 * 303.**3
    def h(D): Re = v * D / nu; return k / D * (.3 + .62 * Re**.5 * Pr**(1 / 3) / (1 + (.4 / Pr)**(2 / 3))**.25 * (1 + (Re / 282000)**.625)**.8) + ray
    D, H = sp["od_mm"] * mm, sp["length_mm"] * mm; case = h(D) * (math.pi * D * H * .85 + .8 * math.pi / 4 * D * D); per, wall = .2, 2e-3; kA = 167. * per * wall; m_ = math.sqrt(h(.05) * per / kA); fin = kA * m_ * math.tanh(m_ * .33); way = .35 * H / (167. * math.pi * (D - 1.4e-3) * 1.375e-3) + 1 / (3000. * 1.2e-3)
    return case + 1 / (1 / fin + way), dict(case_W_per_m2K=round(h(D), 1), case_W_per_K=round(case, 3), thigh_W_per_K=round(1 / (1 / fin + way), 3), kind="computed, Churchill and Bernstein 1977, sizes as in the network, barrel wall as drawn (1.4 mm)")

if __name__ == "__main__": main()
