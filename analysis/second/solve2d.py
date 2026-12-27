"""2-D nonlinear magnetostatics for any slot/pole surface-magnet motor. NGSolve, own mesh, own curves.
python solve2d.py motor.json --iq A --id A --magnet_C T --positions N --out out.json   (add --quick for that point only)"""
import argparse, json, math, sys, time
from multiprocessing import get_context
import numpy as np
from motorlib import *

def build(m, th, h=1.0, refine=0):
    """Mesh one periodic sector with the rotor already turned to th. Every position gets a fresh conforming mesh."""
    from netgen.geom2d import SplineGeometry
    from ngsolve import Mesh
    full = m.nsec == 1; Th = m.Th; sg = m.sg
    g = abs(m.Rsg-m.Rm); lay = [m.Rm+sg*g*f for f in (0, 1/3, 2/3, 1)]
    Rin = m.Rrb*(.45 if m.inr else 1.6); Rout = m.Rsb*(1.25 if m.inr else .5)
    half = m.arc*m.taup/2
    def between(r, a, b): return min(a, b) < r < max(a, b)
    def pole(a):
        j = round((a-th)/m.taup); return (j % m.P if full else j) if abs(a-th-j*m.taup) < half else None   # whole machine: one name per magnet
    def region(r, a):
        if not full and not (0 < a < Th): return None
        if between(r, Rin, m.Rrb) or between(r, m.Rsb, Rout): return 'far'
        if between(r, m.Rrb, m.Rmb): return 'rotor'
        if between(r, m.Rmb, m.Rm):
            j = pole(a); return 'mgap' if j is None else f'mag{j}'
        for i in range(3):
            if between(r, lay[i], lay[i+1]): return f'gap{i}'
        k = int(a//m.taus); u = a-(k+.5)*m.taus; edge = m.taus/2-abs(u)       # edge: angle from the slot centre
        if between(r, m.Rsg, m.Rt): return 'open' if r*math.sin(edge) < m.bo/2 else 'tip'
        if between(r, m.Rt, m.Ry):
            return 'tooth' if abs(r*math.sin(u)) < m.w/2 else f'c{k % m.Q}{"m" if u < 0 else "p"}'
        if between(r, m.Ry, m.Rsb): return 'yoke'
    size = dict(far=4e-3, rotor=.6e-3, mgap=.4e-3, open=.35e-3, tip=.5e-3, tooth=.9e-3, yoke=.7e-3)
    def hsize(n): return h*(g/3*1.25 if n[:3] == 'gap' else .55e-3 if n[:3] == 'mag' else 1.2e-3 if n[0] == 'c' else size[n])
    geo = SplineGeometry(); pts, segs, names, seen = {}, {}, {}, set()
    def P(r, a):
        if full: a = a % (2*math.pi); a = 0 if abs(a-2*math.pi) < 1e-9 else a
        k = (round(r, 9), round(a, 8))
        if k not in pts: pts[k] = geo.AppendPoint(r*math.cos(a), r*math.sin(a))
        return pts[k]
    def dom(r, a):
        if full: a %= 2*math.pi
        n = region(r, a)
        if n is None: return 0
        return names.setdefault(n, len(names)+1)
    def arcseg(r, a0, a1, bc=''):
        if a1-a0 < 1e-9: return
        n = max(1, math.ceil((a1-a0)/math.radians(12)))
        for i in range(n):
            a, b = a0+(a1-a0)*i/n, a0+(a1-a0)*(i+1)/n; c, e = (a+b)/2, 1e-7
            geo.Append(['spline3', P(r, a), geo.AppendPoint(r/math.cos((b-a)/2)*math.cos(c), r/math.cos((b-a)/2)*math.sin(c)), P(r, b)],
                       leftdomain=dom(r-e, c), rightdomain=dom(r+e, c), bc=bc or 'i')
    def line(r0, a0, r1, a1, bc='i', copy=None):
        p0, p1 = P(r0, a0), P(r1, a1)
        if (p0, p1) in seen: return
        seen.add((p0, p1)); rc = (r0+r1)/2; x = (r0*math.cos(a0)+r1*math.cos(a1))/2; y = (r0*math.sin(a0)+r1*math.sin(a1))/2
        rc, ac = math.hypot(x, y), math.atan2(y, x)
        if ac < -1e-6: ac += 2*math.pi
        out = 1 if r1 > r0 else -1
        kw = dict(leftdomain=dom(rc, ac+out*1e-6), rightdomain=dom(rc, ac-out*1e-6), bc=bc)
        if copy is not None: kw['copy'] = copy
        return geo.Append(['line', p0, p1], **kw)
    cuts = {0., Th}
    jm = math.ceil(Th/m.taup)+2
    for j in range(-jm, jm+1):
        for e in (-half, half):
            a = th+j*m.taup+e
            if full: a %= 2*math.pi
            if 2e-5 < a < Th-2e-5: cuts.add(a)
    cuts = sorted(cuts)
    cuts = [a for i, a in enumerate(cuts) if i == 0 or a-cuts[i-1] > 1e-7]
    def ring(r, c, bc=''):
        for a, b in zip(c[:-1], c[1:]): arcseg(r, a, b, bc)
    ends = [0., Th]
    for r in (Rin, Rout): ring(r, ends, 'outer')
    for r in (m.Rrb, m.Rsb, lay[1], lay[2]): ring(r, ends)
    for r in (m.Rmb, m.Rm): ring(r, cuts)
    beta = [k*m.taus for k in range(m.Ns+1)]
    do, dt = math.asin(m.bo/2/m.Rsg), math.asin(m.bo/2/m.Rt); et, ey = math.asin(m.w/2/m.Rt), math.asin(m.w/2/m.Ry)
    for r, xs in ((m.Rsg, (do,)), (m.Rt, (dt, m.taus/2-et)), (m.Ry, (m.taus/2-ey,))):
        c = set(beta)
        for b in beta[:-1]: c |= {b+x for x in xs} | {b+m.taus-x for x in xs}
        ring(r, sorted(c))
    for b in beta[:-1]:
        line(m.Rsg, b+do, m.Rt, b+dt); line(m.Rsg, b+m.taus-do, m.Rt, b+m.taus-dt)
        t = b+m.taus/2
        line(m.Rt, t-et, m.Ry, t-ey); line(m.Rt, t+et, m.Ry, t+ey)
    for b in beta[1:-1]: line(m.Rsg, b, m.Rt, b); line(m.Rt, b, m.Ry, b)
    for a in cuts[1:-1]: line(m.Rmb, a, m.Rm, a)
    radii = sorted([Rin, m.Rrb, m.Rmb, *lay, m.Rt, m.Ry, m.Rsb, Rout])
    if full:
        for r0, r1 in ((m.Rsg, m.Rt), (m.Rt, m.Ry)): line(min(r0, r1), 0, max(r0, r1), 0)
    else:
        for r0, r1 in zip(radii[:-1], radii[1:]):
            c = line(r0, 0, r1, 0, 'per'); line(r0, Th, r1, Th, 'per', copy=c)
    for n, i in names.items(): geo.SetMaterial(i, n); geo.SetDomainMaxH(i, hsize(n))
    mesh = Mesh(geo.GenerateMesh(maxh=4e-3*max(1, h), grading=.25))
    for _ in range(refine): mesh.Refine()
    mesh.Curve(3)
    return mesh, dict(lay=lay, npairs=0 if full else len(radii)-1)

_cur = {}
def spline_energy(name, kf):
    from ngsolve import BSpline
    if (name, kf) not in _cur:
        b, h = bh_fine(name, kf); _cur[name, kf] = BSpline(2, [0]+list(b), list(h)).Integrate()
    return _cur[name, kf]

def solve(m, th, idq, T, h=1.0, order=3, want=(), refine=0):
    """One static solution. th: angle of pole 0's centre. Returns lengthwise totals for the whole machine."""
    import ngsolve as ng
    ng.ngsglobals.msg_level = 0
    mesh, info = build(m, th, h, refine); mag = magnet(T); I = m.currents(idq, th)
    V0 = ng.H1(mesh, order=order, dirichlet='outer')
    V = V0 if m.nsec == 1 else ng.Periodic(V0, phase=[-1.]*info['npairs']) if m.anti else ng.Periodic(V0)
    A = ng.GridFunction(V)
    nm = mesh.GetMaterials(); x, y = ng.x, ng.y
    Bvec = lambda w: ng.CF((ng.grad(w)[1], -ng.grad(w)[0]))
    magn = [n for n in dict.fromkeys(nm) if n[:3] == 'mag']
    def md(n):
        j = int(n[3:]); a = th+j*m.taup; s = (-1)**(j % 2); return s*math.cos(a), s*math.sin(a)
    Mx = mesh.MaterialCF({n: md(n)[0] for n in magn}, default=0); My = mesh.MaterialCF({n: md(n)[1] for n in magn}, default=0)
    M = ng.CF((Mx, My))
    area = {}; Jz, wind = {}, {}
    for n in dict.fromkeys(nm):
        if n[0] == 'c' and n[1].isdigit():
            k = int(n[1:-1]); area[n] = ng.Integrate(ng.CF(1), mesh, definedon=mesh.Materials(n))
            # A coil of positive sense links flux pointing radially outward: current goes in at one side, out at the other.
            s = m.sign[k]*(1 if n[-1] == 'm' else -1)*-1
            wind[n] = (m.phase[k], s*m.N/area[n]); Jz[n] = wind[n][1]*I[m.phase[k]]/m.pp
    J = mesh.MaterialCF(Jz, default=0)
    wl, wr = spline_energy('NO20', m.kf), spline_energy(m.steel, 1.0)
    nu0 = 1/MU0; numag = nu0/mag['mur']
    lam = mesh.Materials('tooth|tip|yoke'); rot = mesh.Materials('rotor'); mg = mesh.Materials('mag.*')
    air = mesh.Materials('far|mgap|gap.*|open|c.*')
    dummy = lambda uv, reg: ng.SymbolicBFI(0*uv, definedon=reg, intrule=ng.IntegrationRule(ng.TRIG, 0))   # same sparsity for both matrices
    hist = []
    def newton(V, A, tol):
        """Damped Newton on the energy. Linear regions are assembled once; only the steel is reassembled."""
        u, v = V.TnT(); B, Bv = Bvec(u), Bvec(v); Bn = ng.sqrt(B*B+1e-14)
        lin = ng.BilinearForm(V, symmetric=True); lin += nu0*B*Bv*ng.dx(definedon=air); lin += numag*B*Bv*ng.dx(definedon=mg); lin += dummy(u*v, lam+rot); lin.Assemble()
        f = ng.LinearForm(V); f += J*v*ng.dx(definedon=mesh.Materials('c.*')); f += numag*mag['Br']*M*Bv*ng.dx(definedon=mg); f.Assemble()
        a = ng.BilinearForm(V, symmetric=True)
        a += ng.SymbolicEnergy(wl(Bn), definedon=lam); a += ng.SymbolicEnergy(wr(Bn), definedon=rot); a += dummy(u*v, air+mg)
        r, w, t, q = (A.vec.CreateVector() for _ in range(4)); ip = ng.InnerProduct
        def energy(z): q.data = lin.mat*z; return a.Energy(z)+.5*ip(q, z)-ip(f.vec, z)
        E = energy(A.vec); hist.clear()
        for it in range(60):
            a.Apply(A.vec, r); r.data += lin.mat*A.vec-f.vec; a.AssembleLinearization(A.vec)
            a.mat.AsVector().data += lin.mat.AsVector()
            w.data = a.mat.Inverse(V.FreeDofs(), inverse=INV)*r; dec = abs(ip(w, r)); s = 1.
            while s > 1e-4:
                t.data = A.vec-s*w; E2 = energy(t)
                if E2 <= E+1e-12*abs(E): break
                s /= 2
            A.vec.data = t; E = E2; hist.append((s, dec/abs(E)))
            if s == 1 and dec < tol*abs(E): return it+1, E
        print('Newton did not reach tolerance', dec/abs(E), file=sys.stderr); return it+1, E
    lowV = lambda: ng.H1(mesh, order=1, dirichlet='outer')
    V1 = lowV() if m.nsec == 1 else ng.Periodic(lowV(), phase=[-1.]*info['npairs']) if m.anti else ng.Periodic(lowV())
    A1 = ng.GridFunction(V1); it1, _ = newton(V1, A1, 1e-7); A.vec[:] = 0; A.vec[0:mesh.nv] = A1.vec   # vertex functions are shared by both spaces
    it, E = newton(V, A, 1e-9); E += ng.Integrate(numag/2*mag['Br']**2, mesh, definedon=mg)
    BA = Bvec(A)
    if want == 'raw': return mesh, BA
    ns, L = m.nsec, m.L; out = dict(th=th, dofs=V.ndof, newton=[it1, it], hist=list(hist), energy2d=E*ns)
    lamf = np.zeros(3)
    for n, (f, c) in wind.items(): lamf[f] += c*ng.Integrate(A, mesh, definedon=mesh.Materials(n))*L*ns/m.pp
    out['lam'] = lamf.tolist(); out['lam_dq'] = [float(q) for q in m.dq(lamf, th)]; out['I'] = I.tolist()
    out['coenergy'] = -E*ns*L                        # up to a constant: at fixed current and Br, the functional is minus the coenergy
    rr = ng.sqrt(x*x+y*y); br = (BA[0]*x+BA[1]*y)/rr; bt = (-BA[0]*y+BA[1]*x)/rr
    ark = ng.Integrate(rr*br*bt, mesh, definedon=mesh.Materials('gap1'), order=2*order+2)*ns*L/(MU0*abs(info['lay'][2]-info['lay'][1]))
    rg = (info['lay'][1]+info['lay'][2])/2; nt = 720*max(1, round(m.Ns)); nt = min(nt, 7200)
    ta = (np.arange(nt)+.5)/nt*m.Th; pt = mesh(rg*np.cos(ta), rg*np.sin(ta)); Br_, Bt_ = br(pt).ravel(), bt(pt).ravel()
    mx = rg**2*L/MU0*np.mean(Br_*Bt_)*2*math.pi
    # Stress acts on the body the normal points out of: inner body for the in-runner rotor, outer body otherwise.
    out['T_maxwell'], out['T_arkkio'] = (float(m.sg*q) for q in (mx, ark))
    # gap field harmonics over one pole pair of the sector (space order in mechanical terms)
    out['gapB1'] = float(2*abs(np.mean(Br_*np.exp(-1j*m.p*ta))))
    if 'wave' in want: out['wave'] = [ta[::4].tolist(), Br_[::4].tolist(), Bt_[::4].tolist()]
    ir = ng.IntegrationRule(ng.TRIG, 4)
    def pts(reg): return mesh.MapToAllElements({ng.TRIG: ir, ng.QUAD: ng.IntegrationRule(ng.QUAD, 4)}, reg)
    BnA = ng.sqrt(BA*BA)
    def wgt(reg):
        q = np.array(ir.weights); el = np.array(ng.Integrate(ng.CF(1), mesh, element_wise=True, definedon=reg)); 
        ids = [e.nr for e in reg.Elements()] if hasattr(reg, 'Elements') else np.nonzero(el)[0]
        return np.repeat(el[ids], len(q))*np.tile(q/q.sum(), len(ids))
    def pct(vals, wt, q):
        o = np.argsort(vals); c = np.cumsum(wt[o]); return float(vals[o][min(np.searchsorted(c, q*c[-1]), len(o)-1)])
    for n in ('tooth', 'yoke', 'rotor'):
        reg = mesh.Materials(n); val = BnA(pts(reg)).ravel(); wt = wgt(reg); out['B99_'+n] = pct(val, wt, .99)
    # mean flux density across the middle of each tooth, and across the yoke behind each slot
    rm, tt = (m.Rt+m.Ry)/2, []
    for k in range(m.Ns):
        s_ = np.linspace(-.5, .5, 21)[1:-1]*m.w; c = (k+.5)*m.taus; rc = rm*math.cos(math.asin(m.w/2/rm))
        X = rc*math.cos(c)-s_*math.sin(c); Y = rc*math.sin(c)+s_*math.cos(c); P = mesh(X, Y)
        tt.append(abs(np.mean(BA[0](P).ravel()*math.cos(c)+BA[1](P).ravel()*math.sin(c))))
    out['B_tooth_mean'] = float(max(tt)); yy = []
    for k in range(m.Ns):
        a_ = (k+.02)*m.taus if k == 0 else k*m.taus; R = np.linspace(m.Ry, m.Rsb, 21)[1:-1]
        P = mesh(R*math.cos(a_), R*math.sin(a_)); yy.append(abs(np.mean(bt(P).ravel())))
    out['B_yoke_mean'] = float(max(yy))
    if 'demag' in want:
        bm = BA*M; val = bm(pts(mg)).ravel(); wt = wgt(mg)
        out['Bm_min'] = float(val.min()); out['Bm_p1'] = pct(val, wt, .01); out['Bm_p5'] = pct(val, wt, .05)
        for kn in want['demag'] if isinstance(want, dict) else []: out.setdefault('frac_below', []).append(float(wt[val < kn].sum()/wt.sum()))
        # inset value: 0.1 mm away from every magnet surface, free of the logarithmic corner field
        X, Y = [], []; hf = m.arc*m.taup/2; ins = 1e-4; lo, hi = sorted((m.Rm, m.Rmb))
        for n in magn:
            ac = th+int(n[3:])*m.taup
            for R in np.linspace(lo+ins, hi-ins, 12):
                aa = ac+np.linspace(-hf+ins/R, hf-ins/R, 60); aa = aa[(aa > 1e-5) & (aa < m.Th-1e-5)] if ns > 1 else aa
                X += list(R*np.cos(aa)); Y += list(R*np.sin(aa))
        out['Bm_inset'] = float(np.min(bm(mesh(np.array(X), np.array(Y)))))
    return out

INV = 'sparsecholesky'
def job(a):
    import ngsolve as ng
    m, kw = a; ng.SetNumThreads(1); t = time.time(); r = solve(Motor(m), **kw); r['sec'] = time.time()-t; return r
def run(mjson, jobs, procs=4):
    if len(jobs) == 1: return [job((mjson, jobs[0]))]
    with get_context('spawn').Pool(min(procs, len(jobs))) as P: return P.map(job, [(mjson, j) for j in jobs], chunksize=1)

def theta0(m): return m.phi[0]/m.p            # pole 0 on phase A's axis
def positions(m, n): return [theta0(m)+(i+.5)/n*math.pi/3/m.p for i in range(n)]

def emf(m, rows):
    """Phase flux linkage over a whole period, stitched from three phases over one electrical sixth."""
    n = len(rows); e, l = [], []
    for r in rows:
        for f in range(3):
            ang = (m.p*r['th']-m.phi[f]) % (2*math.pi); e += [ang, (ang+math.pi) % (2*math.pi)]; l += [r['lam'][f], -r['lam'][f]]
    e, l = np.array(e), np.array(l); o = np.argsort(e); e, l = e[o], l[o]
    H = [k for k in range(1, 2*n+2, 2) if k < 3*n]; X = np.concatenate([[np.cos(k*e) for k in H], [np.sin(k*e) for k in H]]).T
    c = np.linalg.lstsq(X, l, rcond=None)[0]; am = np.hypot(c[:len(H)], c[len(H):])
    g = np.linspace(0, 2*math.pi, 721); em = sum(m.p*k*(c[i]*np.sin(k*g)-c[len(H)+i]*np.cos(k*g)) for i, k in enumerate(H))
    return dict(lambda1_Wb=float(am[0]), ke_fund=float(m.p*am[0]), ke_wave_peak=float(np.max(np.abs(em))),
                emf_harmonics_pct={str(k): round(float(100*k*am[i]/am[0]), 3) for i, k in enumerate(H[:6])})

def tstats(rows):
    q = {}
    for k in ('T_maxwell', 'T_arkkio'):
        t = np.array([r[k] for r in rows]); q[k] = dict(mean=float(t.mean()), pkpk=float(np.ptp(t)))
    return q

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('motor'); ap.add_argument('--iq', type=float); ap.add_argument('--id', type=float, default=0.)
    ap.add_argument('--magnet_C', type=float, default=20.); ap.add_argument('--positions', type=int, default=12)
    ap.add_argument('--h', type=float, default=2.); ap.add_argument('--order', type=int, default=3); ap.add_argument('--procs', type=int, default=4)
    ap.add_argument('--quick', action='store_true'); ap.add_argument('--out', default='out.json'); a = ap.parse_args()
    t0 = time.time(); m = Motor(a.motor); mj = json.load(open(a.motor)); Ipk = m.peak_current(90.)
    iq = Ipk if a.iq is None else a.iq; base = dict(h=a.h, order=a.order); pos = positions(m, a.positions)
    J = lambda i, idq, T, th, **k: dict(th=th, idq=idq, T=T, **base, **k)
    jobs, tag = [], []
    def add(name, th, idq, T, want=()): jobs.append(dict(th=th, idq=idq, T=T, want=want, **base)); tag.append(name)
    for i, th in enumerate(pos): add('point', th, (a.id, iq), a.magnet_C, ('wave',) if i == 0 else ())
    dth = .1*math.pi/3/m.p/ a.positions                      # virtual work step, centred on one position
    for s in (-1, 1): add('vw', pos[0]+s*dth*5, (m.dq(m.currents((a.id, iq), pos[0]), pos[0]+s*dth*5)), a.magnet_C)
    if not a.quick:
        for i, th in enumerate(pos): add('noload', th, (0., 0.), 20., ('wave',) if i == 0 else ())
        for th in pos[::max(1, a.positions//3)][:3]: add('noload80', th, (0., 0.), 80.)
        js = [10, 20, 30, 45, 60, 75, 90]
        for T in (20., 80.):
            for j in js:
                for th in pos[::max(1, a.positions//3)][:3]: add(f'sweep{T:.0f}_{j}', th, (0., m.peak_current(j)), T)
        kn = [magnet(T)['Bknee'] for T in (80., 120.)]
        for T in (80., 120.):
            for i, th in enumerate(pos[::max(1, a.positions//6)][:6]): add(f'demag{T:.0f}', th, (0., Ipk), T, {'demag': [magnet(T)['Bknee']]})
        for j in (30, 45, 60, 75):
            for th in pos[::max(1, a.positions//3)][:3]: add(f'dm{j}', th, (0., m.peak_current(j)), 120., {'demag': [magnet(120.)['Bknee']]})
        d = .02*Ipk
        add('Ld', pos[0], (d, 0.), 20.); add('Lq', pos[0], (0., d), 20.)
    print(len(jobs), 'solves', flush=True); res = run(mj, jobs, a.procs); by = {}
    for n, r in zip(tag, res): by.setdefault(n, []).append(r)
    A = m.Aslot*1e6
    def dens(i): return dict(I_pk_A=i, slot_Jpk_A_mm2=2*m.N*i/m.pp/A, copper_Jpk_A_mm2=2*m.N*i/m.pp/A/m.fill, copper_Jrms_A_mm2=2*m.N*i/m.pp/A/m.fill/math.sqrt(2))
    o = dict(motor=m.d, args=vars(a), sector=dict(copies=m.nsec, slots=m.Ns, antiperiodic=m.anti), kw=m.kw, back_iron=m.steel,
             slot_area_mm2=A, conductor_area_mm2=m.Acond*1e6, mean_turn_mm=m.mlt*1e3, R_phase_20C_ohm=m.R20,
             dofs=int(np.mean([r['dofs'] for r in res])), solves=len(jobs))
    pt = by['point']; dW = (by['vw'][1]['coenergy']-by['vw'][0]['coenergy'])/(10*dth)
    lam = np.mean([r['lam_dq'] for r in pt], 0); Tm = np.mean([r['T_arkkio'] for r in pt])
    o['point'] = dict(id=a.id, iq=iq, magnet_C=a.magnet_C, **dens(math.hypot(a.id, iq)), torque=tstats(pt), torque_from_flux=float(1.5*m.p*(lam[0]*iq-lam[1]*a.id)),
        lam_dq=lam.tolist(), kT_per_Apk=float(Tm/iq) if iq else None, virtual_work=dict(at_first_position=dW, arkkio_there=pt[0]['T_arkkio'], maxwell_there=pt[0]['T_maxwell']),
        T_wave=[[r['th'], r['T_maxwell'], r['T_arkkio']] for r in pt], B_tooth_mean=max(r['B_tooth_mean'] for r in pt), B_yoke_mean=max(r['B_yoke_mean'] for r in pt),
        B99={k: max(r['B99_'+k] for r in pt) for k in ('tooth', 'yoke', 'rotor')})
    if not a.quick:
        nl = by['noload']; e = emf(m, nl); w = nl[0]['wave']; e80 = emf(m, by['noload80'])
        o['no_load_20C'] = dict(gap_B1_T=float(np.mean([r['gapB1'] for r in nl])), gap_B_max_T=float(np.max(np.abs(w[1]))), **e, kT_from_emf_per_Apk=1.5*e['ke_fund'],
            cogging_pkpk_Nm=tstats(nl), cogging_wave=[[r['th'], r['T_maxwell'], r['T_arkkio']] for r in nl],
            B_tooth_mean=max(r['B_tooth_mean'] for r in nl), B_yoke_mean=max(r['B_yoke_mean'] for r in nl), B99={k: max(r['B99_'+k] for r in nl) for k in ('tooth', 'yoke', 'rotor')}, gap_wave=w)
        o['no_load_80C'] = dict(ke_fund=e80['ke_fund'])
        for T in (20, 80):
            o[f'torque_curve_{T}C'] = [dict(**dens(m.peak_current(j)), T_maxwell=tstats(by[f'sweep{T}_{j}'])['T_maxwell']['mean'], T_arkkio=tstats(by[f'sweep{T}_{j}'])['T_arkkio']['mean'],
                lam_dq=np.mean([r['lam_dq'] for r in by[f'sweep{T}_{j}']], 0).tolist(), B_tooth_mean=max(r['B_tooth_mean'] for r in by[f'sweep{T}_{j}'])) for j in js]
        kt = o['torque_curve_20C'][0]['T_arkkio']/m.peak_current(js[0])
        o['kT_20C_low_current'] = kt; o['kM_20C'] = kt/math.sqrt(1.5*m.R20)
        o['kM_20C_active_only'] = kt/math.sqrt(1.5*m.R20*2*m.L/m.mlt)
        for T in (80, 120):
            r = by[f'demag{T}']; o[f'demag_{T}C'] = dict(**dens(Ipk), Bm_min_T=min(x['Bm_min'] for x in r), Bm_1pct_T=min(x['Bm_p1'] for x in r), Bm_5pct_T=min(x['Bm_p5'] for x in r),
                Bm_inset_0p1mm_T=min(x['Bm_inset'] for x in r), knee_B_T=magnet(T)['Bknee'], magnet_fraction_below_knee=max(x['frac_below'][0] for x in r))
        o['demag_against_current_120C'] = [dict(slot_Jpk_A_mm2=j, I_pk_A=m.peak_current(j), Bm_inset_0p1mm_T=min(x['Bm_inset'] for x in by[f'dm{j}']),
            magnet_fraction_below_knee=max(x['frac_below'][0] for x in by[f'dm{j}'])) for j in (30, 45, 60, 75)]
        l0 = nl[0]['lam_dq']; o['L_d_H'] = (by['Ld'][0]['lam_dq'][0]-l0[0])/d; o['L_q_H'] = (by['Lq'][0]['lam_dq'][1]-l0[1])/d
        s_ = o['torque_curve_20C'][-1]; o['L_q_apparent_peak_H'] = s_['lam_dq'][1]/s_['I_pk_A']
        o['inductance_note'] = 'synchronous, per phase, 2-D (no end-turn leakage)'
    o['seconds'] = time.time()-t0; dump(o, a.out); return o

if __name__ == '__main__':
    o = main(); p = o['point']; print(json.dumps({k: v for k, v in p.items() if k != 'T_wave'}, indent=1)); print('seconds', round(o['seconds']))
