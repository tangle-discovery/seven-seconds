"""3-D nonlinear magnetostatics with free ends: end-effect factor k3D.
Total scalar potential, H = T0 - grad(phi), on prisms extruded from the solve2d.py sector mesh. Half the length is modelled.
python solve3d.py motor.json --stacks 8 12 16 20 --overhang 0 0.5 1 --out k3d.json
Each case is its own job and is cached under cases/, so an interrupted run picks up where it stopped."""
import argparse, hashlib, json, math, os, sys, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_v] = '1'   # one thread per case; cases run side by side
from multiprocessing import get_context
import numpy as np
from motorlib import *
import solve2d

def layers(Lh, ov, q, zair=12e-3):
    """z planes: fine at the stack end and at the magnet end, coarse at mid-stack and far away. q scales every step."""
    def grade(a, b, s0, s1, grow=1.5, smax=3e-3):     # from a (step s0) towards b (step s1 or growing)
        n, x, s = [a], a, s0
        while b-x > 1.4*s: x += s; n.append(x); s = min(s*grow, smax*q)
        return n+[b]
    d = .3e-3*q
    inner = [Lh-z for z in grade(0, Lh, d, None)][::-1]
    mid = [Lh] if ov < 1e-9 else list(np.linspace(Lh, Lh+ov, max(2, round(ov/d/1.2)+1)))
    outer = grade(Lh+ov, Lh+ov+zair, d, None)
    return np.array(inner+mid[1:]+outer[1:])

def extrude(m, m2, zs, Lh, ov):
    """Prisms from the 2-D mesh. zs of two planes with Lh None gives the endless (2-D) machine."""
    from netgen.meshing import Mesh as NM, MeshPoint, Pnt, Element3D, FaceDescriptor
    from ngsolve import Mesh
    P = np.array([v.point for v in m2.vertices]); n = len(P)
    els = [([v.nr for v in e.vertices], e.mat) for e in m2.Elements()]
    M = NM(dim=3); ids = [[M.Add(MeshPoint(Pnt(x, y, z))) for x, y in P] for z in zs]; dom = {}
    lo, hi = sorted((m.Rt, m.Ry))
    for i in range(len(zs)-1):
        zc = (zs[i]+zs[i+1])/2; instack, inmag = Lh is None or zc < Lh, Lh is None or zc < Lh+ov
        for t, mat in els:
            c = P[t].mean(0); r = math.hypot(*c); k = int((math.atan2(c[1], c[0]) % (2*math.pi))//m.taus) % m.Q
            if mat in ('tooth', 'tip', 'yoke'): kind = 'lam' if instack else 'air'
            elif mat == 'rotor': kind = 'rot' if inmag else 'air'
            elif mat[:3] == 'mag': kind = mat if inmag else 'air'
            else: kind = 'gap' if mat == 'gap1' else 'air'
            if lo < r < hi: kind += f'_k{k}'
            d = dom.setdefault(kind, len(dom)+1)
            a, b, c_ = t; u, v = P[b]-P[a], P[c_]-P[a]
            if u[0]*v[1]-u[1]*v[0] < 0: b, c_ = c_, b
            M.Add(Element3D(d, [ids[i][a], ids[i][b], ids[i][c_], ids[i+1][a], ids[i+1][b], ids[i+1][c_]]))
    for name, d in dom.items(): M.SetMaterial(d, name)
    if m.nsec > 1:
        R, a = np.hypot(*P.T), np.arctan2(P[:, 1], P[:, 0]); s0, s1 = np.nonzero(abs(a) < 1e-7)[0], np.nonzero(abs(a-m.Th) < 1e-7)[0]
        s0, s1 = s0[np.argsort(R[s0])], s1[np.argsort(R[s1])]; assert len(s0) == len(s1) and np.allclose(R[s0], R[s1], atol=1e-8)
        for lay in ids:
            for p, q in zip(s0, s1): M.AddPointIdentification(lay[p], lay[q], identnr=1, type=2)
    return Mesh(M)

def twolevel(ng, A, V, nv):
    """Preconditioner: Gauss-Seidel over all unknowns round a direct solve on the vertex functions."""
    free = V.FreeDofs(); cb = ng.BitArray(V.ndof); cb.Clear()
    for i in range(nv): cb[i] = free[i]
    class Two(ng.BaseMatrix):
        def __init__(s): super().__init__(); s.sm = A.CreateSmoother(free); s.c = A.Inverse(cb, inverse='sparsecholesky'); s.r = A.CreateColVector()
        def IsComplex(s): return False
        def Height(s): return A.height
        def Width(s): return A.width
        def CreateColVector(s): return A.CreateColVector()
        def CreateRowVector(s): return A.CreateColVector()
        def Mult(s, x, y):
            y[:] = 0
            for _ in range(2): s.sm.Smooth(y, x)
            s.r.data = x-A*y; y.data += s.c*s.r
            for _ in range(2): s.sm.SmoothBack(y, x)
    return Two()

def case(m, L, ov, idq, T, h=2., q=1., order=2, pos=0.25, threads=1, tol=6e-3, zair=12e-3, cg=1e-2):
    """One static solution. L in m, or None for the endless machine (then totals are per metre).
    Steel is iterated in B at the integration points: linearise B(H) at the state, solve for phi, read the
    predicted B, look its H up on the curve, repeat. Iterating in H instead overshoots in saturated steel."""
    import ngsolve as ng
    from ngsolve.comp import IntegrationRuleSpace
    ng.ngsglobals.msg_level = 0; ng.SetNumThreads(threads); t0 = time.time(); c0 = time.process_time(); log = []
    th = solve2d.theta0(m)+pos*math.pi/3/m.p; mag = magnet(T); I = m.currents(idq, th)
    zs, Lh = (np.array([0, 1e-3]), None) if L is None else (layers(L/2, ov, q, zair), L/2)
    m2, B2 = solve2d.solve(m, th, idq, T, h=h, want='raw')      # 2-D answer on the same section: first guess only
    mesh = extrude(m, m2, zs, Lh, ov); mats = list(dict.fromkeys(mesh.GetMaterials()))
    V = ng.H1(mesh, order=order)
    if m.nsec > 1: V = ng.Periodic(V, phase=[-1.]) if m.anti else ng.Periodic(V)
    Q = IntegrationRuleSpace(mesh, order=2*order-2); dx = ng.dx(intrules=Q.GetIntegrationRules()); Q3 = Q**3
    def at(cf, sp=Q):
        g_ = ng.GridFunction(sp); g_.Interpolate(cf); a_ = np.array(g_.vec.FV().NumPy()); return a_ if sp is Q else a_.reshape(3, -1)
    lf = ng.LinearForm(Q); lf += Q.TestFunction()*dx; lf.Assemble(); wt = np.array(lf.vec.FV().NumPy())
    X, Y, Z = at(ng.x), at(ng.y), at(ng.z); R = np.hypot(X, Y); mid = np.rint(at(mesh.MaterialCF({n: float(i) for i, n in enumerate(mats)}))).astype(int)
    is_ = lambda p: np.isin(mid, [i for i, n in enumerate(mats) if n.startswith(p)])
    lam, rot, magn, gap = is_('lam'), is_('rot'), is_('mag'), is_('gap'); log.append(('mesh', mesh.ne, V.ndof, round(time.time()-t0, 1)))
    # T0 for one ampere per phase: along r inside the coil, falling to zero across the coil side and round the stack end.
    # Its radial weight follows the coil width b(r), which makes the current density uniform over the half slot, as in solve2d.py.
    # f(r) e_r is curl-free, so curl T0 is exactly a closed current ring round the tooth with N ampere-turns.
    sh = math.sin(m.taus/2); wid = lambda r: r*sh-m.w/2; A_ = abs(sh*(m.Ry**2-m.Rt**2)/2-m.w/2*(m.Ry-m.Rt)); er = np.array([X/R, Y/R, 0*X]); unit = np.zeros((3, len(X))); zend = 0*Z if L is None else np.maximum(Z-Lh-LINER, 0)
    for i, n in enumerate(mats):
        if '_k' not in n: continue
        k = int(n.split('_k')[1]); o = mid == i; c = (k+.5)*m.taus; t = abs(-X[o]*math.sin(c)+Y[o]*math.cos(c)); d = np.hypot(np.maximum(t-m.w/2, 0), zend[o])
        unit[m.phase[k], o] = m.sign[k]*m.N/m.pp*wid(R[o])/A_*np.maximum(0, 1-d/wid(R[o]))
    T0 = (I@unit)*er; M = np.zeros((3, len(X)))
    for i, n in enumerate(mats):
        if n[:3] == 'mag': j = int(n[3:]); o = mid == i; M[0, o], M[1, o] = [(-1)**(j % 2)*mag['Br']*c for c in (math.cos(th+j*m.taup), math.sin(th+j*m.taup))]
    muz = MU0/(1-m.kf); mu = np.where(magn, mag['mur']*MU0, MU0)                    # laminations: steel and gaps in series along z
    regs = [(np.nonzero(lam)[0], 2, bh_fine('NO20', m.kf)), (np.nonzero(rot)[0], 3, bh_fine(m.steel))]
    # first guess of B in the steel, from the 2-D field at the same x, y
    st = []
    for ix, nc, tab in regs:
        e = np.array([np.asarray(c(m2(X[ix], Y[ix]))).ravel() for c in (B2[0], B2[1])]); st.append(np.vstack([e, np.zeros((nc-2, len(ix)))]))
    comp = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)); Dg = [ng.GridFunction(Q) for _ in comp]; Gg = [ng.GridFunction(Q) for _ in range(3)]
    dc = lambda i, j: Dg[comp.index((min(i, j), max(i, j)))]; D = ng.CF(tuple(dc(i, j) for i in range(3) for j in range(3)), dims=(3, 3)); G = ng.CF(tuple(Gg))
    u, v = V.TnT(); F = ng.GridFunction(V); a = ng.BilinearForm(V); a += (D*ng.grad(u))*ng.grad(v)*dx
    if not m.anti: a += 1e-9*u*v*dx                                                  # pins the free constant
    big = V.ndof > 3e4; f = ng.LinearForm(V); f += G*ng.grad(v)*dx; rel = 1.; last = [0*q for q in st]; relax = [np.ones(q.shape[1]) for q in st]
    for it in range(60):
        Dv = np.zeros((6, len(X))); Dv[0] = Dv[3] = Dv[5] = mu; Gv = mu*T0+M; keep = []
        for (ix, nc, (tb, thh)), Bs in zip(regs, st):
            b = np.maximum(np.sqrt((Bs**2).sum(0)), 1e-3); hh = np.interp(b, tb, thh); j = np.clip(np.searchsorted(tb, b)-1, 0, len(tb)-2)
            md = (tb[j+1]-tb[j])/(thh[j+1]-thh[j]); ms = b/hh; e = Bs/b; Hs = hh*e; Dl = np.einsum('ik,jk->ijk', e, e)*(md-ms)+np.eye(nc)[:, :, None]*ms
            for n_, (i, j_) in enumerate(comp): Dv[n_, ix] = Dl[i, j_] if i < nc and j_ < nc else (muz if i == j_ else 0.)
            g_ = Bs+np.einsum('ijk,jk->ik', Dl, T0[:nc, ix]-Hs); Gv[:nc, ix] = g_
            if nc == 2: Gv[2, ix] = muz*T0[2, ix]
            keep.append((Dl, Hs, md > 1e-3))
        for g_, v_ in zip(Dg+Gg, list(Dv)+list(Gv)): g_.vec.FV().NumPy()[:] = v_
        a.Assemble(); f.Assemble(); r = f.vec.CreateVector(); r.data = f.vec-a.mat*F.vec
        if not big: F.vec.data += a.mat.Inverse(V.FreeDofs(), inverse='sparsecholesky')*r
        else: inv = ng.CGSolver(a.mat, twolevel(ng, a.mat, V, mesh.nv), maxiter=500, tol=cg if it else min(cg, 1e-3)); F.vec.data += inv*r        # solves for a correction, so a loose tolerance is enough
        H = T0-at(ng.grad(F), Q3); num = den = 0.
        for q_, ((ix, nc, (tb, thh)), Bs, (Dl, Hs, steep)) in enumerate(zip(regs, st, keep)):
            Bn = Bs+np.einsum('ijk,jk->ik', Dl, H[:nc, ix]-Hs); bn = np.sqrt((Bn**2).sum(0)); Bn = Bn*np.minimum(1, 2.8/np.maximum(bn, 1e-9))
            # on the steep part of the curve H is the well-behaved unknown, past the knee B is
            hv = H[:nc, ix]; hn = np.maximum(np.sqrt((hv**2).sum(0)), 1e-9); Bn = np.where(steep, hv/hn*np.interp(hn, thh, tb), Bn)
            dl = Bn-Bs; back = (dl*last[q_]).sum(0) < 0; relax[q_] = np.where(back, np.maximum(relax[q_]*.5, .1), np.minimum(1, relax[q_]*1.5)); last[q_] = dl; Bn = Bs+relax[q_]*dl
            num += (wt[ix]*(dl**2).sum(0)).sum(); den += (wt[ix]*(Bn**2).sum(0)).sum(); st[q_] = Bn
        rel = math.sqrt(num/den); log.append((it, float(f'{rel:.2e}'), inv.iterations if big else 0, round(time.time()-t0, 1)))
        if os.environ.get('K3D_LOG'): print(log[-1], V.ndof, flush=True)
        if rel < tol: break
    else: print('steel iteration did not reach tolerance', rel, file=sys.stderr)
    B = mu*H+M; B[2, lam] = muz*H[2, lam]
    for (ix, nc, _), Bs in zip(regs, st): B[:nc, ix] = Bs
    fac = m.nsec*(1/1e-3 if L is None else 2)                                       # per metre, or both halves
    # linkage by reciprocity: integral of B . T0(unit current); valid because div B = 0
    lamf = unit@(wt*(B*er).sum(0))*fac; Bt = B[1]*X-B[0]*Y; Br = B[0]*X+B[1]*Y; ds = abs(m.Rsg-m.Rm)/3
    Tq = m.sg*float((wt*Br*Bt/R)[gap].sum())*fac/ds/MU0
    return dict(L=L, overhang=ov, idq=list(idq), T=T, h=h, q=q, order=order, pos=pos, layers=len(zs)-1, dofs=V.ndof, lam=lamf.tolist(),
                lam_dq=[float(v) for v in m.dq(lamf, th)], torque=Tq, sec=time.time()-t0, cpu_sec=time.process_time()-c0, log=log)

VERSION = 2       # raise this when case() changes its physics, so old files in cases/ are not reused
def cached(a):
    mj, kw = a; key = hashlib.sha256((str(VERSION)+json.dumps(mj, sort_keys=True)+json.dumps(kw, sort_keys=True)).encode()).hexdigest()[:16]
    f = f'cases/{key}.json'
    if os.path.exists(f): return json.load(open(f))
    r = case(Motor(mj), **kw); os.makedirs('cases', exist_ok=True); json.dump(r, open(f+'.tmp', 'w')); os.replace(f+'.tmp', f)
    print(f"{r['L']} ov {r['overhang']} iq {r['idq'][1]:.0f} pos {r['pos']:.3f}: {r['sec']:.0f} s", flush=True); return r
def run(mj, kws, procs=4):
    with get_context('spawn').Pool(min(procs, len(kws))) as P: return P.map(cached, [(mj, k) for k in kws], chunksize=1)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('motor'); ap.add_argument('--stacks', type=float, nargs='*', default=[8, 12, 16, 20])
    ap.add_argument('--overhang', type=float, nargs='*', default=[0, .5, 1]); ap.add_argument('--iq', type=float); ap.add_argument('--magnet_C', type=float, default=20.)
    ap.add_argument('--h', type=float, default=3.); ap.add_argument('--q', type=float, default=1.); ap.add_argument('--order', type=int, default=2)
    ap.add_argument('--all', action='store_true', help='solve every stack under load instead of the shortest, the longest and one test case')
    ap.add_argument('--procs', type=int, default=4); ap.add_argument('--out', default='k3d.json'); a = ap.parse_args()
    t0 = time.time(); mj = json.load(open(a.motor)); m = Motor(mj); Ipk = a.iq or m.peak_current(90.); base = dict(T=a.magnet_C, h=a.h, q=a.q, order=a.order)
    S, O = sorted(a.stacks), sorted(a.overhang); PN, PL = [.25], [1/6, .5, 5/6]           # d-axis linkage under load swings with position: three are needed
    # The loss at the ends hardly depends on length, so linkage is a straight line in stack length. Solve its two ends; test one case between.
    direct = {(L, o) for L in S for o in O} if a.all or len(S) < 3 else {(L, o) for L in (S[0], S[-1]) for o in O} | {(S[1], O[0])}
    kw = lambda L, o, i, p: dict(L=None if L is None else L*1e-3, ov=o*1e-3, idq=[0., i], pos=p, **base)
    jobs = [(None, 0., 0., p) for p in PN]+[(None, 0., Ipk, p) for p in PL]+[(L, o, 0., p) for L in S for o in O for p in PN]+[(L, o, Ipk, p) for L, o in sorted(direct) for p in PL]
    R = dict(zip(jobs, run(mj, [kw(*j) for j in jobs], a.procs)))
    def mean(L, o, i): r = [R[L, o, i, p] for p in (PL if i else PN)]; return np.array([np.mean([x['lam_dq'][0] for x in r]), np.mean([x['lam_dq'][1] for x in r]), np.mean([x['torque'] for x in r])])
    i0, i1 = mean(None, 0., 0.), mean(None, 0., Ipk); rows, test = [], None
    def line(L, o): lo, hi = mean(S[0], o, Ipk), mean(S[-1], o, Ipk); return lo+(hi-lo)*(L-S[0])/(S[-1]-S[0])
    for L in S:
        for o in O:
            n = mean(L, o, 0.); p = mean(L, o, Ipk) if (L, o) in direct else line(L, o); l = L*1e-3
            rows.append(dict(stack_mm=L, overhang_mm=o, load_case='solved' if (L, o) in direct else 'interpolated in length', k3D_no_load=n[0]/i0[0]/l, k3D_peak_d_axis=p[0]/i1[0]/l,
                k3D_peak_q_axis=p[1]/i1[1]/l, k3D_peak_total_linkage=math.hypot(p[0], p[1])/math.hypot(i1[0], i1[1])/l, k3D_peak_torque=p[2]/i1[2]/l, torque_peak_Nm=p[2], ke_Vs_per_rad=n[0]*m.p, L_q_apparent_H=p[1]/Ipk))
    if (S[1:] and (S[1], O[0]) in direct and len(S) > 2):
        d, q = mean(S[1], O[0], Ipk), line(S[1], O[0]); test = dict(stack_mm=S[1], overhang_mm=O[0], solved_over_interpolated=dict(d_axis=d[0]/q[0], q_axis=d[1]/q[1], torque=d[2]/q[2]))
    o = dict(motor=m.d, args=vars(a), I_pk_A=Ipk, positions_of_the_sixth=dict(no_load=PN, load=PL), endless=dict(ke_per_m=i0[0]*m.p, torque_per_m=i1[2], lam_dq_peak_per_m=[i1[0], i1[1]]),
             rows=rows, interpolation_test=test, dofs=max(r['dofs'] for r in R.values()), layers=max(r['layers'] for r in R.values()), seconds=time.time()-t0)
    dump(o, a.out); [print({k: round(v, 4) if isinstance(v, float) else v for k, v in r.items()}) for r in rows]; print(test, o['endless'], round(o['seconds']), 's')
if __name__ == '__main__': main()
