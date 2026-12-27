"""End factor against saturation: 3-D over 2-D for several stacks and slot current densities, no magnet overhang.
python endload.py motor.json OUT.json --stacks 8 12 18 --J 0 45 90 [--refine]
--refine repeats one stack with a finer mesh in both directions, at one rotor position, for the same loads."""
import argparse
from solve3d import *
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('motor'); ap.add_argument('out'); ap.add_argument('--stacks', type=float, nargs='*', default=[8, 12, 18])
    ap.add_argument('--J', type=float, nargs='*', default=[0, 45, 90]); ap.add_argument('--magnet_C', type=float, default=20.); ap.add_argument('--refine', type=float, help='stack in mm to refine')
    a = ap.parse_args(); t0 = time.time(); mj = json.load(open(a.motor)); m = Motor(mj); base = dict(T=a.magnet_C, h=3., q=1., order=2); fine = dict(base, h=2., q=.65); jobs = []
    pos = lambda j: [1/6, .5, 5/6] if j else [.25]; J = sorted(a.J, reverse=True)
    if a.refine is not None: jobs = [(L, j, p, f) for L in (a.refine, None) for f in (1, 0) for j in J for p in ([.5] if j else [.25])]
    else: jobs = [(L, j, p, 0) for L in [None]+sorted(a.stacks) for j in J for p in pos(j)]
    kw = lambda L, j, p, f: dict(L=None if L is None else L*1e-3, ov=0., idq=[0., m.peak_current(j) if j else 0.], pos=p, **(fine if f else base))
    R = dict(zip(jobs, run(mj, [kw(*q) for q in jobs]))); rows = []
    for f in sorted({q[3] for q in jobs}):
        for L in sorted({q[0] for q in jobs if q[0]}):
            for j in sorted(a.J):
                g = lambda l: np.mean([[r['lam_dq'][0], r['lam_dq'][1], r['torque']] for q, r in R.items() if q[0] == l and q[1] == j and q[3] == f], 0); x, y = g(L), g(None)*L*1e-3; r = x/y
                rows.append(dict(stack_mm=L, slot_Jpk_A_mm2=j, I_pk_A=m.peak_current(j), mesh='fine' if f else 'coarse', d_axis_linkage_ratio=r[0], torque_ratio=r[2] if j else None, total_linkage_ratio=math.hypot(x[0], x[1])/math.hypot(y[0], y[1]),
                    torque_3d_Nm=x[2] if j else None, torque_2d_Nm=y[2] if j else None, torque_3d_from_linkage_Nm=1.5*m.p*x[0]*m.peak_current(j) if j and not f and a.refine is None else None, lost_length_mm=L*(1-(r[2] if j else r[0])), unknowns=max(v['dofs'] for q, v in R.items() if q[0] == L and q[3] == f)))
    s3 = [r for q, r in R.items() if q[0]]; o = dict(motor=m.d, note='linkage and torque averaged over three rotor positions under load, one at no load; refined rows use one position', rows=rows,
        seconds_per_3d_solve=dict(wall_median=float(np.median([r['sec'] for r in s3])), wall_max=max(r['sec'] for r in s3), cpu_median=float(np.median([r['cpu_sec'] for r in s3 if 'cpu_sec' in r] or [0])), solves=len(s3), note='4 cases side by side, one thread each, on a busy shared host'))
    dump(o, a.out); [print({k: round(v, 4) if isinstance(v, float) else v for k, v in r.items()}) for r in rows]; print(o['seconds_per_3d_solve'], round(time.time()-t0), 's')
if __name__ == '__main__': main()
