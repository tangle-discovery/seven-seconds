"""Mesh convergence of torque, back-EMF and minimum magnet field at one rotor position, by nested uniform refinement.
python converge2d.py motor.json OUT.json"""
import json, sys, time, numpy as np
from solve2d import *
LV = {1: (0, 1, 2, 3), 2: (0, 1, 2), 3: (0, 1, 2)}
if __name__ == '__main__':
    m = Motor(sys.argv[1]); t0 = time.time(); th = positions(m, 12)[0]; I = m.peak_current(90.); jobs, tag = [], []
    for o, ls in LV.items():
        for l in ls:
            for q, (iq, T) in enumerate(((0., 20.), (I, 80.))): jobs.append(dict(th=th, idq=(0., iq), T=T, h=2.8, refine=l, order=o, want=('demag',) if q else ())); tag.append((o, l, q))
    for q, (iq, T) in enumerate(((0., 20.), (I, 80.))): jobs.append(dict(th=th, idq=(0., iq), T=T, h=2., want=('demag',) if q else ())); tag.append((0, 0, q))
    k = sorted(range(len(jobs)), key=lambda i: -tag[i][0]*4**tag[i][1])         # longest first
    R = dict(zip([tag[i] for i in k], run(sys.argv[1], [jobs[i] for i in k], 3))); out = dict(note='levels halve every element of one mesh; reference is order 3, level 2')
    row = lambda o, l: dict(level=l, dofs=R[o, l, 1]['dofs'], ke=R[o, l, 0]['lam_dq'][0]*m.p, T_arkkio=R[o, l, 1]['T_arkkio'], T_maxwell=R[o, l, 1]['T_maxwell'],
                            Bm_min=R[o, l, 1]['Bm_min'], Bm_inset=R[o, l, 1]['Bm_inset'], Bm_1pct=R[o, l, 1]['Bm_p1'])
    for o, ls in LV.items(): out[f'order{o}'] = [row(o, l) for l in ls]
    out['production_h2_order3'] = row(0, 0); best = out['order3'][-1]; out['error_pct_and_order'] = {}
    for q in ('ke', 'T_arkkio', 'Bm_inset', 'Bm_1pct', 'Bm_min'):
        d = out['error_pct_and_order'][q] = {}
        for o, ls in LV.items():
            v = [r[q] for r in out[f'order{o}']]; e = [100*(x/best[q]-1) for x in v]
            # three-level (Richardson) order from successive differences, no reference needed
            a, b = v[-2]-v[-3], v[-1]-v[-2]; p = float(np.log2(a/b)) if a*b > 0 else None
            d[f'order{o}'] = dict(error_pct=e, observed_order=p, richardson_limit=v[-1]+b/(2**p-1) if p and p > .1 else None)
        d['production_error_pct'] = 100*(out['production_h2_order3'][q]/best[q]-1)
    out['seconds'] = time.time()-t0; dump(out, sys.argv[2]); print(json.dumps(json.load(open(sys.argv[2]))['error_pct_and_order'], indent=0)); print(round(out['seconds']), 's')
