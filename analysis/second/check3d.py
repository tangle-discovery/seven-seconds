"""How much k3D moves when each modelling choice of solve3d.py is changed, one at a time.
One rotor position (0.5 of the sixth under load, 0.25 without), so compare rows with the base row, not with k3d.json.
python check3d.py motor.json OUT.json [stack_mm]"""
import sys
from solve3d import *
if __name__ == '__main__':
    mj = json.load(open(sys.argv[1])); m = Motor(mj); I = m.peak_current(90.); L = (float(sys.argv[3]) if len(sys.argv) > 3 else 12.)*1e-3; t0 = time.time()
    base = dict(T=20., h=3., q=1., order=2)
    V = {'base': {}, 'finer cross-section (h 2)': dict(h=2.), 'finer along the stack (q 0.6)': dict(q=.6), 'end air 20 mm, not 12': dict(zair=20e-3),
         'steel tolerance 5e-4, linear 1e-4': dict(tol=5e-4, cg=1e-4), 'magnets at 80 C': dict(T=80.)}
    kws, tag = [], []
    for n, c in V.items():
        for i, p in ((0., .25), (I, .5)):
            for l in (None, L):
                if 'air' in n and l is None: c = {}
                elif 'air' in n: c = V[n]
                kws.append(dict(base, L=l, ov=0., idq=[0., i], pos=p, **{a: b for a, b in c.items() if a not in base}) | {a: b for a, b in c.items() if a in base}); tag.append((n, i > 0, l is None))
    o = sorted(range(len(kws)), key=lambda i: tag[i][2]); R = dict(zip([tag[i] for i in o], run(mj, [kws[i] for i in o]))); rows = []
    for n in V:
        a, b, p, q = R[n, False, False], R[n, False, True], R[n, True, False], R[n, True, True]
        rows.append(dict(variant=n, k3D_no_load=a['lam_dq'][0]/b['lam_dq'][0]/L, k3D_peak_d_axis=p['lam_dq'][0]/q['lam_dq'][0]/L, k3D_peak_torque=p['torque']/q['torque']/L, dofs=a['dofs'], layers=a['layers']))
    dump(dict(stack_mm=L*1e3, rows=rows, seconds=time.time()-t0), sys.argv[2]); [print(r) for r in rows]
