"""How much peak torque depends on extending NO20 past its last data point.  python check_steel.py motor.json OUT.json
Runs the 2-D torque at 45 and 90 A/mm2 with the saturation polarisation moved by 0.04 T each way."""
import os, sys
from solve2d import *
if __name__ == '__main__':
    m = Motor(sys.argv[1]); out = []
    for js in (None, 1.92, 2.00):
        os.environ.pop('NO20_JS', None)
        if js: os.environ['NO20_JS'] = str(js)
        r = run(sys.argv[1], [dict(th=th, idq=(0., m.peak_current(j)), T=20., h=2.8) for j in (45, 90) for th in positions(m, 3)])
        out.append(dict(Js_T=js or 1.962, torque_45=float(np.mean([x['T_arkkio'] for x in r[:3]])), torque_90=float(np.mean([x['T_arkkio'] for x in r[3:]])))); print(out[-1], flush=True)
    dump(dict(rows=out), sys.argv[2])
