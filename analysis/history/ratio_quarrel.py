"""Low gear ratio or high, in a can of fixed width? For each ratio the lightest machine of our own search that holds the peak dead still for 2, 5, 10 s,
its reflected inertia, the torque through its teeth when a foot lands, and the force on the foot itself.
Tests the five guesses P1 to P5 in ratio-quarrel.md, written before the search file was opened. Reads analysis/search/designs.csv.gz as it stands."""
from common import *
import numpy as np, pandas as pd
from knee import motion
A = pd.read_csv(ROOT / "analysis/search/designs.csv.gz"); D = A[A.ok == 1]; drawn = D[D.mass_drawn == 1]
RATIOS, WIDE, HOLDS = (10, 12, 15, 17.5, 20, 22.5, 25, 27.5, 30, 33, 40, 52), .06, (2, 5, 10)
RUBBER, STEEL = 1.0e5, 3.0e6                                                                                  # N/m: both assumed, the same as in spring_gear.py
def land(r, k): h = motion.impact(float(r.J_rotor), float(r.ratio), "landing", k_contact=k); return round(h["torque_Nm"]), round(h["foot_force_N"])
def best(q, t): q = q[q.still_s >= t]; return None if q.empty else q.loc[q.mass_kg.idxmin()]
def show(r, impact=False):
    if r is None: return None
    o = dict(ratio=round(float(r.ratio), 1), gear=r.gear, mass_g=round(1e3 * r.mass_kg), holds_still_s=round(float(r.still_s), 1), reflected_inertia_kgm2=round(float(r.J_reflected), 4), landing_torque_Nm=round(float(r.T_landing)))
    if impact:
        (a, b), (c, e) = land(r, RUBBER), land(r, STEEL); o.update(rubber_sole=dict(teeth_Nm=a, foot_N=b), steel_sole=dict(teeth_Nm=c, foot_N=e))
    return o
near = lambda q, n: q[(q.ratio > n * (1 - WIDE)) & (q.ratio < n * (1 + WIDE))]
table = {f"{t} s": {str(n): show(best(near(D, n), t), t == 5) for n in RATIOS} for t in HOLDS}
lead = {f"{t} s": dict(any_gear=show(best(D, t)), gear_we_have_drawn=show(best(drawn, t))) for t in HOLDS}
L = {t: best(drawn, t) for t in HOLDS}; b5 = best(D, 5); at15 = best(near(D, 15), 5); low = D[D.ratio < 12]; low_any = A[(A.ratio < 12)]
line = [best(near(drawn, n), 5) for n in RATIOS]; line = [r for r in line if r is not None and 15 * (1 - WIDE) < r.ratio < 35]; x, y = np.log([r.ratio for r in line]), np.log([r.J_reflected for r in line]); slope = float(np.polyfit(x, y, 1)[0])
spread = [float(r.T_landing) for r in line]; climb = float(L[10].ratio / L[2].ratio - 1); over = float(at15.mass_kg / b5.mass_kg - 1) if at15 is not None else None
res = dict(P1=dict(said="26 to 36 for 2 s; a fifth or more higher for 10 s", found=dict(ratio_2s=round(float(L[2].ratio), 1), ratio_5s=round(float(L[5].ratio), 1), ratio_10s=round(float(L[10].ratio), 1), climbs_percent=round(100 * climb)), hit=dict(place=bool(26 <= L[2].ratio <= 36), climb=climb >= .2)),
    P2=dict(said="below 12 none holds 5 s", found=dict(working_designs_below_12=len(low), drawn_at_random_below_12=len(low_any), longest_hold_of_those_that_fail_s=round(float(low_any.still_s.max()), 1), what_stops_them={k: int(v) for k, v in low_any.limit.value_counts().head(3).items()}), hit=bool((low.still_s >= 5).sum() == 0)),
    P3=dict(said="at 15 the 5 s machine weighs at least 25 percent more than the best", found=dict(over_the_best_percent=None if over is None else round(100 * over)), hit=over is None or over >= .25),
    P4=dict(said="reflected inertia rises nearer the first power of the ratio than the square", found=dict(power=round(slope, 2)), hit=slope < 1.5),
    P5=dict(said="landing torque with rubber changes by less than 30 percent from 15 to 35", found=dict(lowest_Nm=round(min(spread)), highest_Nm=round(max(spread)), change_percent=round(100 * (max(spread) / min(spread) - 1))), hit=max(spread) / min(spread) < 1.3))
out("ratio_quarrel", dict(designs=len(A), rounds=sorted(int(i) for i in A["round"].unique()), working=len(D), smallest_ratio_that_works=round(float(D.ratio.min()), 1), smallest_ratio_that_holds_5_s=round(float(D[D.still_s >= 5].ratio.min()), 1), lightest=lead, predictions=res, lightest_at_each_ratio=table,
    kind="computed by the design search (knee/compose_all.py); masses of gears we have not drawn (mass_drawn = 0) come from a model no drawing has checked; soles assumed"))
