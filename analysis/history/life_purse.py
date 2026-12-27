"""How much of the winding's life does one hard hold cost, if insulation has no temperature limit but a life that is spent (R. Langlois-Berthelot, thesis, Paris 1937)?
His rule: life halves for every 10 C (p. 10); add up time spent at each temperature over the life at that temperature (pp. 17-20).
Our wire is class 200. Class 200 is read here as 20,000 hours at 200 C; see life-purse.md for where that comes from.
Stretching a curve measured over weeks down to seconds is a guess, and it says nothing of solder, glue, magnets or a crack."""
from common import *
import numpy as np
from knee import thermal as t, motion, em
s = spec(); Ta, peak = float(s["ambient_C"]), float(s["peak_torque_Nm"]); d0 = design(); D = t.load(design()); c = t.columns([D])
CLASS_C, CLASS_h, HALVE_K = 200., 20000., 10.
walk = t.run(D, motion.duty("robot"), Ta, 2.0); start = walk["end"]
spent = lambda T: 2 ** ((T - CLASS_C) / HALVE_K) / (CLASS_h * 3600.)                    # part of life per second at T
def hold(limit, h=.01, rest=600.):
    """Hold the peak dead still until the hottest copper is at `limit`, let go, stand cooling. Same network and same heat split as knee.thermal.hold_time."""
    T = np.array(start, float).reshape(1, t.N).copy(); d = np.arange(t.N); Tm, wm, pg = t.joint_to_loss(c, np.array([peak]), np.array([0.])); cu, fe, pg = t.copper20(c, Tm)[:, 0], t.iron(c, wm)[:, 0], pg[:, 0]
    now, life, on, held, tops, step = 0., 0., True, None, {}, h; G = None
    while now < (held or 1e9) + rest:
        if G is None or np.abs(T - old).max() > 2.: G, Ga, C, g = t.assemble(c, T, Ta, 0., 0., t.STILL[0]); old = T.copy()
        q0, q1 = t.heat(c, g, cu * on, fe * on, pg * on, t.STILL); A, b = t._split(q1, G, Ga, q0, Ta, (1 + t.ALPHA_BR * (T[:, 5] - 20)) ** -2.); A[:, d, d] += C / step; b = b + C / step * T
        Tn = np.linalg.solve(A, b[..., None])[..., 0]; life += step * spent(float(t.hottest(Tn)[0])); now += step; T = Tn
        tops = {k: max(tops.get(k, 0.), float(T[0, i])) for k, i in dict(magnet=5, switch=11).items()}
        if on and t.hottest(T)[0] >= limit: on, held, life_up = False, now, life
        if not on: step = min(.5, step * 1.05)
    return dict(copper_limit_C=limit, seconds=round(held, 2), part_of_life_per_hold=float(f"{life:.2g}"), of_that_while_cooling_percent=round(100 * (1 - life_up / life)), holds_in_a_life=float(f"{1 / life:.2g}"), hottest_switch_C=round(tops["switch"]), magnet_after_C=round(tops["magnet"]))
rows = [hold(x) for x in (120., float(s["copper_limit_C"]), 160., 180., 200.)]; base = next(r for r in rows if r["copper_limit_C"] == s["copper_limit_C"])
check = t.hold_time(D, peak, start=start, ambient_C=Ta, limit_C=float(s["copper_limit_C"]), switch_limit_C=1e9)
def lighter(target, hot=200.):
    """The same motor cut shorter until the hold at `hot` lasts as long as ours does at our limit: how many grams is our limit?"""
    L, got = d0["motor"]["stack_mm"], []
    for x in (1., .95, .9, .85):
        m = dict(d0["motor"], stack_mm=L * x, magnet_len_mm=d0["motor"]["magnet_len_mm"] - L * (1 - x)); mp = em.motor_map(m); E = t.load(dict(d0, motor=m, em={k: float(mp[k]) for k in t.EM_KEYS if k in mp})); st = t.run(E, motion.duty("robot"), Ta, 2.0)["end"]
        got.append((t.hold_time(E, peak, start=st, ambient_C=Ta, limit_C=hot, switch_limit_C=1e9), L * x, float(sum(mp["mass_g"].values())), float(mp["T_max_demag_Nm"])))
    a = np.array(got)[::-1]; f = lambda k: float(np.interp(math.log(target), np.log(a[:, 0]), a[:, k])); need = float(np.ravel(t.joint_to_loss(c, np.array([peak]), np.array([0.]))[0])[0])
    return dict(copper_limit_C=hot, seconds=round(target, 2), stack_mm=round(f(1), 1), instead_of_mm=L, grams_saved=round(got[0][2] - f(2)), magnets_give_way_at_times_the_peak=round(f(3) / need, 2), before=round(got[0][3] / need, 2))
crouch = t.run(D, motion.duty("crouch"), Ta, 2.0)["hottest_copper"][-1]
out("life_purse", dict(rule=dict(class_C=CLASS_C, class_hours=CLASS_h, halves_every_K=HALVE_K), copper_before_the_hold_C=round(float(walk["hottest_copper"][-1])), rows=rows, hold_time_from_knee_thermal_s=round(check, 2),
    one_hold_a_minute_for_the_design_life=dict(holds=int(s["life_h"] * 60), part_of_life_at_our_limit=float(f"{s['life_h'] * 60 * base['part_of_life_per_hold']:.2g}"), at_200_C=float(f"{s['life_h'] * 60 * rows[-1]['part_of_life_per_hold']:.2g}")),
    shorter_motor=lighter(check), bent_knee_walk_for_the_design_life=dict(copper_C=round(float(crouch)), part_of_life=float(f"{s['life_h'] * 3600 * spent(crouch):.2g}")),
    kind="computed from the thermal model; the 10 C rule is published for cotton and paper, its use on enamel and for seconds is assumed"))
