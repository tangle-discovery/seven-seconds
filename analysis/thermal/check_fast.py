#!/usr/bin/env python3
"""How far the two fast routes of knee.thermal are from the time-stepped network, on random
machines of the real search (solved cross-sections in analysis/search/sections, random stack, winding and gear), none of them used to fit anything.
  search      thermal.fast: the full network with films, magnets and losses frozen at the start, solved exactly for every row
  page model  mean winding, housing and one phase's lead over the others (thermal.phase_time, the page's JavaScript). Its two heat capacities are
              tied to the search's two times at 140 N·m, so its error there is small by construction; the other torques are the test.
"dead still" = one phase takes two thirds of the copper heat; "rocking" = three phases share it. The first version of this file used two nodes only
and was 25 % rms off on hold times after the network got its phases (faults.md F31).
Writes analysis/thermal/fast_error.csv.     run: python3 analysis/thermal/check_fast.py"""
import copy, json, pathlib, sys, time
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import motion, thermal as t
W = motion.duty(); HOLDS = (140, 100, 70, 50)

def designs(seed, n):
    """n random machines of the real search: solved cross-sections of analysis/search/sections, dressed by knee.compose_all.draw with stack, winding and gear.
    Returns the very columns the search hands to thermal.fast, one dict per machine."""
    from knee import compose_all as ca
    recs = ca.sections()[0]; rng = np.random.default_rng(seed); recs = [recs[i] for i in rng.permutation(len(recs))[:n]]; rows = ca.draw(recs); rows = [rows[i] for i in rng.permutation(len(rows))[:n]]; got = []; real = t.fast
    t.fast = lambda c, *a, **k: (got.append(c), real(c, *a, **k))[1]
    try: ca.heat(rows)
    finally: t.fast = real
    c, B, _ = t.complete({k: np.concatenate([np.broadcast_to(g[k], (len(g["ratio"]),)) for g in got]) for k in got[0]}); return c

def full(C):
    out = []
    for i in range(len(C["ratio"])):
        c = {k: np.atleast_1d(v)[i:i + 1] for k, v in C.items()}
        Tm, wm, pg = t.joint_to_loss(c, W["torque_Nm"], W["speed_rad_s"], W["acc_rad_s2"]); T, g = t.steady(c, t.copper20(c, Tm).mean(1), t.iron(c, wm).mean(1), pg.mean(1), 25., float(wm.mean()), W["v_air"])
        h = lambda x, ph, sw=1e9, cu=None: t.hold_time(c, x, T[0], 25., cu, n=200, phases=ph, switch_limit_C=sw)
        out.append([t.hottest(T)[0], T[0, 5], t.continuous_torque(c, limits=dict(magnet=1e9, gear=1e9, board=1e9, switch=1e9))[0]] + [h(x, ph) for ph in (t.STILL, t.EVEN) for x in HOLDS] + [h(140, t.STILL, 125., 1e9)])
    return np.array(out)

def quick(D):
    """(what the search ranks on: the full network solved exactly per row at the peak; the page's small model at every torque)"""
    f = t.fast(D, W); c = D; page = [t.phase_time(f, x + 0 * f["C_w"], sh, f["T_walk_cu_C"], f["T_walk_house_C"]) for sh in (2 / 3, 1 / 3) for x in HOLDS]
    return np.stack([f["T_walk_hot_C"], f["T_walk_mag_C"], f["continuous_Nm"]] + page + [f["switch_still_s"], f["hold_still_s"], f["hold_rock_s"]], 1)

if __name__ == "__main__":
    B = designs(2026, int(sys.argv[1]) if sys.argv[1:] else 160); print(len(B["ratio"]), "machines", flush=True); F, q = full(B), quick(B); F = np.concatenate([F, F[:, 3:4], F[:, 7:8]], 1); good = (F[:, 0] < 120) & (F[:, 3] > 1.); print(int(good.sum()), "of them could be finalists: hottest copper under 120 C walking, peak held dead still for more than 1 s", flush=True); every = len(F); F, q = F[good], q[good]; rows = [("quantity", "designs", "mean_error", "rms_error", "worst_low", "worst_high", "unit", "disagree_on_forever")]
    for j, nm in ((0, "hottest copper walking"), (1, "magnets walking")): e = q[:, j] - F[:, j]; rows.append((nm, len(e), *(f"{x:.2f}" for x in (e.mean(), np.sqrt((e**2).mean()), e.min(), e.max())), "K", 0))
    for j, nm in [(2, "continuous torque, copper limit, still air"), (12, "search: copper hold at 140 N·m, dead still"), (13, "search: copper hold at 140 N·m, rocking"), (11, "search: switches at 140 N·m, dead still")] + [(3 + i + 4 * k, f"page model: copper hold at {x} N·m, {w}") for k, w in enumerate(("dead still", "rocking")) for i, x in enumerate(HOLDS)]:
        ok = np.isfinite(F[:, j]) & np.isfinite(q[:, j]) & (F[:, j] > .5); e = (q[ok, j] / F[ok, j] - 1) * 100; rows.append((nm, int(ok.sum()), *(f"{x:.1f}" for x in (e.mean(), np.sqrt((e**2).mean()), e.min(), e.max())), "%", int((np.isfinite(F[:, j]) != np.isfinite(q[:, j])).sum())))
    rows.append((f"machines drawn {every}; left out because they walk above 120 C or hold the peak for under 1 s: {every - len(F)}", "", "", "", "", "", "", "")); text = "\n".join(",".join(map(str, r)) for r in rows); print(text); (ROOT / "analysis/thermal/fast_error.csv").write_text(text + "\n")
    big = {k: np.repeat(np.atleast_1d(v), 6000 // len(B["ratio"])) for k, v in B.items()}; t0 = time.time(); t.fast(big, W); t1 = time.time(); t.fast(big, W, tie=0); print(len(big["ratio"]), "rows in %.1f s, %.1f s without tying the page model" % (t1 - t0, time.time() - t1))
