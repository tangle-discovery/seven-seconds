#!/usr/bin/env python3
"""The same motor by hand, in our solver (knee/em.py) and in the second code (analysis/second/, NGSolve, own mesh, own steel curves,
written by somebody who never saw ours). Prints the three side by side and explains any gap over 10 %.
  python analysis/em/compare_codes.py [reference|final]  ->  analysis/em/compare_<which>.json"""
import json, os, pathlib, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "analysis/hand")]
import hand
from knee import em
which = sys.argv[1] if len(sys.argv) > 1 else "reference"
S = json.loads((ROOT / f"analysis/second/{'ref2d' if which == 'reference' else 'final2d'}.json").read_text())
raw = S["motor"]; m = dict(raw); m["turns"] = raw.get("turns", raw.get("turns_per_coil")); m["parallel"] = raw.get("parallel", raw.get("parallel_paths", 1))
m.setdefault("magnet_shape", "parallel"); m.setdefault("lam", "NO20"); m.setdefault("lam_t_mm", .2); m.setdefault("strands", 1); m.setdefault("strand_mm", 1.0); m.setdefault("slot_liner_mm", 0.18)
rows = []
def row(name, unit, by_hand, ours, second, note=""): rows.append(dict(quantity=name, unit=unit, hand=by_hand, ours=ours, second=second, gap_pct=round(100 * (ours / second - 1), 1), hand_gap_pct=None if by_hand is None else round(100 * (by_hand / second - 1), 1), note=note))
L = m["stack_mm"]; k2 = L / (L + em.end_effect_mm(m)); h = hand.motor(m, 20, 20); per = 360 / m["slots"] / (m["poles"] / 2)
def T2d(at, magnet_C, n=6):
    """Torque of the plain 2-D field times the true stack, mean over one ripple period, without our end-effect length."""
    return sum(em.solve(m, at, angle=per * i / n, temps={"magnet": magnet_C}, q=0.6)["torque_Nm"] for i in range(n)) / n * k2
line = h["kM_NmPerSqrtW"]
for C, curve in ((20, "torque_curve_20C"), (80, "torque_curve_80C")):
    for p in S[curve][::2]:
        at = p["I_pk_A"] * m["turns"] / m["parallel"]; t = T2d(at, C)
        hc = hand.motor(m, C, 20); lin = 1.5 * at * m["slots"] / 3 * 2 * hc["kw"] * hc["r_gap_mm"] * 1e-3 * L * 1e-3 * hc["B1_T"]     # straight line, no saturation
        row(f"torque at {at:.0f} ampere-turns, magnets {C} C", "N·m", lin if p is S[curve][0] else None, t, p["T_arkkio"], f"slot {p['slot_Jpk_A_mm2']:.0f} A/mm2 peak" + ("; hand value is the unsaturated line" if p is S[curve][0] else ""))
mm = em.motor_map(dict(m, sat_penalty=0)); k = lambda x: x
row("motor constant kM at 20 C", "N·m/sqrt(W)", h["kM_NmPerSqrtW"], mm["kM20"], S["kM_20C"], "ours carries our end-effect length and our end-turn shape; the second code is 2-D with its own end turn")
out = {"which": which, "rows": rows, "hand": {k: v for k, v in h.items() if isinstance(v, float)}, "second_kM_20C": S.get("kM_20C")}
(ROOT / f"analysis/em/compare_{which}.json").write_text(json.dumps(out, indent=1))
for q in rows: print(q)
bad = [q['quantity'] for q in rows if abs(q['gap_pct']) > 10]; print('over 10 %:', bad or 'none')
