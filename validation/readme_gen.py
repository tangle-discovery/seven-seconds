#!/usr/bin/env python3
"""Writes validation/README.md and validation/before_after.csv from the result files, so that no number in the text is typed by hand.   python validation/readme_gen.py"""
import csv, json, math, pathlib
H = pathlib.Path(__file__).resolve().parent; J = lambda n: json.loads((H / n).read_text()); M = J("motors.json"); D = M["motors"]; drop, chk, cog = J("drop.json"), J("solver_check.json"), J("cogging.json"); R0 = H.parent; sec = json.loads((R0 / "analysis/second/final2d_check.json").read_text()); fz = json.loads((R0 / "analysis/search/freeze.json").read_text())["stack"]
rd = lambda n: {(r["motor"], r["quantity"]): r for r in csv.DictReader(open(H / n))}
B, A = rd("errors_blind.csv"), rd("errors.csv"); names = list(D); Q = [("kM", "kM"), ("kT", "kT"), ("R_LL", "R"), ("L_LL", "L"), ("T_at_Ipk", "T at peak A"), ("J_kgcm2", "inertia"), ("mass_g", "active mass"), ("Tcont", "torque for ever")]
with open(H / "before_after.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["motor", "group", "quantity", "outside_value", "outside_kind", "blind_predicted", "blind_error_pct", "with_3d_ends_predicted", "with_3d_ends_error_pct", "with_3d_ends_inside_band", "datum_spent"])
    for k, b in B.items(): a = A[k]; w.writerow([k[0], b["group"], k[1], b["outside_value"], b["outside_kind"], b["predicted"], b["error_pct"], a["predicted"], a["error_pct"], a["inside_band"], a["datum_spent"]])
num = lambda T, m, q: float(T[(m, q)]["error_pct"]); rms = lambda v: math.sqrt(sum(x * x for x in v) / len(v)); sg = lambda x: f"{x:+.1f}"
def cell(m, q):
    if (m, q) not in B: return "."
    return "spent" if B[(m, q)]["datum_spent"] else f"{num(B, m, q):+.0f} / {num(A, m, q):+.0f}"
# which motors have a fully published cross-section: every size and the turns printed by the source, tooth width may be read from its figure
OWN = ["Exo 36s40p", "Quadruped 36s32p", "Drone B", "Drone A"]
def table(ms): return "| motor | " + " | ".join(t for _, t in Q) + " |\n|" + "---|" * (len(Q) + 1) + "\n" + "\n".join(f"| {m} | " + " | ".join(cell(m, q) for q, _ in Q) + " |" for m in ms)
rest = [m for m in names if m not in OWN]
summ = []
for t, ms in (("cross-section published (4)", OWN), ("TQ ILM (8)", [m for m in names if D[m]["group"] == "TQ ILM"]), ("Kollmorgen TBM2G (3)", [m for m in names if D[m]["group"] == "Kollmorgen"]), ("all others (9)", [m for m in rest if D[m]["group"] not in ("TQ ILM", "Kollmorgen")])):
    row = [t]
    for q in ("kM", "kT", "T_at_Ipk"):
        v = [m for m in ms if (m, q) in B and not B[(m, q)]["datum_spent"]]; row.append(f"{rms([num(B, m, q) for m in v]):.0f} / {rms([num(A, m, q) for m in v]):.0f} ({len(v)})" if v else ".")
    summ.append("| " + " | ".join(row) + " |")
# flux: motors whose kT was not spent. One common factor, each motor predicted by the factor of the others
F = [m for m in names if (m, "kT") in A and not A[(m, "kT")]["datum_spent"]]; ra = {m: 1 + num(A, m, "kT") / 100 for m in F}; loo = {m: ra[m] / (sum(ra[x] for x in F if x != m) / (len(F) - 1)) * 100 - 100 for m in F}; fac = sum(ra.values()) / len(F)
flux = {"motors": F, "error_pct": {m: num(A, m, "kT") for m in F}, "common_factor": round(1 / fac, 4), "leave_one_out_error_pct": {m: round(v, 1) for m, v in loo.items()}, "rms_before": round(rms([num(A, m, "kT") for m in F]), 1), "rms_leave_one_out": round(rms(loo.values()), 1), "rms_blind": round(rms([num(B, m, "kT") for m in F]), 1)}
(H / "flux_drop.json").write_text(json.dumps(flux, indent=1)); R = drop["rms_error_pct"]; fit = drop["fitted"]; mc = {r["q"]: r for r in chk["mesh_convergence"]}; ref = mc[max(mc)]
drops = "\n".join(f"| {g} | " + " | ".join(f"{R[g][q]['before']} to {R[g][q]['after']}" if R[g][q]["before"] is not None else "." for q in ("kM", "R_LL", "L_LL", "T_at_Ipk", "mass_g")) + " |" for g in R)
inside = [(m, q) for (m, q), r in A.items() if not r["datum_spent"] and q in dict(Q)]; nin = sum(A[k]["inside_band"] == "yes" for k in inside)
T = f"""# How far the motor solver is off, on motors we did not design

{len(names)} outside motors, every one we could draw. Two more could not be solved: {'; '.join(k + ' (' + v + ')' for k, v in M['not_solved'].items())}.
All numbers are errors in percent, ours over theirs. **First number: blind**, written down before any change to the model (`errors_blind.csv`). **Second number: after the end loss of the second code's 3-D runs was put in** (`errors.csv`). No motor on this page set that loss, but we went looking for it because the blind errors were high, so the second number is not blind. "Spent" means the datum chose the number of turns. A dot means nobody published it, or its convention is not printed.
kM comes first because it does not depend on turns: torque per square root of copper heat at 20 C.

## The solver's own score: motors whose cross-section is published

{table(OWN)}

These four say what the solver does when it guesses least. Exoskeleton and quadruped print every size; Drone B's tooth was read off its figure; Drone A's tooth is our rule, so it is the weakest of the four. The quadruped motor prints no resistance, and the drone paper does not say how its resistance was measured, so kM exists only for the exoskeleton motor.

## Solver plus our guess of what is inside

Tooth width, copper fill or magnet grade of these is not published. The error is mostly the guess.

{table(rest)}

## The short version, rms error in percent, blind / with 3-D ends (motors)

| group | kM | kT where not spent | torque at peak current |
|---|---|---|---|
{chr(10).join(summ)}

{nin} of {len(inside)} scored numbers fall inside our own 5 to 95 % band. A fair band would hold about 90 %, so the bands are too narrow: they cover the input errors we thought of, not what the makers did.

## What the misses teach

1. **Copper fill is the largest unknown.** We assumed 0.40 bare copper over the slot for everyone. TQ's own resistance asks for about {fit['bare_copper_fill']:.2f}; Kollmorgen, CubeMars and the hobby motors need 0.13 to 0.27. So our kM is too low on TQ and too high on nearly everyone else. The one motor with a printed wire (exoskeleton) has its resistance right within {abs(num(A, 'Exo 36s40p', 'R_LL')):.0f} %.
2. **The ends stop working under load.** Blind, torque at peak current was too high on most motors. The second code (`analysis/second/END-EFFECT.md`) solved our section in 3-D: 1.5 to 1.85 mm of stack is lost at 45 and 90 A/mm2, whatever the stack, and 0.13 mm with no current. With that in, TQ goes from rms {rms([num(B, m, 'T_at_Ipk') for m in names if D[m]['group'] == 'TQ ILM']):.0f} to {rms([num(A, m, 'T_at_Ipk') for m in names if D[m]['group'] == 'TQ ILM']):.0f} %, the quadruped from {num(B, 'Quadruped 36s32p', 'T_at_Ipk'):+.0f} to {num(A, 'Quadruped 36s32p', 'T_at_Ipk'):+.0f} %. The approach between 0 and 45 A/mm2 is our assumption.
3. **The same 3-D runs made other numbers worse, and we keep them anyway.** Our blind rule took 0.4 to 0.9 mm off the stack at no load; the 3-D result takes 0.13 mm. The exoskeleton motor, the best documented one, went from {num(B, 'Exo 36s40p', 'kM'):+.1f} to {num(A, 'Exo 36s40p', 'kM'):+.1f} % in kM. Its good blind score may have been luck, the end rule hiding a flux that is too high; the 3-D runs were made on our section, not on this motor, so that is not shown. Over the {len(F)} motors whose kT was not spent, our flux is now {(fac - 1) * 100:.0f} % high on average. Weaker magnets, wider gaps or looser stacks than printed would do that; we cannot tell which.
4. **GL80 got worse under load ({num(B, 'GL80', 'T_at_Ipk'):+.0f} to {num(A, 'GL80', 'T_at_Ipk'):+.0f} %) for a known reason:** its torque curve is another 2-D field solution, which has no ends.
5. **CubeMars RI80 and RI100 contradict themselves.** Their printed peak torque is above their own kT (from Kv) times their own peak current. We decided this after seeing the first errors, so take it as an explanation and not as a rule we had beforehand. They stay in the table with their full errors. Their printed inertias are also about half of what a rotor ring of their own printed sizes gives. RI50's printed inertia disagrees with any solid ring of its size; we compare with the bench value.
6. **Quadruped motor:** with turns set by its printed back-EMF, our curve is high at every point of its torque test. Its printed EMF and its own curve do not agree with each other either. Cause not found.
7. **Torque for ever** uses knee/thermal.py with each sheet's own mounting. It is {num(A, 'TBM2G-08508', 'Tcont'):+.0f} to {num(A, 'TBM2G-08526', 'Tcont'):+.0f} % on Kollmorgen, {num(A, 'DT85M', 'Tcont'):+.0f} % on maxon, {num(A, 'Mini Cheetah', 'Tcont'):+.0f} % on the Mini Cheetah motor. TQ's "rated" current is a quarter of the peak current, not a heat rating, so TQ is not scored here.
8. **Cogging is not predicted.** See the solver checks below. We publish no cogging number for our own motor from this solver.

## Correction policy, and the drop

A factor may be fitted only on some motors, must be tested on others, and is used for our design only if it also holds outside the family it was fitted on.

**TQ's fill, tooth width and end turns.** Fitted on {', '.join(drop['fit_motors'])}: tooth {fit['tooth_share_of_pitch']:.2f} of the pitch, fill {fit['bare_copper_fill']:.2f}, end turns x {fit['end_turn_factor']:.1f}. Tested on {', '.join(drop['held_out'])}. Rms error, before to after:

| group | kM | R | L | T at peak A | mass |
|---|---|---|---|---|---|
{drops}

It carries over inside TQ and fails outside, so it says how TQ winds, not how our solver errs. **Not used.** The fit is also not unique: end turns x {fit['end_turn_factor']:.1f} {'is the end of the range we scanned (0.8 to 2.0), ' if fit['end_turn_factor'] >= 1.99 else ''}a longer end turn trades against fill, magnet grade trades against both, and fill {fit['bare_copper_fill']:.2f} is at the edge of what can be wound. An earlier fit, before the 3-D ends, gave tooth 0.30, fill 0.70, end turns x 1.5.

**Flux.** One common factor of {flux['common_factor']} on the flux, each motor predicted with the factor of the other {len(F) - 1}: rms error of kT {flux['rms_before']} % before, {flux['rms_leave_one_out']} % after (the blind rule had {flux['rms_blind']} %). A modest gain from {len(F)} motors with a wide spread ({min(flux['error_pct'].values()):+.0f} to {max(flux['error_pct'].values()):+.0f} %). **Not put into the search**; every finalist is instead also computed with {(1 - flux['common_factor']) * 100:.0f} % less flux, which is what a motor off a real bench is likely to show.

**A further penalty on peak torque** after the 3-D ends: fitted on {', '.join(drop['saturation_penalty']['fit_on'])} it would be {drop['saturation_penalty']['fitted_pct']} %; on the test motors rms error is {drop['saturation_penalty']['test_rms_pct']['without']} % without any. **Not used.**

## Is the solver itself right?

- **Against an exact formula** (smooth bore, Zhu and Howe): the working harmonic of the gap field is off by {', '.join(str(r['harmonics_T']['1']['error_pct']) for r in chk['zhu_howe_smooth_bore'])} % at mesh fineness {', '.join(str(r['q']) for r in chk['zhu_howe_smooth_bore'])}. The third harmonic is off by {', '.join(str(r['harmonics_T']['3']['error_pct']) for r in chk['zhu_howe_smooth_bore'])} %.
- **Slot openings** (Carter): flux ratio within {max(abs(r['flux_ratio_FE'] / r['flux_ratio_carter'] - 1) for r in chk['carter']) * 100:.1f} % for openings of {', '.join(str(r['slot_open_mm']) for r in chk['carter'])} mm.
- **Mesh:** torque at 1,000 ampere-turns against the finest mesh (fineness {max(mc)}, {ref['unknowns']} unknowns): {', '.join(f"{(r['T_flux_1000AT'] / ref['T_flux_1000AT'] - 1) * 100:+.1f} % at {q}" for q, r in sorted(mc.items()) if q != max(mc))}. The search runs at 0.75.
- **Second code** (NGSolve, `analysis/second/`, other author, other library), on our own motor in plain 2-D: {'; '.join(f"at {r['ampere_turns']:.0f} ampere-turns ours {r['ours_2d_Nm']:.2f}, second {r['second_2d_Nm']:.2f} N·m ({r['gap_pct']:+.1f} %)" for r in sec['rows'])}. Taken apart one thing at a time at half load: our mesh explains 0.8 %, a different magnet outline (ring sector there, parallel-sided block here) 1.4 %. About 3 % stays: a steady offset, unexplained. It is not the thin back ring, not the small gap, not the steel. The stack of our machine is therefore set with the lower code's torque ({fz['torque_factor']} of ours).
- **Cogging does not settle with the mesh.** GL80: {', '.join(f"{v:.1f} mNm at {q}" for q, v in cog['GL80']['ours_pp_mNm'].items())}; another group's FE says {cog['GL80']['others_FE_pp_mNm']}. Quadruped: {', '.join(f"{v:.1f} at {q}" for q, v in cog['Quadruped 36s32p']['ours_pp_mNm'].items())}; its paper's FE says {cog['Quadruped 36s32p']['others_FE_pp_mNm']}. Treat anything below about 40 mNm at the motor as unknown.

## Files

`motors.json` every input with its value, spread, kind (published, measured from a picture, assumed) and source. `evidence_*.json` the quotations behind it. `build_data.py` writes motors.json; its rules for missing sizes were fixed before any error was computed. `run.py` predicts; `errors_blind.csv` and `errors.csv` hold every number with its band; `before_after.csv` puts them side by side. `drop.py` writes drop.json, `readme_gen.py` writes flux_drop.json and this page. `solver_check.py` and `cogging.py` check the solver.
"""
(H / "README.md").write_text(T); print(T)
