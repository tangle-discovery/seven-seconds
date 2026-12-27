#!/usr/bin/env python3
"""Cogging and torque ripple of the motor in design/knee.json, in N·m at the knee, and what uneven tooth joints and an off-centre rotor add.   python analysis/em/ripple.py     writes ripple.json
2-D fields, whole circle where a fault breaks the fourfold symmetry, one sector otherwise (same answer, checked), magnets at 80 C, current following the rotor as a perfect sine, 36 rotor positions over one pole pitch. Torque is read from the vector
potential on two rings in the gap. Three loads: no current, and the ampere-turns of 40 and 140 N·m. At the knee = at the motor x gear ratio, nothing taken off for friction.
Not in it: skewed or uneven magnets, current error of the drive, currents circling between the two parallel paths, damage at cut tooth edges, the ends of the stack."""
import json, math, os, pathlib, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); OUT = ROOT / "analysis/em/ripple.json"
import numpy as np
J, LO, HI = .02, .005, .05                          # joint air mm: the design's, and the maker's range (assumed)
E99, EMAX = .014, .030                              # rotor beside the stator's axis: 1 build in 100 and worst case, tolerances/stack.json
def rnd(seed): return [round(float(x), 4) for x in np.random.default_rng([20261224, seed]).uniform(LO, HI, 24)]
CASES = {
 "perfect, all joints 0.02 mm": {}, "no joints at all": {"yoke_joint_mm": 0},
 "one joint 0.05, the rest 0.01 mm": {"yoke_joint_mm": [.05] + [.01] * 23}, "joints at random 0.005 to 0.05 mm, draw 1": {"yoke_joint_mm": rnd(1)}, "joints at random, draw 2": {"yoke_joint_mm": rnd(2)}, "joints at random, draw 3": {"yoke_joint_mm": rnd(3)},
 "stator 0.014 mm off": {"stator_off_mm": E99}, "stator 0.030 mm off": {"stator_off_mm": EMAX}, "rotor 0.030 mm off its own axis": {"rotor_off_mm": EMAX},
 "random joints 1, stator and rotor each 0.030 mm off": {"yoke_joint_mm": rnd(1), "stator_off_mm": EMAX, "rotor_off_mm": EMAX}}
def job(a):
    name, d, q, kn, NI, m, L = a; from knee import em
    t0 = time.process_time(); s = em.Section(dict(m, whole=any(isinstance(v, list) or k.endswith("off_mm") for k, v in d.items()), **d), 80., q); M = s.mesh; n = M.ring // M.P if M.t == 1 else M.ring * M.t // M.P; st = max(1, n // 36); T = []
    for i in range(0, n, st): s.solve(NI, i, tol=1e-6); T.append(s.torque_harmonic() * L)
    return name, q, kn, M.nf, [float(x) for x in T], round(time.process_time() - t0)
def main():
    import multiprocessing as mp
    from knee import em, gear
    k = json.loads((ROOT / "design/knee.json").read_text()); m = k["motor"]; ev = gear.evaluate(k["gear"], 140.0); r = em.motor_map(dict(m, turns=1, parallel=1)); L = (m["stack_mm"] + em.end_effect_mm(m)) * 1e-3; i = k["gear"]["ratio"]
    loads = {0: 0., **{T: float(np.interp(gear.motor_torque(ev, float(T), 0.0), r["curve_T80_Nm"], r["curve_NI"])) for T in (40, 140)}}; print("ampere-turns", loads, flush=True)
    N = list(CASES); sym = N[:2]; todo = [(n, q, kn) for q in (1.0, 1.5, 2.0, 2.5) for n in sym for kn in loads if q < 2.5 or not kn]
    todo += [(n, 1.0, kn) for kn in (0, 140, 40) for n in N[2:]] + [(n, 1.5, 0) for n in N[2:]] + [(n, 1.5, 140) for n in (N[2], N[3], N[7], N[9])] + [(n, 2.0, 0) for n in (N[3], N[7])]
    R = {"_what": __doc__, "kind": "computed", "design": k["name"], "version": k["version"], "ratio": i, "ampere_turns": {str(a): round(b, 1) for a, b in loads.items()}, "_keys": "mesh fineness > case > N·m at the knee", "mesh": {}}
    with mp.get_context("spawn").Pool(3) as P:
        for name, q, kn, nf, T, sec in P.imap_unordered(job, [(n, CASES[n], q, kn, loads[kn], m, L) for n, q, kn in todo]):
            F = np.abs(np.fft.rfft(T)) * 2 / len(T) * 1e3
            z = {"mean_motor_Nm": round(float(np.mean(T)), 4), "pp_motor_mNm": round(float(np.ptp(T)) * 1e3, 2), "pp_knee_Nm": round(float(np.ptp(T)) * i, 3), "pp_pct_of_mean": round(float(np.ptp(T) / np.mean(T)) * 100, 2) if kn else None, "amplitude_mNm_by_order_per_turn": {str(28 * h): round(float(F[h]), 2) for h in (1, 2, 3, 4, 6, 12)}, "positions": len(T), "unknowns": nf, "motor_Nm": [round(x, 5) for x in T]}
            R["mesh"].setdefault(str(q), {}).setdefault(name, {})[str(kn)] = z; print(q, name, "|", kn, "|", z["pp_motor_mNm"], "mNm", z["pp_knee_Nm"], "Nm", z["amplitude_mNm_by_order_per_turn"], sec, "cpu s", flush=True); OUT.write_text(json.dumps(R, indent=1, ensure_ascii=False))
if __name__ == "__main__": main()
