#!/usr/bin/env python3
"""Cogging needs a finer mesh than torque: the slot effects cancel to a thousandth of the gap stress. Two motors solved by others in FE with published cross-sections, against ours at three densities. Writes cogging.json."""
import json, os, pathlib, sys
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.path.insert(0, str(H.parent))
from knee import em
import numpy as np, run
D = json.loads((H / "motors.json").read_text())["motors"]; out = {}
for n in ("GL80", "Quadruped 36s32p"):
    m = {k: v for k, v in run.inputs(D[n]).items() if k[0] != "_"}; L = (m["stack_mm"] + em.end_effect_mm(m)) * 1e-3; r = {"others_FE_pp_mNm": D[n]["targets"]["cogging_pp_other_FE"][0] * 1e3, "ours_pp_mNm": {}}
    for q in (1.0, 1.5, 2.0, 3.0):
        s = em.Section(m, 20., q); N = s.mesh.cog_steps; st = max(1, N // 6); w = []
        for i in range(0, N, st): s.solve(0, i, tol=1e-7); w.append(s.torque_harmonic() * L * 1e3)
        r["ours_pp_mNm"][q] = round(float(np.ptp(w)), 2)
    out[n] = r; print(n, r, flush=True)
json.dump(out, open(H / "cogging.json", "w"), indent=1)
