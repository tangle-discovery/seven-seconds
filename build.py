#!/usr/bin/env python3
"""Rebuilds the machine in this folder from design/spec.json and design/knee.json. ./build.sh calls it; remix.py calls it in a machine's own folder.

  python build.py            everything (about 15 minutes)
  python build.py --quick    drawing, heat, strength, cost and headline numbers (a few minutes)
  python build.py --only cad,headline
  python build.py --list

Every step is a script you can run alone. Its full output goes to build/log/. The first step that fails is named at the end and the exit code is 1."""
import json, os, pathlib, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
ROOT = pathlib.Path(__file__).resolve().parent; LOG = ROOT / "build/log"; PY = sys.executable
STEPS = [  # name, what it makes, command, in --quick, must work for the rest
 ("hand", "the closed-form sheet, no solver", [PY, "analysis/hand/hand.py"], True, False),
 ("cad", "every part, STEP and GLB, masses, interference", [PY, "cad/build.py"], True, True),
 ("joints", "pins, screws, dowels and glue against the fall", [PY, "cad/joints.py"], True, False),
 ("massmodel", "the search's mass model against the drawing", [PY, "-m", "knee.actuator"], False, False),
 ("headline", "every headline number from its source", [PY, "-m", "knee.headline", "--write"], True, True),
 ("motion", "walk, squat, fall", [PY, "-m", "knee.motion"], False, False),
 ("thermal", "heat through a walk, a shift and a hold", [PY, "analysis/thermal/build.py"], True, False),
 ("pull", "what the magnets do to the hand that fits the rotor", [PY, "analysis/assembly/pull.py"], True, False),
 ("assembly", "build.json: order, waits, tools", [PY, "analysis/assembly/build.py"], True, False),
 ("cost", "parts.csv", [PY, "analysis/cost/parts.py"], True, False),
 ("tolerances", "gap, play, fits, ripple", [PY, "tolerances/stack.py"], True, False),
 ("rows", "our own numbers in frontier.jsonl", [PY, "analysis/history/rows.py"], False, False),
 ("three_ways", "hand, our code and a second code side by side", [PY, "analysis/three_ways.py"], False, False),
 ("dense", "the whole machine with every piece, GLB for each subsystem", [PY, "dense/build.py", "--quick"], False, False),
 ("weigh", "the knee weighed twice, drawing against pieces", [PY, "dense/weigh.py"], False, False),
 ("page", "page/index.html, one file", ["node", "page/build.mjs"], False, False),
]

def run(name, cmd):
    LOG.mkdir(parents=True, exist_ok=True); t = time.time()
    with open(LOG / f"{name}.txt", "w") as f: code = subprocess.call(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "PYTHONPATH": str(ROOT)})
    return code, time.time() - t

TOGETHER = ("motion", "thermal", "pull", "tolerances")      # these read the design and the drawing and nothing of each other's, so they run side by side
def main(a):
    quick = "--quick" in a; only = a[a.index("--only") + 1].split(",") if "--only" in a else None
    if "--list" in a:
        for s in STEPS: print(f"  {s[0]:11s} {'quick' if s[3] else '     '}  {s[1]}")
        return 0
    bad = []; t0 = time.time(); early = {}; pool = ThreadPoolExecutor(3)
    todo = [x for x in STEPS if not (only and x[0] not in only or (quick and not x[3] and not only)) and ((ROOT / x[2][1]).exists() or x[2][1] == "-m")]
    for name, what, cmd, q, must in todo:
        if cmd[0] == "node":
            if not shutil.which("node"): print(f"  {name:11s} skipped: node is not installed, page/index.html stays as it came"); continue
            if not (ROOT / "page/node_modules").exists(): subprocess.call(["npm", "ci", "--silent"], cwd=ROOT / "page")
        more = lambda n: ["--quick"] if quick and n in ("cad", "pull") else []
        if name in TOGETHER and not early: early = {x[0]: pool.submit(run, x[0], x[2] + more(x[0])) for x in todo if x[0] in TOGETHER}
        print(f"  {name:11s} {what} ...", end="", flush=True); code, dt = early[name].result() if name in early else run(name, cmd + more(name)); print(f" {'done' if not code else 'FAILED'} {dt:.0f} s", flush=True)
        if code:
            tail = (LOG / f"{name}.txt").read_text().strip().splitlines()[-6:]; print("      " + "\n      ".join(tail)); bad.append(name)
            if must: break
    print(f"  {time.time() - t0:.0f} s." + (f" Failed: {', '.join(bad)}. Read build/log/{bad[0]}.txt" if bad else " All steps ran.")); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
