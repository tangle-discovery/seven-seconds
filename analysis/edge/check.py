#!/usr/bin/env python3
"""Works three points of the front again from the field maps and compares with front.json. Exit 1 if one moved by more than 1 %.   python analysis/edge/check.py"""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); import run; C = run.C
F = json.loads((HERE / "front.json").read_text()); recs = {(r["round"], r["i"]): r for r in C.sections()[0]}; bad = 0
for t in ("1", "5", "20"):
    x = F["seconds"].get(t)
    if not x: continue
    rows = run.machines([recs[tuple(x["section"])]], C.SPEC, (x["asked_ratio"],)); m, a = run.least(rows, float(t)); d = m / x["mass_g"] - 1; bad += abs(d) > .01
    print(f"{t} s: front.json {x['mass_g']} g, again {m:.1f} g ({100 * d:+.2f} %)")
sys.exit(1 if bad else 0)
