"""python dense/assemble.py [--fast]: put the whole dense machine together from dense/out/*, and say what is wrong with it.
Counts the pieces, sums the mass, finds parts of different builders that run into each other and parts that touch nothing at all, and writes dense/state.json.
The builders' own overlaps are found by dense/run.py; here only pairs from two builders are asked, plus the touch test over everything (contact = 0.06 mm or closer)."""
import json, sys, time, collections
from kit import *
from pairs import pieces, clash
import slot
ACT = ["stator_core", "winding", "rotor", "stage_one", "stage_two", "output", "gear_housing", "motor_housing", "board", "wiring"]; LEGS = ["thigh", "thigh_fit", "shin", "shin_fit", "foot"]

def main():
    slot.take("build"); t = time.time(); subs = [s for s in ACT + LEGS if (OUT / s / "manifest.json").exists()]; miss = [s for s in ACT + LEGS if s not in subs]; miss and print("NOT BUILT YET:", ", ".join(miss)); P = []; st = dict(pieces={}, kinds={}, mass_g={}, triangles={})
    for s in subs:
        rows = load(s); P += pieces(rows); n = [len(r["places"]) for r in rows]; st["pieces"][s] = sum(n); st["kinds"][s] = len({r["kind"] for r in rows}); st["mass_g"][s] = round(sum(r["mass_g"] * k for r, k in zip(rows, n)), 2); st["triangles"][s] = sum(r["triangles"] * k for r, k in zip(rows, n))
    sheets = sum(len(r["places"]) for r in {id(p.r): p.r for p in P}.values() if r["sub"] == "stator_core" and r["material"] == "lamination"); T_ = sum(st["pieces"].values()); A_ = sum(st["pieces"].get(s, 0) for s in ACT)
    st["total"] = dict(pieces=T_, without_core_sheets=T_ - sheets, core_sheets=sheets, actuator_pieces=A_, actuator_without_core_sheets=A_ - sheets, kinds=sum(st["kinds"].values()), actuator_mass_g=round(sum(st["mass_g"].get(s, 0) for s in ACT), 1), leg_mass_g=round(sum(st["mass_g"].get(s, 0) for s in LEGS), 1), triangles=sum(st["triangles"].values()))
    for s in subs: print(f"  {s:14s} {st['pieces'][s]:6d} pieces {st['kinds'][s]:4d} kinds {st['mass_g'][s]:9.2f} g {st['triangles'][s]:10,d} triangles")
    print("  whole:", st["total"])
    if "--fast" not in sys.argv:
        C, lost, n_ = clash(P, ask=lambda a, b: a.r["sub"] != b.r["sub"], talk=True); bad = collections.Counter(); nm = lambda r: f"{r['sub']}.{r['name']}"
        for v, x, y in C: bad[tuple(sorted((nm(x), nm(y))))] += v
        loose = collections.Counter(nm(r) for r in lost); print(f"  {n_[0]:,} pairs asked, {n_[1]:,} known from before")
        st["overlaps_mm3"] = {f"{a} / {b}": round(v, 3) for (a, b), v in bad.most_common()}; st["touch_nothing"] = dict(loose.most_common())
        print(f"  {len(bad)} kinds of overlap between builders:"); [print(f"    {a} / {b}  {v:.3f} mm3") for (a, b), v in bad.most_common(60)]; print(f"  {sum(loose.values())} pieces touch nothing of the main body:", dict(loose.most_common(60)))
    st["seconds"] = round(time.time() - t, 1); (ROOT / "dense" / ("state.json" if OUT.name == "out" else f"state_{OUT.name[4:]}.json")).write_text(json.dumps(st, indent=1)); print(f"  {st['seconds']} s", flush=True)
if __name__ == "__main__": main()
