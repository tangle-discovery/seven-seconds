#!/usr/bin/env python3
"""Move the dials, get a different machine.

  python remix.py --name elbow --torque 90 --od 70 --length 60
  python remix.py --name hip   --torque 200 --od 95 --length 75 --hold 3 --bus 48

What happens: the cross-sections the big search already solved are scaled to your size, joined to gears that carry your torque, ranked by weight, and the lightest one that
holds your torque for --hold seconds is written to machines/NAME with a copy of the source beside it. There its field is solved again, it is drawn, weighed, heated and priced,
and every check runs on it. If your machine cannot work it says why and exits 1. The original is never touched.

Change something by hand afterwards: edit machines/NAME/design/knee.json, then  python machines/NAME/build.py --quick"""
import argparse, json, os, pathlib, shutil, subprocess, sys, time
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
ROOT = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(ROOT))
SKIP = shutil.ignore_patterns("__pycache__", "out", "robot", "*.glb", "*.step", "sections", "*.gz", "node_modules", "em_cache.json")
COPY = ["knee", "cad", "design", "tolerances", "analysis/hand", "analysis/thermal", "analysis/motion", "analysis/assembly", "analysis/cost", "analysis/bearing", "analysis/gear", "analysis/structure", "analysis/second/final2d_check.json", "analysis/buyable.json", "build.py"]
GEAR_KEYS = ("kind", "ratio", "material", "sun_bore_mm", "stage1", "stage2")

def tests(H, spec, mass_model):
    """What has to be true for the machine to be called working. (name, ok, sentence, blocks)"""
    v = {k: x["value"] for k, x in H.items()}; ck = ROOT_M / "cad/out/check.json"; C = json.loads(ck.read_text()) if ck.exists() else {}
    clash = [c for c in C.get("clashes", []) if not (len(c) > 4 and c[4])]
    return [("size", v["diameter_mm"] <= spec["od_mm"] + .01 and v["length_mm"] <= spec["length_mm"] + .01, f"{v['diameter_mm']:.1f} x {v['length_mm']:.1f} mm, allowed {spec['od_mm']} x {spec['length_mm']}", True),
     ("holds the peak", v["hold_still_s"] >= spec["peak_hold_s_min"], f"{spec['peak_torque_Nm']} N·m dead still for {v['hold_still_s']:.1f} s, wanted {spec['peak_hold_s_min']}", True),
     ("volts", v["volts_need"] <= spec["bus_V"] * 1.03, f"needs {v['volts_need']:.1f} V, bus {spec['bus_V']}", True), ("magnets", v["demag_margin"] >= 1.1, f"{v['demag_margin']:.2f} times the peak before they lose strength at 80 C", True),
     ("gears", v["gear_margin"] >= 1.0, f"lowest strength factor {v['gear_margin']:.2f}", True), ("walks cool", v["walk_copper_C"] < 100, f"{v['walk_copper_C']:.0f} C after two hours", True),
     ("walks on bent knees", v["crouch_copper_C"] < 140, f"{v['crouch_copper_C']:.0f} C after two hours, the copper's limit is 140", False),
     ("bearing, flat landing", v["bearing_flat"] >= 1.0, f"factor {v['bearing_flat']:.2f}", True), ("bearing, landing on the sole's edge", v["bearing_edge"] >= 1.0, f"factor {v['bearing_edge']:.2f}", False),
     ("weight against the model", abs(mass_model / v["mass_g"] - 1) < .08, f"drawn {v['mass_g']:.0f} g, the search expected {mass_model:.0f} g", False), ("parts clear each other", not clash, f"{len(clash)} pairs overlap", False)][: None if C else -1]

clean = lambda o: json.loads(json.dumps(o, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
def drawable(out, spec, n=5):
    """Keeps the machines the drawing can close: a bearing that fits and carries the landing, room for lugs, screws and walls."""
    sys.path.insert(0, str(ROOT / "cad")); from layout import mech_for, Layout
    good, bad = [], []
    for d in out:
        motor, gear = clean(d["motor"]), clean({k: d["gear_row"][k] for k in GEAR_KEYS if k in d["gear_row"]})
        try: mech = clean(mech_for(spec, motor, gear)); Layout({"version": 1, "name": "try", "motor": motor, "gear": gear, "mech": mech}, spec); d["draw"] = {"motor": motor, "gear": gear, "mech": mech}; good.append(d)
        except ValueError as e: bad.append(str(e))
        if len(good) >= n: break
    return good, bad

def nearest(job):
    """One dial moved step by step until a machine closes. Runs in its own process."""
    dial, key, steps, spec = job
    from knee import compose_all as C
    for f in steps:
        v = spec[key] * f; v = round(v) if key != "peak_hold_s_min" else round(v, 2); s = {**spec, key: v}
        good, _ = drawable(C.pick(s, None, {"hold_s": s["peak_hold_s_min"], "n": 6, "kinds": ("planetary2",), "sections": 24}), s, 1)
        if good: d = good[0]; return f"  {dial} {v:<6g} gives a {d['mass_kg'] * 1000:.0f} g machine that holds {s['peak_torque_Nm']:g} N·m for {d['still_s']:.1f} s in {s['od_mm']:g} x {d['len_total']:.0f} mm", True
    return f"  {dial}: no, not even at {v:g}", False

def advise(spec):
    """The nearest machines that do work, one dial moved at a time, so a refusal ends with a number to type."""
    from concurrent.futures import ProcessPoolExecutor
    print("\nMoving one number at a time until something fits (about half a minute):"); hit = 0
    jobs = [("--length", "length_mm", (1.08, 1.2, 1.4), spec), ("--od", "od_mm", (1.08, 1.2, 1.35), spec), ("--torque", "peak_torque_Nm", (.8, .6, .4), spec), ("--hold", "peak_hold_s_min", (.5, .25), spec), ("--robot", "robot_mass_kg", (.7, .4, .2), spec)]
    with ProcessPoolExecutor(min(5, os.cpu_count() or 2)) as pool:
        for line, ok in pool.map(nearest, jobs): print(line); hit += ok
    print("Change that number and run it again." if hit else "No single number does it: move two, --od and --length first.")

def main():
    global ROOT_M; sys.stdout.reconfigure(line_buffering=True)
    base = json.loads((ROOT / "design/spec.json").read_text()); p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--name", default="mine"); p.add_argument("--torque", type=float, default=base["peak_torque_Nm"], help="peak torque at the output, N·m"); p.add_argument("--od", type=float, default=base["od_mm"], help="outside diameter, mm"); p.add_argument("--length", type=float, default=base["length_mm"], help="longest allowed, mm")
    p.add_argument("--bus", type=float, default=base["bus_V"], help="bus volts"); p.add_argument("--hold", type=float, default=base["peak_hold_s_min"], help="seconds the peak must be held dead still, from walking warm"); p.add_argument("--speed", type=float, default=base["speed_no_load_rad_s"], help="top speed with no load, rad/s"); p.add_argument("--air", type=float, default=base["ambient_C"], help="air temperature, C")
    p.add_argument("--plain", action="store_true", help="only the engineering drawing, not every screw and wire"); p.add_argument("--robot", type=float, default=base["robot_mass_kg"], help="mass that lands on this joint, kg: it picks the output bearing. An arm joint carries far less than a knee"); p.add_argument("--sections", type=int, default=90, help="how many cross-sections to try"); p.add_argument("--choice", type=int, default=1, help="1 = lightest, 2 = the next one ..."); p.add_argument("--plan", action="store_true", help="only show the choices, build nothing"); a = p.parse_args()
    from knee import compose_all as C
    n = lambda x: int(x) if float(x).is_integer() else x
    spec = {**base, "peak_torque_Nm": n(a.torque), "od_mm": n(a.od), "length_mm": n(a.length), "bus_V": n(a.bus), "peak_hold_s_min": a.hold, "speed_no_load_rad_s": n(a.speed), "speed_at_peak_rad_s": round(base["speed_at_peak_rad_s"] * a.speed / base["speed_no_load_rad_s"], 3), "ambient_C": n(a.air), "robot_mass_kg": n(a.robot)}
    t = time.time(); print(f"Looking for {a.torque:g} N·m in {a.od:g} x {a.length:g} mm, {a.hold:g} s dead still, {a.bus:g} V ..."); out = C.pick(spec, None, {"hold_s": a.hold, "n": 24, "kinds": ("planetary2",), "sections": a.sections}); why = C.pick.last; out, cannot = drawable(out, spec)
    if not out:
        print(f"\nNothing fits. Of the designs tried, what stopped them: {json.dumps(why, ensure_ascii=False)}")
        if cannot: print(f"{len(cannot)} hold the torque but cannot be drawn. The nearest one says:\n  {cannot[0]}")
        advise(spec); return 1
    print(f"{why.get('tried', 0)} machines tried in {time.time() - t:.0f} s, {why.get('held', 0)} hold it long enough. The best:")
    for k, d in enumerate(out, 1): print(f"  {k}. {d['mass_kg'] * 1000:4.0f} g  {d['Nm_per_kg']:4.0f} N·m/kg  holds {d['still_s']:4.1f} s  {d['slots']}/{d['poles']} {d['mag_kind']}, stack {d['l_stack']:.1f} mm, {d['turns']} turns, gear {d['ratio']:.1f}:1, {d['len_total']:.0f} mm long, about ${d['cost']:.0f} each at 10,000")
    if a.plan: return 0
    d = out[min(a.choice, len(out)) - 1]; ROOT_M = ROOT / "machines" / a.name
    if ROOT_M.exists(): shutil.rmtree(ROOT_M) if (ROOT_M / "remix.json").exists() else sys.exit(f"{ROOT_M} is not one of mine; pick another --name")
    ROOT_M.mkdir(parents=True)
    (ROOT_M / "remix.json").write_text(json.dumps({"command": " ".join(sys.argv[1:]), "expected": clean({k: v for k, v in d.items() if not isinstance(v, (dict, list))})}, indent=1, ensure_ascii=False))
    for c in COPY:
        s = ROOT / c
        if s.is_dir(): shutil.copytree(s, ROOT_M / c, ignore=SKIP)
        elif s.exists(): (ROOT_M / c).parent.mkdir(parents=True, exist_ok=True); shutil.copy2(s, ROOT_M / c)
    (ROOT_M / "design/spec.json").write_text(json.dumps(spec, indent=1, ensure_ascii=False)); (ROOT_M / "design/knee.json").write_text(json.dumps({"version": 1, "name": a.name, "_kind": "computed: remix.py picked it from the search for the numbers in spec.json", **d["draw"]}, indent=1, ensure_ascii=False))
    print(f"\nBuilding choice {a.choice} in machines/{a.name}"); code = subprocess.call([sys.executable, "build.py", "--quick"], cwd=ROOT_M)
    r = report(a.name, spec, d["mass_kg"] * 1000, code)
    if r == 0 and not a.plain: dense(a.name)
    return r

def dense(name):
    """the same machine with every screw, wire, needle and chip, from the same builders' files (dense/sub), at the new size"""
    print(f"\nNow every piece of it, down to the needles and the chips (about four minutes; --plain leaves this out)"); env = {**os.environ, "DENSE_DESIGN": f"machines/{name}/design", "DENSE_BUILD": "2"}
    code = subprocess.call([sys.executable, "dense/build.py", "--quick"], cwd=ROOT, env=env); out = ROOT / "dense" / f"out_{name}"; to = ROOT_M / "dense"; to.mkdir(exist_ok=True)
    for f, g in ((out / "glb/whole.glb", "whole.glb"), (ROOT / "dense" / f"parts_{name}.csv", "parts.csv"), (ROOT / "dense" / f"state_{name}.json", "state.json")):
        if f.exists(): shutil.copy2(f, to / g)
    act = "stator_core,winding,rotor,stage_one,stage_two,output,gear_housing,motor_housing,board,wiring"
    subprocess.call([sys.executable, "dense/look.py", act, str(to / "cut.png"), "--view", ".6,-.8,.7", "--cut", "-100,-10"], cwd=ROOT, env=env)
    print(f"  Every piece: machines/{name}/dense/whole.glb, parts.csv and cut.png" if not code else f"  Some subsystems could not follow the new size, see the lines above. The machine itself stands in machines/{name}/cad/out.")

def report(name, spec, mass_model, code):
    f = ROOT_M / "design/headline.json"; mine = json.loads(f.read_text())["numbers"] if f.exists() and not code else None
    if not mine: print(f"\n{name} does not work: a step failed, see above and machines/{name}/build/log/"); return 1
    ours = json.loads((ROOT / "design/headline.json").read_text())["numbers"]; T = tests(mine, spec, mass_model); bad = [x for x in T if not x[1] and x[3]]
    L = [f"# {name}", "", f"Made by `python remix.py {json.loads((ROOT_M / 'remix.json').read_text())['command']}`", "", "| | yours | the knee | |", "|---|---|---|---|"]
    for k, x in mine.items():
        if x["kind"] == "published" or isinstance(x["value"], str): continue
        L.append(f"| {k} | {x['value']:.4g} {x['unit']} | {ours[k]['value']:.4g} | {x['what']} |" if k in ours else f"| {k} | {x['value']:.4g} {x['unit']} | | {x['what']} |")
    L += ["", "## Checks", ""] + [f"- {'pass' if ok else 'FAIL' if hard else 'weak'}: {n}. {s}" for n, ok, s, hard in T]; (ROOT_M / "README.md").write_text("\n".join(L) + "\n")
    print(); [print(f"  {'pass' if ok else 'FAIL' if hard else 'weak'}  {n}: {s}") for n, ok, s, hard in T]
    sw = ROOT / "page/swap.py"
    if sw.exists() and subprocess.call([sys.executable, str(sw), "--machine", str(ROOT_M), "--out", str(ROOT_M / "page.html")]) == 0: print(f"\n  See it: open machines/{name}/page.html")
    print(f"  Files: machines/{name}/README.md, cad/out/knee.step, cad/out/knee.glb, parts.csv, build.json"); print(f"\n{name} {'WORKS on paper' if not bad else 'DOES NOT WORK: ' + ', '.join(x[0] for x in bad)}"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main())
