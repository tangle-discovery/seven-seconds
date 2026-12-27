#!/usr/bin/env python
"""python cad/sweep.py [names] [--layout-only] [--check]     rebuilds the knee for other sizes, stacks, ratios and tooth counts, and writes cad/out/sweep.json and cad/sweep.md
The first three are whole machines: motor and gear come from the search, exactly as remix.py asks for them. The other ten move one number of the knee.
Every variant goes through the same code as the real one: mech block picked by layout.mech_for, guard, every solid built and tested for being closed, masses. --check adds the interference check.
In the other ten the motor is scaled from design/knee.json by hand, so they prove that the drawing moves; they are not good motors."""
import copy, json, pathlib, sys, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from layout import Layout, ROOT, load, mech_for, package, ring1_limit, ring2_limit
OUT = ROOT / "cad/out"

def motor(k, od, stack, slots=None, poles=None):
    """Cross-section scaled with the diameter; air gap, liner, tips and wire stay."""
    m = copy.deepcopy(k["motor"]); f = (od - 3.0) / m["stator_od_mm"]; sl, p = slots or m["slots"], poles or m["poles"]
    for n in ("stator_od_mm", "stator_id_mm"): m[n] = round(m[n] * f, 2)
    m["rotor_od_mm"] = round(m["stator_id_mm"] - 2 * m["gap_mm"], 2); t = m["magnet_t_mm"] + m["back_iron_mm"] * (f * m["poles"] / p if p != m["poles"] else 1); m["rotor_id_mm"] = round(m["rotor_od_mm"] - 2 * t, 2)
    m["back_iron_mm"] = round(t - m["magnet_t_mm"], 3); q = f * m["slots"] / sl; m["tooth_w_mm"] = round(m["tooth_w_mm"] * q, 2); m["yoke_t_mm"] = round(max(1.35, m["yoke_t_mm"] * f * m["poles"] / p), 2)      # under 1.35 the joint spigot beside the coils gets thin
    m["magnet_len_mm"] = round(stack + 0.6, 2); m["stack_mm"] = float(stack); m["slots"], m["poles"] = sl, p
    return m

def gears(k, spec, m, ratio, pick=0):
    """A row from the gear search that fits this motor's bore and this diameter."""
    g = package("gear"); rows = g.options("planetary2", ratio, peak_torque_Nm=spec["peak_torque_Nm"], od_limit_mm=ring2_limit(spec["od_mm"]), inner_od_limit_mm=ring1_limit(m["rotor_id_mm"]), n=8); why = []
    for i, r in enumerate(rows[pick:] + rows[:pick]):
        try: return r, mech_for(spec, m, r)
        except ValueError as e: why.append(str(e))
    raise ValueError(f"no gear of ratio {ratio} fits: {why[-1] if why else 'the search gave none'}")

import assembly, build, check as clash, joints          # taken now, from cad/: the search below puts the top of the repository first, where another build.py lives

def searched(spec):
    """The lightest machine of the search that holds its peak long enough and that the drawing can close: (motor, gear, mech)."""
    sys.path.insert(0, str(ROOT)) if str(ROOT) not in sys.path else None
    from knee import compose_all as C
    clean = lambda o: json.loads(json.dumps(o, default=lambda x: x.item() if hasattr(x, "item") else str(x))); why = []
    for d in C.pick(spec, None, {"hold_s": spec["peak_hold_s_min"], "n": 24, "kinds": ("planetary2",), "sections": 90}):
        m, g = clean(d["motor"]), clean({k: d["gear_row"][k] for k in ("kind", "ratio", "material", "sun_bore_mm", "stage1", "stage2") if k in d["gear_row"]})
        try: return m, g, clean(mech_for(spec, m, g)), d["peak_s"]
        except ValueError as e: why.append(str(e))
    raise ValueError(why[0] if why else f"the search holds nothing: {json.dumps(C.pick.last, ensure_ascii=False)}")

# name: (peak N·m, od, length limit, mass of the robot that lands on it, kg)
MACHINES = {"60 N·m in 62 x 60, 10 kg robot": (60, 62, 60, 10), "90 N·m in 70 x 60": (90, 70, 60, 45), "200 N·m in 100 x 75": (200, 100, 75, 45)}
# name: (peak N·m, od, length limit, stack, ratio, slots, poles, which row)
WANT = {
    "small 90 N·m in 70 x 60": (90, 70, 60, 16, 24, None, None, 0),
    "the knee's spec, picked afresh": (140, 80, 70, 18, 24, None, None, 0),
    "large 200 N·m in 95 x 75": (200, 95, 75, 20, 25, None, None, 0),
    "stack 14 mm": (140, 80, 70, 14, 24, None, None, 0),
    "stack 24 mm": (140, 80, 70, 24, 24, None, None, 0),
    "ratio 19": (140, 80, 70, 20, 19, None, None, 0),
    "ratio 29": (140, 80, 70, 16, 29, None, None, 0),
    "other teeth, same ratio": (140, 80, 70, 18, 24, None, None, 3),
    "36 slots 42 poles": (140, 80, 70, 18, 24, 36, 42, 0),
    "84 mm outside": (140, 84, 70, 17, 25, None, None, 0),
}

def one(name, base, solids=True, check=False):
    k, s = copy.deepcopy(base); hold = None
    if name in MACHINES:
        T, od, lim, kg = MACHINES[name]; s.update(peak_torque_Nm=T, od_mm=od, length_mm=lim, robot_mass_kg=kg); t0 = time.time(); m, g, me, hold = searched(s); st = m["stack_mm"]; found = time.time() - t0
    else: T, od, lim, st, ra, sl, po, pk = WANT[name]; s.update(peak_torque_Nm=T, od_mm=od, length_mm=lim); m = motor(k, od, st, sl, po); g, me = gears(k, s, m, ra, pk); found = 0
    t0 = time.time(); L = Layout(dict(motor=m, gear=g, mech=me), s)
    row = dict(peak_Nm=T, od_mm=od, stack_mm=st, slots=m["slots"], poles=m["poles"], ratio=round(g["ratio"], 2), teeth1=[g["stage1"][n] for n in ("z_sun", "z_planet", "z_ring")], teeth2=[g["stage2"][n] for n in ("z_sun", "z_planet", "z_ring")], planets=[g["stage1"]["planets"], g["stage2"]["planets"]], bearing=me["output_bearing"]["id"], length_mm=round(L.length, 2))
    if solids:
        items = assembly.build(L); bad = [i.name for i in items if not i.shape.is_valid]; row.update(parts=len(items), pieces=sum(len(i.locs or [1]) for i in items), broken=bad, mass_g=build.masses(L, items)["total_g"])
        if check:
            d = OUT / "sweep" / name.split()[0]; d.mkdir(parents=True, exist_ok=True); row["clashes"] = clash.run(L, items, d)
        if bad: row["error"] = "not a closed solid: " + ", ".join(bad)
    w = min(joints.rows(L)[0], key=lambda r: r["factor"]); row.update(weakest_joint=w["joint"], weakest_joint_factor=w["factor"], length_limit_mm=lim)
    if hold: row.update(holds_peak_still_s=round(hold, 1), search_seconds=round(found))
    row["seconds"] = round(time.time() - t0); return row

def page(out):
    """cad/sweep.md: the same numbers as a table."""
    ok = {n: r for n, r in out.items() if "error" not in r and "mass_g" in r}; cl = lambda r: "not run" if "clashes" not in r else str(len(r["clashes"]) if isinstance(r["clashes"], list) else r["clashes"])
    head = ["| machine | mass, g | size, mm | clashes | lowest joint factor | build, s |", "|---|---|---|---|---|---|"]
    line = lambda n, r: f"| {n} | {r['mass_g']:.0f} | {r['od_mm']} x {r['length_mm']:.1f} | {cl(r)} | {r['weakest_joint_factor']:.2f}, {r['weakest_joint']} | {r['seconds']} |"
    a = [line(n, ok[n]) for n in MACHINES if n in ok]; b = [line(n, ok[n]) for n in WANT if n in ok]
    t = ["# The same drawing, other machines", "", "Written by `python cad/sweep.py --check`. Every row is the knee's own code with other numbers: every solid built, weighed, and, where the column says so, every pair of parts tested for shared space. Computed, nothing built. Joint factors are against 1.5 times the peak and the wish is 1.5 (cad/joints.py). Build seconds are wall time on a busy four-core box, clash check included where it ran.", "",
         "## Whole machines, motor and gear from the search", ""] + head + a
    if b: t += ["", "## The knee with one number moved", "", "Motors here are scaled by hand to show that the drawing follows; they were not chosen for torque.", ""] + head + b
    (ROOT / "cad/sweep.md").write_text("\n".join(t) + "\n")

def main(argv):
    base = load(); names = [n for n in [*MACHINES, *WANT] if not [a for a in argv if a[0] != "-"] or any(a in n for a in argv if a[0] != "-")]; f = OUT / "sweep.json"; out = json.loads(f.read_text())["variants"] if f.exists() else {}
    fails = 0
    for n in names:
        try: r = one(n, base, "--layout-only" not in argv, "--check" in argv)
        except Exception as e: r = dict(error=f"{type(e).__name__}: {e}")
        out[n] = r; fails += "error" in r; print(n, "|", json.dumps(r, ensure_ascii=False)[:900], flush=True)
        if "--layout-only" not in argv: f.write_text(json.dumps(dict(_kind="computed: cad/sweep.py, every solid rebuilt; motors scaled by hand, not chosen for torque", variants=out), indent=1, ensure_ascii=False))
    page(out) if "--layout-only" not in argv else None; print(f"{len(names) - fails} of {len(names)} rebuilt"); return int(fails > 0)
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
