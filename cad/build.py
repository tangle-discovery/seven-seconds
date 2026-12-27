#!/usr/bin/env python
"""python cad/build.py            rebuild the whole knee from design/knee.json and design/spec.json into cad/out/
   python cad/build.py --quick    no STEP, no interference check (GLB and masses only)
   python cad/build.py --step-only    only cad/out/knee.step, from the solids the last run left in cad/.cache; may run beside other work
   python cad/check.py --quick    the interference check alone, writes cad/out/check.json
   --one    one process instead of two
   --design FILE --spec FILE --out DIR    any other design, into any other folder; a design without a mech block gets one from layout.mech_for
Stops with an error when the layout does not close, a part is broken, two parts share space, or the machine leaves its envelope."""
import json, pathlib, sys, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from layout import Layout, ROOT, load, mech_for
import assembly, export
OUT = ROOT / "cad/out"


HEAVY = [("ring2",), ("ring1",), ("planet", 2), ("planet", 1), ("motor_housing",), ("gear_housing",), ("carrier1_front",), ("sun2",), ("sun1",), ("stator_insulation",), ("carrier2",), ("ring1_cup",), ("stator_core",), ("output_flange",), ("bearing_keeper",), ("circlip",), ("rear_cover",), ("coil",)]


def warm(L, n=2):
    """The slow parts made side by side by n processes into cad/.cache; the build then only reads them."""
    import multiprocessing as mp, parts
    global _L; _L = L
    with mp.get_context("fork").Pool(n) as p: p.map(_warm, HEAVY, chunksize=1)


def _warm(t):
    import parts
    try: getattr(parts, t[0])(_L, *t[1:])
    except Exception: pass                                      # the build itself meets the same error and reports it


def resin_mass(L, copper_g):
    """The winding is potted. For the design in design/knee.json the resin comes from analysis/assembly/resin.py; another machine takes the same share of its copper."""
    f = ROOT / "analysis/assembly/resin.json"; k = ROOT / "design/knee.json"; share = 0.239                 # 21.3 g beside 89.2 g of copper, computed for the knee
    if f.exists() and k.exists():
        r = json.loads(f.read_text()); m = json.loads(k.read_text())
        if m["motor"] == L.k["motor"] and r.get("mass_g") and r.get("_about", "").rstrip(".").endswith(f"version {m.get('version')}"): return r["mass_g"], "computed: free room in the winding times 2.73 g/cm3, 95 % filled (assumed); analysis/assembly/resin.json"
    return share * copper_g, f"computed: {share} of the copper's mass, the share analysis/assembly/resin.py finds for the knee"


def masses(L, items):
    rows = {}
    for it in items:
        n = len(it.locs) if it.locs is not None else 1
        if it.buy: g, how = assembly.buy_mass(it.buy), f"published: {it.buy} in analysis/buyable.json"
        elif it.mass is not None: g, how = it.mass, f"computed: {it.mass_src}"
        else: g, how = sum(s.volume for s in it.shape.solids()) * assembly.MAT[it.mat][0] * 1e-3, "computed: volume x density"
        rows[it.name] = dict(count=it.pieces or n, each_g=round(g / (it.pieces or 1), 4), total_g=round(g * n, 3), material=assembly.MAT[it.mat][4], group=it.group, how=how)
    # what has mass and no solid
    import math
    void = math.pi / 4 * ((2 * L.r2["ra"]) ** 2 - (2 * L.r2["sa"]) ** 2) * L.g2["face_mm"] * 0.35 + math.pi / 4 * ((2 * L.r1["ra"]) ** 2 - (2 * L.r1["sa"]) ** 2) * L.g1["face_mm"] * 0.35
    ex = dict(grease=(void * 0.30 * 0.9e-3, "assumed: 30% of the free gear space at 0.9 g/cm3; weigh the syringe"),
              varnish=resin_mass(L, rows["coil"]["total_g"]),
              adhesive=(math.pi * 2 * L.rso * L.H * 0.04 * 1.1e-3 + math.pi * 2 * L.rro * L.m["magnet_len_mm"] * 0.08 * 1.1e-3 + 0.4, "assumed: bond lines 0.04 and 0.08 mm at 1.1 g/cm3 plus 0.4 g elsewhere"),
              solder=(0.8, "assumed: paste and hand joints, analysis/buyable.json board table"),
              sensors_sleeves_sealant=(1.3, "assumed, 0.8 to 2.0: three winding thermistors 0.2, sleeves 0.1, sealant beads 0.4, conformal coat 0.4, lacing and label 0.2; settle by weighing"),
              hard_anodise=(0.0, "counted as zero: grows from the metal, under 1 g"))
    for n, (g, how) in ex.items(): rows[n] = dict(count=1, each_g=round(g, 4), total_g=round(g, 3), material={"varnish": "CoolTherm EP-2000, potting of the winding"}.get(n, n), group="fluids", how=how)
    tot = sum(r["total_g"] for r in rows.values())
    groups = {}
    for r in rows.values(): groups[r["group"]] = round(groups.get(r["group"], 0) + r["total_g"], 2)
    chains = dict(length_motor_mm=round(L.len_motor, 2), length_gear_mm=round(L.len_gear, 2),
                  length_motor_set_by="cover and plug, board, bulkhead, end turns, stack, end turns, ring-1 disc, ring-2 lugs, torque sleeve, stage two, carrier plate, crossed roller, flange",
                  length_gear_set_by="cover and plug, board, encoder ring, rotor bearing, spring, rotor bearing, rotor web, grease shield, carrier 1, stage one, ring-1 disc, ring-2 lugs, torque sleeve, stage two, carrier plate, crossed roller, flange")
    return dict(total_g=round(tot, 1), length_mm=round(L.length, 2), **chains, od_mm=2 * L.R, torque_per_kg_at_spec=round(L.spec["peak_torque_Nm"] / tot * 1000, 1), groups=groups, parts=dict(sorted(rows.items(), key=lambda t: -t[1]["total_g"])))


def main(argv):
    t0 = time.time(); quick = "--quick" in argv
    opt = lambda n, d: pathlib.Path(argv[argv.index(n) + 1]).resolve() if n in argv else d
    global OUT; OUT = opt("--out", OUT)
    try:
        k, sp = load(opt("--design", None), opt("--spec", None))
        if "mech" not in k: k["mech"] = mech_for(sp, k["motor"], k["gear"])
        L = Layout(k, sp)
    except KeyError as e: print(f"cannot build: the design file has no entry {e}"); return 1
    except (ValueError, FileNotFoundError) as e: print(f"cannot build: {e}"); return 1
    if "--one" not in argv: warm(L)
    try: items = assembly.build(L)
    except ValueError as e: print(f"cannot build: {e}"); return 1
    print(f"{len(items)} parts, {sum(len(i.locs or [1]) for i in items)} pieces, built in {time.time() - t0:.0f} s", flush=True)
    for it in items:
        if not it.shape.is_valid: print("  not a clean solid:", it.name)
    (OUT / "parts").mkdir(parents=True, exist_ok=True)
    if "--step-only" in argv:                                                             # the solids come from the cache of the run before, so this can go beside other work
        export.write_step(OUT / "knee.step", items, assembly.MAT); print(f"{OUT / 'knee.step'}: {(OUT / 'knee.step').stat().st_size / 1e6:.2f} MB, {time.time() - t0:.0f} s"); return 0
    M = masses(L, items); (OUT / "masses.json").write_text(json.dumps(M, indent=1))
    tris = export.write_glb(OUT / "knee.glb", items, assembly.MAT)
    print(f"mass {M['total_g']} g, length {M['length_mm']} mm; GLB {(OUT / 'knee.glb').stat().st_size / 1e6:.2f} MB, {tris} unique triangles, {time.time() - t0:.0f} s", flush=True)
    (OUT / "parts.json").write_text(json.dumps({it.name: dict(nodes=it.labels(), group=it.group, material=assembly.MAT[it.mat][4], make=it.make, locate=it.locate, hold=it.hold, tool=it.tool, fit=it.fit, lift_mm=it.lift, mass_g=M["parts"][it.name]["total_g"]) for it in items}, indent=1))
    (OUT / "layout.json").write_text(json.dumps(L.table(), indent=1))
    if quick:
        if "--check" in argv:
            import check; bad = check.run(L, items, OUT); print("\n".join(bad)); return int(bool(bad))
        return 0
    import check
    bad = check.run(L, items, OUT)
    import running; running.run(L, items, OUT)
    export.write_step(OUT / "knee.step", items, assembly.MAT)
    for it in items: export.write_step(OUT / "parts" / f"{it.name}.step", [assembly.Item(it.name, it.shape, it.mat, it.group)], assembly.MAT)
    (OUT / "step").mkdir(exist_ok=True)
    for n, mine in assembly.SUBSYSTEMS.items(): export.write_step(OUT / "step" / f"{n}.step", [i for i in items if mine(i)], assembly.MAT, label=n)       # one file for each subsystem, every part in its place
    left = [i.name for i in items if sum(bool(f(i)) for f in assembly.SUBSYSTEMS.values()) != 1]
    if left: print("in no subsystem or in two:", ", ".join(left))
    print(f"done in {time.time() - t0:.0f} s")
    if bad: print("\n".join(bad)); return 1
    return 0


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
