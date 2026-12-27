#!/usr/bin/env python3
"""The wide search. Two steps, so that masses, gears and heat can be recomposed without redoing fields.

  python -m knee.search --shard 0 --of 3 [--out FILE] [--sections 4000] [--round 1]     FE map of every cross-section of that shard (resumes FILE)
  python -m knee.search compose                                                         every actuator: section x stack x fill x gear x ratio
  python -m knee.search refine                                                          writes the next round's parents from the front so far
  python -m knee.search finalists                                                       the lightest drawable designs again: finer field mesh, time-stepped heat network, the drawing's rules
Self-contained: needs this repository, numpy, scipy, numba. Section i of round r depends only on (SEED, r, i), so any computer can do any shard and a
killed shard resumes where it stopped.  Output in analysis/search/ : sections/rR_iofn.jsonl.gz, designs.csv.gz, sheet.csv, columns.md."""
import argparse, csv, gzip, json, math, os, pathlib, sys, time
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
import numpy as np
OUT = ROOT / "analysis/search"; SEC = OUT / "sections"; SEED = 20261224
COMBOS = [(12, 10), (12, 14), (18, 16), (18, 20), (24, 20), (24, 22), (24, 26), (24, 28), (27, 24), (27, 30), (30, 28), (36, 30), (36, 32), (36, 34), (36, 38), (36, 40), (36, 42)]
WEIGHT = [2, 2, 3, 3, 3, 3, 3, 4, 2, 2, 1, 3, 3, 1, 1, 3, 3]
KEYS = ["type", "slots", "poles", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "magnet_arc", "magnet_shape", "magnet_grade", "tooth_w_mm", "yoke_t_mm", "back_iron_mm", "slot_open_mm", "tip_h_mm", "tip_taper_mm", "lam", "lam_t_mm"]

def finish(m):
    """Dependent sizes and the rules of what can be made. None if the section cannot exist."""
    r = lambda k, n=2: m.__setitem__(k, round(float(m[k]), n))
    for k in ("gap_mm", "magnet_t_mm", "tooth_w_mm", "yoke_t_mm", "back_iron_mm", "slot_open_mm", "tip_h_mm", "tip_taper_mm", "stator_od_mm", "stator_id_mm"): r(k)
    r("magnet_arc", 3); m["lam_t_mm"] = {"NO20": .2, "M235-35A": .35, "VACODUR49": .2}[m["lam"]]
    if m["type"] == "in": m["rotor_od_mm"] = round(m["stator_id_mm"] - 2 * m["gap_mm"], 2); m["rotor_id_mm"] = round(m["rotor_od_mm"] - 2 * (m["magnet_t_mm"] + m["back_iron_mm"]), 2); rs, rb, d = m["stator_id_mm"] / 2, m["stator_od_mm"] / 2, 1
    else: m["rotor_id_mm"] = round(m["stator_od_mm"] + 2 * m["gap_mm"], 2); m["rotor_od_mm"] = round(m["rotor_id_mm"] + 2 * (m["magnet_t_mm"] + m["back_iron_mm"]), 2); rs, rb, d = m["stator_od_mm"] / 2, m["stator_id_mm"] / 2, -1
    depth = abs(rb - rs) - m["yoke_t_mm"]; body = depth - m["tip_h_mm"] - m["tip_taper_mm"]; narrow = 2 * math.pi * min(rs, abs(rb - d * m["yoke_t_mm"])) / m["slots"] - m["tooth_w_mm"]; pitch = 2 * math.pi * rs / m["slots"]
    ok = body >= 2.5 and narrow >= 1.3 and m["slot_open_mm"] <= pitch - m["tooth_w_mm"] + .3 and m["tooth_w_mm"] >= 1.4 and m["yoke_t_mm"] >= 1.0 and m["back_iron_mm"] >= .4 and m["stator_od_mm"] <= 77.6 and m["rotor_od_mm"] <= 77.2 and min(m["rotor_id_mm"], m["stator_id_mm"]) >= 14 and .5 <= m["magnet_arc"] <= 1
    return m if ok else None

def section(rnd, i, parents=None):
    """Cross-section number i of round rnd."""
    g = np.random.default_rng([SEED, rnd, i]); U = g.uniform
    for _ in range(400):
        if rnd > 1:
            m = dict(parents[i % len(parents)])
            for k, s in (("gap_mm", .06), ("magnet_t_mm", .3), ("magnet_arc", .04), ("tooth_w_mm", .35), ("yoke_t_mm", .3), ("back_iron_mm", .25), ("slot_open_mm", .25), ("tip_h_mm", .12), ("tip_taper_mm", .12), ("stator_od_mm", .9), ("stator_id_mm", 1.5)): m[k] = m[k] + g.normal(0, s) * (g.random() < .6)
            m["gap_mm"], m["magnet_arc"], m["tip_h_mm"], m["tip_taper_mm"], m["slot_open_mm"] = max(.3, m["gap_mm"]), min(1., m["magnet_arc"]), max(.3, m["tip_h_mm"]), max(.2, m["tip_taper_mm"]), max(.8, m["slot_open_mm"])
            if g.random() < .15: m["magnet_grade"] = str(g.choice(["N45SH", "N48SH", "N48H", "N45UH"]))
            if g.random() < .15: m["magnet_shape"] = str(g.choice(["radial", "parallel", "bread", "halbach"]))
            if g.random() < .15: m["lam"] = str(g.choice(["NO20", "M235-35A", "VACODUR49"]))
        else:
            S, P = COMBOS[g.choice(len(COMBOS), p=np.array(WEIGHT) / sum(WEIGHT))]; typ = "in" if g.random() < .64 else "out"; shape = str(g.choice(["radial", "parallel", "bread", "flat", "halbach"], p=[.28, .24, .18, .1, .2])); h = shape == "halbach"
            m = {"type": typ, "slots": int(S), "poles": int(P), "gap_mm": U(.3, .8), "magnet_t_mm": U(1., 3.6), "magnet_arc": U(.5, .78) if h else U(.72, 1.), "magnet_shape": shape, "magnet_grade": str(g.choice(["N42SH", "N45SH", "N48SH", "N48H", "N52M", "N45UH", "N42UH"], p=[.13, .25, .25, .15, .05, .1, .07])),
                 "back_iron_mm": U(.4, 1.6) if h else U(.8, 3.), "lam": str(g.choice(["NO20", "M235-35A", "VACODUR49"], p=[.6, .2, .2])), "tip_h_mm": U(.35, 1.1), "tip_taper_mm": U(.25, 1.)}
            if typ == "in": m["stator_od_mm"] = U(71, 77.6); m["stator_id_mm"] = m["stator_od_mm"] * U(.56, .83); rs = m["stator_id_mm"] / 2
            else: m["stator_od_mm"] = U(72, 77.2) - 2 * (m["back_iron_mm"] + m["magnet_t_mm"] + m["gap_mm"]); m["stator_id_mm"] = m["stator_od_mm"] * U(.5, .82); rs = m["stator_od_mm"] / 2
            pitch = 2 * math.pi * rs / S; m["tooth_w_mm"] = pitch * (U(.26, .60) if typ == "in" else U(.24, .52)); m["yoke_t_mm"] = m["tooth_w_mm"] * U(.45, 1.); m["slot_open_mm"] = U(.8, min(3., .5 * pitch))
        m = finish(m)
        if m: return {k: m[k] for k in KEYS}
    raise RuntimeError("no section")

def records(path):
    """Read a jsonl.gz that may have been cut off by a kill."""
    if not path.exists(): return
    try:
        with gzip.open(path, "rt") as f:
            for line in f:
                try: yield json.loads(line)
                except json.JSONDecodeError: return
    except (EOFError, OSError): return

def fe(shard, n, sections, rnd, out=None, q=.75):
    from knee import em
    SEC.mkdir(parents=True, exist_ok=True); path = pathlib.Path(out) if out else SEC / f"r{rnd}_{shard}of{n}.jsonl.gz"; path.parent.mkdir(parents=True, exist_ok=True); done = list(records(path)); have = {r["i"] for r in done}; parents = json.loads((OUT / f"parents_r{rnd}.json").read_text()) if rnd > 1 else None
    if done:
        with gzip.open(path, "wt", compresslevel=6) as f: f.writelines(json.dumps(r) + "\n" for r in done)      # drop a torn tail
    t0 = time.time(); k = 0; buf = []
    def flush():
        if buf:
            with gzip.open(path, "at", compresslevel=6) as f: f.writelines(json.dumps(r) + "\n" for r in buf)
            buf.clear()
    for i in range(shard, sections, n):
        if i in have: continue
        m = section(rnd, i, parents)
        try: sm = em.section_map(m, q, npos=3); sm.pop("cog_wave", None); sm = {a: (round(b, 6) if isinstance(b, float) and abs(b) > 1e-3 else [round(x, 7) for x in b] if isinstance(b, list) else b) for a, b in sm.items()}; rec = {"i": i, "round": rnd, "m": m, "map": sm}
        except Exception as e: rec = {"i": i, "round": rnd, "m": m, "failed": repr(e)[:200]}
        em._cache.clear(); buf.append(rec); k += 1
        if len(buf) >= 20: flush(); print(f"shard {shard}/{n} round {rnd}: {k} new, {(time.time()-t0)/k:.2f} s each", flush=True)
    flush(); print(f"shard {shard}/{n} round {rnd} finished, {k} new", flush=True)

if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("step", nargs="?", default="fe", choices=["fe", "compose", "refine", "finalists", "candidates", "chosen", "sheet"]); a.add_argument("--shard", type=int, default=0); a.add_argument("--of", type=int, default=1); a.add_argument("--out"); a.add_argument("--sections", type=int, default=4000); a.add_argument("--round", type=int, default=1); a = a.parse_args()
    if a.step == "fe": fe(a.shard, a.of, a.sections, a.round, a.out)
    else:
        from knee import compose_all
        {"compose": compose_all.compose, "refine": compose_all.refine, "finalists": compose_all.finalists, "candidates": compose_all.candidates, "chosen": compose_all.rechoose, "sheet": compose_all.sheet}[a.step]()
