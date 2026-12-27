#!/usr/bin/env python3
"""Reruns the headline numbers from their sources and fails if one has drifted. ./check.sh calls it. Under ten minutes on four cores.
  python check.py            all of it
  python check.py --only files,headline
Every check says what it compared and with what. Output of each goes to build/check/."""
import csv, json, os, pathlib, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
ROOT = pathlib.Path(__file__).resolve().parent; OUT = ROOT / "build/check"; PY = sys.executable
J = lambda p: json.loads((ROOT / p).read_text())
def sh(name, cmd, limit=560):
    OUT.mkdir(parents=True, exist_ok=True); f = OUT / f"{name}.txt"
    try: r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=limit, env={**os.environ, "PYTHONPATH": str(ROOT), "OPENBLAS_NUM_THREADS": "1"}); f.write_text(r.stdout + r.stderr); return r.returncode, r.stdout + r.stderr
    except subprocess.TimeoutExpired: f.write_text(f"took longer than {limit} s"); return 99, f"took longer than {limit} s"
def last(t, n=4): return "\n".join(t.strip().splitlines()[-n:])

def drawing():
    """Draws every part again and weighs it."""
    code, t = sh("drawing", [PY, "cad/build.py", "--quick", "--out", str(OUT / "cad")])
    if code: return False, last(t)
    a, b = json.loads((OUT / "cad/masses.json").read_text()), J("cad/out/masses.json"); d = abs(a["total_g"] / b["total_g"] - 1); worst = max((abs(a["parts"][k]["total_g"] - v["total_g"]), k) for k, v in b["parts"].items() if k in a["parts"])
    ok = d < .003 and abs(a["length_mm"] - b["length_mm"]) < .02 and set(a["parts"]) == set(b["parts"]); return ok, f"drawn again: {a['total_g']} g, {a['length_mm']} mm; on file {b['total_g']} g, {b['length_mm']} mm; most changed part {worst[1]} by {worst[0]:.2f} g"
def headline():
    """Motor field, heat, gears, bearing, cost: every number in design/headline.json worked out again."""
    code, t = sh("headline", [PY, "-m", "knee.headline", "--check"]); return code == 0, last(t, 12 if code else 1)
def second():
    """The peak torque in a second field code with its own mesh and its own steel curves (NGSolve)."""
    f = ROOT / "analysis/second/check_final.py"
    if not f.exists(): return None, "not on file yet"
    code, t = sh("second", [PY, str(f)]); return (None if code == 77 else code == 0), last(t, 3)
def teeth():
    """Tooth root stress by finite elements against the formula used in the search."""
    f = ROOT / "analysis/gear/tooth_fe.py"; code, t = sh("teeth", [PY, str(f), "--check"]); return (None if code == 77 else code == 0), last(t, 3)
def hand():
    """The closed-form sheet, our code and the second code side by side; a gap over 10 % without a reason fails."""
    code, t = sh("hand", [PY, "analysis/three_ways.py"]); T = [x for x in t.splitlines() if x.startswith("| ")][2:]; return code == 0, last(t, 1) if code else f"{len(T)} governing numbers three ways, every gap over 10 % has its reason (analysis/three_ways.md)"
def edge():
    """The front read again from the table of every design tried."""
    f = ROOT / "analysis/edge/check.py"
    if not f.exists(): return None, "not on file yet"
    code, t = sh("edge", [PY, str(f)]); return code == 0, last(t, 3)
def files():
    """Every file agrees with every other about the same number."""
    bad = []; say = bad.append; H = J("design/headline.json")["numbers"]; M = J("cad/out/masses.json")
    for p in "README.md parts.csv build.json page/index.html frontier.jsonl edge.md faults.md check.sh cad/out/knee.step cad/out/knee.glb tolerances/stack.md validation/errors.csv analysis/search/designs.csv.gz".split():
        if not (ROOT / p).exists(): say(f"missing {p}")
    if (ROOT / "parts.csv").exists():
        R = list(csv.DictReader(open(ROOT / "parts.csv"))); s = sum(float(r["mass_g"] or 0) for r in R)
        if abs(s - M["total_g"]) > .5: say(f"parts.csv adds up to {s:.1f} g, the drawing to {M['total_g']} g")
        empty = [f"{r['name']}.{k}" for r in R for k in ("material", "process", "located_by", "held_by", "reached_by", "why it exists") if not (r.get(k) or "").strip()]
        by = {r["name"]: r for r in R}; K = J("design/knee.json"); g = K["gear"]; steel = {f"{a}{i}": g[f"stage{i}"].get("ring_material", "") if a == "ring" else g["material"] for i in "12" for a in ("sun", "planet", "ring")}
        for n, m in {**steel, "magnet": K["motor"]["magnet_grade"], "stator_core": K["motor"]["lam"]}.items():
            if n in by and m and not any(m in by[n].get(c, "") for c in ("material", "supplier part", "why it exists", "process", "link")): say(f"parts.csv orders {n} in {by[n]['material']}, the design says {m}")
        odd = set(M["parts"]) - set(by) | {n for n, r in by.items() if n not in M["parts"] and float(r["mass_g"] or 0) > 0}
        if odd: say(f"parts.csv and the drawing name different parts: {', '.join(sorted(odd)[:6])}")
        wrong = [f"{r['name']} {r['count']} against {M['parts'][r['name']]['count']}" for r in R if r["name"] in M["parts"] and int(float(r["count"])) != M["parts"][r["name"]].get("count", int(float(r["count"])))]
        if wrong: say(f"parts.csv counts differ from the drawing: {', '.join(wrong[:6])}")
        if empty: say(f"parts.csv has empty cells: {', '.join(empty[:8])}")
    if abs(H["mass_g"]["value"] - M["total_g"]) > .2: say(f"headline says {H['mass_g']['value']} g, the drawing {M['total_g']}")
    if (ROOT / "README.md").exists():
        t = (ROOT / "README.md").read_text()
        for k, v in re.findall(r"<!--n:(\w+)-->([^<]*)<!---->", t):
            want = H.get(k, {}).get("value"); got = float(re.sub(r"[^0-9.\-]", "", v) or "nan")
            if want is None or isinstance(want, str) or abs(got - want) > max(.06 * abs(want), 0) and abs(got - want) > .06: say(f"README says {k} = {v}, source says {want}")
    if (ROOT / "page/index.html").exists():
        p = (ROOT / "page/index.html").read_text(errors="ignore")
        if len(p.encode()) > 7e6: say(f"page is {len(p.encode()) / 1e6:.1f} MB")
        for x in re.findall(r'(?:src|href)="(https?:[^"]+)"', p): say(f"page loads {x[:80]}") if "href" not in p[p.find(x) - 7:p.find(x)] else None
        m = re.search(r'id="m-headline"[^>]*>(.*?)</script>', p, re.S)
        if m:
            try:
                for k, v in json.loads(m[1])["numbers"].items():
                    a, b = H.get(k, v)["value"], v["value"]
                    if (a != b if isinstance(a, str) or isinstance(b, str) else abs(a - b) > 1e-3 * abs(a)): say(f"page says {k} = {v['value']}, source says {H[k]['value']}"); break
            except Exception as e: say(f"page headline blob: {e!r}"[:120])
        else: say("page carries no headline numbers (m-headline)")
    for p in ("frontier.jsonl",):
        for n, l in enumerate((ROOT / p).read_text().splitlines(), 1):
            try: json.loads(l)
            except Exception: say(f"{p} line {n} is not json")
    for p in [ROOT / "README.md", ROOT / "edge.md", ROOT / "faults.md", *ROOT.glob("tolerances/*.md"), *ROOT.glob("validation/*.md")]:
        if p.exists() and "\u2014" in p.read_text(): say(f"em dash in {p.relative_to(ROOT)}")
    big = [f"{p.relative_to(ROOT)} {p.stat().st_size / 1e6:.0f} MB" for p in (ROOT / "cad/out").rglob("*") if p.is_file() and p.stat().st_size > 2e7]
    if big: say("too big for the repository: " + ", ".join(big))
    return not bad, "; ".join(bad) or "masses, prices, README, page and rows agree"

CHECKS = dict(files=files, headline=headline, drawing=drawing, second=second, teeth=teeth, hand=hand, edge=edge)
def main(a):
    only = a[a.index("--only") + 1].split(",") if "--only" in a else list(CHECKS); t0 = time.time(); bad = 0
    def one(n):
        t = time.time()
        try: ok, words = CHECKS[n]()
        except Exception as e: ok, words = False, repr(e)[:300]
        return n, ok, words, time.time() - t
    with ThreadPoolExecutor(4) as ex:
        for n, ok, words, dt in ex.map(one, only): bad += ok is False; print(f"{'pass' if ok else 'skip' if ok is None else 'FAIL'}  {n:9s} {dt:4.0f} s  {CHECKS[n].__doc__.splitlines()[0]}\n      " + words.replace("\n", "\n      "), flush=True)
    print(f"{'All checks pass' if not bad else str(bad) + ' FAILED'} in {time.time() - t0:.0f} s"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
