#!/usr/bin/env python3
"""The governing numbers three ways: by hand (analysis/hand/hand.py, nothing imported from knee/), in our own code, and in a second code with its own mesh and loads.
  python analysis/three_ways.py          a few seconds; reads the saved solves, runs the hand sums; writes three_ways.json and three_ways.md
Every gap over 10 % must carry a reason that is itself worked out here or in a named file. A gap without one ends the run with exit 1."""
import json, math, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent; sys.path[:0] = [str(HERE / "hand"), str(ROOT)]
import hand
J = lambda p: json.loads((ROOT / p).read_text())
def opt(p):
    try: return J(p)
    except (OSError, ValueError): return {}
def pct(a, b): return round(100 * (a / b - 1), 1)

def rows():
    d, spec = J("design/knee.json"), J("design/spec.json"); H = {k: v["value"] for k, v in J("design/headline.json")["numbers"].items()}; h = hand.sheet(d, spec); R = []
    sec, th = opt("analysis/second/final2d_check.json"), opt("analysis/thermal/results.json"); sl = opt("analysis/thermal/slice.json")
    def add(name, unit, by_hand, ours, second, second_is, why="", files=""):
        R.append(dict(name=name, unit=unit, hand=by_hand, ours=ours, second=second, second_is=second_is, hand_gap_pct=None if by_hand is None or not ours else pct(by_hand, ours), second_gap_pct=None if second is None or not ours else pct(second, ours), why=why, files=files))
    # motor
    r = sec.get("rows", []); k = r[-1]["second_2d_Nm"] / r[-1]["ours_2d_Nm"] if r else None; sat = H["saturation_factor"]
    lin = h["motor"]["kM_NmPerSqrtW"]
    add("motor constant at 20 C, small current", "N·m/√W", lin, H["motor_kM"], None if not r else H["motor_kM"] * r[0]["second_2d_Nm"] / r[0]["ours_2d_Nm"], "NGSolve, 2-D, own mesh and steel curve",
        "By hand no iron ever fills: the sum puts %.2f T in the tooth and %.2f T in the yoke, more than this sheet carries at any current we use, so the real field is smaller." % (h["motor"]["B_tooth_T"], h["motor"]["B_yoke_T"]), "analysis/hand/hand.py, knee/em.py, analysis/second/check_final.py")
    if r: add("motor torque at the peak current, plain 2-D", "N·m", H["motor_torque_Nm"] * math.sqrt(sat) * lin / H["motor_kM"], r[-1]["ours_2d_Nm"], r[-1]["second_2d_Nm"], "NGSolve, 2-D",
        "By hand the torque keeps rising with the current; the iron does not allow it. The factor between the two is the saturation the codes find (%.2f in copper heat)." % sat, "analysis/second/final2d_check.json")
    # heat
    b = th.get("by_hand", {})
    if b:
        add("copper heat in the G1's walk, copper at 20 C", "W", b["walk_copper_W"]["hand"], b["walk_copper_W"]["network"], None, "", "", "analysis/thermal/results.json")
        add("copper above the room in that walk", "K", b["walk_rise_K"]["hand"], b["walk_rise_K"]["network"], sl.get("walk_rise_K"), "FEniCSx slice", sl.get("why_walk", ""), "analysis/thermal/results.json, slice.json")
        p = b["peak_hold_s"]; add("seconds at 140 N·m, dead still", "s", p["hand_still"], p["network_still"], sl.get("still_s"), "FEniCSx slice, own mesh",
            "The hand sum lets no heat leave the copper. In the network the teeth, the yoke and the housing ring take some of it while the peak lasts." + (" " + sl["why"] if sl.get("why") else ""), "analysis/thermal/results.json, slice.json")
    # teeth
    for st in ("stage1", "stage2"):
        f = opt(f"analysis/gear/tooth_fe_{st}.json")
        if f:
            s = f["parts"]["sun"]; add(f"root stress of the {'first' if st == 'stage1' else 'second'} sun, no load factors", "MPa", s["hand_ISO_MPa"], s["calculix_MPa"], s["ngsolve_MPa"], "NGSolve, own mesher, whole gears",
                "ISO 6336-3 is written for every gear of a kind and takes the cautious side of its notch and lever factors; the drawing's own outline is kinder. gear.py keeps the ISO figure, so the margin we print is the smaller one.", "analysis/gear/tooth_fe.md")
    hs = opt("analysis/structure/housing.json"); by = {}
    for x in hs.get("rows", []): by.setdefault(x["case"], {})[x["code"]] = x
    for c, v in by.items():
        if "CalculiX" in v and "NGSolve" in v:
            a, q = v["CalculiX"]["place_MPa"], v["NGSolve"]["place_MPa"]
            add("housing, " + {"landing": "one foot landing on its edge", "torque": "1.5 times the peak torque"}.get(c, c) + ", mean stress over the ligament at the " + v["CalculiX"].get("place", "slot end"), "MPa", v["CalculiX"].get("hand_MPa"), a, q, "NGSolve, Netgen", hs.get("why", ""), "analysis/structure/housing.json")
    return R

def main():
    R = rows(); bad = []
    f = lambda v: "not worked" if v is None else f"{v:.3g}" if abs(v) < 100 else f"{v:.0f}"
    L = ["# The governing numbers three ways", "", "`python analysis/three_ways.py` writes this page from the saved solves. All computed. Gaps are against our own code.", "",
         "| what | by hand | our code | second code | hand | second | what the second code is |", "|---|---|---|---|---|---|---|"]
    for r in R:
        g = lambda v: "" if v is None else f"{v:+.0f} %"
        L.append(f"| {r['name']}, {r['unit']} | {f(r['hand'])} | {f(r['ours'])} | {f(r['second'])} | {g(r['hand_gap_pct'])} | {g(r['second_gap_pct'])} | {r['second_is']} |")
        if max(abs(r["hand_gap_pct"] or 0), abs(r["second_gap_pct"] or 0)) > 10 and not r["why"]: bad.append(r["name"])
    L += ["", "## Gaps over 10 %, and why", ""] + [f"- **{r['name']}.** {r['why']} ({r['files']})" for r in R if r["why"] and max(abs(r["hand_gap_pct"] or 0), abs(r["second_gap_pct"] or 0)) > 10]
    L += ["", "## Not worked a third way", ""] + [f"- {r['name']}: {'no second code' if r['second'] is None else 'no hand sum'}" for r in R if r["second"] is None or r["hand"] is None]
    (HERE / "three_ways.json").write_text(json.dumps({"_what": "analysis/three_ways.py", "kind": "computed", "rows": R}, indent=1, ensure_ascii=False)); (HERE / "three_ways.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
    if bad: print("\nGAP WITHOUT A REASON:", ", ".join(bad)); return 1
    return 0
if __name__ == "__main__": sys.exit(main())
