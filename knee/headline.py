"""Every number this repository puts in a headline, worked out again from its source each time this runs. README, page, build and check all read from here.

  python -m knee.headline            recompute and print
  python -m knee.headline --write    recompute and write design/headline.json (build does this)
  python -m knee.headline --check    recompute and compare with design/headline.json; exit 1 if one has drifted

Nothing here is typed in by hand except the numbers of other people's machines, which carry their page."""
import json, math, pathlib, sys, time
import numpy as np
from . import em, gear, thermal, motion, bearing, cost, compose_all
ROOT = pathlib.Path(__file__).resolve().parent.parent
FILE = ROOT / "design/headline.json"
ARTICLE = "https://agientry.com"
OTHERS = {  # published, somebody else's machine
 "rival_Nm_per_kg": (131, "N·m/kg", "published", "a published paper design, 22 December 2026: 140 N·m, 1.07 kg, 80 x 67 mm. Nothing built"),
 "rival_walk_W": (22, "W", "published", "same page; its duty is not on file"),
 "g1_Nm_per_kg": (120, "N·m/kg", "published", "Unitree G1 knee, 120 N·m in about 1,000 g without its cable; the same page's teardown weighed 1,085.1 g with it"),
}

def _load():
    d = json.loads((ROOT / "design/knee.json").read_text()); s = json.loads((ROOT / "design/spec.json").read_text())
    M = json.loads((ROOT / "cad/out/masses.json").read_text()); return d, s, M

def second_code():
    """Our torque over-reads the second code's by a few per cent and we could not find all of it, so the printed hold uses the lower one."""
    r = json.loads((ROOT / "analysis/second/final2d_check.json").read_text())["rows"][-1]; return min(1., 1.014 * r["second_2d_Nm"] / r["ours_2d_Nm"])

def collect():
    d, s, M = _load(); H = {}; m = d["motor"]; T = float(s["peak_torque_Nm"]); w = float(s["speed_at_peak_rad_s"])
    def put(k, v, unit, src, what, kind="computed", tol=.02): H[k] = {"value": v if isinstance(v, str) else round(float(v), 4), "unit": unit, "kind": kind, "from": src, "what": what, "tol": tol}
    # size and mass: the drawing
    put("mass_g", M["total_g"], "g", "cad/build.py -> cad/out/masses.json", "every drawn part, screw, wire, glue and grease; the cable to the next joint is not in it", tol=.005)
    put("diameter_mm", M["od_mm"], "mm", "cad/build.py", "outside diameter", tol=.001); put("length_mm", M["length_mm"], "mm", "cad/build.py", "whole length", tol=.002)
    put("peak_Nm", T, "N·m", "design/spec.json", "output torque asked for; the lines below say for how long and how hot", "chosen", 0.)
    put("Nm_per_kg", T / M["total_g"] * 1000, "N·m/kg", "peak_Nm / mass_g", "everything counted", tol=.005)
    g1 = json.loads((ROOT / "analysis/mass/g1.json").read_text()) if (ROOT / "analysis/mass/g1.json").exists() else None
    if g1: miss = g1["without_cable_g"] / g1["model_g"]; put("mass_if_wrong_g", M["total_g"] * miss, "g", "analysis/mass/g1.py", f"what it would weigh if we are as wrong about ours as about the Unitree G1 knee, which our mass model calls {g1['model_g']:.0f} g and a scale about {g1['without_cable_g']:.0f} g", tol=.01); put("Nm_per_kg_if_wrong", T / (M["total_g"] * miss) * 1000, "N·m/kg", "analysis/mass/g1.py", "and torque per kilogram then", tol=.01)
    # motor
    r = em.motor_map(m); ev = gear.evaluate(d["gear"], T); i = float(d["gear"]["ratio"]); Tm = float(gear.motor_torque(ev, T, w)); one = em.motor_map(dict(m, turns=1, parallel=1))
    NI = float(np.interp(Tm, one["curve_T80_Nm"], one["curve_NI"])); top = float(one["curve_T80_Nm"][-1])
    if Tm > top: raise SystemExit(f"the motor saturates: it is asked for {Tm:.2f} N·m and gives {top:.2f}")
    n, p, vpk, vnl, I, *_ = compose_all.winding(m, one, NI, w * i, s, m["turns"], m["parallel"]); lim = lambda u: compose_all.V["modulation"] * u / math.sqrt(3); lin = Tm / r["kM20"]
    put("motor_kM", r["kM20"], "N·m/sqrt(W)", "knee/em.py", "motor constant at 20 C, low current, end turns counted, field cut by the 5 % found on outside motors")
    put("motor_torque_Nm", Tm, "N·m", "knee/gear.py, knee/em.py", "what the motor must give at the peak"); put("saturation_factor", r["cop_W_per_AT2"] * NI ** 2 / lin ** 2, "-", "knee/em.py", "copper heat at the peak over what it would be if iron never saturated", tol=.04)
    put("phase_A", I, "A peak", "knee/em.py", "phase current at the peak"); put("volts_need", max(vpk, vnl) * math.sqrt(3) / compose_all.V["modulation"], "V", "knee/compose_all.py", "bus volts needed for 140 N·m at 8 rad/s hot and for 20 rad/s with no load")
    put("demag_margin", r["T_max_demag_Nm"] / Tm, "x", "knee/em.py", "motor torque at which 1 % of a magnet passes its knee at 80 C, over the torque at the peak", tol=.05)
    put("poles_slots", f"{m['slots']} slots, {m['poles']} poles", "", "design/knee.json", "", "chosen"); put("turns", m["turns"], "", "design/knee.json", "turns on each tooth", "chosen", 0.)
    # heat
    D = thermal.load(d); walk = thermal.run(D, motion.duty("robot"), float(s["ambient_C"]), 2.0); start = walk["end"]
    put("walk_copper_C", walk["hottest_copper"][-1], "C", "knee/thermal.py", "hottest copper after two hours of the G1's own walk, scaled to this robot, still room at 25 C", tol=.03)
    put("walk_heat_W", sum(walk["loss_W"].values()), "W", "knee/thermal.py", "copper, iron and gear heat in that walk, copper at 20 C", tol=.03)
    crouch = thermal.run(D, motion.duty("crouch"), float(s["ambient_C"]), 2.0); put("crouch_copper_C", crouch["hottest_copper"][-1], "C", "knee/thermal.py", "the same after two hours of walking on bent knees", tol=.03)
    put("hold_still_s", thermal.hold_time(D, T, start=start, ambient_C=float(s["ambient_C"])), "s", "knee/thermal.py", "peak torque held dead still, one phase hot, from the walk's temperature to 140 C at the hottest copper", tol=.04)
    put("hold_moving_s", thermal.hold_time(D, T, start=start, ambient_C=float(s["ambient_C"]), speed_rad_s=.02, phases=thermal.EVEN), "s", "knee/thermal.py", "the same while the knee creeps and the three phases share the heat", tol=.04)
    low = second_code(); put("second_code_torque", low, "x", "analysis/second/check_final.py", "torque the second field code gives for the same current, over ours, with the magnet drawn the same way (+1.4 %)", tol=.01)
    hold = lambda f, k=low: float(thermal.hold_time(D if f == m["fill"] else thermal.load(dict(d, motor=dict(m, fill=f))), T / k, start=start, ambient_C=float(s["ambient_C"])))
    put("hold_safe_s", hold(m["fill"]), "s", "knee/thermal.py", f"the same dead still hold if the second field code is right; copper fills {m['fill']:.1%} of the slot. This is the one we print", tol=.04)
    put("hold_low_s", hold(m["fill"], .93), "s", "knee/thermal.py", "the same if our motor torque is 7 % high, the middle of our misses on eight TQ motors at their peak (4 to 12 %)", tol=.04)
    old = dict(thermal.INPUTS)
    for k, name, x in (("coat", "the winding has only a coat of varnish", thermal.COAT), ("epoxy", "a plain epoxy without filler goes in instead", thermal.PLAIN_EPOXY)):
        thermal.INPUTS.update({n: (v,) + tuple(old[n][1:]) for n, v in x.items()})
        try: E = thermal.load(d); w2 = thermal.run(E, motion.duty("robot"), float(s["ambient_C"]), 2.0)["end"]; put(f"hold_{k}_s", thermal.hold_time(E, T / low, start=w2, ambient_C=float(s["ambient_C"])), "s", "knee/thermal.py", f"the printed hold if {name}", tol=.04)
        finally: thermal.INPUTS.clear(); thermal.INPUTS.update(old)
    for f in (.35, .4, .55): put(f"hold_safe_fill_{round(f * 100)}_s", hold(f), "s", "knee/thermal.py", f"the same with copper in {f:.0%} of the slot", tol=.04)
    q, who = thermal.continuous_torque(D, float(s["ambient_C"])); put("continuous_Nm", q, "N·m", "knee/thermal.py", f"held for ever, dead still, 25 C air; the {who} stops it", tol=.03)
    # gear
    put("gear_ratio", i, ":1", "design/knee.json", "", "computed", .001); put("gear_efficiency", 1 / (1 + ev["loss_coeff"]), "-", "knee/gear.py", "at the peak, loss law scaled on a measured gearbox", tol=.01)
    put("gear_margin", ev["sf_min"], "x", "knee/gear.py", f"lowest strength factor of the gears: {ev['sf_min_name']}", tol=.02); put("lost_motion_arcmin", ev["backlash_arcmin"], "arcmin", "knee/gear.py", "tooth play at the output, nominal", tol=.05)
    pl = gear.push_life(); put("pushes", pl["pushes"], "", "knee/gear.py push_life", f"full {T:g} N·m squats until one in a hundred of the weakest tooth ({pl['tooth']}) is expected to crack; allowed stresses assumed", tol=.05)
    # output bearing
    row = bearing.catalogue()[d["mech"]["output_bearing"]["id"]]; lo = bearing.knee_loads(d); f = lambda x: float(bearing.crossed_roller(row, x["Fr_N"], x["M_Nm"], x["Fa_N"])["fs"])
    put("bearing_flat", f(lo["hard"]["flat"]), "x", "knee/bearing.py", "crossed roller, hard one-foot landing on a flat foot"); put("bearing_edge", f(lo["hard"]["edge"]), "x", "knee/bearing.py", "the same landing on the edge of the sole. Under 1 means dents")
    put("bearing_hours", bearing.swing_life_h(row, lo)["L10_h"], "h", "knee/bearing.py", "walking life nine in ten bearings reach", tol=.05)
    for k, v in OTHERS.items(): H[k] = {"value": v[0], "unit": v[1], "kind": v[2], "from": v[3], "what": "", "tol": 0.}
    P = {k: v["total_g"] for k, v in M["parts"].items()}
    for q in (1, 100, 10000): put(f"cost_{q}", cost.actuator(d, None, q)["unit_cost"], "USD", "knee/cost.py", f"each at {q:,}", tol=.03)
    return H, d

def show(H):
    for k, v in H.items(): print(f"  {k:20s} {v['value'] if isinstance(v['value'], str) else format(v['value'], '.4g'):>10} {v['unit']:12s} {v['kind']:9s} {v['what']}")

def main(a):
    t = time.time(); H, d = collect(); show(H); print(f"  {len(H)} numbers in {time.time() - t:.0f} s")
    if "--write" in a: FILE.write_text(json.dumps({"_what": "python -m knee.headline --write. Headline numbers of design/knee.json, each with its kind and its script", "design": d.get("name"), "numbers": H}, indent=1, ensure_ascii=False)); print("  wrote", FILE.relative_to(ROOT))
    if "--check" in a:
        old = json.loads(FILE.read_text())["numbers"]; bad = []
        for k in sorted(set(old) | set(H)):
            if k not in H or k not in old: bad.append(f"{k}: only in {'the file' if k in old else 'the run'}"); continue
            x, y = old[k]["value"], H[k]["value"]
            if (isinstance(x, str) and x != y) or (not isinstance(x, str) and abs(y - x) > H[k]["tol"] * abs(x) + 1e-9): bad.append(f"{k}: file says {x}, source gives {y} (allowed {H[k]['tol']:.1%})")
        print("  headline numbers agree with their sources" if not bad else "  DRIFT:\n    " + "\n    ".join(bad)); return 1 if bad else 0
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
