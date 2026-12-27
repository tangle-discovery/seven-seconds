"""The knee's rubber end stops (dense/sub/thigh.py stop_bumper): how much of a blow does the rubber take before it is flat? By hand.

Rubber as a block glued to its steel plate, pressed by the shin's hard face at the stop's radius. Pressure s = Ec / 3 (1 / l^2 - l), l the height left over the height at rest; Ec = E (1 + 2 k S^2); S = pressed area over free side area. Energy is the area under that curve.
E from the hardness by Gent 1958. A quick blow meets stiffer rubber than a slow one: `quick` multiplies the pressure, 1 to 2. Friction at the knee, bending of bracket and shin and the rubber's own losses are left out.
python analysis/structure/stop.py        writes stop.json"""
import json, math, pathlib, re, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from knee import motion
from layout import Layout
L = Layout(); G = 9.81; src = (ROOT / "dense/sub/thigh.py").read_text(); lay = (ROOT / "dense/lay.py").read_text(); num = lambda pat, t=src: [float(q) for q in re.search(pat, t).groups()]
high, = num(r"BUMP_H = ([\d.]+)"); r0, r1, z0 = num(r"STOP_R = \(([\d.]+), ([\d.]+)\); STOP_Z = \(([\d.]+),"); plate, = num(r"pl = less\(slab\(rect\(lx - 3, ly - 2\.4, \.8\), 0, ([\d.]+)"); less, = num(r"lx, ly = Z0 - z0 - ([\d.]+), r1 - r0"); shore, = num(r"rubber, ([\d.]+) Shore A"); bend, = num(r"knee_range=\(-[\d.]+, ([\d.]+)\)", lay)
lx, ly, t, r = L.z_th1 - z0 - less, r1 - r0, high - plate, (r0 + r1) / 2; A = lx * ly; S = A / (2 * t * (lx + ly)); E = .0981 * (56 + 7.62336 * shore) / (.137505 * (254 - 2.54 * shore)); KS = .53; Ec = E * (1 + 2 * KS * S * S)
LIMIT = .5                                                                                              # share of its height a glued block is pressed flat in a rare blow and still comes back: assumed
push = lambda e: Ec / 3 * ((1 - e)**-2 - (1 - e)) * A * r / 1000                                        # N·m at the knee
work = lambda e: Ec / 3 * (1 / (1 - e) - 1 - (1 - (1 - e)**2) / 2) * A * t / 1000                       # J
angle = lambda e: e * t / r                                                                             # rad


def solve(f, lo=0.0, hi=.98):
    """Pressed share at which f turns positive, or None if the rubber is flat before."""
    if f(hi) < 0: return None
    for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) < 0 else (lo, m)
    return hi


if __name__ == "__main__":
    b = motion.robot(None); imp = json.loads((ROOT / "analysis/motion/impact.json").read_text()); Jr = imp["inputs"]["rotor_inertia_kgm2"]["value"] * imp["inputs"]["ratio"]**2; T0 = json.loads((ROOT / "design/spec.json").read_text())["peak_torque_Nm"]
    reach = b["shank"] + .03; leg = b["I_shank"] + b["m_shank"] * b["c_shank"]**2 + b["m_foot"] * reach**2; I = leg + Jr; weigh = (b["m_shank"] * b["c_shank"] + b["m_foot"] * reach) * G; W = work(LIMIT)
    show = lambda e: dict(pressed_share=None if e is None else round(e, 3), degrees=None if e is None else round(math.degrees(angle(e)), 2), knee_Nm=round(push(e)) if e is not None and e <= .6 else "no value: past 60 % the rubber is no spring any more and the steel behind it takes the blow", within_the_rubber=bool(e is not None and e <= LIMIT))
    speeds = sorted({(q["knee_rate_rad_s"]) for q in json.loads((ROOT / "page/data/motion.json").read_text())["impact"]["rows"]}); blows = []
    for w in speeds:
        K = I * w * w / 2; blows.append(dict(knee_rad_s=w, energy_J=round(K, 1), rubber_takes_pct=round(100 * min(1, W / K)), rubber_takes_if_quick_twice_pct=round(100 * min(1, 2 * W / K)), brake_with_the_motor_deg=round(math.degrees(K / T0), 1), **show(solve(lambda e: work(e) - K))))
    drop = weigh; out = dict(_about=__doc__, bumper=dict(area_mm2=round(A, 1), rubber_over_the_plate_mm=t, radius_mm=r, shape_factor=round(S, 3), hardness_shore_A=shore, E_MPa=round(E, 2), E_in_the_block_MPa=round(Ec, 2), flat_at_deg=round(math.degrees(t / r), 2)),
        rubber_can_take=dict(pressed_share=LIMIT, energy_J=round(W, 2), energy_if_quick_twice_J=round(2 * W, 2), knee_Nm=round(push(LIMIT)), degrees=round(math.degrees(angle(LIMIT)), 2), free_leg_speed_rad_s=round(math.sqrt(2 * W / I), 2), free_leg_speed_if_quick_twice_rad_s=round(math.sqrt(4 * W / I), 2)),
        moving=dict(leg_kgm2=round(leg, 4), rotor_at_the_knee_kgm2=round(Jr, 4), together_kgm2=round(I, 4)),
        a_motor=dict(torque_Nm=T0, leaning_slowly=show(solve(lambda e: push(e) - T0)), from_rest_at_the_rubber=show(solve(lambda e: work(e) - T0 * angle(e), lo=.02))), b_free_leg=blows,
        c_leg_drops_straight=dict(what="no power, no brake, no friction: the shank falls from level to hanging and meets the straight stop", energy_J=round(drop, 1), speed_rad_s=round(math.sqrt(2 * drop / I), 1), rubber_takes_pct=round(100 * min(1, W / drop)), **show(solve(lambda e: work(e) - drop))),
        block_needed_for_8_rad_s=dict(times_this_volume=round(I * 32 / W, 1), volume_mm3=round(A * t * I * 32 / W)),
        kinds=dict(E="published relation: A. N. Gent, On the relation between indentation hardness and Young's modulus, Rubber Chemistry and Technology 31 (4), 896-906, 1958, doi 10.5254/1.3542351, as printed in Wikipedia's article Shore durometer; the paper itself was not opened", shape_constant=f"{KS}, assumed", limit=f"{LIMIT}, assumed", quick="1 to 2, assumed", hardness="assumed in dense/sub/thigh.py", rest="computed by hand"))
    sud = out["a_motor"]["from_rest_at_the_rubber"]; v = next(q for q in blows if q["knee_rad_s"] == 8.0); out["answer"] = f"Leaning on it, yes: {T0:.0f} N·m presses the rubber by {100 * out['a_motor']['leaning_slowly']['pressed_share']:.0f} %, just inside our limit of {100 * LIMIT:.0f}. Full torque all at once, no: {100 * sud['pressed_share']:.0f} %, from rest and already touching. A free leg, no: at 8 rad/s it carries {v['energy_J']} J and the rubber takes {W:.1f} J, or {2 * W:.1f} J if quick rubber is twice as stiff. The rubber alone stops a leg of {out['rubber_can_take']['free_leg_speed_rad_s']:.1f} to {out['rubber_can_take']['free_leg_speed_if_quick_twice_rad_s']:.1f} rad/s. The drive has to brake first: {v['brake_with_the_motor_deg']} degrees at full torque from 8 rad/s."
    (pathlib.Path(__file__).with_suffix(".json")).write_text(json.dumps(out, indent=1, ensure_ascii=False)); print(json.dumps({k: q for k, q in out.items() if k != "_about"}, indent=1, ensure_ascii=False))
