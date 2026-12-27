"""Checks knee/cost.py against numbers it was not built from, and fits the machining time on one half of a public index only.
    python analysis/cost/check.py        writes analysis/cost/check.json and prints the error table
Misses stay in the table."""
import csv, json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import cost
HERE = pathlib.Path(__file__).resolve().parent
IN = 25.4
# part: (features counted by hand from the published spec, box volume cm3, finished mass fraction of the box (assumed), kind)
FEAT = {"M01": 7, "M02": 13, "M03": 25, "M04": 13, "M05": 14, "M06": 30, "M07": 52, "M08": 26, "M09": 16, "M10": 6, "M11": 6, "M12": 11, "F01": 18, "F02": 24,
        "T01": 4, "T02": 7, "T03": 3, "T04": 6, "T05": 9, "T06": 4}
MATF = {"Aluminum": 1.0, "Brass": 0.9, "Delrin": 0.8, "PEEK": 1.1, "Steel 1018": 1.6, "Steel 4140": 2.0, "Stainless": 2.5, "Titanium": 3.5}
TRAIN = {"M01", "M03", "M05", "M07", "M09", "M12", "F01", "T01", "T03", "T05"}         # odd ones; the rest are never seen by the fit
def f_mat(name): return next(v for k, v in MATF.items() if name.startswith(k))
def vol(env):
    s = env.replace("in", "").replace("×", "x").replace("Ø", "D"); n = [float(x.replace("D", "")) for x in s.split("x")]
    return (math.pi / 4 * n[0] ** 2 * n[1] if "D" in s else n[0] * n[1] * n[2]) * IN ** 3 / 1000
rows = [r for r in csv.DictReader(open(HERE / "quotedpart-index-2026-12.csv")) if r["table"] == "basket" and r["part_id"] in FEAT]

def fit():
    parts = {r["part_id"]: r for r in rows if r["qty"] == "1"}
    def mats(ids):
        X, y, S, s = [], [], [], []
        for i in ids:
            r = parts[i]; m = f_mat(r["material"]); t = 1.15 if ("0.001" in r["tolerance"] or "0.0005" in r["tolerance"]) else 1.0
            X.append([t, t * FEAT[i] * m ** 0.5, t * vol(r["envelope"]) * 0.45 * m]); y.append(float(r["run_min_per_part"])); S.append([1, FEAT[i]]); s.append(float(r["setup_min_per_lot"]) - (15 if t > 1 else 0))
        return map(np.array, (X, y, S, s))
    X, y, S, s = mats(sorted(TRAIN)); w = 1 / y
    from scipy.optimize import nnls
    a, _ = nnls(X * w[:, None], y * w); b, *_ = np.linalg.lstsq(S, s, rcond=None)
    Xt, yt, St, st = mats(sorted(set(FEAT) - TRAIN))
    return a, b, dict(train_run_err_pct=(100 * (X @ a / y - 1)).round(0).tolist(), test_run_err_pct=(100 * (Xt @ a / yt - 1)).round(0).tolist(), test_ids=sorted(set(FEAT) - TRAIN), test_setup_err_pct=(100 * (St @ b / st - 1)).round(0).tolist())

def machining():
    out = []
    qp = {"markup_us_eu": 1.30, "learn_per_doubling": 0.90, "learn_floor": 0.60, "finish_lot": 120.0, "finish_each": 3.0, **{k: cost.INPUTS[k][0] for k in ("setup_min", "setup_min_feature", "run_min_base", "run_min_feature", "run_min_cm3")}}
    for r in rows:
        if r["part_id"] in TRAIN: continue
        m = r["material"]; dens = {"Alu": 2.7, "Bra": 8.5, "Del": 1.42, "PEE": 1.3, "Ste": 7.85, "Sta": 7.95, "Tit": 4.43}[m[:3]]; v = vol(r["envelope"])
        rate = 155 if r["part_id"].startswith("F") else 95 if r["part_id"].startswith("T") else 100
        p, *_ = cost.machined(float(r["qty"]), FEAT[r["part_id"]], v * 1.15, v * 0.55 * dens, dens, float(r["material_usd_per_lb"]) / 0.45359, rate, f_mat(m), tight="0.001" in r["tolerance"] or "0.0005" in r["tolerance"], finish=r["finish"] != "none", markup=1.30, inputs=qp)
        out.append(dict(part=r["part_id"], qty=int(r["qty"]), published=float(r["unit_price_usd"]), model=round(float(p), 2), err_pct=round(100 * (float(p) / float(r["unit_price_usd"]) - 1), 1)))
    return out

SIMPLE = [["STM32G431", 1], ["DRV8353RS", 1], ["BSC030N08NS5", 12], ["CSS2H-2512", 3], ["GRM32", 6], ["TCAN3414", 1], ["AS5047P", 2], ["XT30PW22", 2]]   # what the RobStride 04 teardown shows, nearest parts in buyable.json
# whole actuators. Outside: size, mass, ratio and price are published. Inside (teeth, planets, slots, split of mass) is assumed unless a teardown says so.
def _act(od, stack, slots, poles, kind, zs, zp, zr, n, m, b, masses, s1=None, balls=3, turns=12, xrb=True):
    g = {"kind": kind, "stage2": dict(z_sun=zs, z_planet=zp, z_ring=zr, planets=n, m_mm=m, face_mm=b)}
    if s1: g["stage1"] = dict(zip(("z_sun", "z_planet", "z_ring", "planets", "m_mm", "face_mm"), s1))
    return {"motor": dict(slots=slots, poles=poles, stack_mm=stack, stator_od_mm=od * 0.88, stator_id_mm=od * 0.62, housing_od_mm=od, turns_per_tooth=turns), "gear": g, "mech": {"ball_bearings": balls, "board_parts": SIMPLE, "torque_gauges": 0}, "_xrb": xrb}
B = [
 dict(id="RobStride 04", price=246.0, src="https://sonnyrobotics.com/products/robstride-rs04-motor; 255 USD at https://www.seeedstudio.com/Robostride-04-Actuator-p-6775.html", mass_g=1420, note="Out-runner, planetary 9:1, DRV8353 and paired MOSFETs: teardown https://fasttube.cc/en/v/LNsyqlrq1cY",
      d=_act(120, 16, 36, 42, "planetary1", 12, 42, 96, 3, 0.9, 14, None), xrb=True),
 dict(id="RobStride 03", price=225.0, src="https://www.seeedstudio.com/Robostride-03-Actuator-p-6774.html", mass_g=880, note="Planetary 9:1", d=_act(106, 12, 36, 42, "planetary1", 12, 42, 96, 3, 0.75, 11, None)),
 dict(id="Damiao DM-J10010L-2EC", price=525.0, src="https://www.roboticscenter.ai/store/product/damiao-dm-j10010l-2ec", mass_g=1375, note="120 mm by 53 mm, 10:1", d=_act(120, 15, 36, 42, "planetary1", 12, 48, 108, 3, 0.8, 14, None)),
 dict(id="CubeMars AK80-64", price=889.90, src="https://www.cubemars.com/product/ak80-64-kv80-robotic-actuator.html", mass_g=850, note="98 mm by 61.9 mm, 64:1 in two stages", d=_act(98, 9, 36, 42, "planetary2", 12, 36, 84, 3, 0.8, 11, None, s1=(12, 36, 84, 3, 0.6, 7))),
 dict(id="Unitree G1 knee (spare part)", price=1533.0, src="https://sonnyrobotics.com/products/unitree-g1-knee-pitch-motor", mass_g=1085, note="80 mm by 64 mm, 22.5:1 in two stages, 18 slots 16 poles (teardown, see CREDITS.md)", d=_act(80, 22, 18, 16, "planetary2", 16, 28, 72, 4, 0.8, 11, None, s1=(18, 27, 72, 3, 0.5, 7), turns=20)),
]
def whole():
    out = []
    for x in B:
        r = {q: cost.band(x["d"], None, q, "cn", 600) for q in (1000, 10000)}
        out.append(dict(id=x["id"], retail_usd=x["price"], source=x["src"], mass_g=x["mass_g"], note=x["note"], model_cost_cn_1000=round(r[1000]["p50"]), model_cost_cn_10000=round(r[10000]["p50"]), band_10000=[round(r[10000]["p10"]), round(r[10000]["p90"])], retail_over_cost_10000=round(x["price"] / r[10000]["p50"], 2)))
    return out

if __name__ == "__main__":
    a, b, info = fit(); mc = machining(); e = np.array([x["err_pct"] for x in mc])
    res = {"_about": "Outside checks of knee/cost.py. Read the misses.", "written_by": "analysis/cost/check.py"}
    res["1_machined_parts"] = dict(what="prices of ten machined parts at four quantities that the fit never saw", source=cost.QP, limit="Same publisher as the ten parts used for the fit, so this proves the form of the model, not the level of prices. Check 2 is the independent one.",
        n=len(e), median_abs_err_pct=float(np.median(abs(e)).round(1)), worst_pct=float(max(e, key=abs)), bias_pct=float(np.median(e).round(1)), fit=dict(run_min=[round(float(v), 4) for v in a], setup_min=[round(float(v), 2) for v in b]), rows=mc)
    # 2 an online shop's own price list, different company, different method
    v = (2.35 * 2.35 * 0.75) * IN ** 3 / 1000; scs = []
    for q, p in ((1, 359.62), (100, 81.75), (1000, 67.46)):
        m = float(cost.machined(q, 12, v * 1.15, v * 0.5 * 2.7, 2.7, 12.7, 100.0, 1.0, tight=False, markup=1.3)[0]); scs.append(dict(qty=q, published=p, model=round(m, 2), err_pct=round(100 * (m / p - 1))))
    res["2_sendcutsend_part"] = dict(what="6061 part 2.35 by 2.35 in; thickness 0.75 in and twelve features assumed because the page does not give them", source="https://industrial.midgardsource.com/blog/one-part-or-a-thousand", rows=scs)
    # 3 gears at volume
    gr = []
    R = lambda reg: tuple(cost._I(k + "_" + reg, None) for k in ("rate_turn", "rate_gear", "rate_hand", "steel", "markup"))
    for q, lo, hi in ((1000, 4.0, 8.0), (10000, 2.5, 8.0)):
        m = float(cost.gear_part(q, 30, 11, 25.6, 25, False, R("cn"))); mu = float(cost.gear_part(q, 30, 11, 25.6, 25, False, R("cn"), ground=False))
        gr.append(dict(qty=q, published_range=[lo, hi], model_ground=round(m, 2), model_hobbed_and_hardened=round(mu, 2), inside=bool(lo <= mu <= hi)))
    qb = float(cost.gear_part(50, 40, 25, 105, 1200, False, (95 * 1.0678, 100 * 1.0678, 60, 3.0, 1.0)))
    res["3_gears"] = dict(rows=gr, source="https://www.cisri-atm.com/gear-and-transmission/planetary-gear-manufacturing-pm-vs-mim-vs-hobbing-260718.html (hobbed planetary gears)", worked_example=dict(what="module 2.5, 40 teeth, 25 mm face, 50 off, cost before margin", published_eur=44.01, model_eur=round(qb / 1.0678, 2), err_pct=round(100 * (qb / 1.0678 / 44.01 - 1)), source=cost.QB))
    # 4 whole actuators
    w = whole(); res["4_whole_actuators"] = dict(what="factory cost from the model against retail price. The two are different things: the ratio is gross margin, reseller and small-lot premium together.", yardstick="Unitree's own gross margin on robot components was 59.36 percent in 2025, so price over cost of 2.46 is normal for one maker (prospectus p. 213, https://www.unitree.com/disclosure/listedinfo/announcement/)", rows=w)
    # 5 Unitree's audited cost
    cny = 61278.0; share = (0.40, 0.60); joints = (23, 29); lo = cny * share[0] / joints[1] / cost.INPUTS["cny_per_usd"][0]; hi = cny * share[1] / joints[0] / cost.INPUTS["cny_per_usd"][0]
    knee = next(x for x in w if "G1 knee" in x["id"]); 
    res["5_unitree_cost_per_joint"] = dict(what="cost of sales per humanoid in 2025, 61,278 CNY over 5,215 robots, times actuator share 40 to 60 percent, over 23 to 29 joints", average_joint_usd=[round(lo), round(hi)], model_knee_usd=knee["model_cost_cn_10000"], reading="The knee is the largest joint, so it should sit above the average. The share is McKinsey's for humanoids in general, not Unitree's.",
        source="https://www.roboticsreviewed.com/research/humanoid-robot-component-cost-breakdown/ from the prospectus; share from McKinsey, same page")
    res["6_maker_statement"] = dict(what="a Shanghai joint maker says some basic joints are down to the hundreds of yuan and small joints with driver to 300 to 400 CNY", usd=[45, 60], source=cost.NBD, reading="Small joints, not a 140 N m knee. The model has no way to reach that number at 10,000; at 300,000 a year the makers cast, sinter and wind in-house.")
    # 8 magnets: one maker's public price steps against the magnet line of our own knee
    sys.path.insert(0, str(HERE)); import parts as _p
    n = _p.K["motor"]["poles"]; ml = []
    for q, lo, hi in ((100, 0.80, 2.50), (10000, 0.20, 1.00)):
        each = float(cost.actuator(_p.K, _p.cost_masses(), q)["lines"]["magnets"]) / n; ml.append(dict(actuators=q, magnets=q * n, published_each_usd=[lo, hi], model_each_usd=round(each, 2), inside=bool(lo <= each <= hi)))
    res["8_magnets"] = dict(what="two listings for arc magnets, N30SH to N45SH, price steps by quantity; the size is not stated, so the range is wide", source="https://dawa-magnet.en.made-in-china.com/product/HvnJDtZAVlUP/China-N30sh-N45sh-Neodymium-Arc-Magnets-Custom-Segment-Magnet-for-Motors.html and /product/wSAQkcXykHYO/", rows=ml)
    print("8", ml)
    # 7 what check 2 does to our own number
    sys.path.insert(0, str(HERE)); import parts
    d = json.loads(json.dumps(parts.K)); cm = parts.cost_masses(); L1 = cost.actuator(d, cm, 100); LN = L1["lines"]; mach = ("rotor_ring_and_hub", "carriers_and_output_flange", "housing_barrel", "front_housing", "rear_cover", "keeper_tube_small")
    sm = float(sum(LN[k] for k in mach)); f = scs[1]["published"] / scs[1]["model"]; grow = float(L1["unit_cost"]) / float(sum(v for k, v in LN.items() if k not in ("scrap_and_rework", "factory_overhead")))
    res["7_our_100_off_if_shops_ask_that_much"] = dict(what="the machined parts of our own knee at 100, scaled by the miss in check 2", machined_usd=round(sm), factor=round(f, 2), unit_cost_usd=round(float(L1["unit_cost"])), unit_cost_if_so_usd=round(float(L1["unit_cost"]) + sm * (f - 1) * grow), reading="Quote both. The band in cost.band() does not contain the second figure, because it draws inputs and does not know that shops differ this much.")
    json.dump(res, open(HERE / "check.json", "w"), indent=1)
    print("1 held-out machined parts: median abs error %.0f pct, worst %.0f, bias %.0f" % (np.median(abs(e)), max(e, key=abs), np.median(e)))
    print("2 online shop part:", scs); print("3 gears:", gr, res["3_gears"]["worked_example"])
    for x in w: print("4", x["id"], "retail", x["retail_usd"], "model", x["model_cost_cn_10000"], x["band_10000"], "ratio", x["retail_over_cost_10000"])
    print("7", res["7_our_100_off_if_shops_ask_that_much"])
    print("5", res["5_unitree_cost_per_joint"]["average_joint_usd"], "model knee", knee["model_cost_cn_10000"])
