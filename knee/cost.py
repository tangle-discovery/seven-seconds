"""What the actuator costs to make, at 1, 100 and 10,000, from processes and price breaks. No fitted totals.

    actuator(design, masses=None, qty=1, region=None, inputs=None) -> dict
        design : design/knee.json as a dict (keys motor, gear, mech), or the same nested keys holding numpy arrays
        masses : {part: grams}; the parts knee.actuator.compose() names are understood, anything missing is estimated
        qty    : one number, or an array that broadcasts against the design
        region : "us_eu" or "cn"; None means us_eu below 1,000 and cn from 1,000 up
        inputs : overrides of INPUTS by name (numbers or arrays), for ranges and for people who know better
        returns {"unit_cost", "lines": {line: USD}, "groups": {...}, "tooling_in_it", "winding_way", "region"}   all USD, December 2026
    band(design, masses, qty, n=2000)  -> p10, p50, p90 with every input drawn from its own range
    many(rows, qty) -> array            list of designs in one call, about 40 microseconds each

Cost here is FACTORY COST: bought parts at the price we pay, made parts at a supplier's price, assembly, test and scrap.
It leaves out our own engineering, warranty, sales margin, freight and tax.
Every input below is published (with its link) or assumed (with a range). The errors against outside numbers are in
analysis/cost/check.json, written by analysis/cost/check.py; read them before you quote a number from here.
"""
from __future__ import annotations
import functools, json, math, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PI = math.pi
QP = "https://quotedpart.com/data/cnc-cost-index-2026-12.csv (CC BY 4.0)"
QB = "https://quotebuddy.therness.com/en/blog/gear-cutting-cost-quoting"
QG = "https://quotebuddy.therness.com/en/blog/gear-grinding-cost"
ISO = "https://isocnc.com/resources/china-cnc-machining-cost/"
LAM = "https://cn-electricalsteel.com/prototype-motor-laminations-laser-stamping-wire-edm/"
MAG = "https://www.mainrichinternational.com/resources/articles/custom-neodymium-magnet-cost"
SMM = "https://news.metal.com/newscontent/7Q7GMZAS75VVIMA4RAHA6NOGJT2OGFY7NLX6S3Y-pr-nd-chain-edges-up-narrowly-dysprosium-series-retreats-from-highs-smm-rare-earth-weekly-review"
JLC = "https://jlcpcb.com/help/article/pcb-assembly-price"
NBD = "https://www.nbd.com.cn/articles/2026-04-07/4328132.html"
NEED = "https://statorwindingmachine.com and http://www.motor-machinery.com/product/Needle-Winding-machine.html (60 to 70 s a stator)"
HSK = "https://gearsolutions.com/features/hard-gear-skiving-with-high-performance-tools-an-innovative-technology-for-future-drivetrains/"
SOU = "https://www.researchgate.net/publication/224062332_Manufacturing_Methods_of_Stator_Cores_with_Concentrated_Windings"
NIDE = "https://salesdpti-nide.en.made-in-china.com/product/WwFxCpDOylkV/China-3-Stations-BLDC-Motor-Segmented-Stator-Automatic-Needle-Coil-Winding-Machine.html"
WAYS = ("needle, whole core", "by hand, whole core", "loose teeth, by hand", "loose teeth, by machine")
ECB = "ECB reference rates, 23 December 2026"

# name: (value, low, high, unit, kind, source or reason)
INPUTS = {
    "usd_per_eur": (1.0678, 1.0678, 1.0678, "USD", "published", ECB),
    "cny_per_usd": (6.703, 6.703, 6.703, "CNY", "published", ECB + ", cross rate"),
    # shop rates, USD an hour
    "rate_turn_us_eu": (95, 60, 140, "USD/h", "published", QP + "; range " + ISO),
    "rate_mill_us_eu": (100, 60, 120, "USD/h", "published", QP + "; range " + ISO),
    "rate_gear_us_eu": (110, 95, 170, "USD/h", "published", QB + " and " + QG + " (95 to 160 EUR/h)"),
    "rate_hand_us_eu": (60, 45, 85, "USD/h", "published", QP + " deburr bench rate"),
    "rate_turn_cn": (30, 20, 80, "USD/h", "published", ISO),
    "rate_mill_cn": (32, 20, 50, "USD/h", "published", ISO),
    "rate_gear_cn": (40, 25, 60, "USD/h", "assumed", "5-axis and grinding rates in " + ISO + " start at 50"),
    "rate_hand_cn": (8, 5, 12, "USD/h", "assumed", "burdened assembly labour, Yangtze delta"),
    # machining time model, fitted on half of the QuotedPart index and tested on the other half (analysis/cost/check.py)
    "setup_min": (153, 115, 190, "min per lot", "computed", "fit on ten parts of " + QP + ", analysis/cost/check.py; setup plus programming"),
    "setup_min_feature": (0.44, 0, 2.5, "min per lot per feature", "computed", "fit, analysis/cost/check.py"),
    "run_min_base": (1.41, 0.8, 2.2, "min", "computed", "fit, analysis/cost/check.py"),
    "run_min_feature": (0.548, 0.40, 0.80, "min per feature", "computed", "fit, analysis/cost/check.py"),
    "run_min_cm3": (0.0229, 0.015, 0.045, "min per cm3 of aluminium cut away", "computed", "fit, analysis/cost/check.py"),
    "learn_per_doubling": (0.90, 0.88, 0.93, "ratio", "published", QP + ", 10 percent per doubling above 100, floor 60 percent"),
    "learn_floor": (0.60, 0.45, 0.70, "ratio", "published", QP),
    "markup_us_eu": (1.30, 1.2, 1.54, "ratio", "published", QP + " (30 percent); 35 percent margin in " + QB),
    "markup_cn": (1.20, 1.1, 1.35, "ratio", "assumed", "volume contract"),
    "finish_lot": (120, 80, 200, "USD per lot", "published", QP + ", outside finish share at quantity 1"),
    "finish_each": (3.0, 1.2, 5.0, "USD a part", "published", QP + ", outside finish share at quantity 1,000"),
    # metal, USD per kg
    "al7075_us_eu": (29.5, 25, 33, "USD/kg", "published", QP + " (13.40 USD/lb)"),
    "al7075_cn": (6.5, 5, 9, "USD/kg", "assumed", "about twice the exchange metal price"),
    "steel_us_eu": (7.2, 3.2, 10, "USD/kg", "published", QP + " (4140, 3.25 USD/lb)"),
    "steel_cn": (1.22, 0.9, 1.95, "USD/kg", "published", "18CrNiMo7-6 at 8,200 CNY/t, https://chanpin.gongchang.com/show/906586436/"),
    "stock_margin_mm": (3.0, 2, 5, "mm", "assumed", "bar over finished size"),
    # gears
    "gear_setup_min": (150, 120, 240, "min per gear type", "published", QB + " (240 EUR at 95 EUR/h)"),
    "gear_cut_min_tooth": (0.045, 0.03, 0.10, "min a tooth", "assumed", "0.10 at module 2.5 and 25 mm face in " + QB + "; ours are module 0.4 to 0.8 and under 12 mm"),
    "ring_cut_min_tooth": (0.08, 0.05, 0.15, "min a tooth", "assumed", "skiving or shaping from inside"),
    "grind_setup_min": (135, 90, 180, "min per gear type", "published", QG + " (1.5 to 3 h)"),
    "grind_min_tooth": (0.05, 0.03, 0.15, "min a tooth", "published", QG + ", low end of module 2 to 3"),
    "ring_grind_min_tooth": (0.30, 0.15, 0.60, "min a tooth", "published", QG + ", profile grinding at module 2 to 3"),
    "ring_ground": (0.0, 0, 0, "0 or 1", "assumed", "ring gears skived then nitrided, not ground; set 1 to grind them"),
    # a ring that is carburised, quenched and finished hard: skiving again after the furnace, and the outside ground round
    "ring_hard_setup_min": (240, 150, 480, "min per gear type", "assumed", "twice the soft set-up: the ring is trued to its teeth after the quench; no shop or price on file for module 0.6"),
    "ring_hard_min_tooth": (0.08, 0.04, 0.25, "min a tooth", "assumed", "as the soft cut, one light pass"),
    "ring_hard_tool": (5.3, 2.3, 20, "USD a ring", "published", HSK + ": 2.30 to 5.30 USD a part at module 1.63, 92 teeth, 24 mm; finer teeth wear faster, so the top is a guess"),
    "ring_hard_tool_lot": (1800, 800, 4000, "USD", "assumed", "one carbide skiving cutter for module 0.6, ours to pay; not on file"),
    "ring_hard_grind_min_tooth": (0.6, 0.3, 1.5, "min a tooth", "assumed", "grinding the gaps one by one after the quench with a small formed wheel. One shop lists it from module 0.5, bores 40 to 400 mm, DIN 5 to 6, after hardening, from one piece, 12 to 20 days (https://hxcnc.com/product/internal-ring-gears/); its price is not on file"),
    "ring_hard_grind_wheel": (150, 60, 400, "USD a lot, and again every 100 rings", "assumed", "small plated wheel ground to this gap; not on file"),
    "ring_outside_grind_min": (6, 3, 15, "min a ring", "assumed", "outside and six lugs, on a mandrel between the teeth"),
    "ring_gate_min": (12, 5, 30, "min a ring", "assumed", "sleeve and lugs masked before the furnace, roundness over pins in 24 gaps after it (analysis/gear/ring2_note.md)"),
    "ring_gate_fail": (0.15, 0.03, 0.5, "share of rings", "assumed", "set aside after the quench because they are more than 0.06 mm out of round. No shop has said whether it can hold that on a 2.1 mm rim; the first charge tells"),
    "ring_lpc_lot": (450, 250, 900, "USD a lot", "assumed", "low pressure carburising and gas quench, smallest furnace charge; not on file"),
    "gear_inspect_min": (2.0, 1, 4, "min a gear", "published", QG + ", one in five for 20 min"),
    "heat_treat_each": (2.2, 0.8, 6.5, "USD a gear", "published", "6.50 EUR for a gear thirty times heavier in " + QB),
    "heat_treat_lot": (250, 150, 400, "USD a lot", "assumed", "furnace minimum charge"),
    "wheel_each": (0.6, 0.3, 1.8, "USD a gear", "published", "1.80 EUR at module 4 in " + QG),
    # laminations
    "lam_laser_each": (4.5, 2.0, 8.0, "USD a lamination, one to ten stators", "published", LAM),
    "lam_laser_floor": (1.1, 0.6, 2.0, "USD a lamination at 100 stators", "assumed", "nested sheets, eight parts on a sheet"),
    "lam_die": (40000, 15000, 100000, "USD", "published", LAM),
    "lam_stamp_each": (0.10, 0.04, 0.30, "USD a lamination", "published", LAM + " gives 0.30; thin coil steel in a carbide die is less"),
    "lam_scrap_factor": (3.2, 2.4, 4.5, "sheet mass over stack mass", "assumed", "ring from a square, rotor blank wasted"),
    "si_steel": (3.0, 1.7, 6.0, "USD/kg", "published", "1.6 to 4.0 USD/kg for 0.20 mm grades, https://huaxinelecsteel.com/steel-prices"),
    "cofe": (110, 60, 180, "USD/kg", "assumed", "no public price for VACODUR 49 found"),
    # winding
    "wind_hand_min_turn": (0.35, 0.2, 0.6, "min a turn by hand", "assumed", "a bundle laid by hand, one tooth at a time"),
    "wind_hand_fix_min": (150, 90, 240, "min", "assumed", "liner, leads, lacing, hipot, by hand"),
    "wind_machine_s": (65, 40, 90, "s a stator", "published", NEED),
    "wind_machine_fix_min": (9, 5, 15, "min", "assumed", "liner machine, star joint, lead dressing, surge test"),
    "wind_tool": (6000, 2500, 12000, "USD", "assumed", "needle nozzle, tooth covers, program"),
    "copper": (16, 13, 22, "USD/kg", "assumed", "class 200 round wire, metal plus drawing and enamel"),
    "fill_needle_max": (0.40, 0.35, 0.42, "bare copper over whole slot", "published", SOU + " (needle about 0.4; two coils must stand 3.5 to 4 wire diameters apart)"),
    "fill_hand_max": (0.40, 0.35, 0.45, "bare copper over whole slot", "assumed", "no published figure for a hand in a one-piece core; taken no better than the best needle figure, analysis/assembly/stator_split.json; settle by winding one tooth"),
    "wind_seg_s": (10, 6, 20, "s a loose tooth of 21 turns, machine", "published", NIDE + " (20 s for 2 pieces)"),
    "wind_seg_load_s": (12, 6, 25, "s a loose tooth", "assumed", "load, moulded end caps, unload"),
    "wind_seg_join_min": (5, 3, 10, "min a stator", "assumed", "close 24 teeth to a ring on a mandrel, band round them, gauge the bore"),
    "wind_seg_tool": (15000, 6000, 40000, "USD", "assumed", "end cap mould, closing fixture"),
    "wind_seg_hand_min": (0.10, 0.05, 0.2, "min a turn on a loose tooth, hand-guided winder", "assumed", "no threading through a mouth"),
    "wind_seg_hand_fix_min": (240, 150, 400, "min", "assumed", "24 loose teeth: caps, liners, close on a mandrel, join the leads, by hand"),
    "lam_seg_cut": (1.4, 1.2, 1.8, "times the laser price of a whole ring", "assumed", "24 single teeth: longer cut, loose small parts, faces held to 0.01 mm"),
    "pot_kg": (45, 25, 80, "USD/kg", "assumed", "filled epoxy in kits"),
    "pot_min": (12, 6, 25, "min", "assumed", "mask, pour, vacuum, clean the bore"),
    # magnets
    "mag_blank_cny": (316, 306, 326, "CNY/kg", "published", SMM + " (45SH, 3 December 2026)"),
    "mag_yield": (0.45, 0.3, 0.6, "finished over blank", "assumed", "small arcs ground from block"),
    "mag_grind_each": (0.12, 0.05, 0.35, "USD a piece", "published", MAG + " brackets it: 0.05 to 0.19 for arcs under 1 g at 28,000"),
    "mag_lot": (450, 200, 900, "USD a lot", "published", MAG + ", from 1.50 to 24.43 a piece at 20 to 100 pieces"),
    "mag_glue_min": (0.5, 0.15, 1.0, "min a magnet by hand", "assumed", "place, press, check polarity"),
    # board
    "pcb_cm2": (0.10, 0.05, 0.20, "USD per cm2 at volume", "assumed", "six layers, 2 oz"),
    "pcb_lot": (180, 90, 350, "USD a lot", "assumed", "tooling and test, six layers 2 oz"),
    "smt_joint": (0.0016, 0.0012, 0.004, "USD a joint", "published", JLC),
    "smt_lot": (60, 34, 400, "USD a lot", "published", JLC + " (51.12 double side set-up plus stencil 8.21)"),
    "smt_parts_small": (4.0, 2.5, 7.0, "USD a board at 100", "assumed", "about ninety small parts, inductor, regulator"),
    "ic_volume_cn": (0.65, 0.45, 0.9, "of the distributor price at 10,000", "assumed", "factory-direct contracts; distributor breaks stop near 5,000"),
    # bearings and hardware
    "xrb_us_eu_1": (237.35, 179, 376, "USD", "published", "THK RAU5005 237.35 https://www.motion.com/products/sku/18949320, IKO CRBT505A 375.60 https://www.bdiexpress.com/us/en/Bearings/CRBT-505-A-C1/p/23283164"),
    "xrb_us_eu_100": (150, 100, 200, "USD", "assumed", "distributor quantity break, not on file"),
    "xrb_cn_1": (52, 52, 87, "USD", "published", "350 to 585 CNY, https://www.caitongtong.com/supply/403563410.html"),
    "xrb_cn_10000": (18.1, 12, 25, "USD", "published", "https://zmtbearing.en.made-in-china.com/product/kEeYDVoOCWpi/"),
    "ball_us_eu": (12, 4.4, 28, "USD", "published", "6705ZZ 4.37 to 28 USD, https://www.lily-bearing.com/products/6705zz"),
    "ball_cn": (1.2, 0.5, 2.8, "USD", "published", "6705ZZ 2.80 USD a piece, https://www.sdtflbearing.com/products/thin-section-ball-bearings-6705zz; less at volume"),
    "needle_us_eu": (4.5, 2, 9, "USD a planet", "assumed", "INA K3 and K4 cages, small lots"),
    "needle_cn": (0.45, 0.2, 1.0, "USD a planet", "assumed", "cage or loose rollers at volume"),
    "strain_wave_us_eu": (1100, 800, 1500, "USD a set", "published", "https://humanoid.guide/humanoid-joint-actuator-cost"),
    "strain_wave_cn": (95, 60, 200, "USD a set", "assumed", "planetary is a fifth of it on the same page; Chinese volume quotes vary widely"),
    "small_hardware_us_eu": (22, 12, 40, "USD", "assumed", "screws, circlips, dowels, seal 5.04 GBP, O-rings"),
    "small_hardware_cn": (2.2, 1.2, 4, "USD", "assumed", "the same at volume"),
    "chem_us_eu": (9, 5, 16, "USD", "assumed", "6 g grease at 302 EUR/kg, 2 g retainers at 41 EUR for 50 ml, waste of opened packs"),
    "chem_cn": (1.3, 0.8, 2.5, "USD", "assumed", "grease at 90 EUR/kg in a 180 kg drum"),
    # assembly and test
    "gauge_each_us_eu": (10.2, 6, 20, "USD a pair of shear grids", "published", "https://www.omega.com/pptst/sgt_shear_gages.html (51 USD for five)"),
    "gauge_each_cn": (0.8, 0.3, 2.5, "USD a pair of shear grids", "assumed", "foil gauges by the ten thousand; price not on file"),
    "assy_min_1": (1050, 630, 1710, "min", "assumed", "build.json: 617 min of hands on parts after winding, magnets and board are done, 190 of them on the six torque gauges, times 1.7 for a first rebuild"),
    "assy_min_100": (141, 85, 250, "min", "assumed", "build.json hands-on time for each of 100, winding, magnets, board and test apart"),
    "assy_line_s": (90, 30, 1200, "s a joint, whole line", "published", NBD + " (20 minutes before the line, 90 s after)"),
    "assy_line_rate": (320, 180, 600, "USD/h, whole line", "assumed", "eight people and the write-off of a 3 million USD line over 500,000 units"),
    "test_min": (10, 4, 20, "min", "assumed", "encoder map, cogging map, no-load, stall point, leak"),
    "yield_1": (0.80, 0.6, 0.95, "ratio", "assumed", "first builds scrap parts"),
    "yield_100": (0.93, 0.85, 0.97, "ratio", "assumed", ""),
    "yield_10000": (0.96, 0.92, 0.985, "ratio", "published", NBD + " (first pass above 96 percent)"),
    "factory_overhead": (1.12, 1.05, 1.25, "ratio", "assumed", "buying, stores, quality on everything that passes through"),
}


def _I(name, over):
    """The value used: the mean of low, best and high, because cost is lopsided and the best guess alone reads low."""
    if over and name in over:
        return over[name]
    v, lo, hi = INPUTS[name][:3]
    return (v + lo + hi) / 3.0


@functools.lru_cache(maxsize=None)
def _breaks():
    """Price breaks of the board's parts, USD, from analysis/buyable.json: {id: (qty array, price array)}."""
    d = json.loads((HERE.parent / "analysis" / "buyable.json").read_text())
    fx = {"USD": 1.0, "EUR": 1.0678, "GBP": 1.0678 / 0.8367, "SGD": 1.0678 / 1.3894, "JPY": 1.0678 / 172.73, "CNY": 1.0678 / 7.1575}
    out = {}
    for it in d["items"]:
        q = []
        for k, v in it.get("price", {}).items():
            if k.isdigit() and v["unit"] in fx and np.isscalar(v["value"]):
                q.append((int(k), v["value"] * fx[v["unit"]]))
        if q:
            q.sort(); out[it["id"]] = (np.array([a for a, _ in q], float), np.array([b for _, b in q], float))
    return out, d["board"]


def bought(part, n_pieces):
    """Distributor price of one piece when n_pieces are ordered; straight line between breaks in log-log, 3 percent a doubling past the last."""
    tab = _breaks()[0].get(part)
    if tab is None:
        return None
    q, p = tab; n = np.maximum(np.asarray(n_pieces, float), 1)
    y = np.exp(np.interp(np.log(n), np.log(q), np.log(p)))
    return np.where(n > q[-1], p[-1] * np.maximum((n / q[-1]) ** math.log2(0.97), 0.6), y)


def learning(qty, o=None):
    q = np.asarray(qty, float)
    return np.maximum(_I("learn_floor", o), _I("learn_per_doubling", o) ** np.maximum(0.0, np.log2(np.maximum(q, 1) / 100.0)))


def machined(qty, features, stock_cm3, net_g, density, usd_per_kg, rate, mat_factor=1.0, tight=True, finish=False, markup=1.3, setups=1.0, inputs=None, per_unit=1):
    """Price of one machined part when qty of it are bought in one lot. stock_cm3 is the bar or tube it is cut from."""
    o = inputs; q = np.maximum(np.asarray(qty, float) * per_unit, 1)
    removed = np.maximum(stock_cm3 - net_g / density, 0.0)
    setup = _I("setup_min", o) * setups + _I("setup_min_feature", o) * features + (15.0 if tight else 0.0)
    run = (_I("run_min_base", o) + _I("run_min_feature", o) * features * mat_factor ** 0.5 + _I("run_min_cm3", o) * removed * mat_factor) * (1.15 if tight else 1.0)
    buy_small = np.interp(np.log10(q), [0, 1, 2, 3], [1.45, 1.0, 0.85, 0.70])   # QuotedPart: 1.45 times for one piece, 5.75 falling to 4.00 USD/lb by the bar
    c = setup / 60 * rate / q + run * learning(q, o) / 60 * rate + stock_cm3 * density / 1000 * usd_per_kg * buy_small
    if finish:
        c = c + _I("finish_lot", o) / q + _I("finish_each", o) * np.where(np.asarray(rate) < 60, 0.6, 1.0)
    return c * markup, run, setup


def gear_part(qty, teeth, face_mm, od_mm, net_g, internal, rates, inputs=None, per_unit=1, ground=True, tooth_rows=1, hard=0.0):
    """Price of one gear: blank, teeth, case, grind, check. rates = (turn, gear, hand, steel USD/kg, markup)."""
    o = inputs; turn, gear, hand, steel, mk = rates
    q = np.maximum(np.asarray(qty, float) * per_unit, 1); L = learning(q, o)
    m = _I("stock_margin_mm", o); vol = PI / 4 * (od_mm + m) ** 2 * (face_mm + m) / 1000
    blank = (_I("setup_min", o) * 0.6) / 60 * turn / q + (1.2 + 0.05 * od_mm) / 60 * turn * L + vol * 7.85e-3 * steel * np.where(np.asarray(internal), 0.6, 1.0)
    k = 0.5 + 0.5 * np.asarray(face_mm, float) / 10.0        # longer face, longer stroke
    cut_t = np.where(np.asarray(internal), _I("ring_cut_min_tooth", o), _I("gear_cut_min_tooth", o)) * teeth * k * tooth_rows
    cut = _I("gear_setup_min", o) * tooth_rows / 60 * gear / q + (cut_t + 0.5) / 60 * gear * L
    heat = _I("heat_treat_lot", o) / q + _I("heat_treat_each", o) * np.where(gear < 80, 0.35, 1.0)
    g_on = np.where(np.asarray(internal), _I("ring_ground", o), 1.0) * (1.0 if ground else 0.0)
    gt = np.where(np.asarray(internal), _I("ring_grind_min_tooth", o), _I("grind_min_tooth", o)) * teeth * k * tooth_rows
    grind = g_on * (_I("grind_setup_min", o) * tooth_rows / 60 * gear / q + (gt + 0.6) / 60 * gear * L + _I("wheel_each", o))
    lots = np.ceil(q / 1000.0)                                    # one cutter is taken to last a thousand rings with regrinds
    if np.any(hard):
        skive = (_I("ring_hard_setup_min", o) / 60 * gear + _I("ring_hard_tool_lot", o) * lots) / q + _I("ring_hard_min_tooth", o) * teeth * k / 60 * gear * L + _I("ring_hard_tool", o)
        grind_gaps = (_I("ring_hard_setup_min", o) / 60 * gear + _I("ring_hard_grind_wheel", o) * np.ceil(q / 100.0)) / q + _I("ring_hard_grind_min_tooth", o) * teeth * k / 60 * gear * L      # not wire cut: 4340 steel lost two thirds of its fatigue limit that way (analysis/assembly/order.py)
        again = hard * (np.minimum(skive, grind_gaps) + np.maximum(_I("ring_lpc_lot", o) - _I("heat_treat_lot", o), 0) / q + _I("ring_outside_grind_min", o) / 60 * gear * L + 30 / 60 * gear / q)
        fail = _I("ring_gate_fail", o); again = again + hard * (_I("ring_gate_min", o) / 60 * hand * L + (blank + cut + heat) * fail / (1 - fail))      # rings that miss the gate are paid for up to the furnace
    else: again = 0.0
    check = _I("gear_inspect_min", o) * np.where(q > 1000, 0.25, 1.0) / 60 * hand + 0.75 * gear / q
    return (blank + cut + heat + grind + again + check) * mk


def _g(masses, names, default):
    if masses:
        got = [masses[n] for n in names if n in masses]
        if got:
            return sum(np.asarray(x, float) for x in got)
    return np.asarray(default, float)


def _stage(gear, name, key, default=0.0):
    s = gear.get(name)
    return np.asarray(s[key], float) if s is not None and key in s else np.asarray(default, float)


def _gear_cost(gear, masses, q, R, o, od, detail=None):
    """(parts, carriers, needles, count of gears) for one gear kind; every number may be an array."""
    kind = gear["kind"]; turn, mill, grate, hand, al, steel, mk, needle, sw = R
    rt = (turn, grate, hand, steel, mk); G = functools.partial(gear_part, rates=rt, inputs=o)
    M = functools.partial(machined, inputs=o, markup=mk)
    if kind == "strain":
        flange = M(q, 14, 90.0, 60.0, 7.85, steel, turn, mat_factor=2.0)[0]
        return sw + 0 * q, flange, 0 * q
    if kind == "cycloid":
        z = np.asarray(gear.get("lobes", 25), float); D = np.asarray(gear.get("od_mm", 70), float)
        disc = 2 * G(q, z, 6.0, D * 0.8, 40.0, False, per_unit=2, tooth_rows=2)
        pins = (z + 1) * np.where(q > 1000, 0.06, 1.1) + 8 * np.where(q > 1000, 0.10, 1.6)
        ring = M(q, 12, PI / 4 * (D + 4) ** 2 * 20 / 1000, 70.0, 7.85, steel, turn, mat_factor=2.0, tight=True)[0] * 1.6       # pin seats held to 5 micron
        ecc = M(q, 8, 12.0, 25.0, 7.85, steel, turn, mat_factor=2.0)[0]
        fl = M(q, 16, 60.0, 60.0, 7.85, steel, turn, mat_factor=2.0)[0]
        return disc + pins + ring, ecc + fl, 4 * needle
    if kind in ("stepped", "wolfrom"):
        n = np.asarray(gear.get("planets", 3), float); D = np.asarray(gear.get("od_mm", 70), float)
        zs = np.asarray(gear.get("z_sun", 18), float); zp = np.asarray(gear.get("z_planet", gear.get("z_planet1", 34)), float); zr = np.asarray(gear.get("z_ring", gear.get("z_ring1", 78)), float)
        sun = G(q, zs, 9.0, 18.0, 12.0, False); pl = n * G(q, zp, 16.0, 26.0, 22.0, False, per_unit=n, tooth_rows=2) * 1.35     # two rows held in phase
        rings = (2 if kind == "wolfrom" else 1) * G(q, zr, 9.0, D, 70.0, True)
        carrier = M(q, 10 + 2 * n, PI / 4 * 60 ** 2 * 14 / 1000, 60.0, 7.85, steel, mill, mat_factor=2.0)[0]
        return sun + pl + rings, carrier, n * needle
    total = 0 * q; carriers = 0 * q; needles = 0 * q
    for st in (("stage1", "stage2") if kind == "planetary2" else ("stage2",)):
        s = gear.get(st) or gear.get("stage1")
        zs, zp, zr, n, m, b = (np.asarray(s[k], float) for k in ("z_sun", "z_planet", "z_ring", "planets", "m_mm", "face_mm"))
        hard = (np.char.find(np.asarray(s.get("ring_treatment", ""), dtype=str), "carburised") >= 0) * 1.0
        ringod = np.asarray(s.get("od_mm", m * zr + 4), float)
        g3 = G(q, zs, b, m * (zs + 2), 8.0, False), n * G(q, zp, b, m * (zp + 2), 10.0, False, per_unit=n), G(q, zr, b, ringod, 40.0, True, hard=hard)
        total = total + g3[0] + g3[1] + g3[2]
        out = st == "stage2"
        cod = np.asarray(s.get("centre_mm", m * (zs + zp) / 2), float) * 2 + m * zp * 0.5
        blank = PI / 4 * (cod + 4) ** 2 / 100                                 # cm3 per mm of length, times ten below
        if out:                                                                # hub, windows and bores from 7075 in five axes, and the flange over the bearing
            car = M(q, 18 + 4 * n, blank * (b + 14) / 10, _g(masses, ["carrier2"], 55.0), 2.81, al, mill, tight=True, finish=True, setups=1.5)[0]
            fl = M(q, 14, blank * 6 / 10, _g(masses, ["output_flange"], 13.0), 2.81, al, turn, tight=True, finish=True)[0]
            if detail is not None: detail["flange"] = fl
            car = car + fl
        else: car = M(q, 8 + 2 * n, blank * (b + 5) / 10, _g(masses, ["carrier1"], 18.0), 7.85, steel, mill, mat_factor=2.0)[0]
        carriers = carriers + car
        if detail is not None: detail.update({st + "_sun": g3[0], st + "_planets": g3[1], st + "_ring": g3[2], st + "_carrier": car - fl if out else car})
        needles = needles + n * needle
    return total, carriers, needles


def actuator(design, masses=None, qty=1, region=None, inputs=None, detail=None):
    o = inputs; q = np.asarray(qty, float)
    m = design["motor"]; gear = design["gear"]; mech = design.get("mech", {})
    slots, poles = np.asarray(m["slots"], float), np.asarray(m["poles"], float)
    stack = np.asarray(m["stack_mm"], float); lam_t = np.asarray(m.get("lam_t_mm", m.get("lamination_mm", 0.2)), float)
    so, si = np.asarray(m["stator_od_mm"], float), np.asarray(m["stator_id_mm"], float)
    od = np.asarray(m.get("housing_od_mm", np.maximum(so, np.asarray(m.get("rotor_od_mm", 0), float)) + 3.0), float)
    turns = np.asarray(m.get("turns", m.get("turns_per_tooth", 14)), float)
    q, slots, poles, stack, so, si, od, turns, lam_t = np.broadcast_arrays(q, slots, poles, stack, so, si, od, turns, lam_t)
    cn = (q >= 1000) if region is None else np.full(q.shape, region == "cn")
    pick = lambda a: np.where(cn, _I(a + "_cn", o), _I(a + "_us_eu", o))
    turn, mill, grate, hand, al, steel, mk = (pick(k) for k in ("rate_turn", "rate_mill", "rate_gear", "rate_hand", "al7075", "steel", "markup"))
    L = {}; A = functools.partial(machined, inputs=o, markup=mk)
    # stator
    nlam = np.round(stack * 0.97 / lam_t)
    iron = _g(masses, ["stator_iron", "iron", "stator", "core"], PI / 4 * (so ** 2 - si ** 2) * stack * 7.65e-3 * 0.62)
    cofe = np.char.find(np.char.lower(np.asarray(m.get("lam", m.get("lamination", "NO20")), dtype=str)), "vacodur") >= 0
    metal = np.where(cofe, _I("cofe", o), _I("si_steel", o)) * iron / 1000 * _I("lam_scrap_factor", o)
    lo, hi = _I("lam_laser_floor", o), _I("lam_laser_each", o)
    laser = nlam * (lo + (hi - lo) * np.clip(1 - np.log10(np.maximum(q, 1)) / 2, 0, 1)) + metal
    stamp = _I("lam_die", o) / q + nlam * _I("lam_stamp_each", o) + metal
    L["laminations"] = np.minimum(laser, stamp)
    cu = _g(masses, ["copper", "winding"], 90.0)
    fill = np.asarray(m.get("fill", 0.40), float); lq2 = np.log2(np.maximum(q, 1)); ln = np.maximum(0.35, 0.88 ** lq2)
    by_hand = (turns * slots * _I("wind_hand_min_turn", o) + _I("wind_hand_fix_min", o)) * ln / 60 * hand
    by_mach = _I("wind_tool", o) / q + (_I("wind_machine_s", o) / 60 * turns * slots / (12 * 40) + _I("wind_machine_fix_min", o)) / 60 * hand * 1.5
    seg_hand = (turns * slots * _I("wind_seg_hand_min", o) + _I("wind_seg_hand_fix_min", o)) * ln / 60 * hand + (_I("lam_seg_cut", o) - 1) * np.minimum(laser, stamp)
    seg_mach = _I("wind_seg_tool", o) / q + (slots * (_I("wind_seg_s", o) * turns / 21 + _I("wind_seg_load_s", o)) / 60 + _I("wind_seg_join_min", o) + _I("wind_machine_fix_min", o)) / 60 * hand * 1.5
    # a way that cannot reach the fill does not count: a needle needs room between the coils, a hand needs the mouth, a loose tooth needs neither
    ways = np.stack(np.broadcast_arrays(np.where(fill <= _I("fill_needle_max", o), by_mach, np.inf), np.where(fill <= _I("fill_hand_max", o), by_hand, np.inf), seg_hand, seg_mach)); way = np.argmin(ways, 0)
    L["winding"] = np.min(ways, 0) + cu / 1000 * _I("copper", o) * np.where(q < 100, 1.6, 1.0) + slots * 0.02
    pot = _g(masses, ["potting", "glue_varnish", "resin"], 8.0)
    L["potting"] = pot / 1000 * _I("pot_kg", o) * 1.5 + _I("pot_min", o) * learning(q, o) / 60 * hand
    # rotor
    mg = _g(masses, ["magnets", "magnet"], 45.0); segs = np.asarray(m.get("magnet_pieces_per_pole", 1), float); npc = poles * segs
    raw = mg / 1000 * _I("mag_blank_cny", o) / _I("cny_per_usd", o) / _I("mag_yield", o)
    L["magnets"] = raw * np.where(q < 1000, 2.0, 1.0) + npc * _I("mag_grind_each", o) * np.where(q < 1000, 3.0, 1.0) + _I("mag_lot", o) / q
    ri = np.asarray(m.get("rotor_id_mm", si - 9), float)
    L["rotor_ring_and_hub"] = A(q, 9, PI / 4 * (si + 1) ** 2 * (stack + 6) / 1000 * 0.45, _g(masses, ["back_iron", "rotor_web", "rotor_iron"], 45.0), 7.85, steel, turn, mat_factor=1.6)[0] \
        + npc * _I("mag_glue_min", o) * np.where(q >= 1000, 0.25, 1.0) / 60 * hand + 4.0 / 60 * hand       # last term: balance check
    # gears, one kind at a time
    kinds = np.asarray(gear["kind"], dtype=str)
    R = (turn, mill, grate, hand, al, steel, mk, pick("needle"), pick("strain_wave"))
    if kinds.ndim == 0:
        parts, car, nee = _gear_cost(gear, masses, q, R, o, od, detail)
    else:
        shp = np.broadcast_shapes(kinds.shape, q.shape); parts, car, nee = (np.zeros(shp) for _ in range(3)); qb = np.broadcast_to(q, shp)
        for k in np.unique(kinds):
            w = np.broadcast_to(kinds == k, shp)
            sub = lambda x: x[w] if isinstance(x, np.ndarray) and x.shape == shp else x
            gg = {kk: ({a: sub(np.asarray(b)) for a, b in vv.items()} if isinstance(vv, dict) else sub(np.asarray(vv))) for kk, vv in gear.items() if kk != "kind"}; gg["kind"] = str(k)
            mm = {a: sub(np.asarray(b, float)) for a, b in masses.items()} if masses else None
            RR = tuple(sub(np.broadcast_to(x, shp)) if np.ndim(x) else x for x in R)
            a, b, c = _gear_cost(gg, mm, qb[w], RR, o, od); parts[w], car[w], nee[w] = a, b, c
    L["gears"] = parts; L["carriers_and_output_flange"] = car; L["planet_needles"] = nee
    # housing
    Lm = np.asarray(m.get("housing_len_mm", stack + 22.0), float); ms = _I("stock_margin_mm", o)
    bar = lambda D, H, bore: PI / 4 * ((D + ms) ** 2 - bore ** 2) * (H + ms) / 1000
    tube = np.where(q >= 100, np.maximum(so - 8, 0), 0.0)       # tube stock once a lot is worth it
    L["housing_barrel"] = A(q, 26, bar(od, Lm, tube), _g(masses, ["motor_housing"], 60.0), 2.81, al, mill, tight=True, finish=True, setups=1.5)[0]
    L["front_housing"] = A(q, 24, bar(od, 14, 0 * od), _g(masses, ["front_housing"], 60.0), 2.81, al, mill, tight=True, finish=True, setups=1.5)[0]
    L["rear_cover"] = A(q, 16, bar(od, 8, 0 * od), _g(masses, ["rear_cover"], 26.0), 2.81, al, mill, tight=False, finish=True)[0]
    L["keeper_tube_small"] = A(q, 8, bar(od * 0.85, 4, od * 0.55), _g(masses, ["bearing_keeper"], 12.0), 2.81, al, turn, tight=False, finish=True)[0] \
        + A(q, 3, 3.0, 4.0, 7.85, steel, turn, tight=False)[0]
    # bought mechanical parts
    t = np.clip(np.log10(np.maximum(q, 1)) / 2, 0, 1); us = _I("xrb_us_eu_1", o) * (1 - t) + _I("xrb_us_eu_100", o) * t
    t4 = np.clip(np.log10(np.maximum(q, 1)) / 4, 0, 1); c1 = _I("xrb_cn_1", o) * (1 - t4) + _I("xrb_cn_10000", o) * t4
    L["output_bearing"] = np.where(cn, c1, us)
    L["ball_bearings"] = np.asarray(mech.get("ball_bearings", 2), float) * pick("ball")
    L["screws_seals_clips"] = pick("small_hardware"); L["grease_and_adhesive"] = pick("chem")
    # board
    _, bd = _breaks(); b = 0 * q
    for part, n in mech.get("board_parts", bd["parts"]):
        p = bought(part, q * n)
        if p is None:
            p = {"XT30PW22": 1.0, "SM04B-GHS": 0.3}.get(part, 1.0)
        b = b + n * p * np.where(cn, np.where(q >= 1000, _I("ic_volume_cn", o), 1.0), 1.0)
    area = PI / 4 * (np.asarray(bd["outline_mm"]["D"]["value"]) ** 2 - bd["outline_mm"]["d"]["value"] ** 2) / 100
    L["drive_board"] = b + _I("smt_parts_small", o) * np.where(cn, 0.5, 1.0) + 8.6 * 8.6 * _I("pcb_cm2", o) * np.where(q < 100, 2.0, 1.0) + _I("pcb_lot", o) / q + _I("smt_lot", o) / q + 520 * _I("smt_joint", o) \
        + np.where(q < 100, 20.0, 3.0) / 60 * hand
    L["encoder_magnets"] = np.where(cn & (q >= 1000), 1.1, 14.0)
    L["torque_sensing"] = np.asarray(mech.get("torque_gauges", 6), float) * (pick("gauge_each") + np.where(cn, 0.1, 0.5))       # glue, coat, lead
    # assembly
    lq = np.log10(np.maximum(q, 1))
    a_min = np.exp(np.interp(lq, [0, 2, 4], [0.0, 1.0, 2.0]) * 0) * np.where(lq <= 2, np.exp(np.log(_I("assy_min_1", o)) * (1 - lq / 2) + np.log(_I("assy_min_100", o)) * lq / 2), _I("assy_min_100", o) * 0.86 ** ((lq - 2) / math.log10(2)))
    bench = a_min / 60 * hand * np.where(cn, 1.4, 1.0); line = _I("assy_line_s", o) / 3600 * _I("assy_line_rate", o) + 3.0
    L["assembly"] = np.where(q >= 5000, np.minimum(bench, line), bench)
    L["test_and_calibrate"] = _I("test_min", o) * learning(q, o) / 60 * hand * 1.5 + np.where(cn, 0.5, 3.0)
    y = np.where(lq <= 2, _I("yield_1", o) * (1 - lq / 2) + _I("yield_100", o) * lq / 2, _I("yield_100", o) * (1 - np.clip(lq / 2 - 1, 0, 1)) + _I("yield_10000", o) * np.clip(lq / 2 - 1, 0, 1))
    made = sum(L.values()); L["scrap_and_rework"] = made * (1 / y - 1) * 0.6; L["factory_overhead"] = made * (_I("factory_overhead", o) - 1)
    total = sum(L.values())
    grp = {"motor": ["laminations", "winding", "potting", "magnets", "rotor_ring_and_hub"], "gearbox": ["gears", "carriers_and_output_flange", "planet_needles", "output_bearing", "ball_bearings"],
           "housing": ["housing_barrel", "front_housing", "rear_cover", "keeper_tube_small", "screws_seals_clips", "grease_and_adhesive"], "electronics": ["drive_board", "encoder_magnets", "torque_sensing"],
           "labour": ["assembly", "test_and_calibrate"], "losses": ["scrap_and_rework", "factory_overhead"]}
    f = (lambda x: float(x)) if np.ndim(total) == 0 else (lambda x: np.broadcast_to(x, np.shape(total)))
    tool = np.where(stamp < laser, _I("lam_die", o), 0) + np.where(way == 0, _I("wind_tool", o), 0) + np.where(way == 3, _I("wind_seg_tool", o), 0)
    return {"unit_cost": f(total), "lines": {k: f(v) for k, v in L.items()}, "groups": {g: f(sum(L[k] for k in ks)) for g, ks in grp.items()}, "tooling_in_it": f(tool), "winding_way": np.array(WAYS)[way].tolist(),
            "region": (np.where(cn, "cn", "us_eu").tolist())}


def draw(n=2000, seed=7):
    """Every input drawn once per trial from a triangle between its low and high, peak at its value."""
    r = np.random.default_rng(seed); out = {}
    for k, (v, lo, hi, *_ ) in INPUTS.items():
        out[k] = np.full(n, v, float) if hi <= lo else r.triangular(lo, min(max(v, lo), hi), hi, n)
    return out


def band(design, masses=None, qty=1, region=None, n=2000):
    u = np.asarray(actuator(design, masses, np.full(n, float(qty)), region, draw(n))["unit_cost"])
    return {"p10": float(np.percentile(u, 10)), "p50": float(np.percentile(u, 50)), "p90": float(np.percentile(u, 90)), "central": actuator(design, masses, qty, region)["unit_cost"]}


def many(rows, qty=10000, region=None):
    """rows: list of {"motor","gear","masses"} or (design, masses). One call per gear kind, arrays inside. Returns USD, same order."""
    rows = [r if isinstance(r, tuple) else (r, r.get("masses") or r.get("parts_g")) for r in rows]; out = np.zeros(len(rows))
    by = {}
    for i, (d, _) in enumerate(rows):
        by.setdefault((d["gear"]["kind"], "vacodur" in str(d["motor"].get("lam", d["motor"].get("lamination", ""))).lower()), []).append(i)
    num = lambda x: isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool)
    def stack(ds):
        return {k: (stack([d[k] for d in ds]) if isinstance(v, dict) else np.array([d.get(k, v) for d in ds], float)) for k, v in ds[0].items() if num(v) or isinstance(v, dict)}
    for (kind, vac), idx in by.items():
        mo = stack([rows[i][0]["motor"] for i in idx]); ge = stack([{k: v for k, v in rows[i][0]["gear"].items() if k != "row" and k != "mass_g" and k != "fatigue"} for i in idx]); ge["kind"] = kind
        mo["lam"] = "VACODUR" if vac else "NO20"
        ms = [rows[i][1] for i in idx]; mm = {k: np.array([x.get(k, 0.0) for x in ms], float) for k in ms[0]} if all(ms) else None
        out[idx] = actuator({"motor": mo, "gear": ge}, mm, qty, region)["unit_cost"]
    return out


def table(design, masses=None):
    """The published table: quantity by region, with its band."""
    return {str(q): {r: {k: round(v) for k, v in band(design, masses, q, r).items()} for r in ("us_eu", "cn")} for q in (1, 100, 10000)}


if __name__ == "__main__":
    d = json.loads((HERE.parent / "design" / "knee.json").read_text())
    for q in (1, 100, 10000):
        r = actuator(d, None, q); b = band(d, None, q)
        print(f"{q:>6}: {r['unit_cost']:8.0f} USD  ({b['p10']:.0f} to {b['p90']:.0f})  region {r['region']}")
        for k, v in sorted(r["lines"].items(), key=lambda x: -x[1]):
            print(f"        {k:28s} {v:8.2f}")
