"""What a stranger sends to which shop, in what order, to get one knee made.   python analysis/assembly/order.py   writes order.md
Counts and money from parts.csv, sizes and fits from design/knee.json, cad/layout.py and cad/out/parts.json. Weeks are what suppliers publish, linked. Answers marked "ours" are decisions of this repository."""
import csv, json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from layout import Layout
K = json.loads((ROOT / "design/knee.json").read_text()); L = Layout(); m = K["motor"]; R = {r["name"]: r for r in csv.DictReader((ROOT / "parts.csv").open())}; P = json.loads((ROOT / "cad/out/parts.json").read_text())
B = json.loads((ROOT / "build.json").read_text()); BUY = {i["id"]: i for i in json.loads((ROOT / "analysis/buyable.json").read_text())["items"]}
GEARS = ("sun1", "planet1", "ring1", "sun2", "planet2", "ring2"); STEEL = ("carrier1_front", "carrier1_rear", "pin1", "pin2", "washer1", "washer2")
ALU = ("motor_housing", "gear_housing", "ring1_cup", "carrier2", "output_flange", "bearing_keeper", "rear_cover", "rotor_cup", "wire_tube", "encoder_target", "tube_guide", "grease_shield", "thrust_ring", "output_seal", "flange_shim")
BOARD = [n for n, r in R.items() if n in ("board", "mosfet", "shunt", "capacitor", "gate_driver", "torque_chip", "microcontroller", "can_transceiver", "encoder_chip_motor", "encoder_chip_output", "inductor", "small_parts", "bus_plug", "brake_switch")]
BRG = ("output_bearing_inner", "output_bearing_outer", "output_bearing_rollers", "rotor_bearing_rear", "rotor_bearing_front", "needles1", "needles2"); COIL = ("stator_insulation", "coil", "jumper_u", "jumper_v", "jumper_w", "star_ring", "phase_lead", *[n for n in R if n.startswith("winding_sensor")], "varnish")
SPL = json.loads((ROOT / "analysis/assembly/stator_split.json").read_text())
taken = set(GEARS + STEEL + ALU + BRG + COIL) | set(BOARD) | {"stator_core", "magnet", "encoder_magnet_motor", "hard_anodise", "bus_plug_pins"}; SMALL = [n for n, r in R.items() if r["id"][0] == "K" and n not in taken]
usd = lambda ns: sum(float(R[n]["cost_1"]) for n in ns if n in R); names = lambda ns: ", ".join(f"{R[n]['count']} {n}" if int(R[n]["count"]) > 1 else n for n in ns if n in R)
lack = [n for n in GEARS + STEEL + ALU + BRG + COIL if n not in R]
if lack: raise SystemExit(f"not in parts.csv any more: {lack}")
inv20 = math.tan(math.radians(20)) - math.radians(20)


def steels():
    """Steel and skin of every gear, read from the parts list, which reads them from the drawing."""
    by = {}
    for n in GEARS: by.setdefault(R[n]["material"], []).append(n)
    return "; ".join(f"{', '.join(ns)} in {mat}" for mat, ns in by.items())


HARD = B.get("hard_ring_route"); NOTE = (ROOT / "analysis/gear/ring2_note.md").read_text() if HARD else ""
def of_note(title):
    """One section of the shop note for the gears, word for word."""
    if f"## {title}" not in NOTE: raise SystemExit(f"analysis/gear/ring2_note.md has no section '{title}'")
    return NOTE.split(f"## {title}")[1].split("\n## ")[0].split("\n", 1)[1].strip()


RING_CLASS = f" (ring 2: class {NOTE.split('ISO 1328 class ')[1][0]})" if HARD else ""; RESIN = json.loads((ROOT / "analysis/assembly/resin.json").read_text())


def gear_table():
    out = ["| part | module | teeth | shift | face | outside / inside | root | over k teeth | steel and skin | made |", "|---|---|---|---|---|---|---|---|---|---|"]
    for s, st, r in ((1, K["gear"]["stage1"], L.r1), (2, K["gear"]["stage2"], L.r2)):
        j = 0.018 + 0.012 * st["m_mm"]                          # play per mesh in the gear model (knee/gear.py), half of it off each tooth
        for who, z, x, a, f in (("sun", st["z_sun"], st["x_sun"], r["sa"], r["sf"]), ("planet", st["z_planet"], st["x_planet"], r["pa"], r["pf"]), ("ring", st["z_ring"], st["x_ring"], r["ra"], r["rf"])):
            k = max(2, round(z * 20 / 180 + 0.5 + 2 * x * math.tan(math.radians(20)) / math.pi)); W = st["m_mm"] * math.cos(math.radians(20)) * (math.pi * (k - 0.5) + z * inv20 + 2 * x * math.tan(math.radians(20))) - j / 2 * math.cos(math.radians(20))
            out.append(f"| {who}{s} | {st['m_mm']} | {z} | {x:+.3f} | {st['face_mm']} | {2*a:.2f} | {2*f:.2f} | {'by pins, shop to say' if who == 'ring' else f'{W:.3f} over {k}'} | {R[who + str(s)]['material']} | {R[who + str(s)]['process']} |")
    return "\n".join(out)


def fits(ns): return "; ".join(f"{n}: {P[n]['fit']}" for n in ns if n in P and P[n].get("fit"))


SPR = BUY["CM15-L1"]; ENC = BUY["mag_ring_side"]["dims_mm"]; OBB = BUY[K["mech"]["output_bearing"]["id"]]; RBB = BUY[K["mech"]["rotor_bearing"]["id"]]; fs = B["press_fits"]["stator_in_housing"]
PAR = [
 ("Gear shop", "first, it takes longest", "4 to 6 weeks (https://wenlio.com/custom-gears/), 6 to 12 (https://www.greattaiwangear.com/blog/low-moq-gear-manufacturing-prototype-small-batch-2026/)", GEARS + STEEL,
  f"The STEP files, the table below, and this line: pressure angle 20 degrees, straight teeth, ISO 1328 class 6{RING_CLASS}; {steels()}. Ask what a second sun of each size adds to the price: most of the cost is setting up, and the suns are the easiest to spoil.",
  [("Is this size before or after hardening and grinding?", f"After. Case left after grinding: {0.1 * K['gear']['stage1']['m_mm']:.2f} to {0.2 * K['gear']['stage1']['m_mm']:.2f} mm on stage one, {0.1 * K['gear']['stage2']['m_mm']:.2f} to {0.2 * K['gear']['stage2']['m_mm']:.2f} on stage two (sun and planets, 0.1 to 0.2 times the module, https://top-asia-technik.com/en/custom-parts/gears-drive-components/). That is thin: ask the shop what it can hold." + (f" Ring 2 is asked for on its own: {K['gear']['stage2']['ring_treatment']}." if HARD else "")),
   ("How is the tooth thickness checked?", "Over k teeth, the figure in the table, +0 / -0.02 mm. It already has half the play of the pair taken off. For the rings give us your pin size and we work out the figure."),
   ("Can we use another steel?", "For suns and planets yes: 16MnCr5 or 8620, if the case and the hardness stay. Tell us, because the strength sums change a little. Ring 1 stays nitrided: it is thin and must not warp." + (" Ring 2 no: its strength is worked out for this steel and this way of making it, and for no other." if HARD else "")),
   *([("How do we cut the teeth of ring 2 when it is already hard?", HARD["first_choice"] + f" ({HARD['first_choice_source']}). " + HARD["second_choice"] + " " + HARD["not_this"] + f" ({HARD['not_this_source']})"), ("And if you cannot do either?", HARD["if_neither_can_be_bought"])] if HARD else [])]),
 ("Magnet maker", "the same day", "23 to 26 days (https://rzmagnet.com/custom-neodymium-magnets/), 7 to 9 weeks (https://www.kjmagnetics.com/custom-neodymium-magnets.asp)", ("magnet", "encoder_magnet_motor"),
  f"The STEP file of one magnet, {m['magnet_grade']}, {m['magnet_t_mm']} mm thick, {m['magnet_len_mm']} mm long, outside radius {L.rro:.2f} mm. Order {m['poles']} and ten spare. The encoder ring goes in the same letter: {ENC['D']} mm outside, {ENC['d']} inside, {ENC['H']} high, N48SH, magnetised across: one north side, one south side.",
  [("Which way are they magnetised?", f"{'Radially, or straight through the middle if radial costs a tool: say which you will do' if m['magnet_shape'] == 'radial' else m['magnet_shape'] + ', through the middle'}. Half with north outside, half with south outside, marked with a pen on the outside, in two bags."),
   ("How hot do they get, and what pushes against them?", f"80 C is what we design for (design/spec.json); 100 C is the line our heat model does not let them cross. The motor pushes back hard at peak, so take no lower grade than {m['magnet_grade']}."),
   ("What coating and what tolerance?", f"Our choice, nobody has confirmed it: epoxy or nickel, up to 0.02 mm, thickness +0 / -0.05 with the coating on. The air gap is {m['gap_mm']} mm, so say so if you need more.")]),
 ("Bearing dealer", "the same day; measure before you order the housings", "THK shows 1 to 3 days to ship (https://store-na.thk.com/Product/rau5005c0)", BRG,
  f"Part numbers only: {OBB['part']}, 2 x {RBB['part']}, needles NRB 1.5 x 7.8 and 1.5 x 3.8, all of one size from one box. Needles: {B['needles_loose']['planet2']} long and {B['needles_loose']['planet1']} short, and ten spare of each.",
  [("Clearance or preload for the crossed roller ring?", "As it comes: the thin type is sold in one clearance only."), ("Open or shielded for the small ones?", "Shielded. The rear one sits beside the board, the front one beside the grease."), ("Will needles from another maker do?", "Only if the whole set is from one lot. A needle 2 um thicker than its neighbours carries their load.")]),
 ("Lamination shop", "the same day: three teeth first, the other 24 after the winding trial", "loose sheets 3 to 7 working days, bonded stack 1 to 3 weeks (https://sinolami.com/prototype-lamination-stack-lead-time-guide/)", ("stator_core",),
  f"The outline of one tooth as DXF, cut from the STEP file of stator_core. Sheet {m['lam']}, {m['lam_t_mm']} mm, bonded into blocks {m['stack_mm']} mm high, teeth wire cut from the block. Ask for three teeth now, {m['slots']} and two spare later.",
  [("How do we hold the stack together?", "Glue between the sheets over the whole face. No weld seams, no rivets: they short the sheets."), ("What burr and what stack height?", f"Burr 0.02 mm at most. Height {m['stack_mm']} mm, +-0.1, measured under a 100 N plate."), ("Which faces matter?", f"The two that touch the neighbours: flat, 0 to -0.01 mm. The same 0.01 mm on every tooth moves the ring by {m['slots'] * .01 / math.pi:.2f} mm. The outside, {m['stator_od_mm']} mm, is not ground: the housing is bored to the finished ring, 0.05 to 0.08 mm smaller.")]),
 ("Machine shop, five axes and a lathe", "when the bearings are on your table; the motor housing last, when the wound ring has been measured", "6 to 18 working days for one piece, 11 in the middle (46 parts of the QuotedPart index, December 2026, https://quotedpart.com/cnc-machining-cost-index)", ALU,
  "STEP files, the drawings in cad/drawings (one sheet a part) and the list of fits below. Send the real bearings along, so the seats are cut to them. In the same order: the rotor tool, analysis/assembly/tool.step.",
  [("Which of these tolerances are real?", "By our own judgement four: the two small bearing seats to the stator bore, 0.01 mm, cut without taking the part out of the chuck; the big bearing's seat; the ring gear's seat; the lug slots. Everything else at +-0.1."), ("Is the hard skin on top of the size or in it?", "Sizes are finished sizes. 40 um of skin grows about 20 um outward. Mask every seat, slot and thread."), ("Can it be 6061?", "The motor housing and the cover yes. The gear housing, carrier two and the flange no: they stay 7075-T6, they carry the knee.")]),
 ("Winding, at your own bench or a motor repair shop", "when the first three teeth are there", "not on file", COIL,
  f"{m['slots']} teeth, {m['turns']} turns of {m['strands']} x {SPL['wire']['bare_mm']} mm wire in hand: {SPL['wire']['name']}. Wind the three trial teeth first, saw one through and count: {SPL['our_own_count']['wires_wanted_beside_a_tooth']} wires are wanted on each side and {SPL['our_own_count']['fits_open_rows_square']} fit in plain rows.",
  [("Can we use the needle machine?", B["winding"]["says"].split(". One knee")[0] + "."), ("Which way round does each coil go?", f"{m['slots']} slots, {m['poles']} poles, one coil on every tooth, {m['connection']}. In order round the stator: " + " ".join(B["winding"]["order_round_the_stator"]) + f". Plus is clockwise seen from the bore. {B['winding']['coils_in_a_phase']} for each phase."), ("What do we fill it with?", f"{RESIN['resin']}, {RESIN['mass_g']:.0f} g, from below under vacuum at 60 C, baked on the mandrel with the band on, before the ring meets the housing. Ask its maker for the largest grain in it: over 25 um it may stick between the wires.")]),
 ("Board house", "cannot be sent yet", "not on file", BOARD,
  "The parts are chosen and priced in analysis/buyable.json and placed on a drawn board. There is no circuit drawing and no copper layout in this repository. That is weeks of work for one electronics engineer. A bought servo drive on the bench can run the first motor.",
  [("Where are the Gerber files?", "There are none."), ("How much copper?", "Six layers of 70 um. Phase currents up to about 90 A for seconds."), ("Coated?", "Yes, all but the plugs. Six layers, and three things the layout must keep: the sending coil round the bore on two layers with 3 mm to any copper plane, three pull-up resistors on the gate driver's INL inputs, and the brake line on a processor pin of its own (analysis/assembly/output_angle.json, surge.md).")]),
 ("A catalogue shop, one basket", "any time", "days", SMALL,
  "Everything left: screws, pins, springs, gauges, wire, glue, grease. Part numbers and links are in parts.csv. Buy twice the M2 screws.",
  [("Which class of screw?", "The countersunk Torx ones as strong as you can get; torque in build.json is for class 10.9."), ("The wave spring?", f"A catalogue part: {SPR['maker']} {SPR['part']}, for a {SPR['dims_mm']['bore']} mm bore, three turns, {SPR['rating']['load_N']['value']} N at {SPR['dims_mm']['work']} mm. The figures are from the maker's 2013 catalogue: ask whether it is still made. Its stronger sisters do not fit the 2.6 mm of room. Take two."), ("Which strength of thread lock?", "243 on screws, 222 where a hand must undo it, 648 where nothing may move, 638 on the pins.")]),
]
t = [f"# Ordering one knee", "", f"Design version {K['version']}. Nobody has ordered these parts from this page. Money is our cost model for one machine, not a quote. All STEP files are in `cad/out/parts/`; run `python cad/build.py` first if they are older than `design/knee.json`.", "",
     "> **Settle two things before you send this.** The needles: this page orders them 1.5 mm thick, but the planets and pins are drawn for 2.0 mm. Those would leave every planet loose by a millimetre (F52 in `faults.md`). The teeth: the table below takes about 0.006 mm off each flank, the drawings and the STEP files take 0.02 (F53). A shop that gets both will ask which one counts. And sheets 1, 3, 18, 19 and 24 are older than the STEP files.", "",
     "**Before any money:** wind one tooth, glue one ring. If the coil does not fit or the glue lets go in the oven, half of this page changes. The tests are in `build.json` under prove_before_the_first_machine.", "", "**The order:** gears, magnets, bearings and three trial teeth on day one. Housings when the bearings are on your table, because the seats are cut to the real ring. The other teeth when one is wound and sawn. The gears set the date: count on two to three months to the first knee.", ""]
for i, (who, when, weeks, ns, send, qa) in enumerate(PAR, 1):
    t += [f"## {i}. {who}", f"*When:* {when}. *How long:* {weeks}. *About* {usd(ns):,.0f} USD.", "", f"**What:** {names(ns)}.", "", f"**Send:** {send}", "", "They will ask:", ""] + [f"{j}. {q} {a}" for j, (q, a) in enumerate(qa, 1)] + [""]
    if i == 1: t += [gear_table(), ""]
    if i == 1 and HARD: t += ["**Ring 2, a letter of its own.** Copy this into the order; it comes from `analysis/gear/ring2_note.md`.", "", *["> " + z if z else ">" for z in of_note("Text for the order").split("\n")], "", "**On its sheet:**", "", of_note("Note on the ring 2 sheet, word for word"), "", "**If the shop says no:** " + " ".join(of_note("If the gate fails").split("\n")), ""]
    if who.startswith("Machine"): t += [f"**Fits:** {fits(ALU)}.", ""]
tot = sum(usd(p[3]) for p in PAR); t += [f"All parcels: about {tot:,.0f} USD for one, before your own hands, scrap and overhead ({sum(float(r['cost_1']) for r in R.values()):,.0f} with them). A shop that sees a stranger with one piece may ask more: our model was 66 % low against one web shop's price at 100 pieces (analysis/cost/check.json).", ""]
sold = {n for p in PAR for n in p[3]}; miss = [n for n, r in R.items() if r["id"][0] == "K" and n not in sold and n not in ("hard_anodise", "bus_plug_pins")]
if miss: raise SystemExit(f"in no parcel: {miss}")
(ROOT / "analysis/assembly/order.md").write_text("\n".join(t)); print("\n".join(t))
