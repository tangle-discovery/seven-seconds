"""How the stator is made, so that the copper fill has a source. Three ways: one-piece core, star and yoke, 24 loose teeth.

python analysis/assembly/stator_split.py      writes stator_split.json; analysis/assembly/build.py runs it too
Fill in this repository is bare copper over the whole slot, liner and gaps included. Every published figure is turned into that before it is compared."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from knee import cost
from layout import Layout

K = json.loads((ROOT / "design/knee.json").read_text()); M = K["motor"]; Z = M["slots"]
WIRE = dict(name="24 AWG round copper, NEMA MW 35-C, 200 C, heavy build (Remington 24H200P)", bare_mm=0.511, over_enamel_mm=0.559, note="0.511 mm is the AWG table value; 0.559 mm is the 0.0220 inch on the seller's page",
            source=["https://en.wikipedia.org/wiki/American_wire_gauge", "https://www.remingtonindustries.com/magnet-wire/magnet-wire-200c-24-awg-polyamideimide-8-spool-sizes/", "https://www.elektrisola.com/en/Products/Enamelled-Wire/Technical-Data"], thinner=dict(over_enamel_mm=0.545, why="single build of the same wire, from the grade 1 row of the 0.500 mm wire, 0.524 to 0.544 mm, plus 0.011 mm; not on file as a stock item at 200 C"))
PURDUE = "https://docs.lib.purdue.edu/cgi/viewcontent.cgi?article=2546&context=icec"; IEEE = "https://ieeexplore.ieee.org/document/1257527/"; NOTT = "https://nottingham-repository.worktribe.com/OutputFile/5013505"
STATORX = "https://statorx.com/blog/motor-winding-types/"; SPLIT = "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12316176"; ROUND = "https://www.magnetschina.com/ro/Frameless-Torque-Motor-The-Precision-Processes-of-Winding-Inserting-And-Round-Assembly-id48284785.html"
NORMAL = "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/11601021"; STAR = "https://patents.google.com/patent/EP0849857A1/de"; NEEDLE = "https://patents.google.com/patent/EP2179488B1/de"

if abs(M["strand_mm"] - WIRE["bare_mm"]) > 0.02:                                       # another design from remix.py: no catalogue pick was made for it
    WIRE = dict(name=f"round copper, 200 C enamel, {M['strand_mm']} mm bare: no catalogue wire picked", bare_mm=M["strand_mm"], over_enamel_mm=round(M["strand_mm"] + 0.048, 3), note="enamel as on the 24 AWG heavy build wire, 0.048 mm on the diameter", source=WIRE["source"], thinner=dict(over_enamel_mm=round(M["strand_mm"] + 0.034, 3), why="single build, assumed"))
OUT = M.get("type") == "out"
# r_in and r_out: the radii between which the copper lies
d, D = WIRE["bare_mm"], WIRE["over_enamel_mm"]; lin = M["slot_liner_mm"]; tip = M["tip_h_mm"] + M.get("tip_taper_mm", .5); r_in, r_out = (M["stator_id_mm"] / 2 + M["yoke_t_mm"], M["stator_od_mm"] / 2 - tip) if OUT else (M["stator_id_mm"] / 2 + tip, M["stator_od_mm"] / 2 - M["yoke_t_mm"]); half = math.pi / Z; w2 = M["tooth_w_mm"] / 2
wires = M["turns"] * M["strands"]; cu = 2 * wires * math.pi / 4 * d * d
slot = 2 * wires * math.pi / 4 * M["strand_mm"] ** 2 / M["fill"]                       # the whole slot the motor program used
FILL = cu / slot


L_ = Layout(); GAP = round(2 * min(x * math.sin(half) - y * math.cos(half) for x, y in ((L_.cx1, L_.cy1), (L_.cx2, L_.cy2))), 2)      # between two neighbouring coils, as drawn


def room(gap, hexa):
    """Wires that fit beside one tooth in rows along its flank. gap: free space left between two neighbouring coils."""
    n, i = 0, 0
    while True:
        x = w2 + lin + D / 2 + i * D * (math.sqrt(3) / 2 if hexa else 1); hi = math.sqrt(max((r_out - lin - D / 2) ** 2 - x * x, 0)); lo = max(r_in + lin + D / 2, (D / 2 + gap / 2 + x * math.cos(half)) / math.sin(half))
        if hi < lo: return n
        n += int((hi - lo) / D + 1e-9) + 1; i += 1


# area left for wire once the liner is in: the published space factors are taken on that area, which is the reading that gives us least
def area(gap):
    s, x, dx = 0.0, w2 + lin, 0.002
    while True:
        hi = math.sqrt((r_out - lin) ** 2 - x * x); lo = max(r_in + lin, (gap / 2 + x * math.cos(half)) / math.sin(half))
        if hi <= lo: return s
        s += (hi - lo) * dx; x += dx


wind = 2 * area(0.0); inside = wind / slot
bare = lambda sf: sf * math.pi / 4 * (d / D) ** 2                                       # Purdue counts D squared times N over S, D over the enamel
R = lambda x, n=3: round(float(x), n)
read = {
    "one_piece": [dict(says="space factor 75 % for a concentrated winding in a cylindrical core, D2N/S, D the coil diameter", here=[R(bare(.75) * inside), R(bare(.75))], source=PURDUE, page="pages 5 and 7"),
                  dict(says="needle winding 30 to 45 % of the slot, enamel counted", here=[R(.30 * (d / D) ** 2), R(.45 * (d / D) ** 2)], source=STATORX, page="table"),
                  dict(says="needle winding about 30 to 35 % copper", here=[.30, .35], source=NEEDLE, page="description")],
    "star_and_yoke": [dict(says="51 % pure copper with round wire laid in the open slots of the inner part, 40 % pulled through a closed slot", here=[.51, .51], source=SPLIT, page="figures 1A and 1B", but="a pump motor with 2.9 mm wire")],
    "loose_teeth": [dict(says="space factor 95 % in a core that opens for winding, against 75 % in a cylindrical core; same definition", here=[R(bare(.95) * inside), R(bare(.95))], source=PURDUE, page="page 7", but="one thick wire; ours is three thin ones in hand"),
              dict(says="up to 60 % on a segmented stator, conductor without insulation over the winding space", here=[R(.60 * inside), .60], source=NOTT, page="section II A"),
              dict(says="50 to 70 % on segmented teeth, enamel counted", here=[R(.50 * (d / D) ** 2), R(.70 * (d / D) ** 2)], source=STATORX, page="table"),
              dict(says="75 % in a joint-lapped core, definition not in the abstract", here=None, source=IEEE, page="abstract")]}

need_nozzle = 3 * D                                                                      # Wikipedia, coil winding: the nozzle is about three wire diameters; EP2179488 says 2.5 to 3
own = {"wires_wanted_beside_a_tooth": wires, "fits_open_rows_square": room(GAP, False), "fits_open_rows_nested": room(GAP, True), "fits_with_a_nozzle_between_the_coils": room(need_nozzle, False), "nozzle_gap_mm": R(need_nozzle, 2), "gap_between_coils_as_drawn_mm": GAP,
       "kind": "computed: circles in rows along the tooth, no lead-in, no crossing wires, so a count and not a promise"}
own["fill_if_square_rows_are_full"] = R(FILL * own["fits_open_rows_square"] / wires); own["fill_with_a_nozzle"] = R(FILL * own["fits_with_a_nozzle_between_the_coils"] / wires)


_D = D; D = WIRE["thinner"]["over_enamel_mm"]; own["fits_open_rows_square_single_build"], own["fits_open_rows_nested_single_build"] = room(GAP, False), room(GAP, True); D = _D


def price(fill, hand, needle):
    out = {}; k = json.loads(json.dumps(K)); k["motor"]["fill"] = fill; o = {a: v[0] for a, v in cost.INPUTS.items()}; o["fill_hand_max"], o["fill_needle_max"] = hand, needle
    for q in (1, 100, 10000):
        r = cost.actuator(k, None, q, inputs=o); out[q] = dict(motor=r["lines"]["laminations"] + r["lines"]["winding"], way=r["winding_way"], all=r["unit_cost"])
    return out


a, c = price(.39, .40, .40), price(FILL, .40, .40)
# star and yoke is not in knee/cost.py: the loose teeth's winding, plus a second set of sheets and 24 coils pushed on. Assumed, with the range beside it.
star = {q: (dict(low=.3, mid=.5, high=.8)["mid"] * cost.actuator(K, None, q)["lines"]["laminations"]) for q in (1, 100, 10000)}
b = {q: dict(motor=c[q]["motor"] + star[q] + {1: 60, 100: 22, 10000: 1.2}[q]) for q in c}
extra = lambda w: {str(q): R(w[q]["motor"] - a[q]["motor"], 2) for q in a}

tpitch = math.pi * M["stator_id_mm"] / Z; OK = own["fits_open_rows_square"] >= wires
bridge, relief = .30, .60; strain = bridge * (2 * math.pi / Z) / (2 * relief)   # the strip we turned down: teeth hanging together on thin bridges at the back
main = M["gap_mm"] + M["magnet_t_mm"] / 1.05
bt_bg = tpitch / M["tooth_w_mm"]; by_bg = tpitch / 2 / M["yoke_t_mm"]                      # flux of one tooth pitch through the tooth, half of it each way through the yoke
join = dict(loose_teeth=dict(where=f"{Z} butt joints across the yoke, half way between teeth, flat radial faces, full {M['yoke_t_mm']} mm high", joint_mm=.02, joint_mm_range=[.005, .05], like_air_gap_mm=R(.5 * by_bg * .02), flux_lost_pct=R(100 * .5 * by_bg * .02 / main, 1), flux_lost_pct_at_worst=R(100 * .5 * by_bg * .05 / main, 1)),
            star_and_yoke=dict(where=f"{Z} joints between tooth root and yoke, each crossed by the whole flux of its tooth; root let 0.5 mm into the yoke", joint_mm=.02, joint_mm_range=[.01, .05], like_air_gap_mm=R(bt_bg * .02 * M["tooth_w_mm"] / (M["tooth_w_mm"] + 1)), flux_lost_pct=R(100 * bt_bg * .02 * M["tooth_w_mm"] / (M["tooth_w_mm"] + 1) / main, 1),
                               also=f"bridges of 0.30 mm at the tips short the magnets: about {100 * 2 * .3 * 2.0 / (M['tooth_w_mm'] * 1.7):.0f} % of the flux in a sheet that has them, so only one sheet in fifteen may, about {100 * 2 * .3 * 2.0 / (M['tooth_w_mm'] * 1.7) / 15:.0f} % in all"),
            kind="computed by hand, joint width assumed; the motor program should put the air in its mesh")
flat_open = math.pi * M["stator_od_mm"] / Z - (tpitch - M["slot_open_mm"])
out = {"_about": f"How the stator is made and what copper fill that supports. Script: analysis/assembly/stator_split.py, from design/knee.json version {K['version']}.",
       "choice": "loose_teeth", "in_words": f"{Z} single teeth, each cut at the slot middle, wound outside, closed to a ring on a mandrel, and the hot motor housing shrinks over them.",
       "wire": WIRE | {"strands": M["strands"], "turns": M["turns"], "fill": R(FILL)}, "slot_mm2": R(slot, 2), "of_it_inside_the_liner": R(inside), "published": read, "our_own_count": own,
       "space_factor_we_need": R(wires * D * D / (wind / 2)), "fill_backed": dict(one_piece=.35, one_piece_at_best=.40, star_and_yoke=.51, loose_teeth=read["loose_teeth"][1]["here"][0], loose_teeth_plain_rows_our_count=own["fill_if_square_rows_are_full"], on_paper=R(FILL), kind="published, turned into bare copper over whole slot; where a source does not say which area it used we take the reading that gives least"),
       "extra_cost_usd": dict(against="one-piece core at fill 0.39", star_and_yoke=extra(b), loose_teeth=extra(c), ways={"one_piece": {str(q): a[q]["way"] for q in a}, "loose_teeth": {str(q): c[q]["way"] for q in c}}, kind="computed with assumed hours and factors in knee/cost.py; the star's second set of sheets is assumed at half the first, 0.3 to 0.8"),
       "steps": dict(one_piece="S1 liners into the slots, S2 wind through the mouth, S3 join; resin in the bare stack", star_and_yoke=f"wind {Z} coils on a former, press them to shape, push them on the star from outside, press the star into the yoke, then join; resin last. One press more, one former more", loose_teeth="S1 liner and caps on each tooth, S2 wind outside, SR close on the mandrel with a band, S3 join; resin with the band on, S6 measure the ring, H1 a housing bored to it"),
       "roundness": dict(one_piece="about 0.1 mm is normal for bores of 40 to 100 mm: " + NORMAL, loose_teeth="0.05 mm when closed on a mandrel and the hot housing goes over it, a maker's claim: " + ROUND + "; a hinged core reached 'the same grade as a nonseparate core by shrink-fit in a frame': " + IEEE + "; loose teeth are worse than that, 'circularity of the core inside diameter is not accurate': " + PURDUE + " page 6", star_and_yoke="bore stays in one piece; no figure on file", gate_mm=.05, checked_at="build step H2"),
       "joint": join, "drawing": dict(part=f"one tooth, {Z} times", cut=f"two flat radial faces at {180 / Z:.1f} deg each side of the tooth, from the slot floor to the outside", nothing_else_changes="outside, bore, mouth, tooth and yoke stay", face_tolerance_mm="0 to -0.01 a tooth", why_so_tight=f"0.01 mm on every tooth moves the ring by {Z * .01 / math.pi:.3f} mm in diameter, on a gap of {M['gap_mm']} mm", corner="0.1 mm radius at the slot floor, no notch in the outside"),
       "turned_down": dict(strip_on_thin_bridges=f"All teeth in one strip, wound flat, rolled up. Fewer parts, but a {bridge} mm bridge that bends {360 / Z:.0f} deg needs a {relief} mm hole beside it (outer fibre {100 * strain:.0f} %), which leaves {M['yoke_t_mm'] - bridge - relief:.2f} of {M['yoke_t_mm']} mm of yoke where the flux is highest.", star_and_yoke="Best bore, but the joint carries the whole flux of each tooth, tip bridges short the magnets, and it needs two sets of sheets.", one_piece=f"The needle needs {need_nozzle:.1f} mm between coils: our count is " + str(own["fits_with_a_nozzle_between_the_coils"]) + f" wires beside a tooth where {wires} are wanted."),
       "not_shown": [f"No tooth of ours was wound. Wind one before ordering: {M['turns']} turns of {M['strands']} wires, saw it, count.", f"The published figures come from thicker single wires; ours is {M['strands']} thin ones in hand.", f"Plain rows hold {own['fits_open_rows_square']} wires where {wires} are wanted, " + ("so there is room to spare." if own["fits_open_rows_square"] > 1.1 * wires else "so the fill on paper has nothing to spare unless the rows nest." if OK else "so this fill needs rows that nest, which nobody has shown for this coil."), "The width of the joints is assumed, not measured.", "With the loosest pair the tolerances allow, the housing lets go of the ring at 80 C (build.json, press_fits) and only resin and Loctite hold the teeth. So each ring is measured and gets a housing bored 0.05 to 0.08 mm smaller."]}
(ROOT / "analysis/assembly/stator_split.json").write_text(json.dumps(out, indent=1))
if __name__ == "__main__": print(json.dumps({k: out[k] for k in ("wire", "slot_mm2", "of_it_inside_the_liner", "published", "our_own_count", "space_factor_we_need", "fill_backed", "extra_cost_usd", "joint", "drawing", "turned_down")}, indent=0)); print({q: (round(a[q]["motor"], 1), round(b[q]["motor"], 1), round(c[q]["motor"], 1)) for q in a})
