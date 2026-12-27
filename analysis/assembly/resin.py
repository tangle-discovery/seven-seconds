"""What fills the winding, whether it gets in, and what it weighs.

python analysis/assembly/resin.py      writes resin.json; analysis/assembly/build.py runs it too
The free room is counted from the slot, the wire and the end turns of design/knee.json. Resin fills a mould: the ring of teeth stands on its mandrel with the band on and a cup at each end."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT / "analysis/assembly")]
import stator_split as S
M, Z, L, d, D = S.M, S.Z, S.M["stack_mm"], S.d, S.D
TDS = "https://www.ameba.ch/wp-content/uploads/2017/09/DS4323_CoolThermEP-2000.pdf"; WHITE = "https://www.ellsworth.com/globalassets/literature-library/manufacturer/parker-lord/parker-lord-white-paper---accelerated-endurance-tests-prove-efficacy-of-potted-motors.pdf"
PAT = "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/7587807"; GAP3 = "https://www.electronicdesign.com/technologies/industrial/boards/article/21749527/use-underfill-encapsulants-to-enhance-flip-chip-assembly-reliability"
RHO, MU, SHARE, SKIN = 2.73, 1.9, .95, .15                                                # g/cm3 and Pa s at 60 C from the sheet; share of the free room that ends up full and mm of skin on the end turns: assumed
wires = 2 * S.wires * math.pi / 4 * D * D; inside = S.wind                                # mm2 a slot: enamelled wire, and room inside the liner
CM = json.loads((ROOT / "cad/out/masses.json").read_text())["parts"] if (ROOT / "cad/out/masses.json").exists() else {}
how = CM.get("coil", {}).get("how", ""); mlt = float(how.split("mean turn ")[1].split(" mm")[0]) if "mean turn " in how else 2 * L + 17.0        # mm, as drawn
ends = mlt - 2 * L; side = S.area(S.GAP); tip, tap, so = M["tip_h_mm"], M.get("tip_taper_mm", .5), M["slot_open_mm"]
wide = 2 * (S.r_in * math.sin(S.half) - S.w2 * math.cos(S.half)); mouth = so * tip + (so + wide) / 2 * tap
v = {"slots, between and beside the wires": (inside - wires) * Z * L, "slot mouths, against the mandrel": mouth * Z * L, "end turns, between the wires": (side - wires / 2) * ends * Z, "skin on the end turns": 2 * ((S.r_out - S.r_in) + side / (S.r_out - S.r_in)) * SKIN * ends * Z}
cm3 = sum(v.values()) / 1000; g = cm3 * SHARE * RHO
sq, ne = (math.sqrt(2) - 1) * D * 1000, (2 / math.sqrt(3) - 1) * D * 1000                   # um: largest ball that passes between four wires in square rows, three in nested rows
def seconds(nested, Pa=1e5):
    a = ((math.sqrt(3) / 2 if nested else 1.0) - math.pi / 4) * D * D; dh = 4 * a / (math.pi * D) / 1000; return 16 * MU * ((L + ends / 2) / 1000) ** 2 / (Pa * dh * dh)
k_filler, rho_f, rho_p = .87, 3.95, 1.2; vf = (RHO - rho_p) / (rho_f - rho_p); mf = vf * rho_f / RHO; cp = 1000 * (mf * k_filler + (1 - mf) * 1.4)
out = {"_about": f"What fills the winding. Script: analysis/assembly/resin.py, design/knee.json version {S.K['version']}.", "resin": "CoolTherm EP-2000, Parker Lord", "mass_g": round(g, 1), "mass_g_range": [round(cm3 * RHO * .80, 1), round(cm3 * RHO * .99, 1)],
       "free_room_cm3": {k: round(x / 1000, 2) for k, x in v.items()} | {"all": round(cm3, 2)}, "share_filled": dict(value=SHARE, low=.80, high=.99, kind="assumed", settle="weigh one stator before and after, then saw it"),
       "does_it_get_in": dict(answer="yes by its maker's words and by our sums, with one figure missing", maker_says="'low-viscosity material that can penetrate into tight windings and/or between fine wires'; the sheet names motor stators with small-diameter, tightly packed windings", source=[WHITE, TDS],
            viscosity_Pa_s_at_60_C=MU, seconds_to_fill_with_one_bar=dict(plain_rows=round(seconds(False)), nested_rows=round(seconds(True))), working_life_h_at_60_C=3, kind="flow sum by hand, channel between touching wires, no yield stress",
            largest_ball_between_wires_um=dict(plain_rows=round(sq), nested_rows=round(ne)), grain_limit_um=dict(third_of_the_gap=round(ne / 3), patent_rule=round(45 * D), sources=[GAP3, PAT + " (largest grain under 0.045 of the wire)"]),
            missing="The sheet says 'fine-particle filler' and gives no size. Ask the maker one thing: is the largest grain under 25 um?", if_not="An unfilled class H epoxy at about 1.15 g/cm3 and 0.2 to 0.35 W/mK gets in for certain: same room, " + f"{cm3 * SHARE * 1.15:.0f} g, and the hold falls back to motion's plain epoxy figure."),
       "for_the_heat_model": dict(conductivity_W_mK=1.9, density_kg_m3=RHO * 1000, specific_heat_J_kgK=round(cp, -1), specific_heat_range=[850, 1050], kinds=dict(conductivity="published, test method not given", density="published", specific_heat="computed: a ceramic taken to be alumina, its share from the density; not in the sheet"), J_per_K=round(g * cp / 1000, 1)),
       "how": f"Ring of teeth on the waxed mandrel, band on, a silicone cup on each end. Everything at 60 C. Fill from below under vacuum, let the air back in, top up, bake 2 h each at 120, 150, 180 and 210 C. Weigh before and after: {g:.0f} g more, or there are holes.",
       "before": "The list carried 5.5 % of the copper's mass, a coat of varnish and not a filled winding."}
(ROOT / "analysis/assembly/resin.json").write_text(json.dumps(out, indent=1))
if __name__ == "__main__": print(json.dumps(out, indent=0))
