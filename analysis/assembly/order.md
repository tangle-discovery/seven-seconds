# Ordering one knee

Design version 7. Nobody has ordered these parts from this page. Money is our cost model for one machine, not a quote. All STEP files are in `cad/out/parts/`; run `python cad/build.py` first if they are older than `design/knee.json`.

> **Settle two things before you send this.** The needles: this page orders them 1.5 mm thick, but the planets and pins are drawn for 2.0 mm. Those would leave every planet loose by a millimetre (F52 in `faults.md`). The teeth: the table below takes about 0.006 mm off each flank, the drawings and the STEP files take 0.02 (F53). A shop that gets both will ask which one counts. And sheets 1, 3, 18, 19 and 24 are older than the STEP files.

**Before any money:** wind one tooth, glue one ring. If the coil does not fit or the glue lets go in the oven, half of this page changes. The tests are in `build.json` under prove_before_the_first_machine.

**The order:** gears, magnets, bearings and three trial teeth on day one. Housings when the bearings are on your table, because the seats are cut to the real ring. The other teeth when one is wound and sawn. The gears set the date: count on two to three months to the first knee.

## 1. Gear shop
*When:* first, it takes longest. *How long:* 4 to 6 weeks (https://wenlio.com/custom-gears/), 6 to 12 (https://www.greattaiwangear.com/blog/low-moq-gear-manufacturing-prototype-small-batch-2026/). *About* 11,404 USD.

**What:** sun1, 3 planet1, ring1, sun2, 3 planet2, ring2, carrier1_front, carrier1_rear, 3 pin1, 3 pin2, 6 washer1, 6 washer2.

**Send:** The STEP files, the table below, and this line: pressure angle 20 degrees, straight teeth, ISO 1328 class 6 (ring 2: class 7); sun1, planet1, sun2, planet2 in 18CrNiMo7-6, case hardened 60 HRC, ground; ring1 in 31CrMoV9, gas nitrided; ring2 in 18CrNiMo7-6, low pressure carburised, case 0.16 to 0.20 mm. Ask what a second sun of each size adds to the price: most of the cost is setting up, and the suns are the easiest to spoil.

They will ask:

1. Is this size before or after hardening and grinding? After. Case left after grinding: 0.05 to 0.10 mm on stage one, 0.06 to 0.12 on stage two (sun and planets, 0.1 to 0.2 times the module, https://top-asia-technik.com/en/custom-parts/gears-drive-components/). That is thin: ask the shop what it can hold. Ring 2 is asked for on its own: low pressure carburised, case 0.16 to 0.20 mm, sleeve and lugs masked, gas quenched; outside and lugs ground; tooth flanks finished hard, roots never touched after the furnace: analysis/gear/ring2_note.md.
2. How is the tooth thickness checked? Over k teeth, the figure in the table, +0 / -0.02 mm. It already has half the play of the pair taken off. For the rings give us your pin size and we work out the figure.
3. Can we use another steel? For suns and planets yes: 16MnCr5 or 8620, if the case and the hardness stay. Tell us, because the strength sums change a little. Ring 1 stays nitrided: it is thin and must not warp. Ring 2 no: its strength is worked out for this steel and this way of making it, and for no other.
4. How do we cut the teeth of ring 2 when it is already hard? Grind the flanks gap by gap after the quench and stay clear of the roots. One shop lists it: internal profile grinding from module 0.5 to 8, bores 40 to 400 mm, DIN 5 to 6, hardened rings, from one piece, 12 to 20 days. It lists 20CrMnTi, not our steel: ask whether they would grind ours. (https://hxcnc.com/product/internal-ring-gears/). Hard skiving with a carbide cutter, quicker for many rings. Machines take module 0.3 upward and cutters exist far below 0.6, but no shop on file says in writing that it skives a carburised ring this fine. Not wire cut after the quench. On 4340 steel wire cutting took the fatigue limit from about 900 to about 300 MPa, and shot peening brought it back to about 1,000. Another steel and no case, so a warning and not our number. (https://ir.canterbury.ac.nz/server/api/core/bitstreams/b15040bb-cd63-45a0-8a44-b968d1f61ebc/content)
5. And if you cannot do either? Honing or lapping only polishes: it cannot take out a ring bent by hundredths of a millimetre. A nitrided ring can always be bought, and is too weak for the full torque; what it would carry stands in shop_note.

| part | module | teeth | shift | face | outside / inside | root | over k teeth | steel and skin | made |
|---|---|---|---|---|---|---|---|---|---|
| sun1 | 0.5 | 19 | +0.378 | 4.0 | 10.84 | 8.63 | 3.941 over 3 | 18CrNiMo7-6, case hardened 60 HRC, ground | turned, hobbed through, case hardened, flanks ground through |
| planet1 | 0.5 | 30 | +0.158 | 4.0 | 16.12 | 13.91 | 5.419 over 4 | 18CrNiMo7-6, case hardened 60 HRC, ground | hobbed, case hardened, ground, bore ground as needle race |
| ring1 | 0.5 | 80 | +0.158 | 4.0 | 39.16 | 41.41 | by pins, shop to say | 31CrMoV9, gas nitrided | turned, skived, gas nitrided |
| sun2 | 0.6 | 26 | +0.359 | 8.0 | 17.20 | 14.53 | 4.782 over 3 | 18CrNiMo7-6, case hardened 60 HRC, ground | hobbed through, case hardened, flanks ground through |
| planet2 | 0.6 | 38 | +0.169 | 8.0 | 24.17 | 21.50 | 8.348 over 5 | 18CrNiMo7-6, case hardened 60 HRC, ground | hobbed, case hardened, ground, bore ground as needle race |
| ring2 | 0.6 | 103 | +0.169 | 8.0 | 60.80 | 63.50 | by pins, shop to say | 18CrNiMo7-6, low pressure carburised, case 0.16 to 0.20 mm | turned, windows milled, low pressure carburised, case 0.16 to 0.20 mm, sleeve and lugs masked, gas quenched; outside and lugs ground; tooth flanks finished hard, roots never touched after the furnace: analysis/gear/ring2_note.md; or the gaps ground last (build.json, hard_ring_route) |

**Ring 2, a letter of its own.** Copy this into the order; it comes from `analysis/gear/ring2_note.md`.

> Ring gear 2 is the one part whose strength depends on how you make it. Its thin rim bends at every planet, so the tooth roots must keep the hard skin and the surface pressure the furnace gives them. Please cut the teeth soft with a protuberance cutter, so that the root is finished and undercut by 0.075 mm each side before hardening, with 0.035 mm of stock on each flank. After hardening only the flanks may be cut or ground. The root may not be ground, skived, wire cut, blasted with grit or blended.
>
> Measure the ring after tempering, lying free, over pins in 24 tooth gaps. If its largest and smallest radius differ by more than 0.06 mm, stop and tell us. Do not try to clean it up: at that point one flank would lose its skin. We would rather pay for the ring and a second one.
>
> Please quote: how you hold the ring in the quench, the smallest module you have finished hard inside a ring, and the roundness you expect with a rim of 2.1 mm. If you cannot do this, tell us before you start; we then need another ring, not a cheaper route to this one.

**On its sheet:**

1. 18CrNiMo7-6. Before hardening: cut teeth with a protuberance cutter, undercut 0.075 each side at the root, 0.035 +-0.007 stock on each flank.
2. Mask sleeve, windows and lugs. Low pressure carburise, gas quench, temper. Case 0.16 to 0.20 to 550 HV, on flanks and roots.
3. GATE after temper, ring free, over pins in 24 gaps: radius largest minus smallest 0.06 max; mean radius within +-0.015 of the cut size. Over: do not finish the teeth, set aside.
4. Then grind outside h6 and lugs g6; finish flanks only, hard skived or ground, down to dia 63.29. ISO 1328 class 7.
5. ROOTS: NEVER TOUCHED AFTER THE FURNACE. No grinding, skiving, wire cutting or blending below that diameter. No step where flank meets root.
6. Case left on finished flanks 0.09 min. Show: roundness before finishing, one profile trace down into the root, etch check of the flanks for burn, case depth on a cut sample from the same charge.

**If the shop says no:** The ring is set aside. One retry is worth it: temper again on a round plug and measure once more. If no shop can hold 0.06 mm, the same drawing in nitrided 31CrMoV9 fits without a hard cut. It has 0.86 at 140 N·m, so the knee would then hold 83 N·m at a factor of 1.2 and reach 1.0 at 111 N·m. If somebody cuts or grinds the roots after hardening, no factor of ours holds. The maker found a thesis on another steel (4340) where wire cutting took the fatigue limit from about 900 to 300 MPa; a loss like that would leave about 0.5.

## 2. Magnet maker
*When:* the same day. *How long:* 23 to 26 days (https://rzmagnet.com/custom-neodymium-magnets/), 7 to 9 weeks (https://www.kjmagnetics.com/custom-neodymium-magnets.asp). *About* 546 USD.

**What:** 28 magnet, encoder_magnet_motor.

**Send:** The STEP file of one magnet, N48SH, 2.42 mm thick, 16.55 mm long, outside radius 30.11 mm. Order 28 and ten spare. The encoder ring goes in the same letter: 15.2 mm outside, 9.0 inside, 2.4 high, N48SH, magnetised across: one north side, one south side.

They will ask:

1. Which way are they magnetised? parallel, through the middle. Half with north outside, half with south outside, marked with a pen on the outside, in two bags.
2. How hot do they get, and what pushes against them? 80 C is what we design for (design/spec.json); 100 C is the line our heat model does not let them cross. The motor pushes back hard at peak, so take no lower grade than N48SH.
3. What coating and what tolerance? Our choice, nobody has confirmed it: epoxy or nickel, up to 0.02 mm, thickness +0 / -0.05 with the coating on. The air gap is 0.4 mm, so say so if you need more.

## 3. Bearing dealer
*When:* the same day; measure before you order the housings. *How long:* THK shows 1 to 3 days to ship (https://store-na.thk.com/Product/rau5005c0). *About* 322 USD.

**What:** output_bearing_inner, output_bearing_outer, output_bearing_rollers, rotor_bearing_rear, rotor_bearing_front, 3 needles1, 3 needles2.

**Send:** Part numbers only: RAU5005C0, 2 x 6700ZZ, needles NRB 1.5 x 7.8 and 1.5 x 3.8, all of one size from one box. Needles: 69 long and 39 short, and ten spare of each.

They will ask:

1. Clearance or preload for the crossed roller ring? As it comes: the thin type is sold in one clearance only.
2. Open or shielded for the small ones? Shielded. The rear one sits beside the board, the front one beside the grease.
3. Will needles from another maker do? Only if the whole set is from one lot. A needle 2 um thicker than its neighbours carries their load.

## 4. Lamination shop
*When:* the same day: three teeth first, the other 24 after the winding trial. *How long:* loose sheets 3 to 7 working days, bonded stack 1 to 3 weeks (https://sinolami.com/prototype-lamination-stack-lead-time-guide/). *About* 364 USD.

**What:** 24 stator_core.

**Send:** The outline of one tooth as DXF, cut from the STEP file of stator_core. Sheet NO20, 0.2 mm, bonded into blocks 15.55 mm high, teeth wire cut from the block. Ask for three teeth now, 24 and two spare later.

They will ask:

1. How do we hold the stack together? Glue between the sheets over the whole face. No weld seams, no rivets: they short the sheets.
2. What burr and what stack height? Burr 0.02 mm at most. Height 15.55 mm, +-0.1, measured under a 100 N plate.
3. Which faces matter? The two that touch the neighbours: flat, 0 to -0.01 mm. The same 0.01 mm on every tooth moves the ring by 0.08 mm. The outside, 77.25 mm, is not ground: the housing is bored to the finished ring, 0.05 to 0.08 mm smaller.

## 5. Machine shop, five axes and a lathe
*When:* when the bearings are on your table; the motor housing last, when the wound ring has been measured. *How long:* 6 to 18 working days for one piece, 11 in the middle (46 parts of the QuotedPart index, December 2026, https://quotedpart.com/cnc-machining-cost-index). *About* 4,894 USD.

**What:** motor_housing, gear_housing, ring1_cup, carrier2, output_flange, bearing_keeper, rear_cover, rotor_cup, wire_tube, encoder_target, tube_guide, grease_shield, thrust_ring, output_seal, flange_shim.

**Send:** STEP files, the drawings in cad/drawings (one sheet a part) and the list of fits below. Send the real bearings along, so the seats are cut to them. In the same order: the rotor tool, analysis/assembly/tool.step.

They will ask:

1. Which of these tolerances are real? By our own judgement four: the two small bearing seats to the stator bore, 0.01 mm, cut without taking the part out of the chuck; the big bearing's seat; the ring gear's seat; the lug slots. Everything else at +-0.1.
2. Is the hard skin on top of the size or in it? Sizes are finished sizes. 40 um of skin grows about 20 um outward. Mask every seat, slot and thread.
3. Can it be 6061? The motor housing and the cover yes. The gear housing, carrier two and the flange no: they stay 7075-T6, they carry the knee.

**Fits:** motor_housing: stator bore H7; bearing seats 15 H6 coaxial within 0.01; gear_housing: 77.25 H7/g6; ring seat F7; bearing seat 61 N6; ring1_cup: H7/h6; carrier2: 50 f6; output_flange: H7/g6; rear_cover: H8/f7; rotor_cup: journal 10 k5.

## 6. Winding, at your own bench or a motor repair shop
*When:* when the first three teeth are there. *How long:* not on file. *About* 516 USD.

**What:** 24 stator_insulation, 24 coil, jumper_u, jumper_v, jumper_w, star_ring, phase_lead, winding_sensor_1, winding_sensor_2, winding_sensor_3, varnish.

**Send:** 24 teeth, 14 turns of 3 x 0.511 mm wire in hand: 24 AWG round copper, NEMA MW 35-C, 200 C, heavy build (Remington 24H200P). Wind the three trial teeth first, saw one through and count: 42 wires are wanted on each side and 42 fit in plain rows.

They will ask:

1. Can we use the needle machine? A needle winder cannot make this coil: it needs 2.0 to 2.2 mm between neighbours and 0.24 mm is there.
2. Which way round does each coil go? 24 slots, 28 poles, one coil on every tooth, star. In order round the stator: A+ A- C- C+ B+ B- A- A+ C+ C- B- B+ A+ A- C- C+ B+ B- A- A+ C+ C- B- B+. Plus is clockwise seen from the bore. 8, in 2 path(s) for each phase.
3. What do we fill it with? CoolTherm EP-2000, Parker Lord, 21 g, from below under vacuum at 60 C, baked on the mandrel with the band on, before the ring meets the housing. Ask its maker for the largest grain in it: over 25 um it may stick between the wires.

## 7. Board house
*When:* cannot be sent yet. *How long:* not on file. *About* 517 USD.

**What:** 3 brake_switch, board, 12 mosfet, 3 shunt, 25 capacitor, gate_driver, torque_chip, microcontroller, can_transceiver, encoder_chip_motor, encoder_chip_output, inductor, small_parts, 2 bus_plug.

**Send:** The parts are chosen and priced in analysis/buyable.json and placed on a drawn board. There is no circuit drawing and no copper layout in this repository. That is weeks of work for one electronics engineer. A bought servo drive on the bench can run the first motor.

They will ask:

1. Where are the Gerber files? There are none.
2. How much copper? Six layers of 70 um. Phase currents up to about 90 A for seconds.
3. Coated? Yes, all but the plugs. Six layers, and three things the layout must keep: the sending coil round the bore on two layers with 3 mm to any copper plane, three pull-up resistors on the gate driver's INL inputs, and the brake line on a processor pin of its own (analysis/assembly/output_angle.json, surge.md).

## 8. A catalogue shop, one basket
*When:* any time. *How long:* days. *About* 111 USD.

**What:** preload_spring, shaft_circlip, 6 ring1_screw, 6 torque_gauge, gauge_leads, 8 joint_screw, 4 thigh_dowel, 12 keeper_screw, 3 flange_screw, 3 shank_dowel, gap_pad, 2 plug_gasket, vent, 4 board_screw, 6 cover_screw, grommet, wire_power_plus, wire_power_minus, wire_can_high, wire_can_low, grease, adhesive, sensors_sleeves_sealant, solder.

**Send:** Everything left: screws, pins, springs, gauges, wire, glue, grease. Part numbers and links are in parts.csv. Buy twice the M2 screws.

They will ask:

1. Which class of screw? The countersunk Torx ones as strong as you can get; torque in build.json is for class 10.9.
2. The wave spring? A catalogue part: Smalley CM15-L1, for a 15 mm bore, three turns, 25 N at 2.57 mm. The figures are from the maker's 2013 catalogue: ask whether it is still made. Its stronger sisters do not fit the 2.6 mm of room. Take two.
3. Which strength of thread lock? 243 on screws, 222 where a hand must undo it, 648 where nothing may move, 638 on the pins.

All parcels: about 18,674 USD for one, before your own hands, scrap and overhead (25,972 with them). A shop that sees a stranger with one piece may ask more: our model was 66 % low against one web shop's price at 100 pieces (analysis/cost/check.json).
