# Ring 2: what the shop must keep

Made by `python analysis/gear/ring2_note.py`. Computed from design/knee.json; the stock, case and gate are our choices and no shop has agreed to them yet.

## Note on the ring 2 sheet, word for word

1. 18CrNiMo7-6. Before hardening: cut teeth with a protuberance cutter, undercut 0.075 each side at the root, 0.035 +-0.007 stock on each flank.
2. Mask sleeve, windows and lugs. Low pressure carburise, gas quench, temper. Case 0.16 to 0.20 to 550 HV, on flanks and roots.
3. GATE after temper, ring free, over pins in 24 gaps: radius largest minus smallest 0.06 max; mean radius within +-0.015 of the cut size. Over: do not finish the teeth, set aside.
4. Then grind outside h6 and lugs g6; finish flanks only, hard skived or ground, down to dia 63.29. ISO 1328 class 7.
5. ROOTS: NEVER TOUCHED AFTER THE FURNACE. No grinding, skiving, wire cutting or blending below that diameter. No step where flank meets root.
6. Case left on finished flanks 0.09 min. Show: roundness before finishing, one profile trace down into the root, etch check of the flanks for burn, case depth on a cut sample from the same charge.

## Text for the order

Ring gear 2 is the one part whose strength depends on how you make it. Its thin rim bends at every planet, so the tooth roots must keep the hard skin and the surface pressure the furnace gives them. Please cut the teeth soft with a protuberance cutter, so that the root is finished and undercut by 0.075 mm each side before hardening, with 0.035 mm of stock on each flank. After hardening only the flanks may be cut or ground. The root may not be ground, skived, wire cut, blasted with grit or blended.

Measure the ring after tempering, lying free, over pins in 24 tooth gaps. If its largest and smallest radius differ by more than 0.06 mm, stop and tell us. Do not try to clean it up: at that point one flank would lose its skin. We would rather pay for the ring and a second one.

Please quote: how you hold the ring in the quench, the smallest module you have finished hard inside a ring, and the roundness you expect with a rim of 2.1 mm. If you cannot do this, tell us before you start; we then need another ring, not a cheaper route to this one.

## Why these numbers

- An oval ring at the gate (0.06 mm) that has also changed size by 0.015 mm carries a flank up to 23 um out of place. The hard cut then takes between 5 and 65 um, and 95 um of the thinnest case is left. The undercut is 75 um deep, so even the deepest cut ends without a step. A wider gate leaves black skin on one flank or no skin on the other.
- The undercut raises the tooth's own stress by 8 % and the whole swing at the root by 2 % (CalculiX for the tooth, the law in knee/gear.py for the rim). With it ring 2 has 1.60 at 140 N·m and 1.15 at 210. The step that a flank tool leaves without an undercut is not in our model.
- The finished tooth is 0.46 mm wide at its tip, so two skins of 0.20 mm still leave a tough middle.
- A published hardened ring with a 4 mm rim went from 32 to 175 um out of round (from the literature, source not on file). Our rim is half as thick and the ring smaller. We do not know what ours will do; the first ring from the furnace tells.

## If the gate fails

The ring is set aside. One retry is worth it: temper again on a round plug and measure once more. If no shop can hold 0.06 mm, the same drawing in nitrided 31CrMoV9 fits without a hard cut. It has 0.86 at 140 N·m, so the knee would then hold 83 N·m at a factor of 1.2 and reach 1.0 at 111 N·m.
If somebody cuts or grinds the roots after hardening, no factor of ours holds. The maker found a thesis on another steel (4340) where wire cutting took the fatigue limit from about 900 to 300 MPa; a loss like that would leave about 0.5.
