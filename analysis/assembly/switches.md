# Twelve switches: does copper become the limit again?

Yes, on paper. One phase carrying 90 A while the knee stands dead still warms the solder under the hottest switch from 38 to 78 C in 10 s, and to 85 C if it never ended. The line is 125 C. Nothing here was built. Numbers: `switches.json`, from `switches.py`.

**The part.** Infineon ISC016N08NM8, 80 V, 1.64 mOhm at most at 10 V, chip to case 0.57 K/W at most ([sheet](https://www.infineon.com/assets/row/public/documents/24/49/infineon-isc016n08nm8-datasheet-en.pdf)), on the pads already drawn. 3,085 in stock when we looked. Two lower ones exist, 1.30 and 1.45 mOhm, and nobody had them.

**For the heat model**, all twelve: 0.82 mOhm per position cold, times 1.49 hot; 1.11 mOhm more for the edges, the shunt and the board copper; 1.33 W/K to the housing; 4.8 J/K. The extra: 0.78 g and 10.29 USD at 100.

| one leg at 90 A | heat in the leg | solder after 10 s | reaches 125 C |
|---|---|---|---|
| twelve new | 19 W | 78 C | never |
| six of the new part | 26 W | 102 C | never |
| six as first drawn | 42 W | 140 C | 4.8 s |
| twelve, everything against us at once | 29 W | 181 C | 1.0 s |
| the same, hot leg held on | 14 W | 113 C | never |
| six as first drawn, everything against us at once | 52 W | 253 C | 0.4 s |

"Everything against us at once" is a 60 C housing, end turns already at 140 C, the leakiest gate voltage, thin vias, a bowed board, a slow driver setting and the worst pair of switches the sheets allow. Let each of those fall by chance between its usual and its worst value and twelve stay under 125 C after 10 s in 100.0 % of draws from a warm walk and 95.9 % from a 60 C housing. Six of the new part: 93.8 % and 0.0 %.

**Sharing.** Two in parallel split a steady current well, because the hotter one resists more. They split the edges badly: the one that turns on first takes most. Infineon's own runs put 26 % more heat in the hotter one for a usual pair and 88 % for the worst their sheet allows ([note](https://community.infineon.com/gfawx74859/attachments/gfawx74859/mosfetsisic/8653/1/899.pdf), page 14). Both figures are in the table. Buy the twelve from one reel.

**Two for one is not half the heat.** The resistance halves, but the driver has twice the gate to fill, so the edges take twice as long: 5 W against 2.5. While the knee stands still the program can stop that: keep the hot leg switched on and let the other two do the switching. It costs nothing and is what saves the worst case. That program is not written.

**Where the heat goes.** Forward, through 0.3 mm vias under each switch, a 0.5 mm pad and into the motor's bulkhead, as drawn. The rear cover would need a step 4.4 mm high to reach the switches, about 12 g.

**Fit.** Twelve in one arc at 25.3 mm radius, as drawn: 101 parts as rectangles, 0 overlaps, 0.25 mm at the tightest (mosfet to capacitor). With plugs, screws and encoder coils taken off, 3177 mm2 are left; the parts with their gaps take 1045. Traces are not drawn: the parts fit, whether the board can be wired is open.

**What gets worse.** The gate driver now makes 1.37 W, 1.88 at worst, all day, and runs 36 to 50 K above its board. 0.4 W of gate power was in the old figure and 1.0 is in the new: the robot's battery pays for it in every knee, walking or not. Feeding the driver from a 15 V supply would take most of that back. It is not on the board yet.

**To settle it:** one leg of four switches on a scrap six-layer board, clamped to a plate over the same pad, 90 A of direct current for 10 s, a thermocouple in the solder.
