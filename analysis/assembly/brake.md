# Battery gone: can the board still join the motor wires?

Not with the parts it had. With 0.46 g more it can, on paper. Nothing here was built. Numbers: `brake.json`, from `brake.py`.

**Holding the low switches on from the bus capacitor does not last.** The 250 uF on the label are 66 uF at 48 V, by the maker's own curve, and hold about 132 mJ. The gate driver alone takes 10 to 17 mA at any voltage and lets go at 8.6 V. That gives 0.31 s as drawn, 0.44 s with the encoders switched off, and 0.11 s with a low battery, hot chips and an old capacitor. The knee needs 3.15 s. To last that long in the worst case takes about 52.5 g more capacitor. And that is with nothing else on the bus. A robot that draws 100 W (assumed) empties twelve such boards in 16 ms.

**What does it: three small extra switches, one from each motor wire to ground.** Their gates sit on one line, the brake line. A small transistor holds that line down as long as a pin of the processor tells it to. When the pin lets go, because the battery went, the processor stopped or the program asks for it, the line rises through 100 kOhm from three 10 uF capacitors that the driver kept at 13 V. The brake begins at 1.4 ms and is full at 4.7 ms. Nothing has to run for it to hold.

**The order matters** (corrected 24 December, `surge.md`): first the driver's three low switches close, then the brake line rises, and only 5 ms later ENABLE falls. An earlier version of this page dropped ENABLE first. The driver may then open everything at once, the brake is not there yet, and the current in the winding goes into the rail: from 48 to over 100 V, on switches made for 80.

One thing must run for it to start in time: with only this knee's lead torn off, the capacitor would keep the driver alive for 0.31 s, longer than the 0.26 s the knee needs to fold. So the program starts the brake when the bus falls under 38 V, 12 ms after the cut while standing. The table has that delay in it.

| | typical | worst |
|---|---|---|
| holds for | 5 min (typical leaks assumed) | 4.4 s |
| standing on two legs, sinks in | 2.48 s | 1.76 s (copper at 120 C) |
| arrives at | 0.33 m/s | 0.46 m/s |
| heat in each switch | 3.73 J | 4.29 J |
| that warms it by about | 11 K | 16 K |

Cost 4.69 USD at 100. Price in watts: about 0.08 W while the drive switches, because each wire carries one more switch.

**What defeats it, first to last**
1. Less than one might fear: a knee that is already folding. At 60 degrees and 8 rad/s the joined wires give 88 N·m, more than the body's weight asks, so the fall is caught and ends at 0.33 m/s. The switches see 98 A for a moment (their pulse limit is 292) and warm by about 58 K. The drag is strongest, 115 N·m, at 4.2 rad/s and fades above it, because the winding chokes on its own current; above 23 rad/s it is less than the body's weight. This is for two paths of 14 turns.
   A knee that feeds its own board while it folds, which we worked out for that first motor, would brake harder: 135 N·m at 8 rad/s where the joined wires give 88. But the same fall then ends at 0.36 m/s, no softer, and it needs a program that must not miss. It stays in `brake.json` as a road not taken.
2. One leg on the ground: 1.24 s and 0.69 m/s.
3. A cracked capacitor or a broken gate line. It fails silently, so the program must close the brake at every start, with the robot hanging or sitting, and feel for the drag.
4. Time. After 4.4 s in the worst case the knee is loose again. A robot stored without power has loose knees.

If it trips by mistake while walking, the motor drags with what the joined wires give, 88 N·m at 8 rad/s, up to 115 at 4.2 rad/s: the knee does not swing on, the robot stumbles. No battery current flows. The magnets: joined at 8 rad/s the first swing reaches 121 A and spares them up to 120 C; joined at 20 rad/s it reaches 161 A and 3 % of the magnet is lost for good if it is at 120 C, none at 100 C (analysis/history/dead_knee.json).

**To settle it:** one bare motor, the three switches on a scrap board, a bench supply pulled out by hand, and a scope on the gate line at 85 C. The three switches are on the drawn board; their gate line is not routed.
