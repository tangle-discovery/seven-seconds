# Which 30 grams would come off

The knee weighs 751 g as drawn (cad/out/masses.json). These are the 30 g I would take, cheapest first. Weights are computed from the solids, stresses by hand formula, by `python cad/lighter.py`. Nothing here has been weighed or loaded.

## Done, because it costs nothing that matters: 10.4 g

| what | grams | cost in stress or heat | cost in making |
|---|---|---|---|
| curved slot in each post of carrier 2, 1.5 mm wall left | 5.5 | post stress 34 to 54 MPa at 210 N·m (1795 N a post), pins lean 3.0 um more | three slots more, one cutter |
| curved slot in each post of carrier 1, 1.2 mm wall left | 3.9 | post stress 23 to 33 MPa at 210 N·m (564 N a post), pins lean 0.3 um more | three slots more, one cutter, before hardening |
| barrel 1.3 to 0.9 mm beside the board | 1.0 | none: nothing pulls there | one more pass with the boring bar |

## For a customer who pays for every gram: 19.9 g

| what | grams | cost in stress or heat | cost in making |
|---|---|---|---|
| 12 pockets in the thigh flange between the screws, 3.8 deep | 6.5 | dowels unchanged; contact to the thigh 1044 to 424 mm², so about 1.0 °C warmer in the walk and 1.1 N·m less that it can hold without end | a dozen pockets; and the housing's finite element run has to be done again |
| rear cover in filled plastic, 1.0 mm instead of 0.8 mm of 6082 | 5.2 | a fall on the back of the knee can break it; no screen for the board's noise; the rear face gives off no heat | a mould, or a milled part at one-off prices |
| barrel 1.375 to 1.0 mm over the stator | 3.4 | it holds 24 loose teeth together: clamp 0.9-2.5 to 0.7-1.8 MPa cold | a long thin wall that rings under the tool; turned last, on the stator |
| rotor web 1.0 to 0.8 mm | 1.8 | the rotor tips 95 % more easily against the magnets' side pull | at the wall limit; harder to turn flat |
| bulkhead 1.3 to 1.0 mm on the half without transistors | 1.4 | carries the rotor's rear and front bearing; that half bends 2.2 times as easily | one face to mill instead of turn |
| board 1.2 to 1.0 mm | 1.6 | none found: the plugs push along the board, not across it; the machine gets 0.2 mm shorter | a stock thickness; a new design number, so every program runs again |

## Left alone

| what | grams | cost in stress or heat | cost in making |
|---|---|---|---|
| ring 2 back to 67.1 mm outside | 3.2 | tooth root at 140 N·m 1.32 to 1.21 when hot (gears' run, analysis/gear/ring_rim.json) | none |
| one bus plug instead of two | 1.6 | none | none, but the next joint then needs its own cable from the battery |

The heaviest parts are the stator core, the copper and ring 2. They are set by torque, by heat and by tooth bending, so no drawing trick makes them lighter: a gram there is a gram of torque or of margin.
