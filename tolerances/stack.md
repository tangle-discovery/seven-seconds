# Tolerance stacks: what a user feels

Made by `python tolerances/stack.py` from design/knee.json version 7. 200,000 Monte Carlo builds. Everything here is computed; no knee has been built. Tolerances and their kinds: stack.json.

The foot sits 420 mm below the knee.

| at the foot and at the knee | half of all builds are under | 1 build in 100 is over | worst case |
|---|---|---|---|
| foot moves before the gears bite, fore and aft, mm | 0.70 | 0.92 | 1.85 |
| the same as an angle at the knee, arcmin | 5.7 | 7.5 | 15.2 |
| foot moves sideways by the output bearing's tilt, hardest instant of a walking step, 80 C, mm | 0.13 | 0.24 | not worked out |
| gear error felt as torque, foot on the ground, N·m and share of 140 | 0.18 (0.1 %) | 0.41 (0.3 %) | 0.93 (0.7 %) |
| the same with the output in a rigid vice, N·m | 1.97 (1.4 %) | 4.36 (3.1 %) | 9.96 (7.1 %) |

The motor's own unevenness, peak to peak at the knee, N·m and share of the torque, from analysis/em/ripple.py on design version 7:

| knee torque | perfect machine | worst of the draws with uneven tooth joints | uneven joints, stator and rotor each 0.030 mm off |
|---|---|---|---|
| no current (cogging) | 3.10 | not computed yet | not computed yet |
| 40 N·m | 3.07 (7.7 %) | not computed yet | not computed yet |
| 140 N·m | 4.83 (3.4 %) | not computed yet | not computed yet |

Springing, not tolerance: at 140 N·m the gears wind up by 1.0 mm at the foot, in walking by 0.14 mm. Teeth, pins and carriers only.

## Where it comes from

| inside the machine | half of all builds | 1 build in 100 | worst case |
|---|---|---|---|
| smallest air gap, um (design 400) | 394 | 357 | 300 |
| rotor off centre, um | 5 | 14 | 30 |
| sideways magnetic pull, N | 2.3 | 6.4 | 13.3 |
| hardest second stage planet / mean, 3 planets, floating sun, 140 N·m | 1.00 | 1.00 | 1.00 (worst seen) |

Planet count against sharing (second stage, sun floating, same pin tolerance), median / 1 in 100: 3: 1.00 / 1.00, 4: 1.02 / 1.09, 5: 1.06 / 1.16, 6: 1.10 / 1.21.

Second ring gear, guided by the housing: gap on the diameter 6 to 55 um at -10 C, 30 to 79 um at 20 C, 78 to 127 um at 80 C. If the glue in the lug slots lets go, the lost motion grows by 0.4 to 2.3 arcmin.

Output bearing (f6 hub, N6 seat) at -10 C: play -17 / -7 / 4 um, outer ring in its seat 23 / 37 / 51 um (1 in 100 low / median / 1 in 100 high; minus is preload, or a loose ring).
Output bearing (f6 hub, N6 seat) at 20 C: play -10 / 1 / 11 um, outer ring in its seat 3 / 17 / 31 um (1 in 100 low / median / 1 in 100 high; minus is preload, or a loose ring).
Output bearing (f6 hub, N6 seat) at 80 C: play -11 / 3 / 14 um, outer ring in its seat -37 / -23 / -9 um (1 in 100 low / median / 1 in 100 high; minus is preload, or a loose ring).
