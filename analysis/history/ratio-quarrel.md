# Low ratio or high ratio: the quarrel

## Our prediction, written before opening analysis/search/designs.csv.gz

Written 2026-12-24, 03:18Z. At this time the writer had seen only the folder's listing, and knew the prediction frozen in edge.md (lightest at 28 to 40) and the figures of the one drawn design (ratio 24.3).

The question to the file: for each gear ratio, the lightest machine that holds 140 N·m dead still for 2, 5 and 10 s, its reflected inertia, and the torque through the teeth when a foot lands.

P1. The lightest machine sits at a ratio of 26 to 36 for 2 s, and the best ratio climbs with the hold, by a fifth or more from 2 s to 10 s, because a higher ratio cuts copper heat with its square.
P2. Below a ratio of 12 no machine in the 80 x 70 mm can holds 140 N·m still for 5 s.
P3. At a ratio of 15 the 5 s machine weighs at least 25 percent more than the lightest 5 s machine.
P4. Along the lightest machines the reflected inertia rises more slowly than the square of the ratio, nearer its first power, because a higher ratio lets the motor shrink.
P5. With rubber under the foot the landing torque hardly takes sides: between the ratios of 15 and 35 it changes by less than 30 percent.

If P2, P3 and P5 hold, high ratio wins this knee on grams and low ratio's great argument, the soft landing, is mostly bought by the shoe. If P5 fails, MIT's side is right for this knee too.

## The two sides in their own words

### Low ratio

P. M. Wensing, A. Wang, S. Seok, D. Otten, J. Lang, S. Kim, "Proprioceptive Actuator Design in the MIT Cheetah: Impact Mitigation and High-Bandwidth Physical Interaction for Dynamic Legged Robots", IEEE Transactions on Robotics, 2017. https://doi.org/10.1109/TRO.2016.2640183 (read as the authors' proof; page numbers are the proof's)

Page 8:

> "the optimal actuator for a given mass will thus consist of a motor with the largest gap radius as allowed by space and the smallest gear ratio as required by torque specifications"

Page 1:

> "Overall, the paradigm eliminates the need for physical springs, stiffness modulating mechanisms, and force/torque sensors, and enables high-bandwidth force control without contact force feedback."

Page 2, against high ratios, and then for them:

> "they may improve energetics in theory but can break a leg upon contact"
> "a load-carrying robot walking at slow speeds could energetically benefit from a higher gear ratio in comparison to an agile robot running at high speeds"

Their proof on page 8 holds the motor's mass and the torque fixed and lets the radius grow. Then the reflected inertia does not change with the ratio at all, and only the gear's own weight and friction speak for the low ratio.

### High ratio

S. Haddadin, T. Laue, U. Frese, S. Wolf, A. Albu-Schäffer, G. Hirzinger, "Kick it with elasticity: Safety and performance in human-robot soccer", Robotics and Autonomous Systems 57, 2009, p. 762, on arms with harmonic drives. https://elib.dlr.de/62492/1/Haddadin-HumanRobotSoccer_ras2009.pdf

> "The resulting reflected motor inertia adds to the reflected link inertia at the contact point and can be quite significant for robots with high gear ratio."
> "Thus, the motor inertia does not contribute to the reflected inertia at the moment of impact. Surprisingly, this happens already for a joint elasticity of typical light-weight robots without any extra elasticity added"

K. Kaneko and others, "サイバネティックヒューマンHRP-4Cの開発", Journal of the Robotics Society of Japan 28(7), 2010, p. 857. https://www.jstage.jst.go.jp/article/jrsj/28/7/28_7_853/_pdf

> "最終減速段にハーモニックを用いることにより，関節出力軸のバックラッシュがほとんどない駆動機構を実現している"

Our translation: by using a harmonic drive as the last stage of reduction we get a drive with hardly any backlash at the joint's output.

K. Hirai, M. Hirose, Y. Haikawa, T. Takenaka, "The Development of Honda Humanoid Robot", IEEE ICRA 1998 (the P2):

> "Each joint is actuated by a DC motor with a harmonic-drive reduction gear."

and, p. 1323, for the landing, rubber in the foot:

> "The impact absorption mechanism is formed from rubber bushes inserted into a guide."

What nobody of the two sides says: MIT's proof lets the motor grow in diameter. A knee has a shell of fixed diameter. Then the radius is spent, and the ratio is the only thing left to choose.

## What the file said

Opened after commit f943c7c, which holds the prediction and the row. Sum: `ratio_quarrel.py` and `ratio_quarrel.json`. It was run twice: on the first round of the search (15,647 machines, 4,244 that work) and on the whole of it, rounds 0 to 2 (66,291 machines, 24,893 that work). Both results are kept.

| guess | first round | whole search | |
|---|---|---|---|
| P1 lightest at 26 to 36 for 2 s, among the gears we have drawn | 28.9 | 25.2 | right, then wrong by 0.8 |
| P1 best ratio climbs a fifth or more from 2 s to 10 s | 7 percent, 28.9 to 31.1 | 0 percent, 25.2 and 25.2, with 31.2 for 5 s | wrong twice |
| P2 below 12 none holds 5 s | none of 2,147 works; the longest hold among those that fail is 7.2 s | none of 3,733 works; 7.1 s | right for working machines |
| P3 at 15 at least 25 percent heavier | 17 percent, 884 g against 757 | 15 percent, 836 g against 727 | wrong twice |
| P4 reflected inertia rises nearer the first power | power 1.42, from 15 to 33 | 1.48 | right, barely |
| P5 landing torque changes under 30 percent, rubber sole | 16 percent, 154 to 179 N·m | 14 percent, 153 to 175 N·m | right twice |

The valley is flat. For 2 s every ratio from 22 to 31 is within 11 g of the best, so "the best ratio" moves by four when the search finds one more good machine. We guessed a point where there is a plain.

On a steel sole the change is larger: 337 N·m at a ratio of 15.6 and 516 at 31.2 (first round 347 and 454).

One thing we did not guess: a Wolfrom gear at a ratio of 52 comes within 4 g of the best for 2 s (670 g) and is the lightest for 10 s (762 g). No drawing has checked the weight of that kind of gear.

By our own test, set before the run, high ratio needed P2, P3 and P5 to win cleanly. P3 failed. So the low ratio costs less than we thought, 109 g between 15.6 and 31.2, and its rotor counts a third as much at the knee.
