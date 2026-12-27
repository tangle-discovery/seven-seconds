# How far the motor solver is off, on motors we did not design

24 outside motors, every one we could draw. Two more could not be solved: T-Motor U12 II KV120 (gap assumed by its own source, stator size not on file: no cross-section to solve); Unitree Go2 / GO-M8010-6 (stator, gap and magnet sizes all assumed, back-EMF ambiguous by a factor of two: nothing to test).
All numbers are errors in percent, ours over theirs. **First number: blind**, written down before any change to the model (`errors_blind.csv`). **Second number: after the end loss of the second code's 3-D runs was put in** (`errors.csv`). No motor on this page set that loss, but we went looking for it because the blind errors were high, so the second number is not blind. "Spent" means the datum chose the number of turns. A dot means nobody published it, or its convention is not printed.
kM comes first because it does not depend on turns: torque per square root of copper heat at 20 C.

## The solver's own score: motors whose cross-section is published

| motor | kM | kT | R | L | T at peak A | inertia | active mass | torque for ever |
|---|---|---|---|---|---|---|---|---|
| Exo 36s40p | +2 / +10 | +2 / +11 | +2 / +2 | +16 / +26 | . | . | . | . |
| Quadruped 36s32p | . | spent | . | . | +11 / +4 | . | +19 / +19 | . |
| Drone B | . | -1 / +3 | . | . | -2 / -3 | . | . | . |
| Drone A | . | +5 / +9 | . | . | +12 / +10 | . | . | . |

These four say what the solver does when it guesses least. Exoskeleton and quadruped print every size; Drone B's tooth was read off its figure; Drone A's tooth is our rule, so it is the weakest of the four. The quadruped motor prints no resistance, and the drone paper does not say how its resistance was measured, so kM exists only for the exoskeleton motor.

## Solver plus our guess of what is inside

Tooth width, copper fill or magnet grade of these is not published. The error is mostly the guess.

| motor | kM | kT | R | L | T at peak A | inertia | active mass | torque for ever |
|---|---|---|---|---|---|---|---|---|
| ILM50x08 | -15 / -12 | spent | +40 / +30 | -28 / -30 | +14 / +5 | +3 / +3 | -19 / -19 | . |
| ILM50x14 | -19 / -17 | spent | +50 / +44 | -22 / -24 | +13 / +7 | +0 / +0 | -16 / -16 | . |
| ILM70x10 | -21 / -18 | spent | +59 / +47 | -9 / -12 | +13 / +6 | +6 / +6 | -26 / -26 | . |
| ILM70x18 | -21 / -19 | spent | +59 / +52 | -3 / -5 | +9 / +4 | +5 / +5 | -18 / -18 | . |
| ILM85x04 | -1 / +9 | spent | +1 / -17 | -38 / -44 | +20 / +12 | +6 / +6 | -35 / -35 | . |
| ILM85x13 | -16 / -13 | spent | +42 / +31 | -20 / -23 | +12 / +7 | +6 / +6 | -20 / -20 | . |
| ILM85x23 | -18 / -16 | spent | +51 / +44 | -17 / -19 | +12 / +8 | +6 / +6 | -16 / -16 | . |
| ILM85x26 | -20 / -18 | spent | +54 / +48 | -18 / -19 | +12 / +8 | +6 / +6 | -14 / -14 | . |
| TBM2G-08508 | +31 / +42 | spent | -42 / -51 | -29 / -34 | +14 / +5 | +2 / +2 | +5 / +5 | +10 / +18 |
| TBM2G-08513 | +29 / +36 | spent | -40 / -46 | -25 / -29 | +14 / +8 | +4 / +4 | +5 / +5 | +14 / +19 |
| TBM2G-08526 | +30 / +34 | spent | -42 / -45 | -18 / -20 | +18 / +15 | +6 / +6 | +6 / +6 | +18 / +21 |
| RI50 | +20 / +24 | -1 / +3 | -32 / -32 | -15 / -12 | -3 / -5 | -38 / -38 | +6 / +6 | . |
| RI80 | +66 / +71 | spent | -64 / -66 | -22 / -25 | -22 / -24 | +123 / +123 | +16 / +16 | . |
| RI100 | +71 / +79 | spent | -66 / -69 | -30 / -33 | -50 / -54 | +164 / +164 | +21 / +21 | . |
| GL80 | +7 / +13 | -6 / -1 | -24 / -24 | -9 / -4 | -5 / -11 | +26 / +26 | -35 / -35 | . |
| N5065 | +47 / +50 | +15 / +18 | -39 / -39 | +80 / +85 | . | . | -24 / -24 | . |
| DT85M | -8 / -4 | spent | +17 / +6 | -22 / -26 | . | -16 / -16 | -54 / -54 | -12 / -8 |
| U8 | +4 / +12 | -1 / +6 | -10 / -10 | -8 / -2 | . | -50 / -50 | -30 / -30 | . |
| Mini Cheetah | +25 / +34 | spent | -36 / -44 | +111 / +97 | +8 / -1 | -3 / -3 | . | +25 / +30 |
| Unitree G1 knee | . | . | . | . | . | -10 / -10 | . | . |

## The short version, rms error in percent, blind / with 3-D ends (motors)

| group | kM | kT where not spent | torque at peak current |
|---|---|---|---|
| cross-section published (4) | 2 / 10 (1) | 3 / 8 (3) | 9 / 7 (3) |
| TQ ILM (8) | 17 / 16 (8) | . | 13 / 7 (8) |
| Kollmorgen TBM2G (3) | 30 / 38 (3) | . | 15 / 10 (3) |
| all others (9) | 40 / 45 (8) | 8 / 9 (4) | 25 / 27 (5) |

29 of 129 scored numbers fall inside our own 5 to 95 % band. A fair band would hold about 90 %, so the bands are too narrow: they cover the input errors we thought of, not what the makers did.

## What the misses teach

1. **Copper fill is the largest unknown.** We assumed 0.40 bare copper over the slot for everyone. TQ's own resistance asks for about 0.70; Kollmorgen, CubeMars and the hobby motors need 0.13 to 0.27. So our kM is too low on TQ and too high on nearly everyone else. The one motor with a printed wire (exoskeleton) has its resistance right within 2 %.
2. **The ends stop working under load.** Blind, torque at peak current was too high on most motors. The second code (`analysis/second/END-EFFECT.md`) solved our section in 3-D: 1.5 to 1.85 mm of stack is lost at 45 and 90 A/mm2, whatever the stack, and 0.13 mm with no current. With that in, TQ goes from rms 13 to 7 %, the quadruped from +11 to +4 %. The approach between 0 and 45 A/mm2 is our assumption.
3. **The same 3-D runs made other numbers worse, and we keep them anyway.** Our blind rule took 0.4 to 0.9 mm off the stack at no load; the 3-D result takes 0.13 mm. The exoskeleton motor, the best documented one, went from +1.5 to +10.4 % in kM. Its good blind score may have been luck, the end rule hiding a flux that is too high; the 3-D runs were made on our section, not on this motor, so that is not shown. Over the 7 motors whose kT was not spent, our flux is now 7 % high on average. Weaker magnets, wider gaps or looser stacks than printed would do that; we cannot tell which.
4. **GL80 got worse under load (-5 to -11 %) for a known reason:** its torque curve is another 2-D field solution, which has no ends.
5. **CubeMars RI80 and RI100 contradict themselves.** Their printed peak torque is above their own kT (from Kv) times their own peak current. We decided this after seeing the first errors, so take it as an explanation and not as a rule we had beforehand. They stay in the table with their full errors. Their printed inertias are also about half of what a rotor ring of their own printed sizes gives. RI50's printed inertia disagrees with any solid ring of its size; we compare with the bench value.
6. **Quadruped motor:** with turns set by its printed back-EMF, our curve is high at every point of its torque test. Its printed EMF and its own curve do not agree with each other either. Cause not found.
7. **Torque for ever** uses knee/thermal.py with each sheet's own mounting. It is +18 to +21 % on Kollmorgen, -8 % on maxon, +30 % on the Mini Cheetah motor. TQ's "rated" current is a quarter of the peak current, not a heat rating, so TQ is not scored here.
8. **Cogging is not predicted.** See the solver checks below. We publish no cogging number for our own motor from this solver.

## Correction policy, and the drop

A factor may be fitted only on some motors, must be tested on others, and is used for our design only if it also holds outside the family it was fitted on.

**TQ's fill, tooth width and end turns.** Fitted on ILM50x14, ILM85x04, ILM85x13: tooth 0.36 of the pitch, fill 0.70, end turns x 2.0. Tested on ILM50x08, ILM70x10, ILM70x18, ILM85x23, ILM85x26. Rms error, before to after:

| group | kM | R | L | T at peak A | mass |
|---|---|---|---|---|---|
| fitted TQ | 13.4 to 7.6 | 32.9 to 14.2 | 34.8 to 27.6 | 8.1 to 3.5 | 24.9 to 13.1 |
| held-out TQ | 16.8 to 5.7 | 44.7 to 12.5 | 22.5 to 17.9 | 5.6 to 3.2 | 19.1 to 8.8 |
| other makers with TQ's numbers | 34.5 to 49.3 | 43.7 to 54.4 | 28.4 to 24.2 | 9.9 to 9.9 | 5.6 to 50.0 |

It carries over inside TQ and fails outside, so it says how TQ winds, not how our solver errs. **Not used.** The fit is also not unique: end turns x 2.0 is the end of the range we scanned (0.8 to 2.0), a longer end turn trades against fill, magnet grade trades against both, and fill 0.70 is at the edge of what can be wound. An earlier fit, before the 3-D ends, gave tooth 0.30, fill 0.70, end turns x 1.5.

**Flux.** One common factor of 0.9351 on the flux, each motor predicted with the factor of the other 6: rms error of kT 9.0 % before, 6.3 % after (the blind rule had 6.5 %). A modest gain from 7 motors with a wide spread (-1 to +18 %). **Not put into the search**; every finalist is instead also computed with 6 % less flux, which is what a motor off a real bench is likely to show.

**A further penalty on peak torque** after the 3-D ends: fitted on Quadruped_36s32p, TBM2G-08513, Drone_B, RI50 it would be 1.2 %; on the test motors rms error is 6.7 % without any. **Not used.**

## Is the solver itself right?

- **Against an exact formula** (smooth bore, Zhu and Howe): the working harmonic of the gap field is off by 0.49, 0.36, 0.2 % at mesh fineness 0.75, 1, 2. The third harmonic is off by 10.7, 6.66, 3.12 %.
- **Slot openings** (Carter): flux ratio within 0.4 % for openings of 1.0, 2.0, 3.0 mm.
- **Mesh:** torque at 1,000 ampere-turns against the finest mesh (fineness 3, 24442 unknowns): +0.5 % at 0.75, +1.0 % at 1, -0.1 % at 1.5, +0.2 % at 2. The search runs at 0.75.
- **Second code** (NGSolve, `analysis/second/`, other author, other library), on our own motor in plain 2-D: at 305 ampere-turns ours 3.11, second 2.94 N·m (+6.0 %); at 611 ampere-turns ours 5.90, second 5.62 N·m (+5.0 %). Taken apart one thing at a time at half load: our mesh explains 0.8 %, a different magnet outline (ring sector there, parallel-sided block here) 1.4 %. About 3 % stays: a steady offset, unexplained. It is not the thin back ring, not the small gap, not the steel. The stack of our machine is therefore set with the lower code's torque (0.96 of ours).
- **Cogging does not settle with the mesh.** GL80: 23.9 mNm at 1.0, 6.6 mNm at 1.5, 3.4 mNm at 2.0, 1.5 mNm at 3.0; another group's FE says 15.7. Quadruped: 2.2 at 1.0, 38.2 at 1.5, 9.6 at 2.0, 10.8 at 3.0; its paper's FE says 8.4. Treat anything below about 40 mNm at the motor as unknown.

## Files

`motors.json` every input with its value, spread, kind (published, measured from a picture, assumed) and source. `evidence_*.json` the quotations behind it. `build_data.py` writes motors.json; its rules for missing sizes were fixed before any error was computed. `run.py` predicts; `errors_blind.csv` and `errors.csv` hold every number with its band; `before_after.csv` puts them side by side. `drop.py` writes drop.json, `readme_gen.py` writes flux_drop.json and this page. `solver_check.py` and `cogging.py` check the solver.
