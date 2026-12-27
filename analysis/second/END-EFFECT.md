# End effect against saturation: 3-D over 2-D, reference section, no magnet overhang

**Yes, the end effect grows with saturation.** With no current the ratio is 0.983 to 0.993 for 8 to 18 mm stacks. At 90 A/mm2 torque falls to 0.793 at 8 mm, 0.852 at 12 mm, 0.871 at 14 mm, 0.897 at 18 mm of the 2-D value.

| stack | slot peak A/mm2 | phase peak A | d-axis flux linkage 3-D/2-D | torque 3-D/2-D | whole flux linkage 3-D/2-D | 3-D torque from gap stress, Nm | 3-D torque from flux linkage, Nm | 2-D torque, Nm | stack lost at the two ends, mm | 2-D reads high by, if kT was fitted at low current |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 mm | 0 | 0 | 0.983 | - | 0.983 | - | - | - | 0.13 | - |
| 8 mm | 45 | 100 | 0.806 | 0.809 | 1.070 | 3.06 | 3.06 | 3.77 | 1.52 | 21 % |
| 8 mm | 90 | 199 | 0.771 | 0.793 | 1.070 | 3.88 | 3.74 | 4.89 | 1.66 | 24 % |
| 12 mm | 0 | 0 | 0.989 | - | 0.989 | - | - | - | 0.13 | - |
| 12 mm | 10 | 22 | 0.977 | 0.977 | 1.035 | 1.74 | 1.75 | 1.78 | 0.28 | 1 % |
| 12 mm | 20 | 44 | 0.938 | 0.938 | 1.074 | 3.15 | 3.15 | 3.35 | 0.74 | 5 % |
| 12 mm | 45 | 100 | 0.863 | 0.866 | 1.050 | 4.90 | 4.91 | 5.66 | 1.61 | 14 % |
| 12 mm | 90 | 199 | 0.842 | 0.852 | 1.048 | 6.25 | 6.12 | 7.33 | 1.77 | 16 % |
| 14 mm | 0 | 0 | 0.990 | - | 0.990 | - | - | - | 0.13 | - |
| 14 mm | 45 | 100 | 0.881 | 0.884 | 1.043 | 5.84 | 5.85 | 6.61 | 1.63 | 12 % |
| 14 mm | 90 | 199 | 0.863 | 0.871 | 1.041 | 7.45 | 7.32 | 8.56 | 1.81 | 14 % |
| 18 mm | 0 | 0 | 0.993 | - | 0.993 | - | - | - | 0.13 | - |
| 18 mm | 45 | 100 | 0.906 | 0.908 | 1.034 | 7.71 | 7.74 | 8.49 | 1.66 | 9 % |
| 18 mm | 90 | 199 | 0.891 | 0.897 | 1.032 | 9.87 | 9.72 | 11.00 | 1.85 | 11 % |

## How to use it

The ends cost a fixed length, not a fixed percentage: about 1.77 mm of stack at 90 A/mm2, 1.60 mm at 45 A/mm2 and 0.13 mm with no current. For this section, take that length off the stack in the 2-D torque. Other sections will have their own length.

The two 3-D torque columns are independent routes (stress in the gap, and 1.5 x pole pairs x d-axis linkage x current). The second carries a residue of position ripple from averaging only three positions.

## Does it explain the 9 to 20 % gap?

The size fits: the last column runs from 11 % at 18 mm to 24 % at 8 mm at 90 A/mm2, and from 9 % to 21 % at 45 A/mm2. I have not solved any of the seven published motors, so this does not show the end effect is the whole cause. It starts early: at 12 mm the ends already cost 0.28 mm at 10 A/mm2 and 0.74 mm at 20 A/mm2. A test you can make with your own numbers: if the end effect is the cause, the gap should shrink with stack length roughly as (lost length) / stack, and vanish as current goes to zero. A gap that does not fall from the 4 mm to the 23 mm motor points at something else, such as magnet temperature, the current definition or the way the makers define peak torque. The NO20 curve beyond its last point is a weak suspect: moving its saturation by 0.04 T either way moves 2-D peak torque here by about 1 % (check_steel.json).

## Mesh refinement, 12 mm stack

Smaller elements in the cross-section (by 1.5) and along the stack (by 1.5), one rotor position (0.5 of the sixth under load).

| slot peak A/mm2 | torque ratio, coarse | torque ratio, fine | flux ratio, coarse | flux ratio, fine |
|---|---|---|---|---|
| 0 | - | - | 0.9889 | 0.9889 |
| 45 | 0.8687 | 0.8692 | 0.8317 | 0.8324 |
| 90 | 0.8523 | 0.8522 | 0.8255 | 0.8262 |

Unknowns: 108199 coarse, 185395 fine.

## Cost

One 3-D solve took 124 s (median) and 150 s at most, four at a time on one thread each, on a busy shared host; 38 s of that was processor time. A loaded point averages three rotor positions, so three solves.

## Limits

Each ratio divides by an endless machine on the same cross-section mesh with the same formulation. The coil is a plain ring that starts 0.25 mm above the stack and is as wide as half a slot. Rotor iron and magnets are as long as the stack. Laminations pass flux across the stack only through the 3 % insulation gaps. Above 1.8 T of polarisation the NO20 curve is extrapolated. Nothing here is measured.
