# Second code: independent magnetics check

I built this from the motor JSON alone. I have not opened the first team's solver, mesh or curves.
All numbers below are computed. Nothing here was measured on hardware, and no test of this motor is on file.

## The answer for the reference motor (24 slots, 28 poles, 18 mm stack)

| quantity | 2-D | with the 3-D end factor |
|---|---|---|
| back-EMF, peak phase V per rad/s (fundamental) | 0.08150 | 0.08090 |
| kT, Nm per peak phase A, at 10 A/mm2 | 0.1209 | 0.1190 |
| torque at 90 A/mm2 slot peak, magnets 20 C, Nm | 11.01 | 9.89 |
| torque at 90 A/mm2 slot peak, magnets 80 C, Nm | 10.23 | 9.19 |
| kM at 20 C, Nm per sqrt(W) | 0.389 | 0.383 |

**End-effect factor, the number a 2-D code cannot give.** At this stack (read off the table below, with a straight line in length) k3D is 0.993 at no load, 0.985 for torque at 10 A/mm2 (length lost at 12 mm applied here) and 0.898 for torque at peak current.

No load, flux linkage:

| magnet overhang each end | stack 8mm | stack 12mm | stack 16mm | stack 20mm |
|---|---|---|---|---|
| 0mm | 0.9832 | 0.9889 | 0.9917 | 0.9934 |
| 0.5mm | 1.0493 | 1.0333 | 1.0251 | 1.0201 |
| 1mm | 1.0934 | 1.0640 | 1.0485 | 1.0390 |

Peak current (90 A/mm2 over the slot), torque:

| magnet overhang each end | stack 8mm | stack 12mm | stack 16mm | stack 20mm |
|---|---|---|---|---|
| 0mm | 0.7930 | 0.8523 | 0.8879 | 0.9069 |
| 0.5mm | 0.8647 | 0.9054 | 0.9257 | 0.9379 |
| 1mm | 0.9188 | 0.9424 | 0.9543 | 0.9613 |

Peak current, d-axis flux linkage (this is the part that makes torque with q-axis current):

| magnet overhang each end | stack 8mm | stack 12mm | stack 16mm | stack 20mm |
|---|---|---|---|---|
| 0mm | 0.7712 | 0.8419 | 0.8790 | 0.9005 |
| 0.5mm | 0.8447 | 0.8925 | 0.9163 | 0.9307 |
| 1mm | 0.9009 | 0.9302 | 0.9449 | 0.9537 |

Peak current, whole flux linkage (d and q together, so it includes the end turns' own leakage):

| magnet overhang each end | stack 8mm | stack 12mm | stack 16mm | stack 20mm |
|---|---|---|---|---|
| 0mm | 1.0697 | 1.0477 | 1.0360 | 1.0293 |
| 0.5mm | 1.0681 | 1.0462 | 1.0354 | 1.0289 |
| 1mm | 1.0669 | 1.0456 | 1.0350 | 1.0286 |

Under load, 8 and 20 mm are solved for every overhang and 12 and 16 mm are read off the straight line between them, because the loss at the ends hardly depends on length. Test: 12 mm without overhang solved directly gives 0.9953 times the line in torque and 0.9987 times in d-axis linkage. All twelve no-load cases are solved directly. The torque lost to both ends together at peak current equals 1.86 mm of stack without overhang and 0.77 mm with 1 mm of overhang; at no load the figures are 0.13 and -0.78 mm (negative means a gain).

### End effect against saturation (no overhang)

| stack | slot peak A/mm2 | d-axis flux 3-D/2-D | torque 3-D/2-D | stack lost at the ends, mm |
|---|---|---|---|---|
| 8 mm | 0 | 0.983 | - | 0.13 |
| 8 mm | 45 | 0.806 | 0.809 | 1.52 |
| 8 mm | 90 | 0.771 | 0.793 | 1.66 |
| 12 mm | 0 | 0.989 | - | 0.13 |
| 12 mm | 10 | 0.977 | 0.977 | 0.28 |
| 12 mm | 20 | 0.938 | 0.938 | 0.74 |
| 12 mm | 45 | 0.863 | 0.866 | 1.61 |
| 12 mm | 90 | 0.842 | 0.852 | 1.77 |
| 14 mm | 0 | 0.990 | - | 0.13 |
| 14 mm | 45 | 0.881 | 0.884 | 1.63 |
| 14 mm | 90 | 0.863 | 0.871 | 1.81 |
| 18 mm | 0 | 0.993 | - | 0.13 |
| 18 mm | 45 | 0.906 | 0.908 | 1.66 |
| 18 mm | 90 | 0.891 | 0.897 | 1.85 |

The ends cost a fixed length of stack that grows with current. END-EFFECT.md has the mesh refinement (torque ratio moves by 0.0005 at most) and what it means for the first team's 2-D code.

**Demagnetisation is the weak point.** At 90 A/mm2 and 120 C, 3.2 % of the magnet falls below the knee (0.44 T). The lowest B along the magnetisation 0.1 mm inside the surface is 0.19 T. At 80 C it is 0.23 T against a knee of 0.09 T, with 0.0 % below. At 120 C against current:

| slot peak A/mm2 | phase peak A | lowest B, T | share below knee, % |
|---|---|---|---|
| 30 | 66 | 0.470 | 0.07 |
| 45 | 100 | 0.362 | 0.24 |
| 60 | 133 | 0.279 | 0.80 |
| 75 | 166 | 0.228 | 1.67 |
| 90 | 199 | 0.191 | 3.23 |

This is a linear-magnet result: it says where the magnet would start to lose strength, not how much torque is gone afterwards.

## What "90 A per mm2" means here

Peak ampere-turns divided by the whole slot area (44.25 mm2, both coil sides, from tooth tip to yoke). With fill 0.5 that is 180 A/mm2 peak in the copper, or 127 A/mm2 rms. If the first team means copper density, read their point off the curve in ref2d.json, which lists all three densities for every current.

| slot peak A/mm2 | copper rms A/mm2 | phase peak A | torque 20 C, Nm (2-D) | torque 80 C, Nm (2-D) |
|---|---|---|---|---|
| 10.0 | 14.1 | 22.1 | 2.674 | 2.528 |
| 20.0 | 28.3 | 44.2 | 5.029 | 4.740 |
| 30.0 | 42.4 | 66.4 | 6.843 | 6.419 |
| 45.0 | 63.6 | 99.6 | 8.544 | 7.980 |
| 60.0 | 84.9 | 132.7 | 9.579 | 8.930 |
| 75.0 | 106.1 | 165.9 | 10.347 | 9.636 |
| 90.0 | 127.3 | 199.1 | 10.986 | 10.231 |

## Other 2-D outputs

| quantity | value |
|---|---|
| gap field fundamental at mid-gap, no load | 1.190 T |
| EMF harmonics, % of the fundamental | 1: 100.0, 3: 13.504, 5: 0.561, 7: 0.145, 9: 1.464, 11: 0.535 |
| cogging, peak to peak | 5.4 mNm (Arkkio), 5.3 mNm (Maxwell) |
| torque ripple at 90 A/mm2, peak to peak | 0.32 Nm |
| tooth B, mean across the tooth: no load, peak | 1.30, 2.06 T |
| stator yoke B, mean: no load, peak | 1.25, 1.98 T |
| rotor iron B, 99th percentile: no load, peak | 2.14, 2.26 T |
| synchronous inductance per phase, d and q | 127.7, 120.5 uH, without end turns |
| phase resistance at 20 C | 64.41 mOhm |
| mean turn length | 51.66 mm |

## Method

- **2-D (solve2d.py).** NGSolve vector potential, cubic elements, curved edges, own Netgen mesh. One periodic or antiperiodic sector, found from the winding. Every rotor position gets a new mesh, so nothing slides. Damped Newton on the energy.
- **Torque, several ways.** Maxwell stress sampled on the mid-gap circle, Arkkio's volume form over the middle third of the gap, virtual work from the coenergy difference between two positions at fixed current, and torque from flux linkage. At one position under full current: 10.851, 10.851 and 10.844 Nm for the first three. Average over the sixth: 11.011 Nm by Arkkio, 11.008 Nm by flux linkage.
- **3-D (solve3d.py).** Magnetic scalar potential, quadratic prisms, half the stack length with free ends and 12 mm of air beyond. This is the opposite formulation to the 2-D code: one tends to overstate flux, the other to understate it. Coils are closed rings with end turns. Laminations conduct flux in plane by the NO20 curve and across the stack through the 3 % insulation gaps.
- **k3D** divides 3-D flux linkage by that of an endless machine solved on the same cross-section mesh with the same formulation, so most of the mesh error cancels. The rotor iron is as long as the magnets, overhang included. No-load cases use one rotor position. Load cases average three (1/6, 1/2 and 5/6 of the electrical sixth): d-axis linkage under load swings with position, and in 2-D three positions land within 0.8 % of an eight-position mean while two miss by 11 %. The steel state is iterated in B at the integration points; iterating in H overshoots in saturated teeth.
- **Resistance.** Copper 1.724e-8 ohm m at 20 C. Mean turn = 2 stacks + 2 tooth widths + pi times the mean half-slot width + 4 clearances of 0.25 mm.
- **kM** = kT at 10 A/mm2 divided by sqrt(1.5 R), copper loss only. Iron loss is not computed.
- **Assumed shape.** Magnets are arc segments with radial sides and constant thickness. Tooth tips are plain rectangles with sharp corners. Bore and outside are air.

## Material data and sources

- **NO20:** Tata Steel (Cogent) Hi-Lite NO20-1200, typical 50 Hz polarisation against peak field, 0.1 to 1.8 T. Sheet at https://e-magnetica.pl/database-em/01_Soft/Electrical_steels/Cogent_Tata_Steel_Surahammars_Brooks_AB_2015/Hi-Lite_NO20-1200.pdf . The site refused my direct download, so I took the table from a search engine's extract of that sheet. Cross-check: at 2500, 5000 and 10000 A/m it gives 1.52, 1.62 and 1.76 T; the same extract route gives 1.55, 1.64 and 1.76 T typical for the newer NO20-1200H sheet (https://www.tatasteeluk.com/sites/default/files/tata-steel-hi-lite-electrical-steel-no20-1200h-datasheet-en.pdf , which also failed to download). Above 1.8 T I extend with J = Js - a/H through the last two points, which gives Js = 1.96 T. **The teeth run at 2.0 T and more at peak, so peak torque depends on this extension; the trust section says by how much.**
- **1018 back iron:** FEMM 4.2 library, "1018 Steel" (https://github.com/cenit/FEMM , bin/matlib.dat), downloaded and read. 420 stainless is not in it. Set "back_iron": "416" in the JSON to use FEMM's 416 stainless curve as the nearest stand-in; I did not run that.
- **N48SH:** Arnold Magnetic Technologies sheet, rev 020821 (https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N48SH-151021.pdf), downloaded and read. Nominal Br 1.39 T, HcB 1039 kA/m (recoil 1.065), minimum HcJ 1512 kA/m, -0.12 and -0.57 % per C. The knee is set at 0.9 HcJ: I traced the sheet's own plotted curves and they have lost 2 % of J at 0.90 HcJ at 80 C and 0.91 HcJ at 120 C.

## Convergence, 2-D

One mesh, every element halved per level. Load case: 90 A/mm2, magnets 80 C, one rotor position. Error is against order 3, level 2. The order is taken from the last three levels; n/a means successive changes switched sign. Sharp corners cap the order, so cubic elements do not reach their textbook rate. The results use order 3 at h = 2 (its error is given above each table).

Torque, Nm. Observed order: order 1: 1.84, order 2: 1.92, order 3: 1.26. Production mesh error 0.028 %.

| order | level | unknowns | value | error % |
|---|---|---|---|---|
| 1 | 0 | 971 | 10.1026 | 0.014 |
| 1 | 1 | 3791 | 10.1587 | 0.570 |
| 1 | 2 | 14981 | 10.1160 | 0.147 |
| 1 | 3 | 59561 | 10.1041 | 0.029 |
| 2 | 0 | 3791 | 10.1094 | 0.081 |
| 2 | 1 | 14981 | 10.1032 | 0.020 |
| 2 | 2 | 59561 | 10.1016 | 0.004 |
| 3 | 0 | 8461 | 10.1052 | 0.039 |
| 3 | 1 | 33571 | 10.1024 | 0.012 |
| 3 | 2 | 133741 | 10.1012 | 0.000 |

Back-EMF, V per rad/s. Observed order: order 1: 0.87, order 2: 2.12, order 3: n/a. Production mesh error -0.066 %.

| order | level | unknowns | value | error % |
|---|---|---|---|---|
| 1 | 0 | 971 | 0.080773 | -1.161 |
| 1 | 1 | 3791 | 0.081248 | -0.580 |
| 1 | 2 | 14981 | 0.081512 | -0.256 |
| 1 | 3 | 59561 | 0.081656 | -0.080 |
| 2 | 0 | 3791 | 0.081418 | -0.372 |
| 2 | 1 | 14981 | 0.081668 | -0.066 |
| 2 | 2 | 59561 | 0.081725 | 0.004 |
| 3 | 0 | 8461 | 0.081629 | -0.114 |
| 3 | 1 | 33571 | 0.081726 | 0.005 |
| 3 | 2 | 133741 | 0.081722 | 0.000 |

Lowest magnet B 0.1 mm inside the surface, T. No clean order: the slopes come out as order 1: n/a, order 2: -0.00, order 3: -0.20, because the lowest point moves from place to place. Order 3 stays within about 2 % across all levels. Production mesh error -0.39 %.

| order | level | unknowns | value | error % |
|---|---|---|---|---|
| 1 | 0 | 971 | 0.1464 | -35.693 |
| 1 | 1 | 3791 | 0.1251 | -45.037 |
| 1 | 2 | 14981 | 0.1025 | -54.972 |
| 1 | 3 | 59561 | 0.1989 | -12.631 |
| 2 | 0 | 3791 | 0.1896 | -16.701 |
| 2 | 1 | 14981 | 0.2068 | -9.164 |
| 2 | 2 | 59561 | 0.2239 | -1.625 |
| 3 | 0 | 8461 | 0.2328 | 2.262 |
| 3 | 1 | 33571 | 0.2304 | 1.208 |
| 3 | 2 | 133741 | 0.2276 | 0.000 |

The absolute lowest B, on the corner itself, does not converge: the field of a sharp magnet corner has no finite limit. Values per level at order 3: 0.159, 0.104, 0.070 T. Use the inset value or the share below the knee.

## Sensitivity, 3-D (12 mm stack, no overhang, one rotor position)

| changed | k3D no load | k3D peak torque | k3D peak d-axis | unknowns | layers in half length |
|---|---|---|---|---|---|
| base | 0.9889 | 0.8523 | 0.8255 | 108199 | 14 |
| finer cross-section (h 2) | 0.9889 | 0.8522 | 0.8262 | 153613 | 14 |
| finer along the stack (q 0.6) | 0.9889 | 0.8523 | 0.8255 | 138047 | 18 |
| end air 20 mm, not 12 | 0.9889 | 0.8522 | 0.8205 | 130585 | 17 |
| steel tolerance 5e-4, linear 1e-4 | 0.9889 | 0.8523 | 0.8254 | 108199 | 14 |
| magnets at 80 C | 0.9873 | 0.8522 | 0.8216 | 108199 | 14 |

Largest move from a modelling choice: 0.0000 at no load, 0.0001 for peak torque, 0.005 for peak d-axis linkage (the air box). The endless limit of the 3-D code agrees with solve2d.py to 1.13 % in back-EMF and -0.09 % in torque (this includes comparing one and three rotor positions with an average over twelve).

## What I trust, and what I do not

**Trust**
- 2-D torque and back-EMF for the stated geometry and curves. Three torque methods agree to 0.1 % at one position, two field formulations (vector and scalar potential) agree at peak load, and the mesh error in both is below 0.1 %.
- The end factors as ratios. The table above shows how far each modelling choice moves them.
- The code beyond this one motor: a quarter sector and the whole machine give the same torque (6.8344 and 6.8349 Nm at 30 A/mm2), and a made-up 9-slot 10-pole out-runner gives 3.828 Nm by both stress methods and 3.824 Nm by virtual work.

**Trust less**
- Torque above about 35 A/mm2 slot peak. The teeth pass 1.8 T there, beyond the last NO20 point on file. I moved the assumed saturation from 1.96 T to 1.92 and 2.00 T: torque at 90 A/mm2 moved by -1.1 and +1.0 %. Cutting damage at tooth edges is not modelled.
- The lowest magnet B: good to about 2 %, not better, and it shows no clean order of convergence.
- k3D at peak load. It depends on current and on the coil's end shape. I assumed a plain ring that starts 0.25 mm above the stack. Use the factor for the current in question, not the peak one everywhere: see "End effect against saturation".
- No-load linkage in 3-D as an absolute number: at the mesh used, the 3-D code's endless limit reads high by the percentage given above. The ratio cancels most of this.
- Cogging (about 5 mNm). It is at the level where magnet and slot tolerances rule in a real motor, and every position has a fresh mesh, which adds noise; the two methods differ by up to 0.7 mNm at a single position.
- The share of magnet below the knee at 120 C. It rests on the sheet's minimum HcJ, a sharp-cornered magnet and a linear recoil line. A real corner radius would lower it.

**Not covered**
- Iron loss, magnet eddy loss, AC copper loss, heat, and irreversible loss of magnet strength after the knee is passed. In 3-D I did not compute the magnet's lowest B at its ends.
- 420 stainless back iron: no curve on file.
- Any comparison with a measured motor: not on file.

## Run it

```
python -m venv v && v/bin/pip install ngsolve numpy scipy
python solve2d.py motor.json --iq 100 --id 0 --magnet_C 20 --positions 12 --out out.json    # full report; add --quick for that point only
python converge2d.py motor.json conv2d.json
python solve3d.py motor.json --stacks 8 12 16 20 --overhang 0 0.5 1 --out k3d.json
python check3d.py motor.json check3d.json 12
python endload.py motor.json endload.json --stacks 8 12 18 && python endload.py motor.json endload_14mm.json --stacks 14
python endload.py motor.json endload_refined.json --refine 12 && python endload.py motor.json endload_low.json --stacks 12 --J 0 10 20
python check_steel.py motor.json check_steel.json
python endeffect_gen.py
python collect.py ref2d.json conv2d.json k3d.json check3d.json result.json && python readme_gen.py
```

Without --iq the point is 90 A/mm2 over the slot. "type": "out" runs an out-runner: stator_od_mm is then the gap side and rotor_id_mm the magnet face.
