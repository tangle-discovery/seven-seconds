# Seven seconds: a knee for a robot

![A round metal can cut open. Copper coils and stacked iron sheets stand at the rim, a ring of magnets inside them, and in the middle two layers of small steel gears. A red, a black, a white and a blue wire run down through the centre](renders/cutaway.png)

This is the knee of a walking robot: a motor, two sets of gears, a bearing and the electronics that drive it, in one can 80 mm wide and 59 mm long. On paper it weighs 751 g, as much as the wine in a bottle, and it can push with 140 N·m, the pull of a 14 kg weight at the end of a bar one metre long. It can do that for seven seconds. Then the copper in its coils has gone from 40 to 140 °C and it has to let go.

**Use it in your browser: https://disco.tangle.tools/posts/b39b5019c7c8788cbbd4ee1153123521**

**Calculated, never built or tested. No engineer has reviewed it.** A team of AI agents made it, working for a person, in one night, 23 to 24 December 2026. Every number is computed, published by somebody else, or assumed, and says which.

**Open [`page/index.html`](page/index.html)**: one file, no network. Download it first, GitHub shows only its text. The knee walks in its leg. Cut it, pull it apart in the order it is built, load its shoulders until it gives up, or watch the current, the heat and the force. Behind [`parts.csv`](parts.csv) and [`cad/out/parts/`](cad/out/parts/) lies every part, ready to be measured, changed or argued with.

The page was slow at first: on a quick computer it could get stuck in its mode for slow ones and finish 2 pictures a second. Since 27 December it keeps pace with the screen; [`page/repair_speed.py`](page/repair_speed.py) is that change. No shape and no number moved.

| ![The closed knee standing on its own drawing, with a steel rule in front that shows 80 mm](renders/size.png) | ![A robot's leg standing on a workshop floor: the knee at the top, a white shin with a black push rod beside it, and a flat foot](renders/leg.png) |
|---|---|
| Closed, on its own drawing | In its leg. Only the knee is calculated in full. The leg is drawn around it |
| ![The parts of the knee laid out in a line, from the cover and the board to the coils, the gears and the output flange](renders/exploded.png) | ![A planet gear standing upright in the machine, with a ring of small steel needles round its hollow pin](renders/close_gears.png) |
| Pulled apart | A planet gear of the second set, on its needles |

All of these are computer pictures. `renders/film.mp4` is twenty seconds of the knee turning, cut open. The serial number, the dates and the letters on the chips are made up.

## Start here

| You want to | Open |
|---|---|
| look at it | `page/index.html` |
| turn the whole thing in a CAD program | [`cad/out/knee.step`](cad/out/knee.step) (6.8 MB), or one of the eight groups in `cad/out/step/` |
| **take one part out** | [`cad/out/parts/`](cad/out/parts/): 83 STEP files, one for each kind of part, listed in [`STEP-FILES.csv`](STEP-FILES.csv) |
| see it dimensioned | [`cad/drawings/`](cad/drawings/): 28 sheets, one part each. Sheet 1 is the [section of the whole machine](cad/drawings/01_assembly.svg) |
| **have a part made** | [`analysis/assembly/order.md`](analysis/assembly/order.md): what to send to which workshop, what they will ask, and the answers. And the table below |
| know every part: material, weight, price, what holds it, why it exists | [`parts.csv`](parts.csv) |
| know every size | [`SIZES.csv`](SIZES.csv), and `design/knee.json` with `design/spec.json`, the numbers the whole machine is made from |
| put it together | `build.json`: 48 steps in order, with tools, forces and waiting times |
| **make a different one** | [How to change it](#how-to-change-it) |
| know what is wrong with it | [below](#what-is-wrong-with-it), and all of it in [`faults.md`](faults.md) |
| know why each part is the way it is | `dense/notes/`: 172 short notes, 103 of them with a source |

## What came out

| | | |
|---|---|---|
| Hardest push | 140 N·m | chosen as the goal |
| Weight | 751 g | from the solids, with every screw, the drive board, resin and grease. Weighed again piece by piece, taking the heavier answer each time: 761 g |
| Hardest push for each kilogram | 186 N·m | 169 if our weight is as wrong as it is for a knee that exists: we make the Unitree G1's knee 909 g, a scale about 1,000 |
| How long, standing dead still | 7.0 s | from the 40 °C it has after walking, until the hottest copper is at 140 °C |
| The same, less kindly | 4.2 to 6.2 s | 6.2 if the motor gives 7 % less than we think, 4.9 if the winder gets less copper in, 4.2 if the resin only coats the wires |
| The same, while it moves slowly | 12.5 s | the heat is shared by all three phases |
| For ever, standing still | 38.7 N·m | in air of 25 °C. That is 51.5 N·m for each kilogram |
| How often at full push | about 22,000 times | until one in a hundred of the weakest teeth is expected to crack |
| Copper after two hours of walking | 40 °C | 78 °C on bent knees |
| Price of one | about 26,000 dollars | our own estimate, 2,100 each for a hundred. No shop has been asked |

**What it taught us**

- **Standing still is the hard part.** Walking barely warms it. When the knee stops under load, the current stops too, in one of the three phases, and that one makes two thirds of the heat.
- **The seconds are cheap.** We computed 2,100 motors with every length, gear and tooth count that fits, and took the lightest knee for each hold time. One that holds for 20 seconds weighs only 116 g more than one that holds for two. Gears, housing and screws make up most of the weight, not the copper ([`edge.md`](edge.md), worked out before the resin was drawn).
- **We bet first, and lost half the bets.** Nine guesses were written down before the search ran. Four came true, four were wrong and one was half right.

## Parts to be made

Every STEP file in `cad/out/parts/` was opened and measured, see [below](#what-a-second-reader-worked-out-again). All made parts are exact solids. The chips on the board are plain blocks that only keep the room free, screws have no thread, and a coil is one lump and not 14 turns of wire: buy or wind those by the numbers in `parts.csv`. "Nothing known" in the last column means that we found no obstacle. No shop has looked at any of these.

| Part | STEP file, in `cad/out/parts/` | Material | Drawing, in `cad/drawings/` | What stops a workshop today |
|---|---|---|---|---|
| Motor housing | `motor_housing.step` | aluminium 6082-T6 | 03, fits given | **the sheet shows ten joint screws, the STEP file eight.** Bore it only when the wound ring has been measured |
| Gear housing | `gear_housing.step` | aluminium 7075-T6 | 19, fits given | the same ten and eight screws |
| Rear cover | `rear_cover.step` | aluminium 6082-T6 | 27 | nothing known |
| Rotor cup | `rotor_cup.step` | steel C15 | 04, fits given | nothing known |
| Cup of ring 1 | `ring1_cup.step` | aluminium 7075-T6 | 09, fits given | nothing known |
| Second carrier | `carrier2.step` | aluminium 7075-T6 | 20, fits given | nothing known. The dowel holes are reamed together with the flange |
| Output flange | `output_flange.step` | aluminium 7075-T6 | 21, fits given | the same |
| Bearing keeper | `bearing_keeper.step` | aluminium 7075-T6 | 22 | nothing known |
| Tube for the wires | `wire_tube.step` | aluminium 6082-T6 | 23, fit given | nothing known |
| Tube guide, grease shield | `tube_guide.step`, `grease_shield.step` | PEEK | 25, 10, fits given | nothing known |
| Thrust ring, seal | `thrust_ring.step`, `output_seal.step` | PEEK, PTFE with graphite | none | no sheet, no tolerance |
| Angle disc | `encoder_target.step` | board material with copper, aluminium hub | 24 | the sheet and the parts list still have an older disc, all of aluminium |
| Sun 1, planet 1 | `sun1.step`, `planet1.step` | steel 18CrNiMo7-6, hardened, ground | 05, 11 | **tooth thickness: see below the table** |
| Sun 2, planet 2 | `sun2.step`, `planet2.step` | the same | 17, 13 | the same, and the shop must say what hard skin it can hold on teeth this small |
| Ring 1 | `ring1.step` | steel 31CrMoV9, nitrided | 08 | tooth thickness |
| **Ring 2** | `ring2.step` | steel 18CrNiMo7-6, hardened | 18, and [a letter to the shop](analysis/gear/ring2_note.md) | **no shop has said it can make it.** It holds 112 of the 140 N·m. The sheet leaves out the undercut of its teeth and gives two depths of hard skin |
| First carrier, two plates | `carrier1_front.step`, `carrier1_rear.step` | steel 18CrNiMo7-6, hardened | 15, 16 | nothing known. Three laser welds join them |
| Gear pins | `pin1.step`, `pin2.step` | bearing steel | 12, 14, fits given | **needles: see below the table** |
| Thrust washers | `washer1.step`, `washer2.step` | bearing steel | none | no tolerance |
| Shim under the flange | `flange_shim.step` | spring steel foil | 28 | picked by measuring, when the bearing is in |
| Iron of one tooth, 24 needed | `stator_core.step` | iron sheet NO20, 0.2 mm, glued | 06, fit given | nothing known. The shop cuts from the outline |
| Insulation of one tooth | `stator_insulation.step` | plastic caps, Nomex paper | 07 | nothing known |
| Magnet, 28 needed | `magnet.step` | N48SH | none, sizes in the ordering sheet | thickness tolerance is our wish, no maker has agreed |
| Coil, 24 needed | `coil.step`, outline only | copper wire 0.511 mm, three side by side, 14 turns | none | **nobody has wound one.** Wind a single tooth before you order anything else |
| Drive board | `board.step`, no copper on it | six layers | 26, places of the parts only | **there is no circuit and no copper layout.** An electronics engineer has to draw it |
| Tool to lower the rotor in | `analysis/assembly/tool.step` | plates and rods | none | no sheet. Do not try it by hand: the magnets pull with up to 274 N |

**Two things to settle before you order gears.** We found both while packing this folder, and the team had not seen them.

- **The teeth are drawn thinner than the ordering sheet asks.** The STEP files and the drawings take 0.02 mm off each side of every tooth. The ordering sheet takes off about 0.006. The knee's play of 5.8 arc minutes, which this page and the sums use, belongs to the ordering sheet. Cut from the STEP files it would be about 18.7.
- **The needles do not fit.** The planets are drawn for needles 2.0 mm thick. The parts list and the ordering sheet buy 1.5 mm. With those every planet would hang loose by a millimetre and its teeth would sit out of place.

## Sizes

The ones that matter most. All of them are in [`SIZES.csv`](SIZES.csv).

| | |
|---|--:|
| Outside, across x long | 80 x 59 mm |
| Weight | 751 g |
| Coils and iron teeth | 24 |
| Magnets | 28 |
| Air between magnets and iron | 0.40 mm |
| Length of the iron | 15.55 mm |
| First gears: sun, 3 planets, ring | 19, 30, 80 teeth, module 0.5 |
| Second gears: sun, 3 planets, ring | 26, 38, 103 teeth, module 0.6 |
| The motor turns, for one turn of the knee | 25.85 times |
| Output bearing, crossed rollers | 50 x 61 x 5 mm |
| Hole through the middle for the ankle's wires | 5 mm |
| Battery, current in a phase at the hardest push | 48 V, 85 A |

## What is calculated, and what is assumed

**Calculated:** the magnetic field with the iron filling up; heat through a walk, a squat and a hold; tooth roots and flanks, planets, pins and bearings; the surge when a braking knee loses its battery; play and fits, cold and hot; the weight, part by part, from the solids; whether parts touch, 30,381 pairs of them.

**Compared with others' numbers:** the motor sums were tried on 24 motors somebody else made ([`validation/`](validation/README.md)). For the eight of one maker we gave 13 % too much torque at full current. After a loss at the ends of the iron was added, 7 %. Our error bars are too narrow: only 29 of 129 checked numbers fell inside the range we had given. A second field program gives 3.3 % less torque than ours, and the seven seconds use that lower figure.

**Assumed:**

- The robot weighs 45 kg and is 1.45 m tall. The hardest landing is one and a half times the hardest push, 210 N·m.
- Copper fills 44.5 % of each slot, with a filled resin around it and no air.
- The thigh is an aluminium tube of 60 x 40 mm with a 2 mm wall and takes heat away. Air is 25 °C.
- The strength of the gear steel comes from standards and tables, not from a test of this steel.
- Every price and every working hour.

## What is wrong with it

The whole list, with numbers and what would settle each point, is [`faults.md`](faults.md): 26 open, 27 closed on paper. The worst:

1. **One gear may be impossible to buy.** Ring 2 holds 112 of the 140 N·m. It is a thin steel ring with 103 tiny teeth inside, and they must be finished after it is hardened. No shop has been asked. The ring one can surely buy makes this a knee for 83 N·m.
2. **The electronics are a picture.** The parts are chosen and placed, but there is no circuit. Nothing turns until somebody draws it.
3. **A knee that loses its battery while braking can kill its own switches.** The voltage climbs past the 80 V they stand. The cure is worked out on paper, has three microseconds to act and has never been tried.
4. **At high speed it holds nothing for long.** With the motor at 3,000 turns a minute its iron makes too much heat. The rival design below says 8.7 N·m there. Ours says none.
5. **140 N·m wears it out**, after about 22,000 pushes. It is a peak, not a working load.
6. **A bare metal end stop breaks it.** 400 to 490 N·m when the leg swings into it at 8 rad/s, and the teeth are sized for 210. Rubber stops are drawn in the leg. They hold a motor that leans on them. They do not catch a free leg: it brings 7.9 J and the rubber takes 2 to 4. The motor has to brake first ([sums](analysis/structure/stop.json)).
7. **A hard landing on the edge of the foot dents the output bearing.** It has 0.71 of the strength it needs.
8. **Plugging it into a live battery can kill it.** The voltage swings up to 142 V in the worst case.
9. **The needles do not fit and the teeth are drawn too thin**, as said under the parts.
10. **The sheets lag behind the solids** (1, 3, 18, 19 and 24), and the study of the seconds and some of the historical sums are older than the last design. `faults.md` ends with the list of files that are behind.

There is no seal test, no life test and no control program.

## The other knee

The same question was given out twice. The other answer is public too: [**skin-of-its-teeth**](https://github.com/tangle-discovery/skin-of-its-teeth), a sister with other gears and another motor. Neither is a version of the other.

| | This knee | [skin-of-its-teeth](https://github.com/tangle-discovery/skin-of-its-teeth) | Better at it |
|---|---|---|---|
| Hardest push | 140 N·m | 140 N·m | the same |
| Size | 80 x 59 mm | 80 x 56 mm | the other, by 3 mm |
| Weight | 751 g, with drive board and wires | 997 g, without a motor drive | this one. Part of it is a smaller job: see the next two rows |
| Made for a robot of | 45 kg | 60 kg | |
| Hardest landing the teeth take | 210 N·m | 290 N·m | the other |
| Holds the hardest push for | 7 s, to 140 °C | 14 s, to 155 °C | the other |
| Metal end stop | 400 to 490 N·m at 8 rad/s, breaks it | 577 N·m at 9.5 rad/s, breaks it | neither |
| Slack at the knee | 5.8 arc minutes or 18.7, see the teeth above | 12.6 | open |
| Motor | 24 coils, 28 plain magnets, ordinary iron sheet | 36 coils, 34 magnets in a special pattern, cobalt iron | this one is easier to buy |
| Gears | 3 and 3 planets, 25.85 to 1 | 3 and 5 planets, 22.67 to 1 | this one has fewer gears, but its ring 2 has no shop |
| How the motor sums were checked | 24 motors, 7 % off at full current after a correction | 21 motors, and the errors taken off the headline | the other is more careful |
| Main results run again by a second reader | the sums listed below, by hand | the programs themselves | the other |
| Files for a workshop | 83 STEP files, 28 sheets, an ordering sheet for each shop | 41 STEP files, nine sheets | this one |
| Pictures and film | every screw and wire | plainer | this one |

If you want to have parts made, start here. If you want a knee that forgives more, start there.

**Other people's knees.** A [design published on 22 December 2026](https://grantgao.net/g1-actuator/) gives 131 N·m for each kilogram, as [an article about it](https://agientry.com/en/articles/grant-gao-autonomous-knee-actuator) prints. Its author writes that the sums have not been tried on hardware yet. The knee of the Unitree G1, which walks, gives about 120. Ours says 186. Until one is built, doubt it.

## How to change it

```
./build.sh                                                      # everything again, from design/spec.json and design/knee.json
./check.sh                                                      # works the main numbers out again
python remix.py --name elbow --torque 90 --od 70 --length 60    # another machine
```

Change `--torque` first, then `--od`. `python remix.py --help` lists every dial, `--plan` shows the choices without building. A new machine gets its own folder in `machines/` with STEP files, parts list, price, building steps and a list of checks. If it cannot work, the program says which number to move. Some screws and pins do not follow yet (fault F26), and a new machine gets no page.

By hand: change a number in `design/knee.json` and run `python build.py --quick`. Every size in the CAD follows from that file and `design/spec.json`. One part lives in one function in `cad/parts.py`.

You need Python 3.12 or newer. The first run makes `.venv` and installs `requirements.txt`. The page needs Node, and first `python dense/build.py`, which draws every piece again, and `python dense/pack.py`. Two programs also need FEniCSx, the pictures need Blender.

**We did not run these programs again after packing this folder.** `./check.sh` will complain about one washer of 0.04 g that is in the drawing and not in the parts list.

**To go on from here:** ask two gear shops about ring 2. Wind one tooth. Settle the needles and the teeth. Draw the circuit. Each of the four could change the machine.

## What a second reader worked out again

While this folder was packed, an agent that had not worked on the knee checked it by its own means:

- **All 94 STEP files of the team** were opened with Open CASCADE. Each one holds the part it is named after, and every solid is closed. One was a magnet of an older version and is not here, so 93 are left.
- **The weight.** Volume of the STEP file times density gives the listed weight of the 29 heavier parts within 0.3 % (1.5 % for the plastic shield). The bearings come out up to 5 % off, because the list uses the maker's weight. The parts list adds up to 751.3 g.
- **The drawings.** The outer sizes on the sheets agree with the STEP files, except on the sheet of the angle disc.
- **The gears.** 25.85 to 1 is right, three planets fit evenly in both sets, and the motor must give 5.7 N·m.
- **The seven seconds.** The page's simple heat model, worked again in small steps, gives 6.6 s with the lower field figure where the full model says 7.0, and 7.3 where it says 7.8.
- **The teeth and the needles.** Measuring the STEP files turned up the two faults under the parts table.

A third reader, an agent too, had neither worked on the knee nor packed the folder. It read the folder before it went out and worked these out again from the files, with sums of its own:

- **Weight:** 18 heavy parts, from the triangles of `cad/out/knee.glb` times density, are within 0.4 % of the list. The list adds up to 751.3 g.
- **Gears:** 25.85 to 1. The distance between the shafts, 12.5 and 19.5 mm, comes out the same from the sun and from the ring. The motor has to give 5.70 N·m, ring 2 holds 111.8.
- **Play:** 18.9 arc minutes as drawn, 5.7 as ordered. The spans over the teeth agree with sheets 5, 11 and 13, and with the ordering sheet.
- **Needles:** 13 and 23 of them fill the ring at 2.0 mm. At 1.5 mm each planet is loose by one millimetre.
- **The metal stop:** 401 N·m by hand, 500 in a small simulation of its own. The files say 401 and 493.
- **The rubber stop:** 2.05 J at half its height, and 7.9 J in a free leg.
- **Counted:** 26 open and 27 closed faults, 172 notes of which 103 name a source, 48 building steps, 93 STEP files, 28 sheets.

**Nobody has checked** the magnetic field, the strength of the gears, the heat model with all its parts, the surge, the prices, or anything on a bench. The programs were read in part and not run.

## What is ours, and what is not

Everything of ours is free under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), as you prefer: solids, drawings, programs, texts and pictures. [`CREDITS.md`](CREDITS.md) lists what comes from others. [`NOT-INCLUDED.md`](NOT-INCLUDED.md) says what is missing and what was changed for this folder. `CHECKSUMS.sha256` has a checksum for every file.
