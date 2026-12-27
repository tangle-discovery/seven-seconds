# Tooth root stress, three ways

Made by `python analysis/gear/tooth_table.py`. 140 Nm at the output, one tooth pair carrying at the outer point of single contact, no load factors in any of the three, MPa. computed.

| gear | by hand, ISO 6336-3 | CalculiX | NGSolve | NGSolve against CalculiX | hand against CalculiX | last mesh step, CalculiX | last mesh step, NGSolve |
|---|---|---|---|---|---|---|---|
| stage1 sun | 627 | 514 | 513 | -0 % | +22 % | -0.0 % | -0.5 % |
| stage1 planet | 695 | 551 | 429 | -22 % | +26 % | -0.2 % | -0.1 % |
| stage1 ring | 479 | 466 | 454 | -3 % | +3 % | +0.1 % | +3.0 % |
| stage2 sun | 802 | 635 | 631 | -1 % | +26 % | -0.1 % | -0.7 % |
| stage2 planet | 862 | 673 | 498 | -26 % | +28 % | -0.0 % | -0.4 % |
| stage2 ring | 611 | 609 | 545 | -10 % | +0 % | -0.0 % | -5.3 % |

The two programs share nothing but the tooth outline: CalculiX has a sector of three teeth with a point load and the back held still, NGSolve the whole gear with a spread load.

Gaps over 10 %:

- **Planets, NGSolve far under CalculiX.** The support is the reason. CalculiX holds the bore still; in NGSolve the pin pushes it. With the bore held, NGSolve gives 554 MPa (stage1) and 660 MPa (stage2), within 2 % of CalculiX.
- **Hand above both on suns and planets, 22 to 28 %.** Probably its notch and lever factors, which are made for all gears of a kind and not for this outline. We did not take them apart, so this is an opinion. The hand figure is the cautious one, and gear.py uses it.
- **Rings.** The hand figure uses a form factor fitted to these runs (YFS_RING 3.65), so its agreement proves nothing. The usual one, made for a rack, would read about 40 % high.

What the tooth sum leaves out, and what we found there:

| part | what bends | stress swing per turn, MPa |
|---|---|---|
| planet, stage1, rim 1.70 mm | the rim on its pin, plus teeth both ways | 1346 |
| planet, stage1, rim 1.11 mm | the rim on its pin, plus teeth both ways | 2560 |
| planet, stage1, rim 2.30 mm | the rim on its pin, plus teeth both ways | 1167 |
| planet, stage2, rim 2.25 mm | the rim on its pin, plus teeth both ways | 1730 |
| planet, stage2, rim 1.46 mm | the rim on its pin, plus teeth both ways | 3286 |
| planet, stage2, rim 3.04 mm | the rim on its pin, plus teeth both ways | 1418 |
| ring 2, gripped by its housing | teeth | 765 |
| ring 2, guided, rim 2.1 mm, 63 um of air, 140 N·m | teeth and rim between planets | 1683 (2.20 times gripped at the same torque) |
| ring 2, guided, rim 2.1 mm, 63 um of air, 210 N·m | teeth and rim between planets | 2341 (2.04 times gripped at the same torque) |

The guided ring in a second code (FEniCSx on a Gmsh mesh, own contact loop), swing in MPa: gripped, 140 N·m, 719 thousand unknowns: 765; 63 um of air, 140 N·m, 275 thousand unknowns: 1620; 63 um of air, 210 N·m, 275 thousand unknowns: 2254; 63 um of air, 140 N·m, 179 thousand unknowns: 1895; 63 um of air, 140 N·m, 453 thousand unknowns: 1648; 63 um of air, 210 N·m, 179 thousand unknowns: 2528. The coarsest mesh, 179 thousand unknowns, reads 12 to 17 % above the finer ones and puts its peak on a tooth beside the planet where they show none; we take that for a mesh fault and do not count it.
knee/gear.py uses 1711 MPa before load factors at 140 N·m and the same loose, hot fit.

An earlier reference for the gripped ring, 1,346 MPa, came from one badly meshed tooth. It made the guided ring look 1.3 times worse than a gripped one where it is more than twice as bad (faults.md).

ISO 6336-3 gives a loose ring 1.46 at 1.4 mm, 1.17 at 1.8 mm and 1.00 from 2.1 mm up. We use our own larger figures.

# Flanks of the suns, two hand sums

| sun | ISO 6336-2 in gear.py, with load factors, MPa | Hertz at the inner point of single contact, same load factors, MPa | gap |
|---|---|---|---|
| stage1 | 1959 | 2082 | +6 % |
| stage2 | 1947 | 2068 | +6 % |

Where the gap comes from: ISO takes something off for the time two pairs share the load, the plain sum does not (stage1 9 %, stage2 11 %). The other way, gear.py uses 1.06 for the step from the pitch point to the inner point, and the true step here is 1.032 and 1.016. Together they predict +6 % and +6 %; the sums differ by +6 % and +6 %.
By the plain sum the lowest contact factor at 140 Nm is 1.15 and not 1.23.

# Why the first sun may carry it, and for how long

At 140 N·m the first sun's flank sees 1,959 MPa with every load factor in, 2,082 by the plainer sum, and 1,647 MPa as the nominal stress that gear tests are quoted in. ISO 6336-2 allows case hardened steel 1.6 times its endurance limit for up to 100,000 contacts, falling to 1.0 at 50 million; with the endurance limit we assume (1,500 MPa, less 8 % for oil and finish) the line is met at about 490,000 contacts, or 220,000 by the plainer sum. Tests stand behind it: on an FZG rig, case carburised 18CrNiMo7-6 pinions at a nominal 1,800 MPa, more than ours, pitted after 7.1 and 12.4 million load cycles (two heat treatments, one example of each; N. Blech and others, Forschung im Ingenieurwesen 2023, https://doi.org/10.1007/s10010-022-00608-9, open copy read by us). Those teeth were module 5 with 18 teeth or fewer, ours is module 0.5, so size, skin depth and oil film are not the same and no test of our size is on file.

After ten thousand squats at the full 140 N·m the first sun has used 11 % of that life. We expect it to be polished or grey and not pitted; grey staining is not computed. The flank is not the weak place: the same squats use 33 % of ring 2's tooth roots and 45 % of planet 2's. The first of them reaches the ISO line after about 22,000 full-torque squats. That line is drawn where one tooth in a hundred is expected to crack, and a cracked root ends the knee, unlike a pitted flank. The numbers are computed; the allowed stresses are assumed from ISO 6336-5 quality MQ, as remembered and not read from the standard.
