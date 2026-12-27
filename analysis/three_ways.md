# The governing numbers three ways

`python analysis/three_ways.py` writes this page from the saved solves. All computed. Gaps are against our own code.

| what | by hand | our code | second code | hand | second | what the second code is |
|---|---|---|---|---|---|---|
| motor constant at 20 C, small current, N·m/√W | 0.397 | 0.315 | 0.298 | +26 % | -6 % | NGSolve, 2-D, own mesh and steel curve |
| motor torque at the peak current, plain 2-D, N·m | 8.08 | 5.89 | 5.62 | +37 % | -5 % | NGSolve, 2-D |
| copper heat in the G1's walk, copper at 20 C, W | 3.68 | 3.97 | not worked | -7 % |  |  |
| copper above the room in that walk, K | 14.2 | 15.2 | not worked | -7 % |  | FEniCSx slice |
| seconds at 140 N·m, dead still, s | 4.08 | 7.84 | not worked | -48 % |  | FEniCSx slice, own mesh |
| root stress of the first sun, no load factors, MPa | 627 | 514 | 513 | +22 % | -0 % | NGSolve, own mesher, whole gears |
| root stress of the second sun, no load factors, MPa | 802 | 635 | 631 | +26 % | -1 % | NGSolve, own mesher, whole gears |
| housing, 1.5 times the peak torque, mean stress over the ligament at the slot end 0 deg, MPa | 191 | 115 | 115 | +66 % | +1 % | NGSolve, Netgen |
| housing, one foot landing on its edge, mean stress over the ligament at the slot end 180 deg, MPa | 144 | 86.5 | 86.6 | +67 % | +0 % | NGSolve, Netgen |

## Gaps over 10 %, and why

- **motor constant at 20 C, small current.** By hand no iron ever fills: the sum puts 2.74 T in the tooth and 2.00 T in the yoke, more than this sheet carries at any current we use, so the real field is smaller. (analysis/hand/hand.py, knee/em.py, analysis/second/check_final.py)
- **motor torque at the peak current, plain 2-D.** By hand the torque keeps rising with the current; the iron does not allow it. The factor between the two is the saturation the codes find (1.26 in copper heat). (analysis/second/final2d_check.json)
- **seconds at 140 N·m, dead still.** The hand sum lets no heat leave the copper. In the network the teeth, the yoke and the housing ring take some of it while the peak lasts. (analysis/thermal/results.json, slice.json)
- **root stress of the first sun, no load factors.** ISO 6336-3 is written for every gear of a kind and takes the cautious side of its notch and lever factors; the drawing's own outline is kinder. gear.py keeps the ISO figure, so the margin we print is the smaller one. (analysis/gear/tooth_fe.md)
- **root stress of the second sun, no load factors.** ISO 6336-3 is written for every gear of a kind and takes the cautious side of its notch and lever factors; the drawing's own outline is kinder. gear.py keeps the ISO figure, so the margin we print is the smaller one. (analysis/gear/tooth_fe.md)

## Not worked a third way

- copper heat in the G1's walk, copper at 20 C: no second code
- copper above the room in that walk: no second code
- seconds at 140 N·m, dead still: no second code
