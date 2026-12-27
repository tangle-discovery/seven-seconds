# What is not in this repository

## Never made

- A knee. A coil, a ring gear, a joint, a bearing test.
- A circuit diagram, a copper layout, a program for the drive.
- A calculated leg. Thigh, shin and foot are drawn so that the knee has something to carry. Their strength was not worked out.

## Left out

- The agents' conversations and working instructions, their diary, and the history of the team's own repository.
- `cad/out/parts/encoder_magnet_output.step`, a magnet of an older version that the knee no longer has.
- The older page: its sources, its first pictures, and `page/swap.py`, which put another machine into it. The page here is the newer one. So `remix.py` gives another machine everything but a page.
- Pictures of earlier states of the model, 14 of them.
- The rebuilt pieces of the detailed model. The programs in `dense/` make them again: `python dense/build.py`.
- Data sheets, papers, photographs, raw walking data and makers' STEP files. They are linked instead, see [`CREDITS.md`](CREDITS.md).

## Changed

No size, no sum and no result was touched.

- New: `README.md`, `CREDITS.md`, this file, `SIZES.csv`, `STEP-FILES.csv`, the licences, `page/LICENSE-meshoptimizer.md`.
- The team had put the drawings under the CERN licence and the texts under Creative Commons. Everything of ours is now MIT or Apache-2.0.
- `page/index.html` is the team's page. In its hidden table of numbers the name of the author of another design was replaced by "a published paper design". Four of its notes had words older than the files and got the newer ones: a metal stop gives the gears 400 N·m and not 350, and the rubber does not catch a free leg; eight screws and not ten close the joint; 1.60 and not 1.61 for the teeth of ring 2; 13.8 and not 13.7 degrees for the angle sensor. Everything else has the same bytes. The same name came out of the other files, and the case that was called after it is now called `rival_case`, also in the head of `analysis/search/designs.csv.gz`.
- `faults.md`: the column that said who should mend it is gone. Two faults (F52, F53), the list of files that are older than version 7 and the list about the pictures are new.
- `build.py` no longer writes a README, and `check.py` no longer asks for the team's diary.
- `dense/slot.py` made programs queue on one computer. It now lets everything through.
- `dense/render/HOW-REAL-ONES-LOOK.md` was called `LOOK.md`.
- Out of comments, notes and default folders came paths of the computer it was made on and remarks about who did what. Programs that wrote to such a folder now write to `build/`.
- Added after the last reading: a warning at the head of `analysis/assembly/order.md`, and today's figures for the metal stop.
- Commit names in some files (f943c7c, c7de829, e011a24) belong to the team's own repository, which is not public.
- One mail address was taken out of the notice of the font Old Standard. The notice is otherwise complete.

Files with such small changes:

`analysis/assembly/brake.py`, `analysis/assembly/order.md`, `analysis/assembly/order.py`, `analysis/assembly/plug.json`, `analysis/assembly/plug.py`, `analysis/buyable.json`, `analysis/cost/check.json`, `analysis/cost/check.py`, `analysis/edge/report.py`, `analysis/gear/outside.json`, `analysis/gear/outside.py`, `analysis/gear/ring2_note.md`, `analysis/gear/ring2_note.py`, `analysis/gear/ring_second.py`, `analysis/gear/rival_stepped.py`, `analysis/gear/tooth_fe.py`, `analysis/hand/hand.py`, `analysis/history/question-search.md`, `analysis/history/ratio-quarrel.md`, `analysis/search/README.md`, `analysis/search/candidates.json`, `analysis/search/columns.md`, `analysis/search/designs.csv.gz`, `analysis/search/freeze.json`, `analysis/search/freeze.py`, `analysis/search/sheet.csv`, `analysis/search/sheet.meta.json`, `analysis/second/README.md`, `analysis/second/readme_gen.py`, `analysis/structure/housing.py`, `analysis/structure/sleeve.py`, `analysis/thermal/build.py`, `analysis/thermal/check_outside.py`, `analysis/thermal/outside_check.csv`, `analysis/thermal/outside_check_blind.csv`, `analysis/thermal/results.json`, `analysis/thermal/rival_case.json`, `analysis/thermal/rival_case.py`, `analysis/thermal/slice.py`, `build.py`, `cad/drawings.py`, `cad/drawings/18_ring2.svg`, `cad/robot/build_robot.py`, `cad/robot/parts.py`, `check.py`, `dense/kit.py`, `dense/lay.py`, `dense/notes/gear.jsonl`, `dense/notes/motor.jsonl`, `dense/other/spec.json`, `dense/pack.py`, `dense/render/from_glb.py`, `dense/render/more_shots.py`, `dense/render/prep.py`, `dense/render/preview.py`, `dense/render/props.py`, `dense/slot.py`, `dense/sub/motor_housing.py`, `dense/sub/rotor.py`, `dense/sub/shin.py`, `dense/sub/stage_two.py`, `design/headline.json`, `design/spec.json`, `edge.md`, `faults.md`, `knee/actuator.py`, `knee/bearing.py`, `knee/compose_all.py`, `knee/headline.py`, `knee/thermal.py`, `page/data/thermal.json`, `page/index.html`, `page/package-lock.json`, `page/package.json`, `page/tools/first.py`, `page/tools/shot.py`, `page/tools/smoke.py`, `tolerances/stack.json`, `tolerances/stack.py`, `validation/README.md`, `validation/build_data.py`, `validation/evidence_others.json`, `validation/evidence_tq_g1.json`, `validation/motors.json`, `validation/readme_gen.py`.
