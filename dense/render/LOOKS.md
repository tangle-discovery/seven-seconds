# Looks: the numbers behind the photographs, for the page's shader

Written by `python dense/render/looks.py` from `materials.py`. Do not edit here.
1. Base is sRGB. With metal 1 it is the colour of the reflection, with metal 0 the colour of the body.
2. `turn`: marks run round the axis the part was turned about, elsewhere (flats, pockets) as arcs of a 10 mm end mill. `ground`: round on turned bodies, straight along the tooth on flanks. `line`: straight across a cut face.
3. Slope is how far the marks tilt the normal (0.05 = 3 degrees), across the marks. Do not use a height map: tilt the normal by slope x (noise of position / pitch).
4. Stretch the highlight across the marks (aniso), so a flat turned face shows the bow tie of two bright fans.
5. Break every edge by 0.1 to 0.25 mm in the normal and mix in the worn edge colour there.
6. Vary roughness by plus or minus 0.05 in patches of 3 mm. Never one flat value.
7. Black flags and long lamps make the metal: bright bands need dark bands beside them. Keep the room at a third of the lamps or less.
8. Grease and oil are clear and amber: transmission 0.92, dark where thick (absorbs to #efbc55, 0.9 per mm), rough 0.10.
9. Copper wire: red brown varnish patches (#7c341d) over the enamel, about half the area.
10. Cut faces have their own table: they are polished like a show model.

| key | base (sRGB) | metal | rough | aniso | marks, pitch mm | slope | grain @ mm | coat / its rough | worn edge |
|---|---|---|---|---|---|---|---|---|---|
| alu_anodised_black | #232223 | 0 | 0.33 | 0.72 | turn 0.16 | 0.035 | 0.05 @ 0.03 | 0 / 0.08 | #59595b 0.35 |
| alu_blasted | #bcbcbe | 1 | 0.52 | 0 | - 0 | 0 | 0.11 @ 0.07 | 0.25 / 0.45 | #d7d8d8 0.2 |
| alu_machined | #dfe0e1 | 1 | 0.38 | 0.5 | turn 0.2 | 0.05 | - | 0 / 0.08 | #f7f7f8 0.3 |
| alu_turned | #e7e8e9 | 1 | 0.2 | 0.7 | turn 0.12 | 0.045 | - | 0 / 0.08 | #f7f7f8 0.25 |
| braid_black | #272728 | 0 | 0.42 | 0 | braid 0.55 | 0.55 | - | 0 / 0.08 | - |
| brass | #ebce8e | 1 | 0.18 | 0.5 | turn 0.1 | 0.035 | - | 0 / 0.08 | - |
| cage_brass | #ebce8e | 1 | 0.22 | 0.4 | turn 0.1 | 0.035 | - | 0 / 0.08 | - |
| cage_polyamide | #cebf9b | 0 | 0.42 | 0 | - 0 | 0 | 0.03 @ 0.12 | 0 / 0.08 | - |
| carbon | #1f1f21 | 0.25 | 0.32 | 0 | twill 2 | 0.1 | - | 1 / 0.05 | - |
| cast_alu | #c4c4c6 | 1 | 0.46 | 0 | - 0 | 0 | 0.24 @ 0.3 | 0 / 0.08 | - |
| ceramic_grey | #898885 | 0 | 0.45 | 0 | - 0 | 0 | 0.04 @ 0.03 | 0 / 0.08 | - |
| ceramic_tan | #6e4629 | 0 | 0.42 | 0 | - 0 | 0 | 0.04 @ 0.03 | 0 / 0.08 | - |
| copper_bare | #f7bc9d | 1 | 0.22 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| copper_enamel | #da773f | 1 | 0.26 | 0 | - 0 | 0 | - | 1 / 0.07 | - |
| copper_tinned | #dad8d4 | 1 | 0.24 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| engraving | #adadae | 0 | 0.62 | 0 | - 0 | 0 | 0.1 @ 0.05 | 0 / 0.08 | - |
| felt | #6e6a62 | 0 | 0.95 | 0 | - 0 | 0 | 0.55 @ 0.12 | 0 / 0.08 | - |
| flex_kapton | #aa631d | 0 | 0.2 | 0 | - 0 | 0 | - | 0.4 / 0.08 | - |
| foam_grey | #3c3d3f | 0 | 0.9 | 0 | - 0 | 0 | 0.45 @ 0.35 | 0 / 0.08 | - |
| foil_gauge | #bf9559 | 0.15 | 0.24 | 0 | - 0 | 0 | - | 0.3 / 0.08 | - |
| glass_cord | #e7e5da | 0 | 0.5 | 0 | braid 0.45 | 0.45 | - | 0 / 0.08 | - |
| glass_fibre | #adad8b | 0 | 0.4 | 0 | weave 0.5 | 0.09 | - | 0 / 0.08 | - |
| glue | #598152 | 0 | 0.16 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| gold | #f9d795 | 1 | 0.2 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| grease | #efcb81 | 0 | 0.1 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| heatshrink | #1f1f21 | 0 | 0.3 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| hot_blue | #5d6c95 | 1 | 0.2 | 0.4 | turn 0.1 | 0.03 | - | 0 / 0.08 | #cbc8c4 0.3 |
| ic_black | #222223 | 0 | 0.5 | 0 | - 0 | 0 | 0.09 @ 0.035 | 0 / 0.08 | - |
| kapton | #e7a23f | 0 | 0.14 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| label_plate | #dfdfde | 0 | 0.33 | 0 | - 0 | 0 | 0.02 @ 0.05 | 0 / 0.08 | - |
| lamination | #9b9b9f | 1 | 0.33 | 0 | stack 0.2 | 0.3 | - | 0 / 0.08 | - |
| lamination_sheet | #a2a4a7 | 1 | 0.36 | 0.25 | ground 0.1 | 0.02 | - | 0 / 0.08 | - |
| lcp | #dad0b5 | 0 | 0.46 | 0 | - 0 | 0 | 0.05 @ 0.1 | 0 / 0.08 | - |
| magnet_nickel | #d1cbc1 | 1 | 0.1 | 0 | - 0 | 0 | 0.018 @ 0.05 | 0 / 0.08 | - |
| nomex | #dfd4b6 | 0 | 0.62 | 0 | - 0 | 0 | 0.1 @ 0.18 | 0 / 0.08 | - |
| oil_film | #f3dda6 | 0 | 0.04 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| paint_green | #275f45 | 0 | 0.28 | 0 | - 0 | 0 | - | 0.3 / 0.08 | - |
| paint_white | #dadad7 | 0 | 0.32 | 0 | - 0 | 0 | - | 0.2 / 0.08 | - |
| pcb_black | #191a1b | 0 | 0.3 | 0 | weave 0.45 | 0.012 | - | 0.3 / 0.12 | - |
| pcb_green | #124529 | 0 | 0.26 | 0 | weave 0.45 | 0.012 | - | 0.4 / 0.1 | - |
| peek | #b6a079 | 0 | 0.4 | 0 | turn 0.12 | 0.03 | - | 0 / 0.08 | - |
| plastic_black | #1f1f21 | 0 | 0.38 | 0 | - 0 | 0 | 0.07 @ 0.06 | 0 / 0.08 | - |
| plastic_shell | #d4d5d4 | 0 | 0.4 | 0 | - 0 | 0 | 0.05 @ 0.12 | 0 / 0.08 | - |
| plastic_white | #dddbd6 | 0 | 0.36 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| plastic_yellow | #e5a412 | 0 | 0.34 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| resin | #bf8145 | 0 | 0.12 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| rubber_black | #282a2d | 0 | 0.55 | 0 | - 0 | 0 | 0.05 @ 0.08 | 0 / 0.08 | - |
| rubber_grey | #6f7173 | 0 | 0.58 | 0 | - 0 | 0 | 0.05 @ 0.09 | 0 / 0.08 | - |
| silkscreen | #d4d3cb | 0 | 0.55 | 0 | - 0 | 0 | 0.05 @ 0.05 | 0 / 0.08 | - |
| solder | #d4d4d5 | 1 | 0.16 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| steel_black_oxide | #303031 | 0.55 | 0.3 | 0 | - 0 | 0 | 0.05 @ 0.04 | 0.25 / 0.22 | #6f6e6c 0.5 |
| steel_bright | #cbcbc9 | 1 | 0.07 | 0.2 | ground 0.03 | 0.006 | - | 0 / 0.08 | - |
| steel_gear | #aaa8a5 | 1 | 0.22 | 0.55 | ground 0.045 | 0.03 | - | 0 / 0.08 | #d4d3d0 0.45 |
| steel_ground | #c0c0be | 1 | 0.095 | 0.55 | ground 0.05 | 0.018 | - | 0 / 0.08 | #e1e1df 0.2 |
| steel_phosphated | #454547 | 0.5 | 0.52 | 0 | - 0 | 0 | 0.1 @ 0.05 | 0 / 0.08 | #7c7c7c 0.35 |
| steel_spring | #a2a09e | 1 | 0.2 | 0 | - 0 | 0 | 0.03 @ 0.05 | 0 / 0.08 | - |
| steel_stainless | #cbc9c6 | 1 | 0.21 | 0.4 | turn 0.09 | 0.03 | - | 0 / 0.08 | - |
| steel_turned | #bcbab7 | 1 | 0.22 | 0.65 | turn 0.1 | 0.045 | - | 0 / 0.08 | #dad8d7 0.3 |
| threadlock_blue | #1945a2 | 0 | 0.3 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| threadlock_green | #198b59 | 0 | 0.25 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| titanium | #aaa5a0 | 1 | 0.33 | 0.4 | turn 0.12 | 0.04 | - | 0 / 0.08 | #cbc8c4 0.2 |
| torque_stripe | #dd6519 | 0 | 0.3 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| viton_brown | #523424 | 0 | 0.42 | 0 | - 0 | 0 | 0.03 @ 0.1 | 0 / 0.08 | - |
| wire_black | #222223 | 0 | 0.46 | 0 | - 0 | 0 | 0.04 @ 0.1 | 0 / 0.08 | - |
| wire_blue | #194b95 | 0 | 0.32 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| wire_red | #802721 | 0 | 0.5 | 0 | - 0 | 0 | 0.05 @ 0.1 | 0 / 0.08 | - |
| wire_white | #dddbd7 | 0 | 0.32 | 0 | - 0 | 0 | - | 0 / 0.08 | - |
| wire_yellow | #ddb527 | 0 | 0.32 | 0 | - 0 | 0 | - | 0 / 0.08 | - |

## Cut faces

| key | base (sRGB) | metal | rough | aniso | marks, pitch mm | slope | grain @ mm | coat / its rough | worn edge |
|---|---|---|---|---|---|---|---|---|---|
| alu_machined | #ceccc9 | 1 | 0.27 | 0.6 | line 0.34 | 0.12 | - | 0 / 0.08 | - |
| cast_alu | #cdcecf | 1 | 0.33 | 0.5 | line 0.34 | 0.1 | - | 0 / 0.08 | - |
| steel_gear | #939598 | 1 | 0.24 | 0.4 | line 0.09 | 0.018 | - | 0 / 0.08 | - |
| steel_ground | #b1b3b6 | 1 | 0.2 | 0.4 | line 0.09 | 0.014 | - | 0 / 0.08 | - |
| steel_turned | #a4a6a9 | 1 | 0.26 | 0.4 | line 0.12 | 0.022 | - | 0 / 0.08 | - |
| magnet_nickel | #676563 | 1 | 0.46 | 0 | line 0.12 | 0.01 | 0.05 @ 0.04 | 0 / 0.08 | - |
| copper_enamel | #f1955b | 1 | 0.24 | 0 | line 0.1 | 0.015 | - | 0 / 0.07 | - |
| brass | #f1d795 | 1 | 0.24 | 0.35 | line 0.12 | 0.02 | - | 0 / 0.08 | - |
| lamination_sheet | #b1b1b3 | 1 | 0.32 | 0 | - 0 | 0 | - | 0 / 0.08 | - |

## How the pictures are lit (for whoever makes the next one, so that they match)

1. Take a light set from shots.py as it stands: STUDIO for the whole machine, INTO for anything cut open, WINDOW for the machine on paper. Places are in units of R, half the size of the thing, seen from the camera; for a close-up give `light=dict(INTO, at=<middle of the machine>, R=62)`, so that the lamps keep their true size and only the camera comes near. A lamp that shrinks with the picture makes metal look like a toy.
2. Metal is what it mirrors. One long narrow lamp along the barrel, a black cloth right beside it, a dim room (.20 to .30). One bright line with a sharp dark neighbour says metal; an even grey says plastic.
3. The highlight must run across the tool marks: Anisotropic Rotation .25 with the tangent along the marks. All pictures made before 06:41Z on 24 December had it along them and look flat; make them again and change nothing else.
4. Two colours of light: the main lamps nearly white, one weak lamp far right at (1, .74, .46), the rim lamps slightly blue. Steel stays cold, aluminium warm, black anodise does not go dead.
5. The two faces of a cut must differ in brightness, so the card that looks into the cut stands left of the lens, not at it. A cut wants f/36, a whole machine f/14 with the focus on the lettering.
6. Magnets are mirrors standing upright: they show what lies on the plate before them. A small lamp lying there makes them silver, but at power .16 two of them went white and at .107 a small patch stayed; the big picture has .085.
7. Cut metal is darker than you think: gear steel .30, ground steel .45, aluminium .65, with a thin bright line only where there is a hard skin or a plating. White cut faces look like plaster.
8. View AgX Medium High Contrast, exposure 0 to .6; look at the brightest 0.1 per cent: if a face larger than a rivet is above 243 of 255, take that one lamp down by a third, never the exposure.
9. Leave out what only makes sense in the leg (`bare=BARE`), hide the grease inside pins, keep planets on the edge of a cut whole (`keep=`). Give `prep.build` the angle (`bend=`) and it turns gears, rotor and wires in their true ratio; do not turn meshes yourself.
10. 24 samples at 760 px for a look, 48 at 2400 px for the last one; the denoiser gets colour and normal as well and does the rest. Look at a crop first: `--px 2400 --crop x0,x1,y0,y1`.
11. A long lens (200 mm) for anything with a rule in it: at 70 mm a rule before the 80 mm barrel reads 74.
