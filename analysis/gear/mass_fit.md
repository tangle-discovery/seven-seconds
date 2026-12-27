# Gear masses: model against drawing

Made by `python analysis/gear/mass_fit.py`. Drawing = volumes of the solids in cad/parts.py times density. Grease (2.4 g) is an estimate in both.

| part | model before | model now | drawing | now minus drawing |
|---|---|---|---|---|
| sun1 | 1.8 | 4.8 | 4.2 | +0.6 |
| planets1 | 7.2 | 8.8 | 8.5 | +0.3 |
| ring1 | 25.7 | 26.2 | 25.4 | +0.9 |
| carrier1 | 10.8 | 26.2 | 26.3 | -0.1 |
| sun2 | 10.1 | 10.2 | 10.6 | -0.4 |
| planets2 | 35.4 | 35.4 | 34.5 | +1.0 |
| ring2 | 37.7 | 43.7 | 42.7 | +1.0 |
| carrier2 | 36.4 | 49.4 | 46.5 | +2.9 |
| pins_bearings | 38.1 | 43.9 | 44.3 | -0.4 |
| grease_retainers | 4.5 | 4.5 | 4.3 | +0.2 |
| **all** | 208 | 253 | 247 | +6.0 |

What the 53 g were (208 g in the model against 261 g in the first drawing), now that both sides are split by part:

- about 20 g: the disc that holds ring 1 was drawn in steel. The designer has since made it a separate 7075 cup, so this part of the gap closed on the drawing's side.
- about 12 g: the model priced the first carrier in aluminium. It is drawn in steel.
- about 10 g: the seat of the crossed roller is one piece with the second carrier and was in nobody's model.
- about 7 g: the tail of sun 1 through the rotor bearings was missing (3 g since the tail was made thinner).
- about 5 g: washers and longer pins. Ring 2 and the planets were 2 g too heavy.

The formulas now follow the drawing's own rules, so they scale with the sizes; they were set on this one design and are checked on no other. Types that were not drawn (Wolfrom, cycloid) got the hub and the tail, nothing else.
Hub and tail are now counted here, so `output_flange` in knee/actuator.py should shrink to the drawing's loose flange (11.6 g in cad/out/masses.json).
