# What the crossed roller's bore buys

Made by `python analysis/bearing/bore.py`. Static factor by the maker's formula. Landing: one foot, 0.10 m drop, force through the knee from knee.motion.impact. Edge: 25 mm further out plus 7 % side force, assumed. Below 1 means the races dent.

| bearing | size, mm | g | change with the metal round it, g | wall left outside, mm | walk, at 15 mm | landing flat at 0 / 15 / 35 mm | landing on the edge at 0 / 15 / 35 mm | L10 at 15 mm, h | tilt at the walking moment, mrad |
|---|---|---|---|---|---|---|---|---|---|
| CRBT305A | 30x41x5 | 20.7 | -11 | 14.4 | 1.07 | 1.39 / 0.76 / 0.48 | 0.35 / 0.29 / 0.24 | 4088 | 0.85 |
| RAU3005 | 30x41x5 | 21 | -11 | 14.4 | 1.14 | 1.51 / 0.82 / 0.51 | 0.37 / 0.31 / 0.25 | 4809 | 0.83 |
| CRBT405A | 40x51x5 | 26.5 | -6 | 9.4 | 1.63 | 1.77 / 1.08 / 0.71 | 0.53 / 0.45 / 0.37 | 11090 | 0.43 |
| RAU4005 | 40x51x5 | 27 | -5 | 9.4 | 1.75 | 1.93 / 1.17 / 0.77 | 0.57 / 0.48 / 0.40 | 13340 | 0.41 |
| RAU5005 | 50x61x5 | 32 | +0 | 4.6 | 2.56 | 2.46 / 1.60 / 1.10 | 0.84 / 0.71 / 0.59 | 31984 | 0.23 |
| CRBT505A | 50x61x5 | 32.3 | +0 | 4.6 | 2.37 | 2.25 / 1.48 / 1.01 | 0.78 / 0.66 / 0.55 | 26685 | 0.24 |
| RAU6005 | 60x71x5 | 38 | +15 | 2.5 | 3.33 | 2.88 / 1.99 / 1.40 | 1.09 / 0.93 / 0.78 | 59166 | 0.15 |
| CRBS508 | 50x66x8 | 84 | +65 | 4.6 | 4.70 | 4.34 / 2.89 / 2.00 | 1.54 / 1.31 / 1.09 | 375468 | 0.20 |
