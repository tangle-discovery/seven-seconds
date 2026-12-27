# Output bearing, cold to hot

Made by `python analysis/bearing/heat.py` from design/knee.json. computed. Each cell is 1 build in 100 low / median / 1 in 100 high, 20,000 builds drawn evenly inside the tolerances. Play is on the diameter, minus is preload. Seat minus is loose.

| fit (hub, seat) | C | hub on inner ring, um | outer ring in seat, um | play, um | free tilt each way, mrad | tilt at the hardest walking instant, mrad | static factor there |
|---|---|---|---|---|---|---|---|
| maker's proposal (g5, J6) | -10 | -35 / -25 / -15 | -4 / 10 / 24 | -7 / 4 / 14 | 0.00 / 0.07 / 0.25 | 0.12 / 0.34 / 0.55 | 2.39 |
| maker's proposal (g5, J6) | 25 | -16 / -6 / 4 | -27 / -13 / 1 | -0 / 7 / 15 | 0.00 / 0.13 / 0.27 | 0.25 / 0.42 / 0.57 | 2.36 |
| maker's proposal (g5, J6) | 50 | -2 / 8 / 18 | -44 / -30 / -16 | -11 / 1 / 13 | 0.00 / 0.02 / 0.24 | 0.10 / 0.29 / 0.54 | 2.40 |
| maker's proposal (g5, J6) | 80 | 14 / 24 / 34 | -64 / -50 / -36 | -24 / -12 / 1 | 0.00 / 0.00 / 0.01 | 0.09 / 0.10 / 0.27 | 1.77 |
| THK's advice (g5, H7) | -10 | -35 / -25 / -15 | -20 / -2 / 17 | -4 / 6 / 15 | 0.00 / 0.11 / 0.27 | 0.17 / 0.39 / 0.57 | 2.36 |
| THK's advice (g5, H7) | 25 | -16 / -6 / 4 | -44 / -25 / -6 | -0 / 7 / 15 | 0.00 / 0.13 / 0.27 | 0.25 / 0.42 / 0.57 | 2.36 |
| THK's advice (g5, H7) | 50 | -2 / 8 / 18 | -60 / -42 / -23 | -11 / 1 / 13 | 0.00 / 0.02 / 0.24 | 0.10 / 0.29 / 0.54 | 2.40 |
| THK's advice (g5, H7) | 80 | 14 / 24 / 34 | -80 / -62 / -43 | -24 / -12 / 1 | 0.00 / 0.00 / 0.01 | 0.09 / 0.10 / 0.27 | 1.77 |
| ours (f6, N6) | -10 | -56 / -43 / -31 | 23 / 37 / 51 | -17 / -7 / 4 | 0.00 / 0.00 / 0.07 | 0.10 / 0.12 / 0.34 | 2.26 |
| ours (f6, N6) | 25 | -36 / -24 / -12 | -0 / 14 / 28 | -8 / 2 / 13 | 0.00 / 0.04 / 0.23 | 0.11 / 0.31 / 0.53 | 2.42 |
| ours (f6, N6) | 50 | -23 / -11 / 1 | -17 / -3 / 11 | -2 / 7 / 15 | 0.00 / 0.13 / 0.27 | 0.22 / 0.41 / 0.57 | 2.36 |
| ours (f6, N6) | 80 | -6 / 6 / 18 | -37 / -23 / -9 | -11 / 3 / 14 | 0.00 / 0.05 / 0.26 | 0.10 / 0.32 / 0.56 | 2.37 |
| ours, tighter seat (f6, P6) | -10 | -56 / -43 / -31 | 35 / 49 / 63 | -22 / -11 / -1 | 0.00 / 0.00 / 0.00 | 0.09 / 0.10 / 0.24 | 1.90 |
| ours, tighter seat (f6, P6) | 25 | -36 / -24 / -12 | 12 / 26 / 40 | -13 / -2 / 8 | 0.00 / 0.00 / 0.15 | 0.10 / 0.21 / 0.43 | 2.57 |
| ours, tighter seat (f6, P6) | 50 | -23 / -11 / 1 | -5 / 9 / 23 | -7 / 4 / 14 | 0.00 / 0.07 / 0.26 | 0.13 / 0.34 / 0.55 | 2.38 |
| ours, tighter seat (f6, P6) | 80 | -6 / 6 / 18 | -25 / -11 / 3 | -11 / 3 / 14 | 0.00 / 0.05 / 0.26 | 0.10 / 0.32 / 0.56 | 2.38 |
| maker's, hub ground to each bearing (g5, J6) | -10 | -76 / -43 / -32 | -4 / 10 / 24 | -7 / 4 / 14 | 0.00 / 0.07 / 0.25 | 0.12 / 0.34 / 0.55 | 2.39 |
| maker's, hub ground to each bearing (g5, J6) | 25 | -57 / -24 / -13 | -27 / -13 / 1 | 0 / 8 / 15 | 0.00 / 0.14 / 0.27 | 0.26 / 0.42 / 0.57 | 2.36 |
| maker's, hub ground to each bearing (g5, J6) | 50 | -43 / -10 / 0 | -44 / -30 / -16 | 0 / 8 / 15 | 0.00 / 0.14 / 0.27 | 0.26 / 0.42 / 0.57 | 2.36 |
| maker's, hub ground to each bearing (g5, J6) | 80 | -27 / 6 / 17 | -64 / -50 / -36 | 0 / 2 / 4 | 0.00 / 0.04 / 0.07 | 0.26 / 0.31 / 0.35 | 2.76 |
| ours, hub ground to each bearing (f6, N6) | -10 | -76 / -43 / -32 | 23 / 37 / 51 | -17 / -7 / 4 | 0.00 / 0.00 / 0.07 | 0.10 / 0.12 / 0.34 | 2.26 |
| ours, hub ground to each bearing (f6, N6) | 25 | -57 / -24 / -13 | -0 / 14 / 28 | -8 / 2 / 13 | 0.00 / 0.04 / 0.23 | 0.11 / 0.31 / 0.53 | 2.42 |
| ours, hub ground to each bearing (f6, N6) | 50 | -43 / -10 / 0 | -17 / -3 / 11 | -2 / 7 / 15 | 0.00 / 0.13 / 0.27 | 0.22 / 0.41 / 0.57 | 2.36 |
| ours, hub ground to each bearing (f6, N6) | 80 | -27 / 6 / 17 | -37 / -23 / -9 | 0 / 2 / 4 | 0.00 / 0.04 / 0.07 | 0.26 / 0.31 / 0.35 | 2.76 |
| steel hub and steel seat (h5, H6) | -10 | -8 / 2 / 12 | -32 / -18 / -4 | -8 / 5 / 15 | 0.00 / 0.09 / 0.27 | 0.12 / 0.36 / 0.57 | 2.37 |
| steel hub and steel seat (h5, H6) | 25 | -10 / 0 / 10 | -29 / -16 / -2 | -6 / 6 / 15 | 0.00 / 0.10 / 0.27 | 0.14 / 0.38 / 0.57 | 2.36 |
| steel hub and steel seat (h5, H6) | 50 | -11 / -1 / 9 | -28 / -14 / -0 | -5 / 6 / 15 | 0.00 / 0.11 / 0.27 | 0.16 / 0.39 / 0.57 | 2.36 |
| steel hub and steel seat (h5, H6) | 80 | -12 / -2 / 7 | -26 / -12 / 2 | -4 / 7 / 15 | 0.00 / 0.12 / 0.27 | 0.18 / 0.40 / 0.57 | 2.36 |

One mrad of tilt is 0.42 mm sideways at the foot, 420 mm below the knee.

The roller model: 48 rollers of 2.0 mm, 1.20 mm effective length, chosen so that THK's static rating and THK's tilt at 10 Nm come out. The other four points of the tilt curve then agree within 0.2 %, and the dynamic rating, which was not used, comes out at 2391 N against 2430 N in the catalogue. THK's curve is a theoretical one, not a test.
A miss on the way: our first guess (72 rollers, 1.5 mm effective) was 1.7 times too stiff and made the static factor look three times better than the maker's formula.

K6, M6 and N6 limits were worked out by the ISO 286-1 rule, not read from a table. Bearing steel 12.5e-6 per K, 7075 23.4e-6. Hub, bearing and housing are taken at one temperature.
