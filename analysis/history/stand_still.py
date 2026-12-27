"""Holding a load dead still puts the heat in one of three windings. How far must the knee rock to share it, and is that swing good or bad for the output bearing?
Heat of a phase goes with cos^2 of the electrical angle. Rocking by +-a about a centre c leaves the hottest phase (1 + J0(2a) cos 2c) / 3 of the total (motion's formula, checked here by plain averaging)."""
from common import *
import numpy as np
d, s = design(), spec(); p, N = d["motor"]["poles"] / 2, d["gear"]["ratio"]; st = json.loads((pathlib.Path(__file__).parent / "standing_bearing.json").read_text())
wt = np.linspace(0, 2 * math.pi, 4001)[:-1]; centres = np.linspace(0, math.pi, 91)
def hottest(a): return max(float(np.mean(np.cos(c + k * 2 * math.pi / 3 + a * np.sin(wt)) ** 2) / 1.5) for c in centres for k in range(3))
def knee_deg(a): return math.degrees(a / p / N)
J0 = lambda x: float(np.mean(np.cos(x * np.sin(wt)))); zeros = []; x = 0.5
while len(zeros) < 2:
    if J0(x) * J0(x + .01) < 0:
        lo, hi = x, x + .01
        for _ in range(40): m = (lo + hi) / 2; lo, hi = (m, hi) if J0(lo) * J0(m) > 0 else (lo, m)
        zeros.append(lo / 2)
    x += .01
w2, w1 = (c["knee_swing_for_one_contact_width_deg"] for c in st["cases"])
rows = [dict(rock_plus_minus_deg_of_knee=round(knee_deg(a), 3), hottest_phase_share_of_heat=round(hottest(a), 3), bearing_roller_rolls_contact_widths=dict(two_legs=round(2 * knee_deg(a) / w2, 1), one_leg=round(2 * knee_deg(a) / w1, 1))) for a in (0, .5, zeros[0], zeros[1])]
out("stand_still", dict(rows=rows, one_electrical_turn_deg_of_knee=round(360 / p / N, 2),
    reading="The smallest rocking that shares the heat rolls the bearing's rollers only a little past their own footprint; less than that shares badly and rubs the grease out. The next size that shares it rolls them well clear.", kind="computed; sine currents, phases isolated from each other"))
