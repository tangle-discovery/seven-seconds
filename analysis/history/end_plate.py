"""The HELIOS end plate on our joint: what a seat that is not flat does to a thin crossed roller ring, and what turning the plate one bolt hole changes.
Phinney's drive had two bearings, so a shoulder out of square loaded them. Ours has one: a flat seat that leans only leans the leg. What loads our rollers is a saddle, two highs and two lows.
Rollers from knee.bearing (sizes that give back the maker's own rating and tilt curve). Palmgren: squeeze of one contact 3.84e-5 Q^0.9 / L^0.8 mm. Play from analysis/bearing/heat.md."""
from common import *
import numpy as np
from knee import bearing
d, s = design(), spec(); B = bearing.catalogue()[d["mech"]["output_bearing"]["id"]]; q = bearing.roller_set(B); n, L = q["n"], q["L_eff_mm"]
seat = d["mech"]["output_bearing"]["D_mm"]; ph = np.arange(n) * 2 * math.pi / n; side = np.where(np.arange(n) % 2 == 0, 1., -1.) * math.sqrt(.5); k = 2 * 3.84e-5 / L ** .8
def load(shape_mm, play_um): return (np.maximum(shape_mm * side - play_um / 2e3 * math.sqrt(.5), 0) / k) ** (1 / .9)
load_one_leg = bearing.roller_share(B, .85 * s["robot_mass_kg"] * 9.81, 22.0)["Qmax_N"]
saddle = []
for h in (2, 5, 10, 14.2, 20):
    r = dict(high_to_low_um=h)
    for name, p in (("no_play", 0), ("play_3um_at_25C", 3), ("squeezed_6um_at_-10C", -6)): Q = load(h / 2e3 * np.cos(2 * ph), p); r[name] = dict(hardest_roller_N=round(float(Q.max())), all_rollers_N=round(float(Q.sum())))
    saddle.append(r)
holes = d["mech"]["thigh_screws"]["count"]; turn = []
for i in range(0, holes // 4 + 1):
    a = 2 * math.pi * i / holes; Q = load(5e-3 / 2 * (np.cos(2 * ph) - np.cos(2 * (ph - a))), -6); turn.append(dict(turned_deg=round(math.degrees(a)), all_rollers_N=round(float(Q.sum())), hardest_roller_N=round(float(Q.max()))))
lean = [dict(out_of_square_arcmin=a, height_across_the_seat_um=round(math.radians(a / 60) * seat * 1e3, 1), foot_moves_sideways_mm=round(math.radians(a / 60) * 420, 2)) for a in (.3, .8)]
squeeze = {f"{T} C": round((23.4e-6 - 12.5e-6) * (20 - T) * seat * 1e3, 1) for T in (0, -10, -20)}
out("end_plate", dict(rollers=n, saddle=saddle, robot_on_one_leg_hardest_roller_N=round(load_one_leg), plate_turned_on_a_barrel_with_the_same_5um_saddle_cold=turn, flat_but_leaning_seat=lean, aluminium_seat_closes_on_the_steel_ring_um=squeeze,
    kind="computed; rings follow the seat on one side and are stiff on the other, so loads are upper bounds; saddle heights assumed, none measured"))
