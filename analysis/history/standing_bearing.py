"""Does a robot that stands still kill its own output bearing? (row: standing-still)
Almen 1937: damage is worst at small and middling swings, least when the ball rolls clear of its own footprint.
Here: the swing of the knee at which a roller of the output bearing rolls exactly one contact width (x = 2b).
Roller size and count from knee.bearing.roller_set, which picks them to give back the maker's rating and tilt curve. Standing load and side moment assumed."""
from common import *
from knee import bearing
d, s = design(), spec()
row_b = bearing.catalogue()[d["mech"]["output_bearing"]["id"]]; q = bearing.roller_set(row_b); pitch = row_b["pitch_mm"]
D_r, L_r, Z = q["roller_d_mm"], q["L_eff_mm"], q["n"]
E = 206e3 / (1 - .3 ** 2) / 2      # MPa, two steel bodies
rows = []
for name, F, M in (("standing on two legs", 0.40 * s["robot_mass_kg"] * 9.81, 6.0), ("standing on one leg", 0.85 * s["robot_mass_kg"] * 9.81, 22.0)):
    Q = bearing.roller_share(row_b, F, M)["Qmax_N"]
    R = 1 / (2 / D_r - 2 * math.cos(math.pi / 4) / pitch)       # outer race, roller against hollow: radius of relative curvature
    b = math.sqrt(4 * Q / L_r * R / (math.pi * 2 * E / 2))      # half width, line contact; E here is the reduced modulus
    p0 = 2 * Q / L_r / (math.pi * b)
    # roller centre moves half the ring angle; contact travel on a race = half angle x contact radius
    crit = math.degrees(2 * b / (pitch / 2) * 2)
    rows.append(dict(case=name, radial_N=round(F), tilting_moment_Nm=M, worst_roller_N=round(Q), contact_width_2b_um=round(2 * b * 1e3, 1), pressure_MPa=round(p0),
                     knee_swing_for_one_contact_width_deg=round(crit, 3)))
pitch_roller = math.degrees(2 * math.pi / Z) * 2     # ring angle that brings each roller to its neighbour's place
out("standing_bearing", dict(rollers=Z, roller_mm=[round(D_r, 2), round(L_r, 2)], cases=rows, knee_swing_that_moves_every_roller_to_its_neighbours_seat_deg=round(pitch_roller, 1),
    reading="Below the first angle the roller never leaves its own footprint and the grease is not renewed. Balance sway and servo dither at the knee of a standing robot live there. A shift of weight past the last angle wipes grease over every seat.",
    kind="computed; standing load and side moment assumed; roller size fitted to the maker's ratings, not measured"))
