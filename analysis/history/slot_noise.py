"""Graham, Beckwith and Milliken 1931: slots per pole = integer + n/d. n = +1 or -1 gave the noisy machines.
Which slot and pole pairs for a knee fall in that class, how many lobes the pull has, and where the stator ring answers."""
from common import *
from fractions import Fraction
d = design(); m = d["motor"]
def lobes(Q, P):
    f = Fraction(Q, P); k = round(f); r = f - k; return dict(slots=Q, poles=P, slots_per_pole=f"{k} {'+' if r>0 else '-'} {abs(r)}", n=abs(r.numerator), force_waves_round_the_bore=math.gcd(Q, P),
                noisy_class_1931=abs(r.numerator) == 1, relative_static_bulge=round(1 / (math.gcd(Q, P) ** 2 - 1) ** 2, 5) if math.gcd(Q, P) > 1 else None)
pairs = [(12, 10), (12, 14), (18, 16), (18, 20), (24, 22), (24, 26), (24, 20), (24, 28), (36, 40), (36, 42), (21, 20), (27, 30)]
if (m["slots"], m["poles"]) not in pairs: pairs.append((m["slots"], m["poles"]))
# ring: yoke + housing in bending together, teeth and copper as mass only
r_o = m["stator_od_mm"] / 2 + d["mech"]["wall_barrel_mm"]; r_i = m["stator_od_mm"] / 2 - m["yoke_t_mm"]
Efe, Eal = 185e9, 70e9; t1, t2 = m["yoke_t_mm"] * 1e-3, d["mech"]["wall_barrel_mm"] * 1e-3
y = (Efe * t1 * t1 / 2 + Eal * t2 * (t1 + t2 / 2)) / (Efe * t1 + Eal * t2)
EI = Efe * (t1 ** 3 / 12 + t1 * (y - t1 / 2) ** 2) + Eal * (t2 ** 3 / 12 + t2 * (t1 + t2 / 2 - y) ** 2)     # per metre of length
R = (r_i + y * 1e3) * 1e-3
A_teeth = m["slots"] * m["tooth_w_mm"] * (r_i - m["stator_id_mm"] / 2) * 1e-6; A_slot = math.pi * (r_i ** 2 - (m["stator_id_mm"] / 2) ** 2) * 1e-6 - A_teeth
mass = (7650 * t1 + 2800 * t2) + (A_teeth * 7650 + A_slot * .45 * 8900 + A_slot * .4 * 1200) / (2 * math.pi * R)
modes = {q: round(q * (q * q - 1) / math.sqrt(q * q + 1) * math.sqrt(EI / (mass * R ** 4)) / 2 / math.pi) for q in (2, 3, 4, 6)}
N = d["gear"]["ratio"]
f_pull = {f"{w} rad/s at the knee": round(m["poles"] * w * N / 2 / math.pi) for w in (1, 3, 8, 20)}
q = math.gcd(m["slots"], m["poles"])
out("slot_noise", dict(pairs=[lobes(*p) for p in pairs], ring_modes_Hz=modes, pull_frequency_Hz=f_pull, this_machine_waves=q, knee_speed_at_resonance_rad_s=round(modes[q] / m["poles"] * 2 * math.pi / N, 1) if q in modes else None,
    knee_speed_where_a_two_wave_pull_would_ring_rad_s=round(modes[2] / m["poles"] * 2 * math.pi / N, 1),
    reading="Every tooth coil pair used in robot joints has slots per pole = 1 plus or minus 1/d: the class the 1931 paper names as the noisy one. What saves a pair is the number of lobes: four lobes bulge the ring 1/25 as much as two under the same pressure.",
    kind="computed; plain ring formula, teeth and copper as dead mass, winding stiffness left out (raises the frequency)"))
