"""Behrend 1900 and Lamme 1915 on our rotor: how hard the magnets pull it sideways, and what parallel coils do about it.
Pull for a small offset e: F = <B^2> pi r L e / (mu0 g'), with g' = air gap + magnet (Behrend's formula 3 with the magnet counted as air)."""
from common import *
d, s = design(), spec(); m, N = d["motor"], d["gear"]["ratio"]; mu0 = 4e-7 * math.pi
from knee import em; import numpy as np
S = em.section(m, 20.0); b2 = []                       # cold magnets, no current: how the rotor goes in
for rot in (0, 3): S.solve(0.0, rot); b2.append(float(np.mean(S.gap_field()[1] ** 2)))
B1 = math.sqrt(2 * sum(b2) / len(b2))                  # T, peak of a sine with the same mean square as the solved radial gap field
r, L = (m["stator_id_mm"] - m["gap_mm"]) / 2 * 1e-3, m["stack_mm"] * 1e-3; g = m["gap_mm"] + m["magnet_t_mm"] / 1.05
K = B1 ** 2 / 2 * math.pi * r * L / mu0
def pull(e): x = e / g; return K * x / (1 - x * x) ** 1.5
rho_m, rho_fe = 7.55e-6, 7.85e-6; mid = m["rotor_od_mm"] - 2 * m["magnet_t_mm"]
kg = math.pi / 4 * m["magnet_len_mm"] * ((m["rotor_od_mm"] ** 2 - mid ** 2) * m["magnet_arc"] * rho_m + (mid ** 2 - m["rotor_id_mm"] ** 2) * rho_fe)
# parallel coils: the offset makes the flux of each quarter differ by x; joined in parallel, a current flows that opposes the difference
p, Q, t = m["poles"] / 2, m["slots"], m["turns"]; x = .05 / g
phi = B1 * L * 2 * r / p * abs(math.sin(p * math.pi / Q)); area = 2 * math.pi * r / Q * L
perm = mu0 * area / (g * 1e-3) + 2 * mu0 * L * 1.8        # H per turn squared for one tooth: gap plus slot leakage (1.8 = slot shape number, assumed)
A = m["strands"] * math.pi / 4 * m["strand_mm"] ** 2 * 1e-6; R = 2.3e-8 * t * 2 * (L + .008) / A; Lt = t * t * perm
rows = []
for name, w in (("walking, 3 rad/s at the knee", 3), ("fast, 8 rad/s", 8), ("no load, 20 rad/s", 20)):
    we = w * N * p; k = we * Lt / math.hypot(R, we * Lt); I = x * phi / (t * perm) * k; left = math.sqrt(1 - k * k)
    rows.append(dict(speed=name, flux_difference_left_percent=round(100 * left), side_pull_left_N=round(pull(.05) * left, 1), cost_W=round(I * I / 2 * R * Q, 3)))
out("side_pull", dict(gap_field_rms_T=round(B1 / math.sqrt(2), 3), effective_gap_mm=round(g, 2), rotor_ring_g=round(kg * 1e3), pull_at_0p05_mm_N=round(pull(.05), 1), pull_touching_N=round(pull(m["gap_mm"]), 0), touching_over_own_weight=round(pull(m["gap_mm"]) / kg / 9.81),
    behrend_1900=dict(rotor_kg=8400, rule_kg=7400, pull_over_own_weight=1), parallel_paths_possible=math.gcd(Q, int(2 * p)), parallel_coils_at_0p05_mm=rows,
    kind="computed: hand formula with the gap field of knee/em.py; slot leakage assumed"))
