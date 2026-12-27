"""Cut the power to a standing robot: how fast does the knee fold, with the three motor wires open and with them joined together?
Crane men never left the armature circuit open (Gilpin, AIEE 1915, p. 634). An electric walker with an open main relay drops; one with its wires joined sinks.
Brake torque with the wires joined comes from flux_map.py, iron saturated as it is. By hand, for a straight-line iron: T = 1.5 p psi^2 w R / (R^2 + (w L)^2), w electrical. Both legs carry the body, ankle under hip, level hips."""
from common import *
import numpy as np
from knee import em, motion
from flux_map import Machine, NIs
d, s = design(), spec(); m, N = d["motor"], d["gear"]["ratio"]; mp = em.motor_map(m); q_ = Machine(m); g = 9.81
p, psi, L, R20 = mp["pole_pairs"], mp["psi_m_Vs"], mp["Lq_H"], mp["R20_ohm"]; rob = motion.robot(); l = rob["thigh"]; Jr = mp["J_rotor_kgm2"] * N ** 2
lower = 2 * (rob["m_foot"] + rob["m_shank"] / 2); M = (rob["M"] - lower) / 2
def brake(wk, R): return np.sign(wk) * N * np.interp(np.abs(wk) * N * p / R, q_.x, q_.Ts)
def by_hand(wk, R): we = np.abs(wk) * N * p; return N * 1.5 * p * psi ** 2 * we * R / (R * R + (we * L) ** 2)
def amps(wk, R): return float(np.interp(abs(wk) * N * p / R, q_.x, q_.Is))
def fold(shorted, copper_C=25., q0=20., q1=110., legs=2, w0=0.):
    """Knee angle q in rad, body height 2 l cos(q/2). Energy form: (M (l sin(q/2))^2 + Jr) q'' = M g l sin(q/2) - M l^2 sin cos q'^2 / 2 - brake"""
    R = R20 * (1 + .00393 * (copper_C - 20)); q, w, t, dt, top = math.radians(q0), w0, 0., 2e-5, 0.; heat = 0.; M = globals()["M"] * 2 / legs
    while q < math.radians(q1) and t < 20:
        a = l * math.sin(q / 2); T = brake(w, R) if shorted else 0.
        w += (M * g * a - M * a * l * math.cos(q / 2) / 2 * w * w - T) / (M * a * a + Jr) * dt; q += w * dt; t += dt; heat += T * w * dt; top = max(top, w)
    return dict(seconds=round(t, 2), knee_speed_at_the_end_rad_s=round(w, 2), top_knee_speed_rad_s=round(top, 2), body_speed_at_the_end_m_s=round(w * l * math.sin(q / 2), 2), heat_per_knee_J=round(heat))
def late(delay):
    """Wires open for `delay` seconds, then joined."""
    q, w, t = math.radians(20), 0., 0.
    while t < delay: a = l * math.sin(q / 2); w += (M * g * a - M * a * l * math.cos(q / 2) / 2 * w * w) / (M * a * a + Jr) * 2e-5; q += w * 2e-5; t += 2e-5
    r = fold(True, q0=math.degrees(q), w0=w); r["seconds"] = round(r["seconds"] + delay, 2); return r
R = R20 * (1 + .00393 * 5); wpk = float(q_.x[np.argmax(q_.Ts)] * R / N / p); ws = [0.5, 1, 2, 5, 8, 12, 20]; k = m["turns"] / m.get("parallel", 1)
def main():
    # the price: the joined current works against the magnets. Its first swing overshoots by exp(-half a turn over L / R), at most to twice the steady value.
    def swing(wk): return amps(wk, R) * (1 + math.exp(-math.pi * R / (wk * N * p * L)))
    def eaten(A, T): r = em.solve(m, A * k, 0.0, {"magnet": T}, beta=math.pi / 2 * .999); return round(100 * r["demag_fraction"], 2), round(r["Bmag_min_T"], 2)
    magnets = {name: dict(A=round(A), share_of_magnet_past_its_knee_percent={f"{T:.0f} C": eaten(A, T)[0] for T in (80., 100., 120.)}) for name, A in {"steady, 20 rad/s": amps(20, R), "first swing, joined at 8 rad/s": swing(8.), "first swing, joined at 20 rad/s": swing(20.)}.items()}
    lo, hi = 0., NIs[-1] / k
    for _ in range(7): mid = (lo + hi) / 2; lo, hi = (mid, hi) if eaten(mid, 120.)[0] == 0 else (lo, mid)
    out("dead_knee", dict(body_kg_per_leg=round(M, 1), from_knee_deg=20, to_knee_deg=110, wires_open=fold(False), wires_joined=fold(True), wires_joined_copper_at_120C=fold(True, 120.), one_leg_wires_open=fold(False, legs=1), one_leg_wires_joined=fold(True, legs=1), joined_a_tenth_of_a_second_late=late(.1),
        strongest_brake_Nm=round(float(brake(wpk, R))), at_knee_speed_rad_s=round(wpk, 2), brake_Nm_at_knee_speed={f"{w:.1f} rad/s": round(float(brake(w, R)), 1) for w in ws},
        by_hand_straight_line_iron=dict(strongest_brake_Nm=round(float(N * 1.5 * p * psi ** 2 / 2 / L)), at_knee_speed_rad_s=round(R / L / N / p, 2)), magnets_with_wires_joined=magnets, largest_current_that_spares_the_magnets_at_120_C_A=round(lo),
        kind="computed: flux from knee/em.py field solves with the iron saturated, magnets at 60 C; no friction, no gear loss, knees straight above ankles; the current's first swing is in the magnet check only"))
if __name__ == "__main__": main()
