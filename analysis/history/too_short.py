"""Joining the motor wires can be too good a short circuit. Dolivo-Dobrowolsky found in 1890 that an armature shorted by very thick copper gave little torque
at standstill, tore the thick bars out, wound thin copper in, and ended with a resistance that is taken out as the motor speeds up (ETZ 1917, p. 356).
A magnet motor dragged with its wires joined obeys the same law: resistance does not change the strongest drag, only the speed where it comes.
Here: a resistor between the joined wires, for a knee that is already folding fast when the power goes."""
from common import *
import dead_knee as k                                                                      # same motor, same body
from numba import njit
Rw = k.R20 * (1 + .00393 * 5); np = k.np; W = np.linspace(0, 30, 1201)                    # knee speeds of every drag table, rad/s
@njit(cache=False)
def sink(q, w, q1, M, Jr, l, g, dw, tab, part, wait, dt=2e-5):
    """Fold from angle q at speed w. tab: drag at speeds n dw; part: share of its heat in the resistor; wires open for the first `wait` seconds."""
    t = a = b = 0.
    while q < q1 and t < 20:
        i = min(w / dw, len(tab) - 1.001); n = int(i); f = i - n; h = l * math.sin(q / 2); T = 0. if t < wait else tab[n] * (1 - f) + tab[n + 1] * f; p = part[n]
        w = max(w + (M * g * h - M * h * l * math.cos(q / 2) / 2 * w * w - T) / (M * h * h + Jr) * dt, 0.); q += w * dt; t += dt; a += T * w * dt * (1 - p); b += T * w * dt * p
    return t, w * l * math.sin(q / 2), a, b
def drag(w, x): return float(k.brake(w, Rw * (1 + x)))                                           # x = added resistance over the winding's own
def fall(rule, q0=60., w0=8., legs=2, q1=110.):
    """rule(w) gives x. Same energy form as dead_knee.fold."""
    xs_ = [rule(w) for w in W]; t, v, a, b = sink(math.radians(q0), w0, math.radians(q1), k.M * 2 / legs, k.Jr, k.l, k.g, W[1], np.array([drag(w, x) for w, x in zip(W, xs_)]), np.array([x / (1 + x) for x in xs_], float), 0.)
    return dict(seconds=round(t, 2), body_speed_at_the_end_m_s=round(v, 2), heat_in_winding_J=round(a), heat_in_resistor_J=round(b))
def turn(x):                                                                              # knee speed above which the resistor drags harder than the bare join
    g_ = k.np.linspace(.5, 25, 246); better = [w for w in g_ if drag(w, x) > drag(w, 0)]; return float(better[0]) if better else 99.
xs = (0, .5, 1, 2, 3, 5); cases = {"already folding at 8 rad/s, two legs": dict(), "standing, two legs": dict(q0=20., w0=0.), "standing, one leg": dict(q0=20., w0=0., legs=1)}
one = {c: {f"{x}": fall(lambda w: x, **v) for x in xs} for c, v in cases.items()}
best = min(xs[1:], key=lambda x: fall(lambda w: x if w > turn(x) else 0.)["body_speed_at_the_end_m_s"])
two = {c: fall(lambda w: best if w > turn(best) else 0., **v) for c, v in cases.items()}
# maker's better answer (analysis/assembly/brake.py, way 3), worked again here from the motor equations: the drive stays awake on what the fall gives.
# Balance: torque x speed = heat in the windings + the board's own watts, nothing in or out of the battery. The wires carry voltage, so the coil's own magnetism no longer chokes the current.
bk = json.loads((ROOT / "analysis/assembly/brake.json").read_text())["way3_self_fed"]; Vm, Pb = bk["bus_held_at_V"] / math.sqrt(3), bk["board_W"]; Im = float(json.loads((pathlib.Path(__file__).parent / "dead_knee.json").read_text())["largest_current_that_spares_the_magnets_at_120_C_A"]); Q = k.q_
def fed(w, R):
    """Largest drag at knee speed w with nothing to or from the battery. Q.T, Q.psd, Q.psq: torque and flux on a grid of current (rows) and angle (columns), iron saturated.
    In each column the current is found where torque x speed = heat in the windings + the board's watts; then the voltage and the current limit are checked."""
    we, wm = w * k.N * k.p, w * k.N; S = Q.T * wm - 1.5 * R * Q.I ** 2 - Pb; v = np.hypot(R * Q.id - we * Q.psq, R * Q.iq + we * Q.psd); i, j = np.nonzero(S[:-1] * S[1:] <= 0)
    ok = (v[i, j] <= Vm) & (Q.I[i, j] <= Im); return min(float(Q.T[i, j][ok].max()) * k.N, float(spec()["peak_torque_Nm"])) if ok.any() else 0.
TAB = {}
def fall_fed(wait, q0=60., w0=8., legs=2, q1=110., R=k.R20 * (1 + .00393 * 40), under=1.5):
    """Wires open for `wait` seconds, then the drive feeds itself; below `under` rad/s the bare join holds."""
    if R not in TAB: x = np.linspace(under, 30, 58); f = np.interp(W, x, [fed(w, R) for w in x]); TAB[R] = np.where(W > under, f, [float(k.brake(w, R)) for w in W])
    t, v, _, _ = sink(math.radians(q0), w0, math.radians(q1), k.M * 2 / legs, k.Jr, k.l, k.g, W[1], TAB[R], 0 * W, wait); return dict(seconds=round(t, 2), body_speed_at_the_end_m_s=round(v, 2))
Rh = k.R20 * (1 + .00393 * 40); BK = json.loads((ROOT / "analysis/assembly/brake.json").read_text()); V_TOP = 80.                                      # V: the latch switch BSZ075N08NS5 is an 80 V part
# ceramics lose value as the voltage rises: C(V) = C0 / (1 + (1 / left - 1) (V / 48)^2), `left` = share left at 48 V, assumed (brake.json inputs). Energy between two voltages, in closed form:
C0, left = BK["bus_capacitor_nominal_uF"] * 1e-6, BK["inputs"]["cap_left_at_48V"]["typical"]; u = (1 / left - 1) / 48. ** 2
swallow = lambda v0, v1: C0 / (2 * u) * math.log((1 + u * v1 ** 2) / (1 + u * v0 ** 2)); room = swallow(bk["bus_held_at_V"], V_TOP)
own = dict(drag_Nm={f"{w} rad/s": round(fed(w, Rh)) for w in (1, 2, 3, 4, 6, 8, 12)}, makers_drag_Nm=dict(bk["torque_Nm"], design_version=BK["design_version"]), from_60_deg_at_8_rad_s={f"starts after {1e3 * t:.0f} ms": fall_fed(t) for t in (.002, .01, .02, .05)}, makers_landing=bk["sinking_then_latch_below_1p5_rad_s"]["already folding at 8 rad/s, knee at 60 deg"]["body_speed_at_the_end_m_s"],
    bus_reaches_80_V_if_the_loop_misses=dict(joules_it_can_swallow=round(room, 2), check_stored_at_48V_mJ=round(1e3 * swallow(0., 48.)), after_ms={f"{w} rad/s": round(1e3 * room / (fed(float(w), Rh) * w), 2) for w in (4, 6, 8)}, makers_ms=bk["ms_until_the_bus_reaches_80_V_if_the_loop_misses"], capacitor_left_at_48V=f"{left}, assumed"), one_leg_same_fall=fall_fed(.002, legs=1), assumes=f"bus held at {bk['bus_held_at_V']:.0f} V by a voltage loop that is not written; copper at 60 C; iron saturated; {Im:.0f} A at most, where the magnets are still whole at 120 C; nothing built")
xb = BK["inputs"]["latch_R_mOhm"]["typical"] * 1e-3 / Rw                                      # the board's three small switches are a resistor too, whether we want one or not
board = dict(switch_ohm=BK["inputs"]["latch_R_mOhm"]["typical"] * 1e-3, over_winding=round(xb, 2), strongest_drag_at_knee_speed_rad_s=round(k.wpk * (1 + xb), 1), drag_at_8_rad_s_Nm=round(drag(8., xb)), makers_drag_at_8_rad_s_straight_line_iron_Nm=round(float(k.by_hand(8., Rw * (1 + xb)))), cases={c: fall(lambda w: xb, **v) for c, v in cases.items()})
out("too_short", dict(winding_ohm=round(Rw, 4), strongest_drag_Nm=round(float(drag(k.wpk, 0))), at_knee_speed_rad_s={f"{x} x winding resistance added": round(k.wpk * (1 + x), 1) for x in xs}, design_version=design()["version"],
    drag_at_8_rad_s_Nm={f"{x}": round(float(drag(8., x)), 1) for x in xs}, resistor_always_in=one, resistor_first_then_bare_join=dict(added_over_winding=best, added_ohm=round(best * Rw, 3), taken_out_below_rad_s=round(turn(best), 1), cases=two),
    with_the_boards_switches_in_the_loop=board, drive_feeds_itself=own, wires_open_same_fall=dict(body_speed_at_the_end_m_s=k.fold(False, q0=60., w0=8.)["body_speed_at_the_end_m_s"]),
    kind="computed; motor constants from knee/em.py, friction and gear loss left out, the first swing of the current left out, the resistor not chosen as a part"))
