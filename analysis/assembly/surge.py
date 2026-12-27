"""A braking knee with no battery to take the current: how high does the 48 V rail go, and what stops it?   python analysis/assembly/surge.py   writes surge.json and surge.md
Three-phase motor with one inductance (the small-current one, which overstates the stored energy by 5 to 8 % at 85 to 127 A), ideal bridge with 0.8 V diodes, capacitors by Murata's curve (bus_caps.py), clamp by the two points of its sheet.
Nothing was built or measured."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "analysis/history")]
import bus_caps as BC
from knee import em
from flux_map import Machine
K = json.loads((ROOT / "design/knee.json").read_text()); SPEC = json.loads((ROOT / "design/spec.json").read_text()); BUY = {i["id"]: i for i in json.loads((ROOT / "analysis/buyable.json").read_text())["items"]}
CM = json.loads((ROOT / "cad/out/masses.json").read_text())["parts"]; HEAD = json.loads((ROOT / "design/headline.json").read_text())["numbers"]; SW = json.loads((ROOT / "analysis/assembly/switches.json").read_text())
mp = em.motor_map(K["motor"]); M = Machine(K["motor"]); p, N, psi, Lq, R20 = int(mp["pole_pairs"]), K["gear"]["ratio"], mp["psi_m_Vs"], mp["Lq_H"], mp["R20_ohm"]
VIS = BUY["SMBJ58A"]["link"]; DRV = "https://www.ti.com/lit/ds/symlink/drv8353.pdf"; S16 = "https://www.infineon.com/assets/row/public/documents/24/49/infineon-isc016n08nm8-datasheet-en.pdf"; S22 = "https://www.infineon.com/assets/row/public/documents/24/49/infineon-isc022n10nm6-datasheet-en.pdf"; BSZ = "https://www.infineon.com/assets/row/public/documents/24/49/infineon-bsz075n08ns5-datasheet-en.pdf"
nC = round(CM["capacitor"]["total_g"] / BUY["GRM32"]["mass"]["value"]); C0 = nC * BC.EACH; AGED = 0.9 * 0.78 * 0.9                       # tolerance, heat, age: the worst of brake.py
FULL = 54.6; I_PEAK = float(HEAD["phase_A"]["value"]); LIMIT = 80.0; VF = 0.8; TRIP, TOL, DELAY = 64.0, 0.02, 3e-6                        # chosen here; 13 cells at 4.2 V as in switches.py
VBR, VC, IC = (64.4, 71.2), 93.6, 6.4; rc = (VC - VBR[1]) / IC                                                                           # Vishay 88392, page 2, row SMBJ58A
R25 = R20 * (1 + .00393 * 5)


# ---------------------------------------------------------------- 1. how much a braking knee gives back, and what the clamp does with it
def back(w):
    """Most power into the rail at knee speed w, cold copper, no gear or iron loss counted (they only help), torque at most the peak."""
    I = np.linspace(1, I_PEAK, 300); T = 1.5 * p * M.fd.ev(I, 0 * I) * I; P = T * w * N - 1.5 * R25 * I ** 2; j = int(np.argmax(P)); return float(P[j]), float(I[j]), float(T[j] * N)
def clamp_at(P, vbr):
    """Volts and amps where the clamp alone swallows P watts."""
    i = (-vbr + math.sqrt(vbr ** 2 + 4 * rc * P)) / 2 / rc; return vbr + rc * i, i
rows = []
for w in (2, 4, 8, 12, 20):
    P, I, T = back(w); hi, lo = clamp_at(P, VBR[1]), clamp_at(P, VBR[0]); rows.append(dict(knee_rad_s=w, power_back_W=round(P), braking_Nm=round(T), clamp_A=round(hi[1], 1), clamp_V_soft_part=round(lo[0], 1), clamp_V_hard_part=round(hi[0], 1), clamp_W=round(hi[0] * hi[1])))
holds_80_at_A = (LIMIT - VBR[1]) / rc


# ---------------------------------------------------------------- 2. the bridge in time
def bridge(state, w, I=None, i0=None, V0=48.0, clamp=None, k=1.0, T=1.5e-3, dt=2e-7, n=24):
    """state 'off': every switch open, only diodes. 'low': the three low switches closed. Starts at n rotor angles. I: braking current, against the voltage. Returns highest rail voltage, largest phase current, currents at the end."""
    th = np.arange(n) * 2 * math.pi / n; sh = np.array([0, -2, 2]) * math.pi / 3; we = w * N * p; V = np.full(n, float(V0)); vmax = V.copy(); imax = np.zeros(n); icl = np.zeros(n)
    i = i0.copy() if i0 is not None else -I * np.cos(th[:, None] + sh)
    for s in range(int(T / dt)):
        e = we * psi * np.cos(th[:, None] + sh + we * s * dt)
        if state == "off":
            up = (1 - np.tanh(i / 0.3)) / 2; pole = up * (V[:, None] + VF) - (1 - up) * VF; ib = -(i * up).sum(1)
        else: pole = np.zeros_like(i); ib = np.zeros(n)
        v = pole - e - R25 * i; i = i + (v - v.mean(1, keepdims=True)) / Lq * dt
        ic = np.maximum(V - clamp, 0) / rc if clamp else 0 * V; V = V + (np.maximum(ib, 0) - ic) / (C0 * k * np.interp(V, BC._v, BC._k)) * dt; vmax = np.maximum(vmax, V); imax = np.maximum(imax, abs(i).max(1)); icl = np.maximum(icl, ic)
    return dict(volts=round(float(vmax.max()), 1), amps=round(float(imax.max())), clamp_A=round(float(icl.max()), 1)), i


off = {}
for name, I, w, V0 in ((f"braking at the peak, {I_PEAK:.0f} A, 8 rad/s, rail at 48 V", I_PEAK, 8, 48.0), (f"braking at the peak, {I_PEAK:.0f} A, 8 rad/s, full battery", I_PEAK, 8, FULL), ("half of it, 42 A, 8 rad/s, rail at 48 V", I_PEAK / 2, 8, 48.0), ("standing, 10 A, rail at 38 V", 10.0, 0.2, 38.0)):
    off[name] = dict(no_clamp=bridge("off", w, I, V0=V0)[0]["volts"], with_clamp=bridge("off", w, I, V0=V0, clamp=VBR[1])[0], no_clamp_old_hot_capacitors=bridge("off", w, I, V0=V0, k=AGED)[0]["volts"])
low = {}
for w in (4, 8, 20):
    a, i = bridge("low", w, I_PEAK, T=6e-3); g = {}
    for V0 in (48.0, 38.0): g[f"rail at {V0:.0f} V"] = bridge("off", w, i0=i, V0=V0)[0]["volts"]
    low[f"{w} rad/s"] = dict(first_swing_A=a["amps"], steady_A=round(M.joined(w * N * p, R25)[1]), rail_if_the_driver_then_lets_go_before_the_brake_switches_hold=g)
# ---------------------------------------------------------------- 3. the cure: one comparator, three low switches
late = I_PEAK * DELAY / (C0 * AGED * BC.left(TRIP * (1 + TOL))); peak = TRIP * (1 + TOL) + late
usual = TRIP + I_PEAK * DELAY / (C0 * BC.left(TRIP)); allowed_us = (LIMIT - TRIP * (1 + TOL)) / I_PEAK * C0 * AGED * BC.mean(TRIP, LIMIT) * 1e6
# ---------------------------------------------------------------- 4. ripple in ordinary work: the bridge takes the phase current in pulses, twice in each 50 us period
def ripple(C, d=0.5, Lc=1e-6, Rc=0.03, f=40e3, I=I_PEAK):
    t = np.linspace(0, 1 / f, 400, endpoint=False); v = np.zeros(len(t))
    for h in range(1, 40): w = 2 * math.pi * f * h; a = 2 * I / (math.pi * h) * math.sin(math.pi * h * d); y = 1 / (1j * w * Lc + Rc) + 1 / (1 / (1j * w * C) + 2e-3 / nC); v += (a / y * np.exp(1j * w * t)).real
    return float(v.max() - v.min())
RIP = {n: round(ripple(C), 1) for n, C in (("as the label says", C0), ("half left, what brake.py assumed", C0 / 2), ("by the curve, 48 V", C0 * BC.left(48)), ("by the curve, full battery", C0 * BC.left(FULL)), ("by the curve, full battery, old and hot", C0 * BC.left(FULL) * AGED))}
f0 = 1 / (2 * math.pi * math.sqrt(1e-6 * C0 * BC.left(48))); headroom = TRIP * (1 - TOL) - FULL - ripple(C0 * BC.left(FULL)) / 2
# ---------------------------------------------------------------- 5. plugging in: a live 54.6 V lead into empty ceramic capacitors
def plug_in(Rs, clamp=None, Lc=1e-6, V0=0.0, Vb=FULL):
    V, i, top, dt = V0, 0.0, 0.0, 5e-8
    for _ in range(8000): i += (Vb - V - Rs * i) / Lc * dt; ic = max(V - clamp, 0) / rc if clamp else 0; V += (i - ic) / (C0 * BC.left(V)) * dt; top = max(top, V)
    return round(top, 1)
PLUG = {f"{int(1000 * r)} mOhm in the loop": dict(no_clamp=plug_in(r), with_clamp=plug_in(r, VBR[1])) for r in (0.03, 0.1)}
# ---------------------------------------------------------------- 6. what 100 V switches would cost
hot = SW["inputs"]["R_hot"]["typical"]; I9 = SW["inputs"]["current_A"]["typical"]; more_W = I9 ** 2 * (2.24 - 1.64) / 2 * hot * 1e-3; leg = SW["cases"][0]; K_W = (leg["solder_C_after"]["10"] - SW["inputs"]["housing_C"]["typical"]) / leg["leg_W"]["total"]
out = dict(_about="How high the 48 V rail goes when a braking knee has no battery to feed. analysis/assembly/surge.py. Sums on data sheets and the motor model; nothing was built.", kind="computed", design_version=K["version"],
    clamp=dict(part="SMBJ58A", source=VIS + " page 2: opens 64.4 to 71.2 V at 1 mA, 93.6 V at 6.4 A (10/1000 us), 600 W", slope_ohm=round(rc, 2), slope_kind="computed: a straight line through the two published points of the hardest part", stays_under_80_V_up_to_A=round(holds_80_at_A, 1)),
    limits_V=dict(bridge_switch=[80, S16 + " page 3"], brake_switch=[80, BSZ + " page 1"], gate_driver_VM_pin=[80, DRV + ", Absolute Maximum Ratings, VM"], gate_driver_VDRAIN_pin=[102, "same table"], capacitor=[100, BC.SHEET + " page 2"]),
    brake_feeds_the_clamp=rows, every_switch_open=off, low_switches_closed=low,
    cure=dict(what="A comparator on the rail closes the three low switches. The current then runs round in the motor and nothing reaches the rail.", trip_V=TRIP, trip_band_V=[round(TRIP * (1 - TOL), 1), round(TRIP * (1 + TOL), 1)], all_delays_together_us=DELAY * 1e6, highest_rail_V_usual=round(usual, 1), highest_rail_V_worst=round(peak, 1), delay_that_would_reach_80_V_us=round(allowed_us, 1), grams=0, kind="chosen; the 2 % band and the 3 us are assumed and must be measured", why_not_lower=f"a full battery is {FULL} V and the ripple at the peak adds {ripple(C0 * BC.left(FULL)) / 2:.1f} V to it; {headroom:.1f} V are left before it trips by mistake"),
    ripple_at_the_peak_V=dict(RIP, cable_uH=1.0, resonance_with_the_cable_kHz=round(f0 / 1000, 1), kind="computed; 1 uH and 30 mOhm of cable assumed"), plugging_into_a_live_lead_V=dict(PLUG, kind="computed; 1 uH assumed"),
    switches_of_100_V=dict(part="ISC022N10NM6, 100 V, 2.24 mOhm at most", source=S22, more_heat_in_a_leg_at_90_A_W=round(more_W, 1), warmer_solder_after_10_s_K=round(more_W * K_W, 1), more_resistance_percent=round(100 * (2.24 / 1.64 - 1)), price="not on file", not_enough_alone="the gate driver's VM pin and the three brake switches stop at 80 V too; it needs a separate supply for VM and other brake switches as well"))
(ROOT / "analysis/assembly/surge.json").write_text(json.dumps(out, indent=1)); r8 = next(r for r in rows if r["knee_rad_s"] == 8); o1, o2 = list(off.values())[:2]; l8 = low["8 rad/s"]; g8 = l8["rail_if_the_driver_then_lets_go_before_the_brake_switches_hold"]
note = f"""# A braking knee with no battery: how high does the rail go?

Too high for the clamp on the board. The cure is a trip and not a bigger clamp. Nothing here was built. Numbers: `surge.json`, from `surge.py`.

**The clamp.** SMBJ58A opens between 64.4 and 71.2 V and lets 93.6 V stand at 6.4 A ([sheet]({VIS}), page 2). On a straight line between those points it keeps the rail under 80 V only up to {holds_80_at_A:.1f} A. The bridge switches, the brake switches and the gate driver's supply pin all end at 80 V.

**What the knee pushes back** if the lead comes off while it brakes, at most:

| knee speed | power back | clamp takes | rail with a hard clamp |
|---|---|---|---|
""" + "\n".join(f"| {r['knee_rad_s']} rad/s | {r['power_back_W']} W | {r['clamp_A']} A | {r['clamp_V_hard_part']} V |" for r in rows if r["power_back_W"] > 0) + f"""

A fall lasts tenths of a second. The clamp is good for 600 W during a thousandth. It would die, and the switches with it.

**Opening every switch does not help.** The current in the winding then runs through the diodes into the rail: from 48 V to {o1['no_clamp']} V without a clamp at the peak current, {o1['with_clamp']['volts']} V with one, {o2['no_clamp']} V from a full battery's {FULL} V. The rail holds only {C0 * 1e6 * BC.left(48):.0f} uF at 48 V, not the {C0 * 1e6:.0f} on the label.

**The cure: close the three low switches at {TRIP:.0f} V.** The current then goes round inside the motor and the rail gets nothing. A comparator on the rail does it without the program. With {DELAY * 1e6:.0f} us for everything and 2 % of error the rail ends at {usual:.0f} V, {peak:.0f} V with old hot capacitors. It would take {allowed_us:.0f} us to reach 80. No grams: the processor has comparators and a break input. It cannot be lower: a full battery is {FULL} V and the ripple at the peak adds {ripple(C0 * BC.left(FULL)) / 2:.0f} V.

**Two orders the wiring must keep**
1. First the low switches, then ENABLE. The three brake switches need 4.7 ms to close; the driver may let go at once. In that gap the joined current, {l8['steady_A']} A at 8 rad/s, would go into the rail and lift it from 48 to {g8['rail at 48 V']} V. So the brake line rises first, on a pin of its own, and ENABLE falls 5 ms later.
2. If the processor dies, its pins float. Run the driver with three inputs and pull the three INL pins up: floating then means low switches closed, not all open.

**What 100 V switches would cost.** ISC022N10NM6 is the 100 V part of the same size: 2.24 mOhm against 1.64, {more_W:.1f} W more in a leg at 90 A, about {more_W * K_W:.0f} K warmer after 10 s. Alone it cures nothing, because the driver's supply pin ends at 80 V as well. Not taken.

**Also found.** At the peak the rail ripples by {RIP['by the curve, 48 V']} V from top to bottom, not the {RIP['as the label says']} V the label promises, and with a metre of cable (1 uH, assumed) the capacitors ring at {f0 / 1000:.0f} kHz, on top of the 20 kHz of the bridge. Plugged into a live lead the empty capacitors swing to {PLUG['30 mOhm in the loop']['no_clamp']:.0f} V. The battery must start softly.

**The clamp stays** for the short spikes of the cable. It is not what guards the switches.

**To settle it:** the board on a bench supply with a diode in the lead, the motor driven by another one, brake, and watch the rail with a scope.
"""
if "\u2014" in note: raise SystemExit("em dash")
(ROOT / "analysis/assembly/surge.md").write_text(note); print(note); print(json.dumps({k: out[k] for k in ("every_switch_open", "low_switches_closed", "cure", "ripple_at_the_peak_V", "plugging_into_a_live_lead_V", "switches_of_100_V")}, indent=0))
