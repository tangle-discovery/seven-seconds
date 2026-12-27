"""Battery gone: can the drive board still join the three motor wires?   python analysis/assembly/brake.py   writes brake.json and brake.md
Way 1: gate driver and microcontroller live on the board's own bus capacitor and hold the three low switches on.
Way 2: three small extra switches from phase to ground whose gates charge themselves from a stored 12 V as soon as a processor pin lets go; the driver's ENABLE falls 5 ms later (surge.py says why).
Datasheet currents are published; what is not in a sheet says assumed. The sinking of the body is the model of analysis/history/dead_knee.py, run again here with the switches' resistance in the loop."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "analysis/history")]
import bus_caps as BC                                             # Murata's curve: what is left of the bus capacitors at each voltage
from knee import em, motion
from flux_map import Machine
K = json.loads((ROOT / "design/knee.json").read_text()); SPEC = json.loads((ROOT / "design/spec.json").read_text())
BUY = {i["id"]: i for i in json.loads((ROOT / "analysis/buyable.json").read_text())["items"]}; CM = json.loads((ROOT / "cad/out/masses.json").read_text())["parts"]
DRV = "https://www.ti.com/lit/ds/symlink/drv8353.pdf"; STM = "https://www.st.com/resource/en/datasheet/stm32g431cb.pdf table 21"; MA = BUY["MA732"]["link"] + " data sheet"; CAN = "https://www.ti.com/lit/ds/symlink/tcan3414.pdf"
CAP = "https://search.murata.co.jp/Ceramy/image/img/A01X/G101/ENG/GRM32EC72A106KE05-01.pdf"; BSZ = "https://www.infineon.com/assets/row/public/documents/24/49/infineon-bsz075n08ns5-datasheet-en.pdf"; BSS = "https://www.onsemi.com/pdf/datasheet/bss138-d.pdf"; BAS = "https://assets.nexperia.com/documents/data-sheet/BAS116.pdf"
P = lambda typ, worst, unit, src, kind="published": dict(typical=typ, worst=worst, unit=unit, kind=kind, source=src)
IN = dict(
    bus_V=P(SPEC["bus_V"], 42.0, "V", "design/spec.json; low battery 42 V as in the motor search", "chosen"), driver_VM_mA=P(8.5, 13.0, "mA", DRV + " IVM"), driver_VDRAIN_mA=P(1.9, 4.0, "mA", DRV + " IVDRAIN"), driver_stops_at_V=P(8.3, 8.6, "V", DRV + " VM undervoltage lockout, falling"),
    gate_resistor_mA=P(0.3, 0.3, "mA", "three low gates at 14.5 V across the driver's own 150 kOhm hold-off resistors, " + DRV, "computed"), buck_mA=P(0.55, 0.75, "mA", DRV + " IIN operating"), micro_mA_at_3V3=P(2.05, 9.3, "mA", STM + ": 16 MHz, 25 C typical; 105 C maximum"),
    encoders_mA_at_3V3=P(11.7 + 13.0, 13.8 + 17.0, "mA", MA + ": 11.7 typical, 13.8 most, no sleep mode; IPS2550 " + BUY["IPS2550"]["link"] + ": 12 to 14 mA in use (page 11); worst 12 mA without coils (page 10) and 5 mA of coil current"), can_mA=P(0.010, 0.016, "mA", CAN + " standby"), buck_efficiency=P(0.80, 0.70, "-", "a 48 V buck at a few milliamps", "assumed"),
    cap_left_at_48V=P(round(BC.left(48), 3), round(BC.left(48), 3), "-", BC.SHEET + " page 3, DC bias curve, read by pixels to 0.01; the whole curve is used, not this one point. It is a typical curve, no worst one is published"), cap_tolerance=P(1.0, 0.90, "-", CAP), cap_temperature=P(1.0, 0.78, "-", CAP + " X7S, -22 % at the ends of the range"), cap_age=P(1.0, 0.90, "-", "about ten thousand hours", "assumed"),
    latch_supply_V=P(13.8, 12.3, "V", DRV + " VGLS 14.5 V, 13 V least, less one diode"), latch_works_down_to_V=P(6.0, 6.0, "V", BSZ + ": on-resistance is given at 6 V"),
    latch_gate_leak_uA=P(0.003, 3.0, "uA", BSZ + ": 1 nA typical, 100 nA most at 25 C and 20 V, three gates; worst times ten for heat is assumed"), latch_pulldown_leak_uA=P(0.05, 5.0, "uA", BSS + ": 5 uA most at 125 C and 50 V; typical assumed"), latch_diode_leak_uA=P(0.000003, 0.08, "uA", BAS + ": 80 nA most at 150 C"),
    latch_cap_ohm_farad=P(500.0, 50.0 / 3, "ohm F", CAP + ": 50 ohm F at least at room temperature; ten times that as typical and a third of it when hot are assumed"), latch_cap_left_at_12V=P(round(BC.mean(6, 13.8), 2), round(BC.mean(6, 12.3), 2), "-", "the same curve, mean from 6 V to the full gate voltage"),
    latch_R_mOhm=P(7.5 * 1.3, 10.2 * 1.6, "mOhm", BSZ + ": 7.5 most at 10 V, 10.2 most at 6 V; 1.3 and 1.6 for heat assumed"))
v = lambda k, w: IN[k]["worst" if w else "typical"]
C0 = CM["capacitor"]["total_g"] / BUY["GRM32"]["mass"]["value"] * 10e-6


def way1(worst, encoders_off, extra_C=1.0):
    """Seconds from bus voltage down to the driver's lockout, all other loads already off the bus."""
    k = v("cap_tolerance", worst) * v("cap_temperature", worst) * v("cap_age", worst)
    V, t, dt, E = v("bus_V", worst), 0.0, 1e-4, 0.0; lin = (v("driver_VM_mA", worst) + v("driver_VDRAIN_mA", worst) + v("gate_resistor_mA", worst) + v("buck_mA", worst)) * 1e-3
    fed = (v("micro_mA_at_3V3", worst) + v("can_mA", worst) + (0 if encoders_off else v("encoders_mA_at_3V3", worst))) * 1e-3 * 3.3 / v("buck_efficiency", worst); Q = 0.0
    while V > v("driver_stops_at_V", worst):
        C = C0 * extra_C * k * BC.left(V); I = lin + fed / V; V -= I / C * dt; E += V * I * dt; Q += I * dt; t += dt
    return dict(seconds=round(t, 2), energy_used_mJ=round(E * 1000, 1), charge_mC=round(Q * 1000, 1), mean_drain_mA=round(Q / t * 1000, 1))


stored = lambda V: C0 * BC.energy(V); charge = lambda V: C0 * BC.charge(V)
TRIP = 38.0                                                    # V: below a low battery, above anything the drive needs
rows = {f"{'worst' if w else 'typical'}, encoders {'off' if e else 'on'}": way1(w, e) for w in (False, True) for e in (False, True)}
# ---- the body sinking, as in dead_knee.py, with the switch in series and any starting speed
mp = em.motor_map(K["motor"]); N = K["gear"]["ratio"]; p, psi, L, R20 = mp["pole_pairs"], mp["psi_m_Vs"], mp["Lq_H"], mp["R20_ohm"]; rob = motion.robot(); l = rob["thigh"]; Jr = mp["J_rotor_kgm2"] * N ** 2; g = 9.81
M2 = (rob["M"] - 2 * (rob["m_foot"] + rob["m_shank"] / 2)) / 2
JOINED = Machine(K["motor"])          # the table of flux against current, iron as full as it is: one inductance for all currents gave 118 N·m at 8 rad/s where this gives 87
def brake(w, R): return N * JOINED.joined(w * N * p, R)[0]
def current(w, R): return JOINED.joined(w * N * p, R)[1]
def sink(Rsw, copper_C=25.0, q0=20.0, q1=110.0, w0=0.0, legs=2, off_s=0.0, joined_s=1e9, fed_above=None):
    """off_s: seconds before the wires join. joined_s: seconds they stay joined."""
    R = R20 * (1 + .00393 * (copper_C - 20)) + Rsw; M = M2 * 2 / legs; q, w, t, dt, H, top, Ipk = math.radians(q0), w0, 0.0, 5e-5, 0.0, w0, 0.0
    if fed_above: g_ = np.linspace(0, 25, 101); tab = [self_fed(x, R - Rsw) for x in g_]; fed = lambda x: float(np.interp(x, g_, tab))
    while q < math.radians(q1) and t < 20:
        a = l * math.sin(q / 2); on = off_s <= t < off_s + joined_s; T = (fed(w) if fed_above and w > fed_above else brake(w, R)) if on else 0.0
        w = max(w + (M * g * a - M * a * l * math.cos(q / 2) / 2 * w * w - T) / (M * a * a + Jr) * dt, 0.0); q += w * dt; t += dt; H += T * w * dt; top = max(top, w); Ipk = max(Ipk, (I_MOST if fed_above and w > fed_above else current(w, R)) if on else 0)
    return dict(seconds=round(t, 2), body_speed_at_the_end_m_s=round(w * l * math.sin(q / 2), 2), top_knee_rad_s=round(top, 2), current_peak_A=round(Ipk), heat_in_each_switch_J=round(H / 3 * Rsw / R, 2), heat_in_windings_J=round(H * (R - Rsw) / R))


# ---- way 3: a knee that is already folding feeds its own board
BOARD_W = 3.0                                                  # W, assumed: driver, processor, encoders and gate charge with room to spare
DEAD = json.loads((ROOT / "analysis/history/dead_knee.json").read_text()); I_MOST = float(DEAD["largest_current_that_spares_the_magnets_at_120_C_A"])      # A, field solve of the present motor
SWING = DEAD["magnets_with_wires_joined"]
def self_fed(w, Rw):
    """Largest braking torque at the knee with nothing going to or from the battery: what the fall gives is burned in the winding, less the board's own few watts. The bus is held at the trip voltage. Motor signs, with the current across the magnets turned round for braking."""
    we, wm = w * N * p, w * N; iq = np.linspace(0.05, I_MOST, 400)[:, None]; T = 1.5 * p * psi * iq; I2 = (T * wm - BOARD_W) / (1.5 * Rw); id_ = -np.sqrt(np.maximum(I2 - iq ** 2, 0)); ok = (I2 >= iq ** 2) & (I2 <= I_MOST ** 2)
    vd, vq = Rw * id_ + we * L * iq, -Rw * iq + we * L * id_ + we * psi; ok &= np.hypot(vd, vq) <= TRIP / math.sqrt(3); return min(float((T * N)[ok].max()), SPEC["peak_torque_Nm"]) if ok.any() else 0.0


# ---- way 2: the latch
nC = 3; parts = [("BSZ075N08NS5", 3), ("GRM32", nC), ("BSS138", 1), ("BAS116", 1)]; small_g = 0.02
def hold(worst):
    k = v("cap_tolerance", worst) * v("cap_temperature", worst) * v("cap_age", worst) * v("latch_cap_left_at_12V", worst); C = nC * 10e-6 * k; V = v("latch_supply_V", worst); t = 0.0; Rc = v("latch_cap_ohm_farad", worst) / (nC * 10e-6); I0 = (v("latch_gate_leak_uA", worst) + v("latch_pulldown_leak_uA", worst) + v("latch_diode_leak_uA", worst)) * 1e-6
    t = Rc * C * math.log((V / Rc + I0) / (v("latch_works_down_to_V", worst) / Rc + I0)); return dict(seconds=round(t, 1), capacitor_uF=round(C * 1e6, 1), leak_at_start_uA=round((V / Rc + I0) * 1e6, 2))
Cg = 3 * (22e-9 + 1.6e-9); Rg = 100e3; Vs = v("latch_supply_V", True); tau = Rg * Cg; starts, full = tau * math.log(Vs / (Vs - 2.2)), tau * math.log(Vs / (Vs - 6.0))
mass = sum(n * BUY[i]["mass"]["value"] for i, n in parts) + small_g; price = lambda q: sum(n * float(BUY[i]["price"][q]["value"]) for i, n in parts) + 0.05
Rw, Rt = v("latch_R_mOhm", True) / 1000, v("latch_R_mOhm", False) / 1000; hw, ht = hold(True), hold(False); T0 = M2 * g * l * math.sin(math.radians(10)); Is = T0 / N / mp["kT_NmA"]; P0 = 1.5 * Is ** 2 * R20 + 48 * way1(False, False)["mean_drain_mA"] / 1000
notice = (charge(48.0) - charge(TRIP)) / (P0 / 45.0); late = round(notice + full, 4)      # battery torn off at this knee only: its capacitor falls to the trip level while the motor still holds the body
runs = {"standing, two legs": sink(Rt, off_s=late), "standing, two legs, copper at 120 C, switches worst": sink(Rw, 120.0, off_s=late), "same, latch lasts only its worst time": sink(Rw, 120.0, off_s=late, joined_s=hw["seconds"]), "standing on one leg": sink(Rt, legs=1, off_s=late),
        **{f"already folding at {w} rad/s, knee at 60 deg": sink(Rt, q0=60.0, w0=float(w), off_s=late) for w in (2, 4, 8)}}
half = {f"{q} deg": round(M2 * g * l * math.sin(math.radians(q) / 2), 1) for q in (20, 60, 90, 110)}
fold = {f"already folding at {w} rad/s, knee at 60 deg": sink(Rt, copper_C=60.0, q0=60.0, w0=float(w), off_s=0.002, fed_above=1.5) for w in (2, 4, 8)}; fed_T = {f"{w} rad/s": round(self_fed(w, R20 * 1.157)) for w in (1, 2, 3, 4, 6, 8, 12)}
R = R20 * (1 + .00393 * 5) + Rt; ws = np.linspace(.2, 24, 240); drags = [brake(x, R) for x in ws]; pk = float(ws[int(np.argmax(drags))]); q60 = M2 * g * l * math.sin(math.radians(60) / 2); w = pk
while brake(w, R) > q60 and w < 40: w += 0.01
need = sink(0.0)["seconds"]; open_s = sink(0.0, off_s=99)["seconds"]; w1 = rows["worst, encoders on"]["seconds"]; best1 = rows["typical, encoders off"]["seconds"]; more = 1.0
while way1(True, True, more)["seconds"] < need: more += 0.5
qoss = 29e-9 * IN["bus_V"]["typical"] * 20e3 * 3
late_loop = {f"{w} rad/s": round((stored(80.0) - stored(TRIP)) / (w * fed_T[f"{w} rad/s"]) * 1000, 2) for w in (4, 6, 8)}; most_W = max(w * fed_T[f"{w} rad/s"] for w in (4, 6, 8))
out = dict(_about="Joining the motor wires with the battery gone. analysis/assembly/brake.py. Sums on datasheets and the motor model; nothing was built.", kind="computed", design_version=K["version"], inputs=IN, needed_s=need, bus_capacitor_nominal_uF=round(C0 * 1e6), bus_capacitor_at_48V_uF=round(C0 * 1e6 * BC.left(48), 1), bus_capacitor_curve=BC.WHERE, stored_mJ_at_48V=round(stored(48.0) * 1000), trip_at_V=TRIP, trip_after_ms=round(notice * 1000), way1_on_the_bus_capacitor=rows,
    way1_grams_of_capacitor_to_last_worst=round((more - 1) * CM["capacitor"]["total_g"], 1),
    way2_latch=dict(parts=[dict(id=i, count=n) for i, n in parts], mass_g=round(mass, 2), price_USD_at_100=round(price("100"), 2), holds_typical=ht, holds_worst=hw, first_conducts_ms=round(starts * 1000, 1), fully_on_ms=round(full * 1000, 1), driver_is_off_after_ms=1.0, extra_loss_while_switching_W=round(qoss, 2), sinking=runs),
    way3_self_fed=dict(board_W=BOARD_W, bus_held_at_V=TRIP, current_at_most_A=I_MOST, torque_Nm=fed_T, ms_until_the_bus_reaches_80_V_if_the_loop_misses=late_loop, sinking_then_latch_below_1p5_rad_s=fold, grams=0, kind="computed with one inductance for all currents, which flatters it; the voltage loop is not written and nothing was built"),
    gravity_on_the_knee_Nm=half, joined_wires_drag=dict(strongest_Nm=round(max(drags)), at_rad_s=round(pk, 1), at_8_rad_s_Nm=round(brake(8.0, R)), kind="computed: analysis/history/flux_map.py, steady state, saturated iron"), brake_loses_to_gravity_above_rad_s_at_60_deg=round(w, 1),
    other_parts_looked_at=[dict(part="two changeover relays, Omron G8PC", grams=15.2, why_not="7.6 g each, https://components.omron.com/us-en/system/files/datasheet_pdf/J275-E1.pdf, five times our limit; the closed contact's current is not on file"), dict(part="IXTT16N10D2, a switch that is on without a gate voltage", grams=19.5, why_not="6.5 g each by a search summary of the distributor's page, three needed, 64 mOhm, out of production")])
(ROOT / "analysis/assembly/brake.json").write_text(json.dumps(out, indent=1))
A, W, O = runs["standing, two legs"], runs["standing, two legs, copper at 120 C, switches worst"], runs["standing on one leg"]
# how warm the three switches get: chip to case from the sheet, then heat spreading in the board's copper from a round patch, by hand
def warm(x):
    P_ = x["heat_in_each_switch_J"] / x["seconds"]; k_, t_, c_ = 70.0, 1.6e-3, 2.45e6; a_ = 3.3e-3 / math.sqrt(math.pi); return P_ * 1.8 + P_ / (4 * math.pi * k_ * t_) * math.log(1 + 4 * k_ / c_ * x["seconds"] / (1.78 * a_ ** 2)) + P_ * 0.4e-3 / 15.0 / 3.3e-3 ** 2
WARM = {n: round(warm(x)) for n, x in runs.items()}; out["way2_latch"]["switch_warms_K"] = dict(WARM, kind="computed by hand: 1.8 K/W chip to case (sheet), board copper at 70 W/mK sideways and 15 W/mK through the vias, both assumed", pulse_limit_A=292, pulse_limit_source="https://www.infineon.com/part/BSZ075N08NS5")
(ROOT / "analysis/assembly/brake.json").write_text(json.dumps(out, indent=1))
J8, F8 = runs["already folding at 8 rad/s, knee at 60 deg"], fold["already folding at 8 rad/s, knee at 60 deg"]
if w > SPEC["speed_no_load_rad_s"]:
    first = (f"1. Less than one might fear: a knee that is already folding. At 60 degrees and 8 rad/s the joined wires give {round(brake(8.0, R))} N·m, more than the body's weight asks, so the fall is caught and ends at {J8['body_speed_at_the_end_m_s']} m/s. The switches see {J8['current_peak_A']} A for a moment (their pulse limit is 292) and warm by about {WARM['already folding at 8 rad/s, knee at 60 deg']} K. The drag is strongest, {round(max(drags))} N·m, at {pk:.1f} rad/s and fades above it, because the winding chokes on its own current; above {w:.0f} rad/s it is less than the body's weight. This is for two paths of {K['motor']['turns']} turns.\n"
             f"   A knee that feeds its own board while it folds, which we worked out for that first motor, would brake harder: {fed_T['8 rad/s']} N·m at 8 rad/s where the joined wires give {round(brake(8.0, R))}. But the same fall then ends at {F8['body_speed_at_the_end_m_s']} m/s, no softer, and it needs a program that must not miss. It stays in `brake.json` as a road not taken.")
else:
    first = (f"1. The knee is already folding fast. The drag fades with speed: at 60 degrees of knee it is less than the body's weight above {w:.1f} rad/s. Then it only softens the fall: {J8['body_speed_at_the_end_m_s']} m/s at the bottom from a start at 8 rad/s.\n"
             f"   While it folds the motor can feed its own board and brake with {fed_T['8 rad/s']} N·m at 8 rad/s, where joined wires give {round(brake(8.0, R))}; the same start then ends at {F8['body_speed_at_the_end_m_s']} m/s. One loop must never miss for more than {min(late_loop.values())} ms, and it is not written.")
note = f"""# Battery gone: can the board still join the motor wires?

Not with the parts it had. With {mass:.2f} g more it can, on paper. Nothing here was built. Numbers: `brake.json`, from `brake.py`.

**Holding the low switches on from the bus capacitor does not last.** The {round(C0*1e6)} uF on the label are {C0 * 1e6 * BC.left(48):.0f} uF at 48 V, by the maker's own curve, and hold about {out['stored_mJ_at_48V']} mJ. The gate driver alone takes 10 to 17 mA at any voltage and lets go at 8.6 V. That gives {rows['typical, encoders on']['seconds']} s as drawn, {best1} s with the encoders switched off, and {w1} s with a low battery, hot chips and an old capacitor. The knee needs {need} s. To last that long in the worst case takes about {out['way1_grams_of_capacitor_to_last_worst']} g more capacitor. And that is with nothing else on the bus. A robot that draws 100 W (assumed) empties twelve such boards in {12 * stored(48.0) / 100 * 1000:.0f} ms.

**What does it: three small extra switches, one from each motor wire to ground.** Their gates sit on one line, the brake line. A small transistor holds that line down as long as a pin of the processor tells it to. When the pin lets go, because the battery went, the processor stopped or the program asks for it, the line rises through 100 kOhm from three 10 uF capacitors that the driver kept at 13 V. The brake begins at {starts*1000:.1f} ms and is full at {full*1000:.1f} ms. Nothing has to run for it to hold.

**The order matters** (corrected 24 December, `surge.md`): first the driver's three low switches close, then the brake line rises, and only 5 ms later ENABLE falls. An earlier version of this page dropped ENABLE first. The driver may then open everything at once, the brake is not there yet, and the current in the winding goes into the rail: from 48 to over 100 V, on switches made for 80.

One thing must run for it to start in time: with only this knee's lead torn off, the capacitor would keep the driver alive for {rows['typical, encoders on']['seconds']} s, longer than the {open_s} s the knee needs to fold. So the program starts the brake when the bus falls under {TRIP:.0f} V, {notice*1000:.0f} ms after the cut while standing. The table has that delay in it.

| | typical | worst |
|---|---|---|
| holds for | {ht['seconds'] / 60:.0f} min (typical leaks assumed) | {hw['seconds']} s |
| standing on two legs, sinks in | {A['seconds']} s | {W['seconds']} s (copper at 120 C) |
| arrives at | {A['body_speed_at_the_end_m_s']} m/s | {W['body_speed_at_the_end_m_s']} m/s |
| heat in each switch | {A['heat_in_each_switch_J']} J | {W['heat_in_each_switch_J']} J |
| that warms it by about | {WARM['standing, two legs']} K | {WARM['standing, two legs, copper at 120 C, switches worst']} K |

Cost {price('100'):.2f} USD at 100. Price in watts: about {qoss:.2f} W while the drive switches, because each wire carries one more switch.

**What defeats it, first to last**
{first}
2. One leg on the ground: {O['seconds']} s and {O['body_speed_at_the_end_m_s']} m/s.
3. A cracked capacitor or a broken gate line. It fails silently, so the program must close the brake at every start, with the robot hanging or sitting, and feel for the drag.
4. Time. After {hw['seconds']} s in the worst case the knee is loose again. A robot stored without power has loose knees.

If it trips by mistake while walking, the motor drags with what the joined wires give, {round(brake(8.0, R))} N·m at 8 rad/s, up to {round(max(drags))} at {pk:.1f} rad/s: the knee does not swing on, the robot stumbles. No battery current flows. The magnets: joined at 8 rad/s the first swing reaches {SWING['first swing, joined at 8 rad/s']['A']} A and spares them up to 120 C; joined at 20 rad/s it reaches {SWING['first swing, joined at 20 rad/s']['A']} A and {SWING['first swing, joined at 20 rad/s']['share_of_magnet_past_its_knee_percent']['120 C']:.0f} % of the magnet is lost for good if it is at 120 C, none at 100 C (analysis/history/dead_knee.json).

**To settle it:** one bare motor, the three switches on a scrap board, a bench supply pulled out by hand, and a scope on the gate line at 85 C. The three switches are on the drawn board; their gate line is not routed.
"""
(ROOT / "analysis/assembly/brake.md").write_text(note); print(note)
