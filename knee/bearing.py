"""Bearings of the knee: what each one carries, how near it is to denting, and how long it lives.

    output_bearing(od_max_mm, bore_min_mm)      lightest catalogue crossed roller that fits; dict(id, mass_g, width_mm, C_N, C0_N, pitch_mm)
    knee_loads(design)                          radial, axial and tilting load on the output bearing through a walking stride and in a hard case
    crossed_roller(row, Fr, M, Fa)              maker's formula: equivalent loads, static factor
    roller_share(row, Fr, M, clearance_um)      second method: every roller as a contact spring, with clearance; hardest pressed roller, tilt
    roller_set(row)                             roller size, count and length that reproduce the maker's rating and tilt curve
    seat_heat(design, hub, seat)                fits, play and tilt from cold to hot, aluminium against bearing steel, thousands of builds
    planets(gear, walk)                         needle rows: static factor at the peak, life under the stride
    rotor(design)                               rotor bearings under magnetic pull, unbalance and mesh residue
    report(design)                              all of it

Catalogue rows (mass, C, C0) come from analysis/buyable.json, never from this file.
Units: N, Nm, mm where the name says so.
"""
from __future__ import annotations

import functools
import json
import math
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
MU0 = 4e-7 * math.pi

# Load line of the leg against the bearing, all assumed until the robot body fixes them:
ASSUME = dict(
    # sideways distance from the bearing's middle plane to the foot's centre line is foot_offset_mm in design/spec.json, see foot_offset_mm()
    lateral_force_frac=0.06,  # sideways ground force / body weight in walking. assumed: people show 0.04 to 0.07; a robot force plate would settle it
    cop_lateral_mm=12.0,      # sideways wander of the pressure point under the foot. assumed: a quarter of a 50 mm wide sole
    # landing force itself comes from knee.motion.impact, one foot after a 0.10 m drop
    people_lever_mm=42.0,     # sideways knee moment / force through the knee in people walking, computed by the motion seat from its gait dataset (17 to 20 Nm at 45 kg); a scaling, not a simulation
    hard_edge_mm=25.0,        # landing on the edge of the sole, assumed: half of a 50 mm wide sole
    hard_lateral_frac=0.07,    # sideways share of that landing force, assumed: 0.25 body weight in a 3.6 body weight landing
)


@functools.lru_cache(maxsize=1)
def catalogue():
    d = json.loads((ROOT / "analysis" / "buyable.json").read_text())
    val = lambda x: x["value"] if isinstance(x, dict) else x
    out = {}
    for r in d["items"]:
        if r.get("group") in ("output_bearing", "ball_bearing", "planet_bearing") and "rating" in r:
            q = r["dims_mm"]
            out[r["id"]] = dict(id=r["id"], group=r["group"], maker=r["maker"], mass_g=val(r["mass"]), C_N=val(r["rating"]["C_N"]), C0_N=val(r["rating"]["C0_N"]),
                                d_mm=q.get("d", q.get("Fw")), D_mm=q.get("D", q.get("Ew")), B_mm=q.get("B", q.get("Bc", q.get("C"))), pitch_mm=q.get("pitch"), source=r["rating"]["C_N"].get("source") if isinstance(r["rating"]["C_N"], dict) else None)
            if out[r["id"]]["pitch_mm"] is None:
                out[r["id"]]["pitch_mm"] = (out[r["id"]]["d_mm"] + out[r["id"]]["D_mm"]) / 2
    return out


def output_bearing(od_max_mm=72.0, bore_min_mm=0.0, C0_min_N=0.0):
    rows = [r for r in catalogue().values() if r["group"] == "output_bearing" and r["D_mm"] <= od_max_mm and r["d_mm"] >= bore_min_mm and r["C0_N"] >= C0_min_N]
    if not rows:
        raise ValueError(f"no catalogue crossed roller between bore {bore_min_mm} and outside {od_max_mm} mm with C0 {C0_min_N} N")
    r = min(rows, key=lambda q: q["mass_g"])
    return dict(r, width_mm=r["B_mm"])


def _design(design):
    if design is None:
        p = ROOT / "design" / "knee.json"
        design = json.loads(p.read_text()) if p.exists() else {}
    return design


def foot_offset_mm():
    """Design value, chosen: the shin is jogged so the foot stands 15 mm beside the bearing. 15 is used until the dial is in the file."""
    v = _spec().get("foot_offset_mm", 15.0); return float(v["value"] if isinstance(v, dict) else v)


def _spec():
    return json.loads((ROOT / "design" / "spec.json").read_text())


# ---------------------------------------------------------------- loads on the output bearing


def knee_loads(design=None, offset_mm=None):
    """Joint force through the walking stride from knee.motion, with sideways moments built on ASSUME."""
    from . import motion
    w = motion.walk(); r = motion.robot(); A = ASSUME; off = foot_offset_mm() if offset_mm is None else offset_mm
    W = r["M"] * 9.81
    F = np.linalg.norm(w["F"], axis=1)                             # ground force; the shank and foot below the knee take 3 % off, ignored on the safe side
    knee_h = r["shank"] + r["ankle"]
    up = w["F"][:, 1]
    M = up * (off + A["cop_lateral_mm"]) / 1000 + A["lateral_force_frac"] * up * knee_h
    sw = up < 1
    F[sw] = (r["m_shank"] + r["m_foot"]) * 9.81 * 1.6              # swing: hanging shank and foot with 0.6 g of inertia
    M[sw] = F[sw] * off / 1000
    Fa = A["lateral_force_frac"] * up
    P = motion.impact(case="landing")["knee_force_N"]; S = A["hard_lateral_frac"] * P          # force through the knee, not under the foot
    hard = dict(flat=dict(Fr_N=P, Fa_N=S, M_Nm=P * off / 1000),                      # foot flat, straight below its assumed offset
                people=dict(Fr_N=P, Fa_N=S, M_Nm=P * A["people_lever_mm"] / 1000),                  # people's sideways knee moment per newton, scaled up
                edge=dict(Fr_N=P, Fa_N=S, M_Nm=P * (off + A["hard_edge_mm"]) / 1000 + S * knee_h))
    return dict(Fr_N=F, Fa_N=Fa, M_Nm=M, knee_rad=w["knee"], T_s=float(w["T"]), hard=hard, kind="computed: knee.motion.walk with the sideways assumptions in knee/bearing.py ASSUME")


def crossed_roller(row, Fr, M, Fa=0.0):
    """THK cross roller ring formulas: P0 = Fr + 2 M / dp + 0.44 Fa; P = X (Fr + 2 M / dp) + Y Fa."""
    q = Fr + 2 * M / (row["pitch_mm"] / 1000)
    P0 = q + 0.44 * Fa
    hi = Fa > 1.5 * q
    P = np.where(hi, 0.67 * q + 0.67 * Fa, q + 0.45 * Fa)
    return dict(P0_N=P0, P_N=P, fs=row["C0_N"] / P0)


def swing_life_h(row, loads):
    """Life in hours of a bearing that only swings. Fatigue counts angle rolled: sum |dtheta| P^(10/3)."""
    P = crossed_roller(row, loads["Fr_N"], loads["M_Nm"], loads["Fa_N"])["P_N"]
    th = loads["knee_rad"]; d = np.abs(np.diff(np.r_[th, th[0]])) / (2 * math.pi)
    p = 10 / 3
    rev = d.sum(); Pm = (np.sum(d * P**p) / rev)**(1 / p)
    L = (row["C_N"] / Pm)**p * 1e6
    return dict(P_mean_N=float(Pm), rev_per_stride=float(rev), L10_h=float(L / rev * loads["T_s"] / 3600))


def roller_share(row, Fr, M, clearance_um=0.0, Fa=0.0, roller_d_mm=None, n=None, L_eff_mm=None):
    """Every roller as a line-contact spring (Palmgren: d = 3.84e-5 Q^0.9 / L^0.8 mm for each contact), alternate rollers at +45 and -45 degrees, rings rigid.
    Solves the five ring motions by minimum energy. clearance_um is the total radial play. Returns hardest roller load, its contact stress, tilt, sag."""
    from scipy.optimize import minimize
    dp = row["pitch_mm"]
    q = {} if roller_d_mm and n and L_eff_mm else roller_set(row)
    Dw, n, L = roller_d_mm or q["roller_d_mm"], n or q["n"], L_eff_mm or q["L_eff_mm"]
    ph = np.arange(n) * 2 * math.pi / n
    s = np.where(np.arange(n) % 2 == 0, 1.0, -1.0) / math.sqrt(2)     # axial direction cosine
    c = 1 / math.sqrt(2)
    k = 2 * 3.84e-5 / L**0.8                                            # two contacts, mm per N^0.9
    g = clearance_um / 1000 / 2 * c
    def disp(u):
        x, z, t = u                                                    # radial, axial, tilt (rad) in mm; load in the x direction, tilt about y
        # inner ring moves; a roller is pressed along its own line when the ring point moves outward and to its side
        return (x * np.cos(ph)) * c + (z + t * dp / 2 * np.cos(ph)) * s - g
    def E(v):
        u = v * np.array([1e-3, 1e-3, 1e-4])
        d = np.maximum(disp(u), 0)
        en = np.sum(d**(1 / 0.9 + 1) / k**(1 / 0.9)) / (1 / 0.9 + 1)
        return (en - Fr * u[0] - Fa * u[1] - M * 1000 * u[2])
    def dE(v):
        u = v * np.array([1e-3, 1e-3, 1e-4]); d = np.maximum(disp(u), 0); Q = (d / k)**(1 / 0.9)
        return np.array([np.sum(Q * np.cos(ph)) * c - Fr, np.sum(Q * s) - Fa, np.sum(Q * dp / 2 * np.cos(ph) * s) - M * 1000]) * np.array([1e-3, 1e-3, 1e-4])
    v = minimize(E, np.array([5.0 + clearance_um / 2, 0, 5.0]), jac=dE, method="BFGS", options=dict(gtol=1e-7, maxiter=500)).x
    u = v * np.array([1e-3, 1e-3, 1e-4])
    Q = (np.maximum(disp(u), 0) / k)**(1 / 0.9)
    qm = float(Q.max())
    pmax = math.sqrt(qm / L * 206e3 / (2 * math.pi * 0.91) * (2 / Dw))  # flat race
    # static capacity of one roller at 4,000 MPa (ISO 76, rollers)
    q0 = (4000.0**2) * 2 * math.pi * 0.91 / 206e3 * Dw / 2 * L
    res = float(np.abs(dE(v) / np.array([1e-3, 1e-3, 1e-4])).max())
    return dict(Qmax_N=qm, p_max_MPa=pmax, fs=q0 / qm, tilt_mrad=float(u[2] * 1000), radial_um=float(u[0] * 1000), rollers=n, loaded=int((Q > 0.01 * qm).sum()), residual_N=res, roller_d_mm=Dw, roller_len_mm=L)


# ---------------------------------------------------------------- what is inside the crossed roller


def _tilt_chart(): return json.loads((ROOT / "analysis" / "bearing" / "rau5005_tilt.json").read_text())


@functools.lru_cache(maxsize=None)
def _roller_set(bid):
    """No maker prints the rollers. Two published figures fix them: C0 (ISO 76: C0 = 44 (1 - Dw cos a / dp) Z L Dw cos a) gives Z L, the RAU5005 tilt curve gives Z.
    Dw = 0.4 B, assumed. The dynamic rating C is not used, so it stays a check. Other sizes keep RAU5005's packing and take L from their own C0."""
    c = math.cos(math.pi / 4)
    def ZL(r, Dw): return r["C0_N"] / (44 * (1 - Dw * c / r["pitch_mm"]) * Dw * c)
    a = catalogue()["RAU5005"]; Dw = 0.4 * a["B_mm"]; ch = _tilt_chart(); k = ch["moment_Nm"].index(10)
    err = lambda Z: abs(roller_share(a, 0, 10.0, roller_d_mm=Dw, n=Z, L_eff_mm=ZL(a, Dw) / Z)["tilt_mrad"] / ch["tilt_mrad"][k] - 1)
    Z = min(range(24, 82, 2), key=err)
    r = catalogue()[bid]
    if bid != "RAU5005":
        pack = Z * Dw / (math.pi * a["pitch_mm"]); Dw = 0.4 * r["B_mm"]; Z = int(round(pack * math.pi * r["pitch_mm"] / Dw / 2)) * 2
    return dict(roller_d_mm=Dw, n=Z, L_eff_mm=ZL(r, Dw) / Z)


def roller_set(row): return _roller_set(row["id"])


def roller_set_check():
    """Dynamic rating from ISO 281 (rollers, lambda nu 0.83) with the roller set above, against the catalogue; and the tilt curve point by point."""
    r = catalogue()["RAU5005"]; q = roller_set(r); c = math.cos(math.pi / 4); g = q["roller_d_mm"] * c / r["pitch_mm"]; ch = _tilt_chart()
    fc = 208 * .83 * g**(2 / 9) * (1 - g)**(29 / 27) / (1 + g)**.25 * (1 + (1.04 * ((1 - g) / (1 + g))**(143 / 108))**4.5)**(-2 / 9)
    C = 1.1 * fc * (q["L_eff_mm"] * c)**(7 / 9) * q["n"]**.75 * q["roller_d_mm"]**(29 / 27)
    return dict(rollers=q, C_model_N=C, C_catalogue_N=r["C_N"], tilt=[dict(M_Nm=m, maker_mrad=t, model_mrad=roller_share(r, 0, m)["tilt_mrad"]) for m, t in zip(ch["moment_Nm"], ch["tilt_mrad"])])


# ---------------------------------------------------------------- heat


ALPHA = {"7075": 23.4e-6, "bearing": 12.5e-6, "steel": 11.5e-6, "ti64": 8.6e-6}      # 1/K, handbook; maker uses 11.5e-6 for the rings, which adds 10 % to every movement
MODULUS = {"7075": (71.5e3, .33), "bearing": (206e3, .3), "steel": (206e3, .3), "ti64": (114e3, .34)}
ISO286 = {   # um. shafts 30 to 50 mm, holes 50 to 80 mm. secondary charts of ISO 286-2 (roymech.co.uk, simplybearings.co.uk, machiningcharts.com); K6 M6 N6 worked out by the ISO 286-1 rule
    "shaft": {"f6": (-41, -25), "g5": (-20, -9), "g6": (-25, -9), "h5": (-11, 0), "js5": (-5.5, 5.5), "k5": (2, 13)},
    "hole": {"H6": (0, 19), "H7": (0, 30), "J6": (-6, 13), "K6": (-15, 4), "M6": (-24, -5), "N6": (-33, -14), "P6": (-45, -26)}}


FITS = dict(hub="f6", seat="N6")      # our choice, argued in analysis/bearing/heat.md: g5 with J6 runs 24 um tight at 80 C and leaves the outer ring 36 to 64 um loose


def press(d_mm, inner, outer, delta_um):
    """Lame press fit on diameter d, inner = (bore, material), outer = (outside diameter, material), interference on the diameter (arrays welcome). Pressure MPa and how much the free faces move, um."""
    dl = np.maximum(delta_um, 0.0); di, (Ei, vi) = inner[0], MODULUS[inner[1]]; do, (Eo, vo) = outer[0], MODULUS[outer[1]]; d = d_mm
    p = dl / 1000 / d / (((d * d + di * di) / (d * d - di * di) - vi) / Ei + ((do * do + d * d) / (do * do - d * d) + vo) / Eo)
    return dict(p_MPa=p, bore_um=-2000 * p * di / Ei / (1 - (di / d)**2), outside_um=2000 * p * do / Eo / ((do / d)**2 - 1), hoop_outer_MPa=p * (do**2 + d**2) / (do**2 - d**2))


def seat_heat(design=None, hub=None, seat=None, hub_mat="7075", seat_mat="7075", temps=(-10.0, 25.0, 50.0, 80.0), hub_shift_um=0.0, matched_um=None, n=20000, seed=3):
    """Play of the output bearing from cold to hot, for n builds drawn evenly inside the tolerances.

    hub, seat    ISO classes, or (low, high) in um against 50 and 61 mm; None reads hub_fit and seat_fit of mech.output_bearing, else FITS. All sizes are at 20 C.
    matched_um   None = parts as they come. A number = the builder measures play, bores and seats and grinds the hub so the play at the hottest temperature is
                 `matched_um` (give the middle of the target), with +-2 um of grinding and measuring error.
    Returns per temperature: hub interference, seat interference (minus = loose), play on the diameter (minus = preload), free tilt either way, each as 1 in 100 low, median, 1 in 100 high.
    Heat is taken as even through hub, bearing and housing; a hub cooler than the housing opens the play again by about 0.5 um per K."""
    d = _design(design); B = d["mech"]["output_bearing"]; row = catalogue()[B["id"]]; ch = _tilt_chart(); rng = np.random.default_rng(seed)
    hub, seat = hub or B.get("hub_fit", FITS["hub"]), seat or B.get("seat_fit", FITS["seat"])
    di, D, dp = row["d_mm"], row["D_mm"], row["pitch_mm"]
    lim = lambda x, k: ISO286[k][x] if isinstance(x, str) else x
    U = lambda ab: rng.uniform(ab[0], ab[1], n)
    s_hub, s_seat, bore, out, c0 = U(lim(hub, "shaft")) + hub_shift_um, U(lim(seat, "hole")), U(ch["bore_tolerance_um"]), U(ch["outside_tolerance_um"]), U(ch["radial_clearance_C0_um"])
    ri, ro = dp - 0.7 * roller_set(row)["roller_d_mm"], dp + 0.7 * roller_set(row)["roller_d_mm"]                      # mean race diameters of the two thin rings
    hub_bore, wall = 24.4, d["gear"]["stage2"]["od_mm"] + 3.9                                                               # carrier hub bore and housing outside, cad/layout.py r_hub2 and r_front
    def at(T, hubsize):
        k = T - 20
        i = hubsize - bore + 1000 * di * (ALPHA[hub_mat] - ALPHA["bearing"]) * k; o = out - s_seat - 1000 * D * (ALPHA[seat_mat] - ALPHA["bearing"]) * k
        a, b = press(di, (hub_bore, hub_mat), (ri, "bearing"), i), press(D, (ro, "bearing"), (wall, seat_mat), o)
        return i, o, c0 - a["outside_um"] + b["bore_um"], a, b
    if matched_um is not None:                                                                                                   # grind the hub to this build's own numbers
        T = max(temps); lo, hi = np.full(n, -60.0), np.full(n, 60.0)
        for _ in range(40):
            m = (lo + hi) / 2; pl = at(T, m)[2]; lo = np.where(pl > matched_um, m, lo); hi = np.where(pl > matched_um, hi, m)
        s_hub = (lo + hi) / 2 + rng.uniform(-2, 2, n)
    q = lambda x: [float(v) for v in np.quantile(x, (.01, .5, .99))]
    rows = []
    for T in temps:
        i, o, pl, a, b = at(T, s_hub)
        rows.append(dict(T_C=T, hub_interference_um=q(i), seat_interference_um=q(o), play_um=q(pl), free_tilt_mrad=q(np.maximum(pl, 0) / dp), hub_pressure_MPa=q(a["p_MPa"]), ring_hoop_MPa=q(a["hoop_outer_MPa"])))
    return dict(hub=hub, seat=seat, hub_mat=hub_mat, seat_mat=seat_mat, matched_um=matched_um, hub_size_um=q(s_hub), rows=rows)


def wobble(design=None, heat=None):
    """Output tilt under the hardest instant of a walking stride, mrad, at the play each temperature leaves; free tilt either way is in seat_heat."""
    d = _design(design); row = catalogue()[d["mech"]["output_bearing"]["id"]]; heat = heat or seat_heat(d); lo = knee_loads(d)
    k = int(np.argmax(crossed_roller(row, lo["Fr_N"], lo["M_Nm"], lo["Fa_N"])["P0_N"])); L = [float(lo[a][k]) for a in ("Fr_N", "M_Nm", "Fa_N")]
    out = []
    for r in heat["rows"]:
        w = [roller_share(row, L[0], L[1], c, L[2]) for c in r["play_um"]]
        out.append(dict(T_C=r["T_C"], play_um=r["play_um"], tilt_mrad=[x["tilt_mrad"] for x in w], hardest_roller_N=[x["Qmax_N"] for x in w], fs=[x["fs"] for x in w]))
    return dict(load=dict(Fr_N=L[0], M_Nm=L[1], Fa_N=L[2]), rows=out)


# ---------------------------------------------------------------- planets and rotor


def planets(gear_row, ev=None, walk_T=None, walk_w=None, T_s=1.0, bearing_ids=(None, None)):
    """Needle rows. Without a catalogue id they are full complement rows sized in knee.gear; C from ISO 281 for radial rollers."""
    from . import gear
    ev = ev or gear.evaluate(gear_row)
    out = {}
    T0 = gear_row["T_peak_Nm"] if "T_peak_Nm" in gear_row else _spec()["peak_torque_Nm"]
    i2 = 1 + gear_row["stage2"]["z_ring"] / gear_row["stage2"]["z_sun"]
    for tag, step in (("stage1", i2), ("stage2", 1.0)):
        if tag not in ev:
            continue
        d, s = ev[tag], gear_row[tag]
        Dw, Dp, Z, L = d["needle_d_mm"], d["pin_d_mm"] + d["needle_d_mm"], d["needles"], d["face_mm"] - 1.5
        x = Dw / Dp
        fc = 208 * x**(2 / 9) * (1 - x)**(29 / 27) / (1 + x)**0.25 * (1 + (1.04 * ((1 - x) / (1 + x))**(143 / 108))**4.5)**(-2 / 9) / 2.0
        C = 1.1 * fc * L**(7 / 9) * Z**0.75 * Dw**(29 / 27) * 2 * 0.61    # ISO 281 form, reduced by lambda-nu 0.61 for a full row without ribs
        r = dict(F_peak_N=d["Fpin_N"], C0_N=d["C0_N"], fs_peak=d["C0_N"] / d["Fpin_N"], C_N=C, pin_stress_MPa=d["pin_bend_MPa"])
        if walk_T is not None:
            F = d["Fpin_N"] * np.abs(walk_T) / T0
            w = np.abs(walk_w) * step * s["z_ring"] / s["z_planet"]      # planet on its pin
            dt = T_s / len(F); rev = np.sum(w) * dt / (2 * math.pi); p = 10 / 3
            Fm = (np.sum(w * F**p) / np.sum(w))**(1 / p)
            r |= dict(F_mean_N=float(Fm), L10_h=float((C / Fm)**p * 1e6 / rev * T_s / 3600))
        out[tag] = r
    return out


FE_OVER_HAND = 1.63       # computed: 521 N/mm by finite elements over 320 by this formula, on layout one (18 mm stack, 0.5 mm gap); the version 2 motor gives 1.37 (398 N/mm). The higher one is used, and only while pull.json belongs to another motor


def magnetic_pull_N_per_mm(motor, B_rms_T=0.83):
    """Sideways pull of an off-centre rotor per mm of offset. For the motor in design/knee.json: the finite element figure in analysis/assembly/pull.json (it holds near the centre, up to about 0.1 mm).
    Any other motor: pi r L B_rms^2 / (mu0 g_eff) with the magnets counted as air, scaled by how far that formula misses the same finite element run. B_rms 0.83 T: computed by knee.em, see analysis/history/side_pull.json."""
    hand = lambda m: math.pi * (m["rotor_od_mm"] / 2 + m["gap_mm"] / 2) * m["stack_mm"] * 1e-6 * B_rms_T**2 / (MU0 * (m["gap_mm"] + m["magnet_t_mm"] / 1.05) / 1000) / 1000
    try:
        fe = json.loads((ROOT / "analysis" / "assembly" / "pull.json").read_text()); ours = _design(None)["motor"]
        fresh = abs(fe["stack_mm"] - ours["stack_mm"]) < 1e-6 and abs(fe["gap_mm"] - ours["gap_mm"]) < 1e-6          # the file must belong to the motor now in design/knee.json
    except (OSError, KeyError):
        fresh = False
    return fe["stiffness_N_per_mm"] * hand(motor) / hand(ours) if fresh else FE_OVER_HAND * hand(motor)


def drag(design=None, mu=0.01, play_um=None):
    """Drag of the output bearing, Nm. Loaded part: mu times the roller forces of the stride at the pitch radius. Tight part: rollers squeezed when heat or cold eats the play; both rings give, the outer one free in its seat.
    mu 0.01 for crossed rollers, assumed; a turning test of the bearing alone settles it."""
    d = _design(design); row = catalogue()[d["mech"]["output_bearing"]["id"]]; q = roller_set(row); n, dp = q["n"], row["pitch_mm"]; lo = knee_loads(d); c = math.cos(math.pi / 4)
    P = crossed_roller(row, lo["Fr_N"], lo["M_Nm"], lo["Fa_N"])["P_N"]; loaded = mu * float(np.mean(P)) * dp / 2000
    def squeeze(play):
        if play >= 0: return 0.0
        a, b = 0.0, 3000.0
        for _ in range(60):                                          # roller force whose own flattening plus the hoop stretch of the outer ring uses up the missing play
            m = (a + b) / 2; flat = 2 * (2 * 3.84e-5 * m**0.9 / q["L_eff_mm"]**0.8) / c; hoop = 2 * (n * m * c / (math.pi * dp)) * (dp / 2 + 1.3)**2 / (206e3 * row["B_mm"] * 2.15)
            a, b = (a, m) if (flat + hoop) * 1000 > -play else (m, b)
        return a
    tight = lambda play: mu * n * squeeze(play) * dp / 2000
    rows = [dict(T_C=r["T_C"], median_Nm=tight(r["play_um"][1]), worst_1pct_Nm=tight(r["play_um"][0]), roller_N=squeeze(r["play_um"][0])) for r in seat_heat(d)["rows"]] if play_um is None else [dict(play_um=play_um, Nm=tight(play_um), roller_N=squeeze(play_um))]
    return dict(mu=mu, loaded_walk_mean_Nm=loaded, tight=rows)


def race_pressure(ev, T_frac=1.0):
    """Pressure between the hardest needle and the planet's own bore, MPa: 5 F / Z on the hardest needle, face less 1.5 mm in contact."""
    out = {}
    for t in ("stage1", "stage2"):
        if t in ev:
            d = ev[t]; Q = 5 * d["Fpin_N"] * T_frac / d["needles"]; out[t] = math.sqrt(Q / (d["face_mm"] - 1.5) * 206e3 / (2 * math.pi * .91) * (2 / d["needle_d_mm"] - 2 / d["planet_bore_mm"]))
    return out


def rotor(design=None, offset_mm=0.05, rotor_mass_g=130.0, walk_w=None, span_mm=9.0, arm_mm=6.0):
    """Two small ball bearings on the first sun's shaft. Loads: pull at the stated offset, weight with 3 g of shock, unbalance G2.5, mesh residue of 10 % of one planet force."""
    d = _design(design); mo, g = d["motor"], d["gear"]
    row = catalogue()[d["mech"]["rotor_bearing"]["id"]]
    pull = magnetic_pull_N_per_mm(mo) * offset_mm
    from . import gear
    ev = gear.evaluate(g, _spec()["peak_torque_Nm"])
    w_max = _spec()["speed_no_load_rad_s"] * g["ratio"]
    unb = rotor_mass_g / 1000 * 2.5e-3 * w_max
    tag = "stage1" if "stage1" in ev else "stage2"
    mesh = 0.10 * ev[tag]["Ft_N"]
    peak = pull + 3 * 9.81 * rotor_mass_g / 1000 + unb + mesh
    share = 0.5 + arm_mm / span_mm                                       # the rotor's centre of mass hangs outside the pair
    P = share * peak
    out = dict(bearing=row["id"], pull_N=pull, weight_shock_N=3 * 9.81 * rotor_mass_g / 1000, unbalance_N=unb, mesh_residue_N=mesh, hardest_bearing_N=P, fs=row["C0_N"] / P)
    if walk_w is not None:
        n = float(np.mean(np.abs(walk_w)) * g["ratio"] / (2 * math.pi))
        Pm = share * (pull + 9.81 * rotor_mass_g / 1000 + 0.2 * mesh)
        out |= dict(P_walk_N=Pm, L10_h=(row["C_N"] / Pm)**3 * 1e6 / n / 3600)
    return out


def report(design=None):
    from . import gear, motion
    d = _design(design); sp = _spec()
    lo = knee_loads(d); row = catalogue()[d["mech"]["output_bearing"]["id"]]
    k = int(np.argmax(crossed_roller(row, lo["Fr_N"], lo["M_Nm"], lo["Fa_N"])["P0_N"]))
    pk = {a: float(lo[a][k]) for a in ("Fr_N", "Fa_N", "M_Nm")}
    h = lo["hard"]
    w = motion.walk()
    g = dict(d["gear"]); g.setdefault("T_peak_Nm", sp["peak_torque_Nm"])
    out = dict(output=dict(id=row["id"], walk_peak=pk | {a: float(v) for a, v in crossed_roller(row, pk["Fr_N"], pk["M_Nm"], pk["Fa_N"]).items()}, life=swing_life_h(row, lo),
                           hard={n: x | {a: float(v) for a, v in crossed_roller(row, x["Fr_N"], x["M_Nm"], x["Fa_N"]).items()} | dict(rollers=roller_share(row, x["Fr_N"], x["M_Nm"], 0.0, x["Fa_N"])) for n, x in h.items()},
                           rollers=roller_set_check(), heat=(ht := seat_heat(d)), wobble=wobble(d, ht),
                           share_walk=roller_share(row, pk["Fr_N"], pk["M_Nm"], 0.0, pk["Fa_N"]), share_walk_loose=roller_share(row, pk["Fr_N"], pk["M_Nm"], 15.0, pk["Fa_N"])),
               drag=drag(d), race_MPa_at_peak=race_pressure(gear.evaluate(g)), planets=planets(g, None, w["knee_id"], w["knee_rate"], w["T"]), rotor=rotor(d, walk_w=w["knee_rate"]))
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, default=float))
