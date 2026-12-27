#!/usr/bin/env python3
"""The governing numbers by hand: closed forms only, no mesh, no solver, nothing imported from knee/.
Written 2026-12-24 before any solver result existed, so it can disagree with them.
  python analysis/hand/hand.py            prints the sheet for design/knee.json
  hand.sheet(design, spec) -> dict        used by check.sh to compare with the codes
Every constant below is a textbook value and says which."""
import json, math, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]

RHO20, ALPHA = 1.724e-8, 0.00393          # published: IACS copper, ohm m and 1/K at 20 C
RHO_CU, CP_CU = 8960.0, 385.0             # published: copper density and specific heat
MU_R = 1.05                               # published: sintered NdFeB recoil permeability, typical
BR20 = {"N42SH": 1.30, "N45SH": 1.35, "N48H": 1.40, "N48SH": 1.40, "N50H": 1.43, "N50SH": 1.43, "N52": 1.45, "N52H": 1.45, "N52SH": 1.45, "N45UH": 1.35, "N42UH": 1.30, "N38EH": 1.24, "N42EH": 1.30}
                                          # published typical remanence by grade, middle of the usual maker range
ALPHA_BR = -0.0011                        # published: per K, NdFeB SH class
ZE = 190.0                                # sqrt(MPa), steel on steel

def winding_factor(slots, poles):
    """Fundamental winding factor of a double-layer tooth-coil winding, from the star of slots."""
    q, p = slots, poles // 2
    em = [(k * 360.0 * p / q) % 360 for k in range(q)]
    span = math.sin(math.pi * p / q)      # pitch factor of a coil round one tooth
    tot = 0j
    for a in em:                          # each tooth goes to the phase band it lies in, reversed when opposite
        s = int(((a + 30) % 360) // 60)   # six 60-degree bands
        d = math.radians(a - 60 * s)
        tot += complex(math.cos(d), math.sin(d))
    return abs(tot) / q * abs(span)

def motor(m, magnet_C, copper_C):
    out = {}
    inr = m["type"] == "in"
    g, hm = m["gap_mm"], m["magnet_t_mm"]
    r_gap = (m["rotor_od_mm"] / 2 + g / 2) if inr else (m["stator_od_mm"] / 2 + g / 2)
    r_s = m["stator_id_mm"] / 2 if inr else m["stator_od_mm"] / 2        # stator face at the gap
    r_b = m["stator_od_mm"] / 2 if inr else m["stator_id_mm"] / 2        # stator back
    Q, P = m["slots"], m["poles"]
    tau_s = 2 * math.pi * r_s / Q
    gam = (m["slot_open_mm"] / g) ** 2 / (5 + m["slot_open_mm"] / g)     # Carter
    kc = tau_s / (tau_s - gam * g)
    br = BR20[m["magnet_grade"]] * (1 + ALPHA_BR * (magnet_C - 20))
    bg = br / (1 + MU_R * g * kc / hm)
    tau_p = 2 * math.pi * r_gap / P
    leak = 1 / (1 + 2 * MU_R * (g + hm) * g / (hm * tau_p))              # zigzag leak between neighbouring magnets, crude
    b1 = 4 / math.pi * bg * math.sin(m["magnet_arc"] * math.pi / 2) * leak
    kw = winding_factor(Q, P)
    depth = abs(r_b - r_s) - m["yoke_t_mm"] - m["tip_h_mm"]
    r_mid = (r_s + r_b + (-m["yoke_t_mm"] + m["tip_h_mm"]) * (1 if inr else -1)) / 2
    slot_area = (2 * math.pi * r_mid - Q * m["tooth_w_mm"]) * depth      # all slots together, mm2
    a_cu = slot_area * m["fill"] * 1e-6
    L = m["stack_mm"] * 1e-3
    coil_w = (2 * math.pi * r_mid / Q - m["tooth_w_mm"]) / 2             # one coil side
    lt = 2 * (L + 1e-3 * (m["tooth_w_mm"] + math.pi / 2 * coil_w))       # one turn: two sides, two rounded ends
    rho = RHO20 * (1 + ALPHA * (copper_C - 20))
    km = kw * r_gap * 1e-3 * L * b1 * math.sqrt(a_cu / (rho * lt))
    out.update(carter=kc, Br_T=br, Bgap_T=bg, B1_T=b1, kw=kw, copper_area_mm2=a_cu * 1e6, turn_mm=lt * 1e3,
               kM_NmPerSqrtW=km, copper_g=a_cu * lt / 2 * RHO_CU * 1e3, r_gap_mm=r_gap)
    # tooth flux density with the magnet flux a tooth collects, no load
    out["B_tooth_T"] = bg * leak * tau_s * min(1.0, m["magnet_arc"] * 1.0) / m["tooth_w_mm"] / 0.97
    out["B_yoke_T"] = bg * leak * tau_p * m["magnet_arc"] / 2 / m["yoke_t_mm"] / 0.97
    # demagnetising field of peak current is left to the codes; by hand only the slope is safe
    return out

def train(g):
    s1, s2 = g["stage1"], g["stage2"]
    i1, i2 = 1 + s1["z_ring"] / s1["z_sun"], 1 + s2["z_ring"] / s2["z_sun"]
    return i1, i2, i1 * i2

def tooth(T_sun, s, kload):
    """Sun-planet mesh by Lewis and Hertz with one load factor; returns root and flank stress in MPa."""
    m, b, z = s["m_mm"], s["face_mm"], s["z_sun"]
    r = m * z / 2e3
    ft = T_sun / (r * s["planets"]) * kload
    y = 0.154 - 0.912 / z                 # Lewis, 20 degree full depth
    sig_f = ft / (b * math.pi * y * m)
    a = math.radians(20)
    u = s["z_planet"] / z
    zh = math.sqrt(2 / (math.sin(a) * math.cos(a)))
    sig_h = ZE * zh * math.sqrt(ft / (b * m * z) * (u + 1) / u)
    return ft, sig_f, sig_h

def sheet(design, spec):
    m, g = design["motor"], design["gear"]
    i1, i2, i = train(g)
    eta = 0.98 ** 2                       # textbook: 1 to 2 per cent loss for a good planetary stage at full load
    T = spec["peak_torque_Nm"]
    hot = motor(m, spec["magnet_C"], spec["copper_limit_C"])
    cold = motor(m, 20, 20)
    Tm = T / (i * eta)
    warm = 60.0                           # assumed start of a peak from walking; the codes compute it
    mid = motor(m, spec["magnet_C"], (warm + spec["copper_limit_C"]) / 2)
    P = (Tm / mid["kM_NmPerSqrtW"]) ** 2  # no saturation: a floor for the loss
    C = cold["copper_g"] * 1e-3 * CP_CU
    F1 = tooth(Tm, g["stage1"], 1.1); F2 = tooth(Tm * i1 * 0.98, g["stage2"], 1.2)
    r2 = g["stage2"]["m_mm"] * (g["stage2"]["z_sun"] + g["stage2"]["z_planet"]) / 2e3
    pin = T / (r2 * g["stage2"]["planets"]) * 1.2
    return {"ratio": i, "motor_torque_at_peak_Nm": Tm, "kM_20C": cold["kM_NmPerSqrtW"], "kM_hot": hot["kM_NmPerSqrtW"],
            "copper_loss_at_peak_W_unsaturated": P, "copper_heat_capacity_J_per_K": C,
            "hold_s_adiabatic_unsaturated": C * (spec["copper_limit_C"] - warm) / P,
            "output_kM_20C": cold["kM_NmPerSqrtW"] * i * eta,
            "stage1_root_MPa": F1[1], "stage1_flank_MPa": F1[2], "stage2_root_MPa": F2[1], "stage2_flank_MPa": F2[2],
            "stage2_planet_pin_N": pin, "no_load_speed_at_flange_rad_s_needs_turns": None, "motor": cold}

START = {"motor": {"type": "in", "slots": 24, "poles": 28, "stator_od_mm": 77, "stator_id_mm": 54.0, "rotor_od_mm": 53.0, "rotor_id_mm": 46,
                   "gap_mm": 0.5, "magnet_t_mm": 2.2, "magnet_arc": 0.88, "magnet_grade": "N48SH", "tooth_w_mm": 3.4, "yoke_t_mm": 1.9,
                   "slot_open_mm": 1.2, "tip_h_mm": 0.8, "stack_mm": 18, "fill": 0.5},
         "gear": {"stage1": {"m_mm": 0.5, "z_sun": 21, "z_planet": 29, "z_ring": 78, "planets": 3, "face_mm": 7}, "stage2": {"m_mm": 0.8, "z_sun": 18, "z_planet": 30, "z_ring": 78, "planets": 4, "face_mm": 11}}}

if __name__ == "__main__":
    spec = json.loads((ROOT / "design/spec.json").read_text())
    f = ROOT / "design/knee.json"
    try:
        d = json.loads(f.read_text()); src = str(f.relative_to(ROOT)); s = sheet(d, spec)
    except (OSError, KeyError):
        d, src = START, "the starting guess"; s = sheet(d, spec)
    print("by hand, from", src)
    for k, v in s.items():
        if isinstance(v, dict):
            for a, b in v.items(): print(f"   {a:28s} {b:10.4g}")
        elif v is not None: print(f"{k:44s} {v:10.4g}")
