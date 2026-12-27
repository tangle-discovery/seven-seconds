"""Gear trains for the knee: sizes them, weighs them, and says how far each is from breaking.

Interface (stable):

    options(kind, ratio_target, peak_torque_Nm=140, od_limit_mm=67.2, inner_od_limit_mm=44, **kw) -> list[dict]
        candidate gears, best first (mass plus 1.5 g for each mm of length in front of the motor). Cached: call it as often as you like. Every row carries mass_g {part: g}, mass_total_g,
        front_length_mm, nested_od_mm, nested_length_mm (0 when nothing is nested), ratio, efficiency (at the peak), loss_coeff,
        drag_out_Nm, inertia_kgm2_at_motor, sf_min, sf_min_name, backlash_arcmin, stiffness_Nm_per_rad, sun_bore_max_mm.
        kind: "planetary2" "planetary1" "stepped" "wolfrom" "cycloid" "strain"
        kw:   sun_bore_min_mm=6.5   clear hole through the train (central tube outside diameter + clearance)
              ratio_tol=0.07        accepted relative ratio error
              n=6                   how many to return
              stack_mm=None         rotor bore length available to a nested first stage (None: no limit)
              material="18CrNiMo7-6"
    evaluate(gear, peak_torque_Nm=None, cycle=None) -> dict
        mass_g {part: g}, mass_total_g, length_front_mm, length_inner_mm, length_mm, od_mm, ratio,
        efficiency_peak, drag_out_Nm, loss_coeff, inertia_kgm2 (at the motor shaft), sf {name: value}, sf_min, sf_min_name,
        backlash_arcmin, stiffness_Nm_per_rad, sun_bore_max_mm, fatigue {...}
    motor_torque(ev, T_out, w_out) -> Nm at the motor for a torque and speed at the output (numpy arrays welcome), either
        direction of power flow. This is the load dependent efficiency.

Lengths in mm where the name says so, masses in grams where the name says so, otherwise SI.
Mass counts gears, carriers, pins, needles, retainers and grease. It does NOT count the housing, the output crossed roller
(bearing.output_bearing) or the rotor bearings.

How each number is found is written beside it. K factors: see K below. Allowables: see MATERIALS.
"""
from __future__ import annotations

import functools
import math

import numpy as np

STEEL = 7.83e-3   # g/mm3, case hardening steel (assumed, handbook)
ALU = 2.81e-3     # g/mm3, 7075-T6 (assumed, handbook)
E_STEEL = 206e3   # MPa
ALPHA = math.radians(20.0)
GREASE = 0.9e-3   # g/mm3

# Allowables as ISO 6336-5 names them. sFlim: nominal bending stress number, MPa (sFE = 2 x sFlim); sHlim: contact, MPa.
# yst / zst: life factor at static load (ISO 6336-2/3: 2.5 and 1.6 for case hardened, 1.6 and 1.3 for gas nitrided).
MATERIALS = {
    "18CrNiMo7-6": dict(sFlim=500.0, sHlim=1500.0, yst=2.5, zst=1.6, rho=7.83e-3, kind="assumed: ISO 6336-5 MQ case carburised and ground, 58-62 HRC"),
    "31CrMoV9 nitrided": dict(sFlim=420.0, sHlim=1250.0, yst=1.6, zst=1.3, rho=7.83e-3, kind="assumed: ISO 6336-5 MQ gas nitrided nitriding steel"),
    "42CrMo4 nitrided": dict(sFlim=370.0, sHlim=1000.0, yst=1.6, zst=1.3, rho=7.83e-3, kind="assumed: ISO 6336-5 MQ through hardened then gas nitrided"),
    "42CrMo4 QT": dict(sFlim=300.0, sHlim=760.0, yst=2.5, zst=1.6, rho=7.83e-3, kind="assumed: ISO 6336-5 MQ quenched and tempered, 300 HB"),
}
# Load factors, each a choice with a reason.
K = dict(
    KA=1.0,        # the 140 Nm is already the peak; falls are handled as their own case
    KV=1.02,       # pitch speeds stay under 3 m/s at peak torque
    KHb0=1.08,     # face load factor KHb = KHb0 + KHb2 (b/d1)^2: crowned teeth, 6 um of misalignment; analysis/structure recomputes it from carrier twist
    KHb2=0.22,
    KHa=1.05,      # transverse sharing, ISO quality 6
    Kg={3: 1.05, 4: 1.13, 5: 1.20, 6: 1.27},  # planet sharing with a floating sun: tolerances/stack.py gives 1.00, 1.09, 1.16, 1.21 for 1 build in 100 at the peak; 0.04 to 0.06 added for friction in the float
)


def khb(b, d1):
    return K["KHb0"] + K["KHb2"] * (np.asarray(b) / d1)**2


SF_MIN = dict(bend=1.25, contact=1.10)      # at the rated peak, static
OVERLOAD = 1.5       # assumed fall torque / rated peak that the teeth must live through once with a factor of 1.0; knee.motion.impact replaces it
T_WALK_FRAC = 0.45   # assumed: repeated walking and squatting peak / rated peak, seen by the same few teeth on every stride (the knee swings, it does not turn)
SF_WALK = dict(bend=1.4, contact=1.0)       # against the endurance limits at that torque
Z_LVR = 0.92         # lubricant, speed and roughness factor on the contact endurance limit, ISO 6336-2 for ground flanks (KHK's own tables sit 17 % below us without it); 1.0 at static load

# ---------------------------------------------------------------- tooth form (ISO 6336-3 method B, 20 deg, ha0 1.25, rho 0.38)


def _form(z, x, hap=1.0, haP0=1.25, rho0=0.38):
    """YF, YS for load at the outer point of single contact is folded in through Yeps; here load at the tip (YFa, YSa), external, per module 1."""
    z = np.asarray(z, float); x = np.asarray(x, float)
    E = math.pi / 4 - haP0 * math.tan(ALPHA) - (1 - math.sin(ALPHA)) * rho0 / math.cos(ALPHA)
    G = rho0 - haP0 + x
    H = 2 / z * (math.pi / 2 - E) - math.pi / 3
    th = np.full(np.broadcast(z, x).shape, math.pi / 6)
    for _ in range(30):
        th = 2 * G / z * np.tan(th) - H
    sFn = z * np.sin(math.pi / 3 - th) + math.sqrt(3) * (G / np.cos(th) - rho0)
    rhoF = rho0 + 2 * G**2 / (np.cos(th) * (z * np.cos(th)**2 - 2 * G))
    da = z + 2 * hap + 2 * x
    db = z * math.cos(ALPHA)
    aa = np.arccos(np.clip(db / da, -1, 1))
    ya = (0.5 * math.pi + 2 * x * math.tan(ALPHA)) / z + math.tan(ALPHA) - ALPHA - (np.tan(aa) - aa)
    aFa = np.tan(aa) - ya
    hF = 0.5 * ((np.cos(ya) - np.sin(ya) * np.tan(aFa)) * da - z * np.cos(math.pi / 3 - th) - math.sqrt(3) * (G / np.cos(th) - rho0))
    YF = 6 * hF * np.cos(aFa) / (sFn**2 * math.cos(ALPHA))
    L = sFn / hF
    qs = sFn / (2 * rhoF)
    YS = (1.2 + 0.13 * L) * qs ** (1 / (1.21 + 2.3 / L))
    return YF, YS


YFS_RING = 3.65  # YFa*YSa of a ring tooth. From our own finite elements (analysis/gear/tooth_fe_stage2.json, 599 and 576 MPa in two codes); the usual shortcut of ISO's basic rack would say 5
RING_MATERIAL = "31CrMoV9 nitrided"   # rings held by a cup or a housing are skived, then gas nitrided: a thin ring would warp in carburising
RING_GUIDED_MATERIAL = "18CrNiMo7-6"   # the last ring is only guided and its rim bends at every planet: nitrided it reaches 0.8 at the peak. Low pressure carburised, quenched in gas, outside ground, teeth hard skived afterwards


def _eps(z1, z2, x1, x2, aw_over_m, ring):
    """Transverse contact ratio parts (eps1: addendum of gear 1, eps2: of gear 2) for an external or internal pair with module 1."""
    ca = math.cos(ALPHA)
    a0 = (z2 - z1) / 2 if ring is True else (z1 + z2) / 2
    a0 = np.where(ring, (z2 - z1) / 2, (z1 + z2) / 2)
    caw = np.clip(a0 * ca / aw_over_m, -1, 1)
    tw = np.tan(np.arccos(caw))
    ra1 = z1 / 2 + 1 + x1; rb1 = z1 / 2 * ca
    ta1 = np.sqrt(np.maximum(ra1**2 / rb1**2 - 1, 0))
    rb2 = z2 / 2 * ca
    ra2 = np.where(ring, z2 / 2 - 1 + x2, z2 / 2 + 1 + x2)
    ta2 = np.sqrt(np.maximum(ra2**2 / rb2**2 - 1, 0))
    e1 = z1 / (2 * math.pi) * (ta1 - tw)
    e2 = np.where(ring, z2 / (2 * math.pi) * (tw - ta2), z2 / (2 * math.pi) * (ta2 - tw))
    return np.clip(e1, 0.0, 2.0), np.clip(e2, 0.0, 2.0)


def _loss_factor(z1, z2, e1, e2, ring):
    """Niemann / Ohlendorf tooth loss factor HV (ISO/TR 14179-2)."""
    u = z2 / z1
    s = np.where(ring, -1.0, 1.0)
    e = e1 + e2
    return math.pi * (u + s) / (z1 * u) * (1 - e + e1**2 + e2**2)


# ---------------------------------------------------------------- one planetary stage, everything per unit torque

MOD_FINE = (0.5, 0.6, 0.7, 0.8, 0.9, 1.0)     # 0.4 would be a few grams lighter; hard finishing an internal ring below 0.5 is a specialist job (assumed)


@functools.lru_cache(maxsize=512)
def _stage_table(od_mm, bore_min_mm, material, mods=MOD_FINE, rim_factor=1.6, n_planets=(3, 4, 5, 6), ring_wall_min=1.4):
    """All single planetary stages that fit in od_mm. Returns a dict of flat arrays; torque enters later (linear), so this is made once."""
    mat = MATERIALS[material]
    rows = []
    for m in mods:
        zr_max = int((od_mm - 2 * max(ring_wall_min, rim_factor * m) - 2.5 * m) / m)
        for zs in range(12, 61):
            for zp in range(12, 61):
                for zr in (zs + 2 * zp - 1, zs + 2 * zp, zs + 2 * zp + 1):
                    if zr > zr_max or zr < zr_max * 0.6:
                        continue
                    for N in n_planets:
                        if (zs + zr) % N:
                            continue
                        rows.append((m, zs, zp, zr, N))
    if not rows:
        return None
    A = np.array(rows, float)
    m, zs, zp, zr, N = A.T
    # centre distance: sit between the two meshes when zr != zs+2zp, share the shift
    a_sp = (zs + zp) / 2; a_pr = (zr - zp) / 2
    aw = np.maximum(a_sp, a_pr) + 0.0
    inv = lambda t: np.tan(t) - t
    al_sp = np.arccos(np.clip(a_sp * math.cos(ALPHA) / aw, -1, 1)); al_pr = np.arccos(np.clip(a_pr * math.cos(ALPHA) / aw, -1, 1))
    sum_sp = (zs + zp) * (inv(al_sp) - inv(ALPHA)) / (2 * math.tan(ALPHA))          # xs + xp
    dif_pr = (zr - zp) * (inv(al_pr) - inv(ALPHA)) / (2 * math.tan(ALPHA))          # xr - xp
    # small sun gets plus shift, planet pays for it, limited by the planet's undercut
    xs = np.clip(0.3 * (1 - zs / zp) + sum_sp / 2, -0.2, 0.5)
    xs = np.where(zs < 17, np.maximum(xs, (17 - zs) / 17 + 0.02), xs)
    xp = sum_sp - xs
    xr = xp + dif_pr
    und_p = xp - (17 - zp) / 17
    root_s = m * (zs - 2.5 + 2 * xs); root_p = m * (zp - 2.5 + 2 * xp)
    tip_p = m * (zp + 2 + 2 * xp)
    gap = 2 * aw * m * np.sin(math.pi / N) - tip_p
    ring_root = m * (zr + 2.5 + 2 * xr)
    wall = (od_mm - ring_root) / 2
    ok = (und_p > -0.03) & (gap > np.maximum(0.5, 0.6 * m)) & (root_s - bore_min_mm > 2 * np.maximum(1.0, 1.5 * m)) & (wall >= np.maximum(ring_wall_min, rim_factor * m)) & (xs < 0.62)
    e1, e2 = _eps(zs, zp, xs, xp, aw, False)
    r1, r2 = _eps(zp, zr, xp, xr, aw, True)
    eps_sp = e1 + e2; eps_pr = r1 + r2
    ok &= (eps_sp > 1.2) & (eps_pr > 1.2)
    if not ok.any():
        return None
    sel = np.flatnonzero(ok)
    g = lambda v: v[sel]
    m, zs, zp, zr, N, xs, xp, xr, aw, root_s, root_p, tip_p, ring_root, eps_sp, eps_pr, e1, e2, r1, r2 = map(
        g, (m, zs, zp, zr, N, xs, xp, xr, aw, root_s, root_p, tip_p, ring_root, eps_sp, eps_pr, e1, e2, r1, r2))
    i = 1 + zr / zs
    Kg = np.array([K["Kg"][int(n)] for n in N])
    KF = K["KA"] * K["KV"] * K["KHa"] * Kg          # face load factor joins in _faces, it depends on the face
    # tangential force per sun mesh for 1 Nm on the carrier, N
    Ft1 = 1000.0 / i / (N * m * zs / 2)
    YFs, YSs = _form(zs, xs); YFp, YSp = _form(zp, xp)
    Ye_sp = 0.25 + 0.75 / eps_sp; Ye_pr = 0.25 + 0.75 / eps_pr
    # bending stress x face, for 1 Nm: sigma = kb/b
    kb_s = Ft1 * KF / m * YFs * YSs * Ye_sp
    kb_p = Ft1 * KF / m * YFp * YSp * np.maximum(Ye_sp, Ye_pr)
    kb_r = Ft1 * KF / m * YFS_RING * Ye_pr
    guided = rim_factor >= RIM_GUIDED                            # the last ring: half its swing over 0.7, so it can stand against the same kind of limit
    if guided: kb_r = np.maximum(kb_r, Ft1 * KF * ring_swing(1.0, m, ring_root, (np.minimum(od_mm, ring_root + 2 * np.maximum(ring_wall_min, rim_factor * m)) - ring_root) / 2, N) / 2 / 0.7)
    # contact stress^2 x face, for 1 Nm
    alw_sp = np.arccos(np.clip((zs + zp) / 2 * math.cos(ALPHA) / aw, -1, 1)); alw_pr = np.arccos(np.clip((zr - zp) / 2 * math.cos(ALPHA) / aw, -1, 1))
    ZH_sp = np.sqrt(2 / (math.cos(ALPHA)**2 * np.tan(alw_sp))); ZH_pr = np.sqrt(2 / (math.cos(ALPHA)**2 * np.tan(alw_pr)))
    ZE = 189.8
    Zep_sp = np.sqrt((4 - eps_sp) / 3); Zep_pr = np.sqrt((4 - eps_pr) / 3)
    # ZB: single contact point on the pinion (small z), taken at its usual size
    M1 = 1.06
    kh_sp = (ZH_sp * ZE * Zep_sp * M1)**2 * Ft1 * KF / (m * zs) * (zp / zs + 1) / (zp / zs)
    kh_pr = (ZH_pr * ZE * Zep_pr)**2 * Ft1 * KF / (m * zp) * (zr / zp - 1) / (zr / zp)
    # losses: psi per mesh at mu = 1
    HVs = _loss_factor(zs, zp, e1, e2, False); HVr = _loss_factor(zp, zr, r1, r2, True)
    return dict(m=m, zs=zs, zp=zp, zr=zr, N=N, guided=np.full(len(m), guided), xs=xs, xp=xp, xr=xr, aw=aw * m, i=i, Ft1=Ft1, kb_s=kb_s, kb_p=kb_p, kb_r=kb_r, kh_sp=kh_sp, kh_pr=kh_pr,
                root_s=root_s, root_p=root_p, tip_p=tip_p, ring_root=ring_root, eps_sp=eps_sp, eps_pr=eps_pr, HVs=HVs, HVr=HVr, od=np.minimum(od_mm, ring_root + 2 * np.maximum(ring_wall_min, rim_factor * m)))


RIM_GUIDED = 3.5      # modules of rim under the last ring's teeth. The housing only guides that ring, so the sleeve behind it can be read as a torque sensor


RING_UNDERCUT = 1.076     # the root of the hardened ring is cut 0.075 mm under the flank before the furnace, deeper than the hard cut ever goes, so no tool touches it after: CalculiX, analysis/gear/ring2_note.json


def ring_swing(w_N_mm, m, root_d_mm, rim_mm, planets=3, load=1.0):
    """Stress swing at a ring tooth root in one turn, MPa, when the housing only guides the ring: teeth pressed at each planet, rim bent between planets until it meets the housing. Hot, loosest fit: radial gap 63 um.
    w: tangential line load without load factors times whatever factors the caller wants in. load: torque over the rated peak. Two terms as in planet_rim_range. Teeth: 772 MPa for a gripped ring at 151 N/mm, two meshes and two codes within 1.2 %.
    Rim: 0.381 so that the law meets our main finite element run, 1,683 MPa at 140 N·m and 2,341 at 210 with a 2.1 mm rim (analysis/gear/ring_rim.json; the second code reads 4 % less at both, ring_second.json).
    The housing stops the bending, so the rim counts to the first power and not squared, and the swing does not grow in step with the torque: above the peak load**-0.24 (those two runs), below it load**-0.45 up to 1.71, the free ring
    (hoop model, knee.structure.ring_guided). More planets, shorter spans: in proportion, assumed. An earlier factor of 1.1 to 1.4 on the tooth sum was wrong, see F33 in faults.md."""
    q = np.maximum(load, 1e-6); return w_N_mm * np.hypot(3.07 * RING_UNDERCUT / m, 0.381 * (root_d_mm + rim_mm) / 2 / (rim_mm * m) * 3 / planets * np.where(q > 1, q**-0.24, np.minimum(q**-0.45, 1.71)))


def planet_rim_range(w_N_mm, m, root_d_mm, rim_mm):
    """Stress range a planet tooth root sees in one turn, MPa: teeth bent one way by the sun and the other by the ring, plus the rim bending on its pin.
    Shape from theory (tooth ~ w/m, rim ~ w R/s2), the two numbers from NGSolve on six planets (analysis/gear/planet_rim.json), within 25 %."""
    R = root_d_mm / 2 - rim_mm / 2
    return w_N_mm * np.hypot(5.4 / m, 4.0 * R / rim_mm**2)


@functools.lru_cache(maxsize=65536)
def _pins_c(F, root_p, m, face, amp_max):
    best = None
    rim = max(1.1, 2.2 * m)
    dmax = root_p - 2 * rim
    for Dw in (1.0, 1.5, 2.0):
        for d in np.arange(2.5, dmax - 2 * Dw + 1e-6, 0.5):
            if planet_rim_range(F / 2 / face, m, root_p, (root_p - d) / 2 - Dw) / 2 > amp_max:
                continue
            Dpw = d + Dw
            Z = int(math.pi / math.asin(Dw / Dpw) - 0.35)
            Lwe = max(face - 1.5, 1.5)
            C0 = 44 * (1 - Dw / Dpw) * Z * Lwe * Dw           # ISO 76, radial roller bearing, full complement
            if C0 < 2.0 * F:
                continue
            Mb = F * (face + 1.0) / 8                         # pin held at both ends, load spread over the face
            for h in (0.0, 0.4, 0.55, 0.65, 0.72, 0.78):
                di = h * d
                if h and (d - di) / 2 < 1.0:
                    continue
                sb = Mb / (math.pi * (d**4 - di**4) / (32 * d))
                sov = 0.32 * F / face * (d + di) / 2 / (((d - di) / 2)**2 / 6) / 4 if h else 0.0   # ovalling of a hollow pin, line load
                if sb + sov > 700:
                    continue
                M = (math.pi / 4 * (d**2 - di**2) * (face + 5) + Z * math.pi / 4 * Dw**2 * Lwe - math.pi / 4 * (d + 2 * Dw)**2 * face) * STEEL
                if best is None or M < best[0]:
                    best = (M, float(d), Dw, Z, C0, sb + sov, float(di))
    return best


def _pins(F_pin_N, root_p, m, face, mat=None, KF=1.25):
    """Pin and full complement needle row in the planet, chosen for least mass of planet plus pin plus needles with a static factor of 2 or more
    and a rim that lives: half the root stress range at a fall under the alternating static strength (0.7 x 2.5 x sFE), and in walking under the endurance limit. Returns (pin d, needle d, count, C0, pin stress, pin bore) or None."""
    mat = mat or MATERIALS["18CrNiMo7-6"]
    amp = 0.7 * 2 * mat["sFlim"] * min(mat["yst"] / OVERLOAD, 1 / 1.3 / T_WALK_FRAC) / KF
    r = _pins_c(round(float(F_pin_N), -1), round(root_p, 2), m, round(face * 2) / 2, round(amp))
    return None if r is None else r[1:]


def _pin_given(F, face, d, Dw, di):
    """Same formulas as _pins_c for a pin and needle the design file names."""
    Dpw = d + Dw; Z = int(math.pi / math.asin(Dw / Dpw) - 0.35); Lwe = max(face - 1.5, 1.5)
    sb = F * (face + 1.0) / 8 / (math.pi * (d**4 - di**4) / (32 * d)) + (0.32 * F / face * (d + di) / 2 / (((d - di) / 2)**2 / 6) / 4 if di else 0.0)
    return float(d), float(Dw), Z, 44 * (1 - Dw / Dpw) * Z * Lwe * Dw, sb, float(di)


def _journals(F, root_p2):
    """Stepped planets: the small gear has no room for needles inside, so the planet is solid and its two ends run in needle rows in the carrier plates.
    Returns (journal d, needle d, count, C0 of both rows, stress, 0.0, row length)."""
    d = min(math.floor((root_p2 - 0.6) * 2) / 2, 9.0)
    best = None
    for Dw in (1.0, 1.5, 2.0):
        Dpw = d + Dw; Z = int(math.pi / math.asin(Dw / Dpw) - 0.35)
        L = max(3.0, 2.0 * F / 2 / (44 * (1 - Dw / Dpw) * Z * Dw))
        if L <= 9 and (best is None or L < best[6]):
            best = (d, Dw, Z, 2 * 44 * (1 - Dw / Dpw) * Z * Dw * L, 0.0, 0.0, L)
    return best


def _limits(mat):
    """Allowed root stress and contact stress squared at the rated peak: the worst of rated peak, one fall, and endless walking."""
    sFE = 2 * mat["sFlim"]
    b = min(sFE * mat["yst"] / max(SF_MIN["bend"], OVERLOAD), sFE / SF_WALK["bend"] / T_WALK_FRAC)
    h = min(mat["sHlim"] * mat["zst"] / max(SF_MIN["contact"], math.sqrt(OVERLOAD)), mat["sHlim"] * Z_LVR / SF_WALK["contact"] / math.sqrt(T_WALK_FRAC))
    return b, h * h


def _faces(t, T, mat, b_min=4.0):
    """Face width that meets the static margins at carrier torque T."""
    lim_b, lim_h = _limits(mat)
    lim_bp = 0.7 * lim_b                                  # planet teeth are bent both ways
    rm = MATERIALS[RING_GUIDED_MATERIAL if t["guided"][0] else RING_MATERIAL]; lim_rb, lim_rh = _limits(rm)
    kb = np.maximum(np.maximum(t["kb_s"] / lim_b, t["kb_r"] / lim_rb), t["kb_p"] / lim_bp)
    kh = np.maximum(t["kh_sp"] / lim_h, t["kh_pr"] / min(lim_h, lim_rh))
    b0 = np.maximum(kb, kh) * T
    d1 = t["m"] * t["zs"]
    b = b0 * 1.12
    for _ in range(4):
        b = np.minimum(b0 * khb(b, d1), 60.0)
    return np.maximum(b, b_min)


# Metal round the gears, by the rules of our own drawing (cad/layout.py, cad/parts.py). analysis/gear/mass_fit.py sets these beside the solids, part by part.
DRAWN = dict(c2_rear=2.6, c2_front=3.0, c1_rear=1.4, c1_front=2.0,    # carrier plates, mm
             brg_shoulder=26.25, brg_seat=25.0, brg_wide=5.0,          # the last carrier carries the crossed roller: shoulder and seat radius, width
             tail_r=4.0, tail_mm=23.3,                                  # tail of the first sun through the rotor bearings to the encoder
             cup_t=1.2, spigot_past=3.25, washer_t=0.3)                 # cup of the first ring, how far it reaches past the second ring, planet washers
CARRIER1 = "steel"      # as drawn. "7075" is open, see analysis/gear/mass_fit.md


def _between(r1, r2, a, R, N, n=24):
    """Area of the annulus r1 to r2 left between N circles of radius R standing at radius a: the carrier's posts."""
    r = np.linspace(r1, r2, n + 1); r = (r[1:] + r[:-1]) / 2
    half = np.arccos(np.clip((r * r + a * a - R * R) / (2 * r * a), -1, 1))
    return float(np.sum(np.maximum(2 * math.pi - 2 * N * half, 0) * r) * (r2 - r1) / n)


def _output_hub(r_in=17.3):
    """7075 ring under the crossed roller, joined to the last carrier, bored out to just inside the shank screws; 13 % goes to screw and dowel holes. Every gear type needs one."""
    return 0.87 * math.pi * (DRAWN["brg_seat"]**2 - r_in**2) * DRAWN["brg_wide"] * ALU


def _sun_tail(bore):
    """Tail of the first sun, steel: carries the rotor and runs in its bearings. Every gear type driven by a sun or an eccentric needs one."""
    r = max(DRAWN["tail_r"], bore / 2 + 0.7); return math.pi * (r**2 - (bore / 2)**2) * DRAWN["tail_mm"] * STEEL


def _stage_mass_fast(t, b, bore_s, rho=STEEL):
    """Vector mass of a stage in g: gears as true areas at the pitch circle, planets bored to a pin and needles, two carrier plates."""
    m = t["m"]
    ring = math.pi / 4 * (t["od"]**2 - (m * t["zr"])**2) * b * rho
    sun = math.pi / 4 * ((m * t["zs"])**2 - bore_s**2) * b * rho
    pl = t["N"] * math.pi / 4 * ((m * t["zp"])**2 * 0.80) * b * rho
    rc = t["aw"] + 0.35 * m * t["zp"]
    carrier = math.pi * (rc**2 - (bore_s / 2)**2) * 4.5 * ALU + t["N"] * 0.12 * (m * t["zp"])**2 * b * ALU
    return ring + sun + pl + carrier


@functools.lru_cache(maxsize=8192)
def _best_stages(T_out, od_mm, bore_min_mm, material, b_max, ilo, ihi, nbins=40, rim=1.6):
    """Lightest stage in each ratio bin between ilo and ihi."""
    t = _stage_table(od_mm, bore_min_mm, material, rim_factor=rim)
    if t is None:
        return []
    mat = MATERIALS[material]
    b = _faces(t, T_out, mat)
    b = np.maximum(b, 5.0 * t["m"])
    M = _stage_mass_fast(t, b, bore_min_mm)
    W = M + HOUSING_G_PER_MM * b
    ok = (b <= b_max) & (t["i"] >= ilo) & (t["i"] <= ihi)
    if not ok.any():
        return []
    q = np.floor((t["i"] - ilo) / (ihi - ilo + 1e-9) * nbins).astype(int)
    out = []
    for k in range(nbins):
        s = np.flatnonzero(ok & (q == k))
        if s.size:
            j = s[np.argmin(W[s])]
            out.append({key: float(v[j]) for key, v in t.items()} | dict(b=float(math.ceil(b[j] * 2) / 2), Mfast=float(M[j])))
    return out


def _stage_dict(s):
    return dict(m_mm=s["m"], z_sun=int(s["zs"]), z_planet=int(s["zp"]), z_ring=int(s["zr"]), planets=int(s["N"]), face_mm=s["b"],
                x_sun=round(s["xs"], 3), x_planet=round(s["xp"], 3), x_ring=round(s["xr"], 3), centre_mm=round(s["aw"], 4), od_mm=s["od"])


# ---------------------------------------------------------------- strain wave: catalogue rows
# Harmonic Drive component sets. Filled from the catalogue in analysis/gear/hd_rows.json when present.
STRAIN = []


def _load_strain():
    global STRAIN
    import json, pathlib
    p = pathlib.Path(__file__).resolve().parent.parent / "analysis" / "gear" / "hd_rows.json"
    if p.exists():
        STRAIN = json.loads(p.read_text())["rows"]
    return STRAIN


# ---------------------------------------------------------------- options

HOUSING_G_PER_MM = 1.5   # ranking only: each mm of train in front of the motor costs about this much 7075 wall, tube and carrier (assumed: 2 mm wall at 66 mm diameter)
KINDS = ("planetary2", "planetary1", "stepped", "wolfrom", "cycloid", "strain")
_ALIAS = {"two-stage": "planetary2", "two-stage planetary": "planetary2", "single": "planetary1", "single-stage planetary": "planetary1",
          "compound": "stepped", "3k": "wolfrom", "3K": "wolfrom", "cycloidal": "cycloid", "strain wave": "strain", "strainwave": "strain", "harmonic": "strain"}


def options(kind, ratio_target, peak_torque_Nm=140.0, od_limit_mm=None, inner_od_limit_mm=44.0, sun_bore_min_mm=6.5, ratio_tol=0.07, n=6,
            stack_mm=None, material="18CrNiMo7-6"):
    kind = _ALIAS.get(kind, kind)
    if kind not in KINDS:
        raise ValueError(f"unknown gear kind {kind!r}; use one of {KINDS}")
    if od_limit_mm is None: od_limit_mm = 76.0 if kind == "stepped" else 67.2      # in an 80 mm housing: a ring gear needs its wall and the thigh screws outside it (cad/layout.py ring2_limit), planets only have to clear the housing
    key = (kind, round(float(ratio_target) * 2) / 2, round(float(peak_torque_Nm), 1), math.floor(float(od_limit_mm) * 10 + 1e-6) / 10, math.floor(float(inner_od_limit_mm) * 2) / 2,
           round(float(sun_bore_min_mm) * 4) / 4, round(float(ratio_tol), 3), int(n), None if stack_mm is None else math.floor(float(stack_mm)), material)
    return [dict(g) for g in _options(*key)]


@functools.lru_cache(maxsize=65536)
def _options(kind, i, T, od, od_in, bore, tol, n, stack, material):
    out = {"planetary2": _opt_p2, "planetary1": _opt_p1, "stepped": _opt_stepped, "wolfrom": _opt_wolfrom, "cycloid": _opt_cycloid, "strain": _opt_strain}[kind](
        i, T, od, od_in, bore, tol, stack, material)
    scored = []
    for g in out:
        ev = evaluate(g, T)
        if ev["feasible"]:
            scored.append((ev["mass_total_g"] + HOUSING_G_PER_MM * ev["length_front_mm"], g | _summary(g, ev)))
    scored.sort(key=lambda t: t[0])
    return tuple(g for _, g in scored[:n])


def _summary(g, ev):
    """What knee/actuator.py reads from a row. mass_g by part, no output flange, no output bearing."""
    m = ev["mass_g"]
    if g["kind"].startswith("planetary"):
        q = {}
        for tag, k in (("s1", "1"), ("s2", "2")):
            if f"{tag}_sun" not in m:
                continue
            q |= {f"sun{k}": m[f"{tag}_sun"], f"planets{k}": m[f"{tag}_planets"], f"ring{k}": m[f"{tag}_ring"] + m.get(f"{tag}_ring_cup", 0.0), f"carrier{k}": m[f"{tag}_carrier"] + m.get(f"{tag}_output_hub", 0.0)}
        q["pins_bearings"] = sum(v for k, v in m.items() if k.endswith("pins_needles"))
        q["grease_retainers"] = sum(v for k, v in m.items() if k.endswith("retainers_grease"))
    else:
        q = dict(m)
    s1 = g.get("stage1")
    extra = {k: ev[k] for k in ("loss_knee_Nm", "max_input_rpm", "average_input_rpm", "repeated_ratio") if k in ev}
    return extra | dict(mass_g={k: round(v, 2) for k, v in q.items()}, mass_total_g=ev["mass_total_g"], front_length_mm=ev["length_front_mm"], nested_od_mm=s1["od_mm"] if s1 else 0.0,
                nested_length_mm=ev["length_inner_mm"], efficiency=ev["efficiency_peak"], loss_coeff=ev["loss_coeff"], drag_out_Nm=ev["drag_out_Nm"], inertia_kgm2_at_motor=ev["inertia_kgm2"],
                sf_min=ev["sf_min"], sf_min_name=ev["sf_min_name"], backlash_arcmin=ev["backlash_arcmin"], stiffness_Nm_per_rad=ev["stiffness_Nm_per_rad"], sun_bore_max_mm=ev["sun_bore_max_mm"])


def _opt_p2(i, T, od, od_in, bore, tol, stack, material):
    s2 = _best_stages(T, od, bore + 2.0, material, 16.0, 3.4, 8.5, rim=RIM_GUIDED)      # +2: the first carrier's hub does not pass, the tube does; keep a wall
    pairs = []
    for b in s2:
        T1 = round(T / b["i"] / 0.985, 1)
        need = i / b["i"]
        if not 2.8 <= need <= 9.5:
            continue
        s1 = _best_stages(T1, od_in, bore, material, 14.0 if stack is None else max(4.0, stack - 5.0), 2.8, 9.5, 48)
        for a in s1:
            r = a["i"] * b["i"]
            if abs(r / i - 1) <= tol:
                pairs.append((a["Mfast"] + b["Mfast"] + HOUSING_G_PER_MM * b["b"], a, b))
    pairs.sort(key=lambda p: p[0])
    return [dict(kind="planetary2", ratio=a["i"] * b["i"], T_peak_Nm=T, material=material, sun_bore_mm=bore, stage1=_stage_dict(a), stage2=_stage_dict(b)) for _, a, b in pairs[:24]]


def _opt_p1(i, T, od, od_in, bore, tol, stack, material):
    s = _best_stages(T, od, bore, material, 25.0, max(2.8, i * (1 - tol)), i * (1 + tol) + 1e-6, 12, rim=RIM_GUIDED)
    return [dict(kind="planetary1", ratio=b["i"], T_peak_Nm=T, material=material, sun_bore_mm=bore, stage2=_stage_dict(b)) for b in s]


def _stepped_rim(w, m2, zr, N, mat):
    """Rim that lets the guided ring of the stepped type live through the overload, mm. w: line load with its factors at the rated peak."""
    room = (2 * 0.7 * 2 * mat["sFlim"] * mat["yst"] / OVERLOAD / w)**2 - (3.07 * RING_UNDERCUT / m2)**2
    if room <= 0: return 99.0
    k = 0.381 * 3 / N / m2 / math.sqrt(room); return max(1.6, 1.6 * m2, k * m2 * (zr + 2.5) / 2 / (1 - k / 2))


def _opt_stepped(i, T, od, od_in, bore, tol, stack, material):
    """Sun meshes the large planet, the small planet (same shaft) meshes the fixed ring, carrier is the output. i = 1 + zp1 zr / (zs zp2)."""
    mat = MATERIALS[material]
    out = []
    for m2 in (0.7, 0.8, 0.9, 1.0):
        zr_max = int((od - 2 * max(1.6, 1.6 * m2) - 2.5 * m2) / m2)
        for zr in range(int(zr_max * 0.5), zr_max + 1):
            for zp2 in range(13, 22):
                a = m2 * (zr - zp2) / 2
                for m1 in (0.5, 0.6, 0.7, 0.8):
                    S = round(2 * a / m1)
                    if abs(2 * a / m1 - S) > 0.35:
                        continue
                    for zs in range(max(13, int(math.ceil((bore + 2.5 * m1 + 3.0) / m1))), 30):
                        zp1 = S - zs
                        if zp1 < 20:
                            continue
                        r = 1 + zp1 * zr / (zs * zp2)
                        if abs(r / i - 1) > tol:
                            continue
                        for N in (3, 4):
                            if 2 * a * math.sin(math.pi / N) - m1 * (zp1 + 2) < 0.6 or m1 * (zp1 + 2) / 2 + a > od / 2 - 0.4:
                                continue
                            # assembly: planets can be clocked one by one when made as a pressed pair, so only equal spacing is asked of the ring and sun together
                            Kg = K["Kg"][N]; KF = K["KV"] * 1.15 * K["KHa"] * Kg
                            # moment balance on the planet: Fs rp1 = Fr rp2
                            Fs = 1000 * T / N / a * (m2 * zp2) / (m1 * zp1 + m2 * zp2); Fr = 1000 * T / N / a - Fs
                            YF1, YS1 = _form(zs, max(0.0, (17 - zs) / 17)); YF2, YS2 = _form(zp2, max(0.1, (17 - zp2) / 17))
                            lim, lh = _limits(mat)
                            b1 = max(Fs * KF / m1 * float(YF1 * YS1) * 0.72 / lim, (2.5 * 189.8 * 0.9 * 1.06)**2 * Fs * KF / (m1 * zs) * (zp1 / zs + 1) / (zp1 / zs) / lh, 4.0)
                            b2 = max(Fr * KF / m2 * float(YF2 * YS2) * 0.70 / (lim), (2.5 * 189.8 * 0.88)**2 * Fr * KF / (m2 * zp2) * (zr / zp2 - 1) / (zr / zp2) / lh, 4.0)
                            if b1 > 16 or b2 > 18:
                                continue
                            b1, b2 = math.ceil(b1 * 2) / 2, math.ceil(b2 * 2) / 2
                            rim = _stepped_rim(Fr * KF / b2, m2, zr, N, mat)      # its ring is guided too when the same gauge sleeve reads it
                            if m2 * (zr + 2.5) + 2 * rim > od: continue
                            W = N * (m1 * zp1)**2 * b1 * 0.6 + ((m2 * (zr + 2.5) + 2 * rim)**2 - (m2 * zr)**2) * b2 + N * (m2 * zp2)**2 * b2 * 0.8
                            out.append((W, dict(kind="stepped", ratio=r, T_peak_Nm=T, material=material, sun_bore_mm=bore, planets=N, centre_mm=a, od_mm=od,
                                                m1_mm=m1, z_sun=zs, z_p1=zp1, b1_mm=b1, m2_mm=m2, z_p2=zp2, z_ring=zr, b2_mm=b2, ring_rim_mm=round(rim, 2), Fs_N=Fs, Fr_N=Fr)))
    out.sort(key=lambda t: t[0])
    return [g for _, g in out[:20]]


def _opt_wolfrom(i, T, od, od_in, bore, tol, stack, material):
    """3K: sun drives stepped planets, ring 1 fixed, ring 2 is the output. i = (1 + zr1/zs) / (1 - zr1 zp2 / (zp1 zr2))."""
    mat = MATERIALS[material]
    out = []
    for m in (0.6, 0.7, 0.8):
        zmax = int((od - 2 * max(1.6, 1.6 * m) - 2.5 * m) / m)
        for zr1 in range(int(zmax * 0.8), zmax + 1):
            for zp1 in range(16, 34):
                zs = zr1 - 2 * zp1
                if zs < 13 or m * (zs - 2.5) < bore + 2.4:
                    continue
                for d2 in (-3, -2, -1, 1, 2, 3):
                    zp2 = zp1 + d2
                    for e2 in (0, -1, 1):
                        zr2 = zr1 + d2 + e2                      # same centre distance with profile shift
                        if zr2 > zmax:
                            continue
                        den = 1 - zr1 * zp2 / (zp1 * zr2)
                        if abs(den) < 1e-6:
                            continue
                        r = (1 + zr1 / zs) / den
                        if abs(abs(r) / i - 1) > tol:
                            continue
                        for N in (3, 4, 5, 6):
                            if (zs + zr1) % N or (abs(zr2 - zr1)) % N:
                                continue
                            a = m * (zs + zp1) / 2
                            if 2 * a * math.sin(math.pi / N) - m * (max(zp1, zp2) + 2) < 0.6:
                                continue
                            Kg = K["Kg"][N]; KF = K["KV"] * 1.15 * K["KHa"] * Kg
                            Fr2 = 1000 * T / (N * m * zr2 / 2)
                            Fs = 1000 * T / abs(r) / 0.8 / (N * m * zs / 2)
                            Fr1 = Fr2 * zp2 / zp1 + Fs
                            YF, YS = _form(min(zp1, zp2), 0.0)
                            lim, lh = _limits(mat); lim *= 0.7
                            u = zr2 / zp2
                            fb = lambda F: max(F * KF / m * float(YF * YS) * 0.7 / lim, (2.5 * 189.8 * 0.88)**2 * F * KF / (m * zp2) * (u - 1) / u / lh, 4.0)
                            b1, b2 = (math.ceil(fb(F) * 2) / 2 for F in (Fr1, Fr2))
                            if b1 + b2 > 34:
                                continue
                            W = (od**2 - (m * zr1)**2) * (b1 + b2) + N * (m * zp1)**2 * (b1 + b2) * 0.8
                            out.append((W, dict(kind="wolfrom", ratio=abs(r), sense=1 if r > 0 else -1, T_peak_Nm=T, material=material, sun_bore_mm=bore, planets=N, centre_mm=a, od_mm=od, m_mm=m,
                                                z_sun=zs, z_p1=zp1, z_p2=zp2, z_ring1=zr1, z_ring2=zr2, b1_mm=b1, b2_mm=b2, Fr1_N=Fr1, Fr2_N=Fr2, Fs_N=Fs)))
    out.sort(key=lambda t: t[0])
    return [g for _, g in out[:20]]


def _opt_cycloid(i, T, od, od_in, bore, tol, stack, material):
    """Two discs 180 deg apart, fixed ring pins, output pins through holes. ratio = lobes."""
    zc = int(round(i))
    zp = zc + 1
    Rp = od / 2 - 3.5
    out = []
    for rrp in (1.0, 1.25, 1.5, 2.0):
        for K1 in (0.5, 0.6, 0.7, 0.8):
            e = K1 * Rp / zp
            if 2 * Rp * math.sin(math.pi / zp) < 2 * rrp + 0.4:
                continue
            # smallest curvature of the lobe flank must stay convex enough
            rho0 = abs(_cyc_rho_min(Rp, rrp, e, zp))
            if rho0 < 0.3:
                continue
            for bd in (5.0, 6.0, 7.0, 8.0, 10.0):
                out.append(dict(kind="cycloid", ratio=float(zc), T_peak_Nm=T, material=material, sun_bore_mm=bore, od_mm=od, lobes=zc, pins=zp, Rp_mm=Rp, r_pin_mm=rrp,
                                ecc_mm=e, disc_mm=bd, discs=2, out_pins=8, Rw_mm=0.60 * Rp, r_out_pin_mm=2.5))
    return out


def _cyc_rho_min(Rp, rrp, e, zp):
    ph = np.linspace(0.02, math.pi, 200)
    K1 = e * zp / Rp
    S = 1 + K1**2 - 2 * K1 * np.cos(ph)
    rho = Rp * S**1.5 / (K1 * (1 + zp) * np.cos(ph) - (1 + zp * K1**2)) + rrp
    conv = rho[rho < 0]
    return float(np.min(np.abs(rho)))


def _opt_strain(i, T, od, od_in, bore, tol, stack, material):
    rows = STRAIN or _load_strain()
    out = []
    for r in rows:
        if abs(r["ratio"] / i - 1) <= max(tol, 0.12) and r["od_mm"] <= od + 0.5 and r["momentary_Nm"] >= T * 0.999:
            out.append(dict(kind="strain", ratio=float(r["ratio"]), T_peak_Nm=T, material="catalogue", sun_bore_mm=bore, od_mm=r["od_mm"], row=dict(r)))
    return out


# ---------------------------------------------------------------- evaluate

W_REF = 8.0         # rad/s at the output: the speed where loss_coeff is quoted (design/spec.json speed_at_peak_rad_s)
LUBE = dict(XL=0.8, eta_mPas=90.0, Ra_um=0.4)   # assumed: PAO grease at 60 C, ground flanks


def _k_loss():
    """Measured over predicted mesh loss: one tuning point, the MIT dynamometer line, kept in analysis/gear/outside.json. 1.9 until that file exists."""
    import json, pathlib
    p = pathlib.Path(__file__).resolve().parent.parent / "analysis" / "gear" / "outside.json"
    try:
        return float(json.loads(p.read_text())["K_LOSS"]["value"])
    except (OSError, KeyError, ValueError):
        return 1.9


K_LOSS = _k_loss()


def mu_mesh(Ft_N, b_mm, v_ms, rho_mm, lube=None):
    """Mean mesh friction, Schlenk / ISO/TR 14179-2 form: 0.048 (Fbt/b / (vSC rhoC))^0.2 eta^-0.05 Ra^0.25 XL."""
    q = LUBE if lube is None else lube
    vs = np.maximum(2 * v_ms * math.sin(ALPHA), 0.02)
    f = np.maximum(Ft_N / math.cos(ALPHA) / b_mm, 5.0)
    return 0.048 * (f / (vs * rho_mm))**0.2 * q["eta_mPas"]**-0.05 * q["Ra_um"]**0.25 * q["XL"]


NEXT_SUN_R = 8.0    # mm, second sun in the bore of the first carrier's front plate; a middling value, 1 mm changes the plate by 0.8 g
MU_NEEDLE = 0.004   # assumed: full complement needle row


BEARING_DRAG_NM = 0.18   # output crossed roller under the walking stride, computed by knee.bearing.drag at mu 0.01 (assumed). One build in 100 adds 0.4 to 0.8 when heat or cold has eaten the play


def evaluate(gear, peak_torque_Nm=None, cycle=None):
    T = float(peak_torque_Nm if peak_torque_Nm is not None else gear.get("T_peak_Nm", 140.0))
    ev = {"planetary2": _ev_planetary, "planetary1": _ev_planetary, "stepped": _ev_stepped, "wolfrom": _ev_wolfrom, "cycloid": _ev_cycloid, "strain": _ev_strain}[gear["kind"]](gear, T)
    ev["kind"] = gear["kind"]; ev["ratio"] = gear["ratio"]
    if not gear["kind"].startswith("planetary"):                             # what the drawing of the nested train taught us and every other type needs as well
        ev["mass_g"] |= dict(output_hub=float(_output_hub())) | ({} if gear["kind"] == "strain" else dict(input_tail=float(_sun_tail(gear["sun_bore_mm"]))))
    if gear.get("output_bearing", True): ev["drag_out_Nm"] += BEARING_DRAG_NM        # bought gearheads in analysis/gear/outside.py switch it off
    ev["mass_total_g"] = float(sum(ev["mass_g"].values()))
    k = min(ev["sf"], key=ev["sf"].get)
    ev["sf_min"], ev["sf_min_name"] = float(ev["sf"][k]), k
    ev["efficiency_peak"] = T / (T * (1 + ev["loss_coeff"]) + ev["drag_out_Nm"])
    ev["feasible"] = ev.get("feasible", True) and ev["sf_min"] >= 0.98
    if cycle is not None:
        ev["fatigue"] = fatigue(gear, ev, cycle)
    return ev


def motor_torque(ev, T_out, w_out):
    """Torque at the motor (Nm) for output torque and speed, both arrays or numbers. Loss = drag + loss_coeff |T|, against the motion. A strain wave row also has loss_knee_Nm: below it the loss torque stays constant."""
    T_out = np.asarray(T_out, float); w = np.asarray(w_out, float)
    s = np.tanh(w / 0.05)
    return (T_out + s * (ev["drag_out_Nm"] + ev["loss_coeff"] * np.maximum(np.abs(T_out), ev.get("loss_knee_Nm", 0.0)))) / ev["ratio"]


def _peak():
    import json, pathlib
    try: return float(json.loads((pathlib.Path(__file__).resolve().parent.parent / "design" / "spec.json").read_text())["peak_torque_Nm"])
    except OSError: return 140.0


def _stage_eval(s, T, material, bore, last, tag, w_c=W_REF, lube=None, guided=False, load=1.0):
    """One simple planetary stage with carrier torque T (Nm). Returns masses, sf, loss, inertia pieces."""
    mat = MATERIALS[material]
    m, zs, zp, zr, N, b = s["m_mm"], s["z_sun"], s["z_planet"], s["z_ring"], s["planets"], s["face_mm"]
    xs, xp, xr, a, od = s["x_sun"], s["x_planet"], s["x_ring"], s["centre_mm"], s["od_mm"]
    i = 1 + zr / zs
    Ft = 1000 * T / i / (N * m * zs / 2)
    KF = K["KA"] * K["KV"] * float(khb(b, m * zs)) * K["KHa"] * K["Kg"][N]
    aw = a / m
    e1, e2 = (float(v) for v in _eps(zs, zp, xs, xp, aw, False)); r1, r2 = (float(v) for v in _eps(zp, zr, xp, xr, aw, True))
    Yes, Yer = 0.25 + 0.75 / (e1 + e2), 0.25 + 0.75 / (r1 + r2)
    (YFs, YSs), (YFp, YSp) = _form(zs, xs), _form(zp, xp)
    q = Ft * KF / (b * m)
    sig = dict(sun=q * float(YFs * YSs) * Yes, planet=q * float(YFp * YSp) * max(Yes, Yer), ring=q * YFS_RING * Yer)
    rim_ring = (od / m - (zr + 2.5 + 2 * xr)) / 2                 # modules
    ca = math.cos(ALPHA)
    al1 = math.acos(min(1.0, (zs + zp) / 2 * ca / aw)); al2 = math.acos(min(1.0, (zr - zp) / 2 * ca / aw))
    sH1 = math.sqrt(2 / (ca**2 * math.tan(al1))) * 189.8 * math.sqrt((4 - e1 - e2) / 3) * 1.06 * math.sqrt(Ft * KF / (m * zs * b) * (zp / zs + 1) / (zp / zs))
    sH2 = math.sqrt(2 / (ca**2 * math.tan(al2))) * 189.8 * math.sqrt((4 - r1 - r2) / 3) * math.sqrt(Ft * KF / (m * zp * b) * (zr / zp - 1) / (zr / zp))
    sFE = 2 * mat["sFlim"] * mat["yst"]; sHG = mat["sHlim"] * mat["zst"]; rm = MATERIALS[(s.get("ring_material") or RING_GUIDED_MATERIAL) if guided else RING_MATERIAL]
    root_p = m * (zp - 2.5 + 2 * xp); root_s = m * (zs - 2.5 + 2 * xs)
    Fpin = 2 * Ft * K["Kg"][N]
    pin = _pins(Fpin / load, root_p, m, b, mat, KF / K["Kg"][N]) if "pin_d_mm" not in s else _pin_given(Fpin, b, s["pin_d_mm"], s.get("needle_d_mm", 1.5), s.get("pin_bore_mm", 0.0))
    sf = {f"{tag}_bend_sun": sFE / sig["sun"], f"{tag}_bend_planet": 0.7 * sFE / sig["planet"], f"{tag}_bend_ring": 2 * rm["sFlim"] * rm["yst"] / sig["ring"],
          f"{tag}_contact_sun": sHG / sH1, f"{tag}_contact_ring": min(sHG, rm["sHlim"] * rm["zst"]) / sH2}
    feasible = pin is not None
    if pin is None:
        pin = (3.0, 1.0, 12, 1.0, 9999.0, 0.0)
    d, Dw, Z, C0, sb, dpi = pin
    if "pin_d_mm" not in s: sb *= load                            # pins are chosen for the rated peak and then carry whatever comes
    sf[f"{tag}_planet_bearing_static"] = C0 / Fpin
    ring_range = 0.0
    if guided:                                                    # the root goes from pushed to pulled at every planet: judged like a planet's, half the swing against 0.7 of the pulsating limit, nothing gained from the push being larger
        ring_range = float(ring_swing(Ft * KF / b, m, m * (zr + 2.5 + 2 * xr), rim_ring * m, N, load)); sf[f"{tag}_bend_ring"] = min(sf[f"{tag}_bend_ring"], 0.7 * 2 * rm["sFlim"] * rm["yst"] / (ring_range / 2))
    rho = mat["rho"]
    bore_p = d + 2 * Dw
    rim_range = float(planet_rim_range(Ft * KF / b, m, root_p, (root_p - bore_p) / 2))
    sf[f"{tag}_planet_rim"] = 0.7 * 2 * mat["sFlim"] * mat["yst"] / (rim_range / 2)
    M = {}
    M["sun"] = math.pi / 4 * ((m * (zs + 2 * xs))**2 - bore**2) * (b + 1.0) * rho
    M["planets"] = N * math.pi / 4 * ((m * (zp + 2 * xp))**2 - bore_p**2) * b * rho
    M["ring"] = math.pi / 4 * (od**2 - (m * (zr + 2 * xr))**2) * (b + 1.0) * rho
    q = DRAWN; front, rear = (q["c2_front"], q["c2_rear"]) if last else (q["c1_front"], q["c1_rear"]); tip_p, tip_s = m * (zp + 2 + 2 * xp) / 2, m * (zs + 2 + 2 * xs) / 2
    M["pins_needles"] = N * (math.pi / 4 * (d**2 - dpi**2) * (b + front + rear + 0.7) + Z * math.pi / 4 * Dw**2 * (b - 0.4) + 2 * math.pi / 4 * ((bore_p + 1.0)**2 - d**2) * q["washer_t"]) * rho
    plate = 3.0 if last else 2.2
    holes = N * math.pi / 4 * d**2 * (front + rear - 0.4); hub = tip_s + 0.45
    if last:                                                                        # 7075, with the seat of the crossed roller
        Rc = a + d / 2 + 1.6; hf = max(bore / 2 + 1.0, a - d / 2 - 1.3); Rf = max(Rc, q["brg_shoulder"])
        M["carrier"] = (math.pi * (Rc**2 - max(hub, a - d / 2 - 1.5)**2) * rear + math.pi * (Rf**2 - hf**2) * front - holes + _between(a - 1.0, min(Rc, Rf, q["brg_shoulder"]), a, tip_p + 0.6, N) * (b + 0.7)) * ALU
        M["output_hub"] = _output_hub()
    else:                                                                           # one floating part with the next sun, which plugs into the front plate by its own teeth
        Rc = a + d / 2 + 1.6
        M["carrier"] = (math.pi * (Rc**2 - NEXT_SUN_R**2) * front + math.pi * (Rc**2 - 6.35**2) * rear - holes + _between(a - 0.8, Rc, a, tip_p + 0.45, N) * (b + 0.7)) * (rho if CARRIER1 == "steel" else ALU)
        M["sun"] += _sun_tail(bore); M["ring"] += math.pi / 4 * (od**2 - (m * (zr + 2 * xr))**2) * 1.5 * rho
    M["retainers_grease"] = 1.5 + 0.25 * math.pi / 4 * ((m * zr)**2 - (m * zs)**2) * b * 0.25 * GREASE
    length = b + 2 * plate + 1.2
    # losses
    HVs, HVr = float(_loss_factor(zs, zp, e1, e2, False)), float(_loss_factor(zp, zr, r1, r2, True))
    v = w_c * zr / zs * m * zs / 2000                                    # pitch line speed relative to the carrier
    sa = math.sin(ALPHA)
    rho_s = 0.5 * m * sa * zs * zp / (zs + zp); rho_r = 0.5 * m * sa * zp * zr / (zr - zp)
    mus, mur = float(mu_mesh(max(Ft, 1.0), b, v, rho_s, lube)), float(mu_mesh(max(Ft, 1.0), b, v, rho_r, lube))
    loss = zr / (zs + zr) * (mus * HVs + mur * HVr) * K_LOSS
    # needle friction: moment mu F d/2 per planet, planet speed relative to carrier per carrier speed = zr/zp
    loss += MU_NEEDLE * N * Fpin * (d / 2000) * (zr / zp) / T if T else 0.0
    # stiffness, Nm/rad at this stage's carrier: tooth pairs 14 to 20 N/(mm um) ISO 6336-1; pins and bearings in series
    cg = 13.0 * (0.75 * (e1 + e2) / 1.0 + 0.25) * 0.85
    kt = cg * b * 1e6 * 0.5                                 # sun and ring mesh in series seen by the planet centre is 4x half of one; see note below
    kpin = 1.2e8 * (b / 10)                                   # N/m, pin bending + needle row + carrier seat, assumed
    kc = 1 / (1 / (2 * kt * 2) + 1 / kpin)
    k_stage = N * kc * (a / 1000)**2 * ca**2
    # backlash: play per mesh at the pitch circle in mm (quality 6, thinned teeth), carrier angle with the sun held
    j = 0.018 + 0.012 * m
    back = 2 * j / (2 * a)                                    # rad at the carrier
    # inertia about the axis for the carrier-side assembly and sun, kg m2
    J_sun = 0.5 * M["sun"] * ((m * zs / 2)**2 + (bore / 2)**2) * 1e-9
    m_orb = (M["planets"] + M["pins_needles"]) * 1e-3
    J_car = 0.5 * M["carrier"] * (Rc**2 + hub**2) * 1e-9 + m_orb * (a * 1e-3)**2
    J_spin = 0.5 * M["planets"] * ((m * zp / 2)**2 + (bore_p / 2)**2) * 1e-9 * (zr / zp)**2
    det = dict(Ft_N=Ft, Fpin_N=Fpin, sigma_F_MPa=sig, sigma_H_sun_MPa=sH1, sigma_H_ring_MPa=sH2, eps_sun=e1 + e2, eps_ring=r1 + r2, pin_d_mm=float(d), pin_bore_mm=dpi, needle_d_mm=Dw, needles=Z,
               C0_N=C0, pin_bend_MPa=sb, planet_bore_mm=float(bore_p), HV=HVs + HVr, mu=(mus, mur), face_mm=b, rim_mm=(root_p - bore_p) / 2, rim_range_MPa=rim_range, ring_rim_modules=rim_ring, ring_range_MPa=ring_range)
    return M, sf, loss, k_stage, back, J_sun, J_car + J_spin, length, root_s - 2 * max(1.0, 1.5 * m), feasible, det


def _ev_planetary(g, T):
    bore = g["sun_bore_mm"]
    mats = g["material"]
    s2 = g["stage2"]
    i2 = 1 + s2["z_ring"] / s2["z_sun"]
    M2, sf, l2, k2, b2, Js2, Jc2, L2, bmax2, ok2, d2 = _stage_eval(s2, T, mats, bore + (2.0 if "stage1" in g else 0.0), True, "s2", guided=g.get("ring_guided", True), load=T / (g.get("T_peak_Nm") or _peak()))
    M2["ring"] += math.pi / 4 * (s2["od_mm"]**2 - (s2["od_mm"] - 3)**2) * 3.0 * STEEL        # spigot and torque spline to the housing
    mass = {f"s2_{k}": v for k, v in M2.items()}
    out = dict(stage2=d2)
    drag = 0.10 + 0.004 * T**0.5 * 0       # Nm at the output: lip seal and churning, assumed
    if "stage1" in g:
        s1 = g["stage1"]
        i1 = 1 + s1["z_ring"] / s1["z_sun"]
        T1 = T / i2 * (1 + l2)
        M1, sf1, l1, k1, b1, Js1, Jc1, L1, bmax1, ok1, d1 = _stage_eval(s1, T1, mats, bore, False, "s1", W_REF * i2, load=T / (g.get("T_peak_Nm") or _peak()))
        # 7075 cup that holds the first ring inside the rotor and reaches out to the housing past the second ring
        ro1 = s1["od_mm"] / 2 + DRAWN["cup_t"]
        M1["ring_cup"] = (math.pi * ((s2["od_mm"] / 2 + DRAWN["spigot_past"])**2 - ro1**2) * DRAWN["cup_t"] * 1.1 + math.pi * (ro1**2 - (s1["od_mm"] / 2)**2) * (s1["face_mm"] + 2.5)) * ALU
        mass |= {f"s1_{k}": v for k, v in M1.items()}
        sf |= sf1
        loss = (1 + l1) * (1 + l2) - 1
        Kt = 1 / (1 / k2 + 1 / (k1 * i2**2))
        back = b2 + b1 / i2
        J = Js1 + (Jc1 + Js2) / i1**2 + Jc2 / (i1 * i2)**2
        drag += 0.02 * i2 * 0.5 + 0.0015 * i1 * i2
        out |= dict(length_front_mm=L2, length_inner_mm=L1, length_mm=L1 + L2, stage1=d1, sun_bore_max_mm=min(bmax1, bmax2), feasible=ok1 and ok2, bearing_note="")
    else:
        loss = l2; Kt = k2; back = b2; J = Js2 + Jc2 / i2**2; mass["s2_sun"] += _sun_tail(bore)
        drag += 0.0015 * i2
        out |= dict(length_front_mm=L2, length_inner_mm=0.0, length_mm=L2, sun_bore_max_mm=bmax2, feasible=ok2)
    return out | dict(mass_g={k: float(v) for k, v in mass.items()}, sf={k: float(v) for k, v in sf.items()}, loss_coeff=float(loss), drag_out_Nm=float(drag), od_mm=s2["od_mm"],
                      stiffness_Nm_per_rad=float(Kt), backlash_arcmin=float(math.degrees(back) * 60), inertia_kgm2=float(J))


def _ev_stepped(g, T):
    mat = MATERIALS[g["material"]]; rho = mat["rho"]
    N, a, od, bore = g["planets"], g["centre_mm"], g["od_mm"], g["sun_bore_mm"]
    m1, zs, zp1, b1, m2, zp2, zr, b2 = (g[k] for k in ("m1_mm", "z_sun", "z_p1", "b1_mm", "m2_mm", "z_p2", "z_ring", "b2_mm"))
    sc = T / g["T_peak_Nm"]; Fs, Fr = g["Fs_N"] * sc, g["Fr_N"] * sc
    KF = K["KV"] * 1.15 * K["KHa"] * K["Kg"][N]
    lim = 2 * mat["sFlim"] * mat["yst"]; lh = mat["sHlim"] * mat["zst"]
    x1 = max(0.0, (17 - zs) / 17); x2 = max(0.1, (17 - zp2) / 17)
    s1 = Fs * KF / (m1 * b1) * float(np.prod(_form(zs, x1))) * 0.72; s2 = Fr * KF / (m2 * b2) * float(np.prod(_form(zp2, x2))) * 0.70
    sr = Fr * KF / (m2 * b2) * YFS_RING * 0.70; rim = g.get("ring_rim_mm", max(1.6, 1.6 * m2)); swing = float(ring_swing(Fr * KF / b2, m2, m2 * (zr + 2.5), rim, N)) if g.get("ring_guided", True) else 0.0
    h1 = 2.5 * 189.8 * 0.9 * 1.06 * math.sqrt(Fs * KF / (m1 * zs * b1) * (zp1 / zs + 1) / (zp1 / zs)); h2 = 2.5 * 189.8 * 0.88 * math.sqrt(Fr * KF / (m2 * zp2 * b2) * (zr / zp2 - 1) / (zr / zp2))
    Fpin = (Fs + Fr) * K["Kg"][N]
    pin = _journals(Fpin, m2 * (zp2 - 2.5 + 2 * x2))
    ok = pin is not None
    d, Dw, Z, C0, sb, dpi, Lj = pin or (3.0, 1.0, 12, 1.0, 9999.0, 0.0, 4.0)
    plate = Lj + 1.0
    sf = dict(bend_sun=lim / s1, bend_planet_small=lim / s2, bend_ring=min(lim / sr, 0.7 * lim / max(swing / 2, 1e-9)), contact_sun=lh / h1, contact_ring=lh / h2, planet_bearing_static=C0 / Fpin)
    bore_p = 0.0
    Rc = a + d / 2 + Dw + 2.0
    M = dict(sun=math.pi / 4 * ((m1 * zs)**2 - bore**2) * (b1 + 1) * rho,
             planets=N * rho * math.pi / 4 * (((m1 * zp1)**2 * 0.62 - bore_p**2) * b1 + ((m2 * zp2)**2 - bore_p**2) * b2),
             ring=math.pi / 4 * ((m2 * (zr + 2.5) + 2 * rim)**2 - (m2 * zr)**2) * (b2 + 4) * rho,
             pins_needles=N * 2 * (math.pi / 4 * d**2 * (Lj + 1) + Z * math.pi / 4 * Dw**2 * Lj + math.pi * (d + 2 * Dw + 1) * 1.0 * Lj) * rho,
             carrier=(math.pi * (Rc**2 - (bore / 2 + 1)**2) * 2 * plate * 0.8 + N * 40 * (b1 + b2)) * ALU, retainers_grease=5.0)
    # ring side is where most of the loss is; the carrier frame ratio i0 = -(i-1)
    e = 1.55
    HV1 = math.pi * (zp1 / zs + 1) / zp1 * 0.55; HV2 = math.pi * (zr / zp2 - 1) / zr * 0.6
    loss = 0.085 * K_LOSS * (HV1 + HV2) * (g["ratio"] - 1) / g["ratio"] + MU_NEEDLE * N * Fpin * d / 2000 * (zr / zp2) / max(T, 1e-9)
    cg = 15.0 * 1e6
    kc = 1 / (1 / (cg * b2 * ((m1 * zp1 + m2 * zp2) / (m1 * zp1))**2) + 1 / (cg * b1 * ((m1 * zp1 + m2 * zp2) / (m2 * zp2))**2) + 1 / 1.5e8)
    j1, j2 = 0.018 + 0.012 * m1, 0.018 + 0.012 * m2
    back = (j2 * m1 * zp1 + j1 * m2 * zp2) / (m1 * zp1 + m2 * zp2) / a + (0.01) / a
    J = 0.5 * M["sun"] * ((m1 * zs / 2)**2) * 1e-9 + (M["planets"] * (a**2 + 0.5 * (m1 * zp1 / 2)**2 * (zr / zp2)**2) + M["carrier"] * Rc**2 / 2) * 1e-9 / g["ratio"]**2
    L = b1 + b2 + 1.5 + 2 * plate + 1.0
    return dict(mass_g={k: float(v) for k, v in M.items()}, sf={k: float(v) for k, v in sf.items()}, loss_coeff=float(loss), drag_out_Nm=0.10 + 0.002 * g["ratio"], od_mm=od, length_front_mm=L, length_inner_mm=0.0, length_mm=L,
                stiffness_Nm_per_rad=float(N * kc * (a / 1000)**2 * 0.88), backlash_arcmin=float(math.degrees(back) * 60), inertia_kgm2=float(J), sun_bore_max_mm=m1 * (zs - 2.5 + 2 * x1) - 2 * max(1.0, 1.5 * m1), feasible=ok,
                detail=dict(Fpin_N=Fpin, pin_d_mm=float(d), sigma_F_MPa=dict(sun=s1, planet=s2, ring=sr), sigma_H_MPa=(h1, h2)))


def _ev_wolfrom(g, T):
    mat = MATERIALS[g["material"]]; rho = mat["rho"]
    N, a, od, bore, m = g["planets"], g["centre_mm"], g["od_mm"], g["sun_bore_mm"], g["m_mm"]
    zs, zp1, zp2, zr1, zr2, b1, b2 = (g[k] for k in ("z_sun", "z_p1", "z_p2", "z_ring1", "z_ring2", "b1_mm", "b2_mm"))
    i = g["ratio"]
    # efficiency from the basic train: planets fixed frame, meshes ring1/p1 and p2/ring2 carry the recirculating power
    HVe = lambda z1, z2: math.pi * (z2 / z1 - 1) / z2 * 0.62
    eta0 = 1 - 0.085 * K_LOSS * (HVe(zp1, zr1) + HVe(zp2, zr2))
    i0 = zr1 * zp2 / (zp1 * zr2)
    # ring2 output driven by the carrier with ring1 fixed: eta = (1 - i0)/(1 - i0*eta0^w)
    w = -1 if i0 < 1 else 1
    eta_c2 = (1 - i0) / (1 - i0 * eta0**w) if i0 < 1 else (i0 - 1) / (i0 / eta0 - 1)
    eta_c2 = abs(eta_c2)
    eta_s = 1 - zr1 / (zs + zr1) * 0.085 * K_LOSS * math.pi * (zp1 / zs + 1) / zp1 * 0.55
    # the sun meshes the same planets, only part of the power crosses the slow meshes twice; this simple product is the conservative end
    eta = min(0.97, eta_c2 * eta_s)
    sc = T / g["T_peak_Nm"]; Fr1, Fr2, Fs = (g[k] * sc for k in ("Fr1_N", "Fr2_N", "Fs_N"))
    KF = K["KV"] * 1.15 * K["KHa"] * K["Kg"][N]
    lim = 2 * mat["sFlim"] * mat["yst"]; lh = mat["sHlim"] * mat["zst"]
    Yp = float(np.prod(_form(min(zp1, zp2), 0.0))) * 0.7
    u = zr2 / zp2
    Fpin = max(abs(Fr1 + Fr2), abs(Fr1 - Fr2)) * 0.36 + Fs           # the ring forces nearly cancel tangentially, radial parts add: 2 F tan20
    pin = _pins(Fpin, m * (min(zp1, zp2) - 2.5), m, b1 + b2)
    ok = pin is not None
    d, Dw, Z, C0, sb, dpi = pin or (3.0, 1.0, 12, 1.0, 9999.0, 0.0)
    sf = dict(bend_planet1=0.7 * lim * m * b1 / (Fr1 * KF * Yp), bend_planet2=0.7 * lim * m * b2 / (Fr2 * KF * Yp), bend_ring=lim * m * b2 / (Fr2 * KF * YFS_RING * 0.7),
              contact_ring2=lh / (2.5 * 189.8 * 0.88 * math.sqrt(Fr2 * KF / (m * zp2 * b2) * (u - 1) / u)), contact_ring1=lh / (2.5 * 189.8 * 0.88 * math.sqrt(Fr1 * KF / (m * zp1 * b1) * (zr1 / zp1 - 1) / (zr1 / zp1))),
              planet_bearing_static=C0 / Fpin)
    bore_p = d + 2 * Dw
    M = dict(sun=math.pi / 4 * ((m * zs)**2 - bore**2) * (b1 + 1) * rho, planets=N * rho * math.pi / 4 * ((m * (zp1 + zp2) / 2)**2 - bore_p**2) * (b1 + b2 + 1),
             ring_fixed=math.pi / 4 * (od**2 - (m * zr1)**2) * (b1 + 3) * rho, ring_output=math.pi / 4 * (od**2 - (m * zr2)**2) * (b2 + 3) * rho,
             pins_needles=N * (math.pi / 4 * (d**2 - dpi**2) * (b1 + b2 + 5) + Z * math.pi / 4 * Dw**2 * (b1 + b2 - 2)) * rho,
             carrier=math.pi * ((a + d / 2 + 2)**2 - (bore / 2 + 1)**2) * 4.0 * 0.8 * ALU, retainers_grease=5.0)
    kt = 15e6 * min(b1, b2)
    Kt = N * kt / 2 * (m * zr2 / 2000)**2 * 0.6
    j = 0.018 + 0.012 * m
    back = 2 * j / (m * zr2 / 2)
    J = 0.5 * M["sun"] * ((m * zs / 2)**2) * 1e-9 + (M["planets"] + M["carrier"]) * a**2 * 1.4e-9 / (1 + zr1 / zs)**2
    L = b1 + b2 + 1.0 + 4.0 + 1.2
    return dict(mass_g={k: float(v) for k, v in M.items()}, sf={k: float(v) for k, v in sf.items()}, loss_coeff=float(1 / eta - 1), drag_out_Nm=0.10 + 0.002 * i, od_mm=od, length_front_mm=L, length_inner_mm=0.0, length_mm=L,
                stiffness_Nm_per_rad=float(Kt), backlash_arcmin=float(math.degrees(back) * 60), inertia_kgm2=float(J), sun_bore_max_mm=m * (zs - 2.5) - 2 * max(1.0, 1.5 * m), feasible=ok, detail=dict(Fpin_N=Fpin, eta_carrier_to_ring=eta_c2))


def _ev_cycloid(g, T):
    mat = MATERIALS[g["material"]]; rho = STEEL
    Rp, rrp, e, zp, zc, bd, od, bore = g["Rp_mm"], g["r_pin_mm"], g["ecc_mm"], g["pins"], g["lobes"], g["disc_mm"], g["od_mm"], g["sun_bore_mm"]
    K1 = e * zp / Rp
    Td = 0.55 * T * 1000                                          # per disc, 10% unequal sharing
    ph = np.linspace(0.05, math.pi - 0.05, 160)
    S = 1 + K1**2 - 2 * K1 * np.cos(ph)
    share = np.sin(ph) / np.sqrt(S)
    # only part of the half ring carries load because of clearance: 0.7 of the ideal count
    Fmax = 4 * Td / (K1 * zc * Rp) / 0.7
    F = Fmax * share
    rho_c = Rp * S**1.5 / (K1 * (1 + zp) * np.cos(ph) - (1 + zp * K1**2)) + rrp
    kap = np.maximum(1 / rrp + 1 / rho_c * -1 * -1, 1e-3)
    kap = np.abs(1 / rrp - 1 / np.where(np.abs(rho_c) < 1e-6, 1e-6, -rho_c) * -1)
    sH = np.sqrt(F / bd * kap * E_STEEL / (2 * math.pi * (1 - 0.09)))
    sHmax = float(sH.max())
    Rw, rw, no = g["Rw_mm"], g["r_out_pin_mm"], g["out_pins"]
    Fw = 4 * Td / (Rw * no) / 0.8
    sHw = math.sqrt(Fw / bd * (1 / rw - 1 / (rw + e)) * E_STEEL / (2 * math.pi * 0.91))
    Mpin = Fw * (bd + 1.5) * 0.5; sbw = Mpin / (math.pi * (2 * rw)**3 / 32)
    Fb = math.hypot(Td / (e * zc) * 1.0, Fmax * zp / 4 * K1 * 0.6)  # eccentric bearing: torque part and separating part
    db_in = bore + 8 + 2 * e
    # needle row on the eccentric
    Dw, Dpw = 2.5, db_in + 2.5
    Z = int(math.pi * Dpw / Dw * 0.8); C0 = 44 * (1 - Dw / Dpw) * Z * (bd - 1) * Dw
    lh = mat["sHlim"] * mat["zst"]
    sf = dict(contact_ring_pin=lh / sHmax, contact_output_pin=lh / sHw, output_pin_bending=1100 / sbw, eccentric_bearing_static=C0 / Fb)
    area = math.pi * ((Rp - rrp)**2 - (Dpw / 2 + 1.25 + 1.0)**2) - no * math.pi * (rw + e)**2
    M = dict(discs=2 * area * bd * rho, ring_pins=zp * math.pi * rrp**2 * (2 * bd + 3) * rho, ring_body=math.pi * ((od / 2)**2 - (Rp - 0.2 * rrp)**2) * (2 * bd + 4) * 0.8 * STEEL,
             eccentric=math.pi / 4 * (db_in**2 - bore**2) * (2 * bd + 2) * rho * 0.75, eccentric_bearings=2 * math.pi / 4 * ((Dpw + Dw)**2 - (Dpw - Dw)**2) * bd * rho * 0.7,
             output_pins=no * math.pi * rw**2 * (2 * bd + 9) * rho, carriers=2 * math.pi * ((Rw + rw + 2.5)**2 - (bore / 2 + 3)**2) * 3.2 * ALU, counterweight=6.0, retainers_grease=5.0)
    # sliding pins (no rollers): mu 0.05 on output pins, 0.03 effective on ring pins
    loss = 0.05 * 4 * e / (math.pi * Rw) * zc * 0.5 * 1.0 * 0.5 + 0.03 * 4 * rrp * (zc + 1) / (K1 * zc * Rp) * 0.6 + 0.002 * Fb * Dpw / 2 * (zc + 1) / Td
    L = 2 * bd + 1.5 + 6.4 + 1.0
    k = 1.0 / (1 / (0.35 * zp / 2 * 2.5e8 * (bd / 7) * 2 * (Rp * 0.45e-3)**2) + 1 / (no / 2 * 1.0e8 * (Rw * 1e-3)**2 * 2))
    J = 0.5 * M["eccentric"] * (db_in / 2)**2 * 1e-9 + M["discs"] * e**2 * 1e-9 + 0.5 * M["eccentric_bearings"] * (Dpw / 2)**2 * 1e-9 + 0.5 * M["discs"] * Rp**2 * 0.6e-9 / zc**2
    return dict(mass_g={k_: float(v) for k_, v in M.items()}, sf={k_: float(v) for k_, v in sf.items()}, loss_coeff=float(loss), drag_out_Nm=0.10 + 0.006 * zc, od_mm=od, length_front_mm=L, length_inner_mm=0.0, length_mm=L,
                stiffness_Nm_per_rad=float(k), backlash_arcmin=1.5, inertia_kgm2=float(J), sun_bore_max_mm=bore, feasible=area > 0 and Rw + rw + e + 1.2 < Rp - rrp - 2 * e and Rw - rw - e > Dpw / 2 + 1.25 + 1.2,
                detail=dict(sH_max_MPa=sHmax, sH_out_pin_MPa=sHw, F_pin_N=Fmax, F_ecc_N=Fb, C0_N=C0))


def _ev_strain(g, T):
    r = g["row"]
    M = {"component_set": r["mass_g"], "wave_generator_hub_bolts_grease": 0.08 * r["mass_g"] + 6.0}
    sf = dict(momentary_peak=r["momentary_Nm"] / T, ratcheting=r.get("ratchet_Nm", 1e9) / T)
    # The maker's compensation curve (Ke 0.79 at half load, 0.47 at a fifth) says the loss is a constant torque up to rated load, then grows with load:
    # loss = (1/eta - 1) * max(T, T_rated).
    eta = r.get("eta", 0.74); c = 1 / eta - 1
    return dict(mass_g=M, sf=sf, loss_coeff=c, drag_out_Nm=0.0, loss_knee_Nm=r["rated_Nm"], max_input_rpm=r["max_input_rpm"], average_input_rpm=r["average_input_rpm"], od_mm=r["od_mm"], length_front_mm=r["length_mm"], length_inner_mm=0.0, length_mm=r["length_mm"],
                stiffness_Nm_per_rad=r["K2_Nm_per_rad"], backlash_arcmin=0.0, lost_motion_arcmin=1.0, inertia_kgm2=r["J_kgm2"], sun_bore_max_mm=r.get("bore_mm", 0.0), feasible=True, repeated_ratio=r["repeated_Nm"] / T)


# ---------------------------------------------------------------- true tooth shapes


def _inv(t):
    return np.tan(t) - t


def tooth_half(z, m, x, internal=False, hap=1.0, haP0=1.25, rho0=0.38, thin_mm=0.0, tip_cut_mm=0.0, n=40):
    """One half of a tooth as points (mm), tooth centred on +y, from the middle of the root to the tip.
    External: hobbed or ground with a rack, the fillet is the true trochoid. Internal: involute with a round root fillet of 0.3 m.
    thin_mm: tooth thinning at the pitch circle (backlash)."""
    r = m * z / 2; rb = r * math.cos(ALPHA)
    t0 = (math.pi / 2 + 2 * x * math.tan(ALPHA)) / z
    if not internal:
        ra = m * (z / 2 + hap + x) - tip_cut_mm
        rho = rho0 * m; h = (haP0 - rho0 - x) * m
        E = (math.pi / 4 - haP0 * math.tan(ALPHA)) * m - rho * (1 - math.sin(ALPHA)) / math.cos(ALPHA)
        u = np.linspace(0, h / math.tan(ALPHA), n) if h > 0 else np.array([0.0])
        q = np.hypot(u, h); Qx = u + rho * u / np.maximum(q, 1e-12); Qy = r - h - rho * h / np.maximum(q, 1e-12)
        ph = (u - E) / r
        X = Qx * np.cos(ph) - Qy * np.sin(ph); Y = Qx * np.sin(ph) + Qy * np.cos(ph)       # space centred on +y
        ang = math.pi / z - np.arctan2(X, Y) - thin_mm / (2 * r)                             # angle from the tooth centre line
        R = np.hypot(X, Y)
        ps = lambda rr: t0 + _inv(ALPHA) - _inv(np.arccos(np.clip(rb / rr, -1, 1))) - thin_mm / (2 * r)
        rs = max(R[-1], rb * 1.0000001)
        # with undercut the trochoid cuts the involute: drop the part of each beyond the crossing
        rr = np.linspace(rs, ra, n + 1)
        keep = np.ones(R.size, bool)
        cross = np.flatnonzero((R > rb) & (ang < ps(np.maximum(R, rb)) - 2e-4 * m / r))
        a = np.r_[ang[keep], ps(rr[1:])]; Rf = np.r_[R[keep], rr[1:]]
        root = np.linspace(math.pi / z, ang[0], 6)[:-1]
        a = np.r_[root, a]; Rf = np.r_[np.full(5, R[0]), Rf]
        return np.c_[-Rf * np.sin(a), Rf * np.cos(a)], dict(ra_mm=ra, rf_mm=float(R[0]), r_form_mm=float(R[-1]), rb_mm=rb, undercut=bool(cross.size))
    ra = m * (z / 2 - hap + x) + tip_cut_mm; rf = m * (z / 2 + 1.25 + x); rho = 0.30 * m
    ps = lambda rr: math.pi / z - (t0 + _inv(ALPHA) - _inv(np.arccos(np.clip(rb / rr, -1, 1)))) - thin_mm / (2 * r)
    ra = max(ra, rb * 1.0005)
    # fillet centre: on the circle rf - rho, distance rho from the flank, on the space side
    rr = np.linspace(ra, rf, 4000); a = ps(rr); P = np.c_[-rr * np.sin(a), rr * np.cos(a)]
    d = np.gradient(P, axis=0); nrm = np.c_[-d[:, 1], d[:, 0]] / np.hypot(d[:, 0], d[:, 1])[:, None]
    if nrm[0, 0] > 0:
        nrm = -nrm
    C = P + rho * nrm
    k = int(np.argmin(np.abs(np.hypot(C[:, 0], C[:, 1]) - (rf - rho)) + np.where(rr < m * z / 2, 1e3, 0)))
    c = C[k]
    th1 = math.atan2(P[k, 1] - c[1], P[k, 0] - c[0]); out = c / np.hypot(*c); th2 = math.atan2(out[1], out[0])
    while th2 - th1 > math.pi: th2 -= 2 * math.pi
    while th1 - th2 > math.pi: th2 += 2 * math.pi
    th = np.linspace(th2, th1, n // 2)
    fil = c + rho * np.c_[np.cos(th), np.sin(th)]
    ac = math.atan2(-c[0], c[1])
    root = np.linspace(math.pi / z, ac, 6)[:-1]
    fl = P[: k + 1][:: max(1, k // n)]
    if not np.allclose(fl[-1], P[k]): fl = np.r_[fl, P[k][None]]
    pts = np.r_[np.c_[-rf * np.sin(root), rf * np.cos(root)], fil, fl[::-1][1:]]
    return pts, dict(ra_mm=ra, rf_mm=rf, r_form_mm=float(rr[k]), rb_mm=rb, undercut=False)


def tooth_outline(stage, part, thin_mm=None, n=24):
    """Closed outline of a whole gear for CAD. stage: a stage dict of an options() row; part: 'sun', 'planet' or 'ring'.
    Returns (points Nx2 in mm, anticlockwise, tooth 0 centred on +y), info {z, ra_mm, rf_mm, r_form_mm, rb_mm, pitch_mm, undercut}.
    thin_mm: tooth thinning, default half the backlash allowance of this module. For the ring the points are the inside boundary."""
    z = stage[f"z_{part}"]; x = stage[f"x_{part}"]; m = stage["m_mm"]
    thin = 0.5 * (0.018 + 0.012 * m) if thin_mm is None else thin_mm
    half, info = tooth_half(z, m, x, part == "ring", thin_mm=thin, tip_cut_mm=tip_cut(stage, part), n=n)
    tooth = np.r_[half, half[::-1][1:] * [-1, 1]][:-1] if np.allclose(half[-1, 0], 0) else np.r_[half, half[::-1] * [-1, 1]][:-1]
    out = []
    for k in range(z):
        t = -2 * math.pi * k / z                   # half runs from -x side to +x side: clockwise, so step clockwise
        c, s = math.cos(t), math.sin(t)
        out.append(tooth @ np.array([[c, s], [-s, c]]))
    return np.concatenate(out)[::-1], info | dict(z=z, pitch_mm=m * z)


def tip_cut(stage, part):
    """Tip shortening (mm) that keeps 0.2 m of tip to root clearance and keeps the ring tip off the planet's fillet."""
    m, a = stage["m_mm"], stage["centre_mm"]
    zs, zp, zr, xs, xp, xr = (stage[k] for k in ("z_sun", "z_planet", "z_ring", "x_sun", "x_planet", "x_ring"))
    rf = dict(sun=m * (zs / 2 - 1.25 + xs), planet=m * (zp / 2 - 1.25 + xp), ring=m * (zr / 2 + 1.25 + xr))
    ra = dict(sun=m * (zs / 2 + 1 + xs), planet=m * (zp / 2 + 1 + xp), ring=m * (zr / 2 - 1 + xr))
    c = 0.2 * m
    if part == "sun":
        return max(0.0, ra["sun"] - (a - rf["planet"] - c))
    if part == "planet":
        return max(0.0, ra["planet"] - (a - rf["sun"] - c), ra["planet"] - (rf["ring"] - a - c))
    cut = max(0.0, (a + rf["planet"] + c) - ra["ring"])
    # ring tip must not touch the planet below the end of its involute
    _, ip = tooth_half(zp, m, xp)
    rb2 = m * zr / 2 * math.cos(ALPHA); rb1 = m * zp / 2 * math.cos(ALPHA)
    aw = math.acos(min(1.0, (zr - zp) / 2 * m * math.cos(ALPHA) / a))
    need = math.sqrt(max(ip["r_form_mm"]**2 - rb1**2, 0.0)) + a * math.sin(aw)             # least tangent length on the ring side
    return max(cut, math.sqrt(rb2**2 + need**2) - ra["ring"])


def geometry_check(stage):
    """Contact ratio, start of active profile against end of fillet, tip clearance, tip width, sliding. Everything a gear drawing must pass."""
    m, a = stage["m_mm"], stage["centre_mm"]
    zs, zp, zr, xs, xp, xr, N = (stage[k] for k in ("z_sun", "z_planet", "z_ring", "x_sun", "x_planet", "x_ring", "planets"))
    ca = math.cos(ALPHA); out = {}
    I = {p: tooth_half(stage[f"z_{p}"], m, stage[f"x_{p}"], p == "ring", tip_cut_mm=tip_cut(stage, p))[1] for p in ("sun", "planet", "ring")}
    a1 = math.acos(min(1, (zs + zp) / 2 * m * ca / a)); a2 = math.acos(min(1, (zr - zp) / 2 * m * ca / a))
    T = lambda p, r: math.sqrt(max(r**2 - I[p]["rb_mm"]**2, 0))
    pb = math.pi * m * ca
    out["alpha_w_sun_deg"], out["alpha_w_ring_deg"] = math.degrees(a1), math.degrees(a2)
    out["eps_sun"] = (T("sun", I["sun"]["ra_mm"]) + T("planet", I["planet"]["ra_mm"]) - a * math.sin(a1)) / pb
    out["eps_ring"] = (T("planet", I["planet"]["ra_mm"]) - T("ring", I["ring"]["ra_mm"]) + a * math.sin(a2)) / pb
    sap = lambda L, p: math.hypot(L, I[p]["rb_mm"])
    out["sun_sap_minus_form_mm"] = sap(a * math.sin(a1) - T("planet", I["planet"]["ra_mm"]), "sun") - I["sun"]["r_form_mm"]
    out["planet_sap_minus_form_mm"] = min(sap(a * math.sin(a1) - T("sun", I["sun"]["ra_mm"]), "planet"), sap(T("ring", I["ring"]["ra_mm"]) - a * math.sin(a2), "planet")) - I["planet"]["r_form_mm"]
    out["ring_form_minus_eap_mm"] = I["ring"]["r_form_mm"] - sap(T("planet", I["planet"]["ra_mm"]) + a * math.sin(a2), "ring")
    out["planet_gap_mm"] = 2 * a * math.sin(math.pi / N) - 2 * I["planet"]["ra_mm"]
    out["tip_clearance_mm"] = min(a - I["sun"]["ra_mm"] - I["planet"]["rf_mm"], a - I["planet"]["ra_mm"] - I["sun"]["rf_mm"], I["ring"]["rf_mm"] - a - I["planet"]["ra_mm"], I["ring"]["ra_mm"] - a - I["planet"]["rf_mm"])
    for p in ("sun", "planet"):
        t0 = (math.pi / 2 + 2 * stage[f"x_{p}"] * math.tan(ALPHA)) / stage[f"z_{p}"]
        r = I[p]["ra_mm"]; out[f"tip_width_{p}_mm"] = 2 * r * (t0 + float(_inv(ALPHA)) - float(_inv(math.acos(I[p]["rb_mm"] / r))))
        out[f"undercut_{p}"] = I[p]["undercut"]
    # specific sliding at the start of contact of the sun
    g1 = a * math.sin(a1) - T("planet", I["planet"]["ra_mm"]); g2 = T("planet", I["planet"]["ra_mm"])
    out["specific_sliding_sun_root"] = 1 - (g2 / zp * zs) / max(g1, 1e-6)
    out["assembly_ok"] = (zs + zr) % N == 0
    out["hunting"] = dict(sun_planet=math.gcd(zs, zp), planet_ring=math.gcd(zp, zr), sun_over_planets=zs % N, ring_over_planets=zr % N)
    out["ok"] = bool(out["eps_sun"] > 1.2 and out["eps_ring"] > 1.2 and out["sun_sap_minus_form_mm"] > -0.005 and out["planet_sap_minus_form_mm"] > -0.005 and out["ring_form_minus_eap_mm"] > -0.005
                     and out["planet_gap_mm"] > 0.4 and out["tip_clearance_mm"] > 0.12 * m and out["tip_width_sun_mm"] > 0.2 * m and out["tip_width_planet_mm"] > 0.2 * m and out["assembly_ok"] and not out["undercut_sun"] and not out["undercut_planet"])
    return out


# ---------------------------------------------------------------- life under a duty cycle


def fatigue(gear, ev, cycle, life_h=2000.0, places=60):
    """Miner damage of every tooth system over the life, 1 = used up. cycle: one duty from knee.motion.duty (torque_Nm, speed_rad_s, period_s).
    A knee swings and never turns, and the train cannot slip, so the same teeth meet the same torque every stride. Each part is therefore followed place by place: which torque stands there each time
    a mating tooth passes, and the worst place counts. Bending takes the size of the torque, flanks take each direction by itself.
    Lines: ISO 6336-3, 2.5 (carburised) or 1.6 (nitrided) at 1e3 cycles to 1 at 3e6, then slowly down to 0.85 at 1e10; ISO 6336-2, 1.6 or 1.3 at 1e5 to 1 at 5e7, then to 0.85 at 1e10."""
    if gear["kind"] not in ("planetary1", "planetary2"): return dict(kind="not computed")
    T = np.asarray(cycle["torque_Nm"], float); w = np.asarray(cycle["speed_rad_s"], float); dt = cycle["period_s"] / len(T); n = life_h * 3600 / cycle["period_s"]
    th = np.r_[0, np.cumsum(w * dt)]; th -= np.linspace(0, th[-1], len(th)); Tm = T; T0 = gear["T_peak_Nm"]; res = {}; phi = (np.arange(places) + .5) / places
    i2 = 1 + gear["stage2"]["z_ring"] / gear["stage2"]["z_sun"]
    def damage(s, lim, y, n0, n1):                                                       # n0 cycles at y times the endurance stress, n1 where the line bends
        r = np.maximum(s, 1e-6) / lim; p1, p2 = math.log(n1 / n0) / math.log(y), math.log(1e10 / n1) / math.log(1 / 0.85); return 1 / (n1 * np.where(r >= 1, r**-p1, r**-p2))
    for tag, step in (("stage1", i2), ("stage2", 1.0)):
        if tag not in ev or tag not in gear: continue
        d, g = ev[tag], gear[tag]
        for part, turn, N in (("sun", g["z_ring"] / g["z_sun"], g["planets"]), ("planet", g["z_ring"] / g["z_planet"], 1), ("ring", 1.0, g["planets"])):
            u = th * step * turn * N / (2 * math.pi); hits = np.abs(np.diff(np.floor(u[None, :] - phi[:, None]), axis=1))                 # place x time: how often a mating tooth passes
            both_ways = part == "planet" or (part == "ring" and d.get("ring_range_MPa", 0) > 0); mat = MATERIALS[(g.get("ring_material") or RING_GUIDED_MATERIAL if both_ways else RING_MATERIAL) if part == "ring" else gear["material"]]
            s = max(d["sigma_F_MPa"][part], (d["rim_range_MPa"] if part == "planet" else d["ring_range_MPa"]) / 2 if both_ways else 0.0) * np.abs(Tm) / T0          # teeth and rim that bend both ways: half the swing
            if both_ways and part == "ring": rr = (g["m_mm"], g["m_mm"] * (g["z_ring"] + 2.5 + 2 * g["x_ring"]), d["ring_rim_modules"] * g["m_mm"], g["planets"]); s = s * ring_swing(1.0, *rr, load=np.abs(Tm) / T0) / ring_swing(1.0, *rr)
            res[f"{tag}_bend_{part}"] = float((hits @ damage(s, 2 * mat["sFlim"] * (0.7 if both_ways else 1.0), mat["yst"], 1e3, 3e6)).max() * n)
            if part == "planet": continue
            both = [hits @ (damage(d[f"sigma_H_{part}_MPa"] * np.sqrt(np.maximum(sg * Tm, 0) / T0), mat["sHlim"] * Z_LVR, mat["zst"], 1e5, 5e7) * (sg * Tm > 0)) for sg in (1, -1)]
            res[f"{tag}_contact_{part}"] = float(max(b_.max() for b_ in both) * n)
    k = max(res, key=res.get)
    return dict(duty=cycle.get("name"), life_h=life_h, damage=res, worst=k, worst_damage=res[k], peak_torque_Nm=float(np.abs(T).max()))


TOOTH = {"bend_sun": "sun {n}, tooth root", "bend_planet": "planet {n}, tooth root", "bend_ring": "ring {n}, tooth root", "contact_sun": "sun {n}, flank", "contact_ring": "ring {n}, flank"}


def push_life(design=None):
    """How often, for the headline. One full push = one squat down and up whose hardest instant is the rated peak, shape and travel of knee.motion.duty("squat"). Ends when the first tooth reaches its ISO line, where one tooth in a hundred is expected to fail.
    Returns pushes (rounded down to two figures), tooth, and what one hour of the G1's own walk and of crouched walking use, as a share of that tooth's life and of the hardest used tooth's. Computed; allowed stresses assumed."""
    import json, pathlib
    from . import motion
    d = design or json.loads((pathlib.Path(__file__).resolve().parent.parent / "design" / "knee.json").read_text()); g = dict(d["gear"]); T0 = _peak(); g["T_peak_Nm"] = T0; ev = evaluate(g, T0)
    c = dict(motion.duty("squat")); T = np.asarray(c["torque_Nm"], float); travel = float(np.degrees(np.ptp(np.cumsum(np.asarray(c["speed_rad_s"]) * c["period_s"] / len(T)))))
    one = fatigue(g, ev, dict(c, torque_Nm=T * T0 / np.abs(T).max()), life_h=c["period_s"] / 3600)["damage"]; k = max(one, key=one.get); n = 1 / one[k]; r = 10**(math.floor(math.log10(n)) - 1); name = lambda q: TOOTH[q.split("_", 1)[1]].format(n=q[5])
    hour = {w: fatigue(g, ev, motion.duty(w), life_h=1.0)["damage"] for w in ("bent", "crouch")}; use = lambda w: dict(of_that_tooth=hour[w][k], of_hardest_used=max(hour[w].values()), hardest_used=name(max(hour[w], key=hour[w].get)))
    order = sorted(one, key=one.get, reverse=True)[:3]
    return dict(pushes=int(math.floor(n / r) * r), tooth=name(k), next=[dict(tooth=name(q), pushes=int(1 / one[q])) for q in order[1:]], g1_walk_hour=use("bent"), crouch_hour=use("crouch"), push=f"one squat down and up through {travel:.0f} degrees, {T0:.0f} N·m at its hardest instant",
                kind="computed: ISO 6336 lines at one tooth in a hundred, allowed stresses assumed")


if __name__ == "__main__":
    import json, sys, time
    kind = sys.argv[1] if len(sys.argv) > 1 else "planetary2"; ratio = float(sys.argv[2]) if len(sys.argv) > 2 else 25.0
    t = time.time(); o = options(kind, ratio); dt = time.time() - t
    for g in o:
        e = evaluate(g)
        print(json.dumps({k: v for k, v in g.items() if k != "row"}), f"\n   mass {e['mass_total_g']:.0f} g  L {e['length_front_mm']:.1f}+{e['length_inner_mm']:.1f}  eta {e['efficiency_peak']:.3f}  J {e['inertia_kgm2']*1e7:.1f} gcm2  SFmin {e['sf_min']:.2f} {e['sf_min_name']}  K {e['stiffness_Nm_per_rad']:.0f}  bl {e['backlash_arcmin']:.1f}'")
    print(f"{len(o)} options in {dt:.2f} s")
