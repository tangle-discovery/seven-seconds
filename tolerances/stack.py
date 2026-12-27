"""Tolerance stacks of the knee, worst case and Monte Carlo, ending in what a user feels.

Everything nominal is read from design/knee.json and design/spec.json; loads come from knee/gear.py, knee/bearing.py and knee/motion.py. The only numbers that live here
are the tolerances themselves (TOL), each with its kind. Change one and run again:

    python tolerances/stack.py            writes stack.json, stack.md

1 air gap       how thin the gap gets, how far the rotor sits off centre, and the sideways pull that makes (N)
2 load sharing  pin position error against tooth springiness: the hardest worked planet, Kgamma
3 lost motion   tooth play, runout, needle clearance: arc minutes at the knee, millimetres at the foot
4 fits          aluminium round steel from cold to hot: play of the output bearing (knee.bearing.seat_heat), gap round the guided second ring gear, play of its lugs
5 ripple        cogging and gear error as Nm at the output
"""
from __future__ import annotations
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
from knee import bearing, gear, motion
HERE = pathlib.Path(__file__).resolve().parent
N_MC = 200_000


def IT(grade, D_mm):
    """ISO 286 tolerance width in um."""
    i = 0.45 * D_mm**(1 / 3) + 0.001 * D_mm
    return {4: 4.5, 5: 7, 6: 10, 7: 16, 8: 25}[grade] * i


def Fr_um(d_mm, m, Q): return 0.8 * (0.3 * m + 1.25 * math.sqrt(d_mm) + 7) * 2**((Q - 5) / 2)          # ISO 1328-1 runout
def fpt_um(d_mm, m, Q): return (0.3 * (m + 0.4 * math.sqrt(d_mm)) + 4) * 2**((Q - 5) / 2)               # ISO 1328-1 single pitch


TOL = dict(   # value, kind and why
    magnet_t_um=(30, "assumed: ground NdFeB arcs, +-0.03 mm is a common catalogue class; a supplier drawing settles it"),
    glue_um=(15, "assumed: magnet bond line 0.05 +-0.015 mm set by glass beads"),
    rotor_turned_od_grade=(6, "assumed: rotor seat under the magnets turned to IT6"),
    stator_bore_um=(20, "assumed: laser cut, bonded stack, bore radius +-0.02 mm, not ground"),
    seat_coax_um=(10, "assumed: stator seat to rotor bearing boss, bored in one clamping, 0.02 mm total runout"),
    bearing_play_um=(3, 13, "published range for CN clearance of small ball bearings, ISO 5753, 10 to 18 mm bore: 3 to 18; matched pair with a wave spring leaves about 3 to 13"),
    rotor_runout_um=(10, "assumed: rotor ring to its own shaft, 0.02 mm total runout after turning on the shaft"),
    boss_tilt_mrad=(0.25, "assumed: bearing pair seat errors of 5 um over the span"),
    gear_quality=(6, "assumed: ISO 1328 quality 6 ground external gears; ring skived, quality 7"),
    ring_quality=(7, "assumed"),
    thin_um=(6, 16, "assumed: tooth thinning of each flank pair at the pitch circle, the drawing's allowance"),
    pin_pos_um=(8, "assumed: true position of planet pins, jig bored or milled in one clamping, +-0.008 mm tangential and radial"),
    centre_um=(6, "assumed: sun axis to ring axis"),
    needle_play_um=(5, 15, "assumed: radial clearance of the needle row, pin h5 and bore G6"),
    planet_thick_um=(3, "assumed: tooth thickness difference inside one matched set of planets"),
    ring_guide_um=(30, 79, "ISO 286: 67.7 F7/h6 on the diameter, as drawn"),
    lug_play_um=(4, 24, "ISO 286: lugs 5 H7/g6, as drawn"),
    fpt_share=(0.5, "assumed: transmission error amplitude as a share of the single pitch error of the worse gear"),
)
ALPHA_ST, ALPHA_BR, ALPHA_AL = 11.5e-6, 12.5e-6, 23.4e-6      # 1/K, handbook: alloy steel, bearing steel, 7075
E_ST, E_AL = 206e3, 71.5e3


def load():
    d = json.loads((ROOT / "design" / "knee.json").read_text()); s = json.loads((ROOT / "design" / "spec.json").read_text())
    g = dict(d["gear"]); g["T_peak_Nm"] = s["peak_torque_Nm"]
    return d, s, g, gear.evaluate(g)


def stat(x): return dict(mean=float(np.mean(x)), p50=float(np.median(x)), p99=float(np.quantile(x, .99)), p01=float(np.quantile(x, .01)), max=float(np.max(x)), min=float(np.min(x)))


def tri(rng, w, n): return rng.triangular(-w, 0, w, n) if np.isscalar(w) else rng.triangular(w[0], (w[0] + w[1]) / 2, w[1], n)


# ------------------------------------------------------------------------------------ 1 air gap
def air_gap(d, s, rng, hot=(120.0, 80.0)):
    mo = d["motor"]; g0 = mo["gap_mm"] * 1000; rr = mo["rotor_od_mm"] / 2
    seat = IT(TOL["rotor_turned_od_grade"][0], mo["rotor_od_mm"]) / 4                       # radius half width
    size = [TOL["magnet_t_um"][0], TOL["glue_um"][0], seat, TOL["stator_bore_um"][0]]
    stack = mo["stack_mm"]
    ecc = [TOL["seat_coax_um"][0], TOL["bearing_play_um"][1] / 2, TOL["rotor_runout_um"][0], TOL["boss_tilt_mrad"][0] * (stack * .5 + 6)]
    th = 1000 * (ALPHA_ST * (mo["stator_id_mm"] / 2) * (hot[0] - 20) - ALPHA_ST * rr * (hot[1] - 20))      # hot stator opens, hot rotor closes; both steel
    wc = g0 - sum(size) - sum(ecc)
    ds = sum(tri(rng, w, N_MC) for w in size)
    ex, ey = np.zeros(N_MC), np.zeros(N_MC)
    for w in ecc:
        a = rng.uniform(0, 2 * math.pi, N_MC); r = np.abs(tri(rng, w, N_MC)); ex += r * np.cos(a); ey += r * np.sin(a)
    e = np.hypot(ex, ey); mn = g0 + ds - e
    k = bearing.magnetic_pull_N_per_mm(mo)
    return dict(nominal_um=g0, worst_min_um=wc, mc_min_um=stat(mn), hot_change_um=th, eccentricity_worst_um=sum(ecc), eccentricity_um=stat(e), pull_N_per_mm=k, pull_worst_N=k * sum(ecc) / 1000, pull_N=stat(k * e / 1000),
                parts_um=dict(size=size, eccentricity=ecc))


# ------------------------------------------------------------------------------------ 2 load sharing
def mesh_springs(st, ev_st):
    b = st["face_mm"]
    cg = lambda eps: 14.0 * 0.8 * (0.75 * eps + 0.25)                                        # ISO 6336-1 mesh stiffness per mm of face, N/(mm um)
    ks, kr = cg(ev_st["eps_sun"]) * b, cg(ev_st["eps_ring"]) * b                              # N/um
    kb = 120.0 * b / 10                                                                       # needle row, pin and seat, N/um, assumed
    return 1 / (1 / ks + 1 / kr + 4 / kb)                                                      # seen by the tangential force of one mesh with the pin moving half


def share(st, ev_st, rng, T_frac=1.0, n=20000, floating=True, N=None, pin=None):
    """Kgamma: hardest planet over the mean. Planet i carries k (u - e_i + x cos f_i + y sin f_i), sun free to move in x, y when floating."""
    N = N or st["planets"]; k = mesh_springs(st, ev_st); F = ev_st["Ft_N"] * T_frac * st["planets"] / N
    p = TOL["pin_pos_um"][0] if pin is None else pin; m = st["m_mm"]; Q = TOL["gear_quality"][0]
    f = np.arange(N) * 2 * math.pi / N
    out = np.zeros(n)
    ecc_r = TOL["centre_um"][0]; fr = Fr_um(m * st["z_ring"], m, TOL["ring_quality"][0]) / 2; fs = Fr_um(m * st["z_sun"], m, Q) / 2; fp = Fr_um(m * st["z_planet"], m, Q) / 2
    a = rng.uniform(0, 2 * math.pi, (4, n))
    e = 2 * tri(rng, p, (n, N)) + tri(rng, TOL["planet_thick_um"][0], (n, N)) + 2 * fp * .5 * np.sin(rng.uniform(0, 2 * math.pi, (n, N))) * rng.uniform(0, 1, (n, N))
    e += (fr * np.cos(f - a[0][:, None]) + ecc_r * np.cos(f - a[1][:, None])) * rng.uniform(.3, 1, (n, 1))
    if not floating: e += fs * np.cos(f - a[2][:, None])
    e = e / 2                                                                                  # error at the pin counts twice at the meshes, springs above are per mesh
    A = np.c_[np.ones(N), np.cos(f), np.sin(f)] if floating else np.ones((N, 1))
    for j in range(n):
        act = np.ones(N, bool)
        for _ in range(8):
            Aa = A[act]; M = k * Aa.T @ Aa; r = np.r_[N * F, np.zeros(A.shape[1] - 1)] + k * Aa.T @ e[j][act]
            u = np.linalg.lstsq(M, r, rcond=None)[0]; q = k * (A @ u - e[j]); new = act & (q > 0)
            if (new == act).all(): break
            act = new
        out[j] = max(q[act].max(), 0) / F
    return dict(planets=N, floating=floating, spring_N_um=k, windup_um=F / k, Kgamma=stat(out))


# ------------------------------------------------------------------------------------ 3 lost motion
def lost_motion(d, s, g, ev, rng):
    r = motion.robot(s); lever = (r["shank"] + r["ankle"]) * 1000
    tot, wc_hi, wc_lo, rows = np.zeros(N_MC), 0.0, 0.0, {}
    red = 1.0
    for tag in ("stage2", "stage1"):
        if tag not in ev: continue
        st = g[tag]; m, a, N = st["m_mm"], st["centre_mm"], st["planets"]; ta = math.tan(gear.ALPHA)
        fr = {p: Fr_um(m * st[f"z_{p}"], m, TOL["ring_quality" if p == "ring" else "gear_quality"][0]) / 2 for p in ("sun", "planet", "ring")}
        fw, bw = [], []
        for i in range(N):
            jt = [sum(tri(rng, TOL["thin_um"][:2], N_MC) for _ in range(2)) + 2 * ta * (tri(rng, TOL["pin_pos_um"][0], N_MC) + fr[p] * np.sin(rng.uniform(0, 6.283, N_MC)) + fr["planet"] * np.sin(rng.uniform(0, 6.283, N_MC))) for p in ("sun", "ring")]
            c = tri(rng, TOL["needle_play_um"][:2], N_MC)
            play = np.maximum((jt[0] + jt[1]) / 2 + c, 0); off = tri(rng, TOL["pin_pos_um"][0], N_MC)
            fw.append(play / 2 + off); bw.append(play / 2 - off)
        play = np.min(fw, 0) + np.min(bw, 0)                                                   # the first planet to touch stops the carrier
        ang = np.maximum(play, 0) / 1000 / a * red
        hi = ((4 * TOL["thin_um"][1] + 2 * ta * (2 * TOL["pin_pos_um"][0] + fr["sun"] + fr["ring"] + 2 * fr["planet"])) / 2 + TOL["needle_play_um"][1]) / 1000 / a * red
        lo = max((4 * TOL["thin_um"][0] - 2 * ta * (2 * TOL["pin_pos_um"][0] + fr["sun"] + fr["ring"] + 2 * fr["planet"])) / 2 + TOL["needle_play_um"][0] - 2 * TOL["pin_pos_um"][0], 0) / 1000 / a * red
        rows[tag] = dict(at_output_arcmin=stat(np.degrees(ang) * 60), worst_arcmin=math.degrees(hi) * 60, tightest_arcmin=math.degrees(lo) * 60, jam_check_um=(4 * TOL["thin_um"][0] - 2 * ta * (2 * TOL["pin_pos_um"][0] + fr["sun"] + fr["ring"] + 2 * fr["planet"])) / 2)
        tot += ang; wc_hi += hi; wc_lo += lo; red /= 1 + st["z_ring"] / st["z_sun"]
    wind = s["peak_torque_Nm"] / ev["stiffness_Nm_per_rad"]; w = motion.walk(s=s); tw = float(np.abs(w["knee_id"]).max())
    return dict(lever_mm=lever, stages=rows, total_arcmin=stat(np.degrees(tot) * 60), worst_arcmin=math.degrees(wc_hi) * 60, foot_mm=stat(tot * lever), foot_worst_mm=wc_hi * lever,
                gear_windup=dict(peak_mm_at_foot=wind * lever, walking_mm_at_foot=tw / ev["stiffness_Nm_per_rad"] * lever, note="teeth, pins and carriers only; housing and output bearing join in analysis/structure"))


# ------------------------------------------------------------------------------------ 4 fits
def ring_fit(d_mm, inner, outer, delta_um):
    """Lame press fit on diameter d. inner, outer = (bore or outside diameter of the other face, E, nu). delta: interference on the diameter. Returns pressure MPa, growth of the free faces in um."""
    if delta_um <= 0: return dict(p_MPa=0.0, inner_face_um=0.0, outer_face_um=0.0, outer_hoop_MPa=0.0, inner_hoop_MPa=0.0)
    di, Ei, vi = inner; do, Eo, vo = outer; d = d_mm
    Ci = (d * d + di * di) / (d * d - di * di) - vi; Co = (do * do + d * d) / (do * do - d * d) + vo
    p = delta_um / 1000 / d / (Ci / Ei + Co / Eo)
    return dict(p_MPa=p, inner_face_um=-1000 * 2 * p * di / Ei / (1 - (di / d)**2) if di else 0.0, outer_face_um=1000 * 2 * p * do / Eo / ((do / d)**2 - 1), outer_hoop_MPa=p * (do**2 + d**2) / (do**2 - d**2), inner_hoop_MPa=-p * 2 * d * d / (d * d - di * di))


def fits(d, s, g, ev, temps=(-10.0, 20.0, 80.0)):
    h = bearing.seat_heat(d, temps=temps)
    out = {"output bearing": dict(hub=h["hub"], seat=h["seat"], rows=h["rows"], note="1 build in 100 low, median, 1 in 100 high; um on the diameter, minus = preload or loose")}
    # second ring gear: slides in its housing (F7/h6) and is held round by fitted lugs; the glue in the slots only fills the play
    st = g["stage2"]; dr = st["od_mm"]; gap = (TOL["ring_guide_um"][0], TOL["ring_guide_um"][1]); r_lug = dr / 2 + 2.0; lp = TOL["lug_play_um"]
    out["second ring gear"] = dict(gap_on_diameter_um=[dict(T_C=T, low=gap[0] + 1000 * dr * (ALPHA_AL - ALPHA_ST) * (T - 20), high=gap[1] + 1000 * dr * (ALPHA_AL - ALPHA_ST) * (T - 20)) for T in temps],
                                   lug_play_arcmin=[math.degrees(x / 1000 / r_lug) * 60 for x in lp[:2]], reading="the play in the lug slots adds to the lost motion the day the glue in them lets go")
    rb = bearing.catalogue()[d["mech"]["rotor_bearing"]["id"]]; Dr = rb["D_mm"]
    out["rotor bearing in boss"] = [dict(T_C=T, clearance_um=[1000 * Dr * (ALPHA_AL - ALPHA_BR) * (T - 20) + c for c in (0.0, IT(6, Dr))]) for T in temps]
    return out


# ------------------------------------------------------------------------------------ 5 ripple
def ripple(d, s, g, ev, rng, leg_K=6000.0):
    """How evenly the 140 N·m comes out. Gears: every planet carries a pitch error at tooth rate, size drawn inside its class, phase by its place in the ring plus a random part; worst case is every planet at its class limit and in step.
    The error is an angle; what is felt is that angle times the stiffness it works against, the leg's with the foot on the ground, the gears' own in a rigid vice.
    Motor: analysis/em/ripple.json, at the knee."""
    amps, worst, row, red = np.zeros(N_MC), 0.0, {}, 1.0
    for tag in ("stage2", "stage1"):
        if tag not in ev: continue
        st = g[tag]; lim = fpt_um(st["m_mm"] * st["z_ring"], st["m_mm"], TOL["ring_quality"][0]) * TOL["fpt_share"][0]; N = st["planets"]; to = red / 1000 / (2 * st["centre_mm"])
        A = lim * rng.uniform(0.2, 1.0, (N_MC, N)); ph = 2 * math.pi * np.arange(N) * st["z_ring"] / N + rng.normal(0, 0.6, (N_MC, N)); v = np.abs((A * np.exp(1j * ph)).sum(1)) / N * to
        row[tag] = dict(te_urad=stat(v * 1e6), worst_urad=lim * to * 1e6, planets_out_of_step=bool(st["z_ring"] % N)); amps += v; worst += lim * to; red /= 1 + st["z_ring"] / st["z_sun"]
    K = ev["stiffness_Nm_per_rad"]; Ks = 1 / (1 / K + 1 / leg_K); q = stat(amps); T = s["peak_torque_Nm"]
    out = dict(gear_error_urad=q, gear_error_worst_urad=worst * 1e6, stages=row, foot_on_ground_Nm=dict(p50=q["p50"] * Ks, p99=q["p99"] * Ks, worst=worst * Ks), rigid_vice_Nm=dict(p50=q["p50"] * K, p99=q["p99"] * K, worst=worst * K),
               leg_stiffness_Nm_rad=leg_K, leg_kind="assumed: shank tube, ankle and foot pad in series; a shake test of a leg settles it", phase_kind="assumed: 0.6 rad of scatter in each planet's phase", peak_Nm=T)
    f = ROOT / "analysis/em/ripple.json"
    if f.exists(): out["motor"] = json.loads(f.read_text())
    return out


def motor_table(mo, peak):
    """The motor's part from analysis/em/ripple.json, peak to peak at the knee. Its cases are single machines and not a drawn crowd, so they get a table of their own."""
    if not mo or not (mo.get("mesh") or mo.get("cases")): return ["The motor's own ripple and cogging are not in this file yet: analysis/em/ripple.json is missing.", ""]
    best = {}                                                          # every case and load on the finest mesh it was run on
    for q in sorted(mo.get("mesh", {}), key=float):
        for k, loads in mo["mesh"][q].items():
            for l, r in loads.items(): best.setdefault(k, {})[l] = r["pp_knee_Nm"]
    for k, loads in mo.get("cases", {}).items(): best.setdefault(k, {}).update({l: r["pp_knee_Nm"] for l, r in loads.items()})
    pick = lambda f: [k for k in best if f(k)]; good, joints, bad = pick(lambda k: k.startswith("perfect")), pick(lambda k: k.startswith("joints at random")), pick(lambda k: "random joints" in k and "off" in k)
    show = lambda ks, l: "not computed yet" if not any(l in best[k] for k in ks) else (lambda x: f"{x:.2f}" + (f" ({100 * x / float(l):.1f} %)" if float(l) else ""))(max(best[k][l] for k in ks if l in best[k]))
    names = {"0": "no current (cogging)", "40": "40 N·m", "140": f"{peak:.0f} N·m"}
    return [f"The motor's own unevenness, peak to peak at the knee, N·m and share of the torque, from analysis/em/ripple.py on design version {mo.get('version')}:", "", "| knee torque | perfect machine | worst of the draws with uneven tooth joints | uneven joints, stator and rotor each 0.030 mm off |", "|---|---|---|---|"] + [f"| {n} | {show(good, l)} | {show(joints, l)} | {show(bad, l)} |" for l, n in names.items()] + [""]


def main():
    d, s, g, ev = load(); rng = np.random.default_rng(7)
    gap = air_gap(d, s, rng)
    st = {t: g[t] for t in ("stage1", "stage2") if t in ev}
    sh = {t: dict(ours=share(st[t], ev[t], rng, floating=True), stiff_sun=share(st[t], ev[t], rng, floating=False), walking=share(st[t], ev[t], rng, .2)) for t in st}
    alt = {str(n): share(g["stage2"], ev["stage2"], rng, floating=True, N=n, n=8000)["Kgamma"] for n in (3, 4, 5, 6)}
    lm = lost_motion(d, s, g, ev, rng); ft = fits(d, s, g, ev)
    rp = ripple(d, s, g, ev, rng); wb = bearing.wobble(d); hot = wb["rows"][-1]["tilt_mrad"]; side = [t * lm["lever_mm"] / 1000 for t in hot]
    res = dict(_about=__doc__, design=d.get("name"), tolerances={k: dict(value=v[:-1] if len(v) > 2 else v[0], kind=v[-1]) for k, v in TOL.items()}, air_gap=gap, load_sharing=sh, load_sharing_by_planet_count=alt, lost_motion=lm, fits=ft, ripple=rp)
    (HERE / "stack.json").write_text(json.dumps(res, indent=1, default=float))
    gaps = ", ".join("%.0f to %.0f um at %.0f C" % (r["low"], r["high"], r["T_C"]) for r in ft["second ring gear"]["gap_on_diameter_um"])
    pc = lambda v: f"{v:.2f} ({100 * v / rp['peak_Nm']:.1f} %)"; fg, rv = rp["foot_on_ground_Nm"], rp["rigid_vice_Nm"]; mo = rp.get("motor")
    L = ["# Tolerance stacks: what a user feels", "", f"Made by `python tolerances/stack.py` from design/knee.json version {d.get('version')}. {N_MC:,} Monte Carlo builds. Everything here is computed; no knee has been built. Tolerances and their kinds: stack.json.", "",
         f"The foot sits {lm['lever_mm']:.0f} mm below the knee.", "",
         "| at the foot and at the knee | half of all builds are under | 1 build in 100 is over | worst case |", "|---|---|---|---|",
         f"| foot moves before the gears bite, fore and aft, mm | {lm['foot_mm']['p50']:.2f} | {lm['foot_mm']['p99']:.2f} | {lm['foot_worst_mm']:.2f} |",
         f"| the same as an angle at the knee, arcmin | {lm['total_arcmin']['p50']:.1f} | {lm['total_arcmin']['p99']:.1f} | {lm['worst_arcmin']:.1f} |",
         f"| foot moves sideways by the output bearing's tilt, hardest instant of a walking step, 80 C, mm | {side[1]:.2f} | {side[2]:.2f} | not worked out |",
         f"| gear error felt as torque, foot on the ground, N·m and share of 140 | {pc(fg['p50'])} | {pc(fg['p99'])} | {pc(fg['worst'])} |",
         f"| the same with the output in a rigid vice, N·m | {pc(rv['p50'])} | {pc(rv['p99'])} | {pc(rv['worst'])} |"] + [""] + motor_table(mo, rp["peak_Nm"]) + [
         f"Springing, not tolerance: at 140 N·m the gears wind up by {lm['gear_windup']['peak_mm_at_foot']:.1f} mm at the foot, in walking by {lm['gear_windup']['walking_mm_at_foot']:.2f} mm. Teeth, pins and carriers only.",
         "",
         "## Where it comes from", "", "| inside the machine | half of all builds | 1 build in 100 | worst case |", "|---|---|---|---|",
         f"| smallest air gap, um (design {gap['nominal_um']:.0f}) | {gap['mc_min_um']['p50']:.0f} | {gap['mc_min_um']['p01']:.0f} | {gap['worst_min_um']:.0f} |",
         f"| rotor off centre, um | {gap['eccentricity_um']['p50']:.0f} | {gap['eccentricity_um']['p99']:.0f} | {gap['eccentricity_worst_um']:.0f} |",
         f"| sideways magnetic pull, N | {gap['pull_N']['p50']:.1f} | {gap['pull_N']['p99']:.1f} | {gap['pull_worst_N']:.1f} |",
         f"| hardest second stage planet / mean, {g['stage2']['planets']} planets, floating sun, 140 N·m | {sh['stage2']['ours']['Kgamma']['p50']:.2f} | {sh['stage2']['ours']['Kgamma']['p99']:.2f} | {sh['stage2']['ours']['Kgamma']['max']:.2f} (worst seen) |", "",
         "Planet count against sharing (second stage, sun floating, same pin tolerance), median / 1 in 100: " + ", ".join(f"{n}: {v['p50']:.2f} / {v['p99']:.2f}" for n, v in alt.items()) + ".", "",
         f"Second ring gear, guided by the housing: gap on the diameter {gaps}. If the glue in the lug slots lets go, the lost motion grows by {ft['second ring gear']['lug_play_arcmin'][0]:.1f} to {ft['second ring gear']['lug_play_arcmin'][1]:.1f} arcmin.", ""]
    for r in ft["output bearing"]["rows"]: L.append(f"Output bearing ({ft['output bearing']['hub']} hub, {ft['output bearing']['seat']} seat) at {r['T_C']:.0f} C: play {r['play_um'][0]:.0f} / {r['play_um'][1]:.0f} / {r['play_um'][2]:.0f} um, outer ring in its seat {r['seat_interference_um'][0]:.0f} / {r['seat_interference_um'][1]:.0f} / {r['seat_interference_um'][2]:.0f} um (1 in 100 low / median / 1 in 100 high; minus is preload, or a loose ring).")
    (HERE / "stack.md").write_text("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__": main()
