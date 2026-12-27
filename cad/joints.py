"""What carries the torque at every joint, by hand formula, sizes from cad/layout.py. Friction of screws counts for nothing here.

python cad/joints.py      writes cad/out/joints.json, exits 1 if a joint falls under the factor asked for

Load case: knee.gear.OVERLOAD times the peak in design/spec.json (the fall, once). Dowels and lugs do not share evenly: the hardest is taken at 1.5 times the mean.
Strengths are assumed handbook minimums, listed in S; a bond is taken at a third of the maker's shear figure."""
import json, math, sys
from layout import BEAR_7075, DOWEL_SHEAR, FACTOR, SHARE, Layout, ROOT, package, weak_joints
pi = math.pi
S = {"dowel shear": DOWEL_SHEAR, "7075 bearing": BEAR_7075, "7075 shear": 280., "steel shear": 460., "steel bearing": 1100., "loctite 648 at 80 C": 31. * 0.7 / 3, "steel G": 80000., "steel E": 206000.}   # MPa; 648 published 31 MPa on steel at 22 C, 0.7 for heat and the third are assumed
WANT = FACTOR

def rows(L):
    g = package("gear"); T0 = L.spec["peak_torque_Nm"]; T = T0 * g.OVERLOAD; me = L.me; c = L.c; out = []
    a, b = L.g1, L.g2; r2 = b["z_ring"] / (b["z_sun"] + b["z_ring"]); r1 = (1 - r2) * a["z_ring"] / (a["z_sun"] + a["z_ring"]); mot = 1 - r2 - r1
    def add(joint, carries, share, r, area_s, area_b, s_sh, s_be, n, sharing=SHARE):
        F = T * share * 1e3 / r / n * sharing; ts, tb = F / area_s, F / area_b
        out.append(dict(joint=joint, carried_by=carries, torque_Nm=round(T * share, 1), hardest_N=round(F), shear_MPa=round(ts, 1), bearing_MPa=round(tb, 1), factor=round(min(S[s_sh] / ts, S[s_be] / tb), 2)))
    d = me["thigh_dowels"]; w = L.R - L.r_front; rd = (L.R + L.r_front) / 2 if not hasattr(L, "r_thigh") else L.r_thigh
    add("thigh bracket to gear housing", f"{d['count']} dowels {d['d_mm']} mm h6 in reamed H7, screws only clamp", 1.0, rd, pi / 4 * d["d_mm"]**2, d["d_mm"] * (c["thigh_t"] - 1.2), "dowel shear", "7075 bearing", d["count"])
    out[-1]["wall_beside_dowel_mm"] = round((w - d["d_mm"]) / 2, 2)
    ro = L.r_lug_o; ri = L.r_ring2; h = c["lug_t"]
    add("ring 2 to gear housing", "6 lugs 5 H7/g6, bond only fills the play", r2, (ro + ri) / 2, 4.98 * h, (ro - ri) * h, "steel shear", "7075 bearing", 6)
    d = me["shank_dowels"]; rs = L.obd - 4.3
    add("output flange to shank", f"{d['count']} dowels {d['d_mm']} mm", 1.0, rs, pi / 4 * d["d_mm"]**2, d["d_mm"] * L.dowel_in, "dowel shear", "7075 bearing", d["count"])
    def bond(joint, share, r, l, why):
        A = 2 * pi * r * l; t = T * share * 1e3 / r / A; out.append(dict(joint=joint, carried_by=why, torque_Nm=round(T * share, 2), shear_MPa=round(t, 2), factor=round(S["loctite 648 at 80 C"] / t, 2)))
    bond("ring 1 in its 7075 cup", r1, L.r_ring1, L.z_ring1f - L.z_sh0 - 0.5, "Loctite 648 over the whole seat")
    bond("sun 1 tail in the rotor journal", mot, L.r_tail, L.z_hub1 - L.z_menc0 - 1.5, "Loctite 648 over the tail")
    # sun 2 sits in the plate like a spline: all teeth, pressure on the working depth
    m, z = b["m_mm"], b["z_sun"]; rt = m * z / 2; F = T * (1 - r2) * 1e3 / rt / z * SHARE; l = c["c1_plate_f"]
    out.append(dict(joint="sun 2 in the carrier-1 plate", carried_by=f"{z} teeth in a wire-cut bore of the same form", torque_Nm=round(T * (1 - r2), 1), hardest_N=round(F), bearing_MPa=round(F / ((L.r_plug - L.r2['sf'] - 0.1) * l), 1), factor=round(S["steel bearing"] / (F / ((L.r_plug - L.r2['sf'] - 0.1) * l)), 2)))
    n = me["joint_screws"]["count"]; tot = 1 - r2 if False else mot
    return out, dict(ring2=r2, ring1=r1, motor=mot), T0, T

def sleeve_fe():
    """The whole-sleeve runs in analysis/structure/sleeve.json: the drawn case, both codes, at the peak torque."""
    f = ROOT / "analysis/structure/sleeve.json"
    if not f.exists(): return None
    s = json.loads(f.read_text()); q = [r for r in s["rows"] if r["case"] == "asked for, slot only pushes"]
    e = [w["patch_ue"] for r in q for n, w in r["webs"].items() if n.startswith("30")]; p = max(r["peak_vm_MPa"] for r in q)
    return dict(source="analysis/structure/sleeve.json", torque_Nm=s["torque_out_Nm"], strain_on_the_gauged_webs_ue=[round(min(e)), round(max(e))], peak_MPa=round(p), factor_at_1_5_times=round(s["yield_assumed_MPa"] / p / 1.5, 2),
                drawn_for_ring_od_mm=round(2 * s["sizes_asked_for"]["ro"], 3))


FE_OVER_HAND = 0.525        # computed: 182 microstrain by finite elements over 348 by the formula below, on the knee


def gauge(L, T0, r2):
    """Slotted sleeve behind the teeth of ring 2 as a torque sensor: twelve webs in shear, plus bending of a short built-in web."""
    c = L.c; n = 12; r = L.r_ring2 - 0.15; t = c["neck_t"] - 0.15; rm = r - t / 2; w = 2 * pi * L.r_ring2 / n * (1 - c["neck_open"]); h = c["neck_l"] - 0.5
    F = T0 * r2 * 1e3 / rm / n; tau = F / (w * t); mid = 1.5 * tau; gam = mid / S["steel G"]; bend = F * h / 2 * 6 / (t * w * w)
    k = 1 / (1 / (n * 1.0) * (h / (w * t * S["steel G"] / 1.2) + h**3 / (S["steel E"] * t * w**3)))          # N/mm all webs
    return dict(webs=n, web_mm=[round(w, 2), round(h, 2), round(t, 2)], force_per_web_N=round(F), mean_shear_MPa=round(tau, 1), strain_45deg_ue=round(gam / 2 * 1e6), root_bending_MPa=round(bend, 1),
                twist_stiffness_Nm_per_rad=round(k * rm**2 / 1e3), signal_mV_per_V=round(2.0 * gam / 2 * 2 / 4 * 2 * 1e3, 3),
                ripple="three planets give waves of order 3, 6, 9, 12 round the ring; four bridges a quarter turn apart add to zero for all but 12",
                kind="computed by hand: parabolic shear in a web; the web is wider than it is long, so the finite element numbers below count, not these", finite_element=sleeve_fe())

def main():
    L = Layout(); out, sh, T0, T = rows(L); g = gauge(L, T0, sh["ring2"]); f = g["finite_element"]; ok = all(x["factor"] >= WANT for x in out)
    own = f and abs(f["drawn_for_ring_od_mm"] - 2 * L.r_ring2) < 1.0 and abs(f["torque_Nm"] - T0) < 1; e = f["strain_on_the_gauged_webs_ue"][0] if own else round(FE_OVER_HAND * g["strain_45deg_ue"])
    g["strain_to_quote_ue"] = e; g["quoted_from"] = "finite elements, analysis/structure/sleeve.json" if own else f"hand figure times {FE_OVER_HAND}, the ratio found on the knee"; g["signal"] = "good" if e >= 150 else "weak: under 150 microstrain at the peak, thin the sleeve (cad/layout.py neck_t) or accept a coarser torque reading"
    if not own: g["finite_element"] = None
    d = {"_kind": "computed by hand, cad/joints.py; strengths assumed", "torque_shares": {k: round(v, 4) for k, v in sh.items()}, "overload_Nm": T, "wanted_factor": WANT, "joints": out, "torque_sensor": g, "ok": ok}
    (ROOT / "cad" / "out" / "joints.json").write_text(json.dumps(d, indent=1))
    for x in out: print(f"{x['joint']:34s} {x['torque_Nm']:7.1f} N·m  factor {x['factor']:5.2f}  {x['carried_by']}")
    print(f"torque gauges: {g['strain_to_quote_ue']} microstrain at {T0:g} N·m ({g['quoted_from']}), signal {g['signal']}")
    for _, t in weak_joints(L): print("TOO WEAK", t)
    return 0 if ok else 1
if __name__ == "__main__": sys.exit(main())
