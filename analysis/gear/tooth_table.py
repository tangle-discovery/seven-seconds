"""Writes tooth_fe.md from tooth_fe_stage1.json, tooth_fe_stage2.json, planet_rim.json and ring_rim.json, and checks the sun flanks with a second hand sum. python analysis/gear/tooth_table.py"""
import json, math
import tooth_fe as t
from tooth_fe import gear, HERE, CA
from knee import structure
L = ["# Tooth root stress, three ways", "", "Made by `python analysis/gear/tooth_table.py`. 140 Nm at the output, one tooth pair carrying at the outer point of single contact, no load factors in any of the three, MPa. computed.", "",
     "| gear | by hand, ISO 6336-3 | CalculiX | NGSolve | NGSolve against CalculiX | hand against CalculiX | last mesh step, CalculiX | last mesh step, NGSolve |", "|---|---|---|---|---|---|---|---|"]
for s in ("stage1", "stage2"):
    d = json.loads((HERE / f"tooth_fe_{s}.json").read_text())
    for n, r in d["parts"].items(): L.append(f"| {s} {n} | {r['hand_ISO_MPa']:.0f} | {r['calculix_MPa']:.0f} | {r['ngsolve_MPa']:.0f} | {r['gap_fe_pct']:+.0f} % | {r['gap_iso_ccx_pct']:+.0f} % | {r['conv_ccx_pct']:+.1f} % | {r['conv_ngs_pct']:+.1f} % |")
_d = structure._design()["gear"]; ev_ = gear.evaluate(_d, 140.0); _s = _d["stage2"]; KF_ = gear.K["KA"] * gear.K["KV"] * float(gear.khb(_s["face_mm"], _s["m_mm"] * _s["z_sun"])) * gear.K["KHa"] * gear.K["Kg"][_s["planets"]]
pr = json.loads((HERE / "planet_rim.json").read_text()); rr = json.loads((HERE / "ring_rim.json").read_text())
L += ["", "The two programs share nothing but the tooth outline: CalculiX has a sector of three teeth with a point load and the back held still, NGSolve the whole gear with a spread load.", "",
      "Gaps over 10 %:", "",
      "- **Planets, NGSolve far under CalculiX.** The support is the reason. CalculiX holds the bore still; in NGSolve the pin pushes it. With the bore held, NGSolve gives " + " and ".join(f"{pr[s]['bore_held_MPa']:.0f} MPa ({s})" for s in ("stage1", "stage2")) + ", within 2 % of CalculiX.",
      "- **Hand above both on suns and planets, 22 to 28 %.** Probably its notch and lever factors, which are made for all gears of a kind and not for this outline. We did not take them apart, so this is an opinion. The hand figure is the cautious one, and gear.py uses it.",
      "- **Rings.** The hand figure uses a form factor fitted to these runs (YFS_RING 3.65), so its agreement proves nothing. The usual one, made for a rack, would read about 40 % high.", "",
      "What the tooth sum leaves out, and what we found there:", "",
      "| part | what bends | stress swing per turn, MPa |", "|---|---|---|"]
for s in ("stage1", "stage2"):
    for r in pr[s]["rims"]: L.append(f"| planet, {s}, rim {r['rim_mm']:.2f} mm | the rim on its pin, plus teeth both ways | {r['worst_range_MPa']:.0f} |")
L.append(f"| ring 2, gripped by its housing | teeth | {rr['gripped']['swing_MPa']:.0f} |")
for r in rr["guided"]: L.append(f"| ring 2, guided, rim {r['rim_mm']:.1f} mm, {r['gap_um']:.0f} um of air, {r['torque_out_Nm']:.0f} N·m | teeth and rim between planets | {r['swing_MPa']:.0f} ({r['swing_over_gripped']:.2f} times gripped at the same torque) |")
rs = json.loads((HERE / "ring_second.json").read_text())
L += ["", "The guided ring in a second code (FEniCSx on a Gmsh mesh, own contact loop), swing in MPa: " + "; ".join(("gripped" if q["rim_mm"] is None else f"{q['gap_um']:.0f} um of air") + f", {q['torque_out_Nm']:.0f} N·m, {q['dofs'] / 1000:.0f} thousand unknowns: {q['swing_MPa']:.0f}" for q in rs["rows"]) + ". The coarsest mesh, 179 thousand unknowns, reads 12 to 17 % above the finer ones and puts its peak on a tooth beside the planet where they show none; we take that for a mesh fault and do not count it.",
      f"knee/gear.py uses {ev_['stage2']['ring_range_MPa'] / KF_:.0f} MPa before load factors at 140 N·m and the same loose, hot fit." if ev_ else "", "", "An earlier reference for the gripped ring, 1,346 MPa, came from one badly meshed tooth. It made the guided ring look 1.3 times worse than a gripped one where it is more than twice as bad (faults.md)."]
L += ["", "ISO 6336-3 gives a loose ring 1.46 at 1.4 mm, 1.17 at 1.8 mm and 1.00 from 2.1 mm up. We use our own larger figures.", "", "# Flanks of the suns, two hand sums", "",
      "| sun | ISO 6336-2 in gear.py, with load factors, MPa | Hertz at the inner point of single contact, same load factors, MPa | gap |", "|---|---|---|---|"]
note, low = [], []; g = dict(structure._design()["gear"]); g["T_peak_Nm"] = 140.0; ev = gear.evaluate(g)
for s in ("stage1", "stage2"):
    st, e = g[s], ev[s]; cp, I = t.contact_points(st); m, a = st["m_mm"], st["centre_mm"]; rb1, rb2 = I["sun"]["rb_mm"], I["planet"]["rb_mm"]; aw = math.acos((rb1 + rb2) / a); full = a * math.sin(aw); pb = math.pi * m * CA
    r1 = math.sqrt(I["sun"]["ra_mm"]**2 - rb1**2) - pb; r2 = full - r1; F = e["Ft_N"] / CA * gear.K["KA"] * gear.K["KV"] * float(gear.khb(st["face_mm"], m * st["z_sun"])) * gear.K["KHa"] * gear.K["Kg"][st["planets"]]
    p = math.sqrt(F / st["face_mm"] * (1 / r1 + 1 / r2) * 206e3 / (2 * math.pi * .91)); h = e["sigma_H_sun_MPa"]; Ze = math.sqrt((4 - e["eps_sun"]) / 3); L.append(f"| {s} | {h:.0f} | {p:.0f} | {100 * (p / h - 1):+.0f} % |"); rp = rb1 * math.tan(aw); ZB = math.sqrt(rp * (full - rp) / (r1 * r2)); note.append((s, 1 / Ze, ZB, p / h, ZB / 1.06 / Ze)); low.append(ev["sf"][f"s{s[-1]}_contact_sun"] * h / p)
L += ["", "Where the gap comes from: ISO takes something off for the time two pairs share the load, the plain sum does not (" + ", ".join(f"{n[0]} {100 * (n[1] - 1):.0f} %" for n in note) + "). The other way, gear.py uses 1.06 for the step from the pitch point to the inner point, and the true step here is " + " and ".join(f"{n[2]:.3f}" for n in note) + ". Together they predict " + " and ".join(f"{100 * (n[4] - 1):+.0f} %" for n in note) + "; the sums differ by " + " and ".join(f"{100 * (n[3] - 1):+.0f} %" for n in note) + ".",
      f"By the plain sum the lowest contact factor at 140 Nm is {min(low):.2f} and not {min(ev['sf']['s1_contact_sun'], ev['sf']['s2_contact_sun']):.2f}."]
lim = gear.MATERIALS["18CrNiMo7-6"]; end = lim["sHlim"] * gear.Z_LVR; slope = math.log(5e7 / 1e5) / math.log(lim["zst"]); cyc = lambda S: 5e7 * (S / end)**-slope; kf = lambda s: gear.K["KV"] * float(gear.khb(g[s]["face_mm"], g[s]["m_mm"] * g[s]["z_sun"])) * gear.K["KHa"] * gear.K["Kg"][g[s]["planets"]]
s1 = ev["stage1"]["sigma_H_sun_MPa"]; nom = s1 / 1.06 / math.sqrt(kf("stage1")); hz = s1 * ev["sf"]["s1_contact_sun"] / min(low)
from knee import motion
import numpy as np
c = dict(motion.duty("squat")); Tq = np.asarray(c["torque_Nm"]); fat = gear.fatigue(g, ev, dict(c, torque_Nm=Tq * 140 / np.abs(Tq).max()), life_h=1e4 * c["period_s"] / 3600)["damage"]
L += ["", "# Why the first sun may carry it, and for how long", "",
      f"At 140 N·m the first sun's flank sees {s1:,.0f} MPa with every load factor in, {hz:,.0f} by the plainer sum, and {nom:,.0f} MPa as the nominal stress that gear tests are quoted in. ISO 6336-2 allows case hardened steel 1.6 times its endurance limit for up to 100,000 contacts, falling to 1.0 at 50 million; "
      f"with the endurance limit we assume (1,500 MPa, less {100 * (1 - gear.Z_LVR):.0f} % for oil and finish) the line is met at about {round(cyc(s1), -4):,.0f} contacts, or {round(cyc(hz), -4):,.0f} by the plainer sum. Tests stand behind it: on an FZG rig, case carburised 18CrNiMo7-6 pinions at a nominal 1,800 MPa, more than ours, pitted after 7.1 and 12.4 million load cycles "
      "(two heat treatments, one example of each; N. Blech and others, Forschung im Ingenieurwesen 2023, https://doi.org/10.1007/s10010-022-00608-9, open copy read by us). Those teeth were module 5 with 18 teeth or fewer, ours is module 0.5, so size, skin depth and oil film are not the same and no test of our size is on file.",
      "", f"After ten thousand squats at the full 140 N·m the first sun has used {100 * fat['stage1_contact_sun']:.0f} % of that life. We expect it to be polished or grey and not pitted; grey staining is not computed. The flank is not the weak place: the same squats use {100 * fat['stage2_bend_ring']:.0f} % of ring 2's tooth roots and {100 * fat['stage2_bend_planet']:.0f} % of planet 2's. "
      f"The first of them reaches the ISO line after about {round(1e4 / max(fat['stage2_bend_ring'], fat['stage2_bend_planet']), -3):,.0f} full-torque squats. That line is drawn where one tooth in a hundred is expected to crack, and a cracked root ends the knee, unlike a pitted flank. The numbers are computed; the allowed stresses are assumed from ISO 6336-5 quality MQ, as remembered and not read from the standard."]
(HERE / "tooth_fe.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
