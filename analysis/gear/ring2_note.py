"""What the shop must keep for ring 2's factor to hold: stock, case, roundness, root. Writes ring2_note.md (sheet note, order text, reasons) and ring2_note.json.   python analysis/gear/ring2_note.py"""
import json, math, sys
import tooth_fe as t
from tooth_fe import gear, ROOT, HERE
d = json.loads((ROOT / "design/knee.json").read_text()); g = d["gear"]; st = g["stage2"]; ev = gear.evaluate(g, 140.0); a = gear.ALPHA; cp, I = t.contact_points(st); half, info = gear.tooth_half(st["z_ring"], st["m_mm"], st["x_ring"], True, thin_mm=.5 * (.018 + .012 * st["m_mm"]), tip_cut_mm=gear.tip_cut(st, "ring"), n=40)
stock, tol, grow, keep, case = .035, .007, .015, .09, (.16, .20)                          # mm: stock on each flank and its tolerance, change of size, case that must be left on a flank, case out of the furnace. Our choices
round_max = .06                                                                          # largest radius minus smallest, free ring, after the quench
shift = round_max / 2 * math.hypot(math.sin(a), math.cos(a) / 2) + grow * math.sin(a)       # an oval ring of +-A moves a flank A sin(20) outward and A/2 cos(20) along; both at their worst add as a right angle
least, most = stock - tol - shift, stock + tol + shift; left = case[0] - most; tip = 2 * min(abs(p[0]) for p in half if math.hypot(*p) < info["ra_mm"] + .02) - 2 * stock
under = .075; w = 150.7 / t.CA; th = gear.tooth_half; s = []
for e in (0.0, under - (stock - tol)):                                                   # metal the undercut takes from each side of the root beyond the finished flank, at the least stock
    gear.tooth_half = lambda *q, thin_mm=0.0, **k: th(*q, thin_mm=thin_mm + 2 * e, **k); s.append(t.ccx(st, "ring", cp["ring"], w, 16, "note", outer=st["od_mm"] / 2)["sigma"])
gear.tooth_half = th; more = s[1] / s[0]; print('undercut raises the tooth stress by', more, s, flush=True); m = st["m_mm"]; rf = I["ring"]["rf_mm"]; rim = st["od_mm"] / 2 - rf; T1, T2 = 3.07 * gear.RING_UNDERCUT / m, .381 * (rf + rim / 2) / (rim * m); loss = math.hypot(T1, T2) / math.hypot(T1 / gear.RING_UNDERCUT, T2); assert abs(more / gear.RING_UNDERCUT - 1) < .01
f140, f210 = (gear.evaluate(g, T)["sf"]["s2_bend_ring"] for T in (140.0, 210.0)); nit = json.loads(json.dumps(g)); nit["stage2"]["ring_material"] = "31CrMoV9 nitrided"; fn = lambda T: gear.evaluate(nit, T)["sf"]["s2_bend_ring"]
def torque_for(x):
    lo, hi = 20.0, 200.0
    for _ in range(40): q = (lo + hi) / 2; lo, hi = (q, hi) if fn(q) > x else (lo, q)
    return lo
T12, T10 = torque_for(1.2), torque_for(1.0); D = lambda r: 2 * r
out = dict(stock_per_flank_mm=stock, stock_tol_mm=tol, case_as_hardened_mm=case, flank_moves_at_the_gate_mm=shift, removed_least_mm=least, removed_most_mm=most, case_left_on_flank_mm=left, roundness_gate_mm=round_max, size_gate_mm=grow, undercut_mm=under, undercut_raises_tooth_stress_pct=100 * (more - 1), undercut_raises_swing_pct=100 * (loss - 1), tip_land_finished_mm=tip,
           factor_140=f140, factor_210=f210, factor_without_undercut=[f140 * loss, f210 * loss], nitrided_factor_140=fn(140.0), nitrided_torque_for_1_2_Nm=T12, nitrided_torque_for_1_0_Nm=T10, kind="computed from the drawing; stock, case and gates are our choices, no shop has agreed to them")
assert least > .003 and left >= keep and under > most + .005, (least, left, under, most)          # an undercut shallower than the deepest hard cut leaves a step at the root
(HERE / "ring2_note.json").write_text(json.dumps(out, indent=1))
note = [f"18CrNiMo7-6. Before hardening: cut teeth with a protuberance cutter, undercut {under:.3f} each side at the root, {stock:.3f} +-{tol:.3f} stock on each flank.",
        f"Mask sleeve, windows and lugs. Low pressure carburise, gas quench, temper. Case {case[0]:.2f} to {case[1]:.2f} to 550 HV, on flanks and roots.",
        f"GATE after temper, ring free, over pins in 24 gaps: radius largest minus smallest {round_max:.2f} max; mean radius within +-{grow:.3f} of the cut size. Over: do not finish the teeth, set aside.",
        f"Then grind outside h6 and lugs g6; finish flanks only, hard skived or ground, down to dia {D(info['r_form_mm']):.2f}. ISO 1328 class 7.",
        "ROOTS: NEVER TOUCHED AFTER THE FURNACE. No grinding, skiving, wire cutting or blending below that diameter. No step where flank meets root.",
        f"Case left on finished flanks {keep:.2f} min. Show: roundness before finishing, one profile trace down into the root, etch check of the flanks for burn, case depth on a cut sample from the same charge."]
order = f"""Ring gear 2 is the one part whose strength depends on how you make it. Its thin rim bends at every planet, so the tooth roots must keep the hard skin and the surface pressure the furnace gives them. Please cut the teeth soft with a protuberance cutter, so that the root is finished and undercut by {under:.3f} mm each side before hardening, with {stock:.3f} mm of stock on each flank. After hardening only the flanks may be cut or ground. The root may not be ground, skived, wire cut, blasted with grit or blended.

Measure the ring after tempering, lying free, over pins in 24 tooth gaps. If its largest and smallest radius differ by more than {round_max:.2f} mm, stop and tell us. Do not try to clean it up: at that point one flank would lose its skin. We would rather pay for the ring and a second one.

Please quote: how you hold the ring in the quench, the smallest module you have finished hard inside a ring, and the roundness you expect with a rim of {rim:.1f} mm. If you cannot do this, tell us before you start; we then need another ring, not a cheaper route to this one."""
L = ["# Ring 2: what the shop must keep", "", "Made by `python analysis/gear/ring2_note.py`. Computed from design/knee.json; the stock, case and gate are our choices and no shop has agreed to them yet.", "", "## Note on the ring 2 sheet, word for word", ""] + [f"{k + 1}. {n}" for k, n in enumerate(note)] + ["", "## Text for the order", "", order, "", "## Why these numbers", "",
     f"- An oval ring at the gate ({round_max:.2f} mm) that has also changed size by {grow:.3f} mm carries a flank up to {1000 * shift:.0f} um out of place. The hard cut then takes between {1000 * least:.0f} and {1000 * most:.0f} um, and {1000 * left:.0f} um of the thinnest case is left. The undercut is {1000 * under:.0f} um deep, so even the deepest cut ends without a step. A wider gate leaves black skin on one flank or no skin on the other.",
     f"- The undercut raises the tooth's own stress by {100 * (more - 1):.0f} % and the whole swing at the root by {100 * (loss - 1):.0f} % (CalculiX for the tooth, the law in knee/gear.py for the rim). With it ring 2 has {f140:.2f} at 140 N·m and {f210:.2f} at 210. The step that a flank tool leaves without an undercut is not in our model.",
     f"- The finished tooth is {tip:.2f} mm wide at its tip, so two skins of {case[1]:.2f} mm still leave a tough middle.",
     "- A published hardened ring with a 4 mm rim went from 32 to 175 um out of round (from the literature, source not on file). Our rim is half as thick and the ring smaller. We do not know what ours will do; the first ring from the furnace tells.",
     "", "## If the gate fails", "",
     f"The ring is set aside. One retry is worth it: temper again on a round plug and measure once more. If no shop can hold {round_max:.2f} mm, the same drawing in nitrided 31CrMoV9 fits without a hard cut. It has {fn(140.0):.2f} at 140 N·m, so the knee would then hold {T12:.0f} N·m at a factor of 1.2 and reach 1.0 at {T10:.0f} N·m.",
     "If somebody cuts or grinds the roots after hardening, no factor of ours holds. The maker found a thesis on another steel (4340) where wire cutting took the fatigue limit from about 900 to 300 MPa; a loss like that would leave about 0.5."]
(HERE / "ring2_note.md").write_text("\n".join(L) + "\n"); print("\n".join(L)); print(json.dumps(out, indent=0))
