"""Fits of the output bearing from cold to hot, side by side. python analysis/bearing/heat.py writes heat.json, heat.md and report.json."""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); HERE = pathlib.Path(__file__).resolve().parent
from knee import bearing as b, motion
CASES = [("maker's proposal", dict(hub="g5", seat="J6")), ("THK's advice", dict(hub="g5", seat="H7")), ("ours", dict(b.FITS)), ("ours, tighter seat", dict(hub="f6", seat="P6")),
         ("maker's, hub ground to each bearing", dict(hub="g5", seat="J6", matched_um=2.5)), ("ours, hub ground to each bearing", dict(b.FITS, matched_um=2.5)), ("steel hub and steel seat", dict(hub="h5", seat="H6", hub_mat="steel", seat_mat="steel"))]
r = motion.robot(); lever = (r["shank"] + r["ankle"]) * 1000
f = lambda v, d=0: f"{v[0]:.{d}f} / {v[1]:.{d}f} / {v[2]:.{d}f}"
out, L = [], ["# Output bearing, cold to hot", "", "Made by `python analysis/bearing/heat.py` from design/knee.json. computed. Each cell is 1 build in 100 low / median / 1 in 100 high, 20,000 builds drawn evenly inside the tolerances. Play is on the diameter, minus is preload. Seat minus is loose.", "",
     "| fit (hub, seat) | C | hub on inner ring, um | outer ring in seat, um | play, um | free tilt each way, mrad | tilt at the hardest walking instant, mrad | static factor there |", "|---|---|---|---|---|---|---|---|"]
for nm, kw in CASES:
    h = b.seat_heat(**kw); w = b.wobble(heat=h); out.append(dict(name=nm, heat=h, wobble=w))
    for a, c in zip(h["rows"], w["rows"]): L.append(f"| {nm} ({h['hub']}, {h['seat']}) | {a['T_C']:.0f} | {f(a['hub_interference_um'])} | {f(a['seat_interference_um'])} | {f(a['play_um'])} | {f(a['free_tilt_mrad'], 2)} | {f(c['tilt_mrad'], 2)} | {min(c['fs']):.2f} |")
chk = b.roller_set_check()
L += ["", f"One mrad of tilt is {lever / 1000:.2f} mm sideways at the foot, {lever:.0f} mm below the knee.", "",
      f"The roller model: {chk['rollers']['n']} rollers of {chk['rollers']['roller_d_mm']:.1f} mm, {chk['rollers']['L_eff_mm']:.2f} mm effective length, chosen so that THK's static rating and THK's tilt at 10 Nm come out. The other four points of the tilt curve then agree within {100 * max(abs(t['model_mrad'] / t['maker_mrad'] - 1) for t in chk['tilt']):.1f} %, and the dynamic rating, which was not used, comes out at {chk['C_model_N']:.0f} N against {chk['C_catalogue_N']:.0f} N in the catalogue. THK's curve is a theoretical one, not a test.",
      "A miss on the way: our first guess (72 rollers, 1.5 mm effective) was 1.7 times too stiff and made the static factor look three times better than the maker's formula.", "",
      "K6, M6 and N6 limits were worked out by the ISO 286-1 rule, not read from a table. Bearing steel 12.5e-6 per K, 7075 23.4e-6. Hub, bearing and housing are taken at one temperature."]
(HERE / "heat.json").write_text(json.dumps(out, indent=1, default=float)); (HERE / "heat.md").write_text("\n".join(L) + "\n")
R = b.report(); (HERE / "report.json").write_text(json.dumps(R, indent=1, default=float)); print("\n".join(L))
o = R["output"]; print({k: o[k] for k in ("walk_peak", "life", "hard")}); print(R["planets"]); print(R["rotor"])
