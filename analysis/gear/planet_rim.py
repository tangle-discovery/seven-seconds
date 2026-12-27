"""Why the two codes differ on the planet: CalculiX held the bore still, NGSolve let the pin push it. Same code, both supports, plus the stress every tooth sees in one turn,
and the same for thinner and thicker rims. Writes planet_rim.json"""
import json, sys, pathlib
import tooth_fe as t
from tooth_fe import gear, ROOT, HERE, CA
d = json.loads((ROOT / "design/knee.json").read_text()); g = dict(d["gear"]); g["T_peak_Nm"] = json.loads((ROOT / "design/spec.json").read_text())["peak_torque_Nm"]
ev = gear.evaluate(g); out = {}
for tag in ("stage2", "stage1"):
    st, e = g[tag], ev[tag]; cp, I = t.contact_points(st); wt = e["Ft_N"] / st["face_mm"]; wn = wt / CA; z = st["z_planet"]; rb = e["planet_bore_mm"] / 2
    loads = [(0, cp["planet_sun"], 1), (z // 2, cp["planet_ring"], -1)]
    a = t.ngs(st, "planet", loads, 8, inner=rb, w_n=wn)["R"]["sigma"]; rows = []
    for f in (0.0, -1.0, 1.0):
        rim = I["planet"]["rf_mm"] - rb; r2 = I["planet"]["rf_mm"] - rim * (1 + .35 * f)
        n = t.ngs(st, "planet", loads, 8, inner=r2, w_n=wn, pin_support=True, sweep=True); s = n["sweep"]
        rows.append(dict(rim_mm=I["planet"]["rf_mm"] - r2, rim_in_modules=(I["planet"]["rf_mm"] - r2) / st["m_mm"], loaded_tooth_MPa=n["R"]["sigma"], **s)); print(tag, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in rows[-1].items() if not k.startswith("per")}, flush=True)
    out[tag] = dict(bore_held_MPa=a, line_load_t_N_mm=wt, rims=rows); print(tag, "bore held", a, flush=True)
(HERE / "planet_rim.json").write_text(json.dumps(out, indent=1))
