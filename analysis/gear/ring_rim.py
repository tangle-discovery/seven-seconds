"""Ring 2 when the housing only guides it: tooth root stress with the rim free to bend between planets until it meets the housing. NGSolve, whole ring, three planets.
Every tooth sees the whole pattern once per planet, so the swing at one root spot is what counts. The gap is a fixed size, so a harder pull closes it sooner and the factor falls: 210 N·m is run by itself, not scaled. Writes ring_rim.json. python analysis/gear/ring_rim.py"""
import json, math, sys
import tooth_fe as t
from tooth_fe import gear, ROOT, HERE, CA
from knee import structure
d = structure._design(); st = dict(d["gear"]["stage2"]); m, z = st["m_mm"], st["z_ring"]; cp, I = t.contact_points(st); T = structure.ring_torque(d)["ring2_Nm"]
wt = T * 1000 / st["planets"] / (m * z / 2) / st["face_mm"]; wn = wt / CA; rf = I["ring"]["rf_mm"]; loads = [(round(k * z / st["planets"]), cp["ring"], 1) for k in range(st["planets"])]
rows = []; f = HERE / "ring_rim.json"
held = t.ngs(st, "ring", loads, 6, order=3, outer=st["od_mm"] / 2, w_n=wn, sweep=True)
fine = t.ngs(st, "ring", loads, 10, order=3, outer=st["od_mm"] / 2, w_n=wn, sweep=True)
base = dict(loaded_root_MPa=held["R"]["sigma"], swing_MPa=held["sweep"]["worst_range_MPa"], at_max=held["sweep"]["at_max"], at_min=held["sweep"]["at_min"], dofs=held["dofs"], finer_mesh_swing_MPa=fine["sweep"]["worst_range_MPa"], finer_mesh_dofs=fine["dofs"]); print("gripped", base, flush=True)
def hot_gap():
    """Radial gap in mm at 80 C, tightest and loosest build, from tolerances/stack.json"""
    r = [q for q in json.loads((ROOT / "tolerances/stack.json").read_text())["fits"]["second ring gear"]["gap_on_diameter_um"] if q["T_C"] == 80][0]; return round(r["low"] / 2000, 3), round(r["high"] / 2000, 3)


old = json.loads(f.read_text())["guided"] if f.exists() and sys.argv[1:2] == ["more"] else []; lo, hi = hot_gap()
for rim, gap, over in ((2.1, hi, 1), (2.1, hi, 1.5), (2.1, lo, 1), (2.1, lo, 1.5), (1.8, hi, 1), (1.4, hi, 1)):
    same = [q for q in old if abs(q["rim_mm"] - rim) < 1e-6 and abs(q["gap_um"] - gap * 1000) < .1 and abs(q.get("torque_out_Nm", 140) - 140 * over) < 1]
    if same: rows.append(dict(same[0], torque_out_Nm=140 * over, swing_over_gripped=same[0]["swing_MPa"] / base["swing_MPa"] / over)); continue          # the ring and its load have not changed since those runs
    n = t.ngs(st, "ring", loads, 6, order=3, outer=rf + rim, w_n=wn * over, sweep=True, guided=gap)
    rows.append(dict(torque_out_Nm=140 * over, swing_over_gripped=n["sweep"]["worst_range_MPa"] / base["swing_MPa"] / over, rim_mm=rim, rim_in_modules=rim / m, gap_um=gap * 1000, loaded_root_MPa=max(n["R"]["sigma"], n["L"]["sigma"]), swing_MPa=n["sweep"]["worst_range_MPa"], at_max=n["sweep"]["at_max"], at_min=n["sweep"]["at_min"], raw_swing_MPa=n["sweep"]["raw_swing_MPa"], over_gripped=max(n["R"]["sigma"], n["L"]["sigma"]) / base["loaded_root_MPa"] / over, steps=n["contact_steps"], last_step_mm=n["last_step_mm"], dofs=n["dofs"]))
    print({k: round(v, 4) for k, v in rows[-1].items()}, flush=True)
    f.write_text(json.dumps(dict(_about=__doc__, torque_out_Nm=140, line_load_t_N_mm=wt, gripped=base, guided=rows, kind="computed, no K factors"), indent=1))
