"""What the output bearing's bore and section buy: every catalogue crossed roller under the walking stride and the one-foot landing, at three sideways offsets of the foot,
and the grams a wider bore costs the parts around it. python analysis/bearing/bore.py writes bore.json and bore.md."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]; HERE = pathlib.Path(__file__).resolve().parent
from knee import bearing as b
from layout import Layout, load
L = Layout(); RHO = 2.81e-3; R = L.R; base = b.catalogue()["RAU5005"]
ann = lambda ro, ri, t: math.pi * (ro**2 - ri**2) * t * RHO
KEEP, WALL, ROOM = 4.6, 2.3, 2.0                    # mm: housing outside the ring with keeper screws (cad/layout.py), the least wall without them (assumed: ring glued and held by a snap ring), room the thigh bracket needs to R (cad/layout.py guard)
def around(q):
    """7075 round the bearing, g, against the RAU5005 layout: housing ring, hub ring under the inner race, and the plate that reaches out to it."""
    D, d, B = q["D_mm"] / 2, q["d_mm"] / 2, q["B_mm"]
    out = lambda D: min(max(D + KEEP, L.r_gh), R - ROOM); hs = ann(out(D), D, B) - ann(out(L.obD), L.obD, L.obB)
    hub = ann(d, d - 3.0, B) + ann(d, L.obd, L.c["c2_plate_f"]) + ann(d, L.obd, L.c["flange_t"]) - ann(L.obd, L.obd - 3.0, L.obB)      # 3 mm hub wall, the rest pocketed
    return hs, hub, out(D) - D
rows = []
for q in sorted((x for x in b.catalogue().values() if x["group"] == "output_bearing"), key=lambda x: x["mass_g"]):
    hs, hub, wall = around(q); r = dict(id=q["id"], maker=q["maker"], d=q["d_mm"], D=q["D_mm"], B=q["B_mm"], mass_g=q["mass_g"], C0_N=q["C0_N"], around_g=hs + hub, total_change_g=q["mass_g"] - base["mass_g"] + hs + hub, wall_left_mm=wall, keeper_screws_fit=wall >= KEEP - 1e-6, fits=wall >= WALL)
    for off in (0.0, 15.0, 35.0):
        lo = b.knee_loads(offset_mm=off); f = lambda x: float(b.crossed_roller(q, x["Fr_N"], x["M_Nm"], x["Fa_N"])["fs"])
        r[f"at_{off:.0f}"] = dict(walk=float(b.crossed_roller(q, lo["Fr_N"], lo["M_Nm"], lo["Fa_N"])["fs"].min()), flat=f(lo["hard"]["flat"]), edge=f(lo["hard"]["edge"]), L10_h=b.swing_life_h(q, lo)["L10_h"])
    M = b.knee_loads(offset_mm=15.0)["M_Nm"].max(); r["tilt_mrad_at_walk"] = b.roller_share(q, 0, float(M))["tilt_mrad"]
    rows.append(r)
out = dict(kind="computed from catalogue ratings and cad/layout.py; loads from knee.motion with the assumptions in knee/bearing.py", foot_offset_design_mm=b.foot_offset_mm(), rows=rows)
(HERE / "bore.json").write_text(json.dumps(out, indent=1))
T = ["# What the crossed roller's bore buys", "", "Made by `python analysis/bearing/bore.py`. Static factor by the maker's formula. Landing: one foot, 0.10 m drop, force through the knee from knee.motion.impact. Edge: 25 mm further out plus 7 % side force, assumed. Below 1 means the races dent.", "",
     "| bearing | size, mm | g | change with the metal round it, g | wall left outside, mm | walk, at 15 mm | landing flat at 0 / 15 / 35 mm | landing on the edge at 0 / 15 / 35 mm | L10 at 15 mm, h | tilt at the walking moment, mrad |", "|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    g = lambda k: " / ".join(f"{r[f'at_{o}'][k]:.2f}" for o in (0, 15, 35))
    T.append(f"| {r['id']} | {r['d']}x{r['D']}x{r['B']} | {r['mass_g']} | {r['total_change_g']:+.0f} | {r['wall_left_mm']:.1f}{'' if r['fits'] else ' does not fit'} | {r['at_15']['walk']:.2f} | {g('flat')} | {g('edge')} | {r['at_15']['L10_h']:.0f} | {r['tilt_mrad_at_walk']:.2f} |")
(HERE / "bore.md").write_text("\n".join(T) + "\n"); print("\n".join(T))
