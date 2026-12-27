"""Gear masses: the model in knee/gear.py beside the solids of our own drawing, part by part. python analysis/gear/mass_fit.py writes mass_fit.json and mass_fit.md.
Volumes are taken from cad/parts.py itself, so the table is as new as the drawing code."""
import json, math, pathlib, subprocess, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]; HERE = pathlib.Path(__file__).resolve().parent
from knee import gear, structure
from layout import Layout
import parts as P
OLD = dict(sun1=1.8, planets1=7.2, ring1=25.7, carrier1=10.8, sun2=10.1, planets2=35.4, ring2=37.7, carrier2=36.4, pins_bearings=38.1, grease_retainers=4.5)      # the model before this fit, commit e011a24
S, A, K = 7.85e-3, 2.81e-3, 1.32e-3
def vol(x):
    x = x if isinstance(x, (list, tuple)) else [x]; return sum(vol(q) if isinstance(q, (list, tuple)) else getattr(q, "volume", 0.0) for q in x)
def drawn(L):
    N1, N2 = L.g1["planets"], L.g2["planets"]; one = lambda f, n: vol(f(L, n)[0])
    r = lambda n: one(P.pin, n) + one(P.needles, n) + 2 * one(P.planet_washers, n)
    return dict(sun1=vol(P.sun1(L)) * S, planets1=N1 * one(P.planet, 1) * S, ring1=vol(P.ring1(L)) * S + vol(P.ring1_cup(L)) * A, carrier1=(vol(P.carrier1_front(L)) + vol(P.carrier1_rear(L))) * S, sun2=vol(P.sun2(L)) * S,
                planets2=N2 * one(P.planet, 2) * S, ring2=vol(P.ring2(L)) * S, carrier2=vol(P.carrier2(L)) * A, pins_bearings=(N1 * r(1) + N2 * r(2)) * S, grease_retainers=(vol(P.thrust_ring(L)) + vol(P.grease_shield(L))) * K + 2.4)
if __name__ == "__main__":
    d = structure._design(); g = dict(d["gear"]); g["T_peak_Nm"] = structure._spec()["peak_torque_Nm"]; ev = gear.evaluate(g); mod = gear._summary(g, ev)["mass_g"]; cad = drawn(Layout())
    L = ["# Gear masses: model against drawing", "", "Made by `python analysis/gear/mass_fit.py`. Drawing = volumes of the solids in cad/parts.py times density. Grease (2.4 g) is an estimate in both.", "", "| part | model before | model now | drawing | now minus drawing |", "|---|---|---|---|---|"]
    for k, v in cad.items(): L.append(f"| {k} | {OLD[k]:.1f} | {mod[k]:.1f} | {v:.1f} | {mod[k] - v:+.1f} |")
    L.append(f"| **all** | {sum(OLD.values()):.0f} | {sum(mod.values()):.0f} | {sum(cad.values()):.0f} | {sum(mod.values()) - sum(cad.values()):+.1f} |")
    (HERE / "mass_fit.json").write_text(json.dumps(dict(before=OLD, model=mod, drawing=cad, total=dict(before=sum(OLD.values()), model=sum(mod.values()), drawing=sum(cad.values())), kind="computed"), indent=1, default=float)); (HERE / "mass_fit.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
    WHY = """
What the 53 g were (208 g in the model against 261 g in the first drawing), now that both sides are split by part:

- about 20 g: the disc that holds ring 1 was drawn in steel. The designer has since made it a separate 7075 cup, so this part of the gap closed on the drawing's side.
- about 12 g: the model priced the first carrier in aluminium. It is drawn in steel.
- about 10 g: the seat of the crossed roller is one piece with the second carrier and was in nobody's model.
- about 7 g: the tail of sun 1 through the rotor bearings was missing (3 g since the tail was made thinner).
- about 5 g: washers and longer pins. Ring 2 and the planets were 2 g too heavy.

The formulas now follow the drawing's own rules, so they scale with the sizes; they were set on this one design and are checked on no other. Types that were not drawn (Wolfrom, cycloid) got the hub and the tail, nothing else.
Hub and tail are now counted here, so `output_flange` in knee/actuator.py should shrink to the drawing's loose flange (11.6 g in cad/out/masses.json).
"""
    with open(HERE / "mass_fit.md", "a") as f: f.write(WHY)
