"""The strongest rival to our nested two-stage train, drawn far enough to weigh it: a stepped planetary near 15:1. Sun drives the large planets, the small planets on the same shafts roll in a still ring, the carrier is the output.
Same walls and plates as our own drawing (cad/layout.py), same crossed roller hub, same sun tail. Drawn: every part that turns, the ring with a fixing sleeve like ours, needles, washers. Not drawn: housing, screws, cooling.
python analysis/gear/rival_stepped.py    writes rival_stepped.json and build/rival_stepped.step (make the folder build first)"""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]; HERE = pathlib.Path(__file__).resolve().parent
from build123d import *
import teeth
from knee import gear
from parts import cyl, ring, cut, pol, rev
from layout import Layout
S, A = 7.85e-3, 2.81e-3
g = gear.options("stepped", 16)[0]; ev = gear.evaluate(g); L = Layout(); N, a = g["planets"], g["centre_mm"]; m1, m2, z1, zs, z2, zr, b1, b2 = (g[k] for k in ("m1_mm", "m2_mm", "z_p1", "z_sun", "z_p2", "z_ring", "b1_mm", "b2_mm"))
x1, x2 = max(0.0, (17 - zs) / 17), max(0.1, (17 - z2) / 17)
j = gear._journals(ev["detail"]["Fpin_N"], m2 * (z2 - 2.5 + 2 * x2)); d, Dw, Z, C0, _, _, Lj = j
ph = [2 * math.pi * k / N for k in range(N)]; q = gear.DRAWN
# axial chain, mm: rear bosses, washer, large planets, small planets in the ring, washer, front plate, hub
zb0 = 0.0; zb1 = zb0 + Lj + 1.0; zp0 = zb1 + .35; zp1 = zp0 + b1; zq1 = zp1 + .8 + b2; zf0 = zq1 + .35; zf1 = zf0 + Lj + 1.0
wire = lambda m, z, x: teeth.external_wire(m, z, x, m * (z + 2 + 2 * x) / 2)
def ext(w, holes, h): return extrude(Face(w, holes), h, dir=(0, 0, 1))
sun = Pos(0, 0, zp0 - .3) * ext(wire(m1, zs, x1), [Wire.make_circle(g["sun_bore_mm"] / 2)], b1 + .6) + ring(g["sun_bore_mm"] / 2, max(4.0, g["sun_bore_mm"] / 2 + .7), zp0 - .3 - q["tail_mm"], zp0 - .29)
big = Pos(0, 0, zp0) * ext(wire(m1, z1, -x1 if x1 else 0.0), [], b1)
rw1, rw2 = m2 * (z2 + 2 + 2 * x2) / 2 + 1.0, m1 * (z1 - 2.5) / 2 - 1.6                       # the large planet's web is turned to 1.6 mm and holed; its rim stays 1.6 mm under the root
if rw2 > rw1 + 2: big = big - ring(rw1, rw2, zp0 - 1, zp0 + (b1 - 1.6) / 2) - ring(rw1, rw2, zp1 - (b1 - 1.6) / 2, zp1 + 1); big = cut(big, [cyl((rw2 - rw1) / 2 - .8, zp0 - 1, zp1 + 1, *pol((rw1 + rw2) / 2, t)) for t in [2 * math.pi * k / 5 for k in range(5)]])
small = Pos(0, 0, zp1) * ext(wire(m2, z2, x2), [], .8 + b2)
shaft = cyl(d / 2, zb0 + .4, zp0) + cyl(d / 2, zq1, zf1 - .4)
planet = cut(big + small + shaft, [cyl(1.25, zb0 - 1, zf1 + 1)])                              # drilled through for weight and grease; the small gear's root leaves no more
rr, ro = m2 * (zr + 2.5) / 2, m2 * (zr + 2.5) / 2 + max(1.4, 1.6 * m2)
ringg = Pos(0, 0, zp1 + .5) * ext(Wire.make_circle(ro), [teeth.ring_wire(m2, zr, 0.0, m2 * (zr - 1.8) / 2, rr)], b2 + .6)
lug = cut(ring(ro - 1.0, ro, zq1 + .1, zq1 + 3.1), [at for at in []]) + ring(ro - 1.0, ro + .01, zq1 + 3.0, zq1 + 5.2) + sum([Rot(0, 0, 60 * k) * Pos(ro + 1.6, 0, zq1 + 4.1) * Box(4.0, 5.0, 2.2) for k in range(6)], Part())   # sleeve and six lugs as on our ring 2
ro_n = d / 2 + Dw; rb = ro_n + 1.0; Rc = a + rb + 1.4
boss = lambda z0, z1: [cyl(rb + 1.4, z0, z1, *pol(a, t)) for t in ph]
hole = lambda z0, z1: [cyl(rb, z0, z1, *pol(a, t)) for t in ph]
hub_s = m1 * (zs + 2 + 2 * x1) / 2 + .45
rear = cut(ring(max(hub_s, a - rb - 1.5), Rc, zb0 + (zb1 - zb0 - q["c2_rear"]), zb1) + boss(zb0, zb1), hole(-1, zb1 + 1))
Rf = max(Rc, q["brg_shoulder"]); fit = min(Rc, m2 * (zr - 1.8) / 2 - .6)
front = cut(ring(max(5.3, a - rb - 1.5), q["brg_shoulder"], zf0, zf0 + q["c2_front"]) + boss(zf0, zf1), hole(zf0 - 1, zf1 + 1))
posts = cut(ring(a - 3.5, fit, zb1 - .01, zf0 + .01), [cyl(m1 * (z1 + 2) / 2 + .6, zb1 - 1, zp1 + .6, *pol(a, t)) for t in ph] + [cyl(m2 * (z2 + 2 + 2 * x2) / 2 + .6, zp1, zf0 + 1, *pol(a, t)) for t in ph])
hub = cut(ring(17.3, q["brg_seat"], zf0 + q["c2_front"] - .01, zf0 + q["c2_front"] + q["brg_wide"]), hole(zf0 - 1, zf1))
carrier = rear + front + posts + hub
needles = N * 2 * (Z * math.pi / 4 * Dw**2 * Lj + math.pi * (rb**2 - ro_n**2) * Lj + 2 * math.pi * (rb**2 - (d / 2)**2) * .3)
v = lambda s: sum(k.volume for k in s.solids())
drawn = dict(sun=v(sun) * S - gear._sun_tail(g["sun_bore_mm"]), input_tail=gear._sun_tail(g["sun_bore_mm"]), planets=N * v(planet) * S, ring=(v(ringg) + v(lug)) * S, pins_needles=needles * S, carrier=v(carrier) * A - gear._output_hub(), output_hub=gear._output_hub(), retainers_grease=5.0)
mod = ev["mass_g"]; body = [Pos(0, 0, 0) * sun, carrier, ringg, lug] + [Rot(0, 0, math.degrees(t)) * Pos(a, 0, 0) * planet for t in ph]
clash = [(m, n, round(k.volume, 1)) for m, n, k in (("planet", "carrier", body[4] & carrier), ("planet", "planet", body[4] & body[5]), ("ring", "carrier", (ringg + lug) & carrier)) if k is not None and getattr(k, "volume", 0) > .5]
out = dict(_about=__doc__, gear={k: v_ for k, v_ in g.items() if k != "mass_g"}, model_g=mod, drawn_g=drawn, total=dict(model=sum(mod.values()), drawn=sum(drawn.values())), length_drawn_mm=zf0 + q["c2_front"] - zb0, length_model_mm=g["front_length_mm"], journal=dict(d_mm=d, needle_mm=Dw, row_mm=Lj), clashes_mm3=clash, kind="computed")
(HERE / "rival_stepped.json").write_text(json.dumps(out, indent=1, default=float)); export_step(Compound(children=body), str(ROOT / "build/rival_stepped.step"))
for k in mod: print(f"{k:18s} model {mod[k]:6.1f}  drawn {drawn.get(k, 0):6.1f}")
print(out["total"], "length drawn", round(out["length_drawn_mm"], 1), "model", g["front_length_mm"], out["journal"], "clash", clash)
