"""The hunting tooth on a joint that never turns round. Millwrights: never let the same teeth meet. Clockmakers: always.
On a knee the choice does not exist: count which ring teeth of stage two ever see a planet, and how often."""
from common import *
d, s = design(), spec(); g = d["gear"]["stage2"]; n, Zr, Zp, Zs = g["planets"], g["z_ring"], g["z_planet"], g["z_sun"]
rows = []
for name, sweep in (("walking", 60.), ("squat to stand", 105.), ("whole joint range", 135.)):
    covered = min(1., n * (sweep / 360 + 1.6 / Zr)); rows.append(dict(motion=name, knee_sweep_deg=sweep, ring_teeth_ever_touched_percent=round(100 * covered), planet_turn_deg=round(sweep * Zr / Zp), sun_turns=round(sweep / 360 * (1 + Zr / Zs), 2)))
strides = s["life_h"] * 3600 / 1.1        # one stride in 1.1 s, assumed
out("knee_teeth", dict(stage2=dict(sun=Zs, planet=Zp, ring=Zr, planets=n), rows=rows, strides_in_life=round(strides, -4),
    loaded_meetings_of_the_same_tooth_pair=round(2 * strides, -4), shared_factor_ring_planet=math.gcd(Zr, Zp),
    fresh_teeth_by_turning_the_ring_deg=round(360 / n / 2, 1), stance_patch_ring_teeth_per_planet=round(18 / 360 * Zr + 1.6, 1),
    reading="A common factor in the tooth counts changes nothing here: each planet tooth comes back to the same ring tooth on every stride whatever the numbers. Turning the ring gear by half a planet spacing at service puts the stance load on teeth that have hardly worked.",
    kind="computed; sweeps, 1.1 s stride and 18 degrees of loaded stance flexion assumed"))
