"""The planet that is also its own bearing: three helicopters lost to it (1980, 2009, 2016). Ours is built the same way.
One: pressure of the hardest needle on the planet's bore, beside the figure in the 2016 report (table 11 and 12: 1,800 and 1,843 MPa at take-off power).
Two: a knee never turns round, so a damaged tooth has no rhythm in time. It ticks at fixed knee angles, and the spacing names the gear."""
from common import *
from knee import bearing, gear, motion
d, s = design(), spec(); g = d["gear"]; ev = gear.evaluate(g, s["peak_torque_Nm"]); S2, S1 = ev["stage2"], ev["stage1"]
def race(T): return {f"{k}_MPa": round(v) for k, v in bearing.race_pressure(ev, T / s["peak_torque_Nm"]).items()}      # hardest needle 5 F / Z, face less 1.5 mm in contact: one formula for the whole repository
walk = [float((motion.duty(k)["torque_Nm"] ** 2).mean() ** .5) for k in ("walk", "bent")]
press = {name: race(T) for name, T in ((f"peak, {s['peak_torque_Nm']} N m", s["peak_torque_Nm"]), (f"people's walk, {walk[0]:.0f} N m rms", walk[0]), (f"a G1's walk, {walk[1]:.0f} N m rms", walk[1]))}
def ticks(st, turns_of_carrier):
    zs, zp, zr, n = st["z_sun"], st["z_planet"], st["z_ring"], st["planets"]; c = 360 / turns_of_carrier
    return dict(ring_tooth=round(c / n, 1), planet_tooth_once_a_turn=round(c * zp / zr, 1), sun_tooth=round(c * zs / zr / n, 1))
a = g["stage2"]; clicks = dict(stage2=ticks(a, 1), stage1=ticks(g["stage1"], 1 + a["z_ring"] / a["z_sun"]))
out("planet_crack", dict(pressure_on_the_planets_own_race=press, helicopter_2016_outer_race_MPa=dict(maker=1800, independent=1843, kind="published, AIBN SL 2018/04 tables 11 and 12, the bearing type that broke"),
    rim_under_the_teeth_mm=round(S2["rim_mm"], 2), knee_degrees_between_ticks_of_one_bad_tooth=clicks,
    reading="A walking knee swings about 60 degrees. A bad ring tooth ticks once or not at all in that, always at the same angle; a bad sun tooth ticks every few steps of the protractor. A crack through the rim from the needle side does not tick until the rim opens.",
    kind="computed; needle load share 5/Z and needle end corners assumed; a planet tooth meets the ring once and the sun once in each turn, on opposite flanks"))
