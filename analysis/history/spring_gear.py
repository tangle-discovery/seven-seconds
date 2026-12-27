"""Where should the softness of a leg sit: in the gear (Storer and Eaton 1910, Pratt and Williamson 1995), in the foot (Honda), or nowhere, with a low ratio (MIT)?
Runs the motion seat's own fall model, knee/motion.py impact(), over sole stiffness and gear stiffness. An earlier version of this file used a dead stop by hand
and an assumed gear stiffness of 12,000 N m/rad; both were wrong for this machine: the train is about five times stiffer and nothing in a fall stops the joint dead."""
from common import *
from knee import motion, gear
d = design(); g = gear.evaluate(d["gear"]); N, kg = d["gear"]["ratio"], g["stiffness_Nm_per_rad"]
J = 4.5e-5        # kg m2 at the motor, the default of motion.impact
soles = {"steel sole": 3e6, "hard plastic sole": 1e6, "thin rubber": 3e5, "10 mm rubber": 1e5}; gears = {"our solid gears": kg, "spring gear": 2000.}
def T(case, ks, kgear): r = motion.impact(J, N, case, k_contact=ks, k_gear=kgear); return round(r["torque_Nm"])
rows = [dict(fall=c, sole=s, **{n: T(c, ks, k) for n, k in gears.items()}) for c in ("landing", "stumble") for s, ks in soles.items()]
stop = dict(fall="knee into its own rubber stop", **{n: round(motion.impact(J, N, "stop", k_gear=k)["torque_Nm"]) for n, k in gears.items()})
hard = round(motion.impact(J, N, "stumble", k_gear=kg)["hard_stop_Nm"])
out("spring_gear", dict(gear_stiffness_Nm_per_rad=round(kg), ratio=N, reflected_inertia_kgm2=round(J * N * N, 4), torque_through_the_gear_Nm=rows, own_stop=stop, dead_stop_at_8_rad_s_Nm=hard, spring_gear_windup_at_peak_deg=round(math.degrees(spec()["peak_torque_Nm"] / 2000.), 1),
    kind="computed with knee/motion.py impact: 0.10 m drop on one foot, or a kerb at 8 rad/s; sole stiffnesses and rotor inertia assumed"))
