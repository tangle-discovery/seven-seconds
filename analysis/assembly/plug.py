"""Can the small bus plug carry a hard push?   python analysis/assembly/plug.py   writes plug.json
Two views of one contact pair. Steady: the maker's own point, 85 K at the rated current, scaled with the square. Short: all the contact's heat stays in its own metal, which is
the fast side, because the wire and the board take some away. The knee can only turn so far, so full power has an end: travel over speed."""
import json, math, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]; spec = json.loads((ROOT / "design/spec.json").read_text())
URDF = "https://raw.githubusercontent.com/unitreerobotics/unitree_ros/master/robots/g1_description/g1_29dof.urdf"
XT30 = "https://www.china-amass.com/public/upload/20240608/de5851c8aab643bce61911b73c16e601.pdf"
IN = dict(
    bus_A_at_48V=dict(value=40.0, kind="computed", source="faults.md F07: 140 N.m at 8 rad/s, copper at 140 C"), bus_A_at_42V=dict(value=46.0, kind="computed", source="faults.md F07"), bus_A_with_motor_error=dict(value=53.0, kind="computed", source="faults.md F07: 7 A more if the torque model errs as it does on eight motors"),
    travel_rad=dict(value=2.8798 + 0.0873, kind="published", source=URDF + " left_knee_joint limits"), contact_mOhm=dict(value=1.5, kind="published", source=XT30 + " (at most, current method)"),
    contact_J_per_K=dict(value=0.25, low=0.15, high=0.40, kind="assumed", source="one pole, both halves: 2 mm pin 10 mm long, sleeve 3 over 2 mm, solder tail, 78 mm3 of brass, 0.66 g at 380 J/kgK; settle by weighing a cut plug"),
    room_K=dict(value=50.0, kind="assumed", source="120 C limit of the sheet less a 70 C board bay"))
PLUG = dict(XT30PW22=dict(rated_A=20.0, height_mm=5.0, each_g=1.6, R=1.5e-3, C=IN["contact_J_per_K"]["low"], source=XT30), XT60PW=dict(rated_A=35.0, height_mm=8.4, each_g=3.99, R=1.2e-3, C=IN["contact_J_per_K"]["low"] * (3.5 / 2) ** 2, source="https://www.china-amass.net/xt60pw-m-product/ ; its contact metal scaled from the small one by pin diameter 3.5 over 2 mm squared, assumed"))
keep = 10.0; rms = PLUG["XT30PW22"]["rated_A"] * math.sqrt((IN["room_K"]["value"] - keep) / 85); rms60 = PLUG["XT60PW"]["rated_A"] * math.sqrt((IN["room_K"]["value"] - keep) / 85)
t_move = IN["travel_rad"]["value"] / spec["speed_at_peak_rad_s"]; rows = []
for name, p in PLUG.items():
    for tag in ("bus_A_at_48V", "bus_A_at_42V", "bus_A_with_motor_error"):
        for n, who in ((1, "this knee alone"), (2, "this knee, and an ankle on the same chain drawing as much")):
            I = IN[tag]["value"] * n; rate = I * I * p["R"] / p["C"]
            rows.append(dict(plug=name, case=tag, who=who, bus_A=I, times_rating=round(I / p["rated_A"], 2), K_per_s_no_heat_lost=round(rate, 1), K_in_one_full_travel=round(rate * t_move, 1), s_to_use_the_room=round(IN["room_K"]["value"] / rate, 1), K_if_held_for_ever=round(85 * (I / p["rated_A"]) ** 2)))
w = {r["plug"] + (" chain" if r["bus_A"] > 60 else " alone"): r for r in rows if r["case"] == "bus_A_with_motor_error"}
out = dict(_about="Bus plug under a hard push, analysis/assembly/plug.py. A sum, not a test.", kind="computed", rms_limit_A=dict(XT30PW22=round(rms, 1), XT60PW=round(rms60, 1)), inputs=IN, one_full_travel_s=round(t_move, 2), rows=rows,
    says=[f"At 8 rad/s the whole travel of the knee lasts {t_move:.2f} s, so 140 N.m at that speed cannot last longer than that in one push.",
          f"Worst case alone, 53 A: the small plug is at {w['XT30PW22 alone']['times_rating']} times its rating and warms {w['XT30PW22 alone']['K_in_one_full_travel']} K in that push. It would take {w['XT30PW22 alone']['s_to_use_the_room']} s to use up 50 K.",
          f"With an equal ankle on the same chain, 106 A: {w['XT30PW22 chain']['K_in_one_full_travel']} K a push, {w['XT30PW22 chain']['s_to_use_the_room']} s to 50 K. The bigger plug: {w['XT60PW chain']['K_in_one_full_travel']} K and {w['XT60PW chain']['s_to_use_the_room']} s.",
          f"Averaged over a gait the current must stay under {rms:.0f} A root mean square through the first plug, ankle included: 20 A is the 85 K point, the bay leaves 50 K, and 10 K of that is kept for the push (we first wrote 20). The bigger plug: {rms60:.0f} A. Above that, feed the ankle by its own wire.",
          "The maker rates neither plug for these peaks. Going over a rating on a sum is our choice, and one clamp meter and one thermocouple on a plug would settle it in an hour."],
    price_of_the_bigger_plug=dict(taller_mm=3.4, heavier_g_for_two=round(2 * (3.99 - 1.6), 1), also="CAN then needs its own small plug: no signal pins"))
(ROOT / "analysis/assembly/plug.json").write_text(json.dumps(out, indent=1)); print("\n".join(out["says"]))
