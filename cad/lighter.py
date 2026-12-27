#!/usr/bin/env python
"""python cad/lighter.py      What else could come off the knee, and what it would cost.
Cuts each idea into the drawn solids, weighs the difference, puts a hand formula or another program's number beside it, and writes cad/out/lighter.json and the table cad/lighter.md.
Ideas marked done are already in cad/parts.py; their weight is found by building the part again without them."""
import json, sys, pathlib
from math import pi, sqrt
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from layout import Layout, ROOT
import parts as P
from parts import cut, ring, sector, pol
from assembly import MAT
OVER = 1.5                                         # hard cases are checked at this many times the peak
rho = lambda m: MAT[m][0] * 1e-3


def fresh(name, L):
    """The part built again, past the cache."""
    from build123d.topology import SkipClean
    with SkipClean(): return P._bare(getattr(P, name).__wrapped__(L))


def post(L, n):
    """Bending and shear of one carrier post at 1.5 times the peak: (MPa solid, MPa hollow), post built in at both ends."""
    from shapely.geometry import Point, LineString
    import numpy as np
    st, r, c = (L.g1, L.r1, L.c) if n == 1 else (L.g2, L.r2, L.c); N = st["planets"]; p = st["centre_mm"]; T = L.spec["peak_torque_Nm"] * OVER
    if n == 1: T = T * L.g2["z_sun"] / (L.g2["z_sun"] + L.g2["z_ring"]); ri, ro, rc, l = p - 0.8, L.r_c1, r["pa"] + 0.45, L.z_c1f0 - L.z_c1r1
    else: ri, ro, rc, l = p - 1.0, min(L.r_c2r, L.ob_in), r["pa"] + 0.6, L.z_c2f0 - L.z_c2r1
    h = pi / N; O = Point(0, 0); g = O.buffer(ro, 64).difference(O.buffer(ri, 64)).difference(Point(*pol(p, -h)).buffer(rc, 64)).difference(Point(*pol(p, h)).buffer(rc, 64)).intersection(Point(p, 0).buffer(p * h))
    q = P.carrier_slot(L, n); s = LineString([pol(q[0], a) for a in np.linspace(-q[2] - 1e-4, q[2] + 1e-4, 9)]).buffer(q[1]); F = T * 1e3 / 2 / p / N; out = []
    def second(g):
        t = 0
        for k, w in [(g.exterior, 1)] + [(i, -1) for i in g.interiors]:
            x, y = np.array(k.coords).T; t += w * abs(((x[:-1] * y[1:] - x[1:] * y[:-1]) * (y[:-1]**2 + y[:-1] * y[1:] + y[1:]**2)).sum() / 12)
        return t
    for k in (g, g.difference(s)): out.append(sqrt((F * l / 2 * np.abs(np.array(g.exterior.coords)[:, 1]).max() / second(k))**2 + 3 * (1.5 * F / k.area)**2))
    G = {1: 80e3, 2: 26.9e3}[n]; return F, out, 1.2 * F * l / G * (1 / g.difference(s).area - 1 / g.area) * 1e3


def main():
    L = Layout(); c, me = L.c, L.me; rows = []; add = lambda done, what, part, g, stress, making: rows.append(dict(done=done, what=what, part=part, saves_g=round(g, 1), stress=stress, making=making))
    M = json.loads((ROOT / "cad/out/masses.json").read_text()); mh, gh, c1, c2 = (getattr(P, n)(L) for n in ("motor_housing", "gear_housing", "carrier1_front", "carrier2"))
    keep = P.post_slot; P.post_slot = lambda *a: None
    try: s1, s2 = fresh("carrier1_front", L), fresh("carrier2", L)
    finally: P.post_slot = keep
    for n, a, b, m in ((2, s2, c2, "al7075"), (1, s1, c1, "gearsteel")):
        F, (x, y), lean = post(L, n); add(True, f"curved slot in each post of carrier {n}, {c[f'post_wall{n}']} mm wall left", f"carrier{'1_front' if n == 1 else 2}", (a.volume - b.volume) * rho(m), f"post stress {x:.0f} to {y:.0f} MPa at {L.spec['peak_torque_Nm'] * OVER:.0f} N·m ({F:.0f} N a post), pins lean {lean:.1f} um more", "three slots more, one cutter, before hardening" if n == 1 else "three slots more, one cutter")
    R = L.R; z0, z1 = L.z_cov1 + 3.4, L.z_bh0; g = pi * ((R - 0.9)**2 - (R - 1.3)**2) * (z1 - z0) * rho("al6082"); add(True, "barrel 1.3 to 0.9 mm beside the board", "motor_housing", g, "none: nothing pulls there", "one more pass with the boring bar")
    # flange pockets
    r0 = L.r_front + 0.3; holes = sorted([a % (2 * pi) for a in list(P.thigh_angles(L)) + list(P.thigh_dowel_angles(L))]); t = []; depth = c["thigh_t"] - 1.4
    for a, b in zip(holes, holes[1:] + [holes[0] + 2 * pi]):
        lo, hi = a + 4.0 / P.thigh_r(L), b - 4.0 / P.thigh_r(L)
        if hi - lo > 0.05: t.append(sector(r0, R + 1, lo, hi, L.z_th1 - depth, L.z_th1 + 1))
    k = cut(gh, t); land = lambda s: sum(f.area for f in s.faces() if abs(f.center().Z - L.z_th1) < 0.01); A0, A1 = land(gh), land(k)
    q = next(r for r in json.loads((ROOT / "analysis/thermal/sensitivity.json").read_text())["one_at_a_time"] if r["what"].startswith("bolted joint")); base = json.loads((ROOT / "analysis/thermal/sensitivity.json").read_text())["as_designed"]
    share = (A0 / A1 - 1) / 3; add(False, f"{len(t)} pockets in the thigh flange between the screws, {depth:.1f} deep", "gear_housing", (gh.volume - k.volume) * rho("al7075"),
        f"dowels unchanged; contact to the thigh {A0:.0f} to {A1:.0f} mm², so about {share * (q['worst']['walk_copper_C'] - base['walk_copper_C']):.1f} °C warmer in the walk and {share * (base['continuous_still_Nm'] - q['worst']['continuous_still_Nm']):.1f} N·m less that it can hold without end", "a dozen pockets; and the housing's finite element run has to be done again")
    v = P.rear_cover(L).volume; add(False, "rear cover in filled plastic, 1.0 mm instead of 0.8 mm of 6082", "rear_cover", v * rho("al6082") - (v + 0.2 * pi * (R - 1.3)**2) * 1.35e-3, "a fall on the back of the knee can break it; no screen for the board's noise; the rear face gives off no heat", "a mould, or a milled part at one-off prices")
    d = 0.375; zz = L.H - 2.0; dm = 2 * L.rso; i0, i1 = 0.029, 0.078; E = 69e3; pr = lambda t, i: E * i / dm * t / (dm / 2); wl = L.R - L.rso
    add(False, f"barrel {wl:.3f} to {wl - d:.1f} mm over the stator", "motor_housing", pi * (R**2 - (R - d)**2) * zz * rho("al6082"), f"it holds {L.Q} loose teeth together: clamp {pr(wl, i0):.1f}-{pr(wl, i1):.1f} to {pr(wl - d, i0):.1f}-{pr(wl - d, i1):.1f} MPa cold", "a long thin wall that rings under the tool; turned last, on the stator")
    ro = P.rotor_cup(L); web = cut(ro, [ring(L.r_hub + 0.9, L.rri - 0.9, L.z_web0 - 0.01, L.z_web0 + 0.2)]); add(False, f"rotor web {c['web_t']} to {c['web_t'] - 0.2:.1f} mm", "rotor_cup", (ro.volume - web.volume) * rho("rotorsteel"), f"the rotor tips {((c['web_t'] / (c['web_t'] - 0.2))**3 - 1) * 100:.0f} % more easily against the magnets' side pull", "at the wall limit; harder to turn flat")
    b = L.c["bulkhead_t"]; half = sector(L.rbD + c["boss_wall"] + 2.0, L.r_sp_i - 0.5, pi + 0.1, 2 * pi - 0.1, L.z_bh1 - 0.3, L.z_bh1 + 0.5); k = cut(mh, [half]); add(False, f"bulkhead {b} to {b - 0.3:.1f} mm on the half without transistors", "motor_housing", (mh.volume - k.volume) * rho("al6082"), "carries the rotor's rear and front bearing; that half bends 2.2 times as easily", "one face to mill instead of turn")
    bo = P.board(L).volume / me["board_t_mm"]; add(False, f"board {me['board_t_mm']} to {me['board_t_mm'] - 0.2:.1f} mm", "board, motor_housing", bo * 0.2 * 1.85e-3 + 0.2 * pi * (R**2 - L.rso**2) * rho("al6082"), "none found: the plugs push along the board, not across it; the machine gets 0.2 mm shorter", "a stock thickness; a new design number, so every program runs again")
    add(None, "ring 2 back to 67.1 mm outside", "ring2, gear_housing", 3.2, "the rim was made thicker because the ring is loose when hot and bends at every planet; ring 2 is already the weakest gear (gears' figures: knee/gear.py)", "none"); add(None, "one bus plug instead of two", "bus_plug", M["parts"]["bus_plug"]["each_g"], "none", "none, but the next joint then needs its own cable from the battery")
    done, paid = [r for r in rows if r["done"]], [r for r in rows if r["done"] is False]; no = [r for r in rows if r["done"] is None]; S = lambda q: sum(r["saves_g"] for r in q)
    (ROOT / "cad/out/lighter.json").write_text(json.dumps(dict(_kind="computed: cad/lighter.py; weights from the solids, stresses by hand", mass_now_g=M["total_g"], rows=rows, done_g=round(S(done), 1), next_g=round(S(paid), 1)), indent=1, ensure_ascii=False))
    line = lambda r: f"| {r['what']} | {r['saves_g']:.1f} | {r['stress']} | {r['making']} |"; head = ["| what | grams | cost in stress or heat | cost in making |", "|---|---|---|---|"]
    txt = ["# Which 30 grams would come off", "", f"The knee weighs {M['total_g']:.0f} g as drawn (cad/out/masses.json). These are the {S(done) + S(paid):.0f} g I would take, cheapest first. Weights are computed from the solids, stresses by hand formula, by `python cad/lighter.py`. Nothing here has been weighed or loaded.", "",
           f"## Done, because it costs nothing that matters: {S(done):.1f} g", ""] + head + [line(r) for r in done] + ["", f"## For a customer who pays for every gram: {S(paid):.1f} g", ""] + head + [line(r) for r in paid] + ["", "## Left alone", ""] + head + [line(r) for r in no] + ["", "The heaviest parts are the stator core, the copper and ring 2. They are set by torque, by heat and by tooth bending, so no drawing trick makes them lighter: a gram there is a gram of torque or of margin.", ""]
    (ROOT / "cad/lighter.md").write_text("\n".join(txt)); print("\n".join(txt))
if __name__ == "__main__": main()
