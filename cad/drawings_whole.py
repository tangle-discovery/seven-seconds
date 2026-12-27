"""The two sheets about the whole machine: the section with a parts list, and what the leg must offer it. Called by cad/drawings.py."""
import math, sys
import numpy as np
from shapely import affinity
from shapely.geometry import LineString, box
from shapely.ops import unary_union
from drawings import Sheet, Body, frame, polys, round_features, front, callouts, num, limits, AX, SCALES
from layout import pi, cos, sin, package
import parts as P
FLAT = {"al7075": "#d9dde0", "al6082": "#c3cad0", "gearsteel": "#8f98a3", "nitrided": "#6d7682", "carburised": "#7b8490", "glass": "#5a4632", "flex": "#b9803a", "rotorsteel": "#7f8791", "bearingsteel": "#aeb5bc", "lamination": "#99a3b3", "copper": "#cf8350", "magnet": "#3f4a5a", "springsteel": "#555c64", "screw": "#33383d",
        "peek": "#d9c199", "lcp": "#e9e3cd", "ptfe": "#4d5257", "fr4": "#5f8a6b", "chip": "#2b2d30", "ceramic": "#b9a487", "gold": "#d8b04c", "pa66": "#4a4a4e", "silicone": "#7fa6c9", "wire_r": "#a33", "wire_k": "#222", "wire_s": "#ddd", "eptfe": "#f4f4f0"}


def cuts(L, items, a0, a1):
    """Every piece cut by the two half planes: (item, polygon in z and r, upper or lower)."""
    out = []
    for it in items:
        try: b = Body(it.shape, 0.02, 0.2)
        except Exception as e: print("  left out of the section:", it.name, e); continue
        for k, loc in enumerate(it.locs or [None]):
            m = b.m
            if loc is not None: T = loc.wrapped.Transformation(); m = m.transform(np.array([[T.Value(r + 1, c + 1) for c in range(4)] for r in range(3)]))
            q = Body.__new__(Body); q.m = m; bb = m.bounding_box()
            for up, a in ((1, a0), (-1, a1)):
                if max(np.hypot(bb[i], bb[j]) for i in (0, 3) for j in (1, 4)) < 0.1: continue
                g = q.half(a)
                g = g.intersection(box(-9, -99, L.length + 5, 99))                         # wires run on to the ankle
                if g.area > 0.02: out.append((it, affinity.scale(g, 1, up, origin=(0, 0)), up))
    return out


def assembly_sheet(L, items, M, no, total, out):
    S = Sheet(594, 420); a0, a1 = L.ph2[0], P.shank_angles(L)[0] if abs(P.shank_angles(L)[0] - L.ph2[0]) > 0.2 else L.ph2[0] + 0.52; C = cuts(L, items, a0, a1)
    s, sc = next((s, n) for s, n in SCALES if s * 2 * L.R <= 330 and s * L.length <= 262); cx, cy = 178, 200; zm = L.length / 2; f = lambda z, r: (cx + (z - zm) * s, cy - r * s); names = []
    for it, g, up in sorted(C, key=lambda t: -t[1].area): S.path(g, f, FLAT.get(it.mat, "#ccc"), 0.16)
    x0, x1 = f(-6, 0)[0], f(L.length + 4, 0)[0]; S.line(x0, cy, x1, cy, 0.16, "#a33", "8 1.5 1.5 1.5")
    big = {}
    for it, g, up in C:
        p = max(getattr(g, "geoms", [g]), key=lambda q: q.area)
        for u in (1, -1):
            if up == u and p.area > big.get((it.name, u), (0,))[0]: big[(it.name, u)] = (p.area, p.representative_point())
    order = [i.name for i in items if (i.name, 1) in big or (i.name, -1) in big]; order.sort(key=lambda n: (big.get((n, 1)) or big[(n, -1)])[1].x); num_ = {n: i + 1 for i, n in enumerate(order)}
    rest = [i.name for i in items if i.name not in num_]; num_.update({n: len(order) + i + 1 for i, n in enumerate(rest)})
    slots = {("L", 1): [], ("R", 1): [], ("L", -1): [], ("R", -1): []}
    for n in order:                                                              # balloons: nearest of four columns, kept even
        c = [(u, big[(n, u)][1]) for u in (1, -1) if (n, u) in big]; u, p = min(c, key=lambda t: len(slots[("L", t[0])]) + len(slots[("R", t[0])])); side = "L" if p.x < zm else "R"
        if len(slots[(side, u)]) - len(slots[("R" if side == "L" else "L", u)]) > 4: side = "R" if side == "L" else "L"
        slots[(side, u)].append((p, n))
    for (side, u), rows in slots.items():
        rows.sort(key=lambda t: -t[0].y * u); X = cx - zm * s - 24 if side == "L" else cx + zm * s + 24; n = len(rows); top, bot = (cy - L.R * s - 4, cy - 6) if u > 0 else (cy + 6, cy + L.R * s + 4)
        if u < 0: rows = rows[::-1]
        for i, (p, name) in enumerate(rows):
            Y = top + (bot - top) * (i + 0.5) / n; px, py = f(p.x, p.y); S.line(px, py, X + (4 if side == "L" else -4), Y, 0.13, "#223"); S.add(f"<circle cx='{px:.2f}' cy='{py:.2f}' r='0.55' fill='#fff' stroke='#223' stroke-width='0.2'/><circle cx='{X:.2f}' cy='{Y:.2f}' r='4' fill='#fff' stroke='#223' stroke-width='0.25'/>"); S.text(X, Y + 1.15, num_[name], 3.2, "middle", w=600)
    yb = cy + L.R * s + 6
    for i, (z0, z1, t) in enumerate([(0.0, L.z_front, ""), (0.0, L.z_th1, "thigh face"), (L.z_th1, L.z_front, "")]):
        y = yb + (10 if i == 0 else 3); xa, xb = f(z0, 0)[0], f(z1, 0)[0]; S.line(xa, yb - 4, xa, y + 1, 0.1, "#667"); S.line(xb, yb - 4, xb, y + 1, 0.1, "#667"); S.line(xa, y, xb, y, 0.14); S.arrow(xa, y, pi); S.arrow(xb, y, 0); S.text((xa + xb) / 2, y - 1, f"{num(z1 - z0)}{' to the ' + t if t else ''}", 3.2, "middle", w=600)
    X = cx - zm * s - 36; ya, yc = f(0, L.R)[1], f(0, -L.R)[1]; S.line(X, ya, X, yc, 0.14); S.arrow(X, ya, -pi / 2); S.arrow(X, yc, pi / 2); S.add(f"<rect x='{X - 2}' y='{cy - 8}' width='4' height='16' fill='#fff'/>"); S.text(X + 1.1, cy, f"⌀{num(2 * L.R)}", 3.4, "middle", -90, 600)
    for y in (ya, yc): S.line(X - 1.5, y, f(L.z_cov0, 0)[0], y, 0.09, "#667")
    S.text(14, 18, f"Section of the whole machine, {sc}", 4.2, w=600); S.text(14, 23.5, f"Upper half cut at {math.degrees(a0):.0f} degrees through a second stage planet, lower half at {math.degrees(a1):.0f} degrees. Board side left, output right.", 2.8, c="#444")
    xs = (340, 349, 412, 424, 558, 582); y = 18; S.text(340, y, "Parts", 4.2, w=600); S.text(582, y, f"{M['total_g']:.0f} g with grease, glue and resin (computed)", 3, "end"); y += 5.5
    for x, t, a in zip(xs, ("no.", "part", "count", "material", "", "g, all"), ("start", "start", "end", "start", "end", "end")): S.text(x, y, t, 2.5, a, c="#555")
    S.line(340, y + 1.2, 582, y + 1.2, 0.25); allr = [(num_[n], n) for n in num_]; step = min(4.6, (338 - y) / (len(allr) + 7)); y += step + 0.4
    for i, n in sorted(allr):
        r = M["parts"][n]; g = r["material"]; S.text(xs[0], y, i, 2.6, w=600); S.text(xs[1], y, n.replace("_", " "), 2.6); S.text(xs[2], y, r["count"], 2.6, "end"); S.text(xs[3], y, g[:62], 2.6, c="#333"); S.text(xs[5], y, f"{r['total_g']:.2f}", 2.6, "end"); y += step
    for n, r in M["parts"].items():
        if r["group"] == "fluids" and r["total_g"]: S.text(xs[1], y, n.replace("_", " "), 2.6, c="#555"); S.text(xs[3], y, r["how"][:70], 2.6, c="#555"); S.text(xs[5], y, f"{r['total_g']:.2f}", 2.6, "end", c="#555"); y += step
    S.text(14, 408, "Threads are drawn at their outer diameter, so a screw and its thread share space on purpose. Every other pair of parts is checked for shared space by cad/check.py.", 2.6, c="#444")
    frame(S, L, no, total, "Knee actuator, whole", f"{num(L.spec['peak_torque_Nm'])} N·m peak, ratio {L.g['ratio']:.2f}, {num(2 * L.R)} mm across, {num(L.length)} mm long", [("Sizes from", "design/knee.json and design/spec.json through cad/layout.py"), ("Mass", f"{M['total_g']:.1f} g, cad/out/masses.json, every row says where it comes from")], sc)
    p = out / f"{no:02d}_assembly.svg"; S.save(p, "Knee actuator, section"); return p


def interface_sheet(L, items, M, no, total, out):
    me = L.me; ts, td, ss, sd = me["thigh_screws"], me["thigh_dowels"], me["shank_screws"], me["shank_dowels"]; g, mo = package("gear"), package("motion"); T = L.spec["peak_torque_Nm"]
    import manifold3d as mf
    keep = ("motor_housing", "gear_housing", "bearing_keeper", "output_flange", "carrier2", "wire_tube", "output_bearing_outer", "output_bearing_inner", "rear_cover", "output_seal", "flange_screw", "keeper_screw")
    ms = []
    for it in items:
        if it.name in keep:
            b = Body(it.shape, 0.015, 0.15)
            for loc in it.locs or [None]:
                m = b.m
                if loc is not None: T_ = loc.wrapped.Transformation(); m = m.transform(np.array([[T_.Value(r + 1, c + 1) for c in range(4)] for r in range(3)]))
                ms.append(m)
    b = Body.__new__(Body); b.m = mf.Manifold.batch_boolean(ms, mf.OpType.Add); bb = b.m.bounding_box(); b.z0, b.z1 = bb[2], bb[5]; b.R = L.R
    S = Sheet(); s, sc = next((s, n) for s, n in SCALES if s * 2 * L.R <= 125); cx, cy = 172, 88; f = lambda x, y: (cx + x * s, cy - y * s); front(S, b, f, True)
    S.text(cx, cy - L.R * s - 5, "Seen from the output side", 2.4, "middle", c="#555")
    items_ = [(P.thigh_r(L), P.thigh_angles(L)[0], f"{ts['count']} x {ts['size']} on ⌀{num(2 * P.thigh_r(L))}, thread {num(L.c['thigh_t'] - 0.6)} deep: clamp the thigh bracket"), (P.thigh_r(L), P.thigh_dowel_angles(L)[-1], f"{td['count']} dowels ⌀{num(td['d_mm'])} m6 on ⌀{num(2 * P.thigh_r(L))}, stand out 3.6: carry the torque, bracket reamed H7"),
              (P.shank_r(L), P.shank_angles(L)[0] , f"{ss['count']} x {ss['size']} on ⌀{num(2 * P.shank_r(L))}, {num(L.shank_depth)} deep below the flange: clamp the shank"), (P.shank_r(L), L.dowel_angles[1], f"{sd['count']} dowels ⌀{num(sd['d_mm'])} m6 on ⌀{num(2 * P.shank_r(L))}, stand out 3.0: carry the torque, shank reamed H7"), (L.tube_ri - 0.5, 3.6, f"⌀{num(2 * L.tube_ri)} way through for the ankle wires, turns with the shank"), (L.r_front - 0.4, 5.2, f"⌀{num(2 * L.r_front)}: the bracket's hole must clear it, H8 centres it")]
    callouts(S, f, L.R, items_, cx + L.R * s + 8, cx - L.R * s - 8)
    sx = 336; o = polys(b.m.transform(np.c_[AX, [0, 0, 0]]).project()); q = lambda x, z: (sx + (z - L.length / 2) * s * 0.62, cy - x * s * 0.62); S.path(o, q, "#eef0f1", 0.3); (xa, y), (xb, _) = q(0, -4), q(0, L.length + 4); S.line(xa, y, xb, y, 0.13, "#a33", "6 1 1 1")
    for i, (z0, z1, t) in enumerate([(0.0, L.z_th1, f"{num(L.z_th1)} to the thigh face"), (0.0, L.z_front, f"{num(L.length)}")]):
        xa, y = q(-L.R, z0); xb = q(0, z1)[0]; y += 5 + 6 * i; S.line(xa, y - 4, xa, y + 1, 0.1, "#667"); S.line(xb, y - 4, xb, y + 1, 0.1, "#667"); S.line(xa, y, xb, y, 0.13); S.arrow(xa, y, pi); S.arrow(xb, y, 0); S.text((xa + xb) / 2, y - 0.9, t, 2.5, "middle")
    S.text(sx, q(L.R, 0)[1] - 4, "Side", 2.4, "middle", c="#555")
    J = 4.5e-5
    try: J = package("actuator") and __import__("json").loads((__import__("layout").ROOT / "cad/out/masses.json").read_text()).get("rotor_inertia_kgm2") or J
    except Exception: pass
    k = 30000.0; hard = mo.impact(case="stop", ratio=L.g["ratio"], J_rotor=J, k_stop=k)["torque_Nm"]; soft = mo.impact(case="stop", ratio=L.g["ratio"], J_rotor=J, k_stop=3000.0)["torque_Nm"]
    y = 176; S.line(12, y, 408, y, 0.3); S.text(12, y - 2, "What the leg must offer", 3.2, w=600); y += 5; col = 0; ys = [y, y]
    rows = [("Thigh bracket", f"7075, at least 4 mm thick at the dowels, flat within 0.02, on the {num(2 * L.R)} mm face. Dowel holes H7. It must carry {num(T)} N·m peak and {num(T * g.OVERLOAD)} N·m once in a fall; the four dowels carry it with the screws counted for nothing (cad/out/joints.json)."),
            ("Heat", "The barrel gives its heat to this bracket. Do not paint or gasket the face; heat paste, not adhesive. What the thigh must take away is in analysis/thermal."),
            ("Shank", f"Bolts to the output flange. Screws in the shank reach {num(L.shank_depth - 1)} mm into the hub. Never run the actuator without them: the three small flange screws only hold the seal and the bearing ring."),
            ("End stop, not in this machine", f"There is no stop inside. The leg needs rubber stops at both ends of travel, softer than {k:,.0f} N·m/rad at the knee. Computed with knee.motion.impact at the speed of its stop case: {soft:.0f} N·m through the gears on a 3,000 N·m/rad stop, {hard:.0f} on {k:,.0f}. The teeth are sized for {num(T * g.OVERLOAD)}. A steel stop goes past that (faults.md F18)."),
            ("Power and data", (f"Two {me['bus_plug']['id']} plugs in the rim at {' and '.join(f'{math.degrees(a) % 360:.0f}' for a in L.plug_angles)} degrees, one in and one out" if len(L.plug_angles) > 1 else f"One {me['bus_plug']['id']} plug in the rim at 270 degrees; this joint ends the cable chain") + f": {num(L.spec['bus_V'])} V, ground, CAN pair. Mated plugs stand outside the {num(2 * L.R)} mm: leave 25 mm of room there (assumed)."),
            ("Ankle wires", "Two 18 AWG and two 28 AWG leave through the turning tube. Tie them at the shank, not at the tube, and leave 40 mm loose (assumed)."),
            ("Do not", "Do not clamp round the barrel: its wall is thin and sits on the stator. Do not press on the rear cover. Do not blow air under pressure at the output seal.")]
    for i, (h, t) in enumerate(rows):
        c = 0 if ys[0] <= ys[1] else 1; x, w = (12, 214) if c == 0 else (238, 168)
        if c and ys[1] > 212: c, x, w = 0, 12, 214
        S.text(x, ys[c], h, 2.6, w=600); ys[c] = S.wrap(x, ys[c] + 3.7, t, w, 2.45, 3.3) + 2.0
    frame(S, L, no, total, "Interface: thigh, shank, wires, stop", "for whoever draws the leg", [("Envelope", f"⌀{num(2 * L.R)} x {num(L.length)} mm without the mated plugs"), ("Mass", f"{M['total_g']:.0f} g, without the leg's own screws and dowels in the shank"), ("Turns", "the flange, the tube and the wires in it; everything else stands with the thigh")], sc)
    p = out / f"{no:02d}_interface.svg"; S.save(p, "Interface sheet"); return p
