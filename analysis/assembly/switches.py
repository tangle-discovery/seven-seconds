"""Twelve switches on the round board: which part, do they fit, how do two share a frozen phase, how hot after 10 s?   python analysis/assembly/switches.py   writes switches.json and switches.md
Loss: data sheet values, one leg carrying the whole peak at standstill. Fit: every part of cad/parts.py board_parts as a rectangle on the drawn board, the six switches taken out and twelve put in.
Heat: finite volumes in (r, angle, z) through vias, copper, gap pad and bulkhead to the barrel. Nothing here was built or measured."""
import hashlib, inspect, json, math, pathlib, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from shapely.geometry import Point, Polygon, box
from shapely import affinity
from shapely.ops import unary_union
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
import layout, parts as cadparts
from knee import cost
BUY = {i["id"]: i for i in json.loads((ROOT / "analysis/buyable.json").read_text())["items"]}; K = json.loads((ROOT / "design/knee.json").read_text()); SPEC = json.loads((ROOT / "design/spec.json").read_text()); PI = math.pi
SHEET = "https://www.infineon.com/assets/row/public/documents/24/49/infineon-isc016n08nm8-datasheet-en.pdf"; OLD = BUY["BSC030N08NS5"]["link"]; DRV = "https://www.ti.com/lit/ds/symlink/drv8353.pdf"
PAR = "https://community.infineon.com/gfawx74859/attachments/gfawx74859/mosfetsisic/8653/1/899.pdf"; PAD = "https://datasheets.tdx.henkel.com/BERGQUIST-GAP-FILLER-TGF-3600-en_GL.pdf"; JLC = "https://jlcpcb.com/capabilities/pcb-capabilities"
VIA = "https://passive-components.eu/pcb-thermal-management-vias-tim-and-heat-sinks/"; TOLL = "https://www.infineon.com/assets/row/public/documents/24/42/infineon-applicationnote-600v-coolmos-c7-gold-toll-applicationnotes-en.pdf"
P = lambda typ, worst, unit, src, kind="published": dict(typical=typ, worst=worst, unit=unit, kind=kind, source=src)
IN = dict(
    current_A=P(90.0, 90.0, "A", "peak phase current of the search's front, 72 to 91 A (lead's question)", "chosen"), pwm_Hz=P(20e3, 20e3, "Hz", "as in the thermal model", "chosen"), bus_V=P(SPEC["bus_V"], 54.6, "V", "design/spec.json; full 13-cell battery at 4.2 V a cell as worst, assumed", "chosen"),
    R_mOhm=P(1.64, 1.75, "mOhm", SHEET + ": 1.64 most at 10 V and 25 C (1.46 typical), 1.87 at 8 V; the driver gives 9 to 12.5 V, so 1.75 at 9 V is read between"), R_hot=P(1.49, 1.70, "-", SHEET + " diagram 9: 1.49 at 100 C, 1.70 at 125 C"),
    Rjc=P(0.38, 0.57, "K/W", SHEET + " table 3, bottom"), Qsw_nC=P(27.0, 32.0, "nC", SHEET + " table 6; worst scaled with the gate-to-drain charge 19 over 15, rounded down, assumed"), Qg_nC=P(76.0, 99.0, "nC", SHEET + " table 6, 0 to 10 V"), Qoss_nC=P(147.0, 191.0, "nC", SHEET), Qrr_nC=P(209.0, 418.0, "nC", SHEET + " at 500 A/us; faster edges give more"), Vsd=P(0.84, 1.0, "V", SHEET),
    source_mA=P(700.0, 450.0, "mA", DRV + ": settable 50 to 1000 mA, sink twice that; the setting is ours, to be proved against ringing on a real board", "chosen"), dead_ns=P(100.0, 200.0, "ns", DRV + " settings", "chosen"),
    uneven=P(1.26, 1.88, "-", PAR + " page 14: heat of the hotter of two in parallel against an even pair, 50 A, 10 kHz: +26 % when the thresholds differ by 0.5 V (one lot), +88 % at 1.6 V. Our sheet allows 1.0 V, so 1.88 is hard on us"),
    drill_mm=P(0.3, 0.3, "mm", JLC + ": filled and capped 0.15 to 0.55 mm"), plating_um=P(25.0, 18.0, "um", VIA + " uses 17.5; 25 is the usual order", "assumed"), pitch_mm=P(0.6, 0.7, "mm", TOLL + ": 0.5 to 1 mm", "chosen"), k_cu=P(390.0, 380.0, "W/m/K", VIA), k_fr4=P(0.35, 0.25, "W/m/K", VIA + " 0.25"),
    copper_cover=P(0.6, 0.35, "-", "share of each copper layer left for spreading heat after the nets are cut apart; no layout exists", "assumed"), k_pad=P(3.6, 3.0, "W/m/K", PAD + "; worst allows for the skin at both faces"), pad_mm=P(None, None, "mm", "the drawing's gap; worst adds 0.2 mm for a bowed board, assumed", "assumed"),
    k_bulkhead=P(170.0, 160.0, "W/m/K", "EN AW-6082-T6", "published"), housing_C=P(38.0, 60.0, "C", "analysis/thermal/results.json, warm from walking at 25 C air; worst a 40 C day, assumed", "computed"), end_turns_C=P(38.0, 140.0, "C", "copper as warm as the housing, or at its limit all the time"),
    shunt_mOhm=P(0.5, 0.5, "mOhm", BUY["CSS2H-2512"]["link"] + ", 6 W; it carries the current half of the time"), copper_mOhm=P(0.12, 0.25, "mOhm", "board copper from the shunt to the motor wire: 15 to 30 mm long, 10 mm wide, 4 layers of 70 um; no layout exists", "assumed"), limit_C=P(125.0, 125.0, "C", "solder and board, as in knee/thermal.py", "assumed"))
bad = lambda k, w: w is True or (bool(w) and k in w)                  # w: False, True, or the names of the inputs that are at their worst
v = lambda k, w: IN[k]["worst" if bad(k, w) else "typical"]
# ------------------------------------------------ the drawn board, as rectangles
L = layout.Layout(); fn = cadparts.board_parts.__wrapped__; keep = fn.__globals__["chip"]; fn.__globals__["chip"] = lambda L, r, a, lx, ly, h, side, spin=0.0: (r, a, lx, ly, h, side, spin)
try: DRAWN = fn(L)
finally: fn.__globals__["chip"] = keep
rect = lambda r, a, lx, ly, spin=0.0: affinity.translate(affinity.rotate(box(-lx / 2, -ly / 2, lx / 2, ly / 2), math.degrees(a) + spin, origin=(0, 0)), r * math.cos(a), r * math.sin(a))
R = L.R; W = L.me["bus_plug"]; x1 = math.sqrt(R ** 2 - (W["wide_mm"] / 2) ** 2) - 0.15
board = Point(0, 0).buffer(L.r_board, 128) - Point(0, 0).buffer(L.r_board_i, 64); fixed = [("board screw head", Point(L.r_board_screw * math.cos(a), L.r_board_screw * math.sin(a)).buffer(1.9)) for a in (PI / 4 + i * PI / 2 for i in range(4))] + [("bus plug", affinity.rotate(box(x1 - W["long_mm"], -W["wide_mm"] / 2, x1, W["wide_mm"] / 2), math.degrees(a), origin=(0, 0))) for a in L.plug_angles]
fixed += [("motor wire hole", Point(34.2 * R / 40 * math.cos(a + k * 1.25 / 34), 34.2 * R / 40 * math.sin(a + k * 1.25 / 34)).buffer(1.15)) for a in L.lead_angles for k in (-1, 1)]
coils_r = L.c["target_r"] + 1.0; coil_zone = Point(0, 0).buffer(coils_r) - Point(0, 0).buffer(L.r_board_i)
LX, LY = 6.15, 5.15; NS = 12; AIR = 0.25


def place():
    """The board as drawn: every part on the switch side as a rectangle, and the room between them."""
    on = [(n, rect(x[0], x[1], x[2], x[3], x[6])) for n, xs in DRAWN.items() for x in xs if x[5] < 0]; sw = DRAWN["mosfet"]
    if len(sw) != NS: raise SystemExit(f"the drawing has {len(sw)} bridge switches, this sheet is about {NS}")
    ang = sorted(float(x[1]) for x in sw); r = float(sw[0][0]); done = on + fixed; names = dict(fixed)
    d = min((a[1].distance(b[1]), a[0], b[0]) for i, a in enumerate(done) for b in done[i + 1:] if not (a[0] in names and b[0] in names)); wire = min(g.distance(h) for n, g in fixed for m, h in fixed if n == "board screw head" and m == "motor wire hole")
    room = board - unary_union([g for n, g in fixed]) - coil_zone; used = sum(g.area for n, g in on); yard = sum(g.buffer(AIR / 2, join_style=2).area for n, g in on)
    return dict(radius_mm=round(r, 1), angles_deg=[round(math.degrees(x), 1) for x in ang], first_to_last_deg=round(math.degrees(ang[-1] - ang[0] + 2 * math.atan(LY / 2 / (r - LX / 2)))), parts_checked=len(on), overlaps=[[a[0], b[0]] for i, a in enumerate(done) for b in done[i + 1:] if a[1].intersection(b[1]).area > 1e-6 and not (a[0] in names and b[0] in names)], over_the_encoder_coils=[n for n, g in on if g.intersects(coil_zone)], outside_the_board=[n for n, g in on if not board.contains(g)],
                least_gap_mm=round(d[0], 2), least_gap_between=[d[1], d[2]], wire_pad_to_screw_head_mm=round(wire, 2), board_face_mm2=round(board.area), left_after_plugs_screws_and_encoder_coils_mm2=round(room.area), parts_mm2=round(used), parts_with_their_gaps_mm2=round(yard), filled=round(yard / room.area, 2)), ang, r


FIT, ANG, RSW = place()


def loss(I, n, w, R25=None, clamp=False, X=None):
    """Watts in the leg that carries I, n switches in parallel per position. Upper pair: half the current's time and all the edges. clamp: the upper pair stays on, nothing switches in this leg."""
    g = (lambda k: X[k]) if X else (lambda k: v(k, w)); r = (R25 or g("R_mOhm")) * g("R_hot") * 1e-3 / n; q = n * g("Qsw_nC") * 1e-9; ia = g("source_mA") * 1e-3; f, V = g("pwm_Hz"), g("bus_V"); cu = I * I * g("copper_mOhm") * 1e-3
    edge = 0.5 * V * I * (q / ia + q / (2 * ia)) * f; other = n * (g("Qoss_nC") + g("Qrr_nC")) * 1e-9 * V * f + 2 * g("dead_ns") * 1e-9 * f * g("Vsd") * I
    if clamp: return dict(upper=I * I * r + cu, lower=0 * r, shunt=0 * r, conduction=I * I * r, edges=0 * r, charge_and_dead_time=0 * r, copper=cu, total=I * I * r + cu)
    sh = 0.5 * I * I * g("shunt_mOhm") * 1e-3; return dict(upper=I * I * r / 2 + edge + other / 2 + cu / 2, lower=I * I * r / 2 + other / 2 + cu / 2, shunt=sh, conduction=I * I * r, edges=edge, charge_and_dead_time=other, copper=cu, total=I * I * r + edge + other + cu + sh)


# ------------------------------------------------ heat
class Heat:
    """The arc of the board with the switches, 15 degrees more at each end. z cells: 4 in the board, 2 in the pad, 1 in the bulkhead. The barrel is the zero of temperature; the air side is taken as closed."""
    def __init__(s, n, w, scale=1.0):
        t_b, t_p, t_h = L.me["board_t_mm"], L.c["pad_t"] + (0.2 if bad("pad_mm", w) else 0), L.c["bulkhead_t"]; s.dz = np.array([t_b / 4] * 4 + [t_p / 2] * 2 + [t_h]) * 1e-3; nr, na = int(46 * scale), int(106 * scale); s.n = n
        re = np.linspace(L.r_board_i, R - 1.5, nr + 1) * 1e-3; ae = np.radians(np.linspace(-15, 195, na + 1)); s.r = (re[1:] + re[:-1]) / 2; s.a = (ae[1:] + ae[:-1]) / 2; dr, da = re[1] - re[0], ae[1] - ae[0]; nz = 7; RR, AA = np.meshgrid(s.r, s.a, indexing="ij"); s.area = RR * dr * da
        cu = 6 * 0.07 / t_b; kc, kf, cov = v("k_cu", w), v("k_fr4", w), v("copper_cover", w); k_lat = kc * cu * cov + kf * (1 - cu); k_z = kf / (1 - cu)
        X, Y = RR * 1e3 * np.cos(AA), RR * 1e3 * np.sin(AA); s.angs = ANG if n == 2 else [PI / 2 + (i - 2.5) * (ANG[-1] - ANG[0]) / 5.6 for i in range(6)]; via = np.zeros((nr, na), bool); s.under = np.zeros((6 * n + 3, nr, na), bool)
        for i, a in enumerate(s.angs):
            u = X * math.cos(a) + Y * math.sin(a) - RSW; q = -X * math.sin(a) + Y * math.cos(a); s.under[i] = (abs(u) < 4.55 / 2) & (abs(q) < 4.41 / 2); via |= (abs(u) < 4.55 / 2 + 0.8) & (abs(q) < 4.41 / 2)
        for i, g in enumerate(DRAWN["shunt"]): a = g[1]; u = X * math.cos(a) + Y * math.sin(a) - g[0]; q = -X * math.sin(a) + Y * math.cos(a); s.under[6 * n + i] = (abs(u) < g[2] / 2) & (abs(q) < g[3] / 2)
        d, tp, pit = v("drill_mm", w), v("plating_um", w) * 1e-3, v("pitch_mm", w); s.k_via = kc * PI * ((d / 2) ** 2 - (d / 2 - tp) ** 2) / pit ** 2
        on_board = RR * 1e3 < L.r_board; pad = (RR * 1e3 > L.r_board_i + 6.2) & (RR * 1e3 < min(30.9 * R / 40, L.r_board_screw - 2.9)) & (abs(np.degrees(AA) - 90) < 85)
        kz = np.zeros((nr, na, nz)); kl = np.zeros_like(kz); c = np.zeros_like(kz)
        kz[..., :4] = np.where(via, k_z + s.k_via, k_z)[..., None] * on_board[..., None]; kl[..., :4] = k_lat * on_board[..., None]; c[..., :4] = 2.45e6 * on_board[..., None]
        kz[..., 4:6] = np.where(pad, v("k_pad", w), 0.03)[..., None]; kl[..., 4:6] = kz[..., 4:6]; c[..., 4:6] = np.where(pad, 3.0e6, 1.2e3)[..., None]; kz[..., 6] = kl[..., 6] = v("k_bulkhead", w); c[..., 6] = 2.42e6
        kz, kl = np.maximum(kz, 1e-6), np.maximum(kl, 1e-6); idx = np.arange(nr * na * nz).reshape(nr, na, nz); I, J, G = [], [], []
        def tie(i, j, g): I.append(i.ravel()); J.append(j.ravel()); G.append(g.ravel())
        hz = s.dz[None, None, :]; tie(idx[..., :-1], idx[..., 1:], s.area[..., None] / (hz[..., :-1] / 2 / kz[..., :-1] + hz[..., 1:] / 2 / kz[..., 1:]))
        tie(idx[:-1], idx[1:], (re[1:-1, None, None] * da * hz) / (dr / 2 / kl[:-1] + dr / 2 / kl[1:])); tie(idx[:, :-1], idx[:, 1:], (dr * hz) / (s.r[:, None, None] * da / 2 / kl[:, :-1] + s.r[:, None, None] * da / 2 / kl[:, 1:]))
        N = idx.size; i, j, g = map(np.concatenate, (I, J, G)); diag = np.bincount(i, g, N) + np.bincount(j, g, N); s.film = np.where((RR * 1e3 > L.rsi) & (RR * 1e3 < L.rso - 2), 0.028 / (L.c["coil_air"] * 1e-3), 0) * s.area      # end turns across the drawn air gap
        out = np.zeros((nr, na, nz)); out[-1, :, 6] = re[-1] * da * s.dz[6] / (dr / 2 / v("k_bulkhead", w)); out[..., 6] += s.film; s.G = sp.csr_matrix((np.concatenate([-g, -g, diag + out.ravel()]), (np.concatenate([i, j, np.arange(N)]), np.concatenate([j, i, np.arange(N)]))), shape=(N, N)); s.shape = (nr, na, nz)
        s.C = c * s.area[..., None] * hz; s.C[..., 0] += (s.under[:6 * n].sum(0) > 0) * 0.12 * 0.5 / (4.55 * 4.41 * 1e-6) * s.area; s.C = s.C.ravel()      # and the switch itself, 0.12 g
    def load(s, watts, T_coil):
        """watts: per switch, then per shunt."""
        q = np.zeros(s.shape)
        for m, p in zip(s.under, watts): q[..., 0] += p * m * s.area / (m * s.area).sum()
        q[..., 6] += s.film * T_coil; return q.ravel()
    def run(s, loads, ends=(2, 5, 10, 20), dt=0.2, cell=None):
        """loads: list of (watts, end turns above housing), all at once, backward Euler. Gives the hottest solder under each switch against time, or the temperature of one cell."""
        q = np.stack([s.load(w, t) for w, t in loads], 1); o = dict(permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True)); lu, lus = sla.splu((sp.diags(s.C / dt) + s.G).tocsc(), **o), sla.splu(s.G.tocsc(), **o); T = np.zeros_like(q); rows = [np.flatnonzero(np.pad(m[..., None], ((0, 0), (0, 0), (0, 6))).ravel()) for m in s.under[:6 * s.n]] if cell is None else [np.array([cell])]
        look = lambda T: np.array([T[r].max(0) for r in rows]); hot = []                     # switch, load
        for k in range(1, int(round(max(ends) / dt)) + 1): T = lu.solve(s.C[:, None] / dt * T + q); hot.append(look(T))
        F = lus.solve(q); s.field = F; return dt * np.arange(1, len(hot) + 1), np.array(hot), look(F)


def share(n, A, B, un):
    """Watts per switch round the arc, then per shunt. Order in a leg: upper, lower, upper, lower. The middle leg carries the whole current, the others half of it."""
    w = []
    for leg in range(3):
        q = A if leg == 1 else B; w += [q["upper"] * (2 - un) / 2, q["lower"] / 2, q["upper"] * un / 2, q["lower"] / 2] if n == 2 else [q["upper"], q["lower"]]
    return w + [B["shunt"], A["shunt"], B["shunt"]]


def case(name, n, w, R25=None, clamp=False, scale=1.0):
    I = v("current_A", w); A, B = loss(I, n, w, R25, clamp), loss(I / 2, n, w, R25); un = (1.06 if clamp else v("uneven", w)) if n == 2 else 1.0; H = Heat(n, w, scale); W, W1 = share(n, A, B, un), share(n, A, B, 1.0)
    hous, lim = v("housing_C", w), v("limit_C", w); t, T, Te = H.run([(W, v("end_turns_C", w) - hous), (W1, 0.0)]); hot, one = T[..., 0].max(1), T[..., 1].max(1); hot_e, one_e = Te[:, 0].max(), Te[:, 1].max(); G = A["total"] / one_e; tau = float(np.interp(0.632, one / one_e, t)); Pd = max(W[:6 * n]); at_ = lambda e: float(np.interp(e, t, hot)); over = np.flatnonzero(hot + hous >= lim)
    return dict(case=name, switches=6 * n, current_A=I, leg_W={k: round(float(x), 2) for k, x in A.items()}, hottest_switch_W=round(Pd, 2), solder_C_after={str(e): round(hous + at_(e), 1) for e in (2, 5, 10, 20)}, solder_C_for_ever=round(hous + float(hot_e), 1), chip_C_after_10_s=round(hous + at_(10) + v("Rjc", w) * Pd, 1), seconds_to_limit=round(float(t[over[0]]), 1) if len(over) else None, limit_C=lim,
                for_motion=dict(switch_mOhm=round((R25 or v("R_mOhm", w)) / n, 2), switch_hot=v("R_hot", w), switching_mOhm=round(float((A["total"] - A["conduction"]) / I ** 2 * 1e3), 2), switch_to_housing=round(3 * G, 2), switch_J_per_K=round(3 * G * tau, 1)))


def odds(n, clamp=False, N=20000, seed=1):
    """Every input runs from its typical value (most likely) towards its worst one, never to the good side. Hottest solder after 10 s."""
    rng = np.random.default_rng(seed); u = lambda: rng.triangular(0, 0, 1, N); pick = {k: IN[k]["typical"] + u() * (IN[k]["worst"] - IN[k]["typical"]) for k in ("R_mOhm", "R_hot", "Qsw_nC", "Qoss_nC", "Qrr_nC", "Vsd", "source_mA", "dead_ns", "uneven", "shunt_mOhm", "copper_mOhm", "bus_V", "pwm_Hz")}
    I = IN["current_A"]["typical"]; A, B = loss(I, n, False, X=pick, clamp=clamp), loss(I / 2, n, False, X=pick); W = share(n, A, B, (1.06 if clamp else pick["uneven"]) if n == 2 else 1.0); k = 6 if n == 2 else 2; o = dict(ends=(10,), dt=1.0)
    base = share(n, loss(I, n, False, clamp=clamp), loss(I / 2, n, False), (1.06 if clamp else v("uneven", False)) if n == 2 else 1.0); H = Heat(n, False); H.run([(base, 0.0)], **o); under = np.flatnonzero(np.pad(H.under[k][..., None], ((0, 0), (0, 0), (0, 6))).ravel()); cell = int(under[H.field[under, 0].argmax()])      # one cell, the hottest: only there may the loads be added up
    T = H.run([(e, 0.0) for e in np.eye(6 * n + 3)] + [(base, 0.0)], cell=cell, **o)[1][-1, 0]; T0 = T[-1]; assert abs(sum(T[j] * base[j] for j in range(6 * n + 3)) / T0 - 1) < 1e-6; rise = sum(T[j] * W[j] for j in range(6 * n + 3)); f = {}
    for nm, ks in HEAT.items(): f[nm] = float(Heat(n, ks).run([(base, 0.0)], cell=cell, **o)[1][-1, 0, 0] / T0); rise = rise * (1 + u() * (f[nm] - 1))
    q = lambda h: dict(housing_C=h, median_C=round(float(np.median(h + rise))), nine_in_ten_below_C=round(float(np.quantile(h + rise, .9))), ninety_nine_in_hundred_below_C=round(float(np.quantile(h + rise, .99))), chance_under_limit=round(float((h + rise < IN["limit_C"]["typical"]).mean()), 3)); return dict(walking_warm=q(38.0), hot_day=q(60.0), rise_times_when_this_alone_is_worst={k: round(x, 2) for k, x in f.items()})


HEAT = {"vias, thin plating and 0.7 mm apart": ("plating_um", "pitch_mm"), "copper cut up by the nets": ("copper_cover",), "pad 0.2 mm thicker": ("pad_mm",), "pad's skin": ("k_pad",)}

if __name__ == "__main__":
    if "fit" in sys.argv: print(json.dumps(FIT, indent=1)); sys.exit()
    o = BUY["BSC030N08NS5"]; Rold = 3.0
    was = ROOT / "analysis/assembly/switches.json"; was = json.loads(was.read_text()) if was.exists() else {}; stamp = hashlib.sha256((json.dumps([IN, FIT, L.me["board_t_mm"], L.c["pad_t"], L.c["bulkhead_t"], L.R]) + inspect.getsource(Heat.__init__) + inspect.getsource(loss) + inspect.getsource(share) + inspect.getsource(case)).encode()).hexdigest()[:16]
    if was.get("made_from") == stamp: rows, mesh = was["cases"], was["mesh_check_percent"]
    else:
      rows = [case("twelve ISC016N08NM8", 2, False), case("twelve ISC016N08NM8, everything against us at once", 2, True), case("the same, the hot leg held on instead of switching", 2, True, clamp=True), case("six ISC016N08NM8", 1, False), case("six ISC016N08NM8, everything against us at once", 1, True), case("six BSC030N08NS5 as first drawn", 1, False, R25=Rold), case("six BSC030N08NS5 as first drawn, everything against us at once", 1, True, R25=Rold)]
    chance = {"twelve": odds(2), "twelve, hot leg held on": odds(2, clamp=True), "six of the new part": odds(1)}
    if was.get("made_from") != stamp:
      fine = case("mesh check", 2, False, scale=1.4); mesh = round(100 * (fine["solder_C_after"]["10"] - rows[0]["solder_C_after"]["10"]) / (rows[0]["solder_C_after"]["10"] - v("housing_C", False)), 1)
    # outside checks of the via formula
    kv = lambda d, t, a: 380 * PI * ((d / 2) ** 2 - (d / 2 - t) ** 2) * 1e-6 * a; vf = 1.6e-3 / kv(0.3, 0.0175, 121); vt = 1 / (160 / 108.6)
    ng = 6 * v("pwm_Hz", False); gate = {k: round(ng * v("Qg_nC", k == "worst") * 1.1e-9 * 1e3, 1) for k in ("typical", "worst")}; drv_W = {k: round(48 * (2 * gate[k] + (8.5 if k == "typical" else 13)) * 1e-3, 2) for k in gate}; Rda = 26.6
    old_gate = 2 * 3 * v("pwm_Hz", False) * 61e-9 * 1.1 * 48
    sw = BUY["ISC016N08NM8"]; g = NS * sw["mass"]["value"] - 6 * o["mass"]["value"] + 12 * 0.0007 + 0.05; money = {q: round(float(NS * cost.bought("ISC016N08NM8", int(q) * NS) - 6 * cost.bought("BSC030N08NS5", int(q) * 6)), 2) for q in ("1", "100", "10000")}
    A, B, Bc, C6, C6w, O6, O6w = rows; M = A["for_motion"]; cover_g = 1000 * (L.z_pcb0 - 1.0 - L.z_cov1) * 2.7e-3; ch = chance["twelve"]; ch6 = chance["six of the new part"]
    out = dict(_about="Twelve bridge switches on the knee's board. analysis/assembly/switches.py. Sums on data sheets, the drawing and a heat solve; nothing was built.", kind="computed", design_version=K["version"], made_from=stamp, part="Infineon ISC016N08NM8ATMA1", sheet=SHEET, for_motion=M, inputs=IN, fit=FIT, order_round_the_arc="upper, lower, upper, lower in each leg",
        cases=rows, chance_after_10_s=chance, mesh_check_percent=mesh, via_formula_against_others=[dict(what="121 vias of 0.3 mm, 17.5 um, through 1.6 mm", ours_K_W=round(vf, 2), theirs_K_W=1.5, source=VIA, note="their area of 11 x 11 mm holds 189 vias at the pitch they state, which gives their 1.44; for 121 vias our sum stands"), dict(what="160 vias of 0.3 mm at the 108.6 K/W each that Infineon takes", ours_K_W=round(vt, 2), theirs_K_W=0.68, source=TOLL)],
        gate_driver=dict(average_mA_per_supply=gate, allowed_mA=25, chip_W=drv_W, chip_rise_K={k: round(x * Rda) for k, x in drv_W.items()}, first_six_took_W=round(old_gate, 2), note=DRV + ": 26.6 K/W on their board, 150 C most; all the gate charge comes out of 48 V"), extra=dict(grams=round(g, 2), USD_each_at=money, why="twelve new for six old, twelve gate resistors at 0.7 mg, 0.05 g of solder; prices of loose parts, analysis/buyable.json"), a_step_on_the_rear_cover_instead_would_weigh_g=round(cover_g, 1))
    (ROOT / "analysis/assembly/switches.json").write_text(json.dumps(out, indent=1)); at10 = lambda c: c["solder_C_after"]["10"]; never = lambda c: "never" if c["seconds_to_limit"] is None else f"{c['seconds_to_limit']} s"
    row = lambda n, c: f"| {n} | {c['leg_W']['total']:.0f} W | {at10(c):.0f} C | {never(c)} |"
    note = f"""# Twelve switches: does copper become the limit again?

Yes, on paper. One phase carrying 90 A while the knee stands dead still warms the solder under the hottest switch from {IN['housing_C']['typical']:.0f} to {at10(A):.0f} C in 10 s, and to {A['solder_C_for_ever']:.0f} C if it never ended. The line is 125 C. Nothing here was built. Numbers: `switches.json`, from `switches.py`.

**The part.** Infineon ISC016N08NM8, 80 V, 1.64 mOhm at most at 10 V, chip to case 0.57 K/W at most ([sheet]({SHEET})), on the pads already drawn. 3,085 in stock when we looked. Two lower ones exist, 1.30 and 1.45 mOhm, and nobody had them.

**For the heat model**, all twelve: {M['switch_mOhm']} mOhm per position cold, times {M['switch_hot']} hot; {M['switching_mOhm']} mOhm more for the edges, the shunt and the board copper; {M['switch_to_housing']} W/K to the housing; {M['switch_J_per_K']} J/K. The extra: {g:.2f} g and {money['100']:.2f} USD at 100.

| one leg at 90 A | heat in the leg | solder after 10 s | reaches 125 C |
|---|---|---|---|
{row('twelve new', A)}
{row('six of the new part', C6)}
{row('six as first drawn', O6)}
{row('twelve, everything against us at once', B)}
{row('the same, hot leg held on', Bc)}
{row('six as first drawn, everything against us at once', O6w)}

"Everything against us at once" is a 60 C housing, end turns already at 140 C, the leakiest gate voltage, thin vias, a bowed board, a slow driver setting and the worst pair of switches the sheets allow. Let each of those fall by chance between its usual and its worst value and twelve stay under 125 C after 10 s in {100 * ch['walking_warm']['chance_under_limit']:.1f} % of draws from a warm walk and {100 * ch['hot_day']['chance_under_limit']:.1f} % from a 60 C housing. Six of the new part: {100 * ch6['walking_warm']['chance_under_limit']:.1f} % and {100 * ch6['hot_day']['chance_under_limit']:.1f} %.

**Sharing.** Two in parallel split a steady current well, because the hotter one resists more. They split the edges badly: the one that turns on first takes most. Infineon's own runs put 26 % more heat in the hotter one for a usual pair and 88 % for the worst their sheet allows ([note]({PAR}), page 14). Both figures are in the table. Buy the twelve from one reel.

**Two for one is not half the heat.** The resistance halves, but the driver has twice the gate to fill, so the edges take twice as long: {A['leg_W']['edges']:.0f} W against {C6['leg_W']['edges']:.1f}. While the knee stands still the program can stop that: keep the hot leg switched on and let the other two do the switching. It costs nothing and is what saves the worst case. That program is not written.

**Where the heat goes.** Forward, through {IN['drill_mm']['typical']} mm vias under each switch, a {L.c['pad_t']} mm pad and into the motor's bulkhead, as drawn. The rear cover would need a step {L.z_pcb0 - 1.0 - L.z_cov1:.1f} mm high to reach the switches, about {cover_g:.0f} g.

**Fit.** Twelve in one arc at {RSW:.1f} mm radius, as drawn: {FIT['parts_checked']} parts as rectangles, {len(FIT['overlaps'])} overlaps, {FIT['least_gap_mm']} mm at the tightest ({FIT['least_gap_between'][0].replace('_', ' ')} to {FIT['least_gap_between'][1].replace('_', ' ')}). With plugs, screws and encoder coils taken off, {FIT['left_after_plugs_screws_and_encoder_coils_mm2']} mm2 are left; the parts with their gaps take {FIT['parts_with_their_gaps_mm2']}. Traces are not drawn: the parts fit, whether the board can be wired is open.

**What gets worse.** The gate driver now makes {drv_W['typical']} W, {drv_W['worst']} at worst, all day, and runs {round(drv_W['typical'] * Rda)} to {round(drv_W['worst'] * Rda)} K above its board. {old_gate:.1f} W of gate power was in the old figure and {48 * 2 * gate['typical'] * 1e-3:.1f} is in the new: the robot's battery pays for it in every knee, walking or not. Feeding the driver from a 15 V supply would take most of that back. It is not on the board yet.

**To settle it:** one leg of four switches on a scrap six-layer board, clamped to a plate over the same pad, 90 A of direct current for 10 s, a thermocouple in the solder.
"""
    (ROOT / "analysis/assembly/switches.md").write_text(note); print(note)
