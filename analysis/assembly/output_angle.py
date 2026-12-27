"""How well the drawn half-moon and coils on the board tell the output angle, with the chip that is in the parts list.

python analysis/assembly/output_angle.py             writes output_angle.json (about a minute of processor time)
python analysis/assembly/output_angle.py --boards    runs two published boards of the chip's maker through the same sum and adds them to the file (another minute)
Target: dense/sub/wiring.py (target_coarse). Coils: dense/sub/board.py (coils). The numbers are copied here by hand: change them when the drawing moves.
The target is a thin sheet that lets no fast field through (0.5 mm of aluminium, about 0.05 mm of skin at 4 MHz). It is cut in small squares, each a loop of current; together they must cancel
the sending coil's field in every square. By reciprocity each loop then speaks to a receiving coil through that coil's field at the loop. Two published boards of the chip's maker are run through the same sum."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path[:0] = [str(ROOT), str(ROOT / "cad")]
from layout import Layout
MU = 4e-7 * math.pi * 1e3                                      # mm, A: field in T, flux in uWb, inductance in uH
DS = "https://www.renesas.com/en/document/dst/ips2550-datasheet"; GUIDE = "https://www.renesas.com/en/document/ppt/slideshow-tutorial-inductive-position-sensor-design-guidelines"
CHIP = dict(share_of_a_turn_percent=0.1, offset_drift_uV_K=50.0, noise_mV=2.0, noise_most_mV=5.0, amplitude_mV=900.0, receive_least_mVpp=8.0, send_Vpp=6.0, send_most_Vpp=11.0, loss_least_ohm=250.0, MHz=[2.0, 5.6])


def bz(P, Q):
    """Bz in T at points P (n,3) of the closed line Q (m,3) carrying 1 A."""
    a = Q[:-1]; u = Q[1:] - a; out = np.zeros(len(P))
    for s in range(0, len(P), 400):
        r1 = P[s:s + 400, None] - a[None]; r2 = r1 - u[None]; n1, n2 = np.linalg.norm(r1, axis=-1), np.linalg.norm(r2, axis=-1); c = u[None, :, 0] * r1[..., 1] - u[None, :, 1] * r1[..., 0]
        out[s:s + 400] = (c * (n1 + n2) / (n1 * n2 * (n1 * n2 + (r1 * r2).sum(-1)))).sum(1)
    return out * MU / (4 * math.pi)


def ring(r, z=0.0, n=241): t = np.linspace(0, 2 * math.pi, n); return np.c_[r * np.cos(t), r * np.sin(t), np.full(n, z)]


def lobes(r_in, r_out, periods, shift, z=0.0, n=721):
    """One receiving coil: a sine wave out and the mirrored one back, so its halves count with opposite sign."""
    t = np.linspace(0, 2 * math.pi, n); m, a = (r_in + r_out) / 2, (r_out - r_in) / 2; s = a * np.sin(periods * t + shift); p = lambda r, t: np.c_[r * np.cos(t), r * np.sin(t), np.full(len(t), z)]
    return np.r_[p(m + s, t), p(m - s[::-1], t[::-1])]


def sheet(inside, reach, h):
    g = np.arange(-reach, reach + h, h) + h / 2; X, Y = np.meshgrid(g, g); k = inside(np.hypot(X, Y), np.arctan2(Y, X)); return np.c_[X[k], Y[k]]


def squares(C, h):
    """Field at the middle of square i from 1 A round square j: the four sides in closed form."""
    dx, dy = C[:, None, 0] - C[None, :, 0], C[:, None, 1] - C[None, :, 1]; q = h / 2; f = lambda x, y: np.hypot(x, y) / (x * y); return MU / (4 * math.pi) * -(f(dx - q, dy - q) - f(dx + q, dy - q) - f(dx - q, dy + q) + f(dx + q, dy + q))


class Sensor:
    def __init__(s, send, r_in, r_out, periods, target, reach, gap, h=0.5, layer=0.1, sign=None):
        s.sign = sign or [1] * len(send); s.send, s.gap, s.h, s.n, s.layer = send, gap, h, periods, layer; s.C = sheet(target, reach, h); s.M = np.linalg.inv(squares(s.C, h)); s.rx = [lobes(r_in, r_out, periods, 0.0, -layer), lobes(r_in, r_out, periods, math.pi / 2, -2 * layer)]
        s.near = {}
    def at(s, phi, dx=0.0, dy=0.0, dz=0.0, tilt=0.0):
        """Mutual inductances sender to sine and cosine coil through the target, uH a receiving turn. phi: how far the target has turned. dx, dy: its axis is off; tilt in rad about x."""
        c, q = math.cos(phi), math.sin(phi); x, y = s.C[:, 0] * c - s.C[:, 1] * q + dx, s.C[:, 0] * q + s.C[:, 1] * c + dy; P = np.c_[x, y, s.gap + dz + tilt * y]
        B = sum(g * (bz(P, ring(r, z, 121)) if tilt else np.interp(np.hypot(x, y), *s.field(P[:, 2].mean() - z, r))) for (r, z), g in zip(s.send, s.sign))
        I = s.M @ -B; return np.array([(I * bz(P, k)).sum() * s.h ** 2 for k in s.rx])
    def field(s, z, r):
        k = (round(z, 4), r)
        if k not in s.near: g = np.linspace(0, 60, 601); s.near[k] = (g, bz(np.c_[g, 0 * g, np.full(601, z)], ring(r)))
        return s.near[k]
    def turn(s, N=48, plus=(0.0, 0.0), **k):
        """Error of the angle over a turn, degrees of the shaft, mean taken out; and the amplitude."""
        ph = np.arange(N) * 2 * math.pi / N; V = np.array([s.at(p, **k) for p in ph]) + np.array(plus); return s.err(V, ph), V
    def err(s, V, ph, V0=None):
        a = np.unwrap(np.arctan2(V[:, 0], V[:, 1])); g = np.sign(a[-1] - a[0]); e = (g * a / s.n - ph); return np.degrees(e - e.mean())


def self_L(turns, w=0.12, sign=None):
    """uH of the sending coil: every turn on every other (two circles on one axis), and itself with a flat trace w wide."""
    from scipy.special import ellipe, ellipk
    L = 0.0; sign = sign or [1] * len(turns)
    for i, (a, za) in enumerate(turns):
        for j, (b, zb) in enumerate(turns):
            d = max(abs(za - zb), 1e-9); k2 = 4 * a * b / ((a + b) ** 2 + d * d)
            L += sign[i] * sign[j] * (MU * a * (math.log(8 * a / (0.2235 * (w + 0.035))) - 2) if i == j else MU * math.sqrt(a * b) * ((2 / math.sqrt(k2) - math.sqrt(k2)) * ellipk(k2) - 2 / math.sqrt(k2) * ellipe(k2)))
    return L


def spiral(r_out, n, layers=2, pitch=0.3, dz=0.1): return [(r_out - pitch * i, -dz * k) for i in range(n) for k in range(layers)]


pk = lambda e: round(float(np.abs(e).max()), 2)
FILE = ROOT / "analysis/assembly/output_angle.json"
DRAWN = dict(target_r=(10.6, 13.25), target_deg=(172, 368), copper_mm=0.035, send_outer=(13.66, 13.42, 13.18), send_inner=(9.72, 9.48, 9.24), receive=(10.1, 12.8), trace_mm=0.12)      # dense/sub/wiring.py, dense/sub/board.py
OPEN = 17.8e-3                                                  # ohm mm2/m of copper at 20 C, IEC 60028 rounded up


def tank(turns, sign, f, w=DRAWN["trace_mm"], thick=DRAWN["copper_mm"], ac=1.4):
    """Sending coil with its capacitor: uH, ohm at f, and the sheet's equation 4, X squared over the series resistance. ac: what 4 MHz adds to the direct current resistance, assumed."""
    L = self_L(turns, w, sign); X = 2 * math.pi * f * L; R = OPEN * 2 * math.pi * sum(r for r, _ in turns) / 1000 / (w * thick) * ac
    return dict(uH=round(L, 3), at_MHz=f, reactance_ohm=round(X, 1), series_ohm=round(R, 2), parallel_ohm=round(X * X / R), needs_at_least_ohm=CHIP["loss_least_ohm"], capacitor_pF=round(1e6 / ((2 * math.pi * f) ** 2 * L)))


def boards():
    wing = lambda ri, ro, n: (lambda r, t: (r > ri) & (r < ro) & (np.sin(n * t) < 0)); tests = {}
    for name, n, co, ci, to, ti, gap, said, h, src in (("one period, 65 mm", 1, 65, 50, 70, 45, 2.0, 0.568, 1.25, "https://www.renesas.com/en/document/rep/ips2200-r99-reference-design-measurement-report"), ("three periods, 32 mm", 3, 32, 15, 31, 12, 1.5, 0.082, 0.75, "https://www.renesas.com/en/document/rep/ips2550-r149-reference-design-measurement-report")):
        S = Sensor(spiral(co / 2, 4), ci / 2, co / 2 - 1.2, n, wing(ti / 2, to / 2, n), to / 2 + 1, gap, h); e, V = S.turn(24); tests[name] = dict(measured_deg=said, our_sum_deg=round(float(np.abs(e).max()), 3), what="their board; target of plain wings assumed, coil shape a plain sine; their figure has the chip's own error in it", source=src)
    out = json.loads(FILE.read_text()); out["checked_against"] = tests; FILE.write_text(json.dumps(out, indent=1)); print(json.dumps(tests, indent=0))


def main():
    L = Layout(); D = DRAWN; gap = L.c["target_gap"]; r0, r1 = D["target_r"]; a0, a1 = D["target_deg"]
    moon = lambda r, t: (r > r0) & (r < r1) & ((np.degrees(t) - a0) % 360 <= a1 - a0)
    so, si = [(r, 0) for r in D["send_outer"]], [(r, 0) for r in D["send_inner"]]; N = 24; ph = np.arange(N) * 2 * math.pi / N; ways = {}
    for name, tx, sign in (("outer turns alone", so, [1] * 3), ("inner turns wound against the outer", so + si, [1] * 3 + [-1] * 3), ("inner turns wound with the outer", so + si, [1] * 6)):
        S = Sensor(tx, *D["receive"], 1, moon, r1 + 1, gap, sign=sign); e, V = S.turn(N); amp = float(np.hypot(*(V - V.mean(0)).T).mean()); T = tank(tx, sign, 4.0)
        ways[name] = dict(shape_error_deg=pk(e), received_mVpp_a_turn=round(2 * amp / T["uH"] * CHIP["send_Vpp"] / 2 * 1000, 1), one_layer=T, two_layers=tank(tx + [(r, -0.1) for r, _ in tx], sign * 2, 4.0))
        if name == "inner turns wound against the outer": keep = (S, e)
    S, e0 = keep; d = lambda **k: S.err(S.turn(N, **k)[1], ph) - e0
    built = {"axis 0.2 mm off": pk(d(dx=0.2)), "gap 0.2 mm smaller": pk(d(dz=-0.2)), "gap 0.2 mm larger": pk(d(dz=0.2)), "target tipped 0.1 mm at its rim": pk(d(tilt=0.1 / r1))}
    use = {"axis moves 0.03 mm under load": pk(d(dx=0.03)), "gap grows 0.05 mm": pk(d(dz=0.05)), "tips 0.02 mm at the rim": pk(d(tilt=0.02 / r1)), "chip offset, 60 K at 50 uV/K": round(math.degrees(CHIP["offset_drift_uV_K"] * 60 / 1000 / CHIP["amplitude_mV"]), 2)}
    own = CHIP["share_of_a_turn_percent"] * 3.6; raw = pk(e0) + max(built["gap 0.2 mm smaller"], built["gap 0.2 mm larger"]) + built["axis 0.2 mm off"] + built["target tipped 0.1 mm at its rim"] + own; left = sum(use.values()) + own
    ratio = L.k["gear"]["ratio"]; half = 180 / ratio
    out = dict(_about=f"The output angle: the drawn copper half-moon over the drawn coils, read by an IPS2550. analysis/assembly/output_angle.py, design version {L.k['version']}. Nothing was built.", kind="computed; chip figures published", drawn=D | dict(gap_mm=gap),
        chip=dict(part="IPS2550DE1R", datasheet=DS, pages="supply and temperature 10, accuracy 11, coil limits 14 and 15, output 17 and 18", figures=CHIP), copper_rule="3 mm at least from the coils to any copper plane, better 5: " + GUIDE,
        coils=ways, needs_at_least_mVpp=CHIP["receive_least_mVpp"], error_deg=dict(counted_for="inner turns wound against the outer", shape_of_the_field=pk(e0), as_built_adds=built, chip=round(own, 2), raw_all_added=round(raw, 1), after_a_table=dict(what=use, all_added_with_the_chip=round(left, 1))),
        what_it_must_do=dict(job="After a power cut it must tell which turn the motor is in; from there the motor's own encoder gives the fine angle, divided by the gears.", may_be_wrong_by_deg=round(half, 2), raw_is_enough=raw < half, with_a_table_is_enough=left < half, the_table="step J5: turn the knee slowly by the motor, both ways, and write down what the coils say"),
        left_out="the copper planes of the board near the coils, the switches' noise, and the board's plated holes", settle="Etch the coils on a scrap board, hold the half-moon over them on a dividing head, read the chip's starter kit.")
    if FILE.exists(): out["checked_against"] = json.loads(FILE.read_text()).get("checked_against", "not run")
    FILE.write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=0))


if __name__ == "__main__": boards() if "--boards" in sys.argv else main()
