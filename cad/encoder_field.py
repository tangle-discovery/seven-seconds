"""Motor encoder: what field reaches the chip beside the shaft, and how far each stranger turns it (fault F02).

python cad/encoder_field.py [amp_turns_peak] [turns]      writes cad/out/encoder_field.json

The output side has no magnet any more: a conductive half-moon on the wire tube over coils etched in the board, read by an
inductive chip that takes no notice of steady field. So the only magnet the motor sensor should see is its own ring.
Everything else is summed here in free space: surface charge for magnets, straight current pieces for wires (Biot-Savart).
Left out: the steel journal under the ring (it raises the ring's field), the aluminium bulkhead (it screens the fast parts).
The winding's own leak is worked out with its iron, not in free space: see winding_leak()."""
import json, sys
import numpy as np
from layout import Layout, ROOT
MU0 = 4e-7 * np.pi

def cyl_charge(R, z0, z1, br, phi_m, p, n=720, m=24):
    """Field of the wall of a diametrally magnetised cylinder: charge br/mu0 cos(phi - phi_m). mm in, T out."""
    f = np.arange(n) * 2 * np.pi / n; z = z0 + (np.arange(m) + .5) * (z1 - z0) / m
    F, Z = np.meshgrid(f, z); q = br * np.cos(F - phi_m) * R * (2 * np.pi / n) * (z1 - z0) / m
    d = np.stack([p[0] - R * np.cos(F), p[1] - R * np.sin(F), p[2] - Z], -1); return (q[..., None] * d / np.linalg.norm(d, axis=-1)[..., None] ** 3).sum((0, 1)) / (4 * np.pi)

def wire(a, b, I, p):
    """Straight piece from a to b (mm) carrying I, field at p in T."""
    a, b, p = (np.asarray(x, float) * 1e-3 for x in (a, b, p)); u = b - a; L = np.linalg.norm(u); u = u / L; r = p - a; s = r @ u; d = r - s * u; h = np.linalg.norm(d)
    if h < 1e-9: return np.zeros(3)
    return MU0 * I / (4 * np.pi * h) * ((L - s) / np.hypot(L - s, h) + s / np.hypot(s, h)) * np.cross(u, d / h)

def pol(r, a, z): return np.array([r * np.cos(a), r * np.sin(a), z])

def winding_leak(L, U, n, chip_r, chip_z, h=0.25):
    """Field per harmonic n of the tooth potentials U (A) at the chip: Laplace in r and z with the angle taken out, iron as equipotential.
    Tooth ends and the end turns on them sit at the tooth potential, falling to nothing at the coil's outer end; yoke, rotor cup and shaft at zero; open air behind (no credit for the aluminium)."""
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    nr, nz = int(48 / h), int((L.z_st1 + 12 + 25) / h); r = (np.arange(nr) + .5) * h; z = -25 + (np.arange(nz) + .5) * h
    Rg, Zg = np.meshgrid(r, z, indexing="ij"); fix = np.zeros((nr, nz), bool); val = np.zeros((nr, nz))
    st = (Zg >= L.z_st0) & (Zg <= L.z_st1); tooth = (Rg >= L.rsi) & (Rg <= L.ryi)
    fix |= st & tooth; val[st & tooth] = 1
    e = L.z_st0 - 3.0; a = (Zg < L.z_st0) & (Zg > e) & (Rg > L.rsi + 1) & (Rg < L.ryi - .5); fix |= a; val[a] = (Zg[a] - e) / 3.0
    y = st & (Rg > L.ryi) & (Rg < L.rso); fix |= y; val[y] = 0
    cup = ((Zg >= L.z_rot0) & (Zg <= L.z_rot1) & (Rg >= L.rri) & (Rg <= L.rro - L.m["magnet_t_mm"])) | ((Zg >= L.z_web0) & (Zg <= L.z_web1) & (Rg < L.rri)) | ((Rg < L.rbd) & (Zg > L.z_menc0)); fix |= cup; val[cup] = 0
    N = nr * nz; idx = np.arange(N).reshape(nr, nz); I, J, V = [], [], []; d = np.zeros((nr, nz)); d += -(n / Rg) ** 2
    def link(i, j, w): I.append(i.ravel()); J.append(j.ravel()); V.append(w.ravel())
    w = ((r[:-1] + r[1:]) / 2 / h**2)[:, None] * np.ones(nz); link(idx[:-1], idx[1:], w / r[:-1, None]); link(idx[1:], idx[:-1], w / r[1:, None]); d[:-1] -= w / r[:-1, None]; d[1:] -= w / r[1:, None]
    w = np.ones((nr, nz - 1)) / h**2; link(idx[:, :-1], idx[:, 1:], w); link(idx[:, 1:], idx[:, :-1], w); d[:, :-1] -= w; d[:, 1:] -= w
    A = sp.csr_matrix((np.concatenate(V + [d.ravel()]), (np.concatenate(I + [idx.ravel()]), np.concatenate(J + [idx.ravel()]))), (N, N)); f = fix.ravel(); x = val.ravel().copy()
    x[~f] = sl.spsolve(A[~f][:, ~f].tocsc(), -(A[~f][:, f] @ x[f])); x = x.reshape(nr, nz)
    j = int((chip_z + 25) / h); i = int(chip_r / h)
    return MU0 * U * abs(x[i + 2, j] - x[i - 2, j]) / (4 * h * 1e-3), MU0 * U * n * abs(x[i, j]) / (chip_r * 1e-3)

def main():
    L = Layout(); m = L.m; NI = float(sys.argv[1]) if len(sys.argv) > 1 else 606.0; N = float(sys.argv[2]) if len(sys.argv) > 2 else m["turns"]
    I = NI / N * m.get("parallel", 1); P = m["poles"] // 2; Q = m["slots"]
    chip = pol(L.r_board_i + 2.0, 0.0, L.z_pcb1 + 0.6)
    ro, ri = L.r_menc, L.rbd - 0.49; z0, z1 = L.z_menc0 + .05, L.z_menc1 - .05
    br = 1.17 * (1 - 0.0012 * 60)                                       # N35SH at 80 C: 1.17 T published typical, -0.12 %/K
    ang = np.arange(0, 360, 10) * np.pi / 180
    own = np.array([cyl_charge(ro, z0, z1, br, a, chip) - cyl_charge(ri, z0, z1, br, a, chip) for a in ang])
    Br, Bt = np.ptp(own[:, 0]) / 2, np.ptp(own[:, 1]) / 2
    # strangers, worst rotor angle for each
    def turn(B):                                                          # a field B that does not turn with the ring moves the angle by at most B_axis over the weaker trimmed amplitude
        return np.degrees(np.hypot(B[0] / Br, B[1] / Bt))
    rows = {}
    k = np.arange(Q); el = (P * k * 360 / Q - 15) % 360; ph = np.zeros(Q, int); sg = np.zeros(Q)
    for i in k:                                                           # star of slots, one coil on each tooth
        c = np.array([(el[i] - o + 180) % 360 - 180 for o in (0, 120, 240, 180, 300, 60)]); b = int(abs(c).argmin()); ph[i], sg[i] = b % 3, 1 if b < 3 else -1
    har = {}
    for n in range(1, Q // 2):
        F = max(abs((2 / Q * NI * sg * np.cos(a - ph * 2 * np.pi / 3) * np.exp(-1j * n * 2 * np.pi * k / Q)).sum()) for a in ang) * np.sinc(n / Q)
        if F > 1: har[n] = F
    Bw = np.array([winding_leak(L, F, n, chip[0], chip[2]) for n, F in har.items()]).sum(0)
    # radial and tangential parts of one harmonic never peak together: take the worst point of the ellipse
    t = np.linspace(0, np.pi, 181); q = np.hypot(Bw[0] * np.cos(t) / Br, Bw[1] * np.sin(t) / Bt); w = t[q.argmax()]
    rows["winding leak off the stator end (follows the current: a table of six numbers takes it out)"] = np.array([Bw[0] * np.cos(w), Bw[1] * np.sin(w), 0])
    worst = np.zeros(3); wt = 0
    for a in ang:
        cur = I * np.cos(a - np.arange(3) * 2 * np.pi / 3); B = np.zeros(3)
        for j, la in enumerate(L.lead_angles[:3]): B += wire(pol(34.2 * L.R / 40, la, L.z_bh1), pol(34.2 * L.R / 40, la, L.z_pcb0), cur[j], chip)
        if turn(B) > wt: wt, worst = turn(B), B
    rows["phase leads through the bulkhead"] = worst
    Ib = 46.0                                                             # A, bus at 140 N m and 42 V, computed in faults.md F07
    pa = L.plug_angles[0]; e = np.array([-np.sin(pa), np.cos(pa), 0]) * 2.5
    x0, x1 = pol(L.R - 2, pa, L.z_pcb0 - 2.5), pol(22, pa, L.z_pcb0)
    rows["bus pair, plug to capacitors, 5 mm apart"] = wire(x0 + e, x1 + e, Ib, chip) + wire(x1 - e, x0 - e, Ib, chip)
    pairs = np.array([1.3, 0, 0]); w0, w1 = np.array([0, 0, L.z_pcb0 - 6]), np.array([0, 0, L.z_front])
    rows["ankle supply pair in the tube, 20 A, 2.6 mm apart"] = wire(w0 + [0, 1.3, 0], w1 + [0, 1.3, 0], 20., chip) + wire(w1 - [0, 1.3, 0], w0 - [0, 1.3, 0], 20., chip)
    mv = 2 * np.pi * L.rro / m["poles"] * m["magnet_arc"] * m["magnet_t_mm"] * m["magnet_len_mm"] * 1e-9; mom = 0.03 * 1.32 / MU0 * mv
    d = (np.array([L.rro, 0, (L.z_st0 + L.z_st1) / 2]) - chip) * 1e-3; dist = np.linalg.norm(d); rows["one rotor magnet 3 % weak (turns with the ring: calibrated out)"] = MU0 / (4 * np.pi) * mom / dist**3 * np.array([2., 2., 0]) / np.sqrt(2)
    out = {"_kind": "computed, free space sums, cad/encoder_field.py; magnet grade and 3 % spread assumed", "phase_A_peak": round(I, 1), "amp_turns_peak": NI, "turns": N, "tooth_harmonics_A": {n: round(float(F), 1) for n, F in har.items()},
           "chip_at_mm": [round(float(x), 2) for x in chip], "ring_mm": [ri * 2, ro * 2, round(z1 - z0, 2)],
           "own_radial_mT": round(Br * 1e3, 1), "own_tangential_mT": round(Bt * 1e3, 1), "strangers": {}}
    tot = 0; left = 0
    for n, B in rows.items():
        t = float(turn(B)); out["strangers"][n] = {"radial_mT": round(float(B[0]) * 1e3, 3), "tangential_mT": round(float(B[1]) * 1e3, 3), "angle_deg": round(t, 3), "electrical_deg": round(t * P, 2)}
        if "calibrated" not in n: tot += t; left += 0.1 * t if "table" in n else t
    out["sum_worst_deg"] = round(tot, 3); out["sum_worst_electrical_deg"] = round(tot * P, 2); out["torque_lost_pct"] = round(100 * (1 - np.cos(np.radians(tot * P))), 2)
    out["left_after_the_current_table_deg"] = round(left, 3); out["left_electrical_deg"] = round(left * P, 2); out["_table"] = "assumed: the table removes nine tenths of the winding leak"
    (ROOT / "cad" / "out" / "encoder_field.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
main()
