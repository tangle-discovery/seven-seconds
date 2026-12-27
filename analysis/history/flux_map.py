"""How much magnetism links the windings at any current, with the iron as saturated as it is. Needed for the joined wires: that current works against the magnets,
so thin teeth that the magnets had filled come free again and the winding chokes harder than its small-current inductance says.
Table of flux against current (knee.em.solve), kept in flux_map.json under a hash of the motor and the solver. End turns added as in knee.em."""
from common import *
import hashlib, numpy as np
from scipy.interpolate import RectBivariateSpline
from knee import em
HERE = pathlib.Path(__file__).parent; NIs, BETA = (0., 150., 350., 600., 900., 1300., 1800.), (-90., -60., -30., 0., 30., 60., 90.)
def table(m, magnet_C=60.):
    key = hashlib.sha1((json.dumps(m, sort_keys=True) + str((magnet_C, NIs, BETA)) + "".join((ROOT / "knee" / n).read_text() for n in ("em.py", "em_kernels.py"))).encode()).hexdigest()[:12]; f = HERE / "flux_map.json"
    if f.exists() and (old := json.loads(f.read_text()))["key"] == key: return old
    r0 = em.motor_map(m); k = m["turns"] / m.get("parallel", 1); pd, pq = [], []; zero = None
    for NI in NIs:
        a, b = [], []
        for x in BETA:
            r = zero if NI == 0 and zero is not None else em.solve(m, NI, 0., {"magnet": magnet_C}, beta=math.radians(x) * .999); zero = zero if NI else r; a.append(float(r["psi_d_Vs"])); b.append(float(r["psi_q_Vs"]))
        pd.append(a); pq.append(b)
    straight = float(em.solve(m, 60., 0., {"magnet": magnet_C}, beta=0.)["psi_q_Vs"] - pq[0][3]) / (60. / k)                 # H, small-current inductance of the stack alone
    d = dict(key=key, magnet_C=magnet_C, NI=NIs, beta_deg=BETA, psi_d_Vs=pd, psi_q_Vs=pq, end_turn_H=max(float(r0["Lq_H"]) - straight, 0.), small_current_L_H=float(r0["Lq_H"]), R20_ohm=float(r0["R20_ohm"]), pole_pairs=int(r0["pole_pairs"]), turns_in_series_factor=k,
        about="beta: angle of the current past the torque axis, + weakens the magnets; ampere-turns are peak, per tooth coil", kind="computed, knee/em.py field solves at one rotor position"); f.write_text(json.dumps(d, indent=1) + "\n"); return d
class Machine:
    """Steady electrical state from the table. Braking currents: iq < 0, id < 0."""
    def __init__(s, m):
        t = s.t = table(m); s.p, s.k, s.R20 = t["pole_pairs"], t["turns_in_series_factor"], t["R20_ohm"]; s.Imax = NIs[-1] / s.k; A = np.array(NIs) / s.k
        s.fd, s.fq = (RectBivariateSpline(A, np.radians(BETA), np.array(t[n]), kx=3, ky=3) for n in ("psi_d_Vs", "psi_q_Vs"))
        # joined wires: R id = w psi_q, R iq = -w psi_d. Only w / R matters, so one curve serves every speed and every resistance.
        I, b = np.meshgrid(np.linspace(.05, s.Imax, 700), np.radians(np.linspace(0, 89.9, 700)), indexing="ij"); s.I, s.b = I, b; s.id, s.iq = -I * np.sin(b), -I * np.cos(b)
        s.psd, s.psq = s.flux(I, b); s.T = -1.5 * s.p * (s.psd * s.iq - s.psq * s.id)                               # + = it brakes
        s.x = np.concatenate([[0.], np.geomspace(20., 3e6, 220)]); s.Ts, s.Is = np.zeros(len(s.x)), np.zeros(len(s.x))
        for i, x in enumerate(s.x[1:], 1): e = ((s.id - x * s.psq) ** 2 + (s.iq + x * s.psd) ** 2) / (s.I ** 2 + (x * .004) ** 2); j = np.unravel_index(np.argmin(e), e.shape); s.Ts[i], s.Is[i] = s.T[j], I[j]
    def flux(s, I, b):
        """Braking half of the plane by symmetry: psi_q changes sign with iq, psi_d does not."""
        return s.fd.ev(I, b) - s.t["end_turn_H"] * I * np.sin(b), -s.fq.ev(I, b) - s.t["end_turn_H"] * I * np.cos(b)
    def joined(s, w_e, R): x = np.abs(w_e) / R; return float(np.interp(x, s.x, s.Ts)), float(np.interp(x, s.x, s.Is))
if __name__ == "__main__":
    m = design()["motor"]; q = Machine(m); t = q.t; z = t["psi_d_Vs"][0][3]; L = t["small_current_L_H"]; i = int(np.argmax(q.Ts))
    print("psi_d on the -d axis", [round(x[6] / z, 2) for x in t["psi_d_Vs"]], "straight line says", [round(1 - n / q.k * (L - t["end_turn_H"]) / z, 2) for n in NIs]); print("strongest joined-wire torque at the motor", q.Ts[i], "straight line", 1.5 * q.p * z ** 2 / 2 / L, "I", q.Is[-1], "straight", z / L)
