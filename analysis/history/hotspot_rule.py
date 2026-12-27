"""James Burke's 1913 'mind reading' rule for the hottest copper: hot = 2 x (mean by resistance) - (surface by thermometer).
When is it exact, when is it wrong? Uniform heat q in a body of conductivity k, steady, surface at T0:
  slab cooled on both faces : peak = q a^2 / 2k,  mean = 2/3 peak
  round bundle              : peak = q a^2 / 4k,  mean = 1/2 peak
  long square bundle        : series solution below
Burst: copper heats almost together, so mean and hottest rise at one rate while the surface sensor stays behind."""
from common import *
import numpy as np
def square(n=81):
    u = np.zeros((n, n)); h = 1.0 / (n - 1)
    from scipy.sparse import diags, kron, identity
    from scipy.sparse.linalg import spsolve
    m = n - 2; D = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(m, m)) / h ** 2; A = kron(D, identity(m)) + kron(identity(m), D)
    x = spsolve(A.tocsc(), -np.ones(m * m)); return x.sum() * h * h / x.max()
shapes = {"flat slab": 2 / 3, "round bundle": .5, "square bundle": float(square())}
steady = {k: dict(mean_over_peak=round(v, 3), burke_over_true=round(2 * v, 3)) for k, v in shapes.items()}
# burst from an equal temperature: slab of half thickness a, surface held, diffusion time tau = a^2/alpha
k, rc = 0.6, 2.4e6      # W/mK across an impregnated round wire bundle, J/m3K: assumed mid values for 45% copper fill
D = design()["motor"]
half = (math.pi * (D["stator_id_mm"] + D["stator_od_mm"]) / 2 / D["slots"] - D["tooth_w_mm"]) / 4     # one coil side: half the slot gap, cooled at the tooth, so its own half thickness is a quarter
a = half * 1e-3; tau = a * a * rc / k
burst = []
n = 60; x = np.linspace(-1, 1, n + 1); dx = x[1] - x[0]; T = np.zeros(n + 1); dt = .2 * dx * dx; t = 0; q_rate = 30.0     # K/s adiabatic, near the peak torque rate
targets = [.5, 1, 2, 4, 8, 16]; i = 0
while i < len(targets):
    T[1:-1] += dt * ((T[2:] - 2 * T[1:-1] + T[:-2]) / dx ** 2 + q_rate * tau); t += dt * tau
    if t >= targets[i]:
        m = np.trapezoid(T, x) / 2; burst.append(dict(t_s=targets[i], mean_K=round(m, 2), hottest_K=round(T.max(), 2), burke_K=round(2 * m, 2), burke_over_true=round(2 * m / T.max(), 3))); i += 1
out("hotspot_rule", dict(steady=steady, slot_time_constant_s=round(tau, 2), half_thickness_mm=round(half, 3), burst_from_cold_surface_held=burst,
    reading="In steady running the rule is exact for a round bundle, 5 percent low for a square one and 33 percent high for a flat one. Early in a burst it reads about half as much again as the truth, because everything in the slot heats together. Use it for walking, not for the peak.",
    kind="computed; conductivity and heat capacity of the winding assumed"))
