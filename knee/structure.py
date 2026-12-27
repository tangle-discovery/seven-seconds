"""Metal that holds the gears: lugs of the second ring gear, ring and housing. Hand formulas here; the finite element runs live in analysis/structure and are compared with these.

    ring_torque(design, T_out)                torque each ring gear puts into the housing, Nm
    lugs(design, T_out, sharing, reach_mm)    stress in the six lugs of ring 2 and in the 7075 slot walls
    overload(design)                          gear torque in the landings and stops of knee.motion.impact, over a range of ground stiffness

Sizes come from cad/layout.py, which reads design/knee.json. Units N, mm, MPa, Nm.
"""
from __future__ import annotations
import functools, json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent

# yield strengths, MPa, handbook typical minimums (assumed until a mill sheet exists)
YIELD = {"7075-T6": 460.0, "31CrMoV9": 800.0, "18CrNiMo7-6": 800.0}      # assumed. The steels: core, under the hard skin
N_LUG, LUG_W = 6, 4.98                                          # cad/parts.py ring2(); plain numbers there. Length and thickness come from the layout
KT_FILLET = 2.0                                                 # assumed until the finite element run: shoulder with a 0.4 mm corner. The CAD corner is sharp


def _design(d=None): return d or json.loads((ROOT / "design" / "knee.json").read_text())
def _spec(): return json.loads((ROOT / "design" / "spec.json").read_text())


def layout(design=None):
    sys.path.insert(0, str(ROOT / "cad"))
    from layout import Layout
    return Layout(_design(design))


def ring_torque(design=None, T_out=None):
    g = _design(design)["gear"]; T = T_out or _spec()["peak_torque_Nm"]; a, b = g["stage1"], g["stage2"]
    r2 = T * b["z_ring"] / (b["z_sun"] + b["z_ring"]); s2 = T - r2; r1 = s2 * a["z_ring"] / (a["z_sun"] + a["z_ring"])
    return dict(ring2_Nm=r2, ring1_Nm=r1, both_Nm=r1 + r2, motor_Nm=s2 - r1)


@functools.lru_cache(maxsize=1)
def _impact():
    from . import gear, motion
    d = _design(); g = dict(d["gear"]); g["T_peak_Nm"] = _spec()["peak_torque_Nm"]; ev = gear.evaluate(g); out = []
    J = json.loads((ROOT / "cad/out/masses.json").read_text()).get("rotor_inertia_kgm2") if (ROOT / "cad/out/masses.json").exists() else None
    for c in ("landing", "jump", "stumble", "stop"):
        for kc in (3e4, 1e5, 3e5):
            r = motion.impact(case=c, ratio=g["ratio"], k_gear=ev["stiffness_Nm_per_rad"], k_contact=kc, **({"J_rotor": J} if J else {}))
            out.append(dict(case=c, k_contact_N_m=kc, torque_Nm=r["torque_Nm"], foot_force_N=r["foot_force_N"]))
    return out


def overload(design=None):
    r = _impact(); w = max(r, key=lambda q: q["torque_Nm"]); return dict(rows=r, worst=w, over_peak=w["torque_Nm"] / _spec()["peak_torque_Nm"])


def lugs(design=None, T_out=None, sharing=1.5, reach_mm=None):
    """Six fitted lugs of ring 2 in slots of the 7075 housing, ring 2's torque only, no friction and no glue counted. sharing: hardest lug over the mean, 1.5 taken for fitted lugs with glue in the play, 6 = one lug has it all.
    The lug as a short beam on the ring; what the ring beside it feels is in analysis/structure/sleeve.json."""
    L = layout(design); T = ring_torque(design, T_out)["ring2_Nm"]; t = L.c["lug_t"]; r0 = L.r_ring2; r1 = r0 + reach_mm if reach_mm else L.r_sp_i + 0.72; rm = (r0 + r1) / 2; F = T * 1000 / rm / N_LUG * sharing
    press = F / ((r1 - r0) * t); s = KT_FILLET * F * (rm - r0) / (t * LUG_W**2 / 6); tau = F / (t * LUG_W); vm = math.hypot(s, math.sqrt(3) * tau)
    return dict(torque_Nm=T, force_hardest_N=F, slot_pressure_MPa=press, slot_fs=YIELD["7075-T6"] / press, root_vm_MPa=vm, root_fs=YIELD["18CrNiMo7-6"] / vm, sharing=sharing, reach_mm=r1 - r0)


def lug_sharing(design=None, T_out=None, pos_um=10.0, k_N_um=100.0, n=20000, seed=5):
    """Lugs and slots are never in step. Each gap is off by up to +-pos_um; the ring turns until enough lugs touch. k: one lug against its slot wall, N per um. Hardest lug over the mean."""
    F = lugs(design, T_out, 1.0)["force_hardest_N"]; e = np.sort(np.random.default_rng(seed).uniform(-pos_um, pos_um, (n, N_LUG)), 1); tot = F * N_LUG
    out = np.zeros(n)
    for m in range(1, N_LUG + 1):                                           # m lugs touching: u = (tot / k + sum e) / m, valid while the next lug still has air
        u = (tot / k_N_um + e[:, :m].sum(1)) / m; ok = (u >= e[:, m - 1]) & ((u <= e[:, m]) if m < N_LUG else True); out = np.where(ok, k_N_um * (u - e[:, 0]), out)
    q = out / F
    return dict(pos_um=pos_um, k_N_um=k_N_um, median=float(np.median(q)), p99=float(np.quantile(q, .99)), worst=float(q.max()))

def ring_guided(design=None, T_out=None, gap_um=30.0, rim_mm=None, n=720):
    """Ring 2 guided, not held: a flexible hoop (tooth root circle to outside, as long as the teeth) pushed at the planets, sheared evenly by the sleeve, and stopped by the housing once it has crossed the
    radial gap. Straight beam elements on the circle, housing as one-sided springs. Returns how far the rim moves and its bending stress at the tooth root; the root sees that as a full swing at every planet."""
    L = layout(design); T = ring_torque(design, T_out)["ring2_Nm"]; N = L.g2["planets"]; E = 206e3; b = L.z_r21 - max(L.z_p20, L.z_neck1 if hasattr(L, "z_neck1") else L.z_r20)
    ri = L.r2["rf"]; t = rim_mm or L.r_ring2 - ri; R = ri + t / 2; A, I = b * t, b * t**3 / 12; rp = L.g2["m_mm"] * L.g2["z_ring"] / 2
    th = np.arange(n) * 2 * math.pi / n; X = np.c_[R * np.cos(th), R * np.sin(th)]; K0 = np.zeros((3 * n, 3 * n)); f = np.zeros(3 * n); le = np.linalg.norm(X[1] - X[0])
    k = np.zeros((6, 6)); a, c = E * A / le, E * I / le**3
    k[np.ix_([0, 3], [0, 3])] = [[a, -a], [-a, a]]; k[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = c * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le**2, -6 * le, 2 * le**2], [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le**2, -6 * le, 4 * le**2]])
    Ts = []
    for i in range(n):
        j = (i + 1) % n; d = (X[j] - X[i]) / le; Q = np.zeros((6, 6)); 
        for o in (0, 3): Q[o:o + 3, o:o + 3] = [[d[0], d[1], 0], [-d[1], d[0], 0], [0, 0, 1]]
        ix = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]; K0[np.ix_(ix, ix)] += Q.T @ k @ Q; Ts.append((ix, Q))
    er, et = np.c_[np.cos(th), np.sin(th)], np.c_[-np.sin(th), np.cos(th)]
    from .gear import ALPHA
    Ft = T * 1000 / N / rp; Fr = Ft * math.tan(ALPHA)
    for q in range(N): i = q * n // N; f[3 * i:3 * i + 2] += Fr * er[i] + Ft * et[i]; f[3 * i + 2] += Ft * (R - rp)
    qs = N * (Ft * R - Ft * (R - rp)) / R / n                                                      # the sleeve takes the twist, evenly
    for i in range(n): f[3 * i:3 * i + 2] -= qs * et[i]
    kh = 71.5e3 * b * le / 3.0; act = np.zeros(n, bool); soft = 1e-3
    for _ in range(60):
        K = K0.copy(); g = f.copy()
        for i in range(n):
            K[3 * i:3 * i + 2, 3 * i:3 * i + 2] += soft * np.eye(2)
            if act[i]: K[3 * i:3 * i + 2, 3 * i:3 * i + 2] += kh * np.outer(er[i], er[i]); g[3 * i:3 * i + 2] += kh * gap_um / 1000 * er[i]
        u = np.linalg.solve(K, g); ur = u[0::3] * er[:, 0] + u[1::3] * er[:, 1]; new = ur > gap_um / 1000
        if (new == act).all(): break
        act = new
    M = np.array([(k @ Q @ u[ix])[2] for ix, Q in Ts]); sb = M / (b * t**2 / 6)                      # moment at each node
    return dict(gap_um=gap_um, rim_mm=t, out_um=float(ur.max() * 1000), in_um=float(ur.min() * 1000), bending_swing_MPa=float(sb.max() - sb.min()), bending_max_MPa=float(np.abs(sb).max()), touching_nodes=int(act.sum()), free_ring_out_um=None)



if __name__ == "__main__":
    o = overload(); T0 = _spec()["peak_torque_Nm"]; print("worst fall", o["worst"], "over the peak", round(o["over_peak"], 2)); print(ring_torque())
    for T in (T0, 1.5 * T0):
        sh = lug_sharing(T_out=T); print("output", T, "Nm, lugs off by 10 um without glue:", {k: round(v, 2) for k, v in sh.items()})
        for r in (None, 2.25):
            for s_ in (1.5, sh["p99"]): print("   ", {k: round(v, 2) for k, v in lugs(T_out=T, sharing=s_, reach_mm=r).items()})
