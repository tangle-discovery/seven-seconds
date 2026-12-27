"""Motion and joint loads of the robot this knee is built for.

Planar (sagittal) rigid-body model. x forward, y up, every segment angle counter-clockwise from its
straight-standing pose, so: thigh forward +, shank forward +, toes up +.
Joint angles: hip flexion +, knee flexion +, ankle dorsiflexion +, trunk lean forward +. Radians, SI.
Knee torque is internal and positive in EXTENSION (the motor holds the robot up); knee speed is the
flexion rate, so power put out by the joint = -torque * flexion rate.

Walking   : public human gait (analysis/motion/human_gait.json) scaled to the robot, see `walk`.
Robots    : a real G1's gait measured on the robot, see `walk_robot`; the old level-hip crouch, see `walk_crouch`.
Squat     : closed form in (hip height, payload), see `squat_pose`, and `squat_cycle`.
Fall      : `impact`, the gear torque when the ground stops the leg but not the rotor.
"""
import json, pathlib
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
G = 9.81

# ---------------------------------------------------------------- the robot
# Lengths as fractions of height, agreed with the body model in cad/robot (assumed, near a G1's proportions).
LEN = dict(thigh=.350/1.45, shank=.350/1.45, ankle=.070/1.45, shoulder=.405/1.45, heel=.065/1.45, toe=.145/1.45, hip_half=.100/1.45,
           upper_arm=.215/1.45, forearm=.205/1.45)
# Mass fractions and centres of mass, published: Unitree g1_29dof_rev_1_0.urdf (33.34 kg), links summed per segment by
# analysis/motion/robot_masses.py. com = distance from the upper joint / segment length; gyr = radius of gyration / length.
MASS = dict(thigh=(.13713, .484, .39), shank=(.05795, .402, .27), foot=(.02045, None, None), trunk=(.35788, None, None), arm=(.10554, None, None))

def spec(): return json.loads((ROOT / "design/spec.json").read_text())

def robot(s=None):
    """Lengths (m) and masses (kg) of the robot in design/spec.json. Masses are per limb."""
    s = s or spec(); H, M = s["robot_height_m"], s["robot_mass_kg"]
    r = {k: v * H for k, v in LEN.items()}
    r.update(H=H, M=M, leg=r["thigh"] + r["shank"] + r["ankle"], m_thigh=MASS["thigh"][0] * M, m_shank=MASS["shank"][0] * M, m_foot=MASS["foot"][0] * M,
             m_arm=MASS["arm"][0] * M)
    r["m_trunk"] = M - 2 * (r["m_thigh"] + r["m_shank"] + r["m_foot"] + r["m_arm"])
    r.update(c_thigh=MASS["thigh"][1] * r["thigh"], c_shank=MASS["shank"][1] * r["shank"], I_thigh=r["m_thigh"] * (MASS["thigh"][2] * r["thigh"]) ** 2,
             I_shank=r["m_shank"] * (MASS["shank"][2] * r["shank"]) ** 2, foot_x=.0265 * H / 1.32, foot_y=-.034 * H / 1.32,
             c_trunk=.2275 * H / 1.32, arm_fwd=.20 * H / 1.45)
    r["I_foot"] = r["m_foot"] * (.05 * H / 1.32) ** 2
    return r

# ---------------------------------------------------------------- planar inverse dynamics of one leg
def rot(a, x, y): return np.stack([x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a)], -1)
def cross(r, f): return r[..., 0] * f[..., 1] - r[..., 1] * f[..., 0]

def ddt(x, T, order=1, keep=None):
    """Derivative of a periodic signal sampled n times over period T (no repeated end point), by Fourier series; keep = harmonics kept."""
    n = len(x); f = np.fft.rfft(x, axis=0); k = np.arange(len(f)); w = 2j * np.pi * k / T
    if keep is not None: f[k > keep] = 0
    w = w.reshape((-1,) + (1,) * (x.ndim - 1)); return np.fft.irfft(f * w ** order, n, axis=0)

def newton_euler(seg, F_ground, cop):
    """Joint moments of a leg. seg = list from foot to thigh of dicts(m, I, c, a, alpha, prox, dist): mass, inertia, centre, its
    acceleration, angular acceleration, upper and lower joint positions. Returns extension moments (ankle: plantarflexion) and joint forces."""
    g = np.array([0., -G]); F, M, at = -np.asarray(F_ground), 0. * F_ground[..., 0], cop   # what the segment pushes on below it
    out = []
    for s in seg:
        Fp = s["m"] * (s["a"] - g) + F
        Mp = s["I"] * s["alpha"] - cross(s["prox"] - s["c"], Fp) + cross(at - s["c"], F) + M
        out.append((Mp, Fp)); F, M, at = Fp, Mp, s["prox"]
    (Ma, Fa), (Mk, Fk), (Mh, Fh) = out
    return dict(ankle=-Ma, knee=Mk, hip=-Mh, F_ankle=Fa, F_knee=Fk, F_hip=Fh)

def leg_points(r, thigh, knee, ankle, hip):
    """Positions from segment angle `thigh`, joint angles knee and ankle, and the hip position (n, 2)."""
    s = thigh - knee; f = s + ankle
    k = hip + rot(thigh, 0, -r["thigh"]); a = k + rot(s, 0, -r["shank"])
    return dict(hip=hip, knee=k, ankle=a, heel=a + rot(f, -r["heel"], -r["ankle"]), toe=a + rot(f, r["toe"], -r["ankle"]), shank=s, foot=f)

def leg_segments(r, thigh, knee, ankle, hip, T, keep=12):
    p = leg_points(r, thigh, knee, ankle, hip); s, f = p["shank"], p["foot"]
    ct, cs, cf = hip + rot(thigh, 0, -r["c_thigh"]), p["knee"] + rot(s, 0, -r["c_shank"]), p["ankle"] + rot(f, r["foot_x"], r["foot_y"])
    d2 = lambda x: ddt(x, T, 2, keep)
    return p, [dict(m=r["m_foot"], I=r["I_foot"], c=cf, a=d2(cf), alpha=d2(f), prox=p["ankle"]),
               dict(m=r["m_shank"], I=r["I_shank"], c=cs, a=d2(cs), alpha=d2(s), prox=p["knee"]),
               dict(m=r["m_thigh"], I=r["I_thigh"], c=ct, a=d2(ct), alpha=d2(thigh), prox=hip)]

# ---------------------------------------------------------------- walking, from people
def human(): return json.loads((ROOT / "analysis/motion/human_gait.json").read_text())

def _gait_star(v_star):
    """Dimensionless mean human gait at Froude speed v_star, linear between the eight measured speeds."""
    S = human()["speeds"]; v = np.array([s["v_star"] for s in S])
    if not v[0] - 1e-9 <= v_star <= v[-1] + 1e-9: raise ValueError(f"speed outside the data: v*={v_star:.3f}, data {v[0]:.3f} to {v[-1]:.3f}")
    i = int(np.clip(np.searchsorted(v, v_star) - 1, 0, len(v) - 2)); w = (v_star - v[i]) / (v[i + 1] - v[i])
    mix = lambda f: (1 - w) * np.array(f(S[i])) + w * np.array(f(S[i + 1]))
    # 101 points, last = first: close the loop by sharing the mismatch, then drop the repeat
    def loop(y): y = np.array(y); y = y - (y[-1] - y[0]) * (np.arange(101) / 100 - .5); return y[:100]
    return dict(T=float(mix(lambda s: s["T_star"])), ang={q: np.radians(loop(mix(lambda s: s["angles_deg"][q]["mean"]))) for q in S[0]["angles_deg"]},
                mom={q: loop(mix(lambda s: s["moments_star"][q]["mean"])) for q in S[0]["moments_star"]},
                grf={q: loop(mix(lambda s: s["grf_star"][q]["mean"])) for q in S[0]["grf_star"]})

def walk(speed_m_s=None, s=None, v_star=.424):
    """One stride of the robot walking the way people do, 100 phases, right heel strike at phase 0.
    Scaling (Hof 1996): lengths by leg length L, times by sqrt(L/g), forces by M g, moments by M g L. `knee_scaled` is the measured
    human moment scaled so. `knee_id` = knee_scaled + (our inverse dynamics with the robot's link masses - the same with human link
    masses): the ground force and pressure point cancel, so only what the robot's heavier or lighter leg changes is added.
    Weakness: a robot does not choose this gait; see walk_robot."""
    r = robot(s); L = r["leg"]; v_star = v_star if speed_m_s is None else speed_m_s / np.sqrt(G * L)
    g = _gait_star(v_star); T = g["T"] * np.sqrt(L / G); v = v_star * np.sqrt(G * L)
    tilt = g["ang"]["pelvis_tilt"]; pitch = tilt - tilt.mean(); thigh = g["ang"]["hip"] - tilt; knee, ankle = g["ang"]["knee"], g["ang"]["ankle"]
    half = lambda x: np.roll(x, 50)
    root = np.zeros((100, 2))
    for _ in range(2):
        pr, pl = leg_points(r, thigh, knee, ankle, root), leg_points(r, half(thigh), half(knee), half(ankle), root)
        low = np.min([p[q][:, 1] for p in (pr, pl) for q in ("heel", "toe")], 0); root[:, 1] -= low
    F = r["M"] * G * np.stack([g["grf"]["fwd"], g["grf"]["up"]], -1); F[g["grf"]["up"] < .02] = 0
    root[:, 0] = v * T * np.arange(100) / 100
    # inverse dynamics in the frame that moves with the mean speed (same accelerations, periodic positions)
    hip = root.copy(); hip[:, 0] = 0
    p, seg = leg_segments(r, thigh, knee, ankle, hip, T)
    # the pressure point that gives the scaled ankle moment
    Ma = g["mom"]["ankle"] * r["M"] * G * L; cop = p["ankle"].copy(); cop[:, 1] = p["ankle"][:, 1] - r["ankle"]
    on = F[:, 1] > .05 * r["M"] * G; f = seg[0]
    grav = f["m"] * (f["a"][:, 1] + G) * (f["c"][:, 0] - p["ankle"][:, 0]) - f["m"] * f["a"][:, 0] * (f["c"][:, 1] - p["ankle"][:, 1]) + f["I"] * f["alpha"]
    cop[on, 0] = p["ankle"][on, 0] + ((Ma + grav - r["ankle"] * F[:, 0])[on]) / F[on, 1]
    cop[:, 0] = np.clip(cop[:, 0], p["ankle"][:, 0] - 1.3 * r["heel"], p["ankle"][:, 0] + 1.3 * r["toe"])
    m = newton_euler(seg, F, cop); hum = [dict(b) for b in seg]
    for b, (f, rg, l) in zip(hum, ((.0145, .475, .6 * r["toe"] + r["heel"]), (.0465, .302, r["shank"]), (.100, .323, r["thigh"]))): b.update(m=f * r["M"], I=f * r["M"] * (rg * l) ** 2)
    m0 = newton_euler(hum, F, cop)["knee"]; scaled = g["mom"]["knee"] * r["M"] * G * L
    amp = np.radians(18) * min(1.3, v_star / .424); hipflex = thigh + pitch; sw = (hipflex - hipflex.mean()) / np.ptp(hipflex) * 2
    return dict(kind="walk", speed_m_s=v, v_star=v_star, T=T, phase=np.arange(100) / 100, pitch=pitch, thigh=thigh, hip=hipflex, knee=knee, ankle=ankle,
                root=root, shoulder=half(sw) * amp, elbow=np.radians(25) + .35 * half(sw) * amp + .35 * amp, F=F, cop=cop,
                knee_scaled=scaled, knee_id=scaled + m["knee"] - m0, knee_direct=m["knee"], knee_human_mass=m0, knee_rate=ddt(knee, T, 1, 15), hip_id=m["hip"], ankle_id=m["ankle"])

# ---------------------------------------------------------------- walking, from robots
def walk_robot(speed_m_s=1.0, s=None):
    """A Unitree G1 on its maker's controller, knee angle and estimated knee torque measured on the robot at 0.5, 1.0 and 1.5 m/s
    (analysis/motion/g1_gait.json, traced from arXiv 2602.21666 Fig. 2), scaled to our robot by mass and height like `walk`.
    speed_m_s is the G1's own speed, one of the three measured."""
    r = robot(s); g = json.loads((ROOT / "analysis/motion/g1_gait.json").read_text())["curves"]["g1"][f"{speed_m_s:.1f}"]; k = r["H"] / 1.32      # published: a G1 stands 1.32 m
    def loop(q): y = np.array(g[q]); y = y - (y[-1] - y[0]) * (np.arange(101) / 100 - .5); return y[:100]
    knee, hip, ankle = np.radians(loop("knee_deg")), -np.radians(loop("hip_deg")), -np.radians(loop("ankle_deg")); knee = np.maximum(knee, 0); T = g["stride_s"] * np.sqrt(k); v = speed_m_s * np.sqrt(k)
    root = np.zeros((100, 2)); half = lambda x: np.roll(x, 50); P = [leg_points(r, *map(f, (hip, knee, ankle)), root) for f in (lambda x: x, half)]
    root[:, 1] = -np.min([p[q][:, 1] for p in P for q in ("heel", "toe")], 0); root[:, 0] = v * T * np.arange(100) / 100; sw = (hip - hip.mean()) / np.ptp(hip) * 2; amp = np.radians(12)
    tau = -loop("knee_Nm_kg") * r["M"] * k; z = 0 * hip
    return dict(kind="walk", speed_m_s=v, T=T, phase=np.arange(100) / 100, pitch=z, thigh=hip, hip=hip, knee=knee, ankle=ankle, root=root, shoulder=half(sw) * amp, elbow=np.radians(60) + z, knee_scaled=tau, knee_id=tau, knee_rate=ddt(knee, T, 1, 12))

def walk_crouch(knee_deg=45., speed_m_s=.5, s=None, n=200, duty_share=.6, stride_m=None):
    """The level-hip crouched walk of older humanoids (linear inverted pendulum, flat feet), computed: hips at the height that bends the mid-stance
    knee by knee_deg, feet flat in stance, body weight handed over in double support, pressure point rolling from heel to toe, force through the body's centre."""
    r = robot(s); Lt, Ls = r["thigh"], r["shank"]; hh = r["ankle"] + np.sqrt(Lt**2 + Ls**2 + 2 * Lt * Ls * np.cos(np.radians(knee_deg))); stride = stride_m or .85 * r["leg"]; T = stride / speed_m_s; ph = np.arange(n) / n; d = duty_share
    lift = np.clip((ph - d) / (1 - d), 0, 1); mj = 10 * lift**3 - 15 * lift**4 + 6 * lift**5; span = d * stride                 # hip frame: foot runs back by span in stance
    ax = np.where(ph < d, span / 2 - ph * stride, -span / 2 + span * mj); ay = np.full(n, r["ankle"]) + np.where(ph >= d, .06 * np.sin(np.pi * lift) ** 2, 0); ax = ax + .0
    hip = np.stack([0 * ph, hh + 0 * ph], -1); dx, dy = ax, ay - hh; D = np.minimum(np.hypot(dx, dy), (Lt + Ls) * .9995); knee = np.arccos(np.clip((D**2 - Lt**2 - Ls**2) / (2 * Lt * Ls), -1, 1))
    line = np.arctan2(dx, -dy); thigh = line + np.arcsin(np.clip(Ls * np.sin(knee) / D, -1, 1)); ankle = -(thigh - knee)
    ds = d - .5; w = np.where(ph < ds, ph / ds, np.where(ph < .5, 1., np.where(ph < d, (d - ph) / ds, 0.))); cop = np.stack([ax - .6 * r["heel"] + (.6 * r["heel"] + .6 * r["toe"]) * np.clip(ph / d, 0, 1), 0 * ph], -1)
    Fy = w * r["M"] * G; F = np.stack([Fy * (0 - cop[:, 0]) / (hh + .12), Fy], -1); p, seg = leg_segments(r, thigh, knee, ankle, hip, T, keep=10); m = newton_euler(seg, F, cop); root = hip.copy(); root[:, 0] = speed_m_s * T * ph; z = 0 * ph
    return dict(kind="walk", speed_m_s=speed_m_s, T=T, phase=ph, pitch=z, thigh=thigh, hip=thigh, knee=knee, ankle=ankle, root=root, shoulder=z, elbow=np.radians(60) + z, F=F, cop=cop, knee_scaled=m["knee"], knee_id=m["knee"], knee_rate=ddt(knee, T, 1, 12), hip_height=hh)

# ---------------------------------------------------------------- squat, closed form
SQUAT = dict(shank_lean_level_deg=30.0,   # chosen: how far the shank leans when the thighs are level; the G1's ankle allows 50 deg (same URDF)
             foot_target=.5)              # balance point between heel (0) and toe (1): mid-foot, assumed
def squat_pose(h, payload_kg=0., s=None, shank_lean_level_deg=None):
    """Quasi-static symmetric squat with the hips h metres over the floor and payload_kg pressing on the shoulders. Closed form:
      u = (h - ankle) / (thigh + shank);  A = acos(u);  shank lean a = k A;  thigh back b = acos((h - ankle - shank cos a) / thigh)
      knee in front of ankle  xk = shank sin a;   balance  sum(m x) = (M + P) xf;   trunk lean from that balance
      knee torque of EACH leg  = g/2 [ (M + P)(xk - xf) - 2 m_shank (xk - x_shank) - 2 m_foot (xk - x_foot) ]
    The trunk does not appear in the torque: once the robot is balanced, only how far the knee stands in front of the pressure point counts."""
    r = robot(s); h, P = np.broadcast_arrays(np.asarray(h, float), np.asarray(payload_kg, float)); Lt, Ls = r["thigh"], r["shank"]
    lean = np.radians(shank_lean_level_deg or SQUAT["shank_lean_level_deg"]); k = lean / np.arccos(Ls * np.cos(lean) / (Lt + Ls))
    y = h - r["ankle"]; u = np.clip(y / (Lt + Ls), -1, 1); A = np.arccos(u); a = k * A; b = np.arccos(np.clip((y - Ls * np.cos(a)) / Lt, -1, 1))
    xmid = -r["heel"] + SQUAT["foot_target"] * (r["heel"] + r["toe"]); xf = xmid * (1 - np.exp(-(1 - u) / .05))
    xk = Ls * np.sin(a); xh = xk - Lt * np.sin(b); xs = xk * (1 - MASS["shank"][1]); xt = xk - (1 - MASS["thigh"][1]) * Lt * np.sin(b)
    af = r["arm_fwd"] * np.clip((1 - u) / .15, 0, 1); M = r["M"]
    need = (M + P) * xf - 2 * r["m_foot"] * r["foot_x"] - 2 * r["m_shank"] * xs - 2 * r["m_thigh"] * xt - (r["m_trunk"] + 2 * r["m_arm"] + P) * xh - 2 * r["m_arm"] * af
    sin_t = need / (r["m_trunk"] * r["c_trunk"] + (2 * r["m_arm"] + P) * r["shoulder"]); lean_t = np.arcsin(np.clip(sin_t, -1, 1))
    tau = G / 2 * ((M + P) * (xk - xf) - 2 * r["m_shank"] * (xk - xs) - 2 * r["m_foot"] * (xk - r["foot_x"]))
    return dict(h=h, payload_kg=P, shank=a, thigh_back=b, knee=a + b, trunk=lean_t, xk=xk, xh=xh, xf=xf, arm_x=af, knee_torque=tau,
                hip_torque=((r["m_trunk"] * r["c_trunk"] + (2 * r["m_arm"] + P) * r["shoulder"]) * np.sin(lean_t) + 2 * r["m_arm"] * af) * G / 2,
                balanced=np.abs(sin_t) <= np.sin(np.radians(75)), thigh_level=np.pi / 2 - b)

def level_height(s=None):
    """Hip height with the thighs level."""
    r = robot(s); return float(r["ankle"] + r["shank"] * np.cos(np.radians(SQUAT["shank_lean_level_deg"])))

def squat_cycle(down_s=2., hold_s=0., up_s=2., payload_kg=0., h_low=None, s=None, n=200):
    """Down to h_low (thighs level) and up at a stated tempo, minimum-jerk in hip height. Torque = our planar inverse dynamics of the moving
    robot: static closed form plus the inertia of every segment."""
    r = robot(s); h_low = h_low or level_height(s); h0 = r["leg"] - .004; T = down_s + hold_s + up_s; t = np.arange(n) * T / n
    mj = lambda x: (lambda x: 10 * x**3 - 15 * x**4 + 6 * x**5)(np.clip(x, 0, 1))
    h = h0 - (h0 - h_low) * (mj(t / down_s) - mj((t - down_s - hold_s) / up_s)); p = squat_pose(h, payload_kg, s)
    a, b = p["shank"], p["thigh_back"]; foot = np.zeros(n); thigh = b; knee = a + b    # thigh angle: knee ahead of hip is +b
    hip = np.stack([p["xh"], h], -1); q, seg = leg_segments(r, thigh, knee, a, hip, T, keep=40)
    sh = hip + np.stack([r["shoulder"] * np.sin(p["trunk"]), r["shoulder"] * np.cos(p["trunk"])], -1); tr = hip + (sh - hip) * r["c_trunk"] / r["shoulder"]
    arm = sh + np.stack([p["arm_x"], 0 * h], -1); d2 = lambda x: ddt(x, T, 2, 40)
    bodies = [(r["m_trunk"], tr), (2 * r["m_arm"], arm), (payload_kg, sh)] + [(2 * x["m"], x["c"]) for x in seg]
    Ftot = sum(m * (d2(c) + np.array([0, G])) for m, c in bodies); I_tr = r["m_trunk"] * (.16 * r["H"] / 1.45) ** 2
    Mo = sum(m * (cross(c, d2(c)) + G * c[:, 0]) for m, c in bodies) - I_tr * d2(p["trunk"]) + sum(2 * x["I"] * x["alpha"] for x in seg)
    cop = np.stack([Mo / Ftot[:, 1], 0 * h], -1)            # about the origin on the floor: Mo = x_cop * Fy
    m = newton_euler(seg, Ftot / 2, cop)
    return dict(kind="squat", T=T, t=t, phase=t / T, h=h, pose=p, knee=knee, hip=thigh + p["trunk"], ankle=a, pitch=p["trunk"], knee_id=m["knee"], knee_static=p["knee_torque"],
                knee_rate=ddt(knee, T, 1, 40), root=hip, cop=cop, balanced=bool(np.all((cop[:, 0] > -r["heel"]) & (cop[:, 0] < r["toe"]))))

# ---------------------------------------------------------------- what a fall does that a gait never does
IMPACT = {   # name: (what happens, defaults, kinds)
 "landing":  ("one foot takes the whole robot after a drop, knee bent, controller holding", dict(drop_m=.10, legs=1, knee_deg=35.)),
 "jump":     ("both feet take the robot after a 0.30 m drop", dict(drop_m=.30, legs=2, knee_deg=35.)),
 "stumble":  ("the swinging foot kicks a kerb: the shank stops, the rotor does not", dict(speed_rad_s=8.)),
 "stop":     ("the knee swings into its own end stop", dict(speed_rad_s=8.))}
def _landing(m, mf, L, q0, v, ff, k_gear, cg, Jr, kc, cc, Kp, Kd, pk_m, dt, n):
    out = np.zeros((n, 6)); y, vy, z, vz, f, vf = 2 * L * np.cos(q0 / 2), -v, 0., -v, q0 - ff / k_gear, 0.
    for i in range(n):
        h = min(y - z, 2 * L * .9999); q = 2 * np.arccos(h / (2 * L)); l = L * np.sin(q / 2); w = -(vy - vz) / l; tau = k_gear * (q - f) + cg * (w - vf)
        tm = min(max(ff + Kp * (f - q0) + Kd * vf, -pk_m), pk_m); F = tau / l; N = max(-kc * z - cc * vz, 0.) if z < 0 else 0.
        vy += (F / m - G) * dt; vz += ((N - F) / mf - G) * dt; vf += (tau - tm) / Jr * dt; y += vy * dt; z += vz * dt; f += vf * dt
        out[i] = i * dt, tau, N, q, tm, F
        if q > 2.4: return out[:i + 1]
    return out

def _swing(Is, Jr, w0, tm, ko, co, k_gear, cg, dt, n):
    out = np.zeros((n, 5)); q = 0.; f = tm * Is / (Is + Jr) / k_gear; vq = vf = w0      # the gear starts wound by what the motor is already pushing
    for i in range(n):
        tau = k_gear * (f - q) + cg * (vf - vq); hold = max(ko * q + co * vq, 0.) if q > 0 else 0.
        vq += (tau - hold) / Is * dt; vf += (tm - tau) / Jr * dt; q += vq * dt; f += vf * dt; out[i] = i * dt, tau, hold, q, tm
    return out
try:
    import numba as _nb; _landing, _swing = _nb.njit(cache=True)(_landing), _nb.njit(cache=True)(_swing)
except ImportError: pass

def impact(J_rotor=4.5e-5, ratio=25., case="landing", k_contact=1.0e5, k_gear=6.0e4, k_stop=3.0e3, peak_Nm=140., motor_ff_Nm=None, s=None, zeta=.05, contact_zeta=.2, stop_zeta=.05, hold=True, dt=2e-6, record=False, **kw):
    """Peak torque through the gear when something stops the leg but not the rotor. J_rotor in kg m^2 at the motor (rotor + sun side), ratio N.

    By hand. The rotor weighs Jr = N^2 J at the joint. Whatever stops the leg is a spring k_o (at the joint) and it must stop the foot and shank too,
    inertia I_o at the joint. With the gear much stiffer than k_o, rotor and leg stop together in a quarter period and the gear carries the rotor's part:
        T_peak = T_motor + w Jr sqrt(k_o / (I_o + Jr))                                   (soft stop)
    With an outside stop stiffer than the gear the gear itself is the spring:   T_peak = T_motor + w sqrt(Jr k_gear)      (hard stop, the leg stays put;
    a steel stop that throws the leg back meets the oncoming rotor and gives up to twice the second term)
    A foot landing at speed v: lever l = L sin(knee/2), w = v / l, k_o = k_c l^2, I_o = m_foot l^2, so T_peak = T_motor + v (Jr / l) sqrt(k_c / (m_foot + Jr / l^2)).
    T_motor lies between what holds the body up and the motor's own peak, because a controller that holds the pose hits its limit in the first
    milliseconds: by_hand_Nm gives both ends (low, high).

    By simulation (this function): body, foot, ground spring, gear spring, rotor, and a motor that holds the pose with at most peak_Nm (hold=False: constant torque).
    k_contact 1e5 N/m = a 10 mm rubber sole, assumed, sweep 3e4 to 3e5; k_stop 3e3 N m/rad = rubber end stop, assumed; damping ratios zeta (gear), contact_zeta assumed.
    Returns torque_Nm (peak through the gear at the output), by_hand_Nm, foot_force_N, case, and the time trace when record."""
    what, d = IMPACT[case]; d = {**d, **kw}; r = robot(s); L = r["thigh"]; Jr = J_rotor * ratio**2; cg = 2 * zeta * np.sqrt(k_gear * Jr)
    if case in ("landing", "jump"):
        mf = r["m_foot"] + r["m_shank"] / 2; m = (r["M"] - (2 * mf if d["legs"] == 2 else mf)) / d["legs"]; q0 = float(np.radians(d["knee_deg"])); v = float(np.sqrt(2 * G * d["drop_m"])); l0 = L * np.sin(q0 / 2)
        ff = float(m * G * l0) if motor_ff_Nm is None else float(motor_ff_Nm); cc = 2 * contact_zeta * np.sqrt(k_contact * mf); Kp, Kd = (400., 12.) if hold else (0., 0.)
        a = _landing(m, mf, L, q0, v, ff, k_gear, cg, Jr, k_contact, cc, Kp, Kd, float(peak_Nm), dt, int(.12 / dt)); w0, ko, Io = v / l0, k_contact * l0**2, mf * l0**2; ends = (ff, float(peak_Nm) if hold else ff); knee_F = float(a[:, 5].max())
    else:
        Io = r["I_shank"] + r["m_shank"] * r["c_shank"] ** 2 + r["m_foot"] * (r["shank"] + .03) ** 2; w0 = d["speed_rad_s"]; lever = r["shank"] + .5 * r["ankle"]; ko = k_contact * lever**2 if case == "stumble" else k_stop
        ff = 15. if motor_ff_Nm is None else float(motor_ff_Nm); a = _swing(Io, Jr, w0, ff, ko, 2 * (contact_zeta if case == "stumble" else stop_zeta) * np.sqrt(ko * Io), k_gear, cg, dt, int(.05 / dt)); ends = (ff, ff); knee_F = None
        if case == "stumble": a[:, 2] /= lever
    soft = w0 * Jr * np.sqrt(ko / (Io + Jr)); stiff = w0 * np.sqrt(Jr * k_gear); add = min(soft, stiff); F = float(a[:, 2].max())
    res = dict(torque_Nm=float(np.abs(a[:, 1]).max()), by_hand_Nm=[float(e + add) for e in ends], case=case, what=what, foot_force_N=F if case != "stop" else None, body_weights=F / (r["M"] * G) if case != "stop" else None, hard_stop_Nm=float(ends[1] + stiff), knee_force_N=knee_F, knee_rate_rad_s=float(w0), reflected_inertia_kgm2=float(Jr))
    if record: a = a[::max(1, int(1e-4 / dt))]; res["trace"] = dict(t_s=a[:, 0], torque_Nm=a[:, 1], force=a[:, 2], knee_deg=np.degrees(a[:, 3]) if case in ("landing", "jump") else None, motor_Nm=a[:, 4])
    return res

def duty(kind="walk", **kw):
    """One cycle as thermal.py eats it: period, joint torque, joint speed (flexion +), air speed. kind:
    shift (a hard working minute, see `shift`), walk (people's gait, scaled), bent (a real G1's gait, scaled; the hotter one), crouch (level-hip, computed; hotter still), squat."""
    if kind == "shift": return shift(**kw)
    m = {"walk": walk, "squat": squat_cycle, "bent": walk_robot, "robot": walk_robot, "crouch": walk_crouch}[kind](**kw)
    # acc = knee EXTENSION acceleration: the motor also has to spin its own rotor. The G1's torques were read at its motors, so they hold it already.
    acc = 0 * m["knee_rate"] if kind in ("bent", "robot") else -ddt(m["knee_rate"], m["T"], 1, 40 if kind == "squat" else 10)
    return dict(name=kind, period_s=m["T"], torque_Nm=m["knee_id"], speed_rad_s=m["knee_rate"], acc_rad_s2=acc, v_air=m.get("speed_m_s", 0.))

def shift(gait="bent", payload_kg=20., every_s=60., down_s=2., up_s=2., dt=.02):
    """The hard shift: a robot walks (its own, hotter gait) and once every minute squats to level thighs and up with a load on the shoulders.
    Returns one minute as samples (for thermal.run) and as `parts` = [(share of time, cycle)] (for thermal.fast)."""
    w, q = duty(gait), duty("squat", payload_kg=payload_kg, down_s=down_s, up_s=up_s); n = int(round(every_s / dt)); t = np.arange(n) * dt; nq = int(round(q["period_s"] / dt)); per = lambda c, k, x: np.interp((x / c["period_s"]) % 1, np.arange(len(c[k]) + 1) / len(c[k]), np.append(c[k], c[k][0]))
    a = {k: np.where(t < every_s - nq * dt, per(w, k, t), per(q, k, t - (every_s - nq * dt))) for k in ("torque_Nm", "speed_rad_s", "acc_rad_s2")}
    return dict(name="shift", period_s=every_s, v_air=w["v_air"], parts=[(1 - q["period_s"] / every_s, w), (q["period_s"] / every_s, q)], burst_s=q["period_s"], **a)

# ---------------------------------------------------------------- the page's file
def _track(m, r):
    """One cycle in the body model's joint names and signs (radians). Left side of a walk = right side half a stride later."""
    R = lambda x, d=4: np.round(np.asarray(x, float), d).tolist(); n = len(m["phase"]); half = (lambda x: np.roll(x, n // 2)) if m["kind"] == "walk" else (lambda x: x)
    if m["kind"] == "walk": sh, el, tq, src = m["shoulder"], m["elbow"], m["knee_id"], dict(knee_scaled_r_Nm=R(m["knee_scaled"], 2))
    else:
        up = np.arcsin(np.clip(m["pose"]["arm_x"] / r["arm_fwd"], 0, 1)); sh, el, tq, src = up + m["pitch"], np.radians(10) + 0 * up, m["knee_id"], dict(knee_static_r_Nm=R(m["knee_static"], 2))
    q = {"hip": m["hip"], "knee": m["knee"], "ankle": m["ankle"], "shoulder": sh, "elbow": el, "wrist": 0 * el}
    J = {}
    for k, v in q.items(): J[k + "_r"] = R(v); J[k + "_l"] = R(half(v))
    z = m["root"][:, 0]; pitch = m["pitch"]; J["waist"] = R(0 * pitch); J["neck"] = R(-.6 * pitch)
    w = m["knee_rate"]
    return dict(period_s=round(m["T"], 4), n=n, phase=R(m["phase"]), joints=J, root=dict(y=R(m["root"][:, 1]), z=R(z), pitch=R(pitch)),
                stride_m=round(m["speed_m_s"] * m["T"], 4) if m["kind"] == "walk" else 0,
                knee=dict(torque_r_Nm=R(tq, 2), torque_l_Nm=R(half(tq), 2), speed_r_rad_s=R(w, 3), speed_l_rad_s=R(half(w), 3), power_r_W=R(-tq * w, 2), **src,
                          torque_rms_Nm=round(float(np.sqrt(np.mean(tq**2))), 2), torque_peak_Nm=round(float(np.abs(tq).max()), 2), speed_peak_rad_s=round(float(np.abs(w).max()), 2)))

def export(status, extra=None):
    r = robot(); s = squat_cycle(); w = walk(); lv = level_height()
    d = dict(format="motion/1", status=status, made_by="knee/motion.py", convention="metres, y up, robot faces +z, its left is +x. Radians. hip flexion +, knee flexion +, ankle toes-up +, trunk lean forward +. "
             "Knee torque + = extension. Right heel strike at phase 0. root = midpoint between the hips; root.pitch leans pelvis and trunk together about the hip axis, and hip angles are measured from that leaning pelvis.",
             kinds=dict(walk="measured: mean of 24 people (Fukuchi 2018), scaled to the robot (Froude); arms assumed", walk_robot="measured: a Unitree G1 on its maker's controller at 1.0 m/s (arXiv 2602.21666, traced), scaled", walk_crouch="computed: level-hip walk with 45 deg of knee bend, the way older humanoids walk", squat="computed: knee.motion.squat_cycle", arms="assumed: counter-swing, for looks, not used in any load"),
             robot={k: round(float(r[k]), 4) for k in ("H", "M", "thigh", "shank", "ankle", "shoulder", "heel", "toe", "hip_half", "upper_arm", "forearm", "leg", "m_thigh", "m_shank", "m_foot", "m_trunk", "m_arm")},
             cycles=dict(walk=_track(w, r), walk_robot=_track(walk_robot(1.0), r), walk_crouch=_track(walk_crouch(45.), r), squat=_track(s, r)))
    hs = np.round(np.linspace(.30, r["leg"], 48), 4); ps = [0, 10, 20, 30, 40, 80, 120, 160, 200]
    k = np.radians(SQUAT["shank_lean_level_deg"]) / np.arccos(r["shank"] * np.cos(np.radians(SQUAT["shank_lean_level_deg"])) / (r["thigh"] + r["shank"]))
    d["squat_live"] = dict(kind="computed: knee.motion.squat_pose, closed form", level_hip_height_m=round(lv, 4), consts=dict(M=r["M"], g=G, Lt=r["thigh"], Ls=r["shank"], ha=r["ankle"], k=float(k),
        x_mid=float(-r["heel"] + SQUAT["foot_target"] * (r["heel"] + r["toe"])), ms=r["m_shank"], mf=r["m_foot"], mt=r["m_thigh"], cs=MASS["shank"][1], ct=MASS["thigh"][1], xfoot=r["foot_x"], m_trunk=r["m_trunk"], c_trunk=r["c_trunk"], m_arm=r["m_arm"], shoulder=r["shoulder"], arm_fwd=r["arm_fwd"]),
        js="(h,P,c)=>{const u=Math.min(1,(h-c.ha)/(c.Lt+c.Ls)),a=c.k*Math.acos(u),b=Math.acos(Math.max(-1,Math.min(1,(h-c.ha-c.Ls*Math.cos(a))/c.Lt))),xk=c.Ls*Math.sin(a),sb=Math.sin(b),xh=xk-c.Lt*sb,xs=xk*(1-c.cs),xt=xk-(1-c.ct)*c.Lt*sb,"
           "xf=c.x_mid*(1-Math.exp(-(1-u)/.05)),af=c.arm_fwd*Math.min(1,Math.max(0,(1-u)/.15)),W=c.M+P,"
           "s=(W*xf-2*c.mf*c.xfoot-2*c.ms*xs-2*c.mt*xt-(c.m_trunk+2*c.m_arm+P)*xh-2*c.m_arm*af)/(c.m_trunk*c.c_trunk+(2*c.m_arm+P)*c.shoulder),"
           "T=c.g/2*(W*(xk-xf)-2*c.ms*(xk-xs)-2*c.mf*(xk-c.xfoot));return{torque:T,knee:a+b,ankle:a,trunk:Math.asin(Math.max(-1,Math.min(1,s))),hip:b+Math.asin(Math.max(-1,Math.min(1,s))),pitch:Math.asin(Math.max(-1,Math.min(1,s))),rootZ:xh,shoulder:Math.asin(af/c.arm_fwd)+Math.asin(Math.max(-1,Math.min(1,s)))}}",
        note="h = hip height over the floor (m), P = kilograms pressing on the shoulders (N / 9.81). Torque is per knee, both feet down.",
        table=dict(h_m=hs.tolist(), payload_kg=ps, torque_Nm=[[round(float(x), 2) for x in squat_pose(hs, P)["knee_torque"]] for P in ps]))
    d.update(extra or {}); f = ROOT / "page/data/motion.json"; f.parent.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(d, separators=(",", ":"))); return d

if __name__ == "__main__":
    d = export("rough"); print({k: {q: v for q, v in c["knee"].items() if not isinstance(v, list)} | dict(T=c["period_s"]) for k, c in d["cycles"].items()})
