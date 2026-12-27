#!/usr/bin/env python3
"""Stand dead still and one motor phase makes two thirds of the copper heat; rock the knee a little and the three share it. How little, how
slowly, and what does the rocking cost? Simulated on the full network with the three phases apart (knee.thermal.rock), for design/knee.json.

By hand: phase heat goes with cos^2 of the electrical angle (knee angle x ratio x pole pairs). Rocking by +-a (electrical radians) about any
angle leaves the mean shares 1/3 (1 + J0(2a) cos 2(centre)). J0 is zero at 2.405, so +-1.2024 electrical radians make the shares exactly even
wherever the knee stands. Next zeros: 2.760, 4.327.
Writes rocking.json and rocking.csv.     run: python3 analysis/thermal/rocking.py     about 5 minutes"""
import json, math, pathlib, subprocess, sys, time
import numpy as np
from scipy.special import j0, jn_zeros
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); OUT = ROOT / "analysis/thermal"
from knee import motion, thermal as t
d = t.load(); c = t.columns([d]); W = t.run(c, motion.duty("bent"), 25., 2., dt=4., record=10)["end"]; K = float(c["ratio"][0] * c["poles"][0] / 2); peak = motion.spec()["peak_torque_Nm"]; t0 = time.time(); a0 = float(np.degrees(jn_zeros(0, 1)[0] / 2 / K))
R = lambda x, n=2: round(float(x), n) if math.isfinite(x) else None
worst = lambda **k: min((t.rock(c, peak, start=W, centre_e=x, **k) for x in (0., math.pi / 2)), key=lambda r: r["s"])      # the two angles where some phase is worst off
still, even = t.rock(c, peak, 0., 0., W)["s"], t.rock(c, peak, 0., 0., W, share=(1 / 3,) * 3)["s"]; print("still", still, "even", even, "smallest even swing +-%.3f deg" % a0)
rows = []
a1 = float(np.degrees(jn_zeros(0, 2)[1] / 2 / K))      # the second zero: same even heat, but the bearing rollers travel far enough to keep their grease (analysis/history/stand-still.md)
for A in (round(a0, 4), round(a1, 4), .5, 1., 2.):
    for hz in (.5, 1., 2., 5.):
        r = worst(swing_deg=A, hz=hz); rows.append(dict(swing_deg=A, hz=hz, seconds=R(r["s"]), longest_share=R(max(r["shares"]), 3), peak_torque_Nm=R(r["peak_torque_Nm"], 1), over_the_peak=r["peak_torque_Nm"] > 1.05 * peak)); print(rows[-1], round(time.time() - t0), flush=True)
slow = []
for hz in (.02, .05, .1, .2, .5): r = worst(swing_deg=a0, hz=hz, inertia_kgm2=0., dt=.02); slow.append(dict(rock_hz=hz, seconds=R(r["s"]))); print(slow[-1], flush=True)
creep = []
for v in (.02, .05, .1, .2, .5, 1.): r = worst(swing_deg=1., hz=v / 4, wave="creep", inertia_kgm2=0., dt=.02); creep.append(dict(knee_deg_per_s=v, seconds=R(r["s"]))); print(creep[-1], flush=True)
other = []
for x in (60, 80, 100, 120, 160): s_, e_ = t.rock(c, x, 0., 0., W, t_max=2000., dt=.02 if x > 90 else .2)["s"], t.rock(c, x, a0, 1., W, t_max=2000., dt=.02 if x > 90 else .2)["s"]; other.append(dict(torque_Nm=x, still_s=R(s_), rocking_s=R(e_))); print(other[-1], flush=True)

# ---- the page's form: one mean winding, one housing, and how far each phase stands off the mean
f = t.fast(c, motion.duty("bent")); p = {k: float(np.ravel(f[k])[0]) for k in ("loss_per_Nm2", "tau_sat", "sat_n", "R_wh", "R_ha_still", "C_w", "C_h", "beta", "P_board", "R_wh_still", "beta_still", "C_d")}; p["elec_per_knee"] = K
JS = """(p,tau,e0,e1,s,dt,Ta)=>{const a=Math.abs(tau),k=1+Math.pow(a/p.tau_sat,p.sat_n),b=1-0.0011*(s.Th-20),P0=p.loss_per_Nm2*a*a*k*k/(b*b),D=e1-e0,q=Math.abs(D)<1e-6?1:Math.sin(D)/D,m=e0+e1,Rd=p.R_wh_still-p.R_wh,x=Math.exp(-dt/(p.C_d*Rd)),kap=(p.beta_still-p.beta)/Rd;
let P=0;const h=[0,0,0];for(let i=0;i<3;i++){h[i]=P0/3*(1+q*Math.cos(m-i*4.18879))*(1+0.00393*(s.Tw+s.d[i]-20));P+=h[i]}
const y=Math.exp(-dt/(p.R_wh*p.C_w)),T=s.Th+p.R_wh*P,n=T+(s.Tw-T)*y,g=P*dt-p.C_w*(n-s.Tw);s.Tw=n;s.Th+=(g+(p.P_board-(s.Th-Ta)/p.R_ha_still)*dt)/p.C_h;
let hot=-1e9;for(let i=0;i<3;i++){const z=3*Rd*(h[i]-P/3);s.d[i]=z+(s.d[i]-z)*x;s.share[i]=h[i]/P;hot=Math.max(hot,s.Tw+s.d[i]*(1+kap)+p.beta/p.R_wh*(s.Tw-s.Th))}s.hot=hot;return s}"""
start = dict(Tw=float(f["T_walk_cu_C"][0]), Th=float(f["T_walk_house_C"][0]))
def page(tau, A, hz, e=0.):
    code = f"const F={JS};const p={json.dumps(p)};const s={{Tw:{start['Tw']},Th:{start['Th']},d:[0,0,0],share:[0,0,0],hot:0}};const E=t=>{e}+{math.radians(A) * K}*Math.sin({2 * math.pi * hz}*t);let t=0;const dt=1/60;while(t<2000){{F(p,{tau},E(t),E(t+dt),s,dt,25);t+=dt;if(s.hot>=140)break}}console.log(t)"
    return float(subprocess.run(["node", "-e", code], capture_output=True, text=True, check=True).stdout)
check = [dict(torque_Nm=x, swing_deg=A, hz=hz, page_s=R(page(x, A, hz)), full_s=R(t.rock(c, x, A, hz, W, inertia_kgm2=0., t_max=2000., dt=.01 if x > 90 else .1)["s"])) for x, A, hz in ((peak, 0., 0.), (peak, round(a0, 4), 1.), (peak, .1, 1.), (peak, .5, 1.), (peak, round(a0, 4), .05), (100, 0., 0.), (100, round(a0, 4), 1.), (80, 0., 0.), (80, round(a0, 4), 1.), (160, 0., 0.), (160, round(a0, 4), 1.))]
for r in check: r["error_percent"] = R(100 * (r["page_s"] / r["full_s"] - 1), 1); print(r)
res = dict(kind="computed: analysis/thermal/rocking.py, knee.thermal.rock", design=f"{d.get('name')} v{d.get('version', 0)}", definition=f"{peak} N·m from the temperature two hours of the G1's own walk leave ({R(max(W[0], W[2]), 1)} C), until the hottest copper reaches 140 C", dead_still_s=R(still), even_s=R(even), electrical_turn_deg_of_knee=R(360 / K, 3), smallest_even_swing_deg=R(a0, 3), second_even_swing_deg=R(a1, 3), recommended="the second even swing at about 1 Hz: the first one rolls the output bearing only 1.3 to 2.2 contact widths, the second 2.9 to 5.0 (analysis/history/stand_still.py)", source_before_us="one phase heating harder at standstill was written down by 1994 (JP H07-336807 A) and creeping one way to share it is published; rocking about a held point: not on file (analysis/history/stand-still.md)", at_dead_still_other_angles={f"{x} electrical degrees": R(t.rock(c, peak, 0., 0., W, centre_e=math.radians(x))["s"]) for x in (0, 15, 30)},
    body_inertia="torque / g x 0.13 m at the knee, 1.86 kg m2 at the peak; 0.13 m assumed from the level squat", rocking=rows, slowest_rocking=slow, one_way_creep=creep, other_torques=other, page_js=JS, page_js_use="F(p, torque, electrical angle at the start and end of the frame, state, dt, air C); electrical angle = knee angle in radians x p.elec_per_knee; state starts as {Tw, Th, d:[0,0,0], share:[0,0,0]}; share is the heat share of each phase", page_params=p, page_check=check)
(OUT / "rocking.json").write_text(json.dumps(res, indent=1)); (OUT / "rocking.csv").write_text("swing_deg,hz,seconds,longest_share,peak_torque_Nm\n" + "\n".join(f"{r['swing_deg']},{r['hz']},{r['seconds']},{r['longest_share']},{r['peak_torque_Nm']}" for r in rows) + "\n"); print("written", round(time.time() - t0))
