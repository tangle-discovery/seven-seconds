"""Shared parts of the second code: motor JSON, winding, materials, cross-section regions.
Written from the motor JSON alone. The first team's solver was never opened."""
import json, math, os
import numpy as np
from scipy.interpolate import PchipInterpolator

MU0 = 4e-7*math.pi
RHO_CU20, ALPHA_CU = 1.724e-8, 0.00393      # annealed copper, IACS
LINER = 0.25e-3                             # m, clearance between stack end and end turn (assumed)

# NO20-1200, 50 Hz typical polarisation J (T) against peak H (A/m): Cogent/Tata Steel Hi-Lite sheet, 2015 (see README)
NO20_J = np.array([0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8])
NO20_H = np.array([0,24,30,37,42,48,52,58,67,78,95,122,172,292,694,2050,4350,7480,12100.])
# FEMM 4.2 matlib.dat (B in T, H in A/m)
S1018_B = np.array([0,.2503,.925,1.25,1.39,1.525,1.71,1.87,1.955,2.02,2.11,2.225,2.43])
S1018_H = np.array([0,238.7325,795.775,1591.55,2387.325,3978.875,7957.75,15915.5,23873.25,39788.75,79577.5,159155,318310.])
S416_B = np.array([0,.2004,.4256,.761,1.097,1.233,1.335,1.46,1.59,1.69,1.724232,1.74])
S416_H = np.array([0,318.31,477.465,795.775,1591.55,2387.325,3978.875,7957.75,15915.5,31831,44456.28,55704.25])
# Arnold N48SH, rev 020821: nominal Br, HcB, minimum HcJ, reversible coefficients
MAG = dict(Br20=1.39, HcB=1039e3, HcJ=1512e3, aBr=-0.0012, aHcJ=-0.0057)

def bh(name, kf=1.0):
    """Monotone (B, H) table reaching 4 T. Lamination stacking kf mixes steel and air in parallel."""
    if name == 'NO20':
        a = .1/(1/7480-1/12100); Js = 1.8+a/12100
        if os.environ.get('NO20_JS'): Js = float(os.environ['NO20_JS']); a = (Js-1.8)*12100     # to test how much the extension matters
        # J = Js - a/H through the last two points
        H = np.concatenate([NO20_H, np.geomspace(12100, 4e6, 60)[1:]])
        J = np.concatenate([NO20_J, Js-a/H[len(NO20_H):]]); B = J+MU0*H
    else:
        B, H = (S1018_B, S1018_H) if name == '1018' else (S416_B, S416_H)
        J1 = B[-1]-MU0*H[-1]; Hx = np.geomspace(H[-1], 4e6, 40)[1:]   # J constant past the last point
        B, H = np.concatenate([B, J1+MU0*Hx]), np.concatenate([H, Hx])
    return kf*B+(1-kf)*MU0*H, H

def bh_fine(name, kf=1.0, n=700):
    B, H = bh(name, kf); f = PchipInterpolator(B, H)
    b = np.concatenate([np.linspace(0, 2.2, n), np.linspace(2.2, 4.5, 150)[1:]]); h = f(b); return b, h

def magnet(T):
    Br = MAG['Br20']*(1+MAG['aBr']*(T-20)); HcJ = MAG['HcJ']*(1+MAG['aHcJ']*(T-20))
    mur = MAG['Br20']/(MU0*MAG['HcB']); Hk = .9*HcJ      # 0.9 HcJ is where Arnold's own plotted curves have lost 2 % of J (see README)
    return dict(Br=Br, mur=mur, HcJ=HcJ, Hk=Hk, Bknee=Br-MU0*mur*Hk)

class Motor:
    def __init__(s, path):
        d = json.load(open(path)) if isinstance(path, str) else path
        m = d.get('motor', d); s.d = m
        s.Q, s.P = int(m['slots']), int(m['poles']); s.p = s.P//2
        mm = lambda k: m[k]*1e-3
        s.inr = m.get('type', 'in').lower().startswith('in'); s.sg = 1 if s.inr else -1
        s.Rsg = mm('stator_id_mm')/2 if s.inr else mm('stator_od_mm')/2     # stator face at the gap
        s.Rsb = mm('stator_od_mm')/2 if s.inr else mm('stator_id_mm')/2     # stator back
        g = mm('gap_mm'); s.Rm = s.Rsg-s.sg*g                               # magnet face
        rgiven = mm('rotor_od_mm')/2 if s.inr else mm('rotor_id_mm')/2
        assert abs(rgiven-s.Rm) < 2e-5, f'gap_mm does not match the diameters: {rgiven} {s.Rm}'
        s.Rmb = s.Rm-s.sg*mm('magnet_t_mm')
        s.Rrb = mm('rotor_id_mm')/2 if s.inr else mm('rotor_od_mm')/2       # back of rotor iron
        s.Rt, s.Ry = s.Rsg+s.sg*mm('tip_h_mm'), s.Rsb-s.sg*mm('yoke_t_mm')
        s.arc, s.w, s.bo = m['magnet_arc'], mm('tooth_w_mm'), mm('slot_open_mm')
        s.L, s.fill, s.N = mm('stack_mm'), m['fill'], m['turns_per_coil']
        s.pp = m.get('parallel_paths', 1); s.kf = m.get('stacking', .97)
        s.steel = m.get('back_iron', '1018'); s.taus, s.taup = 2*math.pi/s.Q, 2*math.pi/s.P
        s.winding()
        n = math.gcd(s.Q, s.P); ok = lambda n: s.Q % n == 0 and all(
            s.phase[(k+s.Q//n) % s.Q] == s.phase[k] and
            s.sign[(k+s.Q//n) % s.Q] == s.sign[k]*(-1)**(s.P//n) for k in range(s.Q))
        while n > 1 and not ok(n): n = max(i for i in range(1, n) if n % i == 0)
        s.nsec = n; s.Ns = s.Q//n; s.anti = (s.P//n) % 2 == 1; s.Th = 2*math.pi/n
        # slot polygon area (one whole slot, between tip and yoke), exact in polar terms
        r = np.linspace(min(s.Rt, s.Ry), max(s.Rt, s.Ry), 4001)
        s.Aslot = np.trapezoid(r*(s.taus-2*np.arcsin(s.w/2/r)), r)
        rm = (s.Rt+s.Ry)/2; s.bcoil = rm*math.sin(s.taus/2)-s.w/2
        s.mlt = 2*s.L+4*LINER+2*s.w+math.pi*s.bcoil     # two sides, two straight ends, four quarter turns at half the coil width
        s.Acond = s.fill*s.Aslot/2/s.N*1.0
        nser = s.Q/3/s.pp
        s.R20 = RHO_CU20*nser*s.N*s.mlt/s.Acond/s.pp
    def winding(s):
        """Star of slots for one coil per tooth: phase and sense from the coil's electrical angle."""
        s.alpha = (np.arange(s.Q)+.5)*s.taus; s.phase, s.sign = [], []
        for k in range(s.Q):
            a = (k*s.p*360/s.Q) % 360; z = int(((a+30+1e-6) % 360)//60)
            s.phase.append([0, 2, 1, 0, 2, 1][z]); s.sign.append([1, -1, 1, -1, 1, -1][z])
        c = [sum(s.sign[k]*np.exp(1j*s.p*s.alpha[k]) for k in range(s.Q) if s.phase[k] == f) for f in range(3)]
        assert max(abs(abs(x)-abs(c[0])) for x in c) < 1e-6*s.Q, 'unbalanced winding for this slot and pole count'
        s.phi = np.array([np.angle(x) for x in c]); s.kd = abs(c[0])/(s.Q/3)
        s.kw = s.kd*math.sin(s.p*s.taus/2)
        d = (s.phi[1]-s.phi[0]) % (2*math.pi); s.seq = 1 if abs(d-2*math.pi/3) < .01 else -1
    def currents(s, idq, th):   # th is the mechanical angle of the centre of pole 0
        e = s.p*th-s.phi; return idq[0]*np.cos(e)-idq[1]*np.sin(e)
    def dq(s, lam, th):
        e = s.p*th-s.phi; return 2/3*np.sum(lam*np.cos(e)), -2/3*np.sum(lam*np.sin(e))
    def peak_current(s, J_slot):  # phase amplitude for a peak ampere-turn density over the whole slot area, A/mm2
        return J_slot*1e6*s.Aslot/(2*s.N)*s.pp

def dump(o, path):
    """JSON with six significant figures and number lists kept on one line."""
    def r(x):
        if isinstance(x, dict): return {k: r(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)): return [r(v) for v in x]
        if isinstance(x, (float, np.floating)): return float(f'{x:.6g}')
        return int(x) if isinstance(x, np.integer) else x
    import re
    t = json.dumps(r(o), indent=1); t = re.sub(r'\[[^\[\]{}]*\]', lambda q: ' '.join(q[0].split()), t); open(path, 'w').write(t+'\n')
