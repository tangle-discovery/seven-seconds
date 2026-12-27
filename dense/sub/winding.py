"""The winding: 24 hand laid tooth coils of three wires in hand, their links, joints, star points and leads, lacing, papers, bead thermistors and resin.

How a coil is made here: 42 round wires are packed on each flank of a tooth as discs under a light pull, then the end turns are pulled tight over the end cap
as strings of beads that may not enter each other, the cap, the neighbour's half of the slot or the housing. So rows, crossings and the small faults come from the laying, not from a pattern."""
import hashlib, pathlib, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from kit import *

m_ = L.m; TP = 2 * pi / L.Q; HP = TP / 2; TAN = math.tan(HP)
NW, NT = int(m_["strands"]), int(m_["turns"])
_room = (L.cx2 - L.cx1 + .2) * (L.cy1 + L.cy2 - 2 * L.cy0) / 2                # section of one coil side
D = m_["strand_mm"] + .039  # wire over its enamel, grade 2
if NW * NT * .866 * (D + .008)**2 > .85 * _room: D = m_["strand_mm"] + .021  # a full slot takes the thinner enamel, grade 1
TIGHT = NW * NT * .866 * (D + .008)**2 > .78 * _room
RW = D / 2; PITCH = D + .008; LAY = PITCH * .867      # side by side with a hair of varnish; the next layer sinks into the grooves of the last
NS, NF = 8, 16              # sides of a wire that lies deep, and of one that shows
RMAX = L.coil_r_max - 0.01; GAP = .062 if TIGHT else L.c["coil_split"]        # each coil to the middle of its slot
XIN = L.cx1 + RW            # innermost wire
XOUT = min(L.cx2 - RW + .22, sqrt(RMAX**2 - (L.cy0 + D)**2) - RW)             # outermost wire of the first layer
NP = int((XOUT - XIN) / PITCH - .3) + 1; NL = -(-NW * NT // NP)               # places in a layer, layers
Z0, Z1 = L.z_st0, L.z_st1
CAP = L.c["coil_base"]      # end cap under the wires
HEND = L.he - .02 - RW; HREAR = min(L.he - .06, CAP + NL * D - .04) - RW      # highest wire centre over the iron, front and rear: the links lie on the rear
CACHE = OUT / "_winding"
RL = .855 * L.R             # radius of the leads, 34.2
HARNESS = (L.Q, L.P, NW) == (24, 28, 3) and L.r_sp_i + 1.25 - L.coil_r_max > 1.3 and L.cx2 - L.cx1 > 5.0 and Z0 - L.z_bh1 > 3.9     # the lanes of the links are laid out for this winding


# ------------------------------------------------------------ one coil in its tooth's frame: x outward, y along the turn, z the axis
def place(t, j):
    """layer and place (0 at the yoke) of wire j in turn t: out and back, whole turns to a layer where they fit"""
    if NP % NW == 0: k, l = t % (NP // NW), t // (NP // NW); return l, (NW * k + j if l % 2 == 0 else NW * (NP // NW - 1 - k) + j)
    l, k = divmod(NW * t + j, NP); return l, (k if l % 2 == 0 else NP - 1 - k)

S_X, S_H = L.coil_r_max - .195, CAP + RW + .03; S_Y = [L.cy0 + RW - .01 - k * (D + .07) for k in range(NW)]      # where the start wires leave a coil (tooth frame, S_H below the iron)
F_H = .467 * L.he; F_R = XOUT - (sum(place(NT - 1, j)[1] for j in range(NW)) / NW + .25) * PITCH; F_OFF = RW + .085      # where the finish wires leave it: a row along the valley, F_OFF from the slot's middle; with 24 slots on the radius of the leads
F_R = RL if abs(F_R - RL) < .1 else F_R
def tail_xy(j): r = F_R + ((NW - 1) / 2 - j) * (PITCH + .004); a = -HP + F_OFF / F_R; return r * cos(a), r * sin(a)

def pack(P, side_y, it=500, seed=0):
    """42 discs on a flank: pulled to the tooth, pushed apart, kept off liner, yoke, housing and the neighbour's half"""
    P = P.copy(); i, j = np.triu_indices(len(P), 1); home = P.copy(); d0 = D + .006
    for n in range(it):
        pull = .02 * (1 - n / it) if n < it * .8 else 0.; P[:, 1] -= pull; P[:, 0] += .12 * (home[:, 0] - P[:, 0]) * (pull > 0)
        for _ in range(3):
            v = P[i] - P[j]; d = np.linalg.norm(v, axis=1); k = d < d0; w = (v[k] / np.maximum(d[k], 1e-9)[:, None]) * (d0 - d[k])[:, None] * .5; q = np.zeros_like(P); np.add.at(q, i[k], w); np.add.at(q, j[k], -w); P += q * .8
            _walls2(P)
    return P

def _walls2(P):
    P[:, 1] = np.maximum(P[:, 1], L.cy0 + RW); P[:, 0] = np.maximum(P[:, 0], XIN)
    r = np.hypot(P[:, 0], P[:, 1]); k = r > RMAX - RW; P[k] *= ((RMAX - RW) / r[k])[:, None]
    o = P[:, 1] * cos(HP) - P[:, 0] * sin(HP) + GAP + RW; k = o > 0; P[k, 1] -= o[k] * cos(HP); P[k, 0] += o[k] * sin(HP)

def _over(s, y, h, r):
    """point s in 0..1 along a rounded bridge of half width y, height h, corner r, from (+y, 0) to (-y, 0)"""
    a, q, b = h - r, pi / 2 * r, 2 * (y - r); u = s * (2 * a + 2 * q + b)
    if u < a: return y, u
    u -= a
    if u < q: return y - r + r * cos(u / r), a + r * sin(u / r)
    u -= q
    if u < b: return y - r - u, h
    u -= b
    if u < q: return -(y - r) - r * sin(u / r), a + r * cos(u / r)
    return -y, max(0., a - (u - q))

def _bridge(p, q, lp, lq, x_lag=(.12, .88), n=30):
    """first guess of an end turn from slot place p (x, y > 0) to q (x, y < 0), layer lp to lq"""
    out = []
    for s in np.linspace(0, 1, n):
        l = lp + (lq - lp) * s; y = p[1] + (-q[1] - p[1]) * s; h = CAP + RW + l * PITCH; r = min(.55 + .36 * l, h - .02, y - .1); a, z = _over(s, y, h, r)
        e = np.clip((s - x_lag[0]) / (x_lag[1] - x_lag[0]), 0, 1); e = e * e * (3 - 2 * e); out.append((p[0] + (q[0] - p[0]) * e, a, z))
    return np.array(out)

def coil(seed, top=.25, swaps=(), stray=None, over=None, loose=.0):
    """three wire paths (arrays) and where they start and finish. top: how far the last layer runs aslant over the front; stray, over: place where a wire, or a turn, of it lands instead; swaps: (turn, wire, wire) that change places on the front"""
    key = CACHE / (hashlib.md5((repr((seed, top, swaps, stray, over, loose, D, PITCH, LAY, L.he, L.H, L.Q, L.cx1, L.cx2, L.cy0, HEND, HREAR, S_X, S_H, S_Y, F_H, F_R, F_OFF, NW, NT, NP, GAP)) + _src()).encode()).hexdigest()[:16] + ".npz")
    if key.exists(): z = np.load(key); return [(z[f"w{i}"], z[f"f{i}"]) for i in range(NW)]
    g = np.random.default_rng(seed); X0 = XOUT; A_ = np.zeros((NT, NW, 2)); B_ = np.zeros((NT, NW, 2)); ly = np.zeros((NT, NW), int)
    free = NL * NP - NW * NT >= 3; sh_ = min(.5, (XOUT - XIN) / PITCH - (NP - 1))      # room in the last layer; how far a layer can stand off the one below
    row = [NW - 1 if j == 0 else j - 1 for j in range(NW)] if stray is not None and free else list(range(NW))      # a stray wire stays on the side it went to, so it crosses once
    for t in range(NT):
        for j in range(NW):
            l, p = place(t, row[j] if t == NT - 1 else j); ly[t, j] = l; o = sh_ * (l % 2); pb = p + (sh_ if l % 2 == 0 else -sh_) + o if l < NL - 1 or not free else p + top
            A_[t, j] = X0 - (p + o) * PITCH, L.cy0 + RW + l * LAY; B_[t, j] = X0 - pb * PITCH, L.cy0 + RW + l * LAY
    for t, a, b in swaps: B_[t % NT, [a % NW, b % NW]] = B_[t % NT, [b % NW, a % NW]]
    put = lambda t, j, p: B_.__setitem__((t, j), (X0 - p * PITCH, L.cy0 + RW + (NL - 1) * LAY))
    if stray is not None and free: put(NT - 2, 0, stray)                          # one wire of the last layer runs aslant over the others
    if over is not None and free: [put(NT - 2, j, over + j) for j in range(NW)]    # the last turn but one crosses under the last
    sh = lambda P: pack((P + g.normal(0, .035, P.shape)).reshape(-1, 2), 1).reshape(P.shape)
    A_, B_ = sh(A_), sh(B_)                                          # +y flank, -y flank
    # strings of beads: front end turns, rear end turns, start tails, finish tails
    S, fix, tag = [], [], []
    def add(q, name, f0=1, f1=1): S.append(q); f = np.zeros(len(q), bool); f[:f0] = True; f[len(q) - f1:] = True; fix.append(f); tag.append(name)
    for t in range(NT):
        for j in range(NW):
            add(_bridge(A_[t, j], B_[t, j], ly[t, j], ly[t, j]) * (1, 1, 1), ("F", t, j))
            if t < NT - 1: q = _bridge(A_[t + 1, j], B_[t, j], ly[t + 1, j], ly[t, j])[::-1] * (1, 1, -1); q[:, 2] -= L.H; add(q, ("R", t, j))
    for j in range(NW):                                              # start: over the cap and out at the yoke; finish: down the valley beside the coil, over the leads' radius
        x, y = A_[0, j]; ye = S_Y[j]; q = spline([(S_X, ye, -S_H), (min(x + .55, S_X - .27), ye, -S_H), (x + .12, ye + .55 * (y - ye), -S_H + .035), (x, y, -.36), (x, y, 0)], .22); q[:, 2] -= L.H; add(q, ("S", 0, j), 2, 1)
        x, y = B_[NT - 1, j]; e = tail_xy(row[j]); k = F_H / 1.7; q = spline([(x, -y, 0), (x + .1 * (e[0] - x), -y + .3 * (e[1] + y), -.45 * k), (x + .7 * (e[0] - x), -y + .9 * (e[1] + y), -1.15 * k), (*e, -F_H + .25), (*e, -F_H)], .2); q[:, 2] -= L.H; add(q, ("E", 0, j), 1, 3)
    n = np.array([len(q) for q in S]); st = np.r_[0, np.cumsum(n)]; P = np.vstack(S); fx = np.concatenate(fix); sid = np.repeat(np.arange(len(S)), n); idx = np.arange(len(P)); inner = ~fx
    P[inner] += g.normal(0, .02, (inner.sum(), 3)); lift = np.where(P[:, 2] > -L.H / 2, 1, -1)
    lo = np.concatenate([np.arange(st[a] + 4, st[a + 1] - 4) for a, g_ in enumerate(tag) if g_ in [('F', NT - 1, j) for j in range(1, NW)]]); out_ = np.stack([np.zeros(len(lo)), P[lo, 1] * .3, np.full(len(lo), 1.)], 1)
    IT = 470
    for it in range(IT):
        c = min(1., it / 420); k = .32 * (1 - c) ** 1.2 + (.012 if c < 1 else .003); av = .5 * (P[np.maximum(idx - 1, 0)] + P[np.minimum(idx + 1, len(P) - 1)]); P[inner] += k * (av - P)[inner]
        if loose: P[lo] += .006 * loose * k / .3 * out_
        dd = D + .010 if c > .3 else D * (.8 + .65 * c)
        for _ in range(2 if c < .7 else 3):
            pr = cKDTree(P).query_pairs(dd, output_type="ndarray"); i, j = pr[:, 0], pr[:, 1]; ok = (sid[i] != sid[j]) | (np.abs(i - j) > 4); i, j = i[ok], j[ok]; v = P[i] - P[j]; d = np.linalg.norm(v, axis=1); w = v / np.maximum(d, 1e-6)[:, None] * (dd - d)[:, None] * .5
            q = np.stack([np.bincount(i, w[:, a], len(P)) - np.bincount(j, w[:, a], len(P)) for a in range(3)], 1); cnt = np.bincount(i, minlength=len(P)) + np.bincount(j, minlength=len(P)); q /= np.maximum(1, cnt * .55)[:, None]; P[inner] += q[inner]; _walls3(P, inner)
    out = []; deep = NT - 2 * max(1, NP // NW) + (NT % max(1, NP // NW) and max(1, NP // NW) - NT % max(1, NP // NW)); top_ = NT - (NT % max(1, NP // NW) or NP // NW)      # turns from here on show from outside, at the front and at the rear
    for j in range(NW):
        find = {g_[:2]: s for s, g_ in enumerate(tag) if g_[2] == j}; run, fine = [], []
        def lay_(s, show):
            q = P[st[s]:st[s + 1]]
            if show: q = q.copy(); q[1:-1] = .25 * q[:-2] + .5 * q[1:-1] + .25 * q[2:]; q = _thin(spline(q, .12), .0045)
            else: q = _thin(q, .013)
            if run and np.linalg.norm(run[-1][-1] - q[0]) < .02: q = q[1:]
            run.append(q); fine.append(np.full(len(q), show))
        lay_(find[("S", 0)], True)
        for t in range(NT): lay_(find[("F", t)], t >= deep); lay_(find[("R", t)] if t < NT - 1 else find[("E", 0)], t >= top_)      # at the rear the links lie over most of it
        q = np.vstack(run); q[:, 2] += Z1; out.append((q, np.concatenate(fine)))
    CACHE.mkdir(parents=True, exist_ok=True); np.savez(key, **{f"w{i}": q for i, (q, f) in enumerate(out)}, **{f"f{i}": f for i, (q, f) in enumerate(out)}); return out

def _walls3(P, inner):
    Q = P[inner]; Q[:, 0] = np.where((Q[:, 0] < XIN), XIN, Q[:, 0]); r = np.hypot(Q[:, 0], Q[:, 1]); k = (r > RMAX - RW) & (Q[:, 2] > -L.H - .55); k |= (r > RMAX - RW) & (Q[:, 2] < -L.H - 1.0); Q[k, :2] *= ((RMAX - RW) / r[k])[:, None]
    s = np.sign(Q[:, 1]); o = np.abs(Q[:, 1]) * cos(HP) - Q[:, 0] * sin(HP) + .06 + RW; k = o > 0; Q[k, 1] -= (s * o * cos(HP))[k]
    h = np.where(Q[:, 2] > -L.H / 2, Q[:, 2], -L.H - Q[:, 2]); sg = np.where(Q[:, 2] > -L.H / 2, 1, -1); h = np.where(Q[:, 2] > -L.H / 2, np.minimum(h, HEND), np.where(np.abs(Q[:, 1]) < .72 * L.cy2, np.minimum(h, HREAR), h))
    rc = .33; a = np.abs(Q[:, 1]) - (L.cy0 - rc); b = h - (CAP - rc); out = np.hypot(np.maximum(a, 0), np.maximum(b, 0)) + np.minimum(np.maximum(a, b), 0) - rc; k = out < RW            # rounded cap
    ga = np.where(b > 0, np.where(a > 0, a, 0), np.where(a > b, 1, 0)); gb = np.where(b > 0, b, np.where(a > b, 0, 1.)); gn = np.maximum(np.hypot(ga, gb), 1e-9); dl = RW - out
    Q[k, 1] += (np.where(s == 0, 1, s) * ga / gn * dl)[k]; h = np.where(k, h + gb / gn * dl, h); Q[:, 2] = np.where(sg > 0, h, -L.H - h); P[inner] = Q

def _kept(P, tol):
    """numbers of the points a line needs so that no other lies further than tol from it"""
    keep = np.zeros(len(P), bool); keep[[0, -1]] = True; st = [(0, len(P) - 1)]
    while st:
        a, b = st.pop()
        if b - a < 2: continue
        d = P[b] - P[a]; q = P[a + 1:b] - P[a]; t = np.clip(q @ d / max(1e-12, d @ d), 0, 1); e = np.linalg.norm(q - t[:, None] * d, axis=1); i = int(e.argmax())
        if e[i] > tol or b - a > 60 and np.linalg.norm(d) < 3: keep[a + 1 + i] = True; st += [(a, a + 1 + i), (a + 1 + i, b)]
    return np.flatnonzero(keep)
def _thin(P, tol):
    """drop points that a straight piece replaces within tol"""
    P = P[np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > .02]]; return P[_kept(P, tol)]

def _src():
    import inspect; return "".join(inspect.getsource(f) for f in (place, tail_xy, pack, _walls2, _over, _bridge, coil, _walls3, _kept, _thin))

def lighter(W, show=.007, deep=.016):
    """a coil's paths with the points left out that a straight piece replaces: closely where the wire shows, loosely where it lies deep"""
    out = []
    for P, f in W:
        b = np.r_[0, np.flatnonzero(np.diff(f.astype(int))) + 1, len(P)]; k = np.concatenate([a + _kept(P[a:c], show if f[a] else deep) for a, c in zip(b, b[1:])]); out.append((P[k], f[k]))
    return out

def wire(P, r=RW, n=NS):
    """a round wire along a path; a coil's path comes with a mark for each point: fine where the wire shows, coarse where it lies deep"""
    if not isinstance(P, tuple): return sweep(P, circle(r, n))
    P, fine = P; P, t, U, W = frames(P); N_ = np.where(fine, NF, NS); base = np.r_[0, np.cumsum(N_)]; V = np.vstack([p + r * (np.cos(a)[:, None] * u + np.sin(a)[:, None] * w) for p, u, w, m in zip(P, U, W, N_) for a in [2 * pi * np.arange(m) / m]]); F = []
    for k in range(len(P) - 1):
        a, b, na, nb = base[k], base[k + 1], N_[k], N_[k + 1]
        if na == nb: i = np.arange(na); j = (i + 1) % na; F += [np.stack([a + i, a + j, b + j], 1), np.stack([a + i, b + j, b + i], 1)]
        elif na < nb: i = np.arange(na); j = (i + 1) % na; F += [np.stack([a + i, a + j, b + 2 * i + 1], 1), np.stack([a + i, b + 2 * i + 1, b + 2 * i], 1), np.stack([a + j, b + 2 * j, b + 2 * i + 1], 1)]
        else: i = np.arange(nb); j = (i + 1) % nb; F += [np.stack([a + 2 * i, a + 2 * i + 1, b + i], 1), np.stack([a + 2 * i + 1, a + 2 * j, b + j], 1), np.stack([a + 2 * i + 1, b + j, b + i], 1)]
    q = len(V); V = np.vstack([V, P[0], P[-1]]); i = np.arange(N_[0]); F.append(np.stack([np.full(len(i), q), (i + 1) % len(i), i], 1)); i = np.arange(N_[-1]); F.append(np.stack([np.full(len(i), q + 1), base[-2] + i, base[-2] + (i + 1) % len(i)], 1)); return solid(V, np.vstack(F))
GMM = (.511**2 * 8.96 + (D**2 - .511**2) * 1.35) * pi / 4 / 1000              # grams of a millimetre of wire, copper and enamel apart
def grams(P): P = P[0] if isinstance(P, tuple) else P; return float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum()) * GMM


# ------------------------------------------------------------ links between coils: ribbons of three wires, each with its sleeve. All at the rear, z below the iron.
# lanes: T0 T1 T2 lie flat over the end turns, O stands on edge in the ring outside them, I on edge in the ring inside them. SS (next coil of the same phase) runs over O.
ZB = L.z_bh1; ZS, ZF = Z0 - S_H, Z0 - F_H; ZT = ZB + .5; OFF = deg(F_OFF / F_R); G = D + .006      # G: wire to wire in a ribbon; ZB: face of the bulkhead
RO = L.coil_r_max + .425; LANE = dict(T1=(RL + 1.75, ZT, (1, 0, 0)), T0=(RL, ZT, (1, 0, 0)), T2=(RL - 1.78, ZT, (1, 0, 0)), O=(RO, ZB + .98, (0, 0, 1)), I=(L.rsi + .505, ZB + 1.15, (0, 0, -1)))
WALL = .03                  # polyimide sleeve
def dg(mm, r=RL): return deg(mm / r)
TD = 360 / L.Q
def fv(i): return (i - .5) * TD + OFF                                          # angle at which coil i's finish wires leave

def out_of(i, lane, s):
    """keys (angle, r, z, width direction in r t z, 0 ribbon..1 round bundle) from the finish of coil i into a lane; s = +1 toward growing angle"""
    f = fv(i); r, z, w = LANE[lane]; k = [(f, F_R, ZF, (1, 0, 0), 0), (f, F_R, ZF - .3, (1, 0, 0), 0)]
    if lane[0] == "T": return k + [(f + s * dg(.18), F_R, ZB + 1.15, (1, 0, 0), 0), (f + s * dg(.95), F_R + .05 * (r - F_R), ZB + .64, (1, 0, 0), 0), (f + s * dg(2.6), F_R + .3 * (r - F_R), ZT, (1, 0, 0), 0), (f + s * dg(6.), r - .06 * (r - F_R), ZT, (1, 0, 0), 0), (f + s * dg(8.), r, ZT, (1, 0, 0), 0)]
    e = 1 if lane == "O" else -1; R = lambda d: F_R + e * d; m = (.7, 0, .7 * e)
    return k + [(f, R(.33), ZB + 1.8, m, 0), (f, R(1.0), ZB + 1.7, w, 0), (f, R(2.2), ZB + 1.7, w, 0), (f + s * dg(.25), r - e * .32, ZB + 1.66, w, 0), (f + s * dg(1.3), r, ZB + 1.52, w, 0), (f + s * dg(4.5), r, z + .05, w, 0), (f + s * dg(6.), r, z, w, 0)]

def leg(a, lane, s):
    """keys from a lane down through the bulkhead at lead angle a (degrees); s = side it comes from"""
    r = LANE[lane][0]; d = r - F_R; w = (1, 0, 0)
    return [(a + s * dg(4.6), r, ZT, w, 0), (a + s * dg(2.7), F_R + .55 * d, ZT, w, .0), (a + s * dg(1.0), F_R + .08 * d, ZB + .48, w, .45), (a + s * dg(.13), F_R, ZB + .2, w, .92), (a, F_R, ZB - .12, w, 1), (a, F_R, ZB - 1., w, 1), (a, F_R, L.z_pcb1 + .06, w, 1)]

def leg_round(c):
    """keys for a flat ribbon that comes along lane T1 from the side of growing angle, swings round the lead in the near hole of window c and goes down the far one"""
    w = (1, 0, 0); return [(c + dg(t), F_R + d, z, w, q) for t, d, z, q in ((1.3, 1.62, ZT, 0), (.62, 1.46, ZT, 0), (.08, 1.10, ZT, 0), (-.38, .70, ZT, .15), (-.80, .32, ZB + .44, .5), (-1.15, .04, ZB + .18, .92), (-1.25, 0., ZB - .12, 1), (-1.25, 0., ZB - 1., 1))] + [(c - dg(1.25), F_R, L.z_pcb1 + .06, w, 1)]

def ribbon(keys, step=.3, twist=0.):
    """centre line, width direction, thickness direction, roundness along a list of keys"""
    K = [keys[0]]
    for q in keys[1:]:
        p = K[-1]; n = int(abs(q[0] - p[0]) // 5) + 1; K += [tuple(np.array(x) + (np.array(y) - np.array(x)) * i / n if isinstance(x, tuple) else x + (y - x) * i / n for x, y in zip(p, q)) for i in range(1, n)] + [q]
    C = np.array([(r * cos(rad(t)), r * sin(rad(t)), z) for t, r, z, *_ in K]); P = spline(C, step); n = [max(2, int(np.linalg.norm(b - a) / step) + 1) - 1 for a, b in zip(C, C[1:])]
    u = np.concatenate([i + np.arange(m) / m for i, m in enumerate(n)] + [[len(n)]]); W = np.array([k[3] for k in K], float); i = np.arange(len(K)); w = np.stack([np.interp(u, i, W[:, a]) for a in range(3)], 1); q = np.interp(u, i, [k[4] for k in K]); a = np.arctan2(P[:, 1], P[:, 0]); c, s_ = np.cos(a), np.sin(a)
    w = np.stack([w[:, 0] * c - w[:, 1] * s_, w[:, 0] * s_ + w[:, 1] * c, w[:, 2]], 1); t = np.gradient(P, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; w -= t * (w * t).sum(1)[:, None]; w /= np.linalg.norm(w, axis=1)[:, None]; return P, w, np.cross(t, w), q

def rise(q): return np.sqrt(np.maximum(0, 1 - (1 - q / 2)**2))                 # how far the middle wire stands over the outer two, in wire pitches: 0 flat, .866 round

def strands(R, g=None, wob=.012):
    """the three wires of a ribbon; seed g lets them lie a little unevenly"""
    P, W, N, q = R; out = []; n = len(P); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; ph = g.uniform(0, 6, 6) if g is not None else np.zeros(6); end = np.clip(np.minimum(s, s[-1] - s) / 2, 0, 1)
    for i, k in enumerate((1, 0, -1)):                                # the middle wire climbs over the outer two as they close up under it
        x = k * G * (1 - q / 2); y = rise(q) * G * (2 / 3 if k == 0 else -1 / 3) + (1 - q) * end * wob * np.sin(s * 1.1 + ph[i]); out.append(_thin(P + x[:, None] * W + y[:, None] * N, .008))
    return out

def oval(w, h, n=4):
    """loop of a flat oval w x h; four points an end: the slopes touch the round from outside, so what fits the oval fits this"""
    r = h / 2
    if n == 4: c, t = w / 2 - r, r * .41421; return [(c + t, -r), (w / 2, -t), (w / 2, t), (c + t, r), (-c - t, r), (-w / 2, t), (-w / 2, -t), (-c - t, -r)]
    return [((w / 2 - r) + r * cos(a), r * sin(a)) for a in np.linspace(-pi / 2, pi / 2, n)] + [(-(w / 2 - r) + r * cos(a), r * sin(a)) for a in np.linspace(pi / 2, 1.5 * pi, n)]

def pipe(R, a, b, w0, h0, wall, r0=None, scale=None, puff=0.):
    """hollow sleeve on a ribbon between path parts a and b (mm along it): inside w0 x h0 on the flat part, round with radius r0 on the round part"""
    P, W, N, q = R; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; b = b if b > 0 else s[-1] + b; g = np.unique(np.r_[a, s[(s > a + .05) & (s < b - .05)], b]); f = lambda Q: np.stack([np.interp(g, s, Q[:, i]) for i in range(3)], 1); P, W, N = f(P), f(W), f(N); q = np.interp(g, s, q); k = np.isin(np.arange(len(P)), np.r_[_kept(P + .8 * W, .010), _kept(P - .8 * W, .010), _kept(P + .3 * N, .010)]); k |= np.abs(np.gradient(q)) > .01; P, W, N, q, g = P[k], W[k], N[k], q[k], g[k]
    def loops(d):
        fl = np.array(oval(w0 + 2 * d, h0 + 2 * d, 6 if q.max() > .02 else 4)); m = len(fl); an = np.linspace(-pi / 2, 1.5 * pi, m, endpoint=False) + pi / m; ro = (r0 or .6) + d; rd = np.stack([ro * np.cos(an), ro * np.sin(an)], 1); k = 1 if scale is None else scale((g - g[0]) / (g[-1] - g[0]))
        u = np.stack([q, rise(q) / .8660254], 1)[:, None]; S_ = ((1 - u) * fl + u * rd) * (1 + .16 * q * (1 - q))[:, None, None]; S_ = S_ * np.asarray(k)[..., None, None] if scale is not None else S_; return P[:, None] + S_[:, :, :1] * W[:, None] + S_[:, :, 1:] * N[:, None]
    if wall is None: return loft(loops(0.))
    return loft(np.concatenate([loops(wall), loops(0.)[::-1]]), close=True)

def lash(R, m, turns, w=.34, t=.10):
    """flat cord wound side by side round a ribbon in its sleeve, from path part m on; ends in a cut tail"""
    P, W, N, q = R; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; o = np.array(oval(3 * G + .04 + 2 * WALL + t + .06, D + .04 + 2 * WALL + t + .06, 7)); o = o[np.r_[True, np.linalg.norm(np.diff(o, axis=0), axis=1) > .05]]; k = len(o); n = np.arange(int(turns * k) + 1); g = m + n / k * (w + .02); f = lambda Q: np.stack([np.interp(g, s, Q[:, i]) for i in range(3)], 1); X = f(P) + o[n % k][:, :1] * f(W) + o[n % k][:, 1:] * f(N)
    return flat(X, f(np.gradient(P, axis=0)), w, t)

def length(R): return float(np.linalg.norm(np.diff(R[0], axis=0), axis=1).sum())
def at_angle(R, a):
    """mm along a ribbon where it passes the angle a"""
    t = np.unwrap(np.arctan2(R[0][:, 1], R[0][:, 0])); d = (np.degrees(t) - a + 180) % 360 - 180; i = int(np.abs(d).argmin()); return float(np.linalg.norm(np.diff(R[0][:i + 1], axis=0), axis=1).sum())

# name: phase, path, from, to, lane, side it leaves to, angle of its joint
def runs():
    """every link that is not to the next tooth: (name, kind, keys, joint angle or None)"""
    E = lambda i, lane, s: out_of(i, lane, s); flip = lambda k: k[::-1]; q = []
    q.append(("U", "jump", E(6, "O", -1) + flip(E(0, "O", 1)), 37.5)); q.append(("V", "jump", E(8, "I", -1) + flip(E(2, "I", 1)), 67.5)); q.append(("W", "jump", E(5, "T1", -1) + flip(E(23, "T1", 1)), 22.5))
    q.append(("U", "jump", E(13, "T2", 1) + flip(E(19, "T2", -1)), 232.5)); q.append(("V", "jump", E(15, "O", 1) + flip(E(21, "O", -1)), 262.5)); q.append(("W", "jump", E(10, "I", 1) + flip(E(16, "I", -1)), 187.5))
    e = dg(1.25)
    q.append(("W", "lead", flip(E(11, "T2", -1)) [::-1] + flip(leg(54 + e, "T2", 1))[::-1], 112.5)); q.append(("V", "lead", E(14, "T1", -1) + [(126 + dg(2.9), LANE["T1"][0], ZT, (1, 0, 0), 0)] + leg_round(126), 172.5))
    w = (1, 0, 0); q.append(("U", "lead", E(12, "O", -1) + [(101.5, RO, ZB + .98, (0, 0, 1), 0), (98.8, RO - .19, ZB + 1., (.12, 0, 1), 0), (96.6, RO - .79, ZB + .85, (.7, 0, .7), 0), (94.4, RL + 1.84, ZT + .03, (1, 0, .1), 0)] + leg_round(90), 142.5))
    f = lambda i: out_of(i, "T0", -1)[:2]
    q.append(("V", "lead", f(9) + [(128.2, F_R, ZB + 1.3, w, .0), (128.15, F_R, ZB + .55, w, .7), (126 + e, F_R, ZB + .1, w, 1), (126 + e, F_R, ZB - 1., w, 1), (126 + e, F_R, L.z_pcb1 + .06, w, 1)], None))
    q.append(("W", "lead", f(4) + [(53.1, F_R, ZB + 1.4, w, .0), (52.5, F_R, ZB + .75, w, .6), (54 - e, F_R, ZB + .1, w, 1), (54 - e, F_R, ZB - 1., w, 1), (54 - e, F_R, L.z_pcb1 + .06, w, 1)], None))
    q.append(("U", "lead", out_of(7, "T0", -1)[:3] + [(90 + dg(3.95), F_R, ZB + .66, w, 0), (90 + dg(3.1), F_R, ZT, w, .05), (90 + dg(2.3), F_R, ZB + .46, w, .45), (90 + dg(1.38), F_R, ZB + .2, w, .92), (90 + e, F_R, ZB - .12, w, 1), (90 + e, F_R, ZB - 1., w, 1), (90 + e, F_R, L.z_pcb1 + .06, w, 1)], None))
    # star points: three ribbons side by side over tooth 21 (first paths) and tooth 19 (second paths)
    T = lambda a, l, z=ZT: (a, LANE[l][0], z, w, 0)
    q.append(("U", "star", E(1, "I", -1) + [(327., LANE["I"][0], ZB + 1.15, (0, 0, -1), 0), (324.5, LANE["I"][0] + .1, ZB + 1., (.25, 0, -1), 0), (321.8, RL - 2.6, ZB + .75, (.75, 0, -.6), 0), (319.3, RL - 1.85, ZT, w, 0), T(316.8, "T2")], None))
    q.append(("V", "star", E(3, "T2", -1) + [T(336., "T2"), T(327.5, "T1"), T(316.8, "T1")], None)); q.append(("W", "star", out_of(22, "T0", -1)[:5] + [T(316.8, "T0")], None))
    q.append(("W", "star", E(17, "T1", 1) + [T(283.2, "T1")], None)); q.append(("U", "star", E(18, "I", 1) + [(274.5, LANE["I"][0], ZB + 1.15, (0, 0, -1), 0), (277., LANE["I"][0] + .1, ZB + 1., (.25, 0, -1), 0), (279.4, RL - 2.6, ZB + .75, (.75, 0, -.6), 0), (281.6, RL - 1.85, ZT, w, 0), T(283.2, "T2")], None)); q.append(("V", "star", out_of(20, "T0", -1)[:5] + [T(286.8, "T0")], None))
    out = []
    for n, k, K, j in q:
        c = [K[0]]
        for x in K[1:]:                                              # angles without jumps of a full turn
            t = c[-1][0] + ((x[0] - c[-1][0] + 180) % 360 - 180); c.append((t,) + tuple(x[1:]))
        out.append((n, k, c, j))
    return out

def next_coil(i, r=None):
    """wires from the start of coil i to the start of coil i + 1, on edge in the outer ring over the long links"""
    r = r or RO; out = []; a0, a1 = i * TD, (i + 1) * TD
    for lev in range(NW):
        j, k = lev, NW - 1 - lev; zl = ZS - lev * G; pt = lambda a, x, y, z: tuple(rz(rad(a))[:2, :2] @ (x, y)) + (z,); y0, y1 = S_Y[j], S_Y[k]; m = lambda d, n: ZS - (lev * G) * min(1, d * n)
        p = [pt(a0, S_X, y0, ZS), pt(a0, S_X + .25, y0, ZS - .02 * lev), pt(a0, r - .12, y0 + .16, ZS - .45 * lev * G), pt(a0, r - .02, y0 + .6, zl + .04 * lev)]
        q = [pt(a1, S_X, y1, ZS), pt(a1, S_X + .25, y1, ZS - .02 * lev), pt(a1, r - .12, y1 - .16, ZS - .45 * lev * G), pt(a1, r - .02, y1 - .6, zl + .04 * lev)]
        arc = [(r * cos(rad(a)), r * sin(rad(a)), zl) for a in np.linspace(a0 + dg(3.0, r), a1 - dg(1.04, r), 4)]; out.append(_thin(spline(p + arc + q[::-1], .2), .005))
    return out


VARIANTS = [dict(seed=1), dict(seed=2, top=.45, swaps=((10, 0, 1),), loose=1.), dict(seed=3, over=5.9, swaps=((7, 1, 2),)), dict(seed=4, top=.35, stray=7.1, loose=.6), dict(seed=5, top=.6, swaps=((9, 1, 2), (13, 0, 1)), loose=2.2), dict(seed=6, top=.2, stray=5.9, swaps=((11, 0, 2),))]      # neat; last turn loose; a turn laid across; a wire astray; last turn very loose and crossed; a short stray
def order(n, share=(5, 4, 4, 3, 4, 4)):
    """which shape stands on which tooth: a fixed draw in which no shape has itself or, where it can be helped, its last neighbour beside it"""
    g = np.random.default_rng(11); m = [v for v, k in enumerate(share) for _ in range(-(-k * n // 24))]; best = None
    for _ in range(4000):
        q = list(g.permutation(m)[:n]); bad = sum(3 * (q[i] == q[i - 1]) + (q[i] == q[i - 2]) for i in range(n))
        if best is None or bad < best[0]: best = (bad, q)
        if not bad: break
    return [int(v) for v in best[1]]
ORDER = order(L.Q)


def build(S, L):
    at = [T(a=a) for a in A["slots"]]; g = np.random.default_rng(7); W = [lighter(coil(**kw)) for kw in VARIANTS]; wound = [[wire(P) for P in w] for w in W]; T_ = [union(w) for w in wound]
    for v in range(len(VARIANTS)):
        pl = [at[i] for i in range(L.Q) if ORDER[i] == v]
        for j, P in enumerate(W[v]): S.add(f"coil_wire_{'abcdef'[v]}{j + 1}", wound[v][j], "copper_enamel", pl, mass=grams(P), job=f"one of the {NW} enamelled wires of {m_['strand_mm']} mm in hand of a tooth coil: {NT} turns that turn current into field", explode=B_, layer=1)
    laid = links(S, g); laid and lacing(S, laid, g); resin_and_paper(S, W, T_, g, at); sensors(S, T_, g); skin(S, W, T_, g, at); drips(S, g)

B_ = (0, 0, -1)

def next_links(S, i, r=None):
    r = r or RO; q = next_coil(i, r); [S.add("link_next_wire", wire(p), "copper_enamel", mass=grams(p), job="takes the current on from one coil to the next tooth of the same phase, wound in one go", explode=B_, layer=2) for p in q]
    a0, a1 = i * TD + dg(3.45, r), (i + 1) * TD - dg(1.3, r)
    if (a1 - a0) > dg(.8, r): S.add("link_next_sleeve", pipe(ribbon([(a, r, ZS - (NW - 1) / 2 * G, (0, 0, 1), 0) for a in np.linspace(a0, a1, 4)]), 0, 0, NW * G + .02, D + .02, WALL), "kapton", job="flat polyimide sleeve over the short link", explode=B_, layer=3)
    return q

def lead_end(S, n, a, f0):
    """tinned end of a lead through the board, at point a"""
    r3 = (.51 / 2 / sin(pi / NW) if NW > 1 else 0) * m_["strand_mm"] / .51 + .001; rs = m_["strand_mm"] / 2; t = np.linspace(L.z_pcb1 + .05, L.z_pcb0 - .62, 12)
    ends = [sweep(np.stack([a[0] + r3 * np.cos(f0 + f + .35 * (t[0] - t)), a[1] + r3 * np.sin(f0 + f + .35 * (t[0] - t)), t], 1), circle(rs, 10)) for f in np.array(around(NW)) - pi / 6]
    S.add("lead_end", union(ends + [cyl(.61, L.z_pcb0 - .5, L.z_pcb1 - .02, a[0], a[1], c=.12)]), "copper_tinned", job=f"phase {n}: {NW} wire ends stripped, twisted and tinned into one pin, soldered in the board", explode=B_, layer=2, cut="whole")

def short_leads(S):
    """a winding whose links have no lanes here: the leads from the board to just over the bulkhead"""
    r3 = D / 2 / sin(pi / NW) + .004 if NW > 1 else 0; e = 1.25 / 34
    for n, a in zip("WUV", A["motor_leads"]):
        for k in (-1, 1):
            c = (RL * cos(a + k * e), RL * sin(a + k * e)); z = np.linspace(L.z_pcb1 + .06, ZB + .3, 14); lead_end(S, n, c, a)
            for f in around(NW): p = np.stack([c[0] + r3 * np.cos(f + z * .8), c[1] + r3 * np.sin(f + z * .8), z], 1); S.add("phase_lead_wire", wire(p), "copper_enamel", mass=grams(p), job=f"phase {n}: wire of the lead that comes down to the board", explode=B_, layer=2)
            S.add("lead_sleeve", ring(r3 + RW + .006, min(.64, r3 + RW + .006 + WALL), L.z_pcb1 + .5, ZB + .15, 20).translate([c[0], c[1], 0]), "kapton", job=f"phase {n}: sleeve of the lead where it passes the bulkhead", explode=B_, layer=3)


LASH = {("U", "jump", 83): ((57., 4.3), (12., 3.3)), ("V", "jump", 113): ((94., 3.3), (43., 5.3)), ("W", "jump", 143): ((166., 4.3), (212., 3.3)), ("V", "jump", 218): ((241., 5.3), (283., 4.3)), ("U", "lead", 173): ((163., 3.3), (119., 6.3))}      # angle and turns of the cord round links on edge
def links(S, g):
    """wires, sleeves and joints between the coils, the star points and the leads; returns every wire laid, for the lacing"""
    far = (14, 20); laid = []; ph = CAD.phases(L); first = [i for i in range(L.Q) if ph[i] == ph[(i + 1) % L.Q] and ph[i - 1] != ph[i]]      # first coil of each group of one phase
    for i in first: laid += next_links(S, i, RO + .62 if HARNESS and i in far else RO)      # at two places a long link passes under on its way out, so the short one swings wide
    if not HARNESS:
        short_leads(S); more = sum(ph[i] == ph[(i + 1) % L.Q] for i in range(L.Q)) - len(first)
        print(f"winding: left out {more} links on the finish side, the long links from group to group, the star points, their joints, the ink marks, the lacing and the ties of the hair wires: their lanes are laid out for 24 slots, 28 poles and three wires in hand, and here {L.Q} slots leave {Z0 - ZB - HREAR - RW:.2f} mm between end turns and bulkhead"); return []
    names = dict(jump="link_jump", lead="phase_lead", star="star_tail"); jobs = dict(jump="ties the first pair of coils of a path to its second pair, a third of the way round", lead="brings one parallel path of a phase to the board, down through the bulkhead", star="takes the end of one path to its star point")
    for n, k, K, j in runs():
        R = ribbon(K); ln = length(R); q = strands(R, g); laid += q; [S.add(f"{names[k]}_wire", wire(p), "copper_enamel", mass=grams(p), job=f"phase {n}: {jobs[k]}", explode=B_, layer=2) for p in q]
        w, h = 3 * G + .04, D + .04; e = 2.0 if k == "jump" else .6 if k == "lead" else .4; r0 = .618; cuts = [(2.0, ln - e)]; J = dict(explode=B_, layer=3)
        if k == "lead": lead_end(S, n, R[0][-1], math.atan2(R[1][-1][1], R[1][-1][0]))
        if j is not None:
            m = at_angle(R, j % 360); cuts = [(2.0, m - 3.4), (m + 3.4, ln - e)]; bump = lambda u: 1 - .10 * np.abs(2 * u - 1)**3 * 0
            S.add("joint_braze", pipe(R, m - 1.7, m + 1.7, w - .01, h - .015, .06), "solder", job="silver braze run round the lap of three wires on three", **J); S.add("joint_scorch", [pipe(R, m - 2.7, m - 1.72, w - .015, h - .02, .012), pipe(R, m + 1.72, m + 3.35, w - .015, h - .02, .012)], "resin", job="enamel browned by the heat of the brazing", **J)
            S.add("joint_sleeve", pipe(R, m - 4.3, m + 2.35, w + .13, h + .13, .035), "glass_fibre", job="glass sleeve pushed over the joint and the end of the link's own sleeve", **J)
        for a, b in cuts:
            if b - a > 1: S.add("lead_sleeve" if k == "lead" else "star_sleeve" if k == "star" else "link_sleeve", pipe(R, a, b, w, h, WALL, r0), "glass_fibre" if k == "star" else "kapton", job=f"phase {n}: sleeve that keeps the link off the other phases and off the housing", **J)
        for a, turns in LASH.get((n, k, round(K[0][0]) % 360), ()): S.add("lashing", lash(R, at_angle(R, a), turns), "glass_cord", job=f"phase {n}: turns of glass cord that keep the flat sleeve closed on its three wires", explode=B_, layer=4)
    low = ZT - D / 2 - .02 - WALL                     # marks in ink on the leads and the star points, read from the rear
    for t, a, r, z in (("W2", 74., LANE["T2"][0], low), ("V2", 143., LANE["T1"][0], low), ("N1", 315., RL, ZT - .455), ("N2", 285., RL, ZT - .455)):
        if r: c, e = np.array([cos(rad(a)), sin(rad(a)), 0]), np.array([-sin(rad(a)), cos(rad(a)), 0]); M = np.eye(4); M[:3, 0], M[:3, 1], M[:3, 2] = e, c, (0, 0, -1); M[:3, 3] = r * c + (0, 0, z + .001); S.add("ink_mark", move(text(t, .95, .012), M), "wire_black", job="ink on the sleeve: phase letter and path, or star point and path, so the leads cannot be swapped", explode=B_, layer=5)
    for i, c in enumerate((315., 285.)):                             # star points: nine bare wire ends brazed side by side on a strip of copper
        a0, a1 = rad(c - 2.25), rad(c + 1.85) if i == 0 else rad(c + 1.75); a0 = a0 if i == 0 else rad(c - 1.75); arc = lambda r, z: [(r * cos(a), r * sin(a), z) for a in np.linspace(a0, a1, 5)]
        w9 = [sweep(np.array(arc(LANE[l][0] + k * G, ZT - .02 + .01 * ((3 * n + k) % 3))), circle(.2555, 10)) for n, l in enumerate(("T0", "T1", "T2")) for k in (-1, 0, 1)]; J = dict(explode=B_, layer=4); nm = ("first", "second")[i]
        S.add("star_wire_ends", union(w9), "copper_bare", job=f"nine stripped wire ends of the {nm} paths of U, V and W, side by side", **J)
        S.add("star_strip", sector(RL - 2.7, RL + 2.65, a0 - .004, a1 + .004, ZT - .42, ZT - .285), "copper_bare", job=f"0.13 mm copper strip under the {nm} star point: joins the three phases", **J)
        S.add("star_braze", sector(RL - 2.5, RL + 2.5, a0 + .012, a1 - .012, ZT - .285, ZT - .08) - union(w9), "solder", job="silver braze between the nine ends and the strip", **J)
        t0, t1 = ZT - .455, ZT + .365; b = sector(RL - 2.78, RL + 2.73, a0 - .03, a1 + .03, t0, t1) - sector(RL - 2.75, RL + 2.7, a0 - .1, a1 + .1, t0 + .03, t1 - .03); S.add("star_tape", b, "kapton", job="polyimide tape round the star point, which floats at half the bus voltage", **J)
    return laid


def slot_places(W, side):
    """where the 42 wires stand in the slot at half height, in the tooth's frame"""
    z = (Z0 + Z1) / 2; out = []
    for P, _ in W:
        s = (P[:-1, 2] - z) * (P[1:, 2] - z) < 0; f = ((z - P[:-1, 2]) / np.where(s, P[1:, 2] - P[:-1, 2], 1))[s][:, None]; q = (P[:-1][s] * (1 - f) + P[1:][s] * f)[:, :2]; out.append(q[q[:, 1] * side > 0])
    return np.vstack(out)

PAPER = .10 if TIGHT else .13      # Nomex 410, 4 or 5 mil
def resin_and_paper(S, W, T_, g, at):
    ph = CAD.phases(L); x0, x1 = L.cx1 - .055, L.ryi - m_["slot_liner_mm"] - .025; y0 = L.cy0 - .013; dep = min(1.5, .6 * (L.cy2 - L.cy0) + .2); gap = PAPER / 2 + .002; line = lambda x: x * TAN - gap / cos(HP); job = "filled epoxy between the wires of one coil side: carries their heat to the iron and holds them still"
    arc = [(x1 * cos(a), x1 * sin(a)) for a in np.linspace(math.asin(y0 / x1), HP - gap / x1, 6)]
    for v in range(len(W)):
        pl = [at[i] for i in range(L.Q) if ORDER[i] == v]
        for side in (1, -1):
            cs = poly([(x0, y0)] + arc + [(x0, line(x0))]) - CrossSection.batch_boolean([CrossSection.circle(RW / cos(pi / 8) + .001, 8).translate([x, abs(y)]) for x, y in slot_places(W[v], side)], m3.OpType.Add); b = cs.extrude(Z1 - Z0 - .04).translate([0, 0, Z0 + .02]); b = b if side > 0 else b.mirror([0, 1, 0])
            S.add("slot_resin", b, "resin", pl, job=job, explode=B_, layer=0)
            xs = np.linspace(x0 + .13, x1 - .12, 8); ph_ = g.uniform(0, 6, 3)
            for end, (h0, h1) in ((1, (.2 * L.he, .75)), (-1, (.20, .25))):
                ring_ = []
                for x in xs: top = h0 + .16 * sin(1.3 * x + ph_[0]) + .08 * sin(3.1 * x + ph_[1]) if end > 0 else h0; y = line(x); ring_.append([(x, side * p, (Z1 + q if end > 0 else Z0 - q)) for p, q in [(y - dep, 0.), (y, 0.)] + [(y - d, top + h1 * (d / dep)**2) for d in np.linspace(0, dep, 6)]])
                b = loft(ring_ if side * end < 0 else [r[::-1] for r in ring_]) - T_[v]; b = max((b ^ cyl(x1, Z0 - 3, Z1 + 3, n=256)).decompose(), key=lambda q: q.volume()).simplify(.022)
                S.add("end_fillet_front" if end > 0 else "end_fillet_rear", b, "resin", pl, job="resin drawn up between two end turns and set in a hollow curve", cut="hide" if end > 0 else "yes", explode=(0, 0, end), layer=1)
    S.add("slot_resin", box(x0 + .02, x1 - .03, -gap + .001, gap - .001, Z0 + .02, Z1 + .15 * L.he), "resin", [T(a=(i + .5) * TP) for i in range(L.Q) if ph[i] == ph[(i + 1) % L.Q]], job="the same epoxy in the middle of a slot whose two coils are of one phase and need no paper", explode=B_, layer=0)
    # papers between different phases
    n = 26; pl = [i for i in range(L.Q) if ph[i] != ph[(i + 1) % L.Q]]
    for v in range(3):
        c = g.uniform(-.12, .12, 4); bow = lambda x, z: .02 * sin(1.7 * x + 3 * v); ro = .5; X0, X1, zt, zb = x0 + .08, x1 - .07, Z1 + (.7 + .04 * v) * L.he, Z0 - .26 * L.he
        cs = rect(X1 - X0, zt - zb, ro, 5).translate([(X0 + X1) / 2, 0]); b = cs.extrude(PAPER).translate([0, 0, -PAPER / 2]).refine_to_length(.8)
        def f(q, v=v, c=c, zm=(zt + zb) / 2):
            q = np.asarray(q); z = q[:, 1] + zm; up = np.clip(z - Z1, 0, 9); x = q[:, 0]; return np.stack([x, -q[:, 2] + up**2 * (.016 * np.sin(1.1 * x + 6 * c[0]) + c[1] * .12), z + (z > Z1 + .4 * L.he) * .06 * np.sin(1.9 * x + 9 * c[2])], 1)
        S.add("phase_paper", b.warp_batch(f), "nomex", [T(a=(i + .5) * TP) for i in pl[v::3]], job=f"{PAPER:.2f} mm aramid paper between coils of two phases, from end turn to end turn: 48 V stand on its two sides", explode=(0, 0, 1), layer=1)


HAIR = .10                  # radius of the thermistor's PTFE wire, 0.2 mm outside
TH = 328.                   # angle of the hole, the rim notch and the board's socket for the thermistors
def sensors(S, T_, g):
    """three glass beads in the valleys between two coils of one phase, their six hair wires through bulkhead and rim notch to a plug in the board's 6 way socket"""
    C = lambda t, r, z: (r * cos(rad(t)), r * sin(rad(t)), z); q = np.linspace(-1, 1, 11); bead = rev([(max(.001, .47 * sqrt(max(0, 1 - u * u)) ** .8), .85 * u) for u in q], 16); J = dict(explode=B_, layer=5); ph = CAD.phases(L); lo, mi, hi = ZB + .102, ZB + .3, ZB + .36; a, b = RL + .1, RL - .45
    if HARNESS:                                                      # between the lanes, and flat on the bulkhead where a link crosses
        spec = (("U", 7.4, RO - 1.34, ZB + 2.15, -1, "wire_yellow", [(6.6, RL + .5, ZB + 1.4), (4.6, a + .05, ZB + .52), (0, a, hi), (-8, a, hi), (-14.5, a, ZB + .25), (-17.5, a, lo), (-21, RL + .35, lo), (-24.5, RL + .555, lo)], (1, 0)),
                ("V", 37.25, RL - 2., ZB + 1.9, 1, "wire_blue", [(36.6, RL - .85, ZB + 1.3), (35.7, b - .1, ZB + .45), (34.4, b, lo + .01), (33, b, lo), (31, b, lo), (28.7, b, lo), (24, b, mi), (15, b, hi), (-8, b, hi), (-14.5, b, ZB + .25), (-17.5, b, lo), (-21, RL - .5, lo), (-24.5, RL - .555, lo)], (2, 3)),
                ("W", 337.1, RL - 2., ZB + 1.9, 1, "wire_white", [(-23.4, RL - .6, ZB + 1.25), (-24.1, RL - .25, ZB + .62), (-25.0, RL - .02, ZB + .17), (-25.8, RL, lo)], (4, 5)))
    else:                                                            # over the end turns, from the nearest valley between two coils of each phase
        RM = max(RL, L.cx1 + 3.4); near = lambda i: ((i + .5) * TD - TH) % 360; pick = sorted((min((near(i), i) for i in range(L.Q) if ph[i] == n and ph[(i + 1) % L.Q] == n and near(i) > 7), k, col) for n, (k, col) in enumerate(zip("UVW", ("wire_yellow", "wire_blue", "wire_white"))))
        spec = [(k, (i + .5) * TD, L.cx1 + 1.1, ZB + .62, 1, col, [(TH + d - dg(.25), RM + x - .3, ZB + .42), (TH + d - dg(1.1), RM + x, lo + .1)] + [(TH + d * f, RM + x, lo + .03) for f in (.85, .6, .4) if d * f > dg(7.5)] + [(TH + dg(6.9), RM + x, lo + .03), (TH + dg(6.1), RM + x, lo + .03), (TH + dg(2.8), RL + x, lo + .03)], pair) for ((d, i), k, col), x, pair in zip(pick, (-.555, 0., .555), ((2, 3), (4, 5), (1, 0)))]      # the nearest bead takes the inner lane, so no wire crosses another
    M = T(a=rad(TH))
    HOLE = ((.165, -.286), (.33, 0), (-.165, -.286), (-.33, 0), (-.165, .286), (.165, .286)); IN = (.67, .44, -.67, -.44, -.17, .17); ROW = (4, 3, 5, 2, 0, 1)      # six wires side by side go down the hole as a ring of six: outward and along the rim there; place beside each other before it; place in the plug
    for n, (ph, t, r, z, s, col, way, pair) in enumerate(spec):
        S.add("thermistor_bead", move(bead, on(C(t, r, z), C(t, 1, 0))), "ic_black", job=f"glass bead thermistor, 10 kOhm at 25 C, pushed in between two coils of phase {ph}: says how hot the copper is", cut="whole", **J)
        for k in (0, 1):
            d = .115 * (2 * k - 1); i = pair[s * d > 0]; (hx, hy), xi = HOLE[i], IN[i]; y = (2.5 - ROW[i]) * 1.0; yr = (2.5 - ROW[i]) * .235; sg = 1 if xi > 0 else -1; ZH = lambda x, v, zz: C(TH + dg(v), RL + x, zz)
            up = [C(t + dg(d), r + s * .80, z), C(t + dg(d), r + s * 1.1, z - .12)] + [C(a + dg(d) * max(0, 1 - .5 * m_i), q_ + s * d, zz) for m_i, (a, q_, zz) in enumerate(way)] + [ZH(xi, 1.9, lo + .01), ZH(xi, .7, lo + .01)]
            up += [ZH(sg * .61, -.12, lo), ZH(sg * .42, -.32, ZB - .02)] if i in (0, 2) else [ZH(sg * .43, .22, lo)] if i in (1, 3) else []
            o = L.r_board - 36.6; X1 = 35.45 + o - RL; mix = lambda f: hy * (1 - f) + yr * f
            turn = [(hx, hy, 9.05), (hx + .06, hy, 8.83), (hx + .25, mix(.2), 8.73), (.76 * X1, mix(.9), 8.56)] if hx > 0 else [(hx, hy, 8.85), (hx + .05, hy, 8.61), (hx + .22, mix(.1), 8.51), (.36 * X1, mix(.55), 8.50), (.72 * X1, mix(.95), 8.50)]
            loc = [(hx, hy, ZB - .28), (hx, hy, ZB - .75)] + turn; loc = [(RL + x, v, zz) for x, v, zz in loc]
            loc += [(35.45 + o, yr * .95, 8.50), (35.86 + o, yr, 8.40), (36.05 + o, yr, 7.9), (35.98 + o, yr, 7.0), (35.75 + o, yr, 5.6), (35.2 + o, yr, 4.6), (34.3 + o, yr, 4.14), (32.8 + o, yr, 4.12), (31.0 + o, yr * 1.05, 4.12), (29.9 + o, yr * 1.4, 4.14), (28.6 + o, yr * 2.4, 4.32), (27.75 + o, y * .85, 4.9), (27.65 + o, y * .97, 5.4), (28.1 + o, y, 5.68), (28.8 + o, y, 5.70), (29.6 + o, y, 5.70)]
            S.add("thermistor_wire", tube(up + [tuple((M @ (*q_, 1))[:3]) for q_ in loc], HAIR, 6, .22), col, job=f"0.2 mm PTFE wire of the thermistor in phase {ph}, to the board", explode=B_, layer=5)
    for a, w in ((18., .30), (1., .34), (-11., .28)):               # the four wires that run together are tied
        c = np.array(oval(1.02, .36, 7)); c = c[np.r_[True, np.linalg.norm(np.diff(c, axis=0), axis=1) > .03]]; q = np.array([C(a, RL - .175 + x, ZB + .358 + y) for x, y in c]); HARNESS and S.add("hair_wire_tie", flat(q, C(a + 90, 1, 0), w, .09, True), "glass_cord", job="tie that keeps the thermistor wires together between the links", explode=B_, layer=5)
    for ph, t, r, z, *_ in spec:               # bed of resin that glues each bead to both coils
        i = int(t // TD); W2 = [move(T_[ORDER[k % L.Q]], T(a=A["slots"][k % L.Q])) for k in (i, i + 1)]; b = move(ball(1., 20).scale([.95, .80, .62]).translate([0, 0, .42]), T(*C(t, r, z), rad(t))) - union(W2) - union([move(bead, on(C(t, r, z), C(t, 1, 0)))]); S.add("bead_bed", max(b.decompose(), key=lambda q: q.volume()), "resin", job=f"filled epoxy that ties the bead of phase {ph} to the copper on both sides, so it feels the wire and not the air", cut="yes", explode=B_, layer=4)
    film = ring(L.rsi + .035, L.r_sp_i + .68, ZB, ZB + .025, n=192) - union([box(RL - 1.8, RL + 1.8, -3.3, 3.3, 9, 11, r=.8).transform(polar(0, a)[:3, :4]) for a in A["motor_leads"]] + [cyl(1.15, 9, 11, *C(TH, RL, 0)[:2])] + ([sector(RL - .8, RL + .8, rad(p), rad(q), 9, 11) for p, q in ((-27, -14), (27, 36.5))] if HARNESS else [])); S.add("insulation_film", film, "kapton", job="0.025 mm polyimide film on the bulkhead: second barrier between 48 V links and the housing", explode=B_, layer=7)
    M = M @ T(L.r_board - 36.6)
    body = box(29.05, 33.0, -3.42, 3.42, 4.86, 6.54, c=.1); body = less(body, [box(28.9, 33.2, y - .28, y + .28, 5.38, 6.02) for y in np.arange(6) - 2.5], [box(30.0, 32.4, y - .16, y + .16, 6.3, 6.7) for y in np.arange(6) - 2.5], [box(29.6, 30.4, -4, -3.2, 4, 7), box(29.6, 30.4, 3.2, 4, 4, 7)])
    S.add("thermistor_plug", body, "plastic_white", [M], job="six way plug, 1.0 mm pitch, in the board's low socket: the board comes off without a soldering iron", explode=B_, layer=7)
    con = union([box(30.9, 32.7, -.2, .2, 5.44, 5.575), box(30.9, 32.7, -.2, .2, 5.825, 5.96), box(30.2, 30.64, -.2, .2, 5.44, 5.96), box(30.6, 30.92, -.2, .2, 5.44, 5.575), box(30.6, 30.92, -.2, .2, 5.825, 5.96), ring(HAIR + .003, .215, 0, .95, 14).transform(ry(pi / 2)[:3, :4]).translate([29.3, 0, 5.70])]); S.add("plug_contact", con, "copper_tinned", [M @ T(y=y) for y in np.arange(6) - 2.5], job="crimped spring contact on a thermistor wire", explode=B_, layer=7, cut="whole")
    drop = Manifold.hull_points(np.array([(32.1 + 1.0 * cos(a) * c, 1.15 * sin(a) * c, z) for a in around(16) for c, z in ((1, 4.249), (.93, 4.12), (.6, 4.02), (.2, 3.99))])); wi = [p["body"] for p in S.parts if p["name"] == "thermistor_wire"]; S.add("wire_drop", move(drop, M) - union(wi), "rubber_grey", job="drop of silicone that holds the six hair wires on the back of the socket", explode=B_, layer=7)


def heights(W, x, y, r=RW):
    """height of the topmost wire of a coil over each point of a grid, front end turn"""
    Q = np.vstack([np.vstack([a + (b - a) * np.linspace(0, 1, max(2, int(np.linalg.norm(b - a) / .1)))[:, None] for a, b in zip(P, P[1:]) if max(a[2], b[2]) > Z1 + .3]) for P, _ in W]); g = np.stack(np.meshgrid(x, y, indexing="ij"), -1).reshape(-1, 2); t = cKDTree(Q[:, :2]); h = np.full(len(g), Z1)
    for i, n in enumerate(t.query_ball_point(g, r)):
        if n: q = Q[n]; h[i] = max(Z1, (q[:, 2] + np.sqrt(np.maximum(0, r * r - ((q[:, :2] - g[i])**2).sum(1)))).max())
    return h.reshape(len(x), len(y))

def skin(S, W, T_, g, at):
    """resin that stays in the grooves between the wires of the front end turns: its top hangs hollow between the crests, so the copper stands out"""
    from scipy.ndimage import grey_dilation, grey_erosion, gaussian_filter
    dep = min(1.5, .6 * (L.cy2 - L.cy0) + .2) + (PAPER / 2 + .002) / cos(HP) + .006; st = .2; xa, xb = L.cx1 + .17, L.coil_r_max - .17; yb = xb * TAN - dep + .2; x = np.arange(xa, xb, st); y = np.linspace(-yb, yb, int(2 * yb / st) + 1); k = np.arange(-3, 4) * st; X, Y = np.meshgrid(k, k, indexing="ij"); ball_ = np.sqrt(np.maximum(0, .66**2 - X**2 - Y**2)) - .66; fp = X**2 + Y**2 < .64**2
    for v, w in enumerate(W):
        h = heights(w, x, y); c = grey_erosion(grey_dilation(h, footprint=fp, structure=ball_), footprint=fp, structure=ball_); c = gaussian_filter(c, .5); n = gaussian_filter(g.normal(size=c.shape), 4); Xg, Yg = np.meshgrid(x, y, indexing="ij"); edge = np.clip(np.minimum(np.minimum(Xg * TAN - dep - .07 - np.abs(Yg), Xg - xa - .05), xb - .14 - Xg) / .7, 0, 1); top = c - .125 + n / np.abs(n).max() * .05 - .32 * (1 - edge)**2; bot = np.maximum(top - .34, Z1 + CAP + .05); a, b = c.shape; I = np.arange(a * b).reshape(a, b)
        V = np.concatenate([np.stack([np.broadcast_to(x[:, None], c.shape), np.broadcast_to(y, c.shape), z], -1).reshape(-1, 3) for z in (np.maximum(top, bot + .02), bot)]); q = np.stack([I[:-1, :-1], I[1:, :-1], I[1:, 1:], I[:-1, 1:]], -1).reshape(-1, 4); F = [q[:, [0, 1, 2]], q[:, [0, 2, 3]], q[:, [0, 2, 1]] + a * b, q[:, [0, 3, 2]] + a * b]
        e = np.concatenate([I[:, 0], I[-1, 1:], I[-2::-1, -1], I[0, -2:0:-1]]); f = np.roll(e, -1); F += [np.stack([e, f + a * b, f], 1), np.stack([e, e + a * b, f + a * b], 1)]
        b = solid(V, np.vstack(F)) - T_[v]; lim = [(x_, sg * (x_ * TAN - dep)) for sg, xs in ((1, (L.cx1 - .5, L.coil_r_max + .6)), (-1, (L.coil_r_max + .6, L.cx1 - .5))) for x_ in xs]; b = b ^ poly(lim).extrude(30).translate([0, 0, Z1 - 5]); b = [q for q in b.decompose() if q.volume() > .012]
        S.add("groove_resin", union(b).simplify(.022), "resin", [at[i] for i in range(L.Q) if ORDER[i] == v], job="thin resin left in the grooves between the wires, hollow where it dried back", cut="hide", explode=(0, 0, 1), layer=2)

def drips(S, g):
    """drops that ran down and set at the bore side of the front end turns"""
    for v in range(3):
        l = .55 + .3 * v; r = .24 + .04 * v; b = rev([(0, -r)] + [(r * cos(a), r * sin(a)) for a in np.linspace(-1.2, .5, 7)] + [(r * .45, l * .55), (r * .3, l), (r * .5, l + .25), (0, l + .3)], 14); t = g.permutation(L.Q)[:3]
        S.add("resin_drip", b, "resin", [on((rr_ * cos(q), rr_ * sin(q), Z1 + .15 * L.he), (.25 * cos(q), .25 * sin(q), 1)) for rr_ in [L.cx1 - .1] for q in [(i + .5) * TP + e / rr_ for i, e in zip(t, g.uniform(-.4, .4, 3))]], job="drop of resin that ran to the edge and set", cut="hide", explode=(0, 0, 1), layer=2)


def flat(P, U, w, t, close=False):
    """a flat braid w wide and t thick along P, its width along U"""
    P = np.asarray(P, float); d = np.roll(P, -1, 0) - np.roll(P, 1, 0) if close else np.gradient(P, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; U = np.broadcast_to(np.asarray(U, float), P.shape); U = U - d * (U * d).sum(1)[:, None]; U = U / np.linalg.norm(U, axis=1)[:, None]; N = np.cross(d, U); s = np.array(oval(w, t, 3)); return loft(P[:, None] + s[None, :, :1] * U[:, None] + s[None, :, 1:] * N[:, None], close=close)

def lacing(S, laid, g):
    """flat glass cord: a loop through every free valley round all links that cross it, pulled tight on them, hitched to a cord that runs round outside"""
    from scipy.spatial import ConvexHull
    skip = {52.5, 97.5, 127.5, 337.5, 217.5, 307.5}; W_, T__ = .40, .15; job = "glass lacing cord, 0.4 mm flat braid: "; tied = []; rc, zc = RO + .54, ZB + 1.1
    for i in range(L.Q):
        a = i * 15 + 7.5
        if a in skip: continue
        th = rad(a) - .30 / RL; n = np.array([-sin(th), cos(th), 0]); e = np.array([cos(th), sin(th), 0]); pts = []
        for P in laid:
            d = P @ n; k = np.flatnonzero(d[:-1] * d[1:] < 0)
            for q in k: f = d[q] / (d[q] - d[q + 1]); X = P[q] + f * (P[q + 1] - P[q]); (X @ e > 20) and pts.append((X @ e, X[2]))
            m = np.abs(d) < W_ / 2 + .05; pts += [(X @ e, X[2]) for X in P[m] if X @ e > 20]
        if len(pts) < 3: continue
        pts = np.array(pts); r = RW + WALL + .045 + T__ / 2 + (.075 if any(abs((a - j + 180) % 360 - 180) < 7 for *_, j in runs() if j is not None) else 0); al = np.array(around(12)); q = (pts[:, None] + r * np.stack([np.cos(al), np.sin(al)], 1)).reshape(-1, 2); q = np.vstack([q, [(rc - .1 - T__, zc), (rc - .1 - T__, zc + .3)]]); q[:, 1] = np.maximum(q[:, 1], L.z_bh1 + .03 + T__ / 2 + np.maximum(0, q[:, 0] - RO - .28)); h = q[ConvexHull(q).vertices]
        per = np.vstack([h, h[:1]]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(per, axis=0), axis=1))]; t = np.unique(np.r_[s[:-1], np.arange(0, s[-1] - .2, .9)]); t = t[np.r_[True, np.diff(t) > .06]]; c = np.stack([np.interp(t, s, per[:, k]) for k in range(2)], 1)
        side = np.interp(c[:, 1], [c[:, 1].min(), c[:, 1].max()], [0, .05 * g.uniform(-1, 1)]); P = c[:, :1] * e + (c[:, 1:] * [0, 0, 1.]) + side[:, None] * n; S.add("lacing_loop", flat(P, n, W_, T__, True), "glass_cord", job=job + "holds the links down on the end turns at this valley", explode=B_, layer=5); tied.append(a)
    # the cord that runs from hitch to hitch
    for v, (a, b) in enumerate(zip(tied, tied[1:] + tied[:1])):
        a0, a1 = rad(a) - .30 / RL, rad(b if b > a else b + 360) - .30 / RL; t = np.linspace(a0, a1, max(4, int((a1 - a0) * 37 / 1.6))); sag = np.sin((t - a0) / (a1 - a0) * pi); z = zc + .10 * g.uniform(-1, 1) * sag; r = np.maximum(rc * cos((a1 - a0) / 2) / np.cos(t - (a0 + a1) / 2), RO + .54); P = np.stack([r * np.cos(t), r * np.sin(t), z], 1); S.add("lacing_run", flat(P, (0, 0, 1), W_, T__), "glass_cord", job=job + "runs on to the next hitch", explode=B_, layer=5)
    kn = []
    for v in range(3):                                               # hitch: the running cord turns twice round the loop and passes under itself
        t = np.linspace(0, 2 * pi * (1.9 + .2 * v), 40); y = np.linspace(-.26, .26, 40) * (1 - .3 * v); P = np.stack([.145 * np.cos(t), y + .05 * np.sin(2 * t), .33 * np.sin(t) * (1 + .1 * np.cos(t * .5))], 1); b = flat(P, (0, 1, 0), .24, .13); d = 1 if v % 2 else -1; tail = spline([(.145, .1 * d, .2), (.17, .3 * d, .45), (.12, .55 * d, .75 + .1 * v)], .15); kn.append(union(b, flat(tail, (0, 1, 0), .26, .12)))
    for v in range(3): S.add("lacing_hitch", kn[v], "glass_cord", [polar(rc, rad(a) - .30 / RL, zc) for a in tied[v::3]], job=job + "hitch with its cut end", explode=B_, layer=6, cut="whole"); d = ball(.2, 12).scale([.55, 1.5, 1.1]).translate([.03, .12 * (1 if v % 2 else -1), .30]) - kn[v]; S.add("hitch_lacquer", max(d.decompose(), key=lambda q: q.volume()), "resin", [polar(rc, rad(a) - .30 / RL, zc) for a in tied[v::3]], job="drop of lacquer that keeps the hitch from working loose", explode=B_, layer=6, cut="whole")
