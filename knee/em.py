"""Magnetics of surface-magnet, tooth-coil motors: a 2-D nonlinear magnetostatic finite element solver written for this project.

  solve(motor, amp_turns, angle, temps) -> dict     one operating point (about 50 to 150 ms)
  motor_map(motor)                      -> dict     everything the search, heat and mass models need (about 1 to 2 s)

Method: A formulation, first-order triangles, Newton on the B-H curve, one periodic or antiperiodic sector, a mesh drawn from the
dimensions (no mesher), two evenly spaced rings in the air gap so that turning the rotor only re-connects one layer. Torque by
Arkkio's integral over the gap and, independently, from flux linkage: T = 1.5 p (psi_d i_q - psi_q i_d).
Depth: fields are per metre; motor_map multiplies by an effective length (see END EFFECT). Lengths in the motor dict are mm.
amp_turns = peak ampere-turns of ONE tooth coil (turns x coil current amplitude), sinusoidal phase currents.

Motor dict: type in|out, slots, poles, stator_od_mm, stator_id_mm, rotor_od_mm, rotor_id_mm, gap_mm, magnet_t_mm, magnet_arc
(fraction of a pole pitch), magnet_shape radial|parallel|bread|flat|halbach|ring, magnet_grade, tooth_w_mm, yoke_t_mm,
back_iron_mm (optional, else from diameters), slot_open_mm, tip_h_mm, tip_taper_mm (optional), stack_mm, magnet_len_mm (optional), turns, parallel,
strand_mm, strands, fill, slot_liner_mm, lam, lam_t_mm. Optional: br_T, back_iron_lam, stack_factor, yoke_joint_mm (air in the yoke at each slot middle when the teeth are loose, default 0).
For ripple only, with Section: whole (the full circle instead of one sector), stator_off_mm (stator beside the axis the rotor turns about), rotor_off_mm (rotor beside its own axis).
In-runner: rotor_od_mm is over the magnets. Out-runner: rotor_id_mm is over the magnets, rotor_od_mm is the ring's outside.
"""
import math, os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"      # small matrices: more BLAS threads only spin (14 s against 0.02 s on a busy machine)
from functools import lru_cache
import numpy as np

MU0 = 4e-7 * math.pi
RHO_CU20, ALPHA_CU = 1.724e-8, 0.00393                     # published: IEC 60028 annealed copper
DENS = {"copper": 8.96e-3, "magnet": 7.6e-3}               # g/mm3, published (Arnold N-series 7.5 to 7.6)

# ---------------------------------------------------------------- materials
_B18 = np.arange(1, 19) / 10.0
STEEL = {
 # published: Cogent SURA typical data (web.archive.org copies of cogent-power.com m235-35a.pdf June 2008, no20.pdf Jan 2010); RD/TD mean, 50 Hz
 "M235-35A": dict(B=_B18, H=[24.7, 32.6, 38.1, 43.1, 48.2, 53.9, 60.7, 68.8, 79.3, 93.7, 115, 156, 260, 690, 1950, 4410, 7630, 12000], Js=2.02, rho=7.60e-3, t=0.35, rho_e=59e-8,
    loss=[(50, 1.0, .92), (50, 1.5, 2.25), (100, .5, .71), (100, 1.0, 2.31), (100, 1.5, 5.54), (200, .5, 1.78), (200, 1.0, 6.01), (200, 1.5, 14.4), (400, .5, 4.73), (400, 1.0, 16.9), (400, 1.5, 41.2), (1000, .5, 18.5), (1000, 1.0, 71.5)]),
 "NO20": dict(B=_B18, H=[30, 37, 42, 46, 51, 55, 61, 68, 78, 91, 111, 145, 214, 411, 1082, 2690, 5375, 9372], Js=2.03, rho=7.65e-3, t=0.20, rho_e=52e-8,
    loss=[(50, 1.0, .95), (50, 1.5, 2.40), (400, .5, 3.80), (400, 1.0, 12.2), (400, 1.5, 29.7), (50, .5, .32), (2500, .5, 58.4), (2500, 1.0, 205)]),
 # published B(H): VAC preliminary sheet VACODUR 49, April 2012 (Rp0.2 = 390 MPa). Loss at 0.2 mm assumed: VAC gives 43 W/kg at 0.35 mm, 1.5 T, 400 Hz;
 # scaled by VACOFLUX 48's published 0.20/0.35 mm ratio 17/30. Settled by a ring sample.
 "VACODUR49": dict(B=[.8, 1.4, 1.8, 2.05, 2.15, 2.25, 2.27, 2.30], H=[60, 130, 300, 800, 1600, 4000, 8000, 16000], Js=2.30, rho=8.12e-3, t=0.20, rho_e=40e-8,
    loss=[(50, 1.5, 2.6), (400, 1.5, 24.4), (50, 2.0, 4.5), (400, 2.0, 44.2)]),
 # solid mild steel for rotor rings (1018 / C15 class). assumed handbook curve
 "C15": dict(B=[.2, .5, .8, 1.0, 1.2, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0], H=[130, 200, 280, 380, 560, 1080, 1800, 3100, 5400, 9000, 14500, 24000], Js=2.12, rho=7.85e-3, t=None, rho_e=15e-8, loss=[]),
}
STEEL["IDEAL"] = dict(B=[1., 2., 2.9], H=[8., 16., 23.2], Js=9.0, rho=7.65e-3, t=.2, rho_e=1., loss=[])          # linear, mu_r 1e5, for analytic checks only
STEEL["20JNEH1200"] = STEEL["NO20"]; STEEL["NO30"] = STEEL["M235-35A"]; STEEL["SUS430"] = dict(STEEL["C15"], B=[.2, .5, .8, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6], H=[180, 300, 480, 750, 1100, 1900, 3800, 7500, 13500, 22000], Js=1.65)
STEEL["Hiperco50"] = STEEL["VACODUR49"]
# published: Arnold Magnetic Technologies N-series sheets at 20 C: Br nominal T, HcJ minimum kA/m, dBr %/K, dHcJ %/K (20 to 100 C)
MAGNET = {"N38SH": (1.24, 1592, -.12, -.55), "N42": (1.31, 955, -.12, -.62), "N42SH": (1.31, 1592, -.12, -.55), "N45SH": (1.35, 1592, -.12, -.55), "N48H": (1.39, 1273, -.12, -.57), "N48SH": (1.39, 1512, -.12, -.57),
          "N42UH": (1.31, 1990, -.12, -.51), "N45UH": (1.35, 1990, -.12, -.51), "N38UH": (1.24, 1990, -.12, -.51), "N50H": (1.42, 1273, -.12, -.57), "N52": (1.45, 875, -.12, -.65), "N52M": (1.45, 1114, -.12, -.60), "N40SH": (1.28, 1592, -.12, -.55), "N35": (1.19, 955, -.12, -.62)}
MU_REC = 1.05

def magnet(grade, T=20.0, br=None):
    """Remanence, intrinsic coercivity and the B where the recoil line leaves the straight part. Knee taken at H = 0.93 HcJ (square loops, assumed)."""
    b, h, a, c = MAGNET.get(grade, MAGNET["N45SH"]); b = br or b
    Br, HcJ = b * (1 + a / 100 * (T - 20)), h * 1e3 * (1 + c / 100 * (T - 20))
    return Br, HcJ, Br - MU0 * MU_REC * .93 * HcJ

@lru_cache(None)
def nu_table(name, kst=0.96):
    """nu(B^2) and slope on an even B^2 grid, lamination stacking factor kst folded in, straight mu0 slope past the last point (Js as published)."""
    m = STEEL[name]; H = np.asarray(m["H"], float); B = np.asarray(m["B"], float)
    Hx = np.array([2.5e4, 5e4, 1e5, 3e5, 1e6, 3e6, 1e7]); Hx = Hx[Hx > H[-1] * 1.3]
    J0 = B[-1] - MU0 * H[-1]; a = max(H[-1] * (m["Js"] / J0 - 1), 1.)      # approach to saturation J = Js H/(H+a), joins the last point
    H = np.r_[0, H, Hx]; B = np.r_[0, B, m["Js"] * Hx / (Hx + a) + MU0 * Hx]
    B = kst * B + (1 - kst) * MU0 * H
    from scipy.interpolate import PchipInterpolator
    h = PchipInterpolator(B, H); b2 = np.linspace(0, B2MAX, NB2 + 1); b = np.sqrt(b2); nu = np.empty_like(b)
    nu[1:] = h(np.minimum(b[1:], B[-1])) / b[1:]; i = int(np.argmin(nu[1:])) + 1; nu[:i] = nu[i]       # flat below peak permeability
    return np.maximum.accumulate(nu)

@lru_cache(None)
def loss_fit(name):
    """p = kh f B^b + ke f^2 B^2 in W/kg, least squares in log space on the published points."""
    from scipy.optimize import least_squares
    d = STEEL[name]["loss"]
    if not d: return (0.05, 2.0, 5e-4)
    f, B, p = np.array(d, float).T
    r = least_squares(lambda x: np.log(np.exp(x[0]) * f * B ** x[1] + np.exp(x[2]) * f * f * B * B) - np.log(p), [math.log(.017), 1.8, math.log(3e-5)], bounds=([-9, 1.2, -16], [0, 3, -5]))
    return float(np.exp(r.x[0])), float(r.x[1]), float(np.exp(r.x[2]))

# ---------------------------------------------------------------- winding
def winding(S, P):
    """Star of slots for a double-layer tooth-coil winding. phase 0..2 and sign of each tooth, winding factor of the working wave."""
    a = (180.0 * P * np.arange(S) / S + 1e-6 + 30) % 360                    # electrical angle of tooth k, shifted by 30
    b = (a // 60).astype(int); ph = np.array([0, 2, 1, 0, 2, 1])[b]; sg = np.array([1, -1, 1, -1, 1, -1])[b]
    e = np.exp(1j * np.pi * P * np.arange(S) / S); kw = [abs((sg * e)[ph == k].sum()) / (S / 3) for k in range(3)]
    ok = all((ph == k).sum() == S // 3 for k in range(3)) and S % 3 == 0 and max(kw) - min(kw) < 1e-6
    return ph, sg, kw[0] * abs(math.sin(math.pi * P / 2 / S)), ok

# ---------------------------------------------------------------- mesh
def _lin(a, b, n): return np.linspace(a, b, n + 1)
IRON, AIR, COILR, COILL, MAG, BACK, GAPB, AUX = range(8)

class Mesh:
    """Fixed-topology mesh of one sector. q scales the density (1 = search, 2 = twice as fine each way)."""
    def __init__(s, m, q=1.0):
        s.m = m; S, P = int(m["slots"]), int(m["poles"]); t = 1 if m.get("whole") else math.gcd(S, P); s.S, s.P, s.t = S, P, t
        s.ns, s.np_ = S // t, P // t; s.sgn = -1.0 if s.np_ % 2 else 1.0; s.span = 2 * math.pi / t
        s.inr = m["type"] == "in"; d = 1.0 if s.inr else -1.0; s.d = d
        mm = 1e-3; g = m["gap_mm"] * mm; s.g = g
        rs = (m["stator_id_mm"] if s.inr else m["stator_od_mm"]) / 2 * mm           # stator bore surface
        rb = (m["stator_od_mm"] if s.inr else m["stator_id_mm"]) / 2 * mm           # stator back surface
        rm = rs - d * g; hm = m["magnet_t_mm"] * mm; ri = rm - d * hm               # magnet face, magnet base
        rr = (m["rotor_id_mm"] if s.inr else m["rotor_od_mm"]) / 2 * mm             # rotor ring far side
        if m.get("back_iron_mm"): rr = ri - d * m["back_iron_mm"] * mm
        s.rs, s.rb, s.rm, s.ri, s.rr = rs, rb, rm, ri, rr
        K = lambda n: max(1, int(round(n * q)))
        # stator pitch: columns from slot centre to slot centre
        tau = 2 * math.pi / S; wt = m["tooth_w_mm"] * mm; yo = m["yoke_t_mm"] * mm; so = m["slot_open_mm"] * mm; th = m["tip_h_mm"] * mm; tp = m.get("tip_taper_mm")
        rq = rb - d * yo                                                            # slot bottom radius
        body = lambda r: np.arcsin(np.minimum(wt / 2 / r, .98 * math.sin(tau / 2)))
        tipang = lambda r: np.maximum(tau / 2 - math.asin(min(so / 2 / rs, .9)), body(r) * 1.0)
        over = max(0.0, (tipang(rs) - body(rs)) * rs)                                # tip overhang
        tp = (0.35 * over if tp is None else tp * mm); tp = max(tp, 0.12 * over, 1e-5); th = max(th, 2e-5)
        depth = abs(rq - rs)
        if th + tp > .6 * depth: k = .6 * depth / (th + tp); th *= k; tp *= k
        nt, nsl = K(5), K(4); s.nc = 2 * (nt + nsl)
        yl = [(0, "tip")] + [(x, "tip") for x in _lin(0, th, K(1))[1:]] + [(th + x, "tap") for x in _lin(0, tp, K(1.5))[1:]] + [(x, "body") for x in _lin(th + tp, depth, K(6))[1:]] + [(x, "yoke") for x in _lin(depth, abs(rb - rs), K(3))[1:]]
        ext = 0.18 * rb if s.inr else 0.25 * rb
        yl += [(abs(rb - rs) + x, "out") for x in ext * _lin(0, 1, 3)[1:] ** 1.6]
        nr = len(yl); R = rs + d * np.array([y for y, _ in yl]); s.kinds = [k for _, k in yl]
        TH = np.empty((nr, s.nc + 1))
        for i, (y, k) in enumerate(yl):
            r = R[i]
            e = tipang(rs) if y <= th + 1e-12 else (tipang(rs) * (1 - (y - th) / tp) + float(body(r)) * (y - th) / tp if y < th + tp else float(body(r)))
            if k in ("yoke", "out"): e = float(body(rq))
            a = _lin(0, 1, nt) ** .9; b = _lin(0, 1, nsl)
            half = np.r_[a * e, e + b[1:] * (tau / 2 - e)]; TH[i] = np.r_[-half[::-1], half[1:]]
        s.nr_s = nr; ncs = s.ns * s.nc; iy = s.kinds.index("yoke"); s.joint_col = float(TH[iy, 1] - TH[iy, 0]); s.rj = float(rb - d * yo / 2)          # angle of the column beside a slot middle, and the yoke's middle radius
        th_s = np.concatenate([(k + .5) * tau + TH[:, :-1] for k in range(s.ns)], axis=1); Rs = np.repeat(R[:, None], ncs, 1)
        ids = np.arange(nr * ncs).reshape(nr, ncs, order="F")
        T, sg, mat, tag = [], [], [], []
        def quads(id_, thf, Rf, off, sgn, material, tags, n):
            nrw, nc_ = id_.shape
            for j in range(nc_):
                j2 = (j + 1) % nc_; w = sgn if j == nc_ - 1 else 1.0
                for i in range(nrw - 1):
                    a, b, c, e = id_[i, j], id_[i + 1, j], id_[i + 1, j2], id_[i, j2]; mt = material(i, j); tg = tags(i, j)
                    if mt is None: continue
                    if (i + (1 if (j % n) < n // 2 else 0)) % 1 == 0 and (j % n) < n // 2: T.extend(((a, b, e), (b, c, e))); sg.extend(((1, 1, w), (1, w, w)))
                    else: T.extend(((a, b, c), (a, c, e))); sg.extend(((1, 1, w), (1, w, w)))
                    mat.extend((mt, mt)); tag.extend((tg, tg))
        def smat(i, j):
            jj = j % s.nc; k = s.kinds[i + 1]
            if k == "out": return AIR
            if k == "yoke": return IRON
            tooth = nsl <= jj < s.nc - nsl
            if tooth: return IRON
            if k in ("tip", "tap"): return AIR
            return COILR if jj >= s.nc - nsl else COILL                               # right half slot of tooth j//nc carries +J
        quads(ids, None, None, 0, s.sgn, smat, lambda i, j: j // s.nc, s.nc)
        s.nst = len(T)                                                                 # stator elements first
        # rotor pole pitch
        taup = 2 * math.pi / P; arc = float(m["magnet_arc"]); shape = m.get("magnet_shape", "radial")
        if shape == "ring": arc = 1.0
        nm, na = K(6), (0 if arc > .985 else K(1.5)); s.npc = 2 * (nm // 2 + na) if nm > 1 else 2; nm2 = s.npc // 2 - na
        al = arc * taup / 2; nmr, nbr = K(3), K(2.5)
        edge_side = shape in ("parallel", "bread", "flat")
        kb = _lin(0, 1, nbr); lay = [("in", x) for x in (1 - _lin(0, 1, 3)[:-1]) ] + [("back", x) for x in kb] + [("mag", x) for x in _lin(0, 1, nmr)[1:]]
        extr = 0.30 * rr if s.inr else 0.18 * rr
        TR, RR = np.empty((len(lay), s.npc + 1)), np.empty((len(lay), s.npc + 1))
        wmag = 2 * rm * math.sin(al)
        for i, (k, x) in enumerate(lay):
            r0 = rr - d * extr * x ** 1.6 if k == "in" else (rr + (ri - rr) * x if k == "back" else ri + (rm - ri) * x)
            e = al if not edge_side or arc > .985 else math.asin(min(wmag / 2 / r0, .985 * math.sin(taup / 2)))
            if k == "in": e = al
            aa = _lin(0, 1, nm2) * e; half = aa if na == 0 else np.r_[aa, e + _lin(0, 1, na)[1:] * (taup / 2 - e)]
            TR[i] = np.r_[-half[::-1], half[1:]]; RR[i] = r0; ph = np.minimum(np.abs(TR[i]), e)
            if k in ("back", "mag") and shape in ("bread", "flat"):
                xb = (ri if s.inr else ri)                                             # flat seat through the middle of the magnet base
                bot = xb * np.cos(ph * 0) / np.cos(ph) if s.inr else xb / np.cos(ph)
                if shape == "flat": top = rm / np.cos(e) * np.cos(e) / np.cos(ph) if not s.inr else (math.sqrt(max(rm**2 - (wmag / 2) ** 2, 1e-9))) / np.cos(ph)
                else:                                                                  # outer face an arc of its own radius
                    rt = (m.get("magnet_top_r_mm") or (rm * 1e3 * (.62 if s.inr else 1.0))) * mm; c0 = rm - d * rt if s.inr else 0.0
                    top = (c0 * np.cos(ph) + np.sqrt(np.maximum(rt**2 - (c0 * np.sin(ph)) ** 2, 1e-12))) if s.inr else np.full_like(ph, rm)
                if shape == "flat" and s.inr:
                    xt = math.sqrt(max(rm**2 - (wmag / 2) ** 2, 1e-9)); bot = (xt - hm) / np.cos(ph)
                if shape == "flat" and not s.inr: bot = (rm + hm) / np.cos(ph); top = rm / np.cos(ph)
                if k == "mag": RR[i] = bot + (top - bot) * x
                else: RR[i] = rr + (bot - rr) * x
        nrr = len(lay); ncr = s.np_ * s.npc; base = nr * ncs
        th_r = np.concatenate([(k + .5) * taup + TR[:, :-1] for k in range(s.np_)], axis=1); Rr = np.concatenate([RR[:, :-1]] * s.np_, axis=1)
        idr = base + np.arange(nrr * ncr).reshape(nrr, ncr, order="F")
        def rmat(i, j):
            k = lay[i + 1][0]; jj = j % s.npc
            if k == "in" or (k == "back" and lay[i + 1][1] == 0): return AIR
            if k == "back": return BACK
            if na <= jj < s.npc - na: return MAG
            return AUX if shape == "halbach" else AIR
        quads(idr, None, None, 0, s.sgn, rmat, lambda i, j: (j // s.npc) + (0 if na <= j % s.npc < s.npc - na or j % s.npc >= s.npc - na else -.5), s.npc)
        s.nrt = len(T)
        # two even rings in the gap
        L = math.lcm(S, P) // t; arc_len = rs * s.span; want = arc_len / (0.8 * max(g, .3e-3)) * min(q, 2.0); want = max(want, 1.15 * max(ncs, ncr) * min(1, q))
        s.ring = L * max(2, int(math.ceil(want / L))); s.cog_steps = s.ring // L; s.dth = s.span / s.ring
        rA, rB = rs - d * g / 3, rs - d * 2 * g / 3; s.rA, s.rB = rA, rB; n0 = base + nrr * ncr
        tA = np.arange(s.ring) * s.dth; idA = n0 + np.arange(s.ring); idB = idA + s.ring; s.idA, s.idB = idA, idB
        s.TH = np.r_[th_s.ravel(order="F"), th_r.ravel(order="F"), tA, tA]; s.R = np.r_[Rs.ravel(order="F"), Rr.ravel(order="F"), np.full(s.ring, rA), np.full(s.ring, rB)]
        s.n = len(s.TH)
        T1, S1, X1 = stitch(ids[0], th_s[0], idA, tA, s.span, s.sgn); T2, S2, X2 = stitch(idB, tA, idr[-1], th_r[-1], s.span, s.sgn)
        T3, S3, X3 = stitch(idA, tA, idB, tA, s.span, s.sgn)
        tri = np.vstack([np.array(T), T1, T2, T3]).astype(np.int64); sgn = np.vstack([np.array(sg, float), S1, S2, S3])
        s.mat = np.r_[np.array(mat), np.full(len(T1) + len(T2) + len(T3), AIR)].astype(np.int64); s.tag = np.r_[np.array(tag, float), np.zeros(len(tri) - len(tag))]
        s.iband = slice(len(tri) - len(T3), len(tri)); s.igap = slice(s.nrt, s.nrt + len(T1)); s.tri, s.sg = tri, sgn
        # unwrapped angle of every corner
        th3 = s.TH[tri]; wrap = np.zeros_like(th3); ref = th3[:, :1]; wrap[th3 - ref < -s.span / 2] = s.span; wrap[th3 - ref > s.span / 2] = -s.span
        th3 = th3 + wrap; r3 = s.R[tri]; x, y = r3 * np.cos(th3), r3 * np.sin(th3)
        if m.get("whole"): x = x + np.where(tri < base, m.get("stator_off_mm", 0.) * mm, 0.) + np.where((tri >= base) & (tri < n0), m.get("rotor_off_mm", 0.) * mm, 0.)          # the two rings stay round the axis the rotor turns about
        s.xy3 = np.stack([x, y], -1)
        b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1); c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1)
        A2 = b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0]; neg = A2 < 0; b[neg] *= -1; c[neg] *= -1; s.b, s.c, s.A2 = b, c, np.abs(A2) + 1e-18
        s.xc, s.yc = x.mean(1), y.mean(1); s.thc = np.arctan2(s.yc, s.xc) % (2 * math.pi); s.rc = np.hypot(s.xc, s.yc)
        fixed = np.zeros(s.n, bool); fixed[ids[-1]] = True; fixed[idr[0]] = True; s.dof = np.full(s.n, -1, np.int64)
        free = np.where(~fixed)[0]
        # number unknowns by angle, folded, so that the matrix is a narrow band
        a = (s.TH[free] % s.span) / s.span; fold = np.where(a < .5, 2 * a, 2 * (1 - a) + 1e-9); order = np.lexsort((s.R[free], fold)); s.dof[free[order]] = np.arange(len(free)); s.nf = len(free)
        # coil source vectors (one ampere-turn in tooth coil k)
        s.ph, s.wsg, s.kw, s.balanced = winding(S, P); area = s.A2 / 2; F = np.zeros((s.ns, s.nf)); s.half_area = 0.0
        for M_, w_ in ((COILR, 1.0), (COILL, -1.0)):
            for k in range(s.ns):
                e = np.where((s.mat == M_) & (s.tag == k))[0]; a = area[e].sum(); s.half_area = a
                for c_ in range(3): 
                    q_ = s.dof[tri[e, c_]]; ok = q_ >= 0; np.add.at(F[k], q_[ok], (w_ / a * area[e] / 3 * sgn[e, c_])[ok])
        s.F = F; s.slot_area = 2 * s.half_area
        # magnets
        ph = (np.floor(s.tag) if True else 0); pol = np.where((np.floor(s.tag + 1e-9).astype(int)) % 2 == 0, 1.0, -1.0); cen = (np.floor(s.tag + 1e-9) + .5) * taup
        s.mdir = np.zeros((len(tri), 2)); im = s.mat == MAG; ang = cen if shape in ("parallel", "bread", "flat") else np.arctan2(s.yc, s.xc) + np.where((s.thc - np.arctan2(s.yc, s.xc)) > 1, 0, 0)
        s.mdir[im] = np.stack([np.cos(ang), np.sin(ang)], 1)[im] * pol[im, None]
        ix = s.mat == AUX
        if ix.any():                                                                   # tangential magnets that push flux to the gap side
            tc = s.thc[ix]; k = np.round(tc / taup).astype(int)                        # boundary between pole k-1 and k
            sgk = np.where(k % 2 == 0, 1.0, -1.0) * d; tb = k * taup; s.mdir[ix] = np.stack([-np.sin(tb), np.cos(tb)], 1) * sgk[:, None]
        s.imag = im | ix
        # phase axes from the star of slots (tooth k centred at (k+.5) tau)
        e = np.exp(1j * P / 2 * (np.arange(S) + .5) * tau); s.gam = np.array([np.angle((s.wsg * e)[s.ph == k].sum()) for k in range(3)])
        s.rot0 = 0.0; s.pat = {}

    def connect(s, rot):
        """Triangles of the sliding layer with the rotor turned by rot ring steps. Returns sector dof and signs of every element."""
        k = int(rot) % (2 * s.ring) ; tri = s.tri.copy(); sg = s.sg.copy(); tb = tri[s.iband]; sb = sg[s.iband]
        isB = tb >= s.idB[0]; j = tb - s.idB[0] - k; w = np.floor_divide(j, s.ring); jj = j - w * s.ring
        tb = np.where(isB, s.idB[0] + jj, tb); sb = np.where(isB, sb * np.where(w % 2 == 0, 1.0, s.sgn), sb); tri[s.iband] = tb; sg[s.iband] = sb
        return s.dof[tri], sg

    def pattern(s, rot):
        k = int(rot) % (2 * s.ring)
        if k in s.pat: return s.pat[k]
        d, sg = s.connect(k); p = band_pattern(d, s.nf); s.pat = {**s.pat, k: (d, sg, p)} if len(s.pat) < 64 else {k: (d, sg, p)}
        return s.pat[k]

def stitch(ia, ta, ib, tb, span, sgn):
    """Triangles between two rings of nodes, each covering one sector."""
    na, nb_ = len(ia), len(ib); oa, ob = np.argsort(ta % span, kind="stable"), np.argsort(tb % span, kind="stable"); A, B = (ta % span)[oa], (tb % span)[ob]
    ea = lambda i: A[i % na] + span * (i // na); eb = lambda i: B[i % nb_] + span * (i // nb_)
    i, j = 0, int(np.argmin(np.abs(B - A[0]))); 
    if B[j] - A[0] > span / 2: j -= nb_
    i1, j1 = i + na, j + nb_; T, G = [], []
    while i < i1 or j < j1:
        if j >= j1 or (i < i1 and abs(ea(i + 1) - eb(j)) <= abs(eb(j + 1) - ea(i)) + 1e-12): T.append((ia[oa[i % na]], ia[oa[(i + 1) % na]], ib[ob[j % nb_]])); G.append((i // na, (i + 1) // na, j // nb_)); i += 1
        else: T.append((ia[oa[i % na]], ib[ob[j % nb_]], ib[ob[(j + 1) % nb_]])); G.append((i // na, j // nb_, (j + 1) // nb_)); j += 1
    G = np.array(G); return np.array(T), np.where(G % 2 == 0, 1.0, sgn), G

# ---------------------------------------------------------------- the loops live in em_kernels.py
from .em_kernels import band_pattern, assemble, fields, NB2, B2MAX
from scipy.linalg.lapack import dpbtrf, dpbtrs
try:
    import threadpoolctl; threadpoolctl.threadpool_limits(1)                              # also when numpy was imported before us
except ImportError: pass

class Section:
    """One cross-section ready to solve: mesh plus materials at given temperatures."""
    def __init__(s, motor, magnet_C=20.0, q=1.0):
        s.mesh = M = Mesh(motor, q); s.m = motor; kst = motor.get("stack_factor", 0.96)
        s.tabs = np.array([nu_table(motor.get("lam", "NO20"), kst), nu_table(motor.get("back_iron_lam", "C15"), 1.0)])
        s.itab = np.full(len(M.mat), -1); s.itab[M.mat == IRON] = 0; s.itab[M.mat == BACK] = 1; s.joints(motor.get("yoke_joint_mm")); s.set_magnet(magnet_C); s.A = np.zeros(M.nf); s.its = 0
    def joints(s, dj):
        """Air of the joints between loose teeth, in the yoke at the slot middles: a gap d in series with iron over the width w of the two element columns there is an extra reluctivity d/(w mu0) in them.
        A number, or one value per slot of the sector (slot k lies between teeth k-1 and k). Right for flux along the yoke, which is what crosses a joint."""
        if not np.any(dj): return
        M = s.mesh; dj = np.broadcast_to(np.asarray(dj, float), (M.ns,)) * 1e-3; e = np.where((M.mat[:M.nst] == IRON) & (M.rc[:M.nst] * M.d > (abs(M.rb - M.d * s.m["yoke_t_mm"] * 1e-3)) * M.d))[0]; tau = 2 * math.pi / M.S; col = (M.thc[e] % M.span) / tau; k = np.round(col).astype(int); off = np.abs(col - k) * tau
        w = 2 * M.joint_col; near = off < M.joint_col; e, k = e[near], k[near] % M.ns; vals = sorted(set(dj[dj > 0])); s.tabs = np.vstack([s.tabs] + [s.tabs[:1] + v / (w * M.rj) / MU0 for v in vals])
        for i, v in enumerate(vals): s.itab[e[dj[k] == v]] = len(s.tabs) - len(vals) + i
    def set_magnet(s, T):
        M = s.mesh; s.Br, s.HcJ, s.Bknee = magnet(s.m.get("magnet_grade", "N45SH"), T, s.m.get("br_T")); num = 1 / (MU0 * MU_REC)
        s.nulin = np.where(M.imag, num, 1 / MU0); s.fm = np.where(M.imag[:, None], num * s.Br * (M.mdir[:, :1] * M.c - M.mdir[:, 1:] * M.b) / 2, 0.0)
    def currents(s, NI, rot, beta=0.0):
        """Peak ampere-turns NI on the q axis (beta advances toward -d). Returns ampere-turns of each phase and the d-angle of each phase."""
        M = s.mesh; dl = M.P / 2 * rot * M.dth + math.pi * M.P / 2 / M.P - M.gam       # magnet 0 (north, outward) sits at half a pole pitch plus rot
        s.dl = dl; iq, idd = NI * math.cos(beta), -NI * math.sin(beta); return idd * np.cos(dl) - iq * np.sin(dl)
    def solve(s, NI=0.0, rot=0, beta=0.0, tol=1e-5, warm=True, magnets=True, frozen=None):
        M = s.mesh; d, sg, bw = M.pattern(rot); iph = s.currents(NI, rot, beta); cur = (iph[M.ph] * M.wsg)[:M.ns]; f = cur @ M.F; fm = s.fm if magnets else s.fm * 0
        A = s.A.copy() if warm else np.zeros(M.nf); K = np.zeros((M.nf, bw + 1)); R = np.empty(M.nf); R2 = np.empty(M.nf)
        src = np.empty(M.nf); fs = assemble(A * 0, d, sg, M.b, M.c, M.A2, s.itab, s.tabs, s.nulin, fm, f, bw, False, K, src); fs = max(fs, 1e-9)
        # Newton with a kept factor: a new factorisation only when the old one stops cutting the residual by four
        ev = lambda a, jac, out: assemble(a, d, sg, M.b, M.c, M.A2, s.itab, s.tabs, s.nulin, fm, f, bw, jac, K, out)
        r = ev(A, True, R); fac = None; nf = it = 0
        while r > tol * fs and it < 120 and nf < 40:
            if fac is None:
                if it: r = ev(A, True, R)
                fac, info = dpbtrf(K.T, lower=1, overwrite_ab=1); nf += 1; fresh = True
            dA, info2 = dpbtrs(fac, -R, lower=1); w = 1.0; it += 1
            r2 = ev(A + dA, False, R2)
            if fresh:
                while r2 > r * (1 - .1 * w) and r2 > tol * fs and w > .03: w *= .5; r2 = ev(A + w * dA, False, R2)
            elif r2 > .5 * r: fac = None; continue                          # chord step refused: factor again at the same point
            A = A + w * dA; keep = r2 < .25 * r; r = r2; R, R2 = R2, R; fresh = False
            if not keep: fac = None
        s.nfac = nf
        s.A = A; s.its = it; s.res = r / fs; s.rot = rot; s.B = fields(A, d, sg, M.b, M.c, M.A2); s.NI = NI; s.beta = beta; s.iph = iph
        lam = M.F @ A * M.wsg[:M.ns]; psi = np.array([lam[M.ph[:M.ns] == k].sum() for k in range(3)]) * M.t         # per metre, per turn, all teeth of a phase in series
        s.lam = M.F @ A; s.pd = 2 / 3 * (psi * np.cos(s.dl)).sum(); s.pq = -2 / 3 * (psi * np.sin(s.dl)).sum(); s.p0 = psi.sum() / 3
        iq, idd = NI * math.cos(beta), -NI * math.sin(beta); s.Tdq = 1.5 * M.P / 2 * (s.pd * iq - s.pq * idd)         # N m per metre of stack
        s.Tark = s.torque(); return s
    def torque(s):
        """Arkkio over the middle layer and the stator-side layer, whole machine, N m per metre."""
        M = s.mesh; T = []
        for sl, r1, r2 in ((M.iband, M.rA, M.rB), (M.igap, M.rs, M.rA)):
            B = s.B[sl]; x, y, r = M.xc[sl], M.yc[sl], M.rc[sl]; br = (B[:, 0] * x + B[:, 1] * y) / r; bt = (-B[:, 0] * y + B[:, 1] * x) / r
            T.append((r * br * bt * M.A2[sl] / 2).sum() / MU0 / abs(r2 - r1) * M.t)
        s.Tlay = T; return .5 * (T[0] + T[1]) * M.d                             # gap stress turns the inner body one way, the outer the other

    def torque_harmonic(s):
        """Torque from the vector potential on the two even rings: between them the field obeys Laplace, A_n = a r^n + b r^-n, so T = -(8 pi/mu0) sum n^2 Im(a b*), whole machine,
        N m per metre. Uses node values instead of element fields, so it converges faster; the one to use for cogging."""
        M = s.mesh; v = lambda ids: s.A[M.dof[ids]]; a, b = v(M.idA), v(M.idB); k = int(s.rot) % (2 * M.ring); two = M.sgn < 0
        if two: a, b = np.r_[a, -a], np.r_[b, -b]
        a, b = np.fft.rfft(a) / len(a), np.fft.rfft(b) / len(b); n = np.arange(len(a)) * (M.t / 2 if two else M.t); b = b * np.exp(-1j * n * k * M.dth); keep = (n > 0) & (np.arange(len(a)) < len(a) * .8); n, a, b = n[keep], a[keep], b[keep]
        x, y = np.log(M.rA), np.log(M.rB); ref = (x + y) / 2; pA, pB = np.exp(n * (x - ref)), np.exp(n * (y - ref)); det = pA / pB - pB / pA; al, be = (a / pB - b / pA) / det, (b * pA - a * pB) / det
        return float(-(8 * np.pi / MU0) * (n ** 2 * (al * np.conj(be)).imag).sum()) * (-1 if M.inr else -1) * -1 * M.d
    def gap_field(s):
        """Radial flux density along the middle of the gap."""
        M = s.mesh; sl = M.iband; B = s.B[sl]; x, y, r = M.xc[sl], M.yc[sl], M.rc[sl]; o = np.argsort(M.thc[sl]); return M.thc[sl][o], ((B[:, 0] * x + B[:, 1] * y) / r)[o]

# ---------------------------------------------------------------- the interface everybody uses
SECTION_KEYS = ("type", "slots", "poles", "stator_od_mm", "stator_id_mm", "rotor_od_mm", "rotor_id_mm", "gap_mm", "magnet_t_mm", "magnet_arc", "magnet_shape", "magnet_top_r_mm", "magnet_grade", "br_T", "tooth_w_mm", "yoke_t_mm", "back_iron_mm", "slot_open_mm", "tip_h_mm", "tip_taper_mm", "lam", "back_iron_lam", "stack_factor")
def section_key(m): return tuple((k, round(m[k], 4) if isinstance(m.get(k), float) else m.get(k)) for k in SECTION_KEYS) + ((("yoke_joint_mm", str(m["yoke_joint_mm"])),) if np.any(m.get("yoke_joint_mm")) else ())
_cache = {}
def section(motor, magnet_C=20.0, q=1.0):
    k = (section_key(motor), q)
    if k not in _cache:
        if len(_cache) > 40: _cache.clear()
        _cache[k] = [Section(motor, magnet_C, q), magnet_C]
    if _cache[k][1] != magnet_C: _cache[k][0].set_magnet(magnet_C); _cache[k][1] = magnet_C
    return _cache[k][0]

def end_effect_mm(m):
    """END EFFECT. Effective length minus stack length, both ends together. Magnets that stand past the stack feed it by fringing; magnets cut flush lose some.
    Fringe path from an end face, limited by the next pole at a quarter pole pitch: (2 ge/pi) ln(1 + pi tau_p/(8 ge)), ge = gap + magnet/mu_rec. The flush loss 0.025 ge each end is
    the second code's 3-D result (0.13 mm in all at ge = 2.6 mm); the approach length ge/2 is assumed; plus or minus 0.5 mm in all."""
    ge = m["gap_mm"] + m["magnet_t_mm"] / MU_REC; D = m["stator_id_mm"] if m["type"] == "in" else m["stator_od_mm"]; tp = math.pi * D / m["poles"]
    o = max(0.0, (m.get("magnet_len_mm", m["stack_mm"]) - m["stack_mm"]) / 2)
    return 2 * ((2 * ge / math.pi) * math.log(1 + math.pi * tp / (8 * ge)) * (1 - math.exp(-2 * o / ge)) - .025 * ge) if not m.get("end_effect_mm") else m["end_effect_mm"]

def end_turn(m, slot_area_mm2):
    """Mean length of one end turn, mm: along the tooth face, then round two corners at half the coil width plus liner."""
    d = 1 if m["type"] == "in" else -1; rs = (m["stator_id_mm"] if d > 0 else m["stator_od_mm"]) / 2; rb = (m["stator_od_mm"] if d > 0 else m["stator_id_mm"]) / 2
    h = max(1.0, abs(rb - rs) - m["yoke_t_mm"] - m["tip_h_mm"] - m.get("tip_taper_mm", .5)); wc = slot_area_mm2 / 2 / h; return m["tooth_w_mm"] + math.pi * (wc / 2 + m.get("slot_liner_mm", .25)), wc, h

J_LEVELS = (4., 20., 45., 75., 110., 160.)                                              # peak A/mm2 in bare copper at fill 0.45, sets the ampere-turn ladder
def section_map(motor, q=1.0, magnet_hot=80.0, levels=J_LEVELS, npos=4, cold=True):
    """Every FE solve one cross-section needs. Per metre of stack and per ampere-turn: independent of stack, turns and fill."""
    s = section(motor, magnet_hot, q); s.set_magnet(magnet_hot); _cache[(section_key(motor), q)][1] = magnet_hot; M = s.mesh; p = M.P / 2
    out = {"slot_area_mm2": M.slot_area * 1e6, "kw": M.kw, "balanced": bool(M.balanced), "unknowns": M.nf}
    st = max(1, M.cog_steps // npos); rots = [i * st for i in range(npos) if i * st < M.cog_steps] if M.cog_steps % st == 0 else list(range(M.cog_steps))
    # no load: flux, cogging, iron loss
    s.A[:] = 0; psi, cog, Bs, Bm = [], [], [], []
    nes = M.nst // M.ns; nmg = (M.nrt - M.nst) // M.np_; el = M.xc[:M.nst].reshape(M.ns, nes); tau = 2 * math.pi / M.S; taup = 2 * math.pi / M.P
    for r in rots:
        s.solve(0.0, r); psi.append(s.pd); cog.append(s.Tark); Bs.append(s.B[:M.nst].reshape(M.ns, nes, 2)); Bm.append(s.B[M.nst:M.nrt].reshape(M.np_, nmg, 2))
    out["psi_hot"] = float(np.mean(psi)); c = np.array(cog) - np.mean(cog); out["cogging_pp"] = float(c.max() - c.min()) if len(c) > 2 else 0.0; out["cog_wave"] = [round(float(x), 5) for x in c]
    out["B_tooth"], out["B_yoke"] = _tooth_yoke(s)
    m0 = STEEL[motor.get("lam", "NO20")]; kh, kb, ke = loss_fit(motor.get("lam", "NO20")); ne_iron = M.mat[:nes] == IRON; ar = M.A2[:nes] / 2
    dl, wav = [], []
    for r, B in zip(rots, Bs):
        for k in range(M.ns):
            a = (k + .5) * tau; ca, sa = math.cos(a), math.sin(a); b = np.stack([B[k, :, 0] * ca + B[k, :, 1] * sa, -B[k, :, 0] * sa + B[k, :, 1] * ca], 1)[ne_iron]
            x = p * (r * M.dth - a) % (2 * math.pi); dl.append(x); wav.append(b)
            if M.sgn < 0: dl.append((x + math.pi) % (2 * math.pi)); wav.append(-b)
    o = np.argsort(dl); w = np.array(wav)[o]; x = np.array(dl)[o]; dx = np.diff(np.r_[x, x[0] + 2 * math.pi]); dB = np.diff(np.concatenate([w, w[:1]]), axis=0) / dx[:, None, None]
    good = dx.max() < .8; dB2 = (dB ** 2 * dx[:, None, None]).sum(0).sum(-1) / (2 * math.pi)                         # mean square of dB/d(electrical angle)
    Bpk = np.sqrt((np.ptp(w, axis=0) ** 2).sum(-1)) / 2; mass = ar[ne_iron] * 1e6 * m0["rho"] * M.S * motor.get("stack_factor", .96) * 1e-3 * 1e3    # kg per metre
    f1 = p / (2 * math.pi); out["fe_h"] = float((kh * f1 * Bpk ** kb * mass).sum()); out["fe_e"] = float((ke * 2 * (p / (2 * math.pi)) ** 2 * dB2 * mass).sum())      # W/m per rad/s and per (rad/s)^2; ke f^2 B^2 = ke 2 f^2 <(dB/dtheta)^2> for a sine
    out["iron_samples_ok"] = bool(good)
    # magnet eddy currents from slot ripple, resistance limited in segments one magnet wide
    im = M.imag[M.nst:M.nst + nmg]; ph, wv = [], []
    for r, B in zip(rots, Bm):
        for k in range(M.np_):
            a = (k + .5) * taup; ca, sa = math.cos(a), math.sin(a); b = np.stack([B[k, :, 0] * ca + B[k, :, 1] * sa, -B[k, :, 0] * sa + B[k, :, 1] * ca], 1)[im] * (1 if k % 2 == 0 else -1)
            ph.append((a + r * M.dth) % tau); wv.append(b)
    o = np.argsort(ph); w = np.array(wv)[o]; x = np.array(ph)[o]; dx = np.maximum(np.diff(np.r_[x, x[0] + tau]), 1e-6); keep = dx > 1e-5
    dB = np.diff(np.concatenate([w, w[:1]]), axis=0) / dx[:, None, None]; dB2 = ((dB ** 2).sum(-1) * dx[:, None])[keep].sum(0) / tau
    wm = float(motor["magnet_arc"]) * taup * M.rm; am = M.A2[M.nst:M.nst + nmg][im] / 2 * M.P; out["mag_e"] = float((dB2 * am).sum() * wm ** 2 / 12 / 1.4e-6)
    # load ladder, hot magnets, two rotor positions 30 electrical degrees apart
    k30 = int(round(math.pi / 6 / p / M.dth)); acu = M.half_area * .45 * 1e6; lad = [j * acu for j in levels]; T, Ta, pd, pq, bm, area_m = [], [], [], [], [], M.A2[M.imag] / 2
    acc = [[[], [], [], [], []] for _ in lad]
    for r in (0, k30):
        A1 = A0 = None
        for j, NI in enumerate(lad):
            if j >= 2: g = (NI - lad[j - 1]) / (lad[j - 1] - lad[j - 2]); A2_ = s.A; s.A = s.A + min(g, 1.) * .8 * (s.A - A1); A1 = A2_
            else: A1 = s.A
            s.solve(NI, r); v = (s.B[M.imag] * M.mdir[M.imag]).sum(1); o = np.argsort(v); cs = np.cumsum(area_m[o]) / area_m.sum()
            for q_, x in zip(acc[j], (s.Tdq, s.Tark, s.pd, s.pq, [float(v[o][np.searchsorted(cs, x)]) for x in (.01, .05)])): q_.append(x)
    for t, ta, a, b, mn in acc: T.append(float(np.mean(t))); Ta.append(float(np.mean(ta))); pd.append(float(np.mean(a))); pq.append(float(np.mean(b))); bm.append(np.min(mn, axis=0).tolist())
    out.update(NI=[float(x) for x in lad], T_hot=T, T_ark=Ta, pd=pd, pq=pq, Bmag_1pc=[b[0] for b in bm], Bmag_5pc=[b[1] for b in bm], magnet_C=magnet_hot)
    if cold:
        s.set_magnet(20.0); _cache[(section_key(motor), q)][1] = 20.0; t = []; s.solve(0.0, 0); p0 = s.pd
        for r in (0, k30): s.solve(lad[0], r); t.append(s.Tdq)
        out["T_cold_low"] = float(np.mean(t)); out["psi_cold"] = p0
    ar = M.A2 / 2 * 1e6 * M.t; out["area_mm2"] = {k: float(ar[M.mat == v].sum()) for k, v in (("iron", IRON), ("back_iron", BACK))}; out["area_mm2"]["magnets"] = float(ar[M.imag].sum())
    r2 = M.rc ** 2; out["J_per_m"] = float((ar * r2 * (np.where(M.imag, DENS["magnet"], 0) + np.where(M.mat == BACK, 7.85e-3, 0))).sum())      # kg m2 per metre (g/mm2*mm... = kg/m)
    return out


def _tooth_yoke(s):
    M = s.mesh; B = np.hypot(s.B[:, 0], s.B[:, 1]); e = np.arange(M.nst); r = M.rc[e]; iron = M.mat[e] == IRON; d = M.d; m = s.m
    rq = M.rb - d * m["yoke_t_mm"] * 1e-3; tooth = iron & (d * (rq - r) > 1.5e-3) & (d * (r - M.rs) > (m["tip_h_mm"] + 1.2) * 1e-3); yk = iron & (d * (r - rq) > 0)
    return float(np.percentile(B[e][tooth], 90)) if tooth.any() else 0.0, float(np.percentile(B[e][yk], 95))

# END LOSS UNDER LOAD. Once the teeth saturate, the last bit of iron at each end of the stack carries the coil ends' own field and stops working. From the second code's 3-D solves of a 24/28 in-runner
# (analysis/second/endload.json: 8, 12 and 18 mm stacks, 0, 45 and 90 A/mm2): 0.13 mm of stack is lost at no load, 1.5 to 1.85 mm in all once the torque curve has bent by 30 to 54 %, whatever the stack.
# Written as END_SAT_MM (1 - exp(-bend/0.12)); the shape below 30 % is assumed, and so is that it holds for other slot counts. sat_penalty is an extra share taken off by choice, 0 by default.
END_SAT_MM, END_SAT_BEND = 1.65, 0.12
def scale_map(motor, sm):
    """Stack, turns, fill and end turns on top of a section map. Cheap: no FE."""
    m = motor; L = m["stack_mm"]; Le = (L + end_effect_mm(m)) * 1e-3; S, p = m["slots"], m["poles"] / 2; N, par = m.get("turns", 10), m.get("parallel", 1); As = sm["slot_area_mm2"]; fill = m["fill"]
    le, wc, h = end_turn(m, As); mlt = 2 * (L + .6 + le); acu = fill * As / 2; Nc = S / 3; cop = 1.5 * RHO_CU20 * Nc * mlt * 1e-3 / (acu * 1e-6)          # W per (peak ampere-turn)^2 at 20 C
    NI, T = np.array(sm["NI"]), np.array(sm["T_hot"]) * Le; bend = np.clip(1 - T / NI / (T[0] / NI[0]), 0, 1); lk = np.maximum(.2, 1 - m.get("end_sat_mm", END_SAT_MM) * 1e-3 * (1 - np.exp(-bend / END_SAT_BEND)) / Le); T = T * lk * (1 - m.get("sat_penalty", 0.) * np.clip(bend / .10, 0, 1)); Tc = sm.get("T_cold_low", sm["T_hot"][0]) * Le; k20 = Tc / NI[0]; k80 = T[0] / NI[0]
    # NI = T/k (1 + (T/sat_T)^n)
    y = NI * k80 / T - 1; ok = (y > .004) & (T > T[0] * 1.5)
    if ok.sum() >= 2: w = np.where(y[ok] < .8, 1., .3); n, b = np.polyfit(np.log(T[ok]), np.log(y[ok]), 1, w=w); n = float(np.clip(n, 1, 12)); sT = float(np.exp(np.average(np.log(T[ok]) - np.log(y[ok]) / n, weights=w)))
    else: n, sT = 4.0, float(T[-1] * 3)
    Br, HcJ, Bk = magnet(m.get("magnet_grade", "N45SH"), sm["magnet_C"], m.get("br_T")); b1 = np.array(sm["Bmag_1pc"]); i = np.where(b1 < Bk)[0]
    Tdm = float(T[-1]) if len(i) == 0 else (float(np.interp(-Bk, -b1, T)) if i[0] > 0 else 0.0)
    ks = m.get("stack_factor", .96); a = sm["area_mm2"]; rho = STEEL[m.get("lam", "NO20")]["rho"]; Lm = m.get("magnet_len_mm", L)
    mass = {"iron": a["iron"] * L * rho * ks, "copper": S * acu * mlt * DENS["copper"], "magnets": a["magnets"] * Lm * DENS["magnet"], "back_iron": a["back_iron"] * Lm * 7.85e-3}
    lend = le * 1e-3 / math.pi; gmr = .2235 * (wc + h) * 1e-3; Lendc = MU0 * lend * max(.2, math.log(8 * lend / gmr) - 2)                                        # end turns of one coil as one ring, per turn^2
    Ls = (sm["pq"][0] / sm["NI"][0] * Le + Lendc * Nc) * N ** 2 / par ** 2; R = RHO_CU20 * Nc * mlt * 1e-3 * N ** 2 / (acu * 1e-6) / par ** 2; psi = sm.get("psi_cold", sm["psi_hot"]) * Le * N / par
    P = cop * NI ** 2
    return {"kM20": k20 / math.sqrt(cop), "kM80": k80 / math.sqrt(cop), "sat_T": sT, "sat_n": n, "fe_h": sm["fe_h"] * L * 1e-3 * m.get("build_factor", 1.5), "fe_e": sm["fe_e"] * L * 1e-3 * m.get("build_factor", 1.5) + sm["mag_e"] * Lm * 1e-3,
            "J_rotor_kgm2": sm["J_per_m"] * Lm * 1e-3, "mass_g": mass, "psi_m_Vs": psi, "psi_m80_Vs": sm["psi_hot"] * Le * N / par, "kT_NmA": 1.5 * p * psi, "R20_ohm": R, "Ld_H": Ls, "Lq_H": Ls, "pole_pairs": int(p), "end_turn_mm": le, "mean_turn_mm": mlt,
            "T_max_demag_Nm": Tdm, "Bmag_min_T": sm["Bmag_1pc"], "Bknee_T": Bk, "curve_NI": NI.tolist(), "curve_T80_Nm": T.tolist(), "curve_Pcu20_W": P.tolist(), "curve_I_A": (NI * par / N).tolist(), "curve_pd": [float(x * Le * N / par * k) for x, k in zip(sm["pd"], lk)], "curve_pq": [x * Le * N / par for x in sm["pq"]],
            "cogging_pp_Nm": sm["cogging_pp"] * Le, "slot_area_mm2": As, "copper_area_mm2": acu * 2, "kw": sm["kw"], "effective_length_mm": Le * 1e3, "B_tooth_T": sm["B_tooth"], "B_yoke_T": sm["B_yoke"], "cop_W_per_AT2": cop}

_maps = {}
def motor_map(motor, q=1.0, **kw):
    """All numbers for one motor. FE runs once per cross-section and process; stack, turns and fill are scaled."""
    k = (section_key(motor), q, tuple(sorted(kw.items())))
    if k not in _maps: _maps[k] = section_map(motor, q, **kw)
    return scale_map(motor, _maps[k])

def solve(motor, amp_turns, angle=0.0, temps=None, beta=0.0, q=1.0):
    """One operating point. amp_turns: peak ampere-turns of a tooth coil. angle: rotor turn from the no-cogging start, mechanical degrees (rounded to the
    gap ring, about 0.6 degrees). temps: {"magnet": C}. Returns torque both ways, flux linkages for the real stack and turns, peak fields and demag state."""
    s = section(motor, (temps or {}).get("magnet", 20.0), q); M = s.mesh; r = int(round(math.radians(angle) / M.dth)); s.solve(amp_turns, r, beta, warm=False); Le = (motor["stack_mm"] + end_effect_mm(motor)) * 1e-3; N, par = motor.get("turns", 1), motor.get("parallel", 1)
    v = (s.B[M.imag] * M.mdir[M.imag]).sum(1); a = M.A2[M.imag]; bt, by = _tooth_yoke(s)
    return {"torque_Nm": s.Tark * Le, "torque_flux_Nm": s.Tdq * Le, "psi_d_Vs": s.pd * Le * N / par, "psi_q_Vs": s.pq * Le * N / par, "B_tooth_T": bt, "B_yoke_T": by, "demag_fraction": float(a[v < s.Bknee].sum() / a.sum()), "Bmag_min_T": float(v.min()), "Bknee_T": s.Bknee, "iterations": s.its, "residual": s.res, "unknowns": M.nf, "angle_deg": math.degrees(r * M.dth), "section": s}
