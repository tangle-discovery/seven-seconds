"""Involute teeth as exact edges: flanks and root fillets as splines through computed points, tips and roots as arcs.
Outside gears get the true trochoid a rack with a rounded tip leaves (ISO 53 profile A rounded to 0.38 m where it fits).
Rings get a circular fillet tangent to flank and root circle. Teeth are thinned by `thin` mm each flank, measured on the
pitch circle, so that gears at the exact centre distance do not touch: that play is the backlash the tolerance work needs."""
import math
import numpy as np
from build123d import Edge, Face, Wire, Vector, extrude, Plane, Solid
AL = math.radians(20.0)
inv = lambda a: math.tan(a) - a


def _rot(p, a):
    c, s = math.cos(a), math.sin(a); p = np.atleast_2d(p)
    return np.c_[p[:, 0] * c - p[:, 1] * s, p[:, 0] * s + p[:, 1] * c]


def external_half(m, z, x, ra, thin=0.02, rho=0.38, ha0=1.25, n=5):
    """One flank of one tooth centred on +x, upper side, from the root circle to the tip. Returns (fillet points, flank points)."""
    r, rb = m * z / 2, m * z / 2 * math.cos(AL)
    half = (math.pi / 2 + 2 * x * math.tan(AL)) / z - thin / r            # half tooth angle on the pitch circle
    flank = lambda R: half + inv(AL) - inv(math.acos(min(1.0, rb / R)))   # half tooth angle at radius R
    # rack tip centre: h below the pitch line, c0 to the side of the space centre
    rho = min(rho, (math.pi / 4 - ha0 * math.tan(AL)) / ((1 - math.sin(AL)) / math.cos(AL)) * 0.98)
    h = (ha0 - rho - x) * m
    c0 = m * math.pi / 4 - (ha0 - rho) * m * math.tan(AL) - rho * m / math.cos(AL)
    s = h / math.tan(AL) * np.linspace(0.0, 1.0, 7) ** 1.6
    q = []
    for u in s:                                                            # fixed frame: gear centre at 0, pitch point (0, r)
        C = np.array([u, r - h]); d = C - np.array([0.0, r]); Q = C + rho * m * d / np.linalg.norm(d)
        q.append(_rot(Q, (u - c0) / r)[0])                            # rolled back to the gear's own frame
    q = np.array(q)                                                        # space centre on +y; the flank is on the +x side turning back
    ang = np.pi / 2 - np.arctan2(q[:, 1], q[:, 0]); R = np.hypot(q[:, 0], q[:, 1])
    # ang is the angle from the space centre line toward the flank; tooth centre is pi/z away
    th = math.pi / z - ang - thin / r
    # keep the part of the trochoid below the flank
    keep = [(a, b) for a, b in zip(R, th)]
    Rf = keep[0][0]
    join = None
    for a, b in keep:
        if a > rb * 1.0001 and b <= flank(a) + 1e-9: join = a; break
    if join is None: join = max(rb * 1.0005, max(R))
    fil = np.array([(a, b) for a, b in keep if a < join - 1e-3])
    Rs = np.linspace(join, ra, n)
    fl = np.array([(a, flank(a)) for a in Rs])
    return fil, fl, Rf


def ring_half(m, z, x, ra, rf, thin=0.02, n=5, rho=0.3):
    """One flank of one tooth SPACE of an internal gear, space centred on +x, from the root (outside) to the ring's tip (inside)."""
    r, rb = m * z / 2, m * z / 2 * math.cos(AL)
    half = (math.pi / 2 + 2 * x * math.tan(AL)) / z + thin / r            # half space angle on the pitch circle
    fl_ang = lambda R, off=0.0: half + inv(AL) - inv(math.acos(min(1.0, rb / R))) - off
    rh = rho * m
    # centre of the fillet: distance rh inside the space from the flank, rh inside the root circle
    Rc = rf - rh; half_root = fl_ang(rf)
    while True:
        thc = fl_ang(Rc, rh / rb)                                          # offset involute = involute turned by rh/rb
        if thc >= 0 or rh < 0.02: break
        rh *= 0.85; Rc = rf - rh
    thc = max(thc, 0.0)
    a = math.acos(rb / Rc) if Rc > rb else 0.0
    C = np.array([Rc * math.cos(thc), Rc * math.sin(thc)])
    # tangent point on the flank: along the involute normal
    cand = []
    for base in (thc + a, thc - a):                                        # the two base circle points whose normals pass C
        d = C - rb * np.array([math.cos(base), math.sin(base)]); u = d / np.linalg.norm(d); cand += [C - u * rh, C + u * rh]
    T = min(cand, key=lambda p: abs(math.atan2(p[1], p[0]) - fl_ang(np.hypot(*p))))
    Rt = float(np.hypot(*T))
    P0 = np.array([rf * math.cos(thc), rf * math.sin(thc)])
    a0, a1 = math.atan2(*(P0 - C)[::-1]), math.atan2(*(T - C)[::-1])
    if a1 < a0: a1 += 2 * math.pi
    arc = np.array([C + rh * np.array([math.cos(t), math.sin(t)]) for t in np.linspace(a0, a1, 5)])
    Rs = np.linspace(Rt, ra, n); fl = np.array([(R, fl_ang(R)) for R in Rs])
    return arc, fl, thc


_xy = lambda R, t: (R * math.cos(t), R * math.sin(t))


def _spline(pts): return Edge.make_spline([Vector(float(x), float(y), 0) for x, y in pts])
def _arc(R, a, b): return Edge.make_three_point_arc(Vector(*_xy(R, a), 0), Vector(*_xy(R, (a + b) / 2), 0), Vector(*_xy(R, b), 0))


def _arc3(p): return Edge.make_three_point_arc(*(Vector(*p[i], 0) for i in (0, len(p) // 2, -1)))          # ring root fillets are true circles


def external_wire(m, z, x, ra, thin=0.02):
    fil, fl, Rf = external_half(m, z, x, ra, thin)
    edges = []; p = 2 * math.pi / z
    fl_xy = [_xy(R, t) for R, t in fl]; fil_xy = [_xy(R, t) for R, t in fil] + [fl_xy[0]]
    mir = lambda pts: [(a, -b) for a, b in pts]
    root_t = fil[0][1]
    for i in range(z):
        g = lambda pts: _rot(np.array(pts), i * p)
        edges.append(_spline(g(mir(fil_xy)))); edges.append(_spline(g(mir(fl_xy))))
        edges.append(_arc(ra, i * p - fl[-1][1], i * p + fl[-1][1]))
        edges.append(_spline(g(fl_xy[::-1]))); edges.append(_spline(g(fil_xy[::-1])))
        a0, a1 = i * p + root_t, (i + 1) * p - root_t
        if (a1 - a0) * Rf > 1e-3: edges.append(_arc(Rf, a0, a1))
    return Wire(edges)


def ring_wire(m, z, x, ra, rf, thin=0.02):
    arc, fl, thc = ring_half(m, z, x, ra, rf, thin)
    edges = []; p = 2 * math.pi / z
    fl_xy = [_xy(R, t) for R, t in fl]; fl_xy[0] = tuple(arc[-1])
    mir = lambda pts: np.array([(a, -b) for a, b in pts])
    for i in range(z):                                                     # spaces centred on i p; teeth between
        g = lambda pts: _rot(np.array(pts), i * p)
        if thc * rf > 1e-3: edges.append(_arc(rf, i * p - thc, i * p + thc))
        edges.append(_arc3(g(arc))); edges.append(_spline(g(fl_xy)))
        edges.append(_arc(ra, i * p + fl[-1][1], (i + 1) * p - fl[-1][1]))
        edges.append(_spline(_rot(mir(fl_xy[::-1]), (i + 1) * p))); edges.append(_arc3(_rot(mir(arc[::-1]), (i + 1) * p)))
    return Wire(edges)


def poly(wire, tol=0.004):
    """The outline as points, for flat checks."""
    out = []
    for e in wire.edges():
        n = 6 if e.geom_type.name == "BSPLINE" else 3
        out.append([e.position_at(t / n) for t in range(n)] if True else None)
    return out


def mesh_planet(theta_sun, phi, zs, zp):
    """Turn of a planet at direction phi so that its space meets the sun's tooth. Sun tooth 0 at theta_sun; planet tooth 0 at the answer."""
    us = zs * (phi - theta_sun) / (2 * math.pi)
    return phi + math.pi - 2 * math.pi / zp * (0.5 - us)


def mesh_ring(psi, phi, zp, zr):
    """Turn of the ring (its space 0 direction) so that a planet tooth at turn psi and direction phi sits in a ring space."""
    up = zp * (phi - psi) / (2 * math.pi)
    # ring space phase must equal planet tooth phase: zr (phi - th)/2pi = up (mod 1)
    return phi - 2 * math.pi / zr * up
