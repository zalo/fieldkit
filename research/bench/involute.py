"""Exact involute gear outlines for the gear benchmark parts (spur, herringbone, planetary).

`gear_wire` returns one closed wire: true involute flanks (spline interpolated in roll angle, max deviation < 1e-6 mm),
circular tip/root arcs and tangent root (and optional tip) fillet arcs. Angles are measured from the centre of tooth 0.
For an internal gear, use the wire as the *space* cutter: swap addendum/dedendum and round the tip instead of the root.
"""
import math
from build123d import Edge, Wire, Vector
from scipy.optimize import brentq


def inv(t):  # involute function from roll parameter t = tan(pressure angle)
    return t - math.atan(t)


def gear_wire(m, z, ha, hf, r_root, r_tip=0.0, alpha=20.0, thin=0.0, phase=0.0, n=14):
    """m: transverse module, ha/hf: addendum/dedendum [mm], thin: tooth thinning at the pitch circle [mm], phase [deg]."""
    rp = m * z / 2; rb = rp * math.cos(math.radians(alpha)); ra = rp + ha; rr = rp - hf
    half = (math.pi * m / 2 - thin) / (2 * rp) + inv(math.tan(math.radians(alpha)))  # half tooth angle at the base circle

    def P(t):  # upper flank point (roll t), tooth centred on +X
        r = rb * math.hypot(1, t); a = half - inv(t); return r * math.cos(a), r * math.sin(a)

    def N(t):  # unit normal pointing out of the tooth
        a = half - t + math.pi / 2; return math.cos(a), math.sin(a)

    ta = math.sqrt((ra / rb) ** 2 - 1); pol = lambda r, a: (r * math.cos(a), r * math.sin(a))
    seg = []  # upper half profile, tip -> root: ("arc", p, mid, q) / ("inv", t0, t1) / ("line", p, q)
    # tip
    if r_tip:
        off = lambda t, r: (P(t)[0] - r * N(t)[0], P(t)[1] - r * N(t)[1])
        t1 = brentq(lambda t: math.hypot(*off(t, r_tip)) - (ra - r_tip), ta * 0.5, ta)
        c = off(t1, r_tip); a = math.atan2(c[1], c[0]); q = P(t1); p = pol(ra, a)
        assert a > 0, "tip fillet too large"
        tip = a; seg.append(("arc", p, _mid(c, p, q, r_tip), q))
    else:
        t1 = ta; tip = half - inv(ta); assert tip > 0, "pointed tooth"
    # root: fillet tangent to the root circle and to the radial line below the base circle, or to the involute itself
    dc = rr + r_root; k = math.asin(r_root / dc)
    if rr < rb and dc * math.cos(k) <= rb:
        ac = half + k; q0 = pol(dc * math.cos(k), half); seg += [("inv", t1, 0.0)]
        if rb - dc * math.cos(k) > 1e-4: seg.append(("line", pol(rb, half), q0))
    else:
        off = lambda t: (P(t)[0] + r_root * N(t)[0], P(t)[1] + r_root * N(t)[1])
        t0 = brentq(lambda t: math.hypot(*off(t)) - dc, 0, t1)
        c = off(t0); ac = math.atan2(c[1], c[0]); q0 = P(t0); seg.append(("inv", t1, t0))
    c = pol(dc, ac); e = pol(rr, ac); seg.append(("arc", q0, _mid(c, q0, e, r_root), e))
    pitch = 2 * math.pi / z; assert ac < pitch / 2, "root fillets overlap"

    edges = []
    for i in range(z):
        th = math.radians(phase) + i * pitch; cs, sn = math.cos(th), math.sin(th)
        def X(p, s=1): return Vector(p[0] * cs - s * p[1] * sn, p[0] * sn + s * p[1] * cs, 0)
        up, lo = [], []
        for s, out in ((1, up), (-1, lo)):
            for g in seg:
                if g[0] == "arc": ed = Edge.make_three_point_arc(X(g[1], s), X(g[2], s), X(g[3], s))
                elif g[0] == "line": ed = Edge.make_line(X(g[1], s), X(g[2], s))
                else:
                    u = [g[1] + (g[2] - g[1]) * j / (n - 1) for j in range(n)]
                    # d/dt of the involute is rb*t along direction (half - t); parametrise by |t - t1| so it increases
                    tan = [(-rb * t * math.cos(half - t), -rb * t * math.sin(half - t)) for t in (u[0], u[-1])]
                    if abs(u[-1]) < 1e-9: tan = None
                    ed = Edge.make_spline([X(P(t), s) for t in u], tangents=[X(v, s) for v in tan] if tan else None,
                                          parameters=[g[1] - t for t in u], scale=False)
                out.append(ed)
        edges += lo[::-1]
        edges.append(Edge.make_three_point_arc(X(pol(ra, -tip)), X(pol(ra, 0)), X(pol(ra, tip))))
        edges += up
        edges.append(Edge.make_three_point_arc(X(pol(rr, ac)), X(pol(rr, pitch / 2)), X(pol(rr, pitch - ac))))
    w = Wire(edges)
    assert w.is_closed, "gear outline is open"
    return w


def _mid(c, p, q, r):
    v = (p[0] + q[0] - 2 * c[0], p[1] + q[1] - 2 * c[1]); L = math.hypot(*v)
    return c[0] + r * v[0] / L, c[1] + r * v[1] / L
