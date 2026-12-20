"""Four-blade fixed-pitch marine propeller with skewed blades, tapered hub, bore and keyway."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, cos, sin, atan2, atan, radians
from build123d import *
from common import finish

R, PITCH, BLADES, BORE = 90.0, 150.0, 4, 8.0
ROOT, NSEC = 0.13, 11            # radius fraction where the blade starts (inside the hub), number of loft sections
TE = 0.4                                                              # trailing edge thickness


def airfoil_wire(c, tk, m, te, ox, oy, n=12):
    """Chord c, thickness ratio tk, parabolic camber m, trailing-edge thickness te; origin at chord fraction (ox, oy).
    Suction spline + tangent trailing-edge arc + pressure spline. Parameter s = sqrt(x) is smooth round the nose."""
    def side(s, sg):
        x = s * s
        yt = sg * (5 * tk * (0.2969 * s - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + te / c / 2 * x)
        a = atan(4 * m * (1 - 2 * x))
        return Vector((x - yt * sin(a) - ox) * c, (4 * m * x * (1 - x) + yt * cos(a) - oy) * c)
    d = lambda s, sg: (side(s + 1e-5, sg) - side(s - 1e-5, sg)) / 2e-5
    ss = [i / n for i in range(n + 1)]
    spl = lambda sg: Edge.make_spline([side(s, sg) for s in ss], [d(0, sg), d(1, sg)], parameters=ss, scale=False)
    p, q, u, v = side(1, 1), side(1, -1), d(1, 1).normalized(), d(1, -1).normalized()
    b = radians(u.get_angle(v)) / 2                      # half wedge angle
    mid = (p + q) / 2 + (u + v).normalized() * ((p - q).length / 2 * (1 - sin(b)) / cos(b))
    return Wire([spl(1), Edge.make_three_point_arc(p, mid, q), spl(-1)])


def section(u):
    """Blade section at u in [0, 1]; radius, chord, thickness and skew are smooth in u so the outline rounds off at the tip."""
    x = ROOT + (1 - ROOT) * sin(pi / 2 * u)                         # radius fraction
    r = x * R
    c = 26 * (1 - u) + 12 * u + 142 * u * (1 - u)                   # chord
    t = 0.65 + 7.4 * ((1 - x) / (1 - ROOT)) ** 1.2                  # max thickness
    skew = 14 * u**3 - 5 * u * (1 - u)                              # chordwise shift
    phi = atan2(PITCH, 2 * pi * r)
    plane = Plane(origin=(r, 0, 0), x_dir=(0, cos(phi), sin(phi)), z_dir=(1, 0, 0))
    return plane * Face(airfoil_wire(c, t / c, 0.03, TE, 0.5 - skew / c, 0))


blade = loft([section(k / (NSEC - 1)) for k in range(NSEC)])
hub_prof = make_face(Plane.XZ * (Polyline((0, -22), (17, -22), (20, 22), (0, 22), close=True)))
hub = Rot(0, 0, 45) * revolve(hub_prof, Axis.Z)      # seam between blades
part = hub + [Rot(0, 0, 360 / BLADES * k) * blade for k in range(BLADES)]
# blade/hub joints: edges of the hub cone that are not its end circles or seam
joint = [e for e in part.faces().filter_by(GeomType.CONE)[0].edges()
         if abs(e.center().Z) < 21 and e.geom_type not in (GeomType.CIRCLE, GeomType.LINE)]
part = fillet(joint, 2.0)
part = fillet([e for e in part.edges().filter_by(GeomType.CIRCLE) if abs(abs(e.center().Z) - 22) < 1e-3], 2.0)
part -= Cylinder(BORE, 60)
part -= Pos(BORE, 0, 0) * Box(5, 5, 60)
finish(part, "marine_propeller_4blade", category="freeform",
       notes="Skewed variable-pitch B-spline blades whose tips and edges thin to 0.4-0.65 mm on a 180 mm wheel; thin sheets at steep, "
             "changing angles to the grid, a strong medial axis inside each blade and large empty space between them.")
