"""Axial turbine blade: twisted, tapered, cambered airfoil on a platform with a fir-tree root."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, atan, radians
from build123d import *
from common import finish

SPAN, NSEC = 95.0, 7            # airfoil height, loft sections
CHORD, THICK, CAMBER, TWIST, TE = (42, 27), (0.17, 0.075), (0.17, 0.07), (8, 48), (0.55, 0.30)  # root, tip
PLAT = (50, 30, 5)              # platform x, y, z
ROOT_FILLET = 1.6


def lerp(ab, t):
    return ab[0] + (ab[1] - ab[0]) * t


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


def section(t):
    c, tk, m, te = (lerp(p, t) for p in (CHORD, THICK, CAMBER, TE))
    return Pos(0, 0, SPAN * t) * Rot(0, 0, -lerp(TWIST, t)) * Face(airfoil_wire(c, tk, m, te, 0.45, 0.6 * m))


blade = loft([section(i / (NSEC - 1)) for i in range(NSEC)])
platform = Pos(0, 0, -PLAT[2] / 2) * Box(*PLAT)
platform = fillet(platform.edges().filter_by(Axis.Z), 2)

# fir-tree root: three lobes of decreasing width, extruded along the disc axis (X)
half = [(9, -4), (9, -9), (6.2, -11.5), (6.2, -13), (8.2, -15), (8.2, -16.5), (4.6, -19.5), (4.6, -21), (6.4, -22.8), (6.4, -24.3), (4.0, -27.5)]
prof = make_face(Plane.YZ * Polyline(*half, *[(-y, z) for y, z in half[::-1]], close=True))
root = extrude(prof, 22, both=True)
root = fillet([e for e in root.edges().filter_by(Axis.X) if e.center().Z < -8], 0.7)

body = platform + root
part = body + blade
joint = [e for e in part.edges() if abs(e.bounding_box().max.Z) < 1e-3 and abs(e.bounding_box().min.Z) < 1e-3
         and e.geom_type not in (GeomType.LINE,) and abs(e.center().X) < 24 and e.bounding_box().size.Y < 28 and not (e.geom_type == GeomType.CIRCLE and e.radius > 1.5)]
part = fillet(joint, ROOT_FILLET)
finish(part, "turbine_blade_twisted", category="freeform",
       notes="Lofted B-spline airfoil with 40 deg twist and taper; trailing edge thins to 0.3 mm (0.2% of diagonal) so two opposing "
             "surfaces share voxels; concave root fillet and small-radius fir-tree root give mixed curvature scales.")
