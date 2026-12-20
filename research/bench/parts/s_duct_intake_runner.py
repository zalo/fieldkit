"""Intake manifold runner: S-shaped duct on a 3D spline, round inlet morphing to a flat rounded-rectangle port, two flanges, injector boss."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, cos, sin
from build123d import *
from common import finish

WALL, NSEC, N = 2.5, 11, 24
path = Edge.make_spline([(0, 0, 0), (12, 6, 45), (48, 30, 85), (70, 46, 130), (72, 48, 170)],
                        tangents=[(0, 0, 1), (0, 0, 1)])
lerp = lambda a, b, t: a + (b - a) * t
ease = lambda t: t * t * (3 - 2 * t)


def frame(t):
    z = path.tangent_at(t)
    return Plane(origin=path.position_at(t), x_dir=(Vector(1, 0, 0) - z * z.X).normalized(), z_dir=z)


def section(t, grow):
    """Superellipse section normal to the path: circle r 20 -> 48 x 24 port."""
    e = ease(t)
    a, b, n = lerp(20, 24, e) + grow, lerp(20, 12, e) + grow, lerp(2, 4, e)
    pts = []
    for k in range(N):
        c, s = cos(2 * pi * k / N), sin(2 * pi * k / N)
        r = (abs(c / a) ** n + abs(s / b) ** n) ** (-1 / n)
        pts.append(Vector(r * c, r * s))
    ring = Edge.make_spline(pts, periodic=True, parameters=[k / N for k in range(N + 1)])
    return frame(t) * Face(Wire([ring]))


ts = [k / (NSEC - 1) for k in range(NSEC)]
outer, inner = (loft([section(t, g) for t in ts]) for g in (WALL, 0))

# flanges: round 4-bolt inlet at z = 0, rectangular port flange at the head end
f_in = extrude(Circle(38) - PolarLocations(31, 4, start_angle=45) * Circle(3.4), 8)
end = Pos(*path.position_at(1))
f_out = extrude(end * (RectangleRounded(82, 46, 9) - GridLocations(66, 30, 2, 2) * Circle(3.3)), -9)
part = outer + [f_in, f_out]
joint = [e for e in part.edges() if e.geom_type == GeomType.BSPLINE and min(abs(e.center().Z - 8), abs(e.center().Z - 161)) < 0.05]
assert len(joint) == 2, len(joint)
part = fillet(joint, 3.0)

# injector boss, tilted into the runner downstream of the bend
q = path.position_at(0.74)
boss = Plane(origin=q, x_dir=(1, 0, 0), z_dir=(0.1, -0.85, 0.75))
part += boss * Cylinder(9, 34, align=(Align.CENTER, Align.CENTER, Align.MIN))
part -= inner
part -= boss * Cylinder(5, 60, align=(Align.CENTER, Align.CENTER, Align.MIN))
part -= boss * Pos(0, 0, 26) * Cylinder(6.5, 30, align=(Align.CENTER, Align.CENTER, Align.MIN))
finish(part, "s_duct_intake_runner", category="freeform",
       notes="Section morphs from circle to rounded rectangle along a 3D S-spline: nested B-spline tubes with a 2.5 mm wall that follow no "
             "grid axis, a through passage (genus > 0), saddle-shaped inner bends and an oblique boss/bore intersection.")
