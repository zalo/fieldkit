"""Compound-angle dovetail slide block: every plane at an odd angle to the axes and to the others."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt
from build123d import *
from common import finish

BIG = 400


def half(p, n):
    """Half-space n.(x-p) <= 0, as a cutter-sized box."""
    return Plane(origin=p, z_dir=Vector(*n).normalized()) * Box(BIG, BIG, BIG, align=(Align.CENTER, Align.CENTER, Align.MAX))


def poly(*hs):
    s = half(*hs[0])
    for h in hs[1:]:
        s &= half(*h)
    return s


def tilt(axis_n, *rots):
    v = Vector(*axis_n)
    for ax, a in rots:
        v = v.rotate(ax, a)
    return tuple(v)


X, Y, Z = Axis.X, Axis.Y, Axis.Z
# wedge body: raked ends, unequal side drafts, top inclined 9.4 deg along and 3.7 deg across
ends = [((46, 0, 0), tilt((1, 0, 0), (Y, -11.3), (Z, 4.1))), ((-46, 0, 0), tilt((-1, 0, 0), (Y, 6.7), (Z, -5.9)))]
body = poly(((0, 0, 0), (0, 0, -1)), ((0, 0, 34), tilt((0, 0, 1), (Y, 9.4), (X, 3.7))),
            ((0, 29, 0), tilt((0, 1, 0), (X, 7.9), (Z, 2.3))), ((0, -29, 0), tilt((0, -1, 0), (X, -4.7), (Z, 3.4))), *ends)
# male dovetail underneath: 55 deg flanks, one flank tapered 2.86 deg (1:20 gib taper)
fl = 90 - 55
tail = poly(((0, 0, 3), (0, 0, 1)), ((0, 0, -11), (0, 0, -1)), ((0, 13, 0), tilt((0, 1, 0), (X, fl))),
            ((0, -12, 0), tilt((0, -1, 0), (X, -fl), (Z, 2.86))), *ends)
part = body + tail

# female 60 deg dovetail slot across the inclined top, skewed 63 deg to the slide direction
top = Plane(origin=(0, 0, 34), x_dir=Vector(1, 0, 0), z_dir=Vector(*tilt((0, 0, 1), (Y, 9.4), (X, 3.7))))
across = top.location * Rot(0, 0, 63.4) * Plane.YZ.location
w, d, r = 9.0, 10.0, 1.4
und = w + d / tan(radians(60))
slot = make_face(Polyline((-w + 3 / tan(radians(60)), 3), (-w, 0), (-und, -d), (-und + r, -d - r), (-und + 2.6 * r, -d), (und - 2.6 * r, -d),
                          (und - r, -d - r), (und, -d), (w, 0), (w - 3 / tan(radians(60)), 3), close=True))
part -= across * extrude(slot, 90, both=True)
# oblique clamp screw hole with counterbore, not normal to any face
screw = Pos(33, -14, 24) * Rot(14.6, 21.8, 0)
part -= screw * (Cylinder(3.3, 160) + Pos(0, 0, -6) * Cylinder(5.75, 60, align=(Align.CENTER, Align.CENTER, Align.MIN)))
part = part.solids()[0]
part = part.chamfer(1.2, None, part.edges().filter_by(GeomType.LINE).group_by(Axis.Z)[0])     # deburr the slide's running edges

part = Rot(17.3, -23.9, 38.6) * part

# contract of this part: no plane normal, straight edge or hole axis near a voxel axis
dirs = [f.normal_at() for f in part.faces() if f.geom_type == GeomType.PLANE] + [e % 0.5 for e in part.edges() if e.geom_type == GeomType.LINE]
dirs.append(part.faces().filter_by(GeomType.CYLINDER)[0].axis_of_rotation.direction)
worst = min(min(v.get_angle(a), 180 - v.get_angle(a)) for v in dirs for a in (Vector(1, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1)))
print(f"closest direction to a grid axis: {worst:.2f} deg over {len(dirs)} directions")
assert worst > 4, "something is nearly grid aligned"

finish(part, "skew_dovetail_wedge", category="prismatic",
       notes=f"Worst case for axis-aligned prediction: every plane normal, straight edge and hole axis is at least {worst:.1f} deg off every grid axis; "
             "acute 55/60-degree dovetail edges, compound drafts and a skewed undercut slot give oblique creases at unrelated angles.")
