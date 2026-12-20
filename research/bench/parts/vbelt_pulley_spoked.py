"""Two-groove SPA V-belt pulley with five tapered elliptical arms."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt, atan2, degrees
from build123d import *
from common import finish

C, MIN = Align.CENTER, Align.MIN
RO, WID, E, NG = 92.75, 35.0, 15.0, 2                          # outside radius, face width, groove pitch, grooves
G_TOP, G_DEEP, G_ANG = 12.7, 13.8, 38.0                        # groove top width, depth, included angle
RI = 71.5                                                      # rim inside radius
HUB_R, HUB_L, BORE_R = 27.0, 44.0, 12.5
ARMS = 5

g_bot = G_TOP / 2 - G_DEEP * tan(radians(G_ANG / 2))
pts = [(RI, -WID / 2 + 1.5), (RI + 1.5, -WID / 2), (RO - 0.8, -WID / 2), (RO, -WID / 2 + 0.8)]
for i in range(NG):
    z = E * (i - (NG - 1) / 2)
    pts += [(RO, z - G_TOP / 2), (RO - G_DEEP, z - g_bot), (RO - G_DEEP, z + g_bot), (RO, z + G_TOP / 2)]
pts += [(RO, WID / 2 - 0.8), (RO - 0.8, WID / 2), (RI + 1.5, WID / 2), (RI, WID / 2 - 1.5)]
rim_prof = make_face(Polyline(*pts, close=True))
rim_prof = fillet(rim_prof.vertices().filter_by(lambda v: abs(v.X - (RO - G_DEEP)) < 1e-6), 0.9)
rim_prof = fillet(rim_prof.vertices().filter_by(lambda v: abs(v.X - RO) < 1e-6 and abs(v.Y) < WID / 2 - 1), 0.6)
rim = revolve(Plane.XZ * rim_prof, Axis.Z)
hub = Cylinder(HUB_R, HUB_L)
hub = chamfer(hub.edges().filter_by(GeomType.CIRCLE), 1.5)

arm = loft([Plane.YZ.offset(18) * Ellipse(10.0, 6.0), Plane.YZ.offset(74) * Ellipse(8.0, 4.4)])
part = rim + hub + [Rot(0, 0, 36 + 72 * k) * arm for k in range(ARMS)]      # rim/hub seam at 0 deg falls between arms
junction = part.edges().filter_by(lambda e: e.geom_type not in (GeomType.CIRCLE, GeomType.LINE)
                                  and abs(e.center().Z) < 7 and max(abs(v.Z) for v in e.vertices()) < 7)
print("arm junction edges:", len(junction))
part = fillet(junction, 4)

part -= Cylinder(BORE_R, HUB_L + 2)
part = chamfer(part.edges().filter_by(GeomType.CIRCLE).filter_by(lambda e: abs(e.radius - BORE_R) < 1e-5), 1)
key = Rot(0, 0, 72) * Pos(0, 0, -HUB_L / 2 - 1) * Box(BORE_R + 3.3, 8, HUB_L + 2, align=(MIN, C, MIN))
part -= key
part -= Rot(0, 0, 72) * Pos(10, 0, 14) * Rot(0, 90, 0) * Cylinder(2.5, 20, align=(C, C, MIN))      # set-screw hole over the key

finish(part, "vbelt_pulley_spoked", category="turned",
       notes="Axisymmetric rim and hub joined by five free-form tapered elliptical arms with R4 variable-curvature blends; 5-fold symmetry never "
             "matches the grid, large through-windows make wide exterior medial sheets, sharp 38-degree V-grooves around the rim.")
