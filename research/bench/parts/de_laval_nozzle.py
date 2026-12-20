"""De Laval rocket nozzle: C2 spline contour revolved exactly, regenerative-style varying wall."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt, atan2, degrees
from build123d import *
from common import finish

import numpy as np
C, MIN = Align.CENTER, Align.MIN
RT, RC, RE = 15.0, 32.0, 60.0                                   # throat, chamber, exit radii (area ratio 16)
X0, XC, XE = -95.0, -48.0, 130.0                                # injector face, end of cylindrical chamber, exit plane

TH_E = radians(8)                                               # lip half-angle
P0, P1, P2 = np.array([10.0, 18.0]), np.array([64.7, 50.8]), np.array([XE, RE])    # Rao parabola: leaves the throat at 31 deg

# hot-gas contour: ONE C2 interpolating spline through cosine-convergent, throat and parabolic-bell stations
gas_pts = [(x, RT + (RC - RT) / 2 * (1 - cos(np.pi * x / XC))) for x in np.linspace(XC, 0, 5)]
gas_pts += [tuple((1 - t) ** 2 * P0 + 2 * t * (1 - t) * P1 + t * t * P2) for t in np.linspace(0, 1, 7)]
gas = Spline(*gas_pts, tangents=[(1, 0), (cos(TH_E), sin(TH_E))], tangent_scalars=(1, 1))
wall_t = [(XC, 4.0), (0, 5.0), (XE, 1.8)]                       # wall thickness schedule (x, t), smoothstep between


def cold(t):
    """Point on the cold side: normal offset of the gas contour by the local wall thickness."""
    q, d = gas @ t, gas % t
    for (xa, ta), (xb, tb) in zip(wall_t, wall_t[1:]):
        if q.X <= xb + 1e-9:
            u = min(max((q.X - xa) / (xb - xa), 0), 1)
            w = ta + (tb - ta) * u * u * (3 - 2 * u)
            break
    return (q.X - d.Y * w, q.Y + d.X * w)


outer_pts = [cold(t) for t in np.linspace(0, 1, 15)]
lip = outer_pts[-1]
wall = Spline(*outer_pts, tangents=[(1, 0), (cos(TH_E), sin(TH_E))], tangent_scalars=(1, 1))


def check(curve, label):
    """Convergent-divergent with exactly two inflections and one throat, i.e. no spline ripple."""
    P = np.array([[(curve @ t).X, (curve @ t).Y] for t in np.linspace(0, 1, 1501)])
    ang = np.unwrap(np.arctan2(*np.diff(P, axis=0).T[::-1]))
    turn = np.sign(np.diff(ang))[5:-5]
    i = int(P[:, 1].argmin())
    print(f"{label}: throat r={P[i, 1]:.3f} at x={P[i, 0]:.2f}, inflections={int((np.diff(turn) != 0).sum())}, max angle {degrees(ang.max()):.1f} deg")
    assert (np.diff(turn) != 0).sum() == 2 and (np.diff(np.sign(ang[5:-5])) != 0).sum() == 1, f"{label} contour ripples"


check(gas, "gas side"); check(wall, "cold side")
FL_R, FL_T = 56.0, 10.0
rc = outer_pts[0][1]
line = Curve() + [Line((X0, RC), (XC, RC)), gas, Line((XE, RE), lip), wall, Line((XC, rc), (X0 + FL_T, rc)),
                  Line((X0 + FL_T, rc), (X0 + FL_T, FL_R)), Line((X0 + FL_T, FL_R), (X0, FL_R)), Line((X0, FL_R), (X0, RC))]
prof = make_face(line)
near = lambda x, y: min(prof.vertices(), key=lambda v: (v.X - x) ** 2 + (v.Y - y) ** 2)
prof = fillet(near(X0 + FL_T, rc), 4)
prof = chamfer([near(X0 + FL_T, FL_R), near(X0, FL_R)], 1)
part = revolve(prof, Axis.X)

# injector joint: O-ring gland and 12 bolts
part -= Pos(X0, 0, 0) * Rot(0, 90, 0) * (Cylinder(39.6, 2.6, align=(C, C, MIN)) - Cylinder(36.0, 2.6, align=(C, C, MIN)))
for loc in PolarLocations(48, 12, start_angle=7.5):
    part -= Pos(X0 - 1, 0, 0) * Rot(0, 90, 0) * loc * Cylinder(3.3, FL_T + 2, align=(C, C, MIN))

finish(part, "de_laval_nozzle", category="turned",
       notes="Smooth doubly-curved surface of revolution from an exact C2 B-spline (no arcs, curvature changes sign either side of "
             "the throat); thin shell tapering 5 -> 1.8 mm gives two near-parallel curved sheets with a smoothly varying gap and strong focal curvature at the throat.")
