"""Honeycomb core panel: open hexagonal cells with 1 mm webs, solid edge close-out and four potted inserts."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import sqrt
from build123d import *
from common import finish

LX, LY, H = 150.0, 100.0, 14.0
AF, WEB, EDGE = 8.6, 1.0, 1.6                      # cell across flats, web, edge close-out
INSERT_R, INSERT_HOLE = 8.0, 3.2
P = AF + WEB                                       # cell pitch

ins = [(x, y) for x in (-60, 60) for y in (-35, 35)]
window = RectangleRounded(LX - 2 * EDGE, LY - 2 * EDGE, 4)
keep = window - [Pos(x, y) * Circle(INSERT_R) for x, y in ins]
full = AF * AF * sqrt(3) / 2
cells = []
for j in range(-8, 9):
    for i in range(-9, 10):
        c = Pos((i + 0.5 * (j % 2)) * P, j * P * sqrt(3) / 2) * RegularPolygon(AF / 2, 6, major_radius=False, rotation=30)
        if abs(c.center().X) > LX / 2 + P or abs(c.center().Y) > LY / 2 + P:
            continue
        near = any((c.center().X - x) ** 2 + (c.center().Y - y) ** 2 < (INSERT_R + AF) ** 2 for x, y in ins)
        inside = abs(c.center().X) < LX / 2 - EDGE - AF and abs(c.center().Y) < LY / 2 - EDGE - AF
        if near or not inside:
            for f in (c & keep).faces():
                if f.area > 0.2 * full:            # smaller slivers stay solid, as potting compound would leave them
                    cells.append(f)
        else:
            cells += c.faces()
print(len(cells), "cells")
panel = RectangleRounded(LX, LY, 5) - [Pos(x, y) * Circle(INSERT_HOLE) for x, y in ins]
face = Face(panel.faces()[0].outer_wire(), [*panel.faces()[0].inner_wires(), *[f.outer_wire() for f in cells]])
part = Part() + Solid.extrude(face, Vector(0, 0, H))
part -= [Pos(x, y, H) * Cylinder(4.6, 6) for x, y in ins]           # insert counterbores
finish(part, "honeycomb_core_panel", category="thinwall",
       notes=f"{len(cells)} hexagonal through cells with 1 mm webs (0.55% of diagonal): dense 2D-periodic lattice of straight walls with "
             "three-way 120 deg junctions, invariant along Z, broken by round inserts and clipped border cells.")
