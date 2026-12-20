import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build123d import *
from common import finish

W, H, T = 320.0, 200.0, 5.0
VENT_D, PIN_D, ENGRAVE = 0.8, 0.4, 0.3
FONT = "Liberation Sans"

# everything that goes straight through is cut in 2D, then extruded once
sk = RectangleRounded(W, H, 12)
sk -= Pos(-70, 30) * RectangleRounded(110, 70, 5)                                  # display window
sk -= Pos(40, 45) * Circle(11) + Pos(80, 45) * Circle(11)                           # push buttons
sk -= Pos(120, 45) * (Circle(8) - Pos(9, 0) * Rectangle(4, 20))                     # rotary switch with anti-rotation flat
sk -= [Pos(110, -20) * loc * Circle(VENT_D / 2) for loc in HexLocations(1.5, 14, 14)]          # acoustic vent, 196 holes
sk -= [loc * Circle(PIN_D / 2) for loc in Locations(*[(-110 + 2.54 * i, -30) for i in range(12)])]  # light-pipe micro holes
panel = extrude(sk, T, dir=(0, 0, 1))
top = panel.faces().sort_by(Axis.Z)[-1]
panel = chamfer(top.outer_wire().edges(), 0.8)
for x in (-1, 1):
    for y in (-1, 1):
        panel -= Pos(x * (W / 2 - 12), y * (H / 2 - 12), T) * CounterSinkHole(2.7, 5.6, T)

# engraving: large title, 2.2 mm legend text (stroke about 0.25 mm) and a 100 mm vernier-like scale with 0.15 mm lines
eng = Pos(-60, -62) * Text("FIELD UNIT 07", 14, font=FONT, font_style=FontStyle.BOLD)
eng += Pos(-96, -36) * Text("S/N 0042-A  REV C", 2.2, font=FONT)
eng += [Pos(40, 28) * Text("RUN", 3, font=FONT), Pos(80, 28) * Text("STOP", 3, font=FONT), Pos(120, 28) * Text("MODE", 3, font=FONT)]
ticks = []
for i in range(51):
    h = 6.0 if i % 10 == 0 else 4.5 if i % 5 == 0 else 3.0
    ticks.append(Pos(-110 + 2 * i, -84 + h / 2) * Rectangle(0.15, h))
eng += ticks
panel -= Pos(0, 0, T - ENGRAVE) * extrude(eng, 1.0, dir=(0, 0, 1))
finish(panel, "engraved_vent_panel", category="multiscale",
       notes="0.15 mm engraved lines, 0.4 mm holes and 2 mm text on a 377 mm plate (diagonal/feature 2500): tiny detail on otherwise linear field")
