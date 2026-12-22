# Lattices

[Documentation](README.md)

![A straight lattice cut off by a curved face, and one whose rows follow it](images/contour.webp)

## Lattices that follow CAD faces

A cell map counts lattice cells along a face and away from it. Pass it wherever a lattice takes a cell size.

```python
import build123d as bd
import fieldkit as fk

ring = lambda r, z, x=0: bd.Wire.make_circle(r, bd.Plane((x, 0, z)))
outer = bd.Solid.loft([ring(20, 0), ring(14, 30, 6), ring(17, 60)])
inner = bd.Solid.loft([ring(14, 0), ring(8, 30, 6), ring(11, 60)])
side = lambda solid: max(solid.faces(), key=lambda f: f.area)

part = fk.cad(outer - inner, name="duct")
cells = fk.cells_between(side(inner), side(outer), cell=6, layers=1)
light = (part.shell(.8) | fk.gyroid(cells, fk.param("wall", .7, min=.3, max=1.5))) & part
print(light.thickness()["median"])

grip = fk.cells_on(side(outer), cell=(5, 5, 2), side="out")        # one layer, 2 high, on top of the face
rods = part | fk.strut_lattice("bcc", grip, .4)                    # beams between points on the true surface
dense_at_skin = fk.gyroid(grip, fk.ramp(grip.depth, 0, 2, 1., .4))
```

* To see it, open the viewer with `design.html?sample=mouse` (an imported STEP part with an open top) or `?sample=bends` (one lattice over five faces). Both are in `examples/web_samples.py`.
* `cells_on(face, cell, layers, depth=, side="in"/"out", count=(u, v))` grows cells from one face. `cells_between(first, second, cell, layers)` fills the space between two faces and turns, flips or shifts the second one so that opposite points match. The coordinates `cells.uvw` count cells and `cells.size` is their size at each point, so openings and borders can follow the rows, and struts can get thinner where the cells get smaller: see [examples/saddle.py](../examples/saddle.py).
* A face is a build123d face, or `(part, number)` for a face of an imported part.
* The number of cells is whole, so a pattern closes around a cylinder or a duct without a seam. Cells keep an even length along the face even where the CAD surface is parametrised unevenly.
* The result is cut to the cells. When the lattice is intersected with the part anyway, `cells.unclipped()` saves that step.
* `cells.u`, `cells.v`, `cells.w` and `cells.depth` are fields for grading. `fk.CellMap(uvw, size)` takes coordinates of your own.
* On planes, cylinders, cones, spheres and tori the map is a formula. On other faces it is sampled to 1/100 of a cell (`tol=`) and stored as a 16-bit image stack, 0.1 to 2.5 MB. Wall thickness and grading stay adjustable; the number of cells is fixed when the map is made.
* Cells cannot be deeper than the smallest radius of curvature on their side. You get an error with the depth that fits. For blades and other thin parts use `cells_between` with the faces on both sides.
* Several faces that touch can share one map, so rows of cells run on from face to face:

```python
import fieldkit as fk

part = fk.step("examples/step/sheet_metal_bracket_bent.step")
cells = fk.cells_on((part, [47, 65, 64, 63, 62]), (6, 6, 2.4), side="out")      # five faces, over two bends
print(cells.stretch)                                                             # how unevenly the cells had to be stretched, 1 is best
grid = part | fk.strut_lattice("cubic", cells.unclipped(), fk.param("strut", .6, min=.3, max=1.2))
```

* The faces are rolled out flat with as little stretch as possible. Straight borders and sharp edges move onto the nearest row of cells, and a closed ring gets a whole number of cells. `along=(x, y, z)` sets the direction of the rows. Bent sheet and pipes with fillets stay below a stretch of about 1.5; five faces of a cube reach 1.9, and you are told.

## Every lattice in four modes

`make_lattice(kind, cell, size, mode)` makes 27 kinds of lattice in one way. (`fk.lattice` is the module.)

```python
import fieldkit as fk

ball = fk.sphere(15)
sheet = fk.make_lattice("gyroid", 10, .8, "thin") & ball                       # the usual sheet, 0.8 mm thick
rods = fk.make_lattice("octet", 10, fk.param("d", 1.2, min=.6, max=2)) & ball  # struts 1.2 mm in diameter
pipes = fk.make_lattice("bcc", 10, 2, "thin", wall=.5) & ball                  # the same struts, hollow
rooms = fk.make_lattice("gyroid", 10, .8, "twin") & ball                       # the two spaces beside the sheet
light = fk.make_lattice("kelvin", 10, density=.15) & ball                      # the diameter that fills 15 %
for kind, k in fk.LATTICES.items(): print(kind, k.family, k.usual, k.what)
```

| Mode | Material |
|---|---|
| `solid` | one side of the surface: the struts, walls or balls, or one of the two channels of a minimal surface |
| `inverse` | the other side: exactly what `solid` leaves empty |
| `thin` | a wall centred on the surface, half of it on each side |
| `twin` | exactly what `thin` leaves empty: the separate spaces on both sides of that wall |

The surface, and what `size` means, depend on the family:

| Family | The surface is | `size` | Usual mode |
|---|---|---|---|
| minimal surfaces | the surface itself, where the formula is 0 | thickness of the wall in `thin` and `twin`; none in `solid` and `inverse` | `thin` |
| noise | the zero level of the noise | as above | `solid` |
| struts | the skin of the round struts | diameter | `solid` |
| balls | the skin of the balls | diameter | `solid` |
| honeycombs, foams | the two faces of every wall | thickness of the walls | `solid` |

| Kind | Shape |
|---|---|
| `gyroid`, `schwarz`, `diamond`, `lidinoid`, `split_p`, `neovius`, `iwp` | minimal surfaces, with the [formulas nTop lists](https://docs.ntop.com/help-articles/knowledge-base/lattices/what-equations-are-used-to-create-the-tpms-types) (I-WP: the common formula). `solid` fills about half; 38 % for the lidinoid and 47 % for I-WP |
| `spinoidal` | zero level of 36 waves of one length in random directions, after [Kumar et al. 2020](https://doi.org/10.1038/s41524-020-0341-6). `cell` is the length of the waves. It repeats after 6 cells; `seed` gives another one |
| `cubic`, `bcc`, `fcc` | edges of the cube; corners to its middle; corners to the middles of its faces |
| `octet` | `fcc` and the octahedron between the middles of the faces |
| `kelvin`, `truncated_octahedral` | **the same network**: edges of truncated octahedra that fill space |
| `truncated_cubic` | edges of cubes with cut corners, stacked face to face, all sides equally long |
| `weaire_phelan` | edges of the foam of Weaire and Phelan: bubbles with 12 and 14 sides, eight in each `cell`. The walls are flat here, which makes the two kinds of bubble differ by 3 % in volume; in a real foam they are slightly curved and equal |
| `fluorite` | bonds of CaF2: the middles of the eight small cubes to the corners and face middles around them |
| `isotruss` | `bcc` and `cubic_double` together: every node is linked to its 8 nearest and its 6 next neighbours |
| `reentrant` | columns at the corners and in the middle, others half a cell higher between them, and struts that lean back from end to end. Gets wider when pulled along z (Poisson's ratio about -0.5 for struts of a tenth of the cell) |
| `cubic_double` | two `cubic` networks half a cell apart. They do not touch: two pieces, unless a skin holds them |
| `cubic_sphere` | a ball in every cell, by default 1.1 cells wide, so that neighbours merge. Balls smaller than the cell are loose. `inverse` is a foam with round pores, open up to 1.41 cells |
| `hexagonal_honeycomb`, `square_honeycomb`, `triangular_honeycomb` | tubes along z. `cell` is the distance between opposite walls, and the side of a triangle |
| `square_reinforced_honeycomb` | square tubes with both diagonals |
| `cubic_foam`, `bcc_foam` | closed chambers between flat walls: boxes, from the three planes of the cube's faces; tetrahedra, from the six planes through its opposite edges |

* **Filament.** Which kinds print without supports, in which mode, which way up and with how large a cell: [the table in PRINTING.md](printing.md#all-lattices-of-make_lattice), and `fk.LATTICES[kind].up`. `spinoidal` needs supports; `bcc`, `fcc`, `fluorite`, `isotruss`, `reentrant` and `cubic_foam` have to be turned.
* **Names.** `cubic`, `fluorite`, `truncated_cubic`, `isotruss`, `reentrant` and the two foams follow the pictures in [nTop's list of cells](https://docs.ntop.com/help-articles/knowledge-base/lattices/what-types-of-graph-lattices-are-available). nTop draws another network under "Truncated Octahedron", with struts to the corners of the cell; truncated octahedra themselves give the [Kelvin network](https://en.wikipedia.org/wiki/Bitruncated_cubic_honeycomb), so that is what you get here. No accepted definition was found for `cubic_sphere`, `cubic_double` and `square_reinforced_honeycomb`: those are our reading of the names. `diamond` is the surface; struts along a diamond lattice are `strut_lattice("diamond")`.
* **What falls apart.** `thin` of a honeycomb or foam lines every tube or chamber with its own wall, and these do not touch each other. The same holds for `inverse`. Foams are closed, so powder or resin stays inside.
* **Sizes.** Struts and flat walls have the size you ask for. Walls of minimal surfaces are within 1 % (gyroid, Schwarz P, diamond, Split P, I-WP, spinoidal) or 2 % (lidinoid) of it in the median at 8 % of the cell. `neovius` is 5 % too thick there and 24 % at 16 %. Nine places out of ten are within 9 % (lidinoid 16 %, `neovius` 25 %). The lidinoid closes parts of its spaces from a wall of about a tenth of the cell.
* **`density`** instead of a size is the share of space that is filled, in every mode, within about 0.01. For a wall that varies with `density`, take a minimal surface in `thin` or `twin`. With a cell map or a field as `cell` it holds on average only, for cells of the right proportions.
* **`cell`** takes a number, `(x, y, z)`, a parameter, a field or a cell map, and `size` and `wall` numbers, parameters or fields. A stretched cell or a cell map holds two rows of a hexagonal or triangular honeycomb: make it 1.73 times as long the second way for regular tubes. Lattices from a cell map are cut to its space in all modes. Around an axis (`space=cylindrical(24, 10)`) `spinoidal` needs a multiple of 6 cells; on a closed cell map it fits itself in.

### Around a whole body (beta)

```python
import fieldkit as fk

part = fk.capsule((0, 0, 0), (50, 0, 10), 18)                       # or a scan: fk.mesh("foot.stl")
net = fk.wrap(part, 7).pick(fk.plane("z", 12)); print(net)          # four-sided cells all around, less what lies above z = 12
deep = lambda p, n: 4 + 10 * (n[:, 2] < -.5)                        # 4 mm of lattice, 14 mm below
shell = net.lattice(deep, .7, unit="bcc", layers=lambda p, n: 1 + (n[:, 2] < -.5), rim=1.6)
shell.save("shell.3mf")
```

Cell maps need faces with two directions. A shoe, a helmet or a grip closes on itself, and rows on it would run together in a point. `wrap` shrinks a box of cells onto the body instead, so rows only turn at its eight corners.

* `pick` keeps part of the net. With a body, the new border lies on its surface and is smooth; `rim` puts a band along it.
* `lattice` fills the space between the net and a second surface with any strut cell. Depth, layers and radius can change from place to place; where the number of layers changes, posts hold the ends.
* It is meant for shapes like a foot, a head or a grip. Holes and thin arms make the net fold, which is an error. Only struts can follow it, not walls.
* This is a beta feature: names and defaults may change. The shoe in the viewer is made with it: [examples/shoe.py](../examples/shoe.py).

## Rows steered by points (beta)

```python
import fieldkit as fk

plate = fk.box(100, 70, 6)
top = lambda p: p[:, 2] > 2.9                                         # True for the triangles to use
d = fk.steer(plate, [(-22, 0, 3, 1), (25, 12, 3, -.25)], where=top, align=False); print(d)
net = d.net(5, stretch=2)                                             # four-sided cells of about 5 mm along the directions
net.lattice(-6, .7, rim=1).save("steered.3mf")                        # struts from the top through to the underside
```

`steer` puts a direction on every place of a surface, flat or curved. The directions are as smooth as they can be, and turn only around single points. You choose these points and how the rows behave there:

| Index | Rows around the point |
|---|---|
| `1` | fan out like spokes, with rings around them |
| `.5` | bend around it like a hairpin |
| `.25` | three rows meet instead of four |
| `-.25`, `-.5` | five or six rows meet; the rows give way to both sides |

* The indices on a closed body always add up to a fixed number: 2 for anything like a ball, 0 for a ring. An open surface whose edge the rows follow has such a number too: 1 for a disc or a sole. What your points leave over is placed for you, away from them. `d.points` lists all points, `d.added` says how many are not yours.
* `guides` are rows (x, y, z, dx, dy, dz) that set a direction without a singular point. `align=False` lets rows meet open borders and sharp edges at any angle.
* `net(size, stretch)` makes cells of an even size, also a size that changes, such as `anchors(...)`. A fan of even cells needs more spokes as it grows, so rows have to start somewhere: these are small irregular corners. With a larger `stretch` cells may grow instead, and fewer rows start.
* A point with a positive index of .5 or more becomes a hub exactly there. At .25 or below it becomes a corner exactly there; in a test with 72 random points, 9 of 10 also had exactly the three or five rows, the others one more or less.
* The net is the same kind as that of `wrap`, with `pick` and `lattice`. For a shoe with fans under heel and ball see `fan` in [examples/web_samples.py](../examples/web_samples.py).
* `ways=2` gives lines for `fibres(body, d, ...)`, with .5 and -.5 as the smallest indices; inside a body the direction of the nearest surface point counts. The walls of fibres are ragged right at such a point.
* Points that lie closer together than about four cells, or right on a sharp edge, can fold single cells. A warning tells.

The directions follow [Crane et al. 2010](https://doi.org/10.1111/j.1467-8659.2010.01761.x) and [Knöppel et al. 2013](https://doi.org/10.1145/2461912.2462005), the net [Jakob et al. 2015](https://doi.org/10.1145/2816795.2818078); the code is our own.

## From a person to a part (beta)

```python
import numpy as np, fieldkit as fk

# 1. A size that is set at points: small cells under heel and ball, larger ones elsewhere
sole = fk.box(240, 80, 20, round=8)
cell = fk.anchors([(-90, 0, 0, 9, 70), (60, 0, 0, 10, 80)], 20)                 # x, y, z, value, range
struts = fk.voronoi(sole, cell, .9, clip="conforming", relax=1)                 # with a net on the surface, so that no strut ends free

# 2. A body from measured points; then its shape is changed so that marks land on marks
points = np.random.default_rng(0).normal(size=(20000, 3)); points *= 30 / np.linalg.norm(points, axis=1, keepdims=True)
scan = fk.from_points(points)                                                   # or a file: fk.from_points("scan.ply")
a = np.array([(-120, 0, 0), (120, 0, 0), (0, -40, 0), (0, 40, 0), (0, 0, 10)]); b = a * (1.05, 1.1, 1)
wider = fk.morph(a, b).struts(struts)                                           # cells stretch, struts keep their thickness

# 3. A mesh from elsewhere: put right, and with fewer triangles
m = scan.mesh(1.).repair(); print(m.repaired); m.simplify(count=5000).save("scan.ply")
```

The whole way from two scans to a pair of shoes is one command, with separate room for each foot: [examples/custom_shoe.py](../examples/custom_shoe.py). It takes about 3 seconds for a foot and writes a 3MF for each side and a report with sizes and fit.

| Step | Function | Measured, on made-up feet of known shape |
|---|---|---|
| Photos to points | `fk.photos.solid("photos/")`, with a printed sheet of markers for size and floor. Needs `pip install "fieldkit[photos]"` and an NVIDIA card | 42 calculated pictures: 55 s; points off by 0.15 mm on average |
| Points to a body | `fk.from_points` | 0.02 mm on average for a small part with noise of 0.05 mm |
| In place, and sizes | `fk.foot.stand(scan, "left")`, `fk.foot.measure(foot)` | from a scan with noise of 0.3 mm: all eight sizes within 1 mm |
| A last fitted to it | `fk.foot.fit(last, foot, width=2, toes=6)` | 0.1 mm on average, 99 % within 0.5 mm |
| Everything built around the last | `fit(...).struts(shoe)`, or `fit(...)(body)` for walls, which stretch too | the shoe stays in one piece |

* **No real foot, camera or shoe was involved so far.** The numbers show that the calculation is right, not that a shoe fits. Look at every scan and every result.
* From photos the sole of a standing foot cannot be seen. It is closed flat, so the height of the arch is not known and girths come out up to 2 % too large. Smooth bare skin gives few points; a patterned sock or marks from a washable pen help.
* `fk.edges(body, radius)` runs struts along sharp edges, as a frame for a lattice.
* A minimal surface follows a foot when its z is the distance from it: `fk.gyroid(10, .8, space=fk.vector(fk.pos.x, fk.pos.y, foot.field))`.
* What a pressure mat measured sets sizes through [`field_from_points`](modelling.md#fields-from-data).

**Compared with SuperDesigner and PollyAlign** ([what their maker says about them](https://www.pollypolymer.com/en/technology/software), read in December 2026; not tried here):

| They offer | Here |
|---|---|
| more than 13 lattice cells | 27 in `make_lattice`, each in four modes |
| Voronoi and Weaire–Phelan structures | `voronoi`; `make_lattice("weaire_phelan", ...)` |
| control nodes for thickness and density | `anchors`, or any field |
| closed solid models | every mesh is closed; `connections` tells whether it is one piece |
| mesh repair, feature edges, a chosen number of faces, conversion | `Mesh.repair`, `edges`, `simplify(count=)`; STL, OBJ, PLY, STEP, 3MF |
| a foot from photos in 30 seconds | `photos`: about a minute, and only with a computer that has an NVIDIA card |
| a last and sole deformed to the foot, each side on its own | `foot.fit`, with room for each side |
| TPMS for local control of loads | any minimal surface with a thickness from a field |
| orders sent to a factory | not part of this: a script writes the 3MF and a report |
| windows to click in, records of customers | not part of this |

## Surfaces and patterns without a repeating cell

```python
import fieldkit as fk

ball = fk.sphere(20)
s = fk.adaptive_surface(ball, cell=fk.ramp(fk.norm(fk.pos), 5, 20, 12, 6))      # large cells in the middle, small ones outside
light = s.wall(fk.param("wall", .8))                                            # a wall along the surface; or density=.3
one, other = s.side(0, gap=.4), s.side(1, gap=.4)                               # the two spaces on its sides
print(s, s.check())

holes = fk.openings(ball, cell=8, bar=fk.ramp(fk.z, -15, 5, 10, 2), depth=5)    # bars as wide as the cell close the openings
cup = (ball.shell(2) - holes).connected()                                       # drops scraps that touch the part nowhere
plate = fk.box(60, 40, 3)
stiff = plate | fk.ribs(plate, cell=14, width=1.2, height=5, within="+z")
```

* `adaptive_surface(within, cell, seed=, quality=, seeds=)` makes an irregular minimal surface with cells as small or large as a field says. It is equally stiff in all directions to within about 3 % (a gyroid of the same weight varies by 17 %) and separates two spaces that are each connected. `check()` reports how close the mean curvature is to zero. In a wall that is thinner than the cells it shows only slices of itself, with gaps of all sizes. There, pack the cells on the middle of the wall: `seeds=part.offset(-wall / 2)`, with cells 1.5 to 2 times as wide as the wall is thick. Then every cell opens to both sides; narrower cells close, wider ones leave larger gaps (8 mm wall: 9 % open at 9 to 13 mm, 32 % at 11 to 15 mm, 52 % at 13 to 17 mm).
* This kind of structure is sold as *spherene* by Spherene AG, who hold the trademark and patents, among them US 12427722 on a construction from the edges of Voronoi cells. fieldkit packs soft balls and relaxes the surface around them instead. Whether a product touches those patents is a question for a patent attorney.
* `openings(on, cell, bar, round=, depth=, within=, least=)` are rounded holes spread evenly over the surface of a body, `ribs(on, cell, width, height, side=, within=)` stand on the lines between such cells. `within` is a body or a side such as `"+z"`.
* `connected()` finds loose pieces for the present values of the parameters.

Random lattices of straight struts come from Voronoi cells:

```python
import fieldkit as fk

shell = fk.sphere(24).shell(8)
foam = fk.voronoi(shell, cell=8, radius=.5, clip="conforming")                              # a net of struts closes the surface
upright = fk.voronoi(shell, cell=8, radius=.5, clip="conforming", seeds=fk.sphere(20))      # cells on the middle of the wall
```

* With `seeds="surface"`, or a body in the middle of a wall, the struts stand upright on the surface. In a pad of the same weight this was 3.6 times as stiff under pressure and 2.8 times as soft sideways as the random arrangement. That is a linear result; it says nothing about when the struts buckle.
* `cell` and `radius` can be fields. `clip` also takes `"cut"`, `"trimmed"`, `"surface"` and `"unconstrained"`. STL and OBJ files can be filled as well: `fk.voronoi(fk.mesh("scan.obj"), ...)`.

## Soft, directed and folding structures

```python
import math
import fieldkit as fk

block = fk.box(40, 40, 20)
round_ = fk.vector(-fk.y, fk.x, 0.)                                        # directions that run round the z axis
rings = fk.fibres(block, along=round_, cell=6, wall=.8)                    # stiff along those directions, soft across
cells = fk.oriented_cells(block, along=round_, cell=8, waves=3)            # the same for other lattices
turned = fk.gyroid(cells, .8) & block

sheet = fk.auxetic(cell=12, wall=1.) & fk.box(120, 124.7, 6)               # grows in both directions when it is pulled in one
hinge = fk.pivot(radius=20, leaf=1.2, count=14, axis="z", height=10)       # turns about z, and hardly moves otherwise
halves = hinge - (fk.slab("y", -1, 1) - hinge.disc)                        # cut the rim: one half for each part
print(fk.effective(fk.auxetic(10, .8), (10, 10 * fk.auxetic_ratio(), 10), "TPU 95A"))
```

**Fibres.** `fibres` follows [Tricard et al. 2020](https://doi.org/10.1145/3414685.3417790): two waves of phasor noise make diamond-shaped tubes along any field of directions, for example `result.principal` of a stress study.

* Diamonds print without supports in every direction. They are also uneven across the fibres, by up to 39 to 1 at 19 % fill. `profile="hexagon"` is equally soft all round, still 13 times softer than along the fibres, but has level walls.
* `spread` lets the directions wander by an angle, which evens the stiffness out. Computed values follow the measurements of the paper: closely with `spread=0`, and within a factor of about two elsewhere.
* Where directions fan out, tubes have to fork. `cells.forks` is the length of those lines in mm.

**Auxetic sheets.** The Poisson's ratio of the sheet above is about -0.9 and -0.8 in its two directions. Such a sheet curves into a dome. In a test with equal moments on all edges it bent into one 5 to 6 times as easily as a honeycomb, at a similar stiffness for bending one way. Use it over knees, elbows and knuckles. `space=` or a cell map wraps it around a part. Let borders run through the middle of the uprights, at whole or half cells of the height, or loose ends remain.

**Hinges.** `pivot` is a spoked wheel. Its leaves point at the axis, so turning only bends them, while every shift pulls on them. Compared with other fillings of the same weight in the same ring (TPU, 48 mm wide, 10 mm thick):

| Filling | Turning, N mm per degree | Pulling apart, N/mm | Pulling stiffness x radius² / turning stiffness |
|---|---:|---:|---:|
| `pivot`, 14 leaves | 0.9 | 26 | 288 |
| leaves from `oriented_cells`, which fork outwards | 0.3 | 14 | 471 |
| honeycomb | 0.9 | 3.2 | 38 |
| gyroid | 2.7 | 8.2 | 30 |
| auxetic | 0.2 | 0.7 | 47 |

The stiffness grows with the third power of `leaf`.

A hinge needs room to turn. One of its two cuts opens, but the other one closes, so a plain slit there jams after a few degrees. Give `pivot` the cuts as `gaps`, each with a direction and a swing, and subtract `.gap` from the part:

```python
import fieldkit as fk

swing = fk.pivot(radius=20, leaf=1.2, count=14, axis="z", height=6, turn=90, gaps=[(90, 0), (240, 60)])      # may turn by 60 degrees
plate = ((fk.box(90, 120, 6) - swing.solid) | swing) - swing.gap                                             # one print, two parts
left, right = plate & fk.plane("x", 0), plate - fk.plane("x", 0)
print(fk.swing(left - swing.solid, right - swing.solid, "z", angles=range(0, 61, 20)))                       # the room that is left at every angle
swing.turned(plate, 40).preview("turned.png", views=("top",))                                                # what it looks like, leaves bent
```

* The wedge runs from its direction by the swing in the positive sense. The part in front of it is the one that turns. Leaves that would end in a gap are left out.
* `fk.swing(moving, fixed, axis, at, angles)` turns one body and gives the smallest gap at each angle and where it is, negative if the two collide. It works for any two bodies, not only for hinges. Leave the leaves out, since they bend.
* `hinge.turned(part, angle)` takes a number or a parameter, so a slider can show the movement. The shape to print is the one at 0.
* Leaves cannot get shorter, so turning also stretches them: by about 2 % at 25 degrees and 11 % at 60 degrees in the samples below. `fk.study` does not see that, since it computes small movements. Expect a hinge to stiffen towards the end of its range.
* Compute hinges with at least three cells across every gap, between leaves and in the slits: a narrower gap counts as partly joined. With cells of 1 mm, a slit of 3 mm made a jaw 40 times too stiff.

`examples/web_samples.py` uses all three. Free movement was checked with `fk.swing`, stiffness computed in TPU 95A:

| Sample | Range, degrees | Smallest gap, mm | Turning, N mm per degree | Sideways | Highest stress, MPa per degree |
|---|---:|---:|---:|---:|---:|
| `head`, jaw on two hinges | 25 | 2.9 | 6.3 | 1.4 mm per N at the chin | 0.14 |
| `knee`, two hinges and the front | 60 | 2.9 | 69 | 486 (7 times as stiff) | 0.15 |
| `finger`, one joint | 58 | 1.2 | 0.72 | 32 (45 times as stiff) | 0.18 |

The jaw weighs 51 g and hangs open by about 4 degrees. It opens to 15 degrees with 0.9 N at the chin, and at 25 degrees the highest stress is about 3.4 MPa, where TPU 95A is listed with 8.6. At the end of their range the knee and the finger reach about 9 and 10 MPa at their worst points, so use a softer filament (TPU 85A) or thinner leaves if they have to bend that far often. A finger joint twists almost as easily as it bends (1.5 N mm per degree).

## Zones of different density

Soft robots, grips and cushions often are one lattice with regions of different density: open where the part should bend, denser where it should hold its shape. Draw the regions as bodies over the part and give each one a value:

```python
import fieldkit as fk

finger = fk.box(18, 16, 80, round=3)                                                   # its front is at -y
joints = sum(fk.box(30, 26, 14).move(0, -7, z) for z in (-20, 8, 30)) & fk.plane("y", 5.5)
back = ~fk.plane("y", 5.5)
density = fk.zones([(joints, .2), (back, .5)], other=.42)                              # the first body that holds a point decides
soft = (fk.gyroid(8, density=density) & finger).color(fk.zones([(joints, (.9, .4, .14))], other=(.4, .5, .6)))

m = {d: fk.effective(fk.gyroid(8, density=d), 8, "TPU 85A", n=16).material() for d in (.2, .42, .5)}      # each density as a solid material
tip = fk.box(12, 8, 8).move(0, -5, 40)
quick = fk.study(finger, [(joints, m[.2]), (back, m[.5]), (finger, m[.42])]).fix("-z").load(tip, force=(0, 0, -1)).solve(h=1.5, check=False)
print(quick)                                                                           # a tendon along the front pulls with 1 N
```

* `zones(parts, other=, blend=)` works for every value: density, wall, cell size, colour. `blend` spreads the change over some mm. `density` of `gyroid` and the other surfaces takes a number, a parameter or such a field.
* The layout above is the one of Miske, Emery and Lipton, *Viscous Thread Printing for Rapid Production of Custom Soft Robotic Bodies* (RoboSoft 2025, [paper](https://transformativerobotlab.com/assets/pdf/VTP_robosoft_2025.pdf)). A dense back along the whole finger lets it bend in one plane only, and soft wedges that open to the front are its joints. They compared triangles, circles and trapezoids; trapezoids bent most evenly. In their process a coiling thread makes the foam; here it is a gyroid that any slicer can print.
* Computing the zones as solid materials takes a second or two, the lattice itself about ten. For the middle finger of the sample `hand` the two gave 2.1, 2.7 and 2.4 against 2.4, 2.9 and 2.8 degrees per newton at its three joints. The lattice is softer, since its walls end at the surface.
* Both hold for small bends. At larger ones thin walls buckle, and the finger bends more easily than in proportion.
* Below about 20 % a gyroid needs large cells to keep walls that a nozzle can lay: at 0.45 mm and 20 % they are 7 mm wide.
