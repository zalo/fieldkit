# API reference

fieldkit 0.1.0. Written by `tools/api_docs.py` from the docstrings: do not edit by hand. For explanations and examples see the [guide](README.md). `import fieldkit as fk` gives everything below; any value can be a number, a parameter or a field unless it says otherwise.

* [Bodies](#bodies)
* [Loose pieces and thin necks](#loose-pieces-and-thin-necks)
* [Checks for printing without supports](#checks-for-printing-without-supports)
* [Lattices around a whole body (beta)](#lattices-around-a-whole-body-beta)
* [Rows steered by points (beta)](#rows-steered-by-points-beta)
* [Scans, anchor points and changes of shape (beta)](#scans-anchor-points-and-changes-of-shape-beta)
* [Tree supports (beta)](#tree-supports-beta)
* [Foams that carry themselves](#foams-that-carry-themselves)
* [Solids and profiles](#solids-and-profiles)
* [Imported and attached geometry](#imported-and-attached-geometry)
* [Lattices](#lattices)
* [Lattices by name](#lattices-by-name)
* [Cells that follow faces](#cells-that-follow-faces)
* [Openings and ribs on surfaces](#openings-and-ribs-on-surfaces)
* [Voronoi lattices](#voronoi-lattices)
* [Adaptive minimal surfaces](#adaptive-minimal-surfaces)
* [Cells and fibres along free directions](#cells-and-fibres-along-free-directions)
* [Sweeps](#sweeps)
* [Fields from data](#fields-from-data)
* [Prints in several parts and moving parts](#prints-in-several-parts-and-moving-parts)
* [Stress, heat and stiffness](#stress-heat-and-stiffness)
* [Meshes for other FEA programs](#meshes-for-other-fea-programs)
* [Flow](#flow)
* [Shapes found by the solver](#shapes-found-by-the-solver)
* [Hollow shapes](#hollow-shapes)
* [Solving on a graphics card](#solving-on-a-graphics-card)
* [Files](#files)
* [Meshes](#meshes)
* [Slices](#slices)
* [The graph](#the-graph)
* [Errors](#errors)

## Bodies

Every solid is a `Body`. The operators `|`, `&`, `-`, `~` combine bodies, and `body(points)` gives distances, negative inside.

### `body`

```text
fk.body(v, lo=None, hi=None, name=None)
```

A Body from a graph value, a fieldkit function of pos, or a build123d object.

### `Body`

A solid. `field` is its graph value; `lo` and `hi` a box known to contain it (infinite when unknown, which is fine).

* **`.named`** `(name)`

  Name of the object in the file.

* **`.union`** `(*others, round=None, chamfer=None, smooth=None)`

  s | b. round gives a true fillet of that radius along the seam, chamfer a bevel, smooth an organic blend.

* **`|`**

  s | b. round gives a true fillet of that radius along the seam, chamfer a bevel, smooth an organic blend.

* **`.morph`** `(other, t)`

  Blend from this body (t = 0) to another (t = 1); t may be a field.

* **`.offset`** `(distance)`

  Grow (positive) or shrink by a distance, which may vary in space.

* **`.shell`** `(thickness, side='in')`

  Hollow wall of a thickness, which may vary in space, on the inside ("in"), outside ("out") or both ("center") of the surface.

* **`.normalized`** `(step=0.001)`

  Divide by the length of the gradient, so that values are distances near the surface again (after warps, twists or uneven scaling).

* **`.redistance`** `(h=None)`

  A copy whose field is the true distance to its surface, by meshing it now with cells of size h. Parameters are frozen.

* **`.round_edges`** `(radius, h=None)`

  Round all outside edges to a radius: inset, true distance, offset. Meshes the body at size h.

* **`.fill_corners`** `(radius, h=None)`

  Fill all inside corners with a radius. Meshes the body at size h.

* **`.at`** `(where_, lo=None, hi=None, scale=None)`

  The body read at another position: at(p - (5, 0, 0)) moves it by 5 in x. The general form of every transform below.

* **`.move`** `(x=0, y=0, z=0)`

  move(x, y, z) or move((x, y, z))

* **`.rotate`** `(angle, axis='z', about=(0, 0, 0))`

  Turn by degrees around "x", "y", "z" or any direction, through the point `about`.

* **`.scale`** `(factor)`

  One factor, or (x, y, z). Uneven scaling leaves the field smaller than the distance; use .normalized() before an offset or shell.

* **`.mirror`** `(axis='x', at=0.0, both=False)`

  Reflect in the plane axis = at; both=True keeps the original side and mirrors it onto the other.

* **`.twist`** `(degrees_per_unit)`

  Turn the cross-section around z as z grows.

* **`.bend`** `(radius)`

  Bend a body lying along x upwards, around an axis parallel to y at height `radius`. Lengths at z = 0 are kept.

* **`.warp`** `(displacement, reach=inf)`

  Shift every point of the surface by a vector field; reach is the longest shift, if known.

* **`.extrude`** `(height, center=True)`

  Give a flat profile a height along z.

* **`.revolve`** `(offset=0.0)`

  Turn a flat profile around the z axis: its x becomes the radius, its y the height.

* **`.pattern`** `(count, step)`

  Copies along x, y, z: pattern((4, 3, 1), (20, 20, 0)), or pattern(5, (10, 0, 5)) along one direction. Large counts cost no more than small ones.

* **`.polar`** `(count, axis='z', angle=360.0)`

  Copies around an axis through the origin; angle is the full turn they are spread over.

* **`.color`** `(rgb)`

  A colour (linear RGB, 0..1) or a vector field of them.

* **`.attribute`** `(name, value)`

  Attach any scalar or vector field, such as stiffness or temperature, under a name.

* **`.bounded`** `(lo, hi)`

  State a box that contains the body. Needed only when it cannot be found automatically.

* **`.set`** `(**values)`

  The same design with other parameter values: part.set(wall=1.2)

* **`.tape`** `(engine=None, extra=())`

  The compiled field (native.Tape); its outputs are the distance and, if set, the colour.

* **`()`**

  Signed distances at an (n, 3) array of points.

* **`.distance`** `(points, engine=None)`

  Signed distances at an (n, 3) array of points.

* **`.normals`** `(points, step=None, engine=None)`

  Unit gradients of the field at points.

* **`.box`** `(engine=None, tol=None)`

  A box around the body from interval arithmetic: never too small, usually a little too large. tol: how closely each side is searched.

* **`.extent`** `(engine=None)`

  The box of the actual surface, from a coarse mesh, padded by one of its cells.

* **`.mesh`** `(h=None, sharp=True, engine=None)`

  Closed triangle mesh with cells of size h (default: 1/200 of the longest side). Edges and corners stay sharp.

* **`.fea_mesh`** `(h=None, quadratic=False, **k)`

  Tetrahedra through the whole body for other finite element programs, with elements of size h in mm; write them with .save("part.inp"), .msh, .vol, .bdf or .vtu. See fieldkit.fea_mesh.

* **`.print_mesh`** `(h=None, engine=None, most=4000000.0, pieces=None)`

  The mesh for slicers and other programs that need triangles. Where walls are too thin for cells of size h, a mesh falls apart: then smaller cells are used until the number of separate pieces stays the same, and triangles are merged where the surface is flat (within a tenth of a cell).
  A warning tells about loose pieces. pieces: how many there should be, see apart().

* **`.apart`** `(pieces)`

  Announces that this body is meant to be so many separate pieces, for example several parts on one plate. Files keep the number. Saving warns when it is different.

* **`.connections`** `(least=None, h=None, engine=None)`

  Does the body hang together? Print the result, or read .whole, .pieces, .parts, .necks and .thin (see fieldkit.connect.Connections).

  ```text
  least   a width in mm, such as the thinnest wall that your printer makes: also finds what would come off without all thinner material, and where the necks are that hold it
  h       cell size to start with; smaller cells are used until the number of pieces stays the same
  ```

* **`.connected`** `(h=None, engine=None, keep=None)`

  The largest piece alone, or the `keep` largest (default: as many as announced with apart()): drops pieces that touch it nowhere and would fall off, such as scraps where a lattice is cut. They are found with cells of size h, for the present values of parameters.

* **`.measure`** `(h=None, engine=None)`

  Volume, area, centroid, inertia and box, with an error estimate from a second mesh of twice the cell size. Without h, cells get smaller until the volume
  changes by less than 1 %, at most three times: thin walls get lost in coarse ones.

* **`.thickness`** `(samples=20000, h=None, engine=None)`

  Wall thickness through surface points, straight along the inward normal to a face within 45 degrees of parallel: smallest, 1 % and median values and where the smallest is. h: cell size of the mesh the points lie on (default: fine enough to show thin walls whole)

* **`.clearance`** `(other, engine=None)`

  Smallest gap to another body; negative when they overlap.

* **`.preview`** `(path=None, views=('iso', 'front', 'top', 'right'), size=480, h=None, cut=None, field=None, range=None, engine=None)`

  PNG of one or more views. cut="x", ("y", 3.0) removes the half towards the viewer; field colours the surface by a value.

* **`.section`** `(axis='z', at=None, size=640, path=None, engine=None)`

  Slice: {"area", "image"}. The image shows the solid in dark blue and distance as contour bands.

* **`.slices`** `(layer=0.05, h=None, tolerance=None, engine=None)`

  Contours of every layer for a machine (see fieldkit.slices): .save("part.cli"), .3mf, .svg or PNG masks. h: spacing of the samples that find the contours, at most half the thinnest wall
  (default: 1/500 of the longest side, but no more than 0.2 mm); tolerance: how far the thinned contours may be off (default: 0.005 mm, or h / 25 if that is more).

* **`.wgsl`** `(name='field')`

  The field as a WGSL function for WebGPU.

* **`.torch`** `()`

  The field as a differentiable torch.nn.Module whose parameters are the parameters of the design.

* **`.python`** `()`

  The graph as editable Python source.

* **`.save`** `(path, **k)`

  Write .3mf (see fieldkit.save), .stl or .step (a solid with flat faces, for CAD programs). h: cell size of the mesh, by default small enough for the thinnest walls; simplify: tolerance in mm for fewer triangles (STEP: h/10 unless given); pieces: how many separate pieces the body is meant to have, otherwise a warning tells about loose ones

### `set_engine`

```text
fk.set_engine(name)
```

Default for imported STEP parts: "mesh" (as stored in the file), "bricks" (fastest once cached) or "exact".

## Loose pieces and thin necks

### `Connections`

```text
pieces   separate solids, largest first: volume (mm3), centre, size, share of the whole, and scrap (below 1 % of the largest)
whole    True when there are no more pieces than announced, and thin material holds nothing on
split    True when large pieces are apart, or would be without the thin material; small scraps and bits do not count
settled  False when smaller cells still changed the number of pieces: some walls are thinner than cells of h
```

With least=:
```text
parts    what remains connected by material of at least that width, largest first, in the same form
necks    thinner places between two parts: at, width (mm), between (numbers in parts), narrowest first
thin     share of the volume that is thinner
```

## Checks for printing without supports

These judge the geometry. Nothing was printed to confirm them.

### `printable`

```text
fk.printable(part, layer=0.2, angle=45.0, bridge=8.0, width=0.42, up='+z', local=None, lines=1.5, how=None, within=None, skin=False, pixel=None, lo=None, hi=None)
```

What would fail if this body were printed without supports, by extrusion of filament.

```text
layer   height of a layer in mm
angle   how far a wall or strut may lean from upright, in degrees
bridge  longest straight gap in mm that the printer spans in the air between two supported ends
width   of an extruded line
up      direction of printing: "+z", "-x" ... or a vector
local   how far material may hang over beyond the angle, added up along a slope, in mm: details of that size print at any angle (default: one line width)
lines   thinnest strut, in line widths (only when struts are known)
how     "struts": judge every strut and node of a lattice, in milliseconds. "layers": compare every layer with the one below, for any body.
        Default: struts if the body consists of nothing else, otherwise layers
within  the body by which a lattice was cut: faults at its surface are then counted as `cut` (struts know this by themselves)
skin    struts: take cut ends as held, as if the lattice ended on a closed skin
pixel   layers: size of a pixel (default: 2/5 of a line);  lo, hi: a box to look at instead of the whole body
```

Material counts as an island (it starts in the air), an overhang (held at one side only) or a bridge (held at opposite ends). The first layer with material lies on the plate.

### `orient`

```text
fk.orient(part, how=None, tries=200, **options)
```

The directions in which a part prints best, best first: a list of checks with `.up`, `.ok` and `.faults`.

A lattice of struts is tried in some hundred directions, any other body along the six axes. The options are those of printable.

### `struts`

```text
fk.struts(part, unit=None)
```

The struts of a body made of a lattice: from beams, voronoi, foam, cell maps, files with a beam lattice, and strut_lattice with even cells; also after move, rotate and scale, and cut by other bodies.

Struts are trimmed to what is left of them: ends in the open are marked `cut`, ends in other solid material (a skin, a flange) `held`.
unit: for a strut_lattice of your own cell, that cell again, (points in 0..1, pairs). Raises if the body has no struts, or if space is bent by a function: the check of layers works for those too.

### `Struts`

The struts of a lattice as numbers: nodes (n, 3), pairs (m, 2), radius (m, 2) at both ends. cut: nodes where a strut was cut off in the open; held: nodes in or at other solid material, such as a skin; away: the direction from that material to the node (what hangs under a lid is not held by it).

* **`.pick`** `(keep)`

  Only some of the struts (a mask or indexes), without the nodes that nothing uses any more

* **`.printable`** `(angle=45.0, bridge=8.0, width=0.42, up='+z', layer=0.2, local=None, lines=1.5, skin=False, plate=None)`

  See fk.printable. skin: cut ends count as held, as if the lattice ended on a closed skin.

* **`.orient`** `(tries=200, best=5, **options)`

  The best directions of printing, best first: a list of checks (see `.up`, `.score`). It tries the axes, the diagonals and directions all round.

## Lattices around a whole body (beta)

Names and defaults may change.

### `wrap`

```text
fk.wrap(part, size=8.0, rounds=80)
```

A net of four-sided cells, about `size` mm wide, around a body: a box that shrinks onto it. For shapes like a foot, a head or a grip; a body with holes or thin arms gets folds, which is an error. Beta.

### `Quads`

Four-sided cells on a surface. verts (n, 3), quads (m, 4), normals (n, 3) pointing outwards.

```text
pick(keep)     only the cells whose middle passes: a body (what lies inside it; the border then follows its surface) or a function of points
lattice(...)   struts in one or more layers between the net and a second surface
border         edges at which cells are missing
```

* **`.pick`** `(keep, smooth=True)`

  Part of the net. smooth: with a body, the points of the new border move onto its surface, so that an opening gets a clean edge instead of steps

* **`.outer`** `(depth)`

  Points of the second surface: depth in mm along the normals, a number, one per point, or a function of (points, normals) that may also return whole points (n, 3).

* **`.struts`** `(depth, unit='bcc', layers=1, skin='grid', posts=False)`

  The struts as numbers: nodes (n, 3), pairs (m, 2) and layer 0..1 of every node, 0 on the net. See lattice.

* **`.lattice`** `(depth, radius=0.8, unit='bcc', layers=1, skin='grid', posts=False, rim=None, name='net')`

  Struts between the net and a second surface.

  ```text
  depth    how far away that is, in mm: a number, or a function of (points, normals), which may also return the points themselves
  radius   of the struts: a number, or a function of (points, layer), with layer from 0 on the net to 1 outside
  unit     a kind of strut_lattice, such as "bcc" (gives way) or "octet" (stiff), your own (nodes in 0..1, pairs), or None for the skins only
  layers   of cells: a number, or a function of (points, normals), so that a sole gets more than an upper
  skin     net on both faces: "grid", "x" with one diagonal, "cross" with both, or None
  posts    struts straight through at every node of the net: much stiffer when pressed
  rim      radius of the band along open borders
  ```

## Rows steered by points (beta)

Names and defaults may change.

### `steer`

```text
fk.steer(part, points=(), guides=(), where=None, align=True, ways=4, detail=None)
```

Directions on the surface of a body that turn around the points you give, and are as smooth as possible elsewhere.

```text
points   rows (x, y, z, index). 1: rows fan out from the point, with rings around it; .25: a corner where three rows meet; -.25: one where five meet; .5 and -.5: twice that. Multiples of 1 / ways
guides   rows (x, y, z, dx, dy, dz): the direction wanted near a place, without a singular point
where    only a part of the surface: a body, or a function of points that is below 0 inside, cuts it cleanly; a function that returns True and False picks triangles by their middle, for whole flat faces
align    follow open borders and sharp edges
ways     equal directions at each place: 4 for nets, 2 for fibres (then .5 and -.5 are the smallest), 1 for arrows
detail   mm, triangle size of the surface; default 1/80 of the body
```

## Scans, anchor points and changes of shape (beta)

Names and defaults may change.

### `anchors`

```text
fk.anchors(points, other, name='anchors')
```

A field for a cell size, a radius or a wall that is set at points and fades to `other` around them.

```text
points   rows (x, y, z, value, range): the value at the point, and the distance in mm at which nothing of it is left
other    the value far from all points: a number, a parameter or a field

    cell = fk.anchors([(25, 0, 0, 6, 45), (190, 5, 0, 7, 50)], 14)       # small cells under heel and ball
    sole = fk.voronoi(body, cell, .9, clip="conforming")
```

### `morph`

```text
fk.morph(a, b, smooth=0.0)
```

A smooth change of shape that takes the points `a` exactly to the points `b` (thin-plate spline). Far away it goes over into a straight stretch and turn.

```text
    m = fk.morph(last_marks, foot_marks);  wider = m(last)                # a body
    shoe = m.struts(standard)                                            # a body of struts, which keep their thickness;  m.points(P) for points

smooth   for marks that are not exact: larger numbers follow them less closely (0: exactly)
```

Changing a body stretches everything in it, walls too. Distances stay on the safe side: offsets of the result are a little smaller than asked for, by the stretch (`.stretch`).

### `from_points`

```text
fk.from_points(points, normals=None, detail=None, stray=4.0, name='scan')
```

A closed body from the points of a scan (Poisson reconstruction). Gaps are closed smoothly, also a large one such as the cut through a leg: cut the body there with a plane.

```text
points   (n, 3), or a file: PLY, OBJ, or text with columns x y z
normals  (n, 3), pointing out of the body. Without them they are worked out from the neighbours; the scan must then be free of large gaps between its parts
detail   mm: size of the smallest details to keep; default: 1.5 times the usual distance between points, at least 1/160 of the size
stray    leave out points that lie this many times farther from their neighbours than usual (0: keep all)
```

### `edges`

```text
fk.edges(part, radius=1.0, angle=40.0, h=None, inset=None, name='edges')
```

Struts along the sharp edges of a body, as a frame for a lattice such as voronoi(..., clip="conforming").

```text
angle   an edge counts as sharp when the surface turns by more than this many degrees
h       size of the triangles on which edges are found (default: 1/150 of the size)
inset   how far below the surface the middle of the struts lies (default: the radius)
```

## Tree supports (beta)

Names and defaults may change. Nothing was printed to confirm them.

### `supports`

```text
fk.supports(part, angle=45.0, lean=40.0, spacing=3.5, tip=0.4, pad=2.2, gap=0.2, side=0.8, most=4.0, grow=0.035, blend=2.0, wall=None, roof=0.8, plate=False, within=None, pixel=None, h=None, contact=0.6, foot=3.0, sway=3.0)
```

Tree supports below everything that hangs over, for printing by extrusion of filament. Beta: names and defaults may change; nothing was printed yet.

```text
angle    how far a surface may lean from upright without support, in degrees
lean     how far branches may lean, in degrees
spacing  between the tips, in mm;  tip: radius of a branch at its tip;  pad: radius to which it opens at the part (0: no pads, easier to remove, rougher surface)
gap      between supports and part, in mm: about one layer;  side: distance that branches keep from the part on their way
most     largest radius of a branch;  grow: radius added per mm below the tip
blend    width of the rounding at forks (0: none)
wall     thickness of the wall of hollow supports, in mm, or a parameter (None: solid). They are open at the plate; what is thinner than two walls stays solid
roof     thickness of the top of hollow supports below the part, in mm
contact  height of the dense layer between supports and part, in mm (0: none). Without it the part rests on pads with small gaps between them
foot     by how much trees spread at the plate, in mm, where the part leaves room (0: not at all)
sway     by how much the top of a tree may give way when pushed sideways with 1 N, in mm; trees that would give way more get thicker, at most twice as thick (None: as they are). Computed for PLA with one wall
plate    True: only trees that reach the plate, nothing that stands on the part or is locked in inside it
within   a body: support only what lies inside it
```

pixel, h size of the cells for the search and of the mesh that finds the overhangs, in mm

The part prints along +z and stands on its lowest point; turn it before. Returns fk.Supports with .body. The branches are laid out for the present values of the parameters: call it again after a change.

### `Supports`

Tree supports of a part, made by fk.supports.

```text
body      the supports, with the gap to the part, as a body of its own
joined    the same without the gap, for checks together with the part
contact   only the dense layer right below the part, as a body, or None
tips      points (n, 3) of the part that are held
sway      how far the top of each tree gives way, in mm, when it is pushed sideways with 1 N (PLA, printed with one wall), largest first
feet, stands   number of trees on the plate, and of those that stand on the part
check()   fk.printable for the part with its supports
save()    a file for PrusaSlicer, with settings
```

* **`.save`** `(path, h=None, speed=None, contact_extruder=None)`

  A 3MF file for PrusaSlicer (2.x and 3): one object of two or three parts, which therefore stay together. The supports print with one wall, without filling, top or bottom; the contact layer is solid; the slicer's own supports are off. Everything else comes from your profile. Returns the number of bytes.

  ```text
  h        size of the cells of the meshes, in mm: a number for all, or (part, supports)
  speed    of the walls of the supports, in mm/s (None: as in your profile)
  contact_extruder   number of the extruder or filament for the contact layer, such as one that does not stick to the part
  ```

* **`.check`** `(**options)`

  What still would not print, see fk.printable. The gap is left out, because the first layer above it is meant to sag onto the supports.

## Foams that carry themselves

### `foam`

```text
fk.foam(within, cell=10.0, radius=0.6, seed=0, angle=45.0, bridge=8.0, up='+z', stretch=1.25, relax=2, jitter=None, ends='cut', skin=0.0, joins=None, width=0.42, layer=0.2)
```

A Voronoi-like foam in a body that prints without supports.

```text
cell     about the size of the cells: a number, or a field that makes them smaller in some places
radius   of the struts: a number, or a field that is read at their ends
seed     another number gives another arrangement
angle, bridge, up, width, layer   what the printer can do, as in fk.printable
stretch  how much longer the cells are upwards than sideways. More gives steeper struts that need less moving, and a foam that is stiffer upwards
relax    how even the cells are: 0 purely random, 2 fairly even
jitter   start from cells in rows (Kelvin cells, whose struts already are level or at 45 degrees) shaken by this share of their size, instead of from random cells: .1 looks regular, .35 random
ends     "cut": struts end flush with the surface of the body, where they are held from below; "closed": no loose ends, the foam stops at its last whole struts, except for its feet on the plate
skin     "net": struts also lie in the surface, where the walls between the cells meet it, so that the outline of the body stays visible and no strut ends free.
         Or the thickness of a closed skin around the foam: all ends grow into it, the body itself then has to be printable, and wide level ceilings rest on the foam.

joins    another body, such as a base plate and a lid, that the foam grows into. Where they touch, the ends are held and stay
```

What hangs below a surface that leans too far has nothing to stand on, so without a skin the foam ends there. The result has .graph (nodes, pairs), .struts, .check (see fk.printable) and .report.

## Solids and profiles

### `box`

```text
fk.box(size, y=None, z=None, round=0.0)
```

box(20), box(20, 10, 5) or box((20, 10, 5)); round is the radius of all edges

### `sphere`

```text
fk.sphere(radius)
```

### `cylinder`

```text
fk.cylinder(radius, height, round=0.0)
```

### `cone`

```text
fk.cone(bottom, top, height)
```

### `capsule`

```text
fk.capsule(a, b, radius, end_radius=None)
```

A round bar from a to b, tapered when end_radius is given.

### `torus`

```text
fk.torus(radius, tube)
```

### `ellipsoid`

```text
fk.ellipsoid(x, y, z)
```

### `plane`

```text
fk.plane(normal='z', at=0.0)
```

Half space on the lower side of a plane: plane("z", 5) is everything below z = 5. normal is an axis or a direction.

### `slab`

```text
fk.slab(axis='z', lo=-0.5, hi=0.5)
```

Everything between two parallel planes.

### `circle`

```text
fk.circle(radius)
```

### `rectangle`

```text
fk.rectangle(x, y, round=0.0)
```

### `polygon`

```text
fk.polygon(points)
```

Closed outline from a list of (x, y); may be concave. For outlines with many curves, extrude in build123d and import with cad().

### `ngon`

```text
fk.ngon(sides, radius)
```

Regular polygon; radius is measured to the corners.

## Imported and attached geometry

### `mesh`

```text
fk.mesh(verts, tris=None, name=None)
```

A closed triangle mesh as a body: mesh("part.stl"), mesh("scan.obj"), mesh("scan.ply") or mesh(vertices, triangles).
Small holes do no harm. When triangles face different ways, or the inside is out: mesh(Mesh.read("part.stl").repair()).

### `cad`

```text
fk.cad(shape, tol=None, name=None)
```

A build123d part, sketch-free solid or compound as a body (see step).

### `step`

```text
fk.step(path, tol=None, name=None)
```

A STEP file as a body. It is meshed to `tol` (largest distance from the true surface, default 1/2000 of the size) and that mesh is what the 3MF stores;
the STEP file travels with it. The exact BRep or fast bricks are used with engine="exact" or engine="bricks".

### `beams`

```text
fk.beams(nodes, pairs, radius, caps=None, name=None)
```

A lattice of round struts between points. radius: one number, one per node, one per beam, or (beams, 2) for tapered struts.

### `faces`

```text
fk.faces(body, *ids)
```

Unsigned distance to some faces of an imported part, for example to thicken a shell near its mounting faces.
ids are indexes into sources(body)[0].faces, or build123d faces of the same part.

### `sources`

```text
fk.sources(body)
```

Imported geometry a body depends on.

## Lattices

### `tpms`

```text
fk.tpms(kind, cell=10.0, thickness=None, density=None, solid=None, space=None)
```

A periodic minimal surface: gyroid, schwarz, diamond, iwp, neovius, frd, lidinoid or split_p.

```text
cell       size of the repeating cell: a number, (x, y, z), a field for grading, or a cell map that follows CAD faces (cells_on, cells_between)
thickness  wall thickness (number or field)
density    instead of thickness: the filled fraction, 0..1; a number, or a field such as fk.zones(...)
solid      instead of a wall: fill one side of the surface, moved outwards by this distance (0 gives two equal halves)
space      a mapping of positions such as fk.cylindrical(24, 10)
```

### `gyroid`

```text
fk.gyroid(cell=10.0, thickness=None, **k)
```

Gyroid wall; see tpms for the options.

### `schwarz`

```text
fk.schwarz(cell=10.0, thickness=None, **k)
```

Schwarz P wall; see tpms.

### `diamond`

```text
fk.diamond(cell=10.0, thickness=None, **k)
```

Schwarz D wall; see tpms.

### `strut_lattice`

```text
fk.strut_lattice(kind='bcc', cell=10.0, radius=0.5, node=None, space=None)
```

Round struts along the edges of a repeating cell.

```text
kind    cubic, bcc, fcc, octet, octahedron, kelvin, rhombic, bcc_cubic, fcc_bcc, fluorite, truncated_cubic, cubic_double, isotruss, reentrant, weaire_phelan, diamond, or your own cell as (points in 0..1, pairs)
cell    a number, (x, y, z), a field, or a cell map (cells_on, cells_between), which gives straight beams between points of the true surface
radius  a number or a field;  node: radius of a ball at every joint
```

### `honeycomb`

```text
fk.honeycomb(cell=10.0, wall=1.0, space=None)
```

Hexagonal tubes along z. cell: distance between opposite walls (number or field), or a cell map, in which case one cell holds two staggered rows: make it about 1.73 times as long the second way.
wall: thickness (number or field). space: a mapping of positions, such as fk.cylindrical(24, 10), whose z runs along the tubes.

### `auxetic`

```text
fk.auxetic(cell=10.0, wall=1.0, angle=30.0, space=None)
```

Walls along z that make a sheet grow in both directions when it is pulled in one: hexagons with two corners folded inwards. Such a sheet bends into a dome, where others
bend into a saddle, so it lies smoothly on a knee, an elbow or a knuckle, and its tubes let air through.

```text
cell    width of a pair of tubes, 2 cos(angle) long legs: a number or field, or (width, height), or a cell map, in which case one cell holds one pair: give it auxetic_ratio(angle) = 1.73 times
        the length the second way
wall    thickness (number or field)
angle   how far the legs are folded in, in degrees: 30 gives a Poisson's ratio near -1 in both directions, 0 gives about 0, negative values ordinary hexagons
space   a mapping of positions, such as fk.cylindrical(24, 10), whose z runs along the tubes
```

### `auxetic_ratio`

```text
fk.auxetic_ratio(angle=30.0)
```

Height of a cell of fk.auxetic as a multiple of its width, for uprights twice as long as the legs

### `pivot`

```text
fk.pivot(radius=20.0, leaf=1.2, count=14, hub=None, rim=2.5, axis='y', at=(0.0, 0.0, 0.0), turn=0.0, height=None, gaps=(), clear=1.5)
```

A hinge without moving parts: thin leaves point at an axis from a rim, and meet in a hub. Turning about the axis only bends them, which is easy; every other movement stretches
or presses them, which is hard. Put the hinge where a wall crosses the axis, and separate the two parts along the gaps:

```text
    hinge = fk.pivot(26, 2.4, 15, turn=94, gaps=[(94, 0), (190, 25)])       # turns by up to 25 degrees
    part = ((net - hinge.solid) | hinge) & skin - hinge.gap

radius  inside the rim;  hub: its radius (default: where the leaves would meet)
leaf    thickness of the leaves (number or parameter). The hinge gets stiffer with its third power
count   leaves in the full circle; the first stands at `turn` degrees plus half a step, so a cut at `turn` lies between two leaves. Angles count from x to y for axis z, y to z for x, z to x for y
height  along the axis; default endless, to be cut to the wall
gaps    the cuts between the two parts, each as (direction, swing) in degrees. When the hinge turns, one of its cuts opens and the other one closes: that one needs a wedge as wide as the swing, from
        `direction` to `direction` + swing, or the parts run into each other after a few degrees. The part in front of the wedge is the one that turns, by up to +swing. Leaves that would end in a gap are left out
clear   width in mm that stays free at each side of a cut, also at full swing
```

The result has .disc (all within the rim), .solid (with the rim), .hub, .gap (the cuts outside the leaves, to be subtracted from the part), .leaves (their directions), and
.turned(part, angle), the part with the hinge turned, to look at. fk.swing measures the room that is left.

### `cylindrical`

```text
fk.cylindrical(cells, cell=10.0, axis='z')
```

Mapping for lattices around an axis: `cells` cells of size `cell` make one turn. Use as space=cylindrical(24, 10).

### `spherical`

```text
fk.spherical(cells, cell=10.0)
```

Mapping for lattices around the origin: radius, longitude and latitude.

### `ramp`

```text
fk.ramp(field, start, end, low=0.0, high=1.0, smooth=False)
```

`low` where the field is below start, `high` above end, and a straight or smooth transition between. field may be a body (its distance).

### `zones`

```text
fk.zones(parts, other=0.0, blend=0.0)
```

A value for each region of a part, such as the density of a lattice, a wall thickness, a cell size or a colour.

```text
parts   list of (body, value). Where bodies overlap, the first one decides, as in fk.study(part, [(body, material), ...])
other   value outside all of them
blend   width of the change across the border of a body, in mm: 0 is a step
```

### `noise`

```text
fk.noise(size=10.0, octaves=1, seed=0.0, at=vector)
```

Smooth random field in about -1..1 with features of the given size.

### `colormap`

```text
fk.colormap(t)
```

Blue-green-yellow colours (viridis) for a value in 0..1, for Body.color.

### `TPMS`

`gyroid`, `schwarz`, `diamond`, `iwp`, `neovius`, `frd`, `lidinoid`, `split_p`

### `FOLDED`

`cubic`, `bcc`, `fcc`, `octet`, `octahedron`, `kelvin`, `rhombic`, `bcc_cubic`, `fcc_bcc`, `fluorite`, `truncated_cubic`, `cubic_double`, `isotruss`, `weaire_phelan`

## Lattices by name

26 kinds, each as solid, inverse, thin wall and twin.

### `make_lattice`

```text
fk.make_lattice(kind='gyroid', cell=10.0, size=None, mode='solid', wall=None, density=None, space=None, seed=0)
```

A lattice that fills all of space, to be intersected with a part. LATTICES lists the 27 kinds with their family, usual mode and shape.

```text
cell     size of the repeating cell: a number, (x, y, z), a parameter, a field, or a cell map (cells_on, cells_between)
size     in mm, a number, parameter or field: diameter of struts and balls, thickness of the walls of honeycombs and foams. Minimal surfaces and noise have no size of their own: for them it is the
         thickness of the wall in the modes thin and twin, and in solid and inverse it has to be left out
mode     solid     the struts, walls or balls; for minimal surfaces and noise one side of the surface, half of space
         inverse   everything else, exactly
         thin      a wall centred on the surface of the solid: hollow struts, double walls, or the usual sheet of a minimal surface
         twin      everything but that wall: the spaces on both sides of it
wall     thickness of the wall in thin and twin; half of it lies on each side of the surface
density  instead of a size: the fraction of space that is filled, 0..1. In thin and twin it sets the wall, and without a size both together. With a cell map or a field as cell it is met on average only
space    a mapping of positions such as fk.cylindrical(24, 10);  seed: another noise
```

### `LATTICES`

`gyroid`, `schwarz`, `diamond`, `lidinoid`, `split_p`, `neovius`, `iwp`, `spinoidal`, `cubic`, `bcc`, `fcc`, `octet`, `kelvin`, `truncated_octahedral`, `truncated_cubic`, `fluorite`, `isotruss`, `reentrant`, `weaire_phelan`, `cubic_double`, `cubic_sphere`, `hexagonal_honeycomb`, `square_honeycomb`, `triangular_honeycomb`, `square_reinforced_honeycomb`, `cubic_foam`, `bcc_foam`

## Cells that follow faces

### `CellMap`

```text
uvw   position counted in cells, a vector field of pos
size  local edge lengths of a cell: 1 / length of the gradient of u, v and w
skew  cosines between those gradients (u v, u w, v w) where the cells are not rectangular, else None
```

solid the space that the cells fill, as a body; lattices made with the map are clipped to it
Made by cells_on and cells_between; a map of your own needs uvw and size.

* **`.depth`** (property)

  Distance from the first face, in model units.

* **`.slope`** `(g)`

  Length of the gradient in space of a function whose gradient per cell is g.

* **`.unclipped`** `()`

  The same map for lattices that are not cut at the border of the cells. Quicker, when the lattice is intersected with a part anyway that lies within the cells:
  beyond them the coordinates mean nothing. For struts it keeps those along the border whole.

* **`.struts`** `(unit, radius, curve=0.1)`

  Beams along the edges `unit` (pairs of points of one cell, 0..1), tiled over the cells. Struts are split where the surface curves by more than `curve` radii.

### `cells_on`

```text
fk.cells_on(face, cell=10.0, layers=1, depth=None, side='in', count=None, tol=None, along=None)
```

Lattice cells that follow a CAD face, or several faces that touch: u and v run along the face, w away from it.

```text
face    a build123d face, or (part, number) for a face of a part made with fk.step or fk.cad. Several: a list of faces, or (part, [numbers]). Rows of cells
        then run on from face to face; straight borders and sharp edges lie between cells where the cell size allows it
cell    size of a cell: a number or (u, v, w). A whole number of cells is fitted to the face, so the actual size differs a little
layers  cells on top of each other;  depth: their total height (default: layers x cell)
side    "in": into the material behind the face; "out": away from it
count   (u, v) number of cells instead of a size
tol     accuracy of sampled maps (freeform faces), in model units; default 1/100 of a cell
along   direction in space for v, for several faces or a trimmed one; default: the direction that the faces share, like the axis of a tube
```

### `cells_between`

```text
fk.cells_between(first, second, cell=10.0, layers=None, count=None, tol=None)
```

Lattice cells that fill the space between two CAD faces: w runs from 0 on the first to `layers` on the second one. The second face is turned, flipped or shifted
so that opposite points match best. Arguments as in cells_on; layers defaults to the mean distance divided by the cell size.

## Openings and ribs on surfaces

### `openings`

```text
fk.openings(on, cell=12.0, bar=2.5, round=1.0, seed=0, depth=None, within=None, least=0.0, step=None)
```

Rounded openings through a wall, spread evenly over the surface of a body: subtract them from the wall.

```text
on       body whose surface carries the pattern; the openings go straight in from there
cell     distance between openings, a number or a field
bar      width of the bars between them: number, parameter or field. Where it reaches about the cell size, the openings close.
round    how round the openings are: 0 polygons, 1 soft corners, 2 nearly circles
depth    how far below and above the surface the pattern reaches; default 0.7 cells. It has to be more than the wall.
within   body that limits where openings are made, or one side of `on`: "+z", "top", ...
least    openings narrower than this are closed (decided for the present values of parameters)
```

### `ribs`

```text
fk.ribs(on, cell=20.0, width=2.0, height=4.0, side='out', seed=0, within=None, step=None, kind='cells')
```

Ribs on the surface of a body, along the lines between evenly spread cells. side: "out", "in" or "both". within: body that limits them, or one side of `on`: "+z", "top", ...
kind: "cells", or "triangles" for ribs between the middles of neighbouring cells, which are stiffer against shear.

## Voronoi lattices

### `voronoi`

```text
fk.voronoi(within, cell=10.0, radius=0.5, seed=0, relax=2, clip='cut', seeds='volume', inset=None, prune=True, h=None)
```

A stochastic lattice: struts along the edges of Voronoi cells, bounded by a body.

```text
cell     about the size of the cells: a number, or a field that makes them smaller in some places
radius   of the struts: a number, a parameter, or a field that is read at their ends
seed     another number gives another arrangement
relax    how even the cells are: 0 purely random, 2 fairly even, 10 nearly regular
clip     "cut": struts end flush with the surface of the body
         "trimmed": struts end at the surface
         "conforming": and a net of struts lies on the surface where the walls between cells meet it, so that no strut ends free
         "surface": the net alone
         "unconstrained": every strut in the box of the body
seeds    "volume": cells all through the body
         "surface": one cell for each patch of the surface. Struts below it stand upright on it, which cushions well.
         another body: cells on its surface. With the middle of a thin wall, all struts run straight across the wall: voronoi(wall, 7, .5, clip="conforming", seeds=skin.offset(3))
         or your own points (n, 3)
inset    how far below the surface the middle of the net lies. Default: the radius, so that the struts touch the surface from inside; -radius puts them on the outside, 0 half in.
prune    leave out struts that are not connected to the largest part
h        size of the triangles on which the net is found (default: a twelfth of the smallest cell)
```

## Adaptive minimal surfaces

### `adaptive_surface`

```text
fk.adaptive_surface(within, cell=10.0, seed=0, quality=1.0, seeds=None)
```

An irregular minimal surface that fills a body (a spherene-like structure). Use .wall(thickness) or .side(0 or 1) of the result.

```text
cell     distance between neighbouring cells in mm, a number or a field: small cells where the part has to be dense
seed     another number gives another arrangement
quality  samples per cell relative to the usual 10; time grows with about its fifth power
seeds    a body whose surface carries the centres of the cells, evenly spread, instead of filling space with them. For the wall of a shell give its middle, such as part.offset(-wall / 2), and cells
         about as wide as the wall is thick or a little wider: then every cell opens to both sides
```

## Cells and fibres along free directions

### `oriented_cells`

```text
fk.oriented_cells(within, along, cell=6.0, spread=0.0, waves=2, up=(0, 0, 1), seed=0, tol=None)
```

Cells that follow a field of directions, for any repeating lattice: pass the result where a cell size is asked for.

```text
within   body that has to be filled
along    direction of the cells: (x, y, z), a vector field, or a function points -> directions, such as `result.principal` of a study. Its sense does not matter. It becomes the third direction of the cells (z of a honeycomb)
cell     size: number, field, or (across, across, along)
spread   0 to 1.57: by how much, in radians, the direction may wander at random. It evens out stiffness: at 1.57 no direction is left. A number or a field
waves    2: tubes without an end along the way, for honeycomb and fibres. 3: full cells, for fk.gyroid and the like
up       build direction. The first direction across is level, which keeps diamond tubes free of overhangs
tol      spacing of the samples, default 1/6 of a cell
```

### `fibres`

```text
fk.fibres(within, along, cell=6.0, wall=0.8, profile='diamond', spread=0.0, up=(0, 0, 1), seed=0, tol=None)
```

Thin walls that run along a field of directions: stiff along it like embedded fibres, soft across it. The tubes between the walls have no ends inside.

along, cell, spread, up, seed: see oriented_cells. The share of solid material is about 2.8 wall / cell for diamonds, 2 wall / cell for the other profiles
```text
wall      thickness (number, field or parameter)
profile   "diamond": prints without supports in any direction. "hexagon": equally soft in all directions across, but with level walls. "square": stiffest across
```

## Sweeps

### `sweep`

```text
fk.sweep(path, profile, end=None, twist=0.0, up=None, tol=None, reach=None)
```

Move a flat profile (fk.circle, fk.rectangle, fk.polygon ...) along a curve.

```text
path      points (x, y, z) of a smooth curve, closed if the last is the first, or a build123d edge or wire without corners
profile   flat body around the origin, or a function of t (0 at the start, 1 at the end) that returns one
end       another profile that the first one turns into on the way
twist     degrees by which the profile turns from start to end
up        direction the y axis of the profile keeps facing; without it the profile turns no more than the curve makes it
tol       how far the surface may be off, in mm (default: 1/2000 of the profile, at least 0.001)
reach     farthest distance of the profile from the curve; found by itself for the present values of parameters, so give it when parameters can make the profile larger
```

## Fields from data

### `field_from_points`

```text
fk.field_from_points(points, values, method='linear', near=16, smooth=0.0, voxel=None, within=None, name='data')
```

A field that passes through values given at scattered points.

```text
points   (n, 3) array, or the path of a CSV file with a header line whose first three columns are x, y, z
values   (n,) numbers or (n, 3) vectors; the name of a column when points is a file
method   "linear"   a plane fitted to the `near` nearest points: smooth, exact for linear data (the default)
         "average"  average of the `near` nearest points, weighted by distance
         "nearest"  value of the nearest point
smooth   for noisy data: distance over which values are evened out
voxel    size of the samples that are stored; default: half the usual distance between points, but at most 2 million samples
within   body or (low corner, high corner) to cover; default: the box of the points. Beyond it the field keeps its value at the border.
```

ramp() turns the result into sizes:   wall = fk.ramp(stress, 20, 180, 0.6, 2.4)

### `field_from_grid`

```text
fk.field_from_grid(values, lo, hi, name='data')
```

A field from numbers [i, j, k] or vectors [i, j, k, 3] on a regular grid: the first sample lies at the corner lo, the last one at hi. Linear in between, constant outside.

## Prints in several parts and moving parts

### `split`

```text
fk.split(part, cuts=None, within=None, rim=None, key='tongue', clearance=0.15, bed=None, pins=None, magnets=None, spacing=40.0, height=None, taper=4.0)
```

Cut a part into pieces that fit together again.

```text
cuts       a body or several: what lies inside goes to one piece, the rest to the other, such as fk.plane("z", 40). The field of a curved cut should be a distance
bed        (x, y, z) that a piece may measure, instead of cuts: even slices by as many planes as that takes
within     the space that a lattice fills, such as the shell around it, without the openings of the part: wall - openings. Its edge along the seam becomes solid, so that the pieces meet with full faces instead of foam on foam
rim        thickness of that solid edge on each side; default 2 mm for lattices, 0 for solid parts
key        "tongue": a tongue in the middle third of the wall, all along the seam, and a groove. It centres the pieces and more than doubles the face for glue
           "puzzle": round knobs every `spacing` mm, which cannot be pulled apart along the wall. The pieces go together across the wall, so this is for sheets, not for closed rings
           None: plain faces
clearance  gap at each side of the key and around pins: about 0.1 for resin, 0.15 for a well tuned filament printer, 0.25 for others
pins       (diameter, depth in each piece): holes on both sides, and pins as parts of their own
magnets    (diameter, thickness): pockets on both sides that end flush with the faces
spacing    distance between pins, magnets or knobs
height     of the tongue, or radius of the knobs; default from the thickness of the wall
taper      of the tongue in degrees, so that it finds its way in
```

### `swing`

```text
fk.swing(moving, fixed, axis='y', at=(0.0, 0.0, 0.0), angles=(0, 5, 10, 15, 20, 25), h=None)
```

Turn one body about an axis and measure the room to another at every angle: [{"angle", "gap", "at"}]. gap: smallest distance in mm, below 0 how deep they run into each other; at: where that is.

```text
jaw, head = part & side, part - side                      # without the hinge itself, whose leaves bend
fk.swing(jaw - hinge.solid, head - hinge.solid, "y", (16, 0, -42), range(0, 26, 5))
```

Angles are degrees, positive as in Body.rotate and in the gaps of fk.pivot. h: cell size of the meshes that are compared; by default fine enough for the thinnest walls

### `Split`

The pieces, as bodies. pins: separate pins to print or buy; seams: what is known about each cut.

* **`.exploded`** `(gap=15.0, pins=True)`

  All pieces moved apart, as one body to look at

* **`.save`** `(path, **k)`

  All pieces and pins in one 3MF file, each as an object of its own

* **`.check`** `(h=None, travel=None)`

  How the pieces fit: smallest gap (0 where faces touch, below 0 they would collide), whether each seam opens by a straight pull, and the size of each piece.

## Stress, heat and stiffness

### `study`

```text
fk.study(part, material='AlSi10Mg', h=None, scale=None, engine=None)
```

Elastic stress study of a body.

```text
material   name (see fk.MATERIALS), fk.Material(...), or a list of (region body, material); the last one also takes what is left over
h          cell size in mm. A wall or strut needs about 2 cells for its stiffness and 4 for its peak stress.
scale      number or field that multiplies the stiffness, for graded material
```

### `heat`

```text
fk.heat(part, material='AlSi10Mg', h=None, scale=None, engine=None)
```

Steady temperatures in a body: heat(part, "AlSi10Mg").hold("-z", 20).load("+z", power=15).solve()

### `effective`

```text
fk.effective(lattice, cell, material='AlSi10Mg', n=32, engine=None)
```

Effective stiffness (and heat conduction) of a lattice that repeats with `cell`: a number or (x, y, z) in mm.

```text
lattice   an endless lattice, such as fk.gyroid(8, 0.8)
n         grid cells along each side of the unit cell: 16, 32, 64 or 128. 16 is usually within 2 %, 32 within 1 %.
```

### `Material`

E: stiffness (MPa), nu: Poisson's ratio, density (g/cm3), strength: yield or tensile strength (MPa), k: heat conduction (W/m K), expansion (1/K).
matrix: a 6 x 6 stiffness (xx yy zz yz xz xy, MPa) instead of E and nu, for example from fk.effective.

* **`.but`** `(**k)`

  The same with other values: fk.material("PLA").but(strength=35)

### `material`

```text
fk.material(name)
```

### `Study`

Elastic stress and deflection of a body. See fk.study.

* **`.fix`** `(where, axes='xyz', move=None)`

  Hold a part of the surface. where: a build123d face or list of faces, (part, face number or numbers), a body that encloses the surface to hold, a side
  ("-z" or "bottom": all that ends the part there), or a function points -> mask. axes: directions that are held, "n" for sliding along the face.
  move: displacement (x, y, z) in mm that is imposed instead of zero.

* **`.spring`** `(where, stiffness)`

  Elastic support: stiffness in N/mm for the whole region, in every direction.

* **`.load`** `(where, force=None, pressure=None, moment=None, about=None, bearing=False)`

  Load on a part of the surface (see fix for `where`). force: total (x, y, z) in N, spread evenly over the area, or with bearing=True like a pin that presses into
  a hole. pressure: MPa, a number or a field, pushing into the surface. moment: total (x, y, z) in N mm, about the middle of the region or the point `about`.

* **`.gravity`** `(g=(0, 0, -9.81))`

  Own weight, or any steady acceleration, in m/s2.

* **`.spin`** `(rpm, axis='z', about=(0, 0, 0))`

  Forces of a steady rotation.

* **`.heat`** `(rise)`

  Thermal expansion: temperature rise in K, as a number or a field, such as fk.heat(...).solve().temperature - 20.

* **`.solve`** `(h=None, check=True, tol=0.0001)`

  h: cell size in mm (default: about 2.5 cells through a typical wall). check: also solve on cells 1.5 times as large and report how much the answers differ.

* **`.export`** `(path, h=None, quadratic=True, mesh=None)`

  Writes the whole case for CalculiX or Abaqus (.inp): elements, supports, loads and material, to check a result with another program. h: element size in mm; mesh: one from fk.fea_mesh. Returns the mesh.

### `Result`

What a study found. stress and displacement are fields; numbers are in MPa and mm.

* **`.at`** `(points)`

  Values at points: {"displacement", "stress" (xx yy zz yz xz xy), "von_mises"}; NaN outside the material.

* **`.principal`** `(points)`

  Directions of the strongest tension or compression at points, for fibres that follow the load: fk.fibres(part, along=result.principal). NaN outside the material.

* **`.stress`** (property)

  Von Mises stress as a field

* **`.displacement`** (property)

  Displacement as a vector field

* **`.deformed`** `(times=None, top=None)`

  The body coloured by stress, with its displacement drawn `times` larger (default: 6 % of the size of the part). times can be a parameter. top: stress of the hottest colour.

* **`.preview`** `(path=None, times=None, views=('iso', 'front', 'top', 'right'), size=480, top=None, cut=None)`

  PNG with the stress as colour, grey (none) over orange to dark red (`top`, default a little above the 99 % value), and the displacement enlarged.

* **`.summary`** `()`

  Everything worth knowing as a dictionary of plain numbers and texts

### `Heat`

Steady heat conduction in a body. See fk.heat.

* **`.hold`** `(where, temperature)`

  Surface kept at a temperature (see Study.fix for `where`).

* **`.cool`** `(where, coefficient, ambient=20.0)`

  Heat goes to air or liquid at `ambient`: coefficient in W/m2 K, about 5 to 25 for still air, 50 to 250 for a fan, 500 to 10000 for water.

* **`.load`** `(where, power)`

  Heat that enters through a part of the surface, in W.

* **`.source`** `(power)`

  Heat made inside the material, in W for the whole part.

### `HeatResult`

temperature is a field; hottest and coldest are values on the surface in the unit of the given temperatures

* **`.at`** `(points)`

  Temperatures at points; NaN outside the material.

### `Effective`

Stiffness of a lattice as if it were solid material. matrix: 6 x 6 in MPa (xx yy zz yz xz xy). E, G, nu: along the axes. fill: share of the volume.

* **`.along`** `(direction)`

  Stiffness (Young's modulus) in any direction

* **`.anisotropy`** (property)

  1: the same in all directions (Zener's ratio, for cubic cells)

* **`.material`** `(name=None)`

  As a Material for fk.study, which can then treat a finely latticed part as solid. Its stresses are averages over cells, not those in the struts.

### `MATERIALS`

`AlSi10Mg`, `Ti-6Al-4V`, `Steel 316L`, `Steel S235`, `Al 6061-T6`, `CuCrZr`, `PLA`, `PETG`, `ABS`, `Nylon PA12`, `TPU 95A`, `TPU 85A`

## Meshes for other FEA programs

### `fea_mesh`

```text
fk.fea_mesh(part, h=None, quadratic=False, sharp=True, coarse=True, engine=None, memory=None)
```

Fills a body with tetrahedra for a finite element program.

```text
h          edge length in mm at the surface (default: about two elements through a typical wall)
quadratic  ten nodes per element, with curved sides on curved surfaces. Far more accurate in bending: use it unless the program cannot
sharp      move points onto sharp edges and corners
coarse     larger elements deep inside
memory     bytes that may be used (default: 80 % of what is free). A mesh that would need more is refused with the size that would fit
```

### `SolidMesh`

Tetrahedra that fill a body. points (n, 3), tets (n, 4) and tris (n, 3), the surface seen from outside; mids and edges with quadratic=True: more points, and six per element.
The arrays belong to the C++ core and are not copied.

* **`.report`** `()`

  Plain numbers. valid: all elements have positive volume and the surface is closed, without pinched points and without triangles that cross. angles: between the faces of the elements, in degrees.

* **`.surface`** `()`

  The boundary of the elements as a triangle mesh for STL or 3MF: closed, manifold and without crossings

* **`.pick`** `(where)`

  Numbers of the surface triangles in a place: a CAD face, (part, face number), a side such as "-z", a body around them, or a function of points (see Study.fix)

* **`.name`** `(name, where)`

  Gives a piece of the surface a name for the exported file

* **`.sets`** (property)

  {name: numbers of triangles}: your own names, FACE_0, FACE_1 ... for the faces of the CAD part, X_MIN ... Z_MAX for the sides

* **`.parts`** `()`

  Every triangle in exactly one set, for formats that need it: your names come first, then CAD faces, then sides, the rest is REST. Returns the names and a number for each triangle.

* **`.sheet`** `(tris=None)`

  Nodes of surface triangles: (n, 3), or (n, 6) with midside nodes between corners 1-2, 2-3 and 3-1

* **`.on`** `(tris)`

  Numbers of the nodes of some surface triangles

* **`.save`** `(path, material=None, name=None)`

  Writes the mesh; the ending of the name decides:
  ```text
  .inp  CalculiX and Abaqus: element set SOLID, node sets and surfaces with the names of `sets`, material
  .msh  Gmsh 2.2; .vol  Netgen and NGSolve; .vtu  ParaView; .bdf .nas .dat  Nastran: supports SPC1 and unit pressures PLOAD4 for every set
  ```

  .stl .3mf  the surface alone
  material: a name or fk.Material for .inp and .bdf

## Flow

### `flow`

```text
fk.flow(space, fluid='water', repeat='', engine=None)
```

Steady laminar flow. space: the body that the fluid fills, such as `inside_of_the_case - lattice`.

```text
fluid    name (see fk.FLUIDS) or fk.Fluid(name, density in kg/m3, viscosity in Pa s)
repeat   axes along which the space repeats, such as "xy" for a piece of a large panel; there the box of the body is one period
```

### `permeability`

```text
fk.permeability(lattice, cell, n=48, engine=None)
```

How easily slow flow passes an endless lattice along x, y and z, in mm2 (Darcy: speed = permeability / viscosity x pressure drop / length, with the speed before the lattice). For quick flow use fk.flow.

```text
lattice   the solid, repeating with `cell`: a number or (x, y, z) in mm.   n: grid points along the shortest side
```

### `Fluid`

density in kg/m3, viscosity in Pa s

* **`.nu`** (property)

  Kinematic viscosity in m2/s

### `Flow`

* **`.inlet`** `(where, speed=None, flow=None, pressure=None)`

  Where the fluid comes in, and one of: speed in m/s, flow in litres per minute, pressure in Pa. where: a side such as "-z", a body that encloses the opening, a CAD face, or (part, face number).

* **`.outlet`** `(where, pressure=0.0, speed=None, flow=None)`

  Where the fluid leaves: a pressure in Pa, or a speed or flow that is drawn off.

* **`.solve`** `(h=None, tol=0.002, most=60000)`

  h: distance of the grid points in mm (default: about 10 across a typical channel, between 2 and 1500 thousand points). tol: relative change at which the flow counts as settled.

### `FlowResult`

pressure_drop in Pa (from the first inlet to the lowest outlet); flows in litres per minute through each opening, positive where fluid comes in; fastest: highest speed in m/s; reynolds: with the mean speed and the hydraulic width; swing: None if the flow is steady, else how much the pressure drop varies around its average.

* **`.velocity`** (property)

  m/s, a vector field

* **`.speed`** (property)

  m/s

* **`.pressure`** (property)

  Pa

* **`.at`** `(points)`

  {"velocity" m/s, "pressure" Pa} at points

* **`.streamlines`** `(n=60, seed=0)`

  Paths of n particles from the inlets, as arrays of points

* **`.lines`** `(radius=0.3, n=60, seed=0)`

  Those paths as thin tubes, to be shown with the part

### `FLUIDS`

`water`, `air`, `warm water`, `blood`, `oil`, `glycol 50 %`, `resin`

## Shapes found by the solver

### `topology`

```text
fk.topology(space, material='AlSi10Mg', h=None, keep=(), avoid=(), engine=None)
```

Find the stiffest shape within a space for given supports and loads (fix, spring, load, case; then solve).

```text
space   body with all the room the part may use. Its own faces stay exact where the part reaches them.
keep    bodies that are always filled, such as bosses around screws. Surfaces under load are kept by themselves.
avoid   bodies that stay empty, such as room for a tool
```

### `grade`

```text
fk.grade(space, lattice, cell, sizes, material='AlSi10Mg', skin=None, h=None, engine=None)
```

Find the wall or strut size of a lattice at every place, so that the part is as stiff as possible for its weight.

```text
lattice   function from a size to an endless lattice: lambda t: fk.gyroid(8, t)
cell      length after which the lattice repeats: a number or (x, y, z)
sizes     least and greatest size, in mm
skin      thickness of a solid outer wall, or None
```

The optimisation treats the lattice as a material whose stiffness follows from its size (fk.effective), which is right when the part is several cells thick. check() computes the real one.

### `Topology`

See fk.topology

* **`.case`** `(weight=1.0)`

  Start another load case: the loads that follow act on their own, not together with those before. weight: its share in the goal.

* **`.solve`** `(volume=None, h=None, member=None, symmetry=None, extrude=None, printed=None, angle=45.0, steps=None, detail=1.0, progress=None, mass=None, gradual=None, start=None, grow=None)`

  The stiffest shape with a given amount of material.

  ```text
  volume    share of the space that is filled, between 0 and 1; default .3
  mass      the amount in grams instead
  h         cell size in mm; default: about 200 thousand cells. Several sizes, such as (6, 4, 3), from coarse to fine: every search looks only around the shape before it, so thin
            struts in a large space stay affordable
  member    thickness in mm that bars should have at least, roughly; default and least: 2.5 cells
  symmetry  "x", "xy" ...: mirrored about the middle of the space
  extrude   "z": the same cross-section all along that direction
  printed   "+z": layers grow in this direction and nothing hangs over by more than `angle`, so it prints without supports. Regions under load and those to keep
            stay as they are; if they hang in the air, material grows below them
  angle     how far a surface may lean out from upright, in degrees, about; between 25 and 65
  gradual   begin with far more material and take it away step by step. Slower, but long struts survive; default: below 8 % of the space
  start     go on from this result or body, for example from a file; the search stays within `grow` mm of it (default: five cells, and room for a new bar)
  steps     how many steps at most; default 80, 180 when gradual, 90 from a start
  progress  function that is called with (step, work of the loads, share of undecided cells)
  ```

### `TopologyResult`

body: the finished shape. shape: the same before it is cut to its space, for round edges there: r.shape.intersect(space, round=2). density: field from 0 (empty) to 1 (full). history: work of the loads after every step (N mm). volume: share of the space.

* **`.check`** `(h=None, **k)`

  Studies of the finished part, with everything it was designed for: a Result, or one for each load case.

* **`.hollow`** `(wall, stress=None, most=None, holes=3.0, rounds=3, h=None, body=None)`

  The same shape with a hollow inside: much stiffer than solid bars of the same weight, so search with two or three times the weight, and a `member` well above two walls. -> Hollow

  ```text
  wall    thickness in mm. What is kept, and the material behind the surfaces that carry loads and supports, stays solid
  stress  MPa: where any load case has more than this, the wall gets thicker inwards, up to `most` mm in all (default: 3 walls), in as many rounds as `rounds`
  holes   diameter in mm of drain holes, for powder or resin. Every hollow space gets at least two, far apart, where the stress is low, and is filled if none fits; 0: sealed
  h       cell size of the studies in mm; default: one and a half walls
  body    the outside, for example with rounded edges: r.shape.intersect(space, round=2); default: r.body
  ```

### `Grade`

See fk.grade

* **`.case`** `(weight=1.0)`

  Start another load case: the loads that follow act on their own, not together with those before. weight: its share in the goal.

* **`.law`** `(n=16, count=7)`

  Stiffness and density of the lattice at sizes over the range: [(size, Effective)]

* **`.solve`** `(volume=None, mass=None, h=None, smooth=None, steps=60, symmetry=None, progress=None, again=None)`

  The stiffest distribution of sizes with a given amount of material.

  ```text
  volume   share of the space that is solid material, skin included; or give mass in g
  h        cell size in mm of the averaged model; default: half a lattice cell, or less in small parts
  smooth   distance in mm over which sizes may change; default: one lattice cell
  ```

### `GradeResult`

body: the lattice within the space, with its skin. size: field of wall or strut sizes. gain: share of the work that grading saves. history: work of the loads after every step (N mm).

* **`.check`** `(h=None, **k)`

  Studies of the finished part, with everything it was designed for: a Result, or one for each load case.

## Hollow shapes

### `Hollow`

body: the finished part. core: the hollow space alone. mass (g). peak: highest stress of all load cases, away from supports and loads (MPa), and stress: the same as a field.
spaces: volume of every hollow space (mm3). holes: (point, outward direction) of every drain hole. history: (mass, peak) after every round.

* **`.check`** `(h=None, **k)`

  Studies of the finished part, with everything it was designed for: a Result, or one for each load case.

## Solving on a graphics card

### `use_gpu`

```text
fk.use_gpu(on=None)
```

Whether studies and optimisations use the graphics card. None: from about 150 thousand cells (30 thousand in an optimisation, or once the card is running), if it is a separate card or an Apple chip. True: always, also on an integrated chip. False: never. The environment variable FIELDKIT_GPU=0 or 1 does the same.

### `graphics`

```text
fk.graphics()
```

Name of the graphics card that studies can use, or None

## Files

### `save`

```text
fk.save(path, *bodies, h=None, mesh=True, field=True, step=True, title=None, metadata=None, engine=None, level=6, simplify=None, pieces=None, fittings=())
```

Write bodies to a 3MF file.

```text
h      cell size of the stored mesh (default: 1/200 of the longest side, or coarser to stay near 400,000 triangles; finer where thin walls would fall apart, see Body.print_mesh)
mesh   include an ordinary mesh for programs without volumetric support. With mesh=False the level sets go into the root model.
field  include the design (functions, parameters, imported geometry)
step   include the STEP files of imported parts
simplify   tolerance in mm for the stored mesh: far fewer triangles where the part is flat. The design itself is not affected.
pieces     how many separate pieces each body is meant to have (default: 1, or what Body.apart says). A warning tells about others: loose scraps, or parts that nothing holds
fittings   bodies that show how the design is used, such as the wheels around a frame. They are drawn by fieldkit's viewer, but are not part of the design: slicers do not see
           them, and they do not count in its size, weight and pieces. They come back as Document.fittings
```

Returns the number of bytes; path=None returns the bytes.

### `load`

```text
fk.load(path)
```

Open a 3MF file (path or bytes). Designs, parameters, imported geometry and STEP files come back as they were saved.

### `Document`

A 3MF file. `bodies` are ready to combine, change and save again; `fittings` are shown with them, but not part of the design; `doc` and `bufs` hold the raw contents.

* **`.body`** (property)

  All bodies of the file as one.

* **`.step`** (property)

  {path: bytes} of the STEP files inside

## Meshes

### `Mesh`

* **`.closed`** `()`

  True when every edge is shared by exactly two triangles in opposite directions.

* **`.pieces`** `()`

  How many separate solids there are, without specks smaller than one cell. More than expected means loose scraps, or walls thinner than the cells of the mesh.

* **`.crumbs`** `()`

  How many specks smaller than one cell there are. More than a few mean that some walls are thinner than the cells, so that the mesh is torn.

* **`.shells`** `()`

  The separate solids, largest first: rows of volume, centre, low and high corner; and the number of the solid of each vertex, -1 for the walls of hollows

* **`.report`** `()`

  What the mesh is worth for other programs: closed and manifold, pinched points, triangles that cross each other (with places), triangles without area, needles, separate pieces

* **`.read`** `()`

  The triangles of an STL, OBJ or PLY file as they are

* **`.repair`** `(weld=None)`

  A copy that is worth more to other programs: points closer than `weld` (default: a millionth of the size) become one, double and empty triangles go, all triangles face the same way and outwards, and holes are closed with flat fans. What was done is in `.repaired`.
  Walls that cross stay as they are; body.mesh(h) of the result makes a clean new surface of those, too.

* **`.simplify`** `(tolerance=None, count=None)`

  The same surface with far fewer triangles where it is flat. tolerance: how far it may move, in mm. A closed mesh stays closed, and sharp edges stay sharp.
  count: at most this many triangles instead, with the smallest tolerance that gets there; it is left in `.tolerance`

* **`.step`** `(name='part', flat=0.002)`

  The mesh as the text of a STEP file: a true solid with flat faces. Triangles that lie in one plane to within `flat` mm become one face with straight edges; curved surfaces stay facets. Simplify the mesh first.

* **`.save`** `(path, name=None)`

  Binary STL, or by the end of the name: .step or .stp, .obj, .ply. OBJ and PLY keep which triangles share a point; STL does not.

## Slices

### `Slices`

Contours of a body in layers. z: top of every layer in mm; `loops(k)`: the closed contours of layer k, outlines counter-clockwise, holes clockwise.

* **`.areas`** (property)

  Solid area of every layer in mm2

* **`.volume`** (property)

  mm3

* **`.mask`** `(k, pixel=0.05, size=None)`

  Layer k as an image for a resin printer: 255 solid, 0 empty, grey where the border crosses a pixel. The first row is at the largest y. size: (width, height) in pixels, with the part in the middle.

* **`.save`** `(path, **k)`

  Write the layers; the ending chooses the format. Returns the number of bytes.

  ```text
  .cli   Common Layer Interface 2.0, binary, for laser and electron beam machines
  .3mf   a mesh together with the layers, after the 3MF slice extension
  .svg   one drawing with a group for each layer
  ```

  .zip or a folder   PNG masks, one per layer: pixel=.05 (mm), size=(width, height) of the display

## The graph

Values, functions and nodes. Most designs need only `param`, `where` and arithmetic on `pos`.

### `pos`

A value of the graph.

### `param`

```text
fk.param(name, value, min=None, max=None, unit=None)
```

A named number that stays editable: in Python, after saving and loading, and with a slider in the web viewer.

### `function`

```text
fk.function(f=None, *, name=None, output='result')
```

Decorator: trace a Python function once into a named 3MF function. Annotate vector inputs with fk.Vec3; everything else is a scalar.
Return one value, or a dict of named values.

### `op`

```text
fk.op(kind, *args, **attrs)
```

Add any 3MF node by name, for example op("fmod", a, b). Results of plain numbers are folded.

### `lift`

```text
fk.lift(v)
```

Numbers, 3-sequences, 4x4 nested sequences, arrays, tensors and bodies as graph values.

### `vector`

```text
fk.vector(a, y=None, z=None)
```

A vector from three scalars, a 3-sequence, or one scalar repeated.

### `Function`

A named, reusable graph with typed inputs and outputs. Calling it inside another graph adds one functioncall node.

* **`.gradient`** `(*a, step=0.001, **k)`

  Unit direction, gradient and its length by central differences: works for meshes and images as well.

### `Value`

One output of a node: a scalar, a vector or a 4x4 matrix at a point.

* **`.named`** `(name)`

  Label shown in the file and in other programs.

### `GraphError`

The code asks for something a 3MF function cannot express.

### `Vec3`

Annotation: a vector input of a function.

### `Scalar`

Annotation: a scalar input of a function.

### `Mat4`

Annotation: a matrix input of a function.

### `gradient`

```text
fk.gradient(v, step=0.001)
```

Gradient of a scalar field with respect to pos. Exact where the graph is made of formulas; central differences where it uses meshes, images or beams.

### `at`

```text
fk.at(v, q)
```

The same field evaluated at another position, itself a function of pos.

### `from_torch`

```text
fk.from_torch(f, name=None)
```

A 3MF function from a PyTorch function or nn.Module of points. Scalar nn.Parameters become editable parameters.

### `to_torch`

```text
fk.to_torch(f)
```

An nn.Module computing a body, field or function of pos. Its parameters are the parameters of the graph, so designs can be fitted with torch.optim.

### `to_python`

```text
fk.to_python(f)
```

Editable Python source for a function and everything it calls.

### `mix`

```text
fk.mix(a, b, t)
```

a at t = 0, b at t = 1

### `stress_colour`

```text
fk.stress_colour(*a, **k)
```

0: metal grey, .5: orange, 1: dark red

### `x`

A value of the graph.

### `y`

A value of the graph.

### `z`

A value of the graph.

### Functions of numbers and fields

`const`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `exp`, `log`, `log2`, `log10`, `sinh`, `cosh`, `tanh`, `round_`, `ceil`, `floor`, `sign`, `fract`, `fmod`, `mod`, `power`, `minimum`, `maximum`, `clip`, `where`, `dot`, `cross`, `norm`. They work on numbers, vectors and fields; the NumPy and PyTorch functions of the same names do the same.

## Errors

### `FieldkitError`
