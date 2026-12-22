# Modelling

[Documentation](README.md)

![The cells of a gyroid in a bracket shrink and grow as a parameter changes](images/cells.webp)

## Bodies

Lengths are in the unit of the model (mm in the file), angles in degrees. Every operation returns a new body. Any size, radius or thickness can be a number, a parameter, or a field that varies in space.

| Task | Calls |
|---|---|
| Solids | `box(x, y, z, round=)`, `sphere(r)`, `cylinder(r, h, round=)`, `cone(bottom, top, h)`, `capsule(a, b, r, end_radius)`, `torus(r, tube)`, `ellipsoid(x, y, z)`, `plane("z", at)`, `slab("z", lo, hi)` |
| Flat profiles | `circle`, `rectangle`, `polygon(points)`, `ngon(sides, r)`, then `.extrude(h)` or `.revolve(offset)` |
| Combine | `a \| b`, `a & b`, `a - b`, `~a`; `a.union(b, round=2)`, `.intersect`, `.subtract` with `round=`, `chamfer=` or `smooth=`; `a.morph(b, t)` |
| Offsets | `.offset(d)`, `.shell(t, side="in"/"out"/"center")`, `.round_edges(r)`, `.fill_corners(r)` |
| Place | `.move(x, y, z)`, `.rotate(deg, axis, about)`, `.scale(k)`, `.mirror("x", at, both=)`, `.pattern((4, 3, 1), (20, 20, 0))`, `.polar(8)` |
| Deform | `.twist(deg_per_unit)`, `.bend(radius)`, `.warp(vector_field)`, `.at(mapping)` for anything else |
| Lattices | `make_lattice(kind, cell, size, mode)` for 27 kinds, `wrap(body, size).lattice(depth, radius)` around a whole body (beta), `steer(body, points).net(size)` with rows steered by points (beta), `gyroid(cell, thickness)`, `tpms(kind, cell, thickness= / density= / solid=)`, `strut_lattice(kind or own cell, cell, radius, node=)`, `voronoi(body, cell, radius)`, `beams(nodes, pairs, radii)`; follow CAD faces with `cells_on(face, ...)` or `cells_between(a, b, ...)` in place of the cell size, or an axis with `space=cylindrical(...)` or `spherical(...)` |
| Fields | `field_from_points(points, values)`, `field_from_grid(array, lo, hi)`, `ramp(field, start, end, low, high)`, `noise(size)`, `x`, `y`, `z`, `pos`, any body (its distance) |
| Attach data | `.color(rgb or field)`, `.attribute("stiffness", field)`, `.named(name)` |

Two rules worth knowing:

* `offset`, `shell` and `round` need true distances. Booleans, warps and uneven scaling give fields that are only close to a distance. Use `.normalized()` for a cheap correction, or `.redistance(h)` for an exact one that meshes the body.
* A rounded union adds material wherever both surfaces are near each other, also on the outside where a core ends at the skin of its part. Trim it: `part.shell(2).union(core, round=.6) & part`.

## The raw graph

The nodes are the nodes of the 3MF implicit extension, one to one. Write functions of one point with operators and with NumPy, PyTorch or `fk` functions. All of them add nodes; nothing is computed.

```python
import numpy as np
import fieldkit as fk

@fk.function
def wave(pos: fk.Vec3, cell: float, height: float):
    """A named function in the file. It can call other named functions."""
    s = np.sin(pos * 2 * np.pi / cell)                # torch.sin and fk.sin give the same node
    return pos.z - height * s.x * s.y

surface = fk.body(wave(fk.pos, 12, fk.param("height", 2, min=0, max=4)))
tile = surface & fk.box(48, 48, 12)
print(tile.python())                                  # the graph back as Python source
print(tile.wgsl()[:80])                               # and as a WebGPU shader function
print(tile(np.random.rand(1000, 3) * 10).shape)       # distances at points
```

* There is no batch axis. `p.x`, `p[0]`, `p[..., 0]` and reductions over the last axis work; mixing points is an error, and so are `if` on a value and `math.sin`.
* `fk.where(a < b, x, y)`, `fk.op("fmod", a, b)` for any node by name, `fk.gradient(value)`, `fk.at(value, position)`.
* `fk.from_torch(module)` traces a small network or any module that takes one point. `part.torch()` gives a differentiable module whose parameters are the parameters of the design, for optimisation with autograd.

Why not store a PyTorch graph: 3MF functions have named, nested functions and per-point types, which `torch.fx` flattens or does not check, and PyTorch has no official browser build and is a download of hundreds of megabytes. So PyTorch is a way in and out, not the format.

## Imported CAD

```python
import fieldkit as fk

part = fk.step("examples/step/machined_bracket.step")    # fk.cad(shape) takes a build123d object; fk.mesh reads STL
near_base = fk.faces(part, 0)                         # distance to CAD faces by number, or by build123d face
core = fk.gyroid(9, fk.ramp(near_base, 0, 20, 2, .8))
light = part.shell(1.5) | (core & part)
print(light.measure(h=1)["volume"], light.clearance(fk.sphere(3).move(0, 0, 200)))
```

An imported part has three engines. Choose one per call (`engine="exact"`) or for everything with `fk.set_engine`.

| Engine | What it evaluates | Use it for |
|---|---|---|
| `"mesh"` (default) | the triangles stored in the file, within 1/2000 of the part size | everything; works everywhere without the STEP file |
| `"bricks"` | an adaptive distance grid, built once per part and kept in `~/.cache/fieldkit` | many edits of one large part |
| `"exact"` | the true BRep surfaces | final checks and tight tolerances |

Files always store the mesh and the STEP file. Bricks are never stored in them.

## Sweeps

```python
import math
import fieldkit as fk

coil = [(15 * math.cos(t / 10), 15 * math.sin(t / 10), t * .12) for t in range(200)]
spring = fk.sweep(coil, fk.circle(1.5))
handle = fk.sweep([(0, 0, 0), (0, 0, 20), (15, 0, 40), (40, 0, 45)], fk.rectangle(8, 4), end=fk.circle(4), twist=90)
```

`path` is a list of points on a smooth curve or a build123d edge. The profile can be a function of the way along it, from 0 to 1.

## Fields from data

```python
import numpy as np
import fieldkit as fk

points = np.random.default_rng(0).uniform(-20, 20, (3000, 3))      # nodes of a simulation, sensors, test points
stress = np.hypot(points[:, 0], points[:, 1]) * 5
field = fk.field_from_points(points, stress)                       # or field_from_points("result.csv", "von Mises (MPa)")
wall = fk.ramp(field, 20, 100, fk.param("thin", .5), fk.param("thick", 2.))
part = (fk.gyroid(8, wall) & fk.box(36)).color(fk.colormap(fk.ramp(field, 0, 120))).attribute("stress", field)
part.save("sized_by_stress.3mf")
```

* `field_from_points(points, values, method=, near=, smooth=, voxel=, within=)` takes numbers or vectors. `"linear"` fits a plane to the nearest 16 points and is the default, `"average"` weighs them by distance, `"nearest"` takes the closest one. `smooth` evens out noise over a distance.
* `field_from_grid(array, lo, hi)` takes values on a regular grid, `[i, j, k]` or `[i, j, k, 3]`.
* The values are resampled once, by default at half the distance between the points and with at most 2 million samples, and stored as a 16-bit image stack in the 3MF. Beyond the points the field keeps its border value.
* Only tables of points are read. Export nodal results from a simulation as CSV; its native files are not understood.

## Checking a part without a screen

* `part.measure(h)`: volume, area, centroid, inertia, box, with `error` from a second mesh of twice the cell size.
* `part.thickness()`: smallest, 1 % and median wall, and where the smallest is. Where a lattice is cut off, slivers are real but do not matter: judge by the 1 % value, `["p1"]`.
* `part.clearance(other)`: smallest gap, negative for overlap.
* `part.section("z", at)`: area and picture of a slice. `part.preview(path, cut="y", field=..., range=...)`: pictures with a scale bar and dimensions.
* `part(points)`, `part.normals(points)`, `part.box()`.
* `part.connections(least=.8)`: does the part hang together, and would it still without everything thinner than 0.8 mm?

```python
import fieldkit as fk

part = fk.sphere(6).move(-9) | fk.sphere(6).move(9) | fk.cylinder(.3, 14).rotate(90, "y")   # two balls on a rod
c = part.connections(least=.8)
print(c)
# All connected: one piece (cells of 0.15 mm)
# Material thinner than 0.8 mm: 0.1% of the volume. Without it the body falls into 2 parts
#   part 1  906 mm3 at (9.0, 0.0, 0.0), 12.0 x 12.0 x 12.0 mm
#   part 2  904 mm3 at (-9.0, 0.0, 0.0), 12.0 x 12.0 x 12.0 mm
#   neck    0.6 mm wide at (0.3, 0.0, 0.0), between part 1 and part 2
c.whole, c.split, c.pieces, c.scraps, c.parts, c.necks, c.thin      # the same as data; c.as_dict() for JSON
```

`pieces` are solids that touch nowhere, largest first; those below 1 % of the largest are `scraps`, such as the ends of struts where a lattice is cut. `whole` is false for any of them, `split` only when a large piece is or would be apart. `least` is the thinnest material that your printer makes or that you trust. Material up to 10 % thinner still counts, so walls made exactly to the limit pass. `settled` is false when smaller cells would still change the number: then some walls are thinner than the cells.

Saving warns about pieces that nobody announced. `part.connected()` drops loose pieces, `part.connected(keep=2)` keeps the two largest. A plate with several parts says so with `part.apart(3)` or `save(..., pieces=3)`; the file keeps the number, and joining or cutting the body sets it back to one.
