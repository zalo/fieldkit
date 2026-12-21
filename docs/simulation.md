# Simulation

[Documentation](README.md)

Units are mm, N, MPa, W and K; flow uses Pa, m/s and litres per minute. All studies are linear unless they say otherwise. See [Limits](limits.md) before you rely on a number.

![A bracket bends under load, enlarged, coloured by stress](images/load.webp)

## Stress, heat and stiffness

```python
import fieldkit as fk

part = fk.box(60, 20, 20) - fk.cylinder(6, 30).move(15, 0, 0)
light = part.shell(1.5) | (fk.gyroid(8, 1) & part)
study = fk.study(light, "AlSi10Mg").fix("-x").load(fk.cylinder(6.2, 30).move(15, 0, 0), force=(0, 0, -400), bearing=True)
result = study.solve(h=1)                       # without h: 2.5 cells through a typical wall, at most a million
print(result)                                   # highest stress and where, deflection, safety, and whether the numbers have settled
result.preview("stress.png")
wall = fk.ramp(result.stress, 5, 40, .8, 2.4)   # results are fields and can size the next version

warm = fk.heat(part, "AlSi10Mg").hold("-x", 20).load("+x", power=15).solve(h=2)
bent = fk.study(part, "AlSi10Mg").fix("-x").heat(warm.temperature - 20).solve(h=2)
print(fk.effective(fk.gyroid(8, 1), 8, "AlSi10Mg"))      # stiffness of the lattice as a material
```

* The solver works on a grid straight from the field, so lattices need no mesh. Boundary cells are cut exactly where the surface runs.
* `fix`, `spring`, `load`, and `hold` and `cool` of a heat study say where with a side (`"-z"`, `"bottom"`), a body that encloses the surface, build123d faces, `(part, face numbers)` or a function of points. Loads are `force`, `pressure`, `moment`, `gravity`, `spin` and `heat`.
* Units are mm, N, MPa, g/cm³, W and K. `fk.MATERIALS` holds typical values; for a real part, use `fk.Material(...)` with those of your supplier and process.
* Beams, rings, plates with holes and heated bars agree with their textbook solutions to about 1 %. By default the study is repeated with coarser cells, and the text says when a value still changes. Walls should be at least as thick as a cell. Start with a coarse `h`.
* **On a graphics card.** `pip install "fieldkit[gpu]"` adds one package, `wgpu`, and studies and optimisations then use the card by themselves where that saves time: a separate card or an Apple chip, from about 150,000 cells, or 30,000 once it is running. `fk.graphics()` names the card, `fk.use_gpu(False)` turns it off, `fk.use_gpu(True)` insists on it, and `result.info["solver"]` says what was used. The card computes in single precision; every result is then checked in double precision by the processor, which takes over when the check fails, the card gives up or the grid does not fit. Heat and `effective` stay on the processor.
* Compared with CalculiX on ten-node tetrahedra, the largest deflection of a beam, a tee and a bracket differs by about 1 % or less. Lattices need finer cells: with three through a strut an octet lattice came out 9 % too stiff, with six 2 %.
* `result.reactions` are the forces of the supports on the part. Their sum always balances the loads; how several supports share them is as accurate as the rest.
* A support chosen by a function of points ends where the triangles of the surface end, about half a cell from the line you meant. For small supports use a CAD face or a body.
* Small, elastic deflections only: no contact, buckling, fatigue or permanent deformation. Printed parts are often weaker across their layers.

## Meshes for other FEA programs

`fk.study` needs no mesh. To check its results with another program, or to compute what it cannot (contact, large deflections, buckling, vibration), export tetrahedra:

```python
import fieldkit as fk, numpy as np

part = fk.box(40, 20, 8) - fk.cylinder(4, 20).move(12, 0, 0)
mesh = part.fea_mesh(h=2.5, quadratic=True)     # ten nodes per element; without h: about two elements through a typical wall
print(mesh)                                     # size, angles, volume, and warnings such as walls with a single element
mesh.name("bore", lambda p: np.hypot(p[:, 0] - 12, p[:, 1]) < 4.01)
mesh.save("part.msh")                           # Gmsh; .vol Netgen and NGSolve, .inp CalculiX and Abaqus, .bdf Nastran, .vtu ParaView
mesh.save("skin.stl")                           # the same boundary as triangles, also .3mf

case = fk.study(part, "AlSi10Mg").fix("-x").load(fk.cylinder(4.1, 30).move(12, 0, 0), force=(0, 0, -300))
case.export("case.inp", h=2.5)                  # with supports, loads and material, ready for CalculiX or Abaqus
print(part.mesh(.5).report())                   # is any triangle mesh closed, manifold and free of crossings?
```

**What you can rely on.** The tetrahedra are cut from a regular lattice by the field (isosurface stuffing, [Labelle and Shewchuk 2007](https://people.eecs.berkeley.edu/~jrs/papers/stuffing.pdf)), so holes and overlaps cannot arise. Then points move onto the surface, sharp edges and corners, but only as far as the elements stay well shaped. Every finished mesh is checked again in full, and a place that fails is made anew with fewer changes. The result always has these properties, which `mesh.report()` repeats as numbers:

* All elements have positive volume, and neighbours share whole faces.
* The boundary is closed and manifold. No triangles cross or touch where they should not, also after rounding to the single precision of an STL.
* Angles between the faces of an element lie between 8.6° and 171.4°; in 99 % of the elements of all samples the smallest is above 22°. Ten-node elements are valid everywhere inside, not only at their corners.

If you need a triangle mesh for another mesher, use `fea_mesh(...).surface()` and not `print_mesh()`. The mesh for printing is closed and has two triangles at every edge, but in all samples a few of its triangles cross each other. Slicers do not mind, volume meshers often do.

**What to look out for.**

* Use `quadratic=True` for stress and bending. Four-node elements are too stiff: a beam of 100 × 10 × 10 mm bends 4 to 6 % too little with them, and 1 % too little with ten nodes.
* Details smaller than `h` are blunted, above all thin wedges where a lattice is cut off. Now and then an edge is cut off between two of its points (`edges_cut_off`). Compare `mesh.volume` with `part.measure()["volume"]`: tilted blocks with 4 to 10 elements across are 0.005 to 0.05 % off on average, a gyroid 1 % with two elements through its walls.
* Walls need two elements, or ten-node ones. The warning gives the `h` that is needed.

**Names.** Surfaces are named `X_MIN` to `Z_MAX` after the sides, `FACE_0`, `FACE_1` ... after the faces of a CAD part, and with your own names. In `.inp` each name is a node set and, with `_F` added, a surface for pressure or contact. In `.msh`, `.vol` and `.vtu` each triangle has one name: yours first, then the CAD face, then the side. In `.bdf` each name is an SPC1 set and a unit pressure. Units are mm, N, MPa and t, so densities are in t/mm³.

**Load cases.** `export` turns every support and load of a study into boundary conditions and nodal forces. Their sum and moment equal those of the study to rounding. Sliding supports become equations, springs become spring elements. Largest deflection in mm, computed from exported files:

| Case | `fk.study` | CalculiX, ten nodes | Difference |
|---|---|---|---|
| Beam, 100 × 10 × 10 mm (theory: 0.3839 mm) | 0.3826 | 0.3812 | −0.4 % |
| Welded tee with pressure, moment, weight and heat | 0.02882 | 0.02906 | +0.8 % |
| Machined bracket from STEP | 0.0973 | 0.0985 | +1.2 % |
| Gyroid lattice, cells of 0.6 mm | 0.0108 | 0.0123 | the peak sits on one splinter at the cut edge; elsewhere 1.9 % (rms) |
| Octet lattice, struts of 1.6 mm, cells of 0.5 mm | 0.00276 | 0.00300 | +8.9 % |
| The same with cells of 0.25 mm | 0.00294 | 0.00300 | +2.1 % |

Thin struts are the weak point of `fk.study`: with three cells across, they come out about 8 % too stiff, with six about 2 %.

**Which one to use.** `fk.study` is much faster: the octet lattice takes 5 s with 628,000 cells, CalculiX 40 s with 114,000 elements. Its cells are cut exactly where the surface runs, so no wedge is blunted. Use it to design, to compare and to optimise. Export when you need a second opinion, a kind of analysis that is missing here, or a report from a program that your customer accepts. Peaks at sharp inner corners and at the rim of a support grow with finer elements in both; compare stresses a little away from them.

**Size.** Measured on a busy computer with 32 threads. Memory is what is needed on top of the loaded design.

| Sample | h | Elements | Time | Memory |
|---|---|---|---|---|
| `bracket` | 1.3 | 0.60 million, ten nodes | 3 s | 0.12 GB |
| `arm` | 1.3 | 0.57 million, ten nodes | 1.3 s | 0.12 GB |
| `head` | 1.5 | 1.47 million | 6 to 11 s | 0.30 GB |
| `head` | 1.5 | 1.47 million, ten nodes | 7 to 11 s | 0.36 GB |
| `split` | 1.5 | 1.57 million | 8 to 14 s | 0.29 GB |
| `cushion` | 1.0 | 4.18 million | 13 to 22 s | 0.54 GB |

Files are written in pieces and take little extra memory (`.inp` with its sets up to 0.25 GB). 1.5 million elements are 70 to 130 MB, 260 MB with ten nodes, and take about a second. A mesh that would need more than 80 % of the free memory is refused, with the element size that would fit; `memory=` sets another limit in bytes. The other program usually needs far more: a direct solver takes tens of GB for a million ten-node elements, so choose an iterative one (CalculiX: `*STATIC, SOLVER=ITERATIVE CHOLESKY`).

The files were read with meshio, Gmsh, Netgen, NGSolve and CalculiX, and cases were solved in the last two. Abaqus and Nastran were not available; those files follow the published formats only.

## Flow of air and liquids

```python
import fieldkit as fk

pipe = fk.cylinder(8, 40)
room = pipe - (fk.gyroid(10, 1) & fk.cylinder(9, 24))                  # the body is the space that the fluid fills
r = fk.flow(room, "water").inlet("-z", flow=.1).outlet("+z").solve(h=.6)
print(r)                                                               # pressure drop, highest speed, Reynolds number, warnings
fk.save("flow.3mf", (fk.gyroid(10, 1) & fk.cylinder(8, 24)), r.lines(radius=.2, n=20))      # with the paths of particles
print(fk.permeability(fk.gyroid(10, 1), 10, n=32))                     # mm2, for slow flow through an endless lattice
```

* An inlet takes `speed` in m/s, `flow` in l/min or `pressure` in Pa; an outlet a pressure, which is 0 if you give none. `where` is a side, a body around the opening or a CAD face. `repeat="xy"` makes the box one piece of an endless panel. Results in Pa and m/s: `r.speed`, `r.velocity` and `r.pressure` are fields.
* `fk.FLUIDS` holds air, water, blood, oil and others; `fk.Fluid(name, density, viscosity)` makes your own.
* Checked against known values: arrays of spheres to 1 %, a pipe to 2 %.
* There is no model of turbulence. If the flow keeps swinging, the result is an average and says so. Above a Reynolds number of about 1,800 the real pressure drop is higher.

**Walls that breathe.** Panels 10 mm thick, 15 % solid, with walls of about 0.46 mm:

| Filling | Pressure drop at 0.1 m/s, Pa | At 0.5 m/s, Pa | Bending stiffness, % of solid | Pressed flat, % of solid |
|---|---:|---:|---:|---:|
| Gyroid | 0.11 | 1.57 | 1.6 to 2.6 | 5.0 |
| Octet struts | 0.09 | 1.42 | 2.9 | 2.6 |
| Kelvin struts | 0.06 | 0.99 | 2.4 | 2.6 |
| Hexagonal tubes through the wall | 0.03 | 0.27 | 1.2 | 15 |
| Square tubes | 0.03 | 0.30 | 8.1 along the walls | 15 |
| Triangular tubes | 0.03 | 0.32 | 5.4 to 5.8 | 15 |

Tubes that lead straight through need between a third and a sixth of the pressure of a gyroid. Triangular ones are also at least twice as stiff in bending as a gyroid. On any body, `fk.ribs(body, cell, width, height=wall, side="in", kind="triangles")` makes such a wall, and `fk.openings` a softer one with round holes.

![A block in the shape of a cross is taken away until only the slender frame of a quadcopter is left](images/shaped.webp) ![A solid block is taken away until only the slender frame of a bicycle is left](images/carved.webp)

## Shapes found by the solver

```python
import fieldkit as fk

space = fk.box(80, 20, 40)
shape = fk.topology(space, "AlSi10Mg").fix("-x").load("+x", force=(0, 0, -300)).solve(volume=.3, h=2, symmetry="y")
shape.body.save("arm.3mf"); print(shape, shape.check())      # check() computes the finished shape on its own

graded = fk.grade(space, lambda wall: fk.gyroid(8, wall), cell=8, sizes=(.6, 3), skin=1).fix("-x").load("+x", force=(0, 0, -300)).solve(volume=.4)
print(graded, graded.check(h=.8))
```

* `topology(space, keep=, avoid=)` finds the stiffest shape with a given amount of material. `extrude="z"` gives one cross-section, `member` a least thickness, and `.case()` starts another load case. `mass=` gives the amount in grams instead of `volume=`.
* **Thin struts in a large space.** Give several cell sizes, `h=(5, 3)`: each search looks only around the shape before it. Below 8 % of the space the search is `gradual`: it begins with far more material and takes it away step by step, because the quick way loses long struts. `start=` goes on from an earlier result or from a file.
* **Hollow.** `shape.hollow(1.2, stress=70)` turns the bars into tubes with walls of 1.2 mm, thicker inwards where any load case has more than 70 MPa, and drills drain holes into every hollow space where the stress is low. For the same weight, hollow bars are much stiffer and buckle later than solid ones, so search with two or three times the weight you want.
* `printed="+z"` makes a shape that needs next to no supports: layers grow in that direction, and surfaces lean out from upright by no more than about `angle` (45 degrees; 25 to 65 are possible). Loaded regions and those in `keep` stay as they are; if they hang in the air, material grows below them. On a cantilever of 80 x 20 x 40 mm the surface that leans out by more than 50 degrees fell from 701 to 71 mm² with 45 degrees and to 31 mm² with 35. The first cost 4 % in deflection, the second 17 %. Small overhangs remain where bars meet: look at `fk.printable(shape.body)`.
* `grade` sizes a lattice by load. On a cantilever of 40 % density it was 31 % stiffer than one wall thickness of the same weight.
* Both minimise the work of the loads, not the highest stress. Read `check()` before you trust a part, and round inner corners that carry load.
