# fieldkit and nTop: what is there, what is missing

A comparison of fieldkit with the public block reference of nTop 6.6, made on 20 December 2026. In nTop, a *block* is one function or node. The list shows which of them have a counterpart here, and what to build next.

nTop is a trademark of nTop Inc. This project is not affiliated with nTop Inc., nor endorsed by it. The comparison rests on nTop's public documentation alone; the program was not used. The purposes in the tables are our own short wording, so read nTop's pages for what a block does exactly.

* [In short](#in-short)
* [Where the list comes from](#where-the-list-comes-from)
* [Counts](#counts)
* [The gaps, ranked](#the-gaps-ranked)
* [In which order](#in-which-order)
* [What fieldkit has that was not found there](#what-fieldkit-has-that-was-not-found-there)
* [All blocks](#all-blocks)

## In short

* Of 642 blocks, 197 have a direct counterpart, and 201 are done in another way with one or two existing calls. 100 are covered partly, 122 are missing, and 22 are not needed here.
* The numbers flatter fieldkit: arithmetic alone makes 62 blocks, while buckling is a single one. The ranking below is more useful than the counts.
* Modelling, periodic and random lattices, lattices on CAD faces, linear stress, steady heat and topology optimisation for stiffness are covered.
* The largest gaps for prosthetics, braces and filament prints: buckling, lattices that follow a scanned surface, limits on stress and movement in the optimisation, and materials that are weaker across their layers.

## Where the list comes from

| Source | Used for |
|---|---|
| https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks | names, categories, purposes |
| https://docs.ntop.com/_llms/product-documentation/n-top/block-documentation/blocks.txt | index of all block pages |
| https://docs.ntop.com/sitemap.xml | check that no page is missing; dates |
| https://docs.ntop.com/Product-Documentation/ntop/release-notes/version-6.6 | version |

* **Complete for the public reference.** Index and sitemap both hold the same 746 pages. 98 of them only group blocks, 6 more only point to blocks in other categories, and 642 describe a block. The pages were last changed between 4 November and 14 December 2026.
* Every block counts once, in the category of its page, although nTop shows some in several places.
* About 25 pages were opened, among them those on analysis, optimisation, flow and export. For the other blocks the comparison rests on name, category and short description. Settings of a block can therefore hide differences that are not listed.
* Not part of the list: nTop Automate (runs without a screen), nTop Core (a C++ library) and the community packages. Blocks that are not in the public reference cannot be seen from outside. Nothing here was filled in from memory.
* The fieldkit side was read from the code, and the less obvious calls in the tables were tried on small bodies.

## Counts

* **yes**: a call for the same task. **other way**: the same result with one or two existing calls, plain Python, or build123d. **partly**: options are missing, or you have to write your own numerical code.
* **missing**: nothing usable. **not needed**: formats and machines of single makers, or only useful inside nTop.

| Category | Blocks | yes | other way | partly | missing | not needed |
|---|---:|---:|---:|---:|---:|---:|
| Create | 59 | 19 | 30 | 9 | 1 |  |
| Modeling | 78 | 23 | 20 | 19 | 16 |  |
| Lattices | 43 | 18 | 10 | 7 | 7 | 1 |
| Fields | 24 | 5 | 15 | 3 | 1 |  |
| Math | 62 | 36 | 24 | 1 |  | 1 |
| Structures (stress and heat) | 100 | 30 | 22 | 18 | 29 | 1 |
| Fluids | 14 | 5 | 2 | 2 | 4 | 1 |
| Optimization | 42 | 14 | 1 | 10 | 17 |  |
| Parameter Optimization (beta) | 13 | 2 | 1 | 3 | 7 |  |
| Utilities | 64 | 11 | 36 | 13 | 4 |  |
| Manufacturing | 30 | 7 | 7 |  | 10 | 6 |
| Beta | 19 | 4 | 1 | 3 | 10 | 1 |
| Rib Design | 10 | 2 |  | 5 | 3 |  |
| Additive Manufacturing | 22 | 1 | 8 |  | 2 | 11 |
| Architected Materials | 28 | 6 | 14 | 5 | 3 |  |
| Design Analysis | 27 | 13 | 4 | 2 | 8 |  |
| Lightweighting | 7 | 1 | 6 |  |  |  |
| **All** | **642** | **197** | **201** | **100** | **122** | **22** |

## The gaps, ranked

Ranked by use for design without a screen, by programs and agents, and for breathable prosthetics, braces, filament (FDM) lattices, stress analysis and topology optimisation. Effort: *small* is a function on top of what exists, *medium* a new method in one module or in the core, *large* a new solver or geometry library.

| | Gap | nTop blocks | Why it matters here | Use | Effort | How to add it |
|---:|---|---|---|---|---|---|
| 1 | Buckling, and beam elements for strut lattices | Buckling Analysis, FE Lattice Mesh, Beam Attribute, Lattice Domain | Thin struts and walls give way sideways long before the material breaks. Today `study` can call such a lattice safe | high | medium | `struts()` already gives nodes, pairs and radii: a frame model with SciPy yields stress, buckling load and vibration of a lattice at little cost. Then the same search for eigenvalues on the grid, for gyroids and ribs |
| 2 | Lattices that follow a scan (struts: beta, `wrap`, `morph`) | Cell Map from Quad Mesh, Quadrangulate Mesh, Lattice from Surface Mesh, Graph on Quad Mesh, Warp Cell Map to Body | Braces and sockets start from a scanned limb, but `cells_on` accepts CAD faces only; `wrap` (beta) lays struts around a whole scan, but walls and TPMS cannot follow it yet | high | medium | The flattening that joins several CAD faces works on triangles. Let it take a chosen patch of a mesh |
| 3 | Stress and movement as goal or limit | Stress and Displacement Response, Stress and Displacement Constraint, Design Response Constraint | `topology` and `grade` only know stiffness. A part that must not break or bend too far is found by trial | high | medium | Displacement needs one more solution per step; stress an averaged maximum and its derivative |
| 4 | Overhang rule in any direction, with chosen support regions | Overhang Constraint | The angle can be set (`printed="+z", angle=35`), and material grows below loaded and kept regions that hang in the air. Layers can only grow along an axis | medium | small | Turn the grid for directions off the axes; let chosen regions count as support |
| 5 | Search over parameters | Parameter Optimization with its goals, limits and history | Agents repeat this loop by hand: change, solve, compare | high | small | One call that takes parameters, a goal and limits, runs a grid or a SciPy search, keeps every result, and can stop early |
| 6 | Printed material with directions | Orthotropic Material and its properties, Transform Material | Filament parts are often much weaker across their layers | high | small | A material from values along and across the layers plus the build direction, and a safety factor for each direction. `Material(matrix=)` already carries the stiffness |
| 7 | Size of the pores | Lattice Pore Size | Decides about air, cleaning, and whether skin or a finger gets caught | high | small | Largest balls that fit into the empty space, from samples of the distance, as a list and as a field |
| 8 | CAD faces and parts by name or colour | Get CAD Faces by Name and by Color, Get CAD Bodies (three blocks) | Face numbers change when the CAD model changes, names do not. A script can then run on the next version | high | small | Read names, colours and the parts of an assembly on import, and accept them wherever a place is asked for |
| 9 | Loads and supports away from the part, springs between parts | Rigid Connector, Point Restraint, Spring, Structural Contact | A brace is loaded through a limb and a strap, a hinge through its pin | medium | small to medium | A remote point tied to a region; a spring between two regions; a joint with its own stiffness |
| 10 | Lattices and bends along guide curves | Bend and Sweep along One and Two Rails, Swept Coordinate Space | Limbs, handles and ducts are curved tubes | medium | medium | Hand out the coordinates that `sweep` already computes as a cell map, then add a second guide curve |
| 11 | Several sizes optimised together | Field Optimization with Parametric Voronoi, Shell and Shell-Infill Domain | Skin and foam share the load; now the skin is fixed and foams cannot be sized | medium | medium to large | Tables of stiffness by wall and cell from `effective`, then `grade` with more unknowns |
| 12 | Smooth CAD surfaces from any shape | CAD Body from Implicit Body, CAD Body from Quad Mesh | STEP files with facets are heavy and hard to edit in CAD | medium | large | Quad mesh, then fitted surfaces. Until then the 3MF keeps the exact design |
| 13 | Vibration | Modal Analysis, Natural Frequency Response and Constraint | Hand-held and moving parts; little use for braces | medium | small after 1 | The same eigenvalue search with mass instead of load |
| 14 | Textures, pictures and text | Cellular Noise, Sphere Grid Deboss, Map Bitmap to Plane, Import Bitmap | Grip, labels, sizes and names on parts | medium | small | Cellular noise, a picture on a face through `cells_on`, text by way of build123d |
| 15 | More strut networks and own cells | Lattice from Surface and Volume Mesh, Delaunay, Branched and Orthofoam Lattice, Custom Unit Cell, Graph projections | Trees as supports, struts on any mesh, own patterns on a face | medium | small | Edges of a mesh into `beams`; own bodies as cells of a cell map; own networks for `ribs` |
| 16 | Files for other programs | Export of results, Import Voxel Grid, Import FE Mesh, Import Neural Network, PLY and OBJ | Results stay inside fieldkit; medical scans come as voxels | medium | small each | Stress in .vtu next to the mesh, OpenVDB and image stacks, ONNX |
| 17 | Shell elements | FE Surface Mesh, FE Shell Mesh, Shell Attribute, the mesh blocks under Shell Modeling | Fast answers for thin sheets, which now need fine cells | medium | large | A separate solver, or export to one |
| 18 | Flow with turbulence, heat and porous regions | Flow Analysis, Isotropic Porous Medium Property | Coolers and fans. Breathing walls work at low speeds, where the present solver holds | medium | large | Porous regions first: `permeability` gives their value |
| 19 | Measurements as fields | Curvature, Volume and Surface Integral, Ray Cast, Field from Mesh Thickness, Smoothen Body | Small helpers that scripts often need | medium | small | Direct calls |
| 20 | More rules for optimised shapes | Max Feature Size, Pattern Repetition, Demold, Milling | Even wall thickness is useful for prints, the rest for other processes | low | medium | Largest thickness first |
| 21 | Meshes for parts of several materials | Multi-Region Mesh from Implicit | Hard and soft filament in one part | low | medium | One mesh with shared borders |
| 22 | Heating over time, radiation, changing properties | Transient and Nonlinear Thermal Analysis, Radiation Boundary Load | Rarely needed for these parts | low | medium | Time steps on the present grid |
| 23 | Supports and plates | Manufacturing Support Volume and Beams, 2D Nesting, Minimum Height Orientation | Slicers for filament do this well | low | medium | Tree supports are there as a beta (`supports`); missing: the volume of supports as a number for `orient` |
| 24 | Laser paths and more layer formats | Hatch (three blocks), CLF, SLC, Import Slice Stack | Metal printers | low | medium | CLF and SLC first |
| 25 | Draft and moulds | Add Draft, Demold Constraint | Cast and moulded parts | low | medium | Slanted offset away from a parting plane |
| 26 | Special cases of analysis | Cyclic Symmetry, Superelement, Inertia Relief, Aircraft Flow Analysis | Wheels, aircraft, satellites | low | medium | On demand |

**Not a gap towards nTop:** large deflections, contact that opens and closes, and fatigue. nTop's documentation describes its static analysis as linear and says that fatigue and nonlinear static analysis cannot be run (https://docs.ntop.com/help-articles/knowledge-base/structures/can-i-run-a-fatigue-or-nonlinear-static-analysis). Its contact block joins surfaces, bonded or sliding. Large deflections still matter here, for hinges and soft lattices.

## In which order

1. **Small and useful at once:** search over parameters (5), printed material (6), pore size (7), names and colours (8).
2. **Trust in thin structures:** beam model and buckling (1), then vibration (13), then limits on stress and movement (3).
3. **Shapes for bodies:** lattices on scans (2), along curves (10), more networks (15), textures (14).
4. **Connections and exchange:** remote loads and springs (9), files (16), helpers (19), several sizes together (11).
5. **Large, when somebody needs it:** smooth CAD surfaces (12), shell elements (17), richer flow (18). The rest on demand.

## What fieldkit has that was not found there

"Not found" means: no block with this purpose among the 642 names and short descriptions. Some of it can probably be built from several blocks, and settings or other parts of the documentation may cover more than was seen. Community packages that come close are named.

| fieldkit | Nearest thing in the public documentation |
|---|---|
| Fibres and stretched cells that follow any field of directions, from phasor noise (`fibres`, `oriented_cells`) | no block; a community page points to a research paper on this method that used nTop's kernel |
| Irregular minimal surfaces with cells graded by a field, and the two spaces beside them (`adaptive_surface`) | periodic minimal surfaces, Voronoi lattices |
| Auxetic sheets as a ready call (`auxetic`) | Custom Unit Cell |
| Bending hinges with a check of the free movement at every angle (`pivot`, `swing`) | none found |
| Splitting for assembly: tongue and groove along the seam, pins, magnets, a check that the pieces come apart (`split`) | community packages that split by printer size, and a wrist brace in two parts with connectors |
| Rounded openings of graded size through any wall (`openings`) | Perforate Body, Perforate from CAD Face |
| Permeability of a lattice in one call (`permeability`) | Flow Analysis on a modelled sample |
| Print check for filament: layers and struts, with bridges and material that starts in the air (`printable`) | Filter Beams by Angle, Manufacturing Support Volume, Minimum Support Orientations |
| Random foam that carries itself while it is printed (`foam`) | none found |
| Report on where a body would come apart if thin places fail (`connections(least=)`) | Split Mesh, Remove Floating Beams |
| Stress analysis of a body without making a volume mesh (`study`) | Static Analysis takes a model made from an FE mesh; a community package (Intact Simulation) works without one |
| The editable design inside an ordinary 3MF file, with parameters, CAD source and a mesh for any slicer | Export Implicit Body writes `.implicit` files for programs built on nTop Core; Export 3MF writes meshes and lattices |
| The design as Python source, as a WebGPU shader, and as a PyTorch module with gradients (`python`, `wgsl`, `torch`, `from_torch`) | Import Neural Network (ONNX) for learned models |
| Core and viewer in the browser, with sliders | none found |

## All blocks

Blocks with the same purpose and the same answer share a row. `part`, `a` and `b` are bodies; `fk.` is left out where a call starts with a function of fieldkit. How the calls work: [README.md](README.md).

### Create

**Primitives**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/create/primitives

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Box, Cube, Rounded Box, Bounding Box | boxes from centre and size, with rounded edges, and boxes as limits | yes | `box(x, y, z, round=)`, `.bounded(lo, hi)` |
| Box from Corners, Rectangle by Points, Slot by Points | the same from two corners or ends | other way | `box(...).move(...)`, `rectangle(...).move(...)` |
| Skewed Box | box with slanted sides | other way | `.at(mapping)` with a matrix |
| Cylinder, Rounded Cylinder, Sphere, Cone, Torus, Capsule | round solids | yes | `cylinder(r, h, round=)`, `sphere`, `cone`, `torus`, `capsule(a, b, r)`; cylinder and cone stand on z and are then moved and turned |
| Cylinder from Line Segment | cylinder between two points | other way | `beams([a, b], [(0, 1)], r)` has round ends; flat ends by `.rotate` and `.move` |
| Regular Polygon, Circle, Rectangle, Slot | flat profiles | yes | `ngon`, `circle`, `rectangle(x, y, round=)` |
| Spline Distance Field, Cubic Bezier Distance Field, Conic Distance Field | exact signed distance to a flat curve | partly | only as `polygon` through points, or extruded in build123d and imported with `cad` |

**Vectors**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/create/vectors

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Point, Vector, Plane, Plane from Normal | points, directions, planes | yes | tuples, `vector(x, y, z)`, `plane(normal, at)` |
| Axis, Frame, Offset Plane, Point between Points, Point in Frame | helpers for placing things | other way | NumPy, or `Axis` and `Plane` of build123d, which STEP import needs anyway |

**Curves**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/create/curves

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Line, Line by Direction, Spline by Control Points, Spline through Points, Spline by Tangents, Polyline, Polycurve from Curves, Arc, Arc by Tangent, Arc by Angle | curves in space | other way | fieldkit has no curves of its own; build123d has (`Line`, `Spline`, `Bezier`, `Polyline`, `ThreePointArc`, `TangentArc`, `CenterArc`), and `sweep` and `cad` take them |
| Fillet Curves, Fillet Polycurve Vertices, Bridge Curve, Trim Curve, Mirror Curve | changes to curves | other way | build123d: `fillet`, `FilletPolyline`, `BlendCurve`, `trim`, `mirror`; no trimming by a field |
| Point along Curve, Frame Along Curve, Polygon from Points, Profile from Curves, Merge Profiles | places along a curve, profiles from curves | other way | build123d: `position_at`, `location_at`, `make_face` |
| Arc Tangent to Curve, Line Normal to Curve, Conic by Points, Conic by Tangents, Extend Curve, Evaluate Curvature | special constructions and curvature of a curve | partly | needs own lines with build123d |
| Intersection Points | where a curve enters or leaves a body | missing |  |

**Color**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/create/color

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Color | a colour | yes | `.color((r, g, b))`, also as a field |

### Modeling

**Operations**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/modeling/operations

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Extrude Profile, Revolve Profile, Sweep Profile | solids from profiles | yes | `.extrude(h)`, `.revolve(offset)`, `sweep(path, profile, end=, twist=)` |
| Extruded Cut | cut a profile through everything | other way | `part - profile`: a flat profile has no end along z |
| Offset Body, Thicken Body, Shell | grow, wall around a surface, hollow out | yes | `.offset(d)`, `.shell(t, side="center")`, `.shell(t)`; all sizes can be fields |
| Shear | slant a body | other way | `.at(lambda p: fk.vector(p.x - k * p.z, p.y, p.z))` |
| Sweep along One Rail | move a section of a body along a curve, turned by a direction field | partly | `sweep` moves flat profiles; direction only fixed (`up=`) or by `twist` |
| Sweep along Two Rails, Conic Section Sweep, Conic Section Sweep by Tangent, Cubic Bezier Section Sweep | section whose width and shape follow two guide curves | missing |  |
| Bend along One Rail | bend a body along any curve | partly | `.bend(radius)` only follows a circle |
| Bend along Two Rails | the same with width and direction from two guide curves | missing |  |
| Twist, Array Body, Polar Array Body, Mirror Body | twist, repeat, mirror | yes | `.twist`, `.pattern`, `.polar`, `.mirror(axis, at, both=)`; mirror planes lie across an axis |

**Booleans**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/modeling/booleans

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Boolean Union, Boolean Subtract, Boolean Intersect | combine, with blends | yes | `\|`, `-`, `&`, or `.union(b, round= / chamfer= / smooth=)` |
| Clearance | cut away a body with some room around it | other way | `a - b.offset(gap)`; `a.clearance(b)` measures the room |
| Pipe Intersection | round bead where two surfaces cross | other way | `body(fk.sqrt(a.field**2 + b.field**2) - r)` |

**Remap**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/modeling/remap

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Remap Cylindrical Body, Remap Spherical Body | wrap a body around an axis or a point | other way | `.at(cylindrical(...))`, `.at(spherical(...))`, or `space=` of the lattices |
| Remap Scale Body | stretch in x, y and z | yes | `.scale((x, y, z))` |
| Swept Coordinate Space along One Rail | coordinates that follow a curve, to be used for anything | partly | `sweep` computes them but does not hand them out |
| Swept Coordinate Space along Two Rails | the same with two guide curves | missing |  |

**Evaluation**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/modeling/evaluation

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Mass Properties, Surface Area | volume, centre, inertia, area | yes | `.measure()`, with an error estimate |
| Volume Integral, Surface Integral, Curve Integral | sum a field over a body, surface or curve | partly | only with NumPy on own sample points |
| Distance to Curve from Axis, Distance Along Direction | distance measured in one direction | missing |  |
| Perpendicular Distance | distance to a mesh | other way | `mesh(...)` is that field; `faces(part, ...)` for some faces |
| Curvature, Gaussian Curvature | curvature of a surface as a field | partly | `gradient` applied twice gives mean curvature; no ready call, none for Gaussian curvature |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/modeling/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Reparameterize CAD Face | even out the coordinates on a CAD face | other way | done by `cells_on` itself; `count=`, `along=` |
| Stitch CAD Surface Bodies, Stitch Adjacent CAD Faces | sew faces into a body | partly | not here; build123d has `Wire.stitch` and `Face.sew_faces`. Lattices across several faces need no sewing |
| Merge CAD Bodies | solid with hollows inside | other way | `outer - inner` |
| Section Body | cross-section as a profile | other way | `.at(lambda p: fk.vector(p.x, p.y, z0))`; `.section()` gives area and picture, `.slices()` the contours |
| Set Bounding Box, Refine Bounding Box, Bounding Box Union | limits of a body | yes | `.bounded(lo, hi)`, `.box()`; found automatically |
| Smoothen Body | smooth a whole shape | partly | `.round_edges(r)`, `.fill_corners(r)`; no smoothing filter |
| Flip Mesh Normals, Remove Mesh Faces by Body, Triangulate Mesh, Mesh Face from Points, Project Points to Plane, Project Curve to Plane | small edits of meshes and points | other way | meshes and points are NumPy arrays |
| Collapse Vertices | merge near nodes of a strut network | partly | happens inside `voronoi` and `foam` only |
| Merge Graphs | join strut networks | other way | union of the bodies, or `beams` with joined arrays |
| Split Mesh, Filter Mesh List | separate pieces, drop small ones | yes | `.connected(keep=)`, `mesh.shells()`; `.connections(least=)` reports pieces and thin places |
| Filter Mesh by Flood Fill | select neighbouring faces up to a sharp edge | missing |  |
| Simplify Mesh by Threshold | fewer triangles within a tolerance | yes | `mesh.simplify(tolerance)` |
| Simplify Mesh by Amount | fewer triangles by a share | other way | only by tolerance |
| Quadrangulate Mesh, Refine Mesh | quad mesh from triangles; subdivision | missing |  |
| Closest Point, Equidistant Points on Curve | nearest point on a curve, even spacing | partly | for swept paths inside `sweep`; else build123d |
| Random Points on Mesh, Random Points in Body (Old), Random Points in Volume Mesh | scattered points | partly | used inside `voronoi` (`.seeds`), `openings`, `adaptive_surface`; no public call |
| Offset Voxel Grid | offset of a sampled body | other way | `.offset(d).redistance(h)` |
| Smoothen Voxel Grid | smooth a sampled body | partly | as for Smoothen Body |
| Ray Cast | where a ray meets the surface | missing | only in the browser viewer (`view.pick`) |
| Get CAD Bodies | bodies of an assembly | partly | `step` reads an assembly as one body; build123d can split it before `cad` |
| Get CAD Faces | faces of a part | yes | `(part, number)`, or build123d faces |
| Get CAD Bodies by Color, Get CAD Bodies by Name, Get CAD Faces by Color, Get CAD Faces by Name | find geometry by the names and colours given in CAD | missing | numbers or build123d selectors only |
| Evaluate Surface | point at u, v on a face | other way | build123d: `face.position_at(u, v)` |

### Lattices

**Lattice**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/lattice

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Rectangular Volume Lattice, Cylindrical Volume Lattice, Spherical Volume Lattice, Periodic Lattice | fill a volume with a repeating cell | yes | `strut_lattice(kind, cell, radius) & part`, `space=cylindrical(...)` or `spherical(...)`, or a cell map as `cell` |

**Unit cells**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/unit-cells

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Graph Unit Cell | library of strut cells | yes | `strut_lattice`: cubic, bcc, fcc, octet, octahedron, kelvin, rhombic, diamond, fluorite, isotruss, re-entrant, truncated cube and mixtures; `make_lattice` also makes plate foams and honeycombs |
| Walled TPMS Unit Cell, TPMS Unit Cell with Offset | minimal surfaces as walls or as filled halves | yes | `tpms(kind, cell, thickness= / density= / solid=)`, 8 kinds |
| Walled TPMS Unit Cell with Offset | wall that lies beside the middle surface | partly | with `solid=a` minus `solid=b` |
| Orient Unit Cell | turn the cell | other way | `.rotate`, `space=` |
| Custom Unit Cell | own cell from a body or a strut network | partly | own strut cells `(points, pairs)`; a body can be repeated with `.at`, but not inside a cell map by a ready call |
| Import Unit Cell Rule | read cells in nTop's own file format | not needed | format of the program |

**Cell maps**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/cell-maps

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Rectangular Cell Map, Cylindrical Cell Map, Spherical Cell Map | grids of cells, straight or round | yes | cell sizes, `cylindrical`, `spherical`, `CellMap(uvw, size)` |
| Cell Map from CAD Face, Cell Map between CAD Faces | cells that follow one face or fill the space between two | yes | `cells_on` (also across several faces), `cells_between` |
| Cell Map from Quad Mesh | cells that follow a mesh, such as a scan | missing |  |

**Conformal**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/conformal

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Lattice from Surface Mesh, Lattice from Volume Mesh | struts along the edges of a mesh | partly | `beams(points, edges, r)` with own arrays of edges; `wrap(body).lattice(...)` (beta) for layers of cells around a body |

**Stochastic**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/stochastic

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Voronoi Surface Lattice, Voronoi Volume Lattice | random struts on a surface or in a volume | yes | `voronoi(body, cell, radius, clip="surface" / "conforming" ..., seeds=)` |
| Branched Lattice | tree of struts between two sets of points | missing |  |
| Delaunay Lattice | struts along tetrahedra between points | partly | `beams` with edges from SciPy |
| Orthofoam Lattice | random struts with chosen length and direction | missing |  |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lattices/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Trim Cell Map, Trim Lattice | cut to a body | yes | `lattice & part`; `clip=` of `voronoi` |
| Warp Cell Map | change cell sizes along the map | partly | cell size as a field, or own coordinates in `CellMap` |
| Modify Lattice Thickness | thicker or thinner struts | other way | `radius` as a parameter or field |
| Extrude Lattice | ribs in one direction from a strut network | partly | `honeycomb` and `ribs` only |
| Extend Open Lattice Beams, Collapse Vertices by Angle | tidy a strut network | missing |  |
| Graph from Line Segments, Lattice from Graph | lattice from own struts | yes | `beams(nodes, pairs, radius)` |
| Graph from Mesh Faces, Lattice from Beams | network from a mesh or from a selection | other way | arrays into `beams` |
| Filter Beams by Length, Filter Beams by Angle, Filter Beams by Connectivity, Filter Beams by Containment, Filter Beams by Thickness, Filter Beams | choose struts by a rule | other way | `struts(lattice)` gives nodes, pairs and radii, `.pick(mask)` keeps the ones you choose |
| Warp Cell Map to Body | pull a grid of cells onto the surface of any body | missing | `morph` bends a lattice so that marks land on marks |
| Lattice Pore Size | largest balls that fit into the pores | missing | `.thickness()` measures walls, not openings |

### Fields

**Remap**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fields/remap

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Remap Field | read a field at other positions | yes | `at(value, position)` |
| Remap Cylindrical Field, Remap Spherical Field, Remap Scale Field | the same with set mappings | other way | `at(value, cylindrical(...)(pos))` |

**Periodic**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fields/periodic

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Gyroid Field, Diamond Field, Schwarz Field, Lidinoid Field, SplitP Field, Neovius Field | repeating waves | other way | `tpms(kind, cell, solid=0)` is a field already, in mm rather than from -1 to 1 |

**Noise**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fields/noise

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Simplex Noise 3D | smooth random field | other way | `noise(size, octaves, seed)` (Perlin noise) |
| Cellular Noise 3D | random field made of cells | missing |  |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fields/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Smoothen Field | smooth a field | partly | only for data: `field_from_points(..., smooth=)` |
| Evaluate Field, Evaluate Field Gradient | values and slopes at points | yes | `part(points)`, `gradient(value)`, `.normals(points)` |
| Angle Field | angle between surface and direction | other way | `fk.acos(fk.dot(...))` with the gradient |
| Field from Mesh Thickness | wall thickness as a field | partly | `.thickness()` gives smallest and typical values, no field |
| Field from Point Map, Import Scalar Point Map | field from values at points, from a CSV file | yes | `field_from_points(points, values)` or `("result.csv", "column")` |
| Import Vector Point Map, Point Map, Filter Points by Volume | tables of points | other way | NumPy arrays; vectors are accepted; `points[part(points) < 0]` |
| Radial Basis Field from Point Map | smooth interpolation with radial functions | partly | methods here: linear, average, nearest |
| Two Body Field | 0 at one body, 1 at the other | other way | `a.field / (a.field + b.field)`; `a.morph(b, t)` |

### Math

**Operations**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/operations

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Add, Subtract, Multiply, Divide, Pow, Square, Third Power, Fourth Power, Exp, Sqrt, Log, Mod, Min, Max, Abs | arithmetic | yes | operators and `fk`, NumPy or PyTorch functions |
| Third Root, Fourth Root, Nth Root, Average | roots, mean | other way | `power(a, 1/3)`; NumPy |

**Trigonometry**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/trigonometry

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Sin, Cos, Tan, Asin, Acos, Atan, Atan2 | trigonometry | yes | the same names |

**Vectors**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/vectors

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Vector Field from Components, Vector Field from Gradient, Dot Product, Cross Product | vectors and vector fields | yes | `vector`, `gradient`, `dot`, `cross` |
| 2D Vector Field, Angle between Vectors, Angle with Respect to Plane, Perpendicular Vector | small vector helpers | other way | formulas with `dot` and `cross` |

**Constants**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/constants

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| e, Pi, Phi, Gravity | constants | other way | `math.pi`, `math.e` and so on |

**Logic**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/logic

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| And, Or, Not, Less Than, Greater Than, Less Than or Equal to, Greater Than or Equal to | conditions | yes | `where(a < b, x, y)`, joined with `&`, `\|`, `~` |
| Xor, Equals, Not Equal | conditions | other way | written with the ones above; plain Python for numbers |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/math/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Clamp, Ramp, Mix | limits, transitions | yes | `clip`, `ramp`, `mix` |
| Evaluate Expression, Linear Map, Compare, Ceiling, Floor, Round | expressions, rounding to steps | other way | written as formulas: `fk.floor(x / s) * s` |
| Sequence from Bounds, Sequence, Random Sequence | lists of numbers | other way | NumPy |
| Nan Fill | replace missing values | not needed | fields here have a value everywhere |
| Transfer Function | curve through given pairs of values | partly | only as a sum of several `ramp` |

### Structures (stress and heat)

**Analysis**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/analysis

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Static Analysis | stress and deflection under load, linear | yes | `study(part, material).fix(...).load(...).solve()`, without a volume mesh |
| Modal Analysis | natural frequencies | missing |  |
| Buckling Analysis | load at which a part gives way sideways, linear | missing |  |
| Thermal Analysis | steady temperatures | yes | `heat(part, material).hold(...).load(...).solve()` |
| Homogenize Unit Cell | a lattice as if it were solid material | yes | `effective(lattice, cell, material)`: full stiffness; heat conduction only as a mean of the directions |
| Nonlinear Thermal Analysis, Transient Thermal Analysis | properties that change with temperature; heating over time | missing |  |

**Model**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/model

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Simulation Model, Solid Domain | parts and materials of a model | other way | `study(part, [(region, material), ...])` |
| Lattice Domain | lattice in a model | partly | computed as a solid with cells of the grid; no beam elements, so fine lattices are costly |
| Tie Constraint | join parts rigidly | other way | parts in one body are joined |
| Structural Contact, Thermal Bonded Contact | bonded or sliding joint with own stiffness or resistance | partly | perfect bond only |
| Cyclic Symmetry | compute one sector of a wheel | missing | only mirror planes, with `axes="n"` |
| Rigid Connector | load or support at a point away from the part | missing |  |
| Spring | spring between two points | partly | `.spring(where, stiffness)` holds against the ground only |

**Material attributes**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/material-attributes

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Isotropic Material, Isotropic Linear Elastic Property, Isotropic Thermal Property, Isotropic Thermal Expansion Property | material with the same values in all directions | yes | `Material(name, E, nu, density, strength, k, expansion)`; no dependence on temperature |
| Orthotropic Material, Orthotropic Linear Elastic Property, Orthotropic Stiffness Tensor, Anisotropic Material, Anisotropic Stiffness Tensor | material with directions, such as printed layers | partly | `Material(matrix=)` takes the 36 stiffness values; no call for E, G and nu by direction, one strength only |
| Orthotropic Thermal Property, Orthotropic Thermal Expansion Property, Anisotropic Thermal Property, Anisotropic Thermal Expansion Property | the same for heat | missing |  |
| Solid Attribute | material of solid elements | other way | material of the study |
| Beam Attribute, Shell Attribute, Point Attribute | thickness and material of beams, shells and points | missing | no such elements |

**Mesh**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/mesh

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Volume Mesh, FE CAD Solid Mesh, Volume Mesh, Robust Tetrahedral Mesh, Mesh Quality, Associate FE Mesh | tetrahedra, their quality, names of CAD faces | yes | `fea_mesh(h=, quadratic=)`; checked in full, faces named after the CAD part |
| FE Lattice Mesh, FE Surface Mesh, FE Shell Mesh from CAD, FE Point | beam, shell and point elements | missing |  |
| Delaunay Volume Mesh, Remesh Surface with Cyclic Symmetry, Boundary Layer Mesh | special meshes, thin layers for flow | missing |  |
| Remesh Surface, Parallel Remesh Surface | even triangles | other way | `part.mesh(h)` makes them from the field, also of an imported mesh |
| Mirror FE Mesh, Merge FE Meshes | combine meshes | other way | combine the bodies before meshing |

**Boundary conditions**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/boundary-conditions

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Force, Pressure, Bearing Force, Acceleration Load | loads | yes | `.load(where, force= / pressure= / bearing=True)`, `.gravity(g)` |
| Edge Force, Surface Force, Point Force, Point Moment | loads on edges, as fields, from a distance | other way | `.load` on a small region; `pressure=` can be a field; force and `moment=` together |
| Displacement Restraint | hold, or move by a set way | yes | `.fix(where, axes=, move=)` |
| Cylindrical Restraint | hold a bore radially, along or around | partly | `axes="n"` holds it radially |
| Point Restraint | hold through a point away from the part | missing |  |
| Rotational Force | forces of a rotation, also while it speeds up | partly | `.spin(rpm, axis)`, steady only |
| Surface Heat Flux | heat through a surface | other way | `.load(where, power)` as the total in W |
| Convection Boundary Load, Temperature Restraint, Heat Generation | cooling, set temperature, heat made inside | yes | `.cool`, `.hold`, `.source` (for the whole part) |
| Volumetric Heat Generation | heat made in a region | partly | whole part only |
| Radiation Boundary Load | heat lost by radiation | missing |  |
| Initial Temperature, Applied Temperature Load | stress from heating | other way | `.heat(rise)` with a number or a field |
| Velocity | speed at an opening | yes | `.inlet(where, speed= / flow=)` |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Region by Body, FE Boundary by Body, Virtual Region by Body, Virtual Boundary by Body | choose places with a body | yes | `where` is a body, a side, CAD faces or a function |
| FE Boundary by Flood Fill | choose neighbouring faces up to a sharp edge | missing |  |
| Transform Material | turn the directions of a material | missing |  |

**Exchange**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/structures/exchange

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Import FE Mesh | read a mesh of another program | missing |  |
| Export FE Mesh, Export Material, Export FE Model, Export Static Analysis | hand a case to another program | yes | `study.export("case.inp")` for CalculiX and Abaqus; meshes as .inp, .msh, .bdf, .vtu, .vol |
| Export Modal Analysis, Export Buckling Analysis, Export Thermal Analysis | the same for other kinds of analysis | missing |  |
| Import Static Structural Result, Import Modal Result, Import Buckling Result, Import Static Thermal Result, Import Time Dependent Structural Result, Import Time Dependent Thermal Result | results of other programs | partly | only as tables of points (CSV) |
| Import Superelement | stiffness of a neighbouring part | missing |  |
| Displacement Point Map, Von Mises Stress Point Map, Temperature Point Map, Heat Flux Point Map, Pressure Point Map, Velocity Point Map | results as values at points | other way | results are fields: `result.stress`, `.displacement`, `.temperature`, `.pressure`, `.velocity`, read anywhere |
| Density Point Map | density of a flowing gas | not needed | the flow here has constant density |
| Unit System | units for other programs | other way | fixed: mm, N, MPa |

### Fluids

**Analysis**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fluids/analysis

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Flow Analysis | pressure and speed of a flow, laminar to turbulent, with heat | partly | `flow(space, fluid).inlet(...).outlet(...).solve()`: same kind of method, on the CPU; no turbulence model and no heat |

**Model**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fluids/model

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Fluid Domain | space of the fluid | other way | the body given to `flow` |

**Material information**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fluids/material-information

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Air, Water, Isotropic Fluid Property | fluids | yes | `FLUIDS`, `Fluid(name, density, viscosity)` |
| Fluid Attribute | fluid of a region | other way | argument of `flow` |
| Isotropic Porous Medium Property | fill a region with resistance instead of modelling its pores | missing | `permeability` computes the value, but `flow` cannot use it |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fluids/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Flow Analysis Results on Boundary, Streamline | flow through openings, paths of particles | yes | `result.summary()`, `.streamlines()`, `.lines()` |
| Filter Cell Region | points of imported voxel results by region | not needed | only for that import |

**Exchange**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/fluids/exchange

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Import CFD Analysis Result | results of other flow programs | partly | CSV tables |
| Export CFD Analysis Result, Export FE Mesh to CFD, CFD Boundary on FE Mesh | hand flow cases and results on | missing |  |

### Optimization

**Optimization**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/optimization

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Topology Optimization, Single Body Topology Optimization | find a shape from loads | yes | `topology(space).fix(...).load(...).solve(volume=)` |

**Field optimization**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/field-optimization

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Field Optimization, Parametric FE Model | find the best sizes everywhere in a lattice or shell | partly | `grade`: one size, stiffness only |
| Parametric Voronoi Domain, Parametric Shell Domain | cell size of a foam, thickness of a shell as unknowns | missing |  |
| Parametric Lattice Domain | wall thickness of a lattice as unknown | yes | `grade(space, lattice, cell, sizes)` |
| Parametric Shell-Infill Domain | shell and infill together | partly | `grade(..., skin=)` with a fixed skin |
| Implicit Body from Field Optimization | the finished shape | yes | `.body` |

**Responses**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/responses

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Design Objective | what to improve | partly | always the work of the loads |
| Structural Compliance Response, Volume Fraction Response | softness, share of material | yes | the goal and `volume=` |
| Stress Response, Displacement Response, Natural Frequency Response, Center of Mass Response, Moment of Inertia Response, Reaction Force Response | other values to optimise or limit | missing |  |
| Mass Response | mass | partly | `grade(...).solve(mass=)`; `topology` by volume |
| Combine Design Responses | weigh several values | partly | only load cases: `.case(weight)` |

**Constraints**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/constraints

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Design Response Constraint | limit on any of these values | partly | volume or mass only |
| Passive Region Constraint, Planar Symmetry Constraint, Volume Fraction Constraint, Min Feature Size Constraint | regions to keep, symmetry, amount, least thickness | yes | `keep=`, `avoid=`, `symmetry="xy"`, `volume=`, `member=` |
| Overhang Constraint | shapes that print without supports; angle, direction, support regions and kept regions can be set | partly | `printed="+z", angle=`: 25 to 65 degrees, along an axis; material in `keep` is not changed by it |
| Extrusion Constraint | same cross-section along a curve | partly | `extrude="z"`, along an axis |
| Stress Constraint, Displacement Constraint, Natural Frequency Constraint | limits on strength, movement, vibration | missing |  |
| Max Feature Size Constraint, Pattern Repetition Constraint, Remap Constraint | no thick lumps, repeated pattern, mapped design | missing |  |
| Demold Constraint, 3-Axis Milling Constraint, 5-Axis Milling Constraint | shapes for moulds and milling | missing |  |

**Post processing**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/post-processing

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Implicit Body from Topology Optimization, Construct Optimized Body | smooth body from the densities | yes | `.body`; loaded faces stay exact |
| Optimized Density Thickness Modifier | size a lattice by density | other way | `ramp(result.density, ...)` |

**Exchange**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/optimization/exchange

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Import Topology Optimization Result | densities of another program | partly | as points or a grid of values |
| Export Topology Optimization History, Topology Optimization Density Point Map | course of the search, densities | yes | `.history`, `.density` |

### Parameter Optimization (beta)

**Optimization**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/parameter-optimization-beta/optimization

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Parameter Optimization | find the best values of parameters: grid, global or local search | partly | parameters have limits, `.set()` changes them, `.torch()` gives gradients; no ready search |

**Composition**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/parameter-optimization-beta/composition

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Constant Parameter, Independent Parameter | numbers with limits | yes | `param(name, value, min=, max=, unit=)` |
| Dependent Parameter | value computed by a learned model | partly | `from_torch` for small networks of one point |
| Parameter Objective, Parameter Constraint, Parameter Constraint Group, Parameter Group | goal and limits of a search | missing |  |

**Surrogates**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/parameter-optimization-beta/surrogates

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Import Neural Network | learned model in place of a simulation (ONNX) | partly | `from_torch`; ONNX is not read |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/parameter-optimization-beta/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Evaluate Parameter | value for given inputs | other way | plain Python |
| Design Parameters from Optimization, Tracked Parameters from Optimization, Extract Optimization History | read the course of a search | missing |  |

### Utilities

**Exchange**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/utilities/exchange

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Import Implicit Body, Export Implicit Body | exact shape as a file, for programs built on nTop Core | other way | `save` and `load` with the open 3MF implicit extension; nTop's `.implicit` files are not read |
| Import Part | parts of STEP, Parasolid and several CAD programs, with assemblies | partly | `step`: STEP only, an assembly becomes one body |
| Export Part | CAD part as STEP or Parasolid | partly | STEP with flat facets |
| Import Lattice Graph, Import Thick Lattice Graph, Export Lattice | strut networks as files | partly | 3MF beam lattice, or arrays; not LTCX |
| Import Mesh, Export Mesh, Export 3MF | triangle meshes | yes | reads STL, OBJ, 3MF; writes STL, 3MF; no PLY, no OBJ output |
| Import Voxel Grid, Export Voxel Grid | sampled bodies as files | partly | arrays only: `field_from_grid`, `part(points)`; no OpenVDB |
| Import Points, Export Point Map, Import Table, Export Table, Export Text | tables and text | other way | Python |
| Import Bitmap | picture as a field | partly | array of a picture into `field_from_grid` |

**Conversion**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/utilities/conversion

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| CAD Body from Quad Mesh | smooth CAD surfaces through a quad mesh | missing |  |
| Implicit Body from Mesh, Implicit Body from CAD Body, Implicit Body from Voxel Grid | body from other geometry | yes | `mesh`, `step`, `cad`, `field_from_grid`; CAD surfaces exactly with `engine="exact"` |
| Implicit Body from Surface | solid on one side of an open surface | partly | `faces(part, ...)` gives the distance without a sign |
| Implicit Body from Surface Boundary | the same, straight out from its border | missing |  |
| Mesh from CAD Body, Mesh from Implicit Body | triangle meshes | yes | `.mesh(h, sharp=)`, `.print_mesh()` |
| Mesh from Implicit by AT, Mesh from Implicit by DC | other ways of meshing | other way | one mesher; `.simplify(tolerance)` for fewer triangles |
| Multi-Region Mesh from Implicit | parts of different material with shared borders | missing |  |
| UV Field from Surface | coordinates on a CAD face as fields | other way | `cells_on(face).u`, `.v` |
| Voxel Grid from Mesh, Voxel Grid from Implicit Body, Mesh from Voxel Grid | samples and back | other way | `part(grid points)`, `field_from_grid` |
| Text from Scalar, Scalar from Text | numbers and text | other way | Python |
| Simplified Body Representation | plain envelope with the same mass, for assemblies | missing |  |

**General**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/utilities/general

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Concatenate Text, Split Text, Tab, Table from Columns, Extract Column as Text, Column from Text, Cartesian Product, Dictionary, Export JSON, JSON From Dictionary | text, tables, lists | other way | Python |
| Map from Lists, Evaluate Map | curve through given values | partly | NumPy for numbers; in a field only with `ramp` |

**System**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/utilities/system

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Await, Run Command, Get Environment Variable, Temporary Directory, Remove Temporary Directory | order of steps, other programs, files | other way | Python |

**Transforms**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/utilities/transforms

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Scale Object, Rotate Object, Translate Object | place | yes | `.scale`, `.rotate(deg, axis, about)`, `.move` |
| Transform Object, Rotation Transform, Translation Transform, Combine Transforms, Axis from Transform, Invert Transform | matrices | other way | `.at` with a matrix; NumPy |
| Orient Object | turn from one plane onto another | partly | by hand with `.rotate` and `.move` |
| Map Bitmap to Plane | picture on a plane, for embossing | partly | `field_from_grid` with one layer |

### Manufacturing

**Slicing**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/manufacturing/slicing

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Slice Body, Slice Body by Marching Squares, Slice Mesh, Simplify Slice Stack | layers with contours | yes | `.slices(layer, tolerance=)`, along z |
| Slice Graph, Offset Slice Stack, Trim Slice Stack, Merge Slice Stacks, Slice Stack Boolean Union, Slice Stack Boolean Subtract, Slice Stack Boolean Intersect | operations on layers | other way | the same operation on the body, then `.slices()` |
| Hatch, Hatch with Stripes, Hatch with Islands | paths of a laser inside the contours | missing |  |
| Split Slice Stack | separate open and closed contours | not needed | contours here are always closed |

**Exchange**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/manufacturing/exchange

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Export Slices to CLI, Slice Body to B&W Image Stack | layers as files | yes | `.save("part.cli")`, PNG masks; also SVG and 3MF slices |
| Export Slices to CLF, Export Slices to SLC, Export Slices to Point Data, Export CLI Points, Import Slice Stack | more open formats, reading layers | missing |  |
| Export Slices to SSL, Export Slices to Renishaw, Export Slices to EOS, Export Slices to Arcam ABF, Export Slices to CLS | formats of certain machines | not needed | metal and resin machines of single makers; plain CLI is written |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/manufacturing/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Manufacturing Support Volume | space that supports would need | missing |  |
| Bounding Box 2D Nesting | arrange parts on a plate | missing | slicers do this |
| Minimum Support Orientations | directions that need few supports | yes | `orient(part)` |

### Beta

**Create**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/create

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| If-Else | choose by a condition | yes | `where`, or `if` for numbers |
| JSON From Tuple | write JSON | other way | Python |

**Modeling**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/modeling

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Set Body Name | name of an object | yes | `.named(name)` |

**Conversion**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/conversion

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Convergent Body from Named Body | facets inside a commercial CAD format | not needed | commercial format |

**Simulation**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/simulation

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Static Analysis with Inertia Relief | stress in a part that is held nowhere | missing |  |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Mesh from Implicit Body 2, Surface Plot | mesh; picture of a field on a surface | yes | `.mesh()`, `.preview(field=, range=)` |
| CAD Body from Implicit Body | smooth CAD surfaces from any body | partly | STEP with flat facets |

**Manufacturing**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/manufacturing

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Manufacturing Support Beams | struts as supports | partly | `supports(part)` (beta): tree supports, solid or hollow; no straight bars, no choice of single points |
| Add Draft | slanted sides for moulds | partly | `.offset(-fk.z * k)` for a whole part; build123d has `draft` for CAD parts |

**Shell modeling**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/shell-modeling

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Meshes From Profiles, Align Mesh Normals, Boundary Nodes from Open Mesh, Boundary Polycurves from Open Mesh, Clean Mesh Faces, Merge and Weld Meshes, Intersect Meshes, Split Welded Mesh | open surface meshes, for shell elements | missing |  |

**Fluids**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/beta/fluids

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Aircraft Flow Analysis | air around a body, lift and drag | missing |  |

### Rib Design

**Create**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/rib-design/create

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| 2D Unit Cell | flat cells for ribs | partly | cells, triangles and hexagons in `ribs` and `honeycomb` |
| Graph by Planar Projection, Graph by Swept Projection | project a flat pattern onto a body | missing |  |
| Graph by Cylindrical Projection | pattern wrapped around an axis | partly | `space=cylindrical(...)` |
| Graph on CAD Face | pattern that follows a face | yes | `strut_lattice(kind, cells_on(face), r)` |
| Graph on Quad Mesh | pattern that follows a mesh | missing |  |
| Voronoi Surface Graph | Voronoi lines on a surface | yes | `voronoi(..., clip="surface").graph` |
| Ribs from Graph | ribs along any network | partly | `ribs` along its own patterns only |
| Relax Graph | even out the lengths | partly | `relax=` of `voronoi` acts on the cells |

**Modify**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/rib-design/modify

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Blend Intersections | round the corners between struts | partly | `node=` puts balls on joints; `.fill_corners(r)` rounds all |

### Additive Manufacturing

**Material reduction**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/additive-manufacturing/material-reduction

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Shell with Reinforcement | thicker wall near chosen faces | other way | `.shell(ramp(faces(part, 3), 0, 10, 4, 1.5))` |
| Perforate from CAD Face | holes through one face | other way | `part - openings(part, cell, within=body around the face)` |
| Infill Volume Lattice, Infill Gyroid | fill a part | other way | `part.shell(t) \| (gyroid(8, 1) & part)` |
| Merge Shell and Infill | join both with rounds | yes | `shell.union(core, round=r) & part` |

**Build preparation**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/additive-manufacturing/build-preparation

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Orient Body on Build Plane, Slice on Build Plane, Centered Plane from Box Floor, Corner Plane from Box Floor | place a part on the plate | other way | `.rotate`, `.box()`, `.move`, `.slices` |
| Offset and Checkerboard Slices | chequered laser paths | missing |  |
| Minimum Height Orientation | lowest position for a short print | missing | `orient` looks at supports only |

**Build volumes**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/additive-manufacturing/build-volumes

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| EOS M 270 Build Volume, EOS M 280 Build Volume, EOS M 290 Build Volume, EOS M 300-4 Build Volume, EOS M 400 Build Volume, EOS M 400-4 Build Volume, Renishaw AM 250 Build Volume, Renishaw AM 400 Build Volume, RenAM 500M Build Volume, RenAM 500Q Build Volume, RenAM 500S Build Volume | sizes of metal printers | not needed | boxes of single machines; `split(bed=(x, y, z))` takes any size |

### Architected Materials

**Latticing**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/architected-materials/latticing

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Infill Voronoi Lattice, Infill Lattice between Faces, Simple Conformal Lattice from Face, Simple Conformal Lattice between Faces, Surface Lattice from CAD Face | ready fillings | yes | `voronoi`, `cells_between`, `cells_on` |
| Infill Delaunay Lattice, Infill Tet Lattice, Tet Lattice from CAD Body | struts along tetrahedra | partly | `beams` with own edges; easier once tetrahedral meshes are finished |
| Voronoi Surface Lattice from CAD Face | Voronoi lines on one face | partly | on the whole surface with `clip="surface"`, then cut to a region |
| Infill Orthofoam Lattice, Conformal Branching Lattice | see Orthofoam and Branched | missing |  |

**Texturing**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/architected-materials/texturing

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Surface Roughness, Simplex Noise Deboss, Triangle Wave Texture | rough or wavy surface | other way | `.offset(field).bounded(lo, hi)` |
| Voronoi Emboss, Voronoi Deboss, Voronoi Bubbles | lines or dents in a random pattern | other way | `part \| voronoi(part, cell, r, clip="surface", inset=0)`, or `-`; `openings(depth=)` |
| Tessellate Body | copies in rows | yes | `.pattern` |
| Perforate Body | round holes in rows | other way | `part - cylinder(...).pattern(...)` |
| Cellular Noise Deboss | dents from cellular noise | missing |  |
| Subtractive Lattice Texture, Subtractive Lattice Texture Blended | grooves in the pattern of a lattice | other way | `part.subtract(strut_lattice(kind, cells, r), smooth=)` |
| Sphere Grid Deboss | dimples in rows on a face | partly | through the coordinates of `cells_on`; no ready call |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/architected-materials/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Remove Any Beams, Remove Floating Beams, Remove Open Beams | drop struts with free ends | other way | `voronoi(prune=)` and `foam(ends="closed")` for their own struts; others with `struts(...).pick` |
| Simple Remesh Body, Remesh CAD Face | new mesh with few settings | other way | `.mesh(h)`; `tol=` on import |

### Design Analysis

**Sample materials**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/sample-materials

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Al 6061-T6, Al-Si-10Mg, Ti-6Al-4V, Stainless Steel 316 | ready materials | yes | `MATERIALS`, which also holds PLA, PETG, ABS, PA12 and TPU |
| Al 7050-T7451, Al 7075-T6, Inconel 625, Inconel 718 | ready materials | missing | only as own `Material(...)` |

**Mesh generation**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/mesh-generation

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Volume Mesh from Implicit, FE Tetrahedral Mesh, FE Robust Tetrahedral Mesh | tetrahedra | yes | as above |
| FE Shell Mesh | shell elements | missing |  |

**Model assembly**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/model-assembly

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Solid Model, FE Solid Domain, FE Lattice Connector | put a model together | other way | one `study` for everything; solid and lattice are one body |

**Selection sets**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/selection-sets

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Boundary by CAD Face, FE Region by CAD Body | choose places by CAD geometry | yes | build123d faces, `(part, [3, 4])`, bodies |

**Restraints**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/restraints

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| FE Fixed Faces | hold faces | yes | `.fix((part, [0]))` |

**Fields**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/fields

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Stress Thickness Modifier, Temperature Thickness Modifier, Displacement Vector Modifier | results that size the next version | yes | `ramp(result.stress, ...)`, `ramp(warm.temperature, ...)`, `.warp(result.displacement)` |
| Advanced Stress Thickness Modifier | the same with more settings | other way | any formula |

**Export**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/design-analysis/export

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Export Static Analysis Result, Export Thermal Analysis Result | results as files | partly | as a data field in 3MF or a table of points; no result file for FEA viewers |
| Export Modal Analysis Result, Export Buckling Analysis Result, Export Time Dependent Thermal Analysis Result | the same for other analyses | missing |  |

### Lightweighting

**Surface**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lightweighting/surface

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Conformal Foam | irregular cells along a face | other way | `voronoi(wall, cell, r, clip="conforming", seeds=middle of the wall)` |
| Honeycomb Ribbing, Structural Ribbing | ribs along a face | other way | `honeycomb(cells_on(...), wall)`, `ribs(kind="triangles")` |
| Voronoi Structural Ribbing | ribs along Voronoi lines | yes | `ribs(body, cell, width, height, within=)` |

**Shelling**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lightweighting/shelling

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Shell and Gyroid, Shell and Voronoi Lattice | hollow and fill in one step | other way | `part.shell(t) \| (lattice & part)` |

**Utilities**, https://docs.ntop.com/Product-Documentation/ntop/block-documentation/blocks/lightweighting/utilities

| nTop block | What it is for | fieldkit | How, or what is missing |
|---|---|---|---|
| Weight Savings | saved share | other way | two calls of `.measure()` |
