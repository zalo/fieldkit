# File format

[Documentation](README.md)

fieldkit writes ordinary 3MF packages. They hold a mesh for every program, the design for those that can read it, and the CAD files it came from.

`save` writes a 3MF package:

| Part | Contents |
|---|---|
| `/3D/3dmodel.model` | an ordinary mesh per body. Any slicer or viewer can open it. Each object names its level set as the full-resolution alternative (production extension) |
| `/3D/fields.model` | the design: functions, imported meshes with one triangle set per CAD face, one level set per body, colours and attributes as volume data |
| `/3D/step/*.step` | the STEP files, unchanged, marked "must preserve" |

Everything uses published extensions (volumetric, implicit, production, triangle sets, beam lattice). A few metadata entries in the namespace `urn:fieldkit:2026` tie the parts together:

| Metadata | Meaning |
|---|---|
| `fk:field` | number of the level set in `fields.model` that a mesh was made from |
| `fk:mesh-sha256` | hash of vertices then triangles. If another program changed the mesh, `load` says so and uses the mesh |
| `fk:mesh-cell` | size of the cells the mesh was made with, which are fine enough for the walls. The next export starts there |
| `fk:fitting` | on a level set of the type `other`, which no slicer builds: it only shows how the design is used |
| `fk:pieces` | on a level set: how many separate pieces the body is meant to have, when it is not one |
| `fk:step`, `fk:step-sha256`, `fk:tolerance` | the STEP file an imported mesh came from, and the tolerance it was meshed with |
| `fk:bounds` | `tight`: the level set's box holds for good. `loose`: the design has parameters, so the box is only a hint |

A parameter is a constant with the tag `param min=.. max=.. unit=..`. Other programs see a plain number.

`save` options: `mesh=False` moves the level sets into the main model and leaves the mesh out (a few KB for a design without imported parts), `step=False`, `field=False`, `h=` for the cell size of the stored mesh. By default that mesh stays near 400,000 triangles, unless walls are too thin for that: a mesh with cells wider than the walls falls into hundreds of pieces. `part.print_mesh()` (JavaScript: `printMesh()`) therefore uses smaller cells until the number of separate pieces stays the same, and is what `save` stores and STL and STEP files get. `part.mesh(h).pieces()` counts them: more than expected means loose scraps or cells that are too large.

A design is easier to understand with the things around it. `fittings=` takes bodies that are only shown with it, such as the wheel on an arm:

```python
import fieldkit as fk

arm = (fk.box(120, 24, 8) - fk.cylinder(6, 20).move(48, 0, 0)).named("Arm")
wheel = fk.torus(40, 8).move(48, 0, 14).named("Wheel")
arm.save("arm.3mf", fittings=wheel)
print([b.name for b in fk.load("arm.3mf").fittings])
```

They come back as `Document.fittings`. The viewer draws them and has a button that hides them, but they do not count in size, weight and pieces, and slicers do not see them. They can depend on the parameters of the design.

Not every program keeps what it does not know. On a re-save, STEP files and functions can get lost; `load` then reports it and continues with what is there. Slicers without volumetric support show the stored mesh.

`fk.native.read` and `fk.native.write` give the whole package as plain dictionaries and arrays, for tools that need control over every element.

## What other programs see

| Program | What it uses |
|---|---|
| Slicers and viewers | the mesh in `3dmodel.model`, with names and units. Colours of the design are not in the mesh |
| Programs that read the 3MF volumetric and implicit extensions | the functions and level sets. Save with `mesh=False` for programs that only look for level sets in the main model |
| lib3mf | everything without errors; the tests check this |
| fieldkit, in Python or in a browser | the design with its parameters and STEP files |

## Extensions

| Prefix | Extension | Used for |
|---|---|---|
| `p`, `pa` | production, and its alternatives | the design in a part of its own, named as the full-resolution alternative of the mesh |
| `v` | volumetric | level sets, colours, properties, sampled fields as image stacks |
| `i` | implicit | functions: the nodes of the design graph |
| `t` | triangle sets | CAD faces of imported parts |
| `b` | beam lattice | lattices stored as beams |
| `fk` | `urn:fieldkit:2026` | the metadata listed above, all of it optional for others |

The main model asks for no extension as *required* when it has a mesh, so programs that know none of them still open the file.

## Versions

The metadata entry `fk:format` holds the version of the `fk` entries. This is version 1. Files without the entry count as version 1.

| File | What happens |
|---|---|
| older than the program | it opens, always |
| newer than the program | it opens with a note. A design that needs unknown nodes is replaced by the stored mesh, and a note says so for each body |
| changed by another program | if the mesh was changed, the changed mesh counts and not the design. If the STEP file or the design is gone, the rest is used. A note says which |

The version rises only when an older fieldkit could misread a file, not when something is added that it can ignore.
