# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com), and versions follow [semantic versioning](https://semver.org) as described in [docs/limits.md](docs/limits.md#versions).

## 0.1.0 (not yet released)

First public version.

* Bodies as fields: solids, booleans with rounds and chamfers, offsets, shells, warps, sweeps.
* Imported CAD through STEP files or build123d, with exact, meshed and sampled distances.
* Lattices: minimal surfaces, struts, honeycombs, Voronoi and adaptive surfaces, cells that follow one or several CAD faces, openings and ribs on any surface, fibres along free directions, spoked hinges and auxetic sheets.
* `make_lattice`: 27 lattices (minimal surfaces, struts, honeycombs, foams, noise), each as solid, inverse, thin wall and twin (`LATTICES` lists them).
* Zones of different density, wall or colour inside one lattice.
* Beta: `supports` grows organic tree supports under any body, solid or hollow with a thin wall, with a dense contact layer, spread feet, trunks sized by how far they give way, and a file with settings for PrusaSlicer (`supports(part).save`).
* Beta: `steer`: directions on any surface that turn around points you place, and nets of cells, struts or fibres along them.
* Studies: stress, heat, effective stiffness, air and liquid flow, topology optimisation, grading by load.
* Stress studies and topology optimisation on a graphics card, in Python with `pip install "fieldkit[gpu]"` and in the browser with `solveAsync`. Every result from the card is checked in double precision by the processor.
* Topology optimisation of long, thin members in a large space: from coarse to fine cells (`h=(5, 3)`), slowly from much material to little (`gradual`), and onwards from an earlier shape (`start`). `hollow` turns the members into tubes with drain holes and walls sized by stress.
* A load on a piece that no support holds is an error. Before, its result was left out without a word.
* Tetrahedral meshes for Netgen, Gmsh, CalculiX, Abaqus, Nastran and ParaView, checked for gaps and crossings, and export of complete load cases.
* Checks: thickness, loose pieces and thin necks, and what a filament printer cannot print without supports; foams that carry themselves while they grow.
* A table of which lattices print in filament without supports, and `LATTICES[kind].up`, the direction in which they do.
* Beta: from a person to a part. `anchors` sets sizes at points, `from_points` makes a body from a scan, `morph` changes a shape so that marks land on marks, `foot` measures a foot and fits a last to it, `photos` makes the scan from pictures, and `examples/custom_shoe.py` does all of it.
* `edges` runs struts along sharp edges. `Mesh.read`, `Mesh.repair` and `simplify(count=)`; meshes are read and saved as PLY and OBJ, too.
* Beta: `wrap` lays a net of four-sided cells around a whole body, such as a foot, a head or a grip, from CAD or a scan, and builds layers of struts on it.
* Large parts split into prints with matching seams.
* `thickness` finds thin walls in large parts, and `preview` draws them whole. Before, walls thinner than half a cell of the preview were passed over.
* `save(..., fittings=)`: bodies that are shown with a design without being part of it, such as the wheels around a frame. The viewer has a button for them.
* 3MF files that hold mesh, design and STEP files; export of STL, faceted STEP and slices.
* The same core in the browser, and a viewer that draws designs with WebGPU without meshing them.
