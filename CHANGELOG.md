# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com), and versions follow [semantic versioning](https://semver.org) as described in [docs/limits.md](docs/limits.md#versions).

## 0.1.0 (not yet released)

First public version.

* Bodies as fields: solids, booleans with rounds and chamfers, offsets, shells, warps, sweeps.
* Imported CAD through STEP files or build123d, with exact, meshed and sampled distances.
* Lattices: minimal surfaces, struts, honeycombs, Voronoi and adaptive surfaces, cells that follow one or several CAD faces, openings and ribs on any surface, fibres along free directions, spoked hinges and auxetic sheets.
* Zones of different density, wall or colour inside one lattice.
* Studies: stress, heat, effective stiffness, air and liquid flow, topology optimisation, grading by load.
* Tetrahedral meshes for Netgen, Gmsh, CalculiX, Abaqus, Nastran and ParaView, checked for gaps and crossings, and export of complete load cases.
* Checks: thickness, loose pieces and thin necks, and what a filament printer cannot print without supports; foams that carry themselves while they grow.
* Large parts split into prints with matching seams.
* 3MF files that hold mesh, design and STEP files; export of STL, faceted STEP and slices.
* The same core in the browser, and a viewer that draws designs with WebGPU without meshing them.
