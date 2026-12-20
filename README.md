# fieldkit

fieldkit is a Python and JavaScript library for implicit modelling on CAD parts. You import a STEP file or describe a solid, then fill it with lattices, blend, thicken, cut or vary it with math functions, simulate it, and save it as an ordinary 3MF file. The file holds a mesh for every slicer and also the design itself with its parameters, so it stays editable. fieldkit needs no window: scripts and AI agents get numbers and pictures back. It is an early version (0.1), see [Limits](#limits).

**[Open the live viewer](https://zalo.github.io/fieldkit/design.html)** · [Documentation](docs/README.md) · [API reference](docs/api.md) · [Lattices without supports](docs/printing.md)

<p align="center"><a href="https://zalo.github.io/fieldkit/design.html?sample=bends"><img src="docs/images/turntable.webp" width="720" alt="A bent sheet metal bracket from a STEP file turns once. An orange lattice runs over five of its faces, around both bends and past the openings"></a></p>

## Install

```bash
pip install "fieldkit[cad] @ git+https://github.com/zalo/fieldkit"
```

Python 3.12 or newer. The C++ core is compiled during the installation, in one to two minutes. If no C++20 compiler is there, pip fetches one ([zig](https://ziglang.org)) for the build. Leave out `[cad]` if you do not need STEP files.

| System | State |
|---|---|
| Linux, x86-64 | developed and used here, all tests |
| Linux on ARM, macOS, Windows | built and tested only by the [workflow on GitHub](https://github.com/zalo/fieldkit/actions/workflows/ci.yml). Nobody has reported using it there yet |

## Shaped by its loads

<table>
<tr>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=optimised"><img src="docs/images/shaped.webp" alt="A grey block with four screw holes and an eye is taken away from one side until only a bracket of three curved legs is left, and comes back"></a></td>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=optimised"><img src="docs/images/optimised.webp" alt="The finished bracket: legs run from four screws to an eye, coloured by stress, highest around the screws"></a></td>
</tr>
</table>

`fk.topology` got a block, four screws, an eye, and three loads on it: 3,000 N upwards, 2,000 N forwards, 800 N sideways. It kept the 12 % of the block that carries them best. `printed="+z"` keeps overhangs small, and `angle=` sets how far a surface may lean; small overhangs of up to 2 mm remain around the eye. That is the geometry; the bracket has not been printed. The colour is the highest stress of the three loads. Its peak still changes by about 25 to 35 % with the cell size, so there is no safety factor here. The program is `optimised` in [examples/web_samples.py](examples/web_samples.py), and [Simulation](docs/simulation.md#shapes-found-by-the-solver) explains the method.

## A first part

```python
import fieldkit as fk

wall = fk.param("wall", 1.2, min=.6, max=3, unit="mm")
cell = fk.param("cell", 9, min=5, max=16, unit="mm")
case = fk.box(60, 40, 20, round=4)
part = case.shell(wall) | (fk.gyroid(cell, .8) & case)
part = part.subtract(fk.cylinder(5, 30), round=1).named("Cooler")

print(part.measure())                     # volume, area, centroid, inertia, box
part.preview("cooler.png", cut="y")       # a picture, cut open
part.save("cooler.3mf")                   # open it in a slicer, or in the viewer
```

<p align="center"><img src="docs/images/cooler.webp" width="600" alt="A rounded box cut open. A thin skin holds a wavy gyroid wall, and a round hole goes through the middle"></p>

Drop `cooler.3mf` on the [viewer](https://zalo.github.io/fieldkit/design.html), or change it from a shell: `fieldkit convert cooler.3mf cooler.stl wall=2`.

## In motion

These pictures are drawn from the design itself on the GPU, as in the viewer. No mesh is computed when a parameter changes.

<table>
<tr>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=bracket"><img src="docs/images/cells.webp" alt="A bracket from a STEP file, cut open. The cells of its gyroid filling shrink from 20 to 8 mm and grow again while the skin stays the same"></a><br><b>A parameter changes.</b> Gyroid in a STEP part, denser towards the mounting face, cells from 8 to 20 mm.</td>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=exchanger"><img src="docs/images/section.webp" alt="A cutting plane moves through a heat exchanger and shows one wavy wall with orange channels on one side and blue ones on the other, each with its own two ports"></a><br><b>A section moves through a heat exchanger.</b> Orange and blue are two fluids that never meet: one gyroid wall between them, and each port opens to one side only.</td>
</tr>
<tr>
<td><img src="docs/images/seam.webp" alt="A pod with a pierced gyroid wall comes apart in the middle and closes again. The blue half has a tongue along the seam, the orange half a groove"><br><b>One part, two prints.</b> <code>fk.split</code> makes the seam solid, with a tongue and a groove, and the lattice runs on across it.</td>
<td><a href="https://zalo.github.io/fieldkit/design.html?sample=loaded"><img src="docs/images/load.webp" alt="A bracket bends under load, shown enlarged, with colours from blue for low to red for high stress"></a><br><b>Stress and deflection.</b> <code>fk.study</code> computed them on the lattice itself. Here the movement is enlarged.</td>
</tr>
</table>

## Gallery

Each picture opens the sample in the viewer. All of them are made by [examples/web_samples.py](examples/web_samples.py).

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=contour"><img src="docs/images/contour.webp" alt="Two blocks with the same wavy top. On the left a straight blue grid is cut off by the surface, on the right orange rows follow it"></a><br><b>Contour lattice.</b> The same lattice twice: a straight grid (blue), and rows that follow the CAD face (orange).</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=mouse"><img src="docs/images/mouse.webp" alt="A computer mouse whose top is an orange lattice that follows its curved surface"></a><br><b>Mouse.</b> The top face of a STEP part becomes an open lattice, two layers deep.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=bends"><img src="docs/images/bends.webp" alt="A bent sheet metal bracket covered by an orange lattice"></a><br><b>Bent sheet metal.</b> One lattice over five faces, both bends and around the openings.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=plate"><img src="docs/images/plate.webp" alt="A plate with a hole. Its gyroid walls are thicker and coloured yellow beside the hole, where the stress is high"></a><br><b>Sized by stress.</b> Walls follow the stress given at 6,000 points, as from another program.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=pad"><img src="docs/images/pad.webp" alt="An oval pad of struts, thick and yellow in the middle, thin and dark at the edge"></a><br><b>Graded cushion.</b> Struts follow a stiffness map, coloured by radius.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=duct"><img src="docs/images/duct.webp" alt="A curved duct cut open. A wavy wall fills the space between inner and outer skin"></a><br><b>Conformal duct.</b> The gyroid follows both walls, and its cells shrink where the duct narrows.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=bracket"><img src="docs/images/bracket.webp" alt="A bracket cut open along its front: a wavy gyroid fills it around the bore"></a><br><b>Lightweight bracket.</b> A STEP part with a skin and a gyroid core that is denser towards the mounting face.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=exchanger"><img src="docs/images/exchanger.webp" alt="A rounded box with four ports, cut open. A wavy wall fills it, orange on one side and blue on the other"></a><br><b>Heat exchanger.</b> Two fluids on the two sides of one gyroid wall. Plates at the ports close the channels of the other fluid.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=arm"><img src="docs/images/arm.webp" alt="A holder with a wall plate and an eye, filled with a smooth surface and coloured by stress"></a><br><b>Holder for 1,500 N.</b> A smooth cellular filling with cells and walls set by the computed stress.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=ball"><img src="docs/images/ball.webp" alt="A ball of one smooth surface, orange on one side and blue on the other"></a><br><b>Adaptive surface.</b> It divides the ball into two spaces: cells of 6 mm outside, 15 mm in the middle.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=fibres"><img src="docs/images/fibres.webp" alt="A block of thin orange walls that curve around a line in its top"></a><br><b>Curved fibres.</b> Thin walls along free directions, stiff along the arcs and soft across.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=foam"><img src="docs/images/foam.webp" alt="A ball of irregular struts on a round base"></a><br><b>Voronoi ball.</b> Random foam, blended into a solid base.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=foot"><img src="docs/images/foot.webp" alt="A round foot: between two dark plates, a foam of steep grey struts and a few level orange ones"></a><br><b>Machine foot.</b> Every strut stands within 45 degrees of upright (grey) or is a level bridge (orange). It needs no supports by the geometry check; it has not been printed.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=armadillo"><img src="docs/images/armadillo.webp" alt="A standing armadillo figure made of thin struts"></a><br><b>Stochastic lattice.</b> Struts and a surface net in a scanned figure.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=brace"><img src="docs/images/brace.webp" alt="A tapering sleeve of diamond-shaped cells with a slit"></a><br><b>Forearm brace.</b> A contour lattice around an arm, with a slit to put it on.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=socket"><img src="docs/images/socket.webp" alt="A socket for a lower leg with round openings that shrink towards rim and base"></a><br><b>Prosthetic socket.</b> Openings follow the surface and close where the load is.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=cushion"><img src="docs/images/cushion.webp" alt="A socket cut open: an orange net lines the inside of the grey shell"></a><br><b>Cushioned socket.</b> Upright struts between a fine net on the skin side and the shell.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=cover"><img src="docs/images/cover.webp" alt="A calf-shaped cover of rounded, irregular cells"></a><br><b>Prosthetic cover.</b> The whole wall is a smooth surface with open cells.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=struts"><img src="docs/images/struts.webp" alt="A calf-shaped cover of thin struts, orange on the inside"></a><br><b>Cover, upright struts.</b> The same shape as a stochastic lattice.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=knee"><img src="docs/images/knee.webp" alt="A knee sleeve of triangular ribs with an orange spoked hinge at the side and a blue pattern in front"></a><br><b>Knee sleeve.</b> Spoked hinges at the sides, auxetic sheet in front, triangular ribs elsewhere.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=finger"><img src="docs/images/finger.webp" alt="A finger of three grey shells joined by orange spoked hinges and blue auxetic sheets"></a><br><b>Armoured finger.</b> Plates and the hinges between them, designed as one piece.</td>
</tr>
</table>

## What it does

| Subject | Contents | Guide |
|---|---|---|
| Bodies | solids, booleans, rounded and smooth blends, offset, shell, taper, twist, arrays, sweeps along curves, own math functions | [Modelling](docs/modelling.md) |
| CAD | STEP and build123d with names for faces, exact distances to CAD surfaces, scans and meshes | [Modelling](docs/modelling.md#imported-cad) |
| Lattices | gyroid and other minimal surfaces, struts, honeycomb, Voronoi and stochastic lattices, cells that follow CAD faces, sizes that follow any field | [Lattices](docs/lattices.md) |
| Skins | openings and ribs on a surface, fibres in free directions, flexures, auxetic sheets | [Lattices](docs/lattices.md#soft-directed-and-folding-structures) |
| Data | walls and sizes from measured or simulated points and grids | [Modelling](docs/modelling.md#fields-from-data) |
| Simulation | linear stress, heat, stiffness of a lattice cell, air and liquid flow through a part, topology optimisation | [Simulation](docs/simulation.md) |
| FEA meshes | `fea_mesh` fills a part with tetrahedra: closed, manifold, no crossing triangles, checked every time. For Netgen, Gmsh, CalculiX, Abaqus, Nastran and ParaView; `study.export` also writes supports, loads and material | [Meshes for other FEA programs](docs/simulation.md#meshes-for-other-fea-programs) |
| Checks | volume with error estimate, thickness, clearance, sections; `connections` finds loose pieces and says where a part would come apart because it is too thin | [Modelling](docs/modelling.md#checking-a-part-without-a-screen) |
| Printability | `fk.printable` finds what would hang in the air, `fk.orient` the best direction, and `fk.foam` makes an irregular foam that carries itself while it grows. All of this is geometry, nothing was printed | [Rules for lattices without supports](docs/printing.md) |
| Output | 3MF with design and parameters, STL, faceted STEP, slices as 3MF, CLI, SVG or PNG masks | [Making parts](docs/making.md) |
| Browser | the same core in WebAssembly, drawing on the GPU with WebGPU | [JavaScript](docs/javascript.md) |

Simulation results were compared with textbook solutions and published measurements; [Simulation](docs/simulation.md) lists the differences. Times are in [Performance](docs/performance.md).

## JavaScript

```js
import * as fk from 'https://zalo.github.io/fieldkit/js/index.js'
await fk.init()

const file = fk.load(bytes)                       // Uint8Array or ArrayBuffer of a .3mf file
file.set({ wall: 2 })
const { verts, tris } = file.bodies[0].mesh({ h: .5 })
const saved = file.save()                         // the same file with the new wall
```

This works in browsers and, from a local copy of `js/`, in Node.js. The core is a WebAssembly file of 1.4 MB, and there are no other dependencies. See [JavaScript and the viewer](docs/javascript.md).

## Limits

* No part made with fieldkit has been printed and load-tested by its authors, and the rules for printing without supports are checked on the geometry only. Print a small piece first, and check strength yourself before anything depends on it.
* Studies are linear: no buckling, contact that opens and slides, fatigue or large deflections. [What nTop has and fieldkit lacks](docs/ntop.md) is a page of its own.
* STEP export is faceted. Curved faces do not come back as true surfaces.
* The prosthetic and orthotic samples are demonstrations. They are not medical devices, and nobody has tested them on a person.
* Before version 1.0, names may change between minor versions. Files stay readable: [Versions](docs/limits.md#versions).

[Limits](docs/limits.md) has the whole list.

## Help and development

Questions and faults: [issues](https://github.com/zalo/fieldkit/issues). How to build and test: [CONTRIBUTING.md](CONTRIBUTING.md). What changed: [CHANGELOG.md](CHANGELOG.md). The study of SDF formats that fieldkit began with is in [research/](research/README.md).

## Credits

* Lattices of fibres in free directions follow T. Tricard, V. Tavernier, C. Zanni, J. Martínez, P.-A. Hugron, F. Neyret, S. Lefebvre, "Freely orientable microstructures for designing deformable 3D prints", ACM Transactions on Graphics 39(6), 2020, [doi.org/10.1145/3414685.3417790](https://doi.org/10.1145/3414685.3417790). The code is written anew.
* Stochastic lattices follow [StochasticLatticeGen](https://github.com/zalo/StochasticLatticeGen).
* "Spherene" is a trademark of Spherene AG for adaptive minimal surfaces, on which it also holds patents, among them [US 12,427,722 B2](https://patents.google.com/patent/US12427722B2/en). The patent describes a construction from the edges of Voronoi cells; `fk.adaptive_surface` packs soft balls and relaxes the surface around them. Whether a product touches the patent is a question for a patent attorney. This project is not connected to the company.
* The armadillo is a scan from the [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/), for research use.
* [build123d](https://github.com/gumyr/build123d) and Open CASCADE read CAD files, [three.js](https://threejs.org) draws the viewer's scene, and [libdeflate](https://github.com/ebiggers/libdeflate) packs files. [THIRD_PARTY.md](THIRD_PARTY.md) has the licences.

## Licence

[MIT](LICENSE)
