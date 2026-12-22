# fieldkit

fieldkit is a Python and JavaScript library for implicit modelling on CAD parts. You import a STEP file or describe a solid, then fill it with lattices, blend, thicken, cut or vary it with math functions, simulate it, and save it as an ordinary 3MF file. The file holds a mesh for every slicer and also the design itself with its parameters, so it stays editable. fieldkit needs no window: scripts and AI agents get numbers and pictures back. It is an early version (0.1), see [Limits](#limits).

**[Open the live viewer](https://zalo.github.io/fieldkit/design.html)** · [Documentation](docs/README.md) · [API reference](docs/api.md) · [Lattices without supports](docs/printing.md)

<p align="center"><a href="https://zalo.github.io/fieldkit/design.html?sample=bends"><img src="docs/images/turntable.webp" width="720" alt="A bent sheet metal bracket from a STEP file turns once. An orange lattice runs over five of its faces, around both bends and past the openings"></a></p>

## Install

```bash
pip install "fieldkit[cad] @ git+https://github.com/zalo/fieldkit"
```

Python 3.12 or newer. The C++ core is compiled during the installation, in one to two minutes. If no C++20 compiler is there, pip fetches one ([zig](https://ziglang.org)) for the build. Leave out `[cad]` if you do not need STEP files. `[cad,gpu]` adds the graphics card for large studies and optimisations.

| System | State |
|---|---|
| Linux, x86-64 | developed and used here, all tests |
| Linux on ARM, macOS, Windows | built and tested only by the [workflow on GitHub](https://github.com/zalo/fieldkit/actions/workflows/ci.yml). Nobody has reported using it there yet |

## Shaped by its loads

<table>
<tr>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=bike"><img src="docs/images/carved.webp" alt="A bicycle with a solid grey block between its wheels. The block is taken away from the front until only a slender frame is left, and comes back"></a></td>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=bike"><img src="docs/images/bike.webp" alt="The finished bicycle: a frame of thin members with triangular openings, coloured by stress from grey to orange, between dark wheels"></a></td>
</tr>
<tr>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=drone"><img src="docs/images/shaped.webp" alt="A grey block in the shape of a cross is taken away from one side until only the slender frame of a quadcopter is left, and comes back"></a></td>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=drone"><img src="docs/images/drone.webp" alt="The finished frame: four arms like bones around an open middle, coloured by stress"></a></td>
</tr>
</table>

**A bicycle frame from a block.** `fk.topology` got a solid block of 90 x 65 x 16 cm, the mounts for fork, cranks, seat post and rear axle, the room that wheels, chain, cranks, legs and rider need, and four loads. It kept 5.7 % of that space, then the members were turned into tubes with walls from 1.3 mm: 2.1 kg in printed aluminium. Under all four loads it bends less than a frame of round tubes of nearly the same weight, by 17 % when a rider stands on the pedal and by 37 % when pushed sideways. The highest stress is about 170 MPa in a few corners; the metal is listed with 230. The recipe is one file, [examples/bike.py](examples/bike.py), and takes 11 minutes with a graphics card. Wheels, fork, cranks, saddle and handlebars ([examples/bike_parts.py](examples/bike_parts.py)) only show how it is used; the viewer hides them with a button. It is calculated only: no fatigue, no joints, no brake mounts. Do not ride it.

**A quadcopter frame.** Given were the space it may fill, its mounts for motors, electronics and battery, and five loads: full thrust, two motors alone in two ways, and a knock against one motor from the front and from below. In flight nothing holds a frame, so the inertia of motors, battery and electronics balances every load. It kept the third of the space that carries all this best, 97 g in solid nylon. `printed="+z"` keeps overhangs small, and `angle=` sets how far a surface may lean; overhangs of up to 2 mm remain. The colour is the highest stress of the five loads. Nobody has printed or flown the frame. The program is `drone` in [examples/web_samples.py](examples/web_samples.py), and [Simulation](docs/simulation.md#shapes-found-by-the-solver) explains the method.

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
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=hand"><img src="docs/images/grip.webp" alt="A soft hand of grey foam with orange joints closes its fingers and opens them again"></a><br><b>A soft hand closes.</b> Its joints bend because the lattice is thinner there. The angles come from a study of each finger; strongly bent, they are estimates.</td>
<td width="50%"><a href="https://zalo.github.io/fieldkit/design.html?sample=exchanger"><img src="docs/images/section.webp" alt="A cutting plane moves through a heat exchanger and shows one wavy wall with orange channels on one side and blue ones on the other, each with its own two ports"></a><br><b>A section moves through a heat exchanger.</b> Orange and blue are two fluids that never meet: one gyroid wall between them, and each port opens to one side only.</td>
</tr>
<tr>
<td><a href="https://zalo.github.io/fieldkit/design.html?sample=bracket"><img src="docs/images/cells.webp" alt="A bracket from a STEP file, cut open. The cells of its gyroid filling shrink from 20 to 8 mm and grow again while the skin stays the same"></a><br><b>A parameter changes.</b> Gyroid in a STEP part, denser towards the mounting face, cells from 8 to 20 mm.</td>
<td><img src="docs/images/load.webp" alt="A bracket bends under load, shown enlarged, with colours from grey for low to red for high stress"><br><b>Stress and deflection.</b> <code>fk.study</code> computed them on the lattice itself. Here the movement is enlarged.</td>
</tr>
</table>

## Gallery

Each picture opens the sample in the viewer. All of them are made by [examples/web_samples.py](examples/web_samples.py). Nothing here has been printed yet; what the samples promise is computed.

### Wearables, prosthetics and orthotics

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=insole"><img src="docs/images/insole.webp" alt="A foam insole in orange and grey, orange under the heel and the ball of the foot"></a><br><b>Insole.</b> Readings of a pressure mat set the thickness of the gyroid walls: soft where the pressure peaks (orange), firm in the arch.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=pads"><img src="docs/images/pads.webp" alt="An insole of hexagonal pads with small holes, orange under the heel and the ball of the foot"></a><br><b>Insole of pads.</b> Every pad sinks on its own; its ribs are thinner where the foot presses hard (orange).</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=shoe"><img src="docs/images/shoe.webp" alt="An orange slip-on shoe made of a fine net of struts"></a><br><b>Lattice shoe.</b> One net of struts runs around the whole shoe, with up to three layers in the sole. For resin or powder.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=sole"><img src="docs/images/sole.webp" alt="A blue shoe sole of irregular struts, dense under the heel and the ball of the foot"></a><br><b>Sole with anchor points.</b> Voronoi cells are smaller around two anchor points, under heel and ball. A strut runs along the edges.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=fan"><img src="docs/images/fan.webp" alt="A shoe sole whose rows of struts fan out from an orange spot under the heel and one under the ball"></a><br><b>Sole steered by points.</b> Rows of struts fan out from one point under the heel and one under the ball, on the curved surface.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=socket"><img src="docs/images/socket.webp" alt="A socket for a lower leg with round openings in its grey shell and an orange net along the inside"></a><br><b>Prosthetic socket.</b> The openings follow the surface and close where the load is. Inside, upright struts carry a fine net against the skin.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=cover"><img src="docs/images/cover.webp" alt="A calf-shaped cover of rounded, irregular cells"></a><br><b>Prosthetic cover.</b> The whole wall is one smooth surface with open cells.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=brace"><img src="docs/images/brace.webp" alt="A tapering sleeve of diamond-shaped cells with a slit"></a><br><b>Forearm brace.</b> A contour lattice around an arm, with a slit to put it on.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=knee"><img src="docs/images/knee.webp" alt="A knee sleeve of triangular ribs with an orange spoked hinge at the side and a blue pattern in front"></a><br><b>Knee sleeve.</b> Spoked hinges at the sides, auxetic sheet in front, triangular ribs elsewhere.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=finger"><img src="docs/images/finger.webp" alt="A finger of three grey shells joined by orange spoked hinges and blue auxetic sheets"></a><br><b>Armoured finger.</b> Plates and the hinges between them, designed as one piece.</td>
</tr>
</table>

### Soft robots

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=hand"><img src="docs/images/hand.webp" alt="An open hand of grey foam with orange bands across the fingers and one across the palm"></a><br><b>Soft hand.</b> Zones set the density of one lattice: soft joints (orange), firm bones and back. A slider pulls the lines in the fingers and closes the hand.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=fibres"><img src="docs/images/fibres.webp" alt="A block of thin orange walls that curve around a line in its top"></a><br><b>Curved fibres.</b> Thin walls along free directions, stiff along the arcs and soft across.</td>
</tr>
</table>

### Drones, bicycles and light parts

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=drone"><img src="docs/images/drone.webp" alt="A quadcopter frame with four arms like bones, coloured by stress"></a><br><b>Drone frame.</b> A frame for 5 inch propellers that the solver found from five flight and crash loads: 97 g in nylon.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=wing"><img src="docs/images/wing.webp" alt="A piece of a wing with a window in its skin: orange triangular ribs inside and two blue sleeves for spars"></a><br><b>Model wing.</b> A skin one line thick on triangular ribs that follow it. A thumb dents it a third as far as a plain skin of the same weight.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=bracket"><img src="docs/images/bracket.webp" alt="A bracket cut open along its front: a wavy gyroid fills it around the bore"></a><br><b>Lightweight bracket.</b> A STEP part with a skin and a gyroid core that is denser towards the mounting face.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=bends"><img src="docs/images/bends.webp" alt="A bent sheet metal bracket covered by an orange lattice"></a><br><b>Stiffened sheet metal.</b> One lattice over five faces, both bends and around the openings.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=bike"><img src="docs/images/bike.webp" alt="A racing bicycle whose frame consists of slender hollow members, coloured by stress; wheels, saddle and handlebars are dark"></a><br><b>Bicycle frame.</b> 2.1 kg of hollow members, found by the solver in a solid block of 90 x 65 x 16 cm from four loads of a rider. Calculated only; do not ride it.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=saddle"><img src="docs/images/saddle.webp" alt="A bicycle saddle whose padding is an open grey lattice that follows its curved top, orange under the sit bones"></a><br><b>Bicycle saddle.</b> Cells between top and base, in rows that follow the shape and lead around the opening. Thin struts under the sit bones let the padding sink more than twice as far there as firm ones would. Calculated only.</td>
</tr>
</table>

### Vibration and sound

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=damper"><img src="docs/images/damper.webp" alt="Two round plates with four pierced orange balls between them, blue walls inside the balls"></a><br><b>Camera mount.</b> Four soft balls with a computed stiffness keep vibration away from a small camera.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=silencer"><img src="docs/images/silencer.webp" alt="A silencer with part of its case removed: orange diamond-shaped chambers around a pipe, one hole in each"></a><br><b>Fan silencer.</b> Forty-eight chambers around the pipe, each with a hole tuned to the whistle of the fan.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=foot"><img src="docs/images/foot.webp" alt="A round foot: between two grey plates a cylinder of steep grey struts and a few level orange ones"></a><br><b>Machine foot.</b> A foam that prints without supports by the geometry check, closed by a net of struts on its round side.</td>
</tr>
</table>

### Surfaces, channels and scans

<table>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=exchanger"><img src="docs/images/exchanger.webp" alt="A rounded box with four ports, cut open. A wavy wall fills it, orange on one side and blue on the other"></a><br><b>Heat exchanger.</b> Two fluids on the two sides of one gyroid wall. Plates at the ports close the channels of the other fluid.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=mouse"><img src="docs/images/mouse.webp" alt="A computer mouse whose top is an orange lattice that follows its curved surface"></a><br><b>Mouse.</b> The top face of a STEP part becomes an open lattice, two layers deep.</td>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=trees"><img src="docs/images/trees.webp" alt="A grey figure of an armadillo with raised arms, held by smooth orange trees that branch below its arms, shell and tail"></a><br><b>Organic tree supports.</b> Round branches run around the figure, merge and widen towards the plate. Hollow, with a wall you can set. Beta.</td>
</tr>
<tr>
<td width="33%" valign="top"><a href="https://zalo.github.io/fieldkit/design.html?sample=armadillo"><img src="docs/images/armadillo.webp" alt="A standing armadillo figure made of thin struts"></a><br><b>Stochastic lattice.</b> Struts and a surface net in a scanned figure.</td>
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
| Simulation | linear stress, heat, stiffness of a lattice cell, air and liquid flow through a part, topology optimisation with solid or hollow members. Uses a graphics card if there is one | [Simulation](docs/simulation.md) |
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
* The soft hand is laid out after Miske, Emery and Lipton, "Viscous Thread Printing (VTP) for Rapid Production of Custom Soft Robotic Bodies", RoboSoft 2025, [paper](https://transformativerobotlab.com/assets/pdf/VTP_robosoft_2025.pdf): zones of different density for joints, bones and back. The code is written anew.
* Stochastic lattices follow [StochasticLatticeGen](https://github.com/zalo/StochasticLatticeGen).
* "Spherene" is a trademark of Spherene AG for adaptive minimal surfaces, on which it also holds patents, among them [US 12,427,722 B2](https://patents.google.com/patent/US12427722B2/en). The patent describes a construction from the edges of Voronoi cells; `fk.adaptive_surface` packs soft balls and relaxes the surface around them. Whether a product touches the patent is a question for a patent attorney. This project is not connected to the company.
* The armadillo is a scan from the [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/), for research use.
* [build123d](https://github.com/gumyr/build123d) and Open CASCADE read CAD files, [three.js](https://threejs.org) draws the viewer's scene, and [libdeflate](https://github.com/ebiggers/libdeflate) packs files. [THIRD_PARTY.md](THIRD_PARTY.md) has the licences.

## Licence

[MIT](LICENSE)
