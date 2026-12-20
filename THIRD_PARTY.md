# Work of others

The [MIT licence](LICENSE) covers fieldkit. These parts and sources have terms of their own.

## In this repository

| What | Where | Terms |
|---|---|---|
| [libdeflate](https://github.com/ebiggers/libdeflate), a subset with one marked change | `native/fk/libdeflate/` | MIT, see `COPYING` there |
| Armadillo, a reduced mesh of the scan by the Stanford University Computer Graphics Laboratory, [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/) | `examples/assets/armadillo.obj`, and pictures and sample files made from it | free for research and for passing on, with credit. **Not for commercial use** without permission from Stanford. Not covered by the MIT licence |

The CAD parts in `examples/step/` and `research/bench/parts/` were made for this project and are covered by the MIT licence.

## Installed with it or loaded by the viewer

| What | Terms |
|---|---|
| NumPy, SciPy | BSD-3-Clause |
| Pillow | MIT-CMU |
| build123d (optional), which brings OpenCascade | Apache-2.0; OpenCascade is LGPL-2.1 with an exception |
| PyTorch (optional) | BSD-3-Clause |
| zig (only while installing, where no C++ compiler is found) | MIT |
| three.js (viewer) | MIT |

The study in `research/` also uses three-mesh-bvh (MIT), jxl-oxide-wasm (MIT or Apache-2.0), libjxl (BSD-3-Clause), OpenVDB (Apache-2.0) and Draco (Apache-2.0), none of which is included.

## Methods

* Curved fibres and their phases: T. Tricard, V. Tavernier, C. Zanni, J. Martínez, P.-A. Hugron, F. Neyret, S. Lefebvre, *Freely orientable microstructures for designing deformable 3D prints*, ACM Transactions on Graphics 39(6), 2020, [doi:10.1145/3414685.3417790](https://doi.org/10.1145/3414685.3417790). Written from the paper, without its code.
* Voronoi lattices bounded by a scan: after the pictures of [StochasticLatticeGen](https://github.com/zalo/StochasticLatticeGen) (MIT). Own implementation.
* Adaptive minimal surfaces: "Spherene" is a trademark of Spherene AG, which holds patents on its way of making such surfaces, among them [US 12,427,722 B2](https://patents.google.com/patent/US12427722B2/en). `fk.adaptive_surface` uses another construction and is not connected with that company. Nobody has checked for this project whether products made with it would touch those patents; ask a patent lawyer before you sell any.

Other methods are cited where the code uses them.
