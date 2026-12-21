# Performance

[Documentation](README.md)

## Speed

Measured on a Ryzen 9 9950X (32 threads) and, for the browser, one thread of the same machine.

| Step | Python, ms | Browser core, ms |
|---|---:|---:|
| Import a STEP part (`machined_bracket`), first time, then from the cache | 620, then 1.2 | |
| Build its bricks, once | 730 | |
| Rounded box with shell and gyroid: change the wall and mesh, 100 cells | 26 | 356 |
| the same, 200 cells | 93 | 1,345 |
| Imported part with shell and gyroid, engine `mesh`: 100 cells | 41 | 637 |
| the same, 200 cells | 66 | 1,338 |
| engine `bricks`: 100 cells, 200 cells | 26, 47 | |
| engine `exact`: 100 cells, 200 cells | 58, 109 | |
| Open the imported design (4.8 MB with mesh and STEP) | 27 | 102 |
| Save it, mesh already made | 16 | 186 |
| Measure it at 200 cells, with error estimate | 75 | |
| Preview, four views | 700 | |
| Cell map on a plane, on a freeform face, on a long closed duct | 8, 47, 260 | |
| Field from 6,000 points, from 100,000 points | 25, 230 | |
| Stress in a solid beam, 22 thousand cells | 160 | 1,020 |
| Stress in a gyroid beam, 260 thousand cells | 3,740 | |
| Stiffness of a lattice | 488 | 793 |
| Topology optimisation, 60 thousand cells; printable without supports | 5,300; 8,000 | |
| Gyroid sized by load in a 100 x 20 x 30 mm beam | 3,200 | |
| Adaptive surface in a 40 mm cube, cells of 10 mm; of 5 to 13 mm | 262; 1,530 | |
| 110 openings on a sphere | 368 | |
| Triangular ribs through the wall of a head, 280 mm | 1,400 | |
| Cell map across five faces of a bracket | 1,000 | |
| Air through a gyroid panel, 170 thousand points, steady; swinging | 3,000; 17,000 | |
| Split a lattice shell in two and check the fit | 3,000 | |

With a graphics card (RTX 4090) next to the same processor:

| Step | Processor, s | Card, s |
|---|---:|---:|
| Stress in a gyroid beam, 260 thousand cells | 3.8 | 1.9 |
| the same, cells of 0.3 mm | 10.8 | 5.2 |
| Topology optimisation, 60 thousand cells | 5.2 | 4.9 |
| Hollow bicycle frame with walls of 1.3 mm, 530 thousand cells: equations of one load case | 42 | 3 to 6 |

Most of what is left is not solving but preparing the grid and evaluating the result, which the processor does. The card pays most where the equations are hard, as in thin hollow members, and with several load cases, which it solves at once.

The core uses as many threads as the process may use, also in a container or under `taskset`. `FIELDKIT_THREADS=4` in the environment sets the number by hand.

"Cells" of a mesh counts along the longest side. `tools/speed.py` repeats these measurements. Gears and threads with hundreds of faces take up to 40 s to turn into bricks the first time.

A plain mesh of one million triangles is written in 28 ms and read in 61 ms; lib3mf 2.5 takes 884 and 936 ms on the same machine.

`tests/` covers distances, volumes, round trips, the published XML schemas, lib3mf, and agreement of the engines and of Python with JavaScript: `python -m pytest` and `node --test js/test/*.test.js`.
