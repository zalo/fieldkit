# fieldkit documentation

A design is a graph of math nodes. Python and JavaScript build the same graph, one C++ core evaluates it on both sides, and the 3MF file holds the graph itself, so a saved part can be opened, changed and saved again anywhere.

| Read this | to |
|---|---|
| [Getting started](getting-started.md) | install fieldkit, make a part, check it and save it |
| [Modelling](modelling.md) | build bodies, use imported CAD, write your own functions, use data, check parts without a screen |
| [Lattices](lattices.md) | fill parts with lattices that follow faces, cover surfaces with openings and ribs, make hinges and auxetic sheets |
| [Simulation](simulation.md) | compute stress, heat, stiffness and flow, and let the solver find shapes |
| [Making parts](making.md) | split large parts into prints that fit together, check for overhangs, export STEP, STL and slices |
| [JavaScript and the viewer](javascript.md) | open and change designs in the browser, draw them on the GPU |
| [File format](file-format.md) | see what is in a file, what other programs do with it, and what happens between versions |
| [fieldkit and nTop: what is there, what is missing](ntop.md) | see which functions of nTop have a counterpart here, and which are missing |
| [Lattices and foams that print without supports](printing.md) | choose and turn lattices so that they need no supports: rules with sources, checked on the geometry, not by printing |
| [API reference](api.md) | look up every function, class and argument |
| [Notes for agents](agents.md) | use fieldkit from a script or an AI agent |
| [Performance](performance.md) | know how long things take |
| [Limits](limits.md) | know what is missing, what was tested, and what to check yourself |

Every code block in these pages is run by the tests.
