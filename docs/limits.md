# Limits

[Documentation](README.md)

## What is missing

* **nTop has these, fieldkit does not:** buckling and vibration, turbulent flow, heat carried by a flow, STEP export with true curved surfaces, and most machine formats. [This page](ntop.md) compares all of nTop's documented blocks.
* **Missing in both,** as far as nTop's public documentation shows: large deflections (hinges and auxetic sheets are computed for small movements only), contact that opens and slides, and fatigue.

## What was tested where

| System | How it was tested |
|---|---|
| Linux, x86-64 | developed and used here; all tests, including the GPU tests |
| Linux on ARM, macOS, Windows | the core compiles for them. The [tests on GitHub](https://github.com/zalo/fieldkit/actions) install and test fieldkit on each; nobody has used it there for real work yet |
| Studies on a graphics card | an NVIDIA RTX 4090 and the graphics unit of a Ryzen processor, both on Linux through Vulkan, and Chrome with WebGPU. Not tried on Windows, on a Mac or on a phone |
| Browsers | desktop Chrome with WebGPU, and Safari on an iPhone for some of the samples |

No part designed with fieldkit has been printed and load-tested by its authors. The checks for [printing without supports](printing.md) judge the geometry only. The solvers were compared with textbook solutions and published measurements of others, see [Simulation](simulation.md).

## Before you rely on a part

* Repeat the study with smaller cells and read its notes.
* Print a short piece first: walls, hinges and seams depend on your printer and material.
* Material data are typical values. Use `fk.material(...).but(strength=...)` with the values of your supplier.
* The prosthetic and orthotic samples are demonstrations, not medical devices.

## Versions

fieldkit follows [semantic versioning](https://semver.org). Before version 1.0 a new minor version (0.1 to 0.2) may change names and arguments; the [changelog](../CHANGELOG.md) says which, and how to adapt. Patch versions (0.1.0 to 0.1.1) only fix faults.

| Part | What you can count on before 1.0 |
|---|---|
| 3MF files | every later version opens files of an earlier one. See [File format](file-format.md#versions) |
| The mesh in a file | always there unless you leave it out, so a file is never lost to other programs |
| `fk.box` ... `fk.load`: everything in the [API reference](api.md) | changes are listed in the changelog |
| Names that start with `_`, `fk.native`, the C interface | may change at any time |
| Exact numbers | may change in the last digits, and more when a method gets better; then the changelog says so |
