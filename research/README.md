# The study behind fieldkit

This folder is an archive: the study of ways to store, send and draw CAD parts as distance fields that fieldkit grew out of. It is not part of the package, not covered by the tests, and not maintained.

**Result:** send a mesh (and the STEP file), and build distance bricks on the receiving side. No voxel encoding that was tried, in JPEG XL or otherwise, beats a compressed mesh on size at equal accuracy. [REPORT.md](REPORT.md) has the numbers.

| Path | What it is |
|---|---|
| `REPORT.md`, `results/` | findings and raw measurements |
| `bench/parts/` | 30 parts as build123d scripts. `bench/step/` is written by them: `for f in bench/parts/*.py; do python $f; done` (needs `vtk` for the pictures) |
| `python/*.py` | benchmark, studies, plots; `python/cadsdf_codec/` is the brick format in JPEG XL |
| `native/` | wrappers for libjxl and the OpenVDB/NanoVDB baseline |
| `web/` | viewer and GPU query benchmark for the formats; needs the files that `python/benchmark.py` writes to `web/public/assets/`, and the Draco decoder of three.js in `web/public/draco/` |

```text
cd research
pip install -e "..[dev]" vtk DracoPy matplotlib
native/build.sh                                      # needs libjxl; the NanoVDB baseline needs OpenVDB, see the file
export PYTHONPATH=../python:python
python python/benchmark.py                           # all 30 parts, writes results/ and web/public/assets/
python python/mesh_study.py
python python/export_refs.py && python python/export_draco.py && python python/export_stats.py
python python/summarize.py
cd web && npm install && npx vite
```

![The 30 parts](bench/contact_sheet.png)
