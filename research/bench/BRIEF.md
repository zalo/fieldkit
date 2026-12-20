# Benchmark part brief

30 STEP parts calibrate a BRep -> SDF -> JPEG XL codec and an nTop-style implicit kernel. They must look like
real engineering parts and must be *diverse in what they do to a distance field*.

Rules
- One script per part: `bench/parts/<name>.py`, parametric build123d (0.15.0; kernel bindings are `nanocct`, NOT `OCP`),
  ending in `finish(part, "<name>", category=..., notes=...)` from `bench/common.py`. Start with
  `import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))`.
- Run with `.venv/bin/python bench/parts/<name>.py`. `finish` validates (closed, valid, STEP round trip, mesh volume), exports
  `bench/step/<name>.step`, writes `bench/meta/<name>.json` and `bench/preview/<name>.png`. Never weaken or edit common.py;
  report a problem with it instead.
- Open every preview PNG with the Read tool and check the part is really what it claims (no missing features, no inside-out
  faces, no floating debris). Fix and re-run if not.
- Exact BRep geometry only: no meshes, no faceted approximations of curves. Real fillets/chamfers where a real part has them.
- Millimetres, realistic sizes. Each script under 60 s, each STEP under 8 MB, ideally under 2000 faces unless the brief says so.
- Touching solids in assemblies are fine; overlapping (interpenetrating) solids are not.
- snake_case names, unique, descriptive. Don't touch other agents' files.
