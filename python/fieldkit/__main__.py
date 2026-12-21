"""Work with design files from the shell:

    python -m fieldkit info part.3mf                       bodies, parameters, functions, STEP files (JSON)
    python -m fieldkit measure part.3mf wall=1.5           size, volume, area, centroid, inertia, thinnest wall, loose pieces (JSON);
                                                           --least .8 also finds what would come off without material thinner than 0.8 mm
    python -m fieldkit preview part.3mf out.png --cut y    pictures for checking; --size, --views iso,top
    python -m fieldkit convert part.3mf out.3mf cell=8     change parameters and save as .3mf or .stl; --cells 300, --no-mesh
    python -m fieldkit source part.3mf                     the design as Python code

Every command also takes a .step or .stl file, and name=value pairs that set parameters."""
import argparse, json, sys, warnings
from pathlib import Path


def main(argv=None):
    a = argparse.ArgumentParser(prog="fieldkit", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument("command", choices=["info", "measure", "preview", "convert", "source"]); a.add_argument("file"); a.add_argument("rest", nargs="*", metavar="out | name=value"); a.add_argument("--cut", help="x, y or z, or y=3.5"); a.add_argument("--size", type=int, default=480); a.add_argument("--views", default="iso,front,top,right"); a.add_argument("--cells", type=int, help="mesh cells along the longest side"); a.add_argument("--no-mesh", action="store_true"); a.add_argument("--least", type=float, help="smallest width in mm that the printer makes"); a.add_argument("--engine", choices=["mesh", "bricks", "exact"]); o = a.parse_intermixed_args(argv)
    import fieldkit as fk
    vals = dict(r.split("=", 1) for r in o.rest if "=" in r); outs = [r for r in o.rest if "=" not in r]
    if o.command in ("preview", "convert") and len(outs) != 1: a.error(f"{o.command} needs one output file")
    try:
        vals = {k: float(v) for k, v in vals.items()}
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always"); kind = Path(o.file).suffix.lower(); doc = fk.load(o.file) if kind == ".3mf" else None; bodies = doc.bodies if doc else [fk.step(o.file) if kind in (".step", ".stp") else fk.mesh(o.file)]; fittings = doc.fittings if doc else []
        for n in notes: print(f"note: {n.message}", file=sys.stderr)
        known = {k for b in bodies + fittings for k in b.params}
        if set(vals) - known: raise ValueError(f"no parameter {sorted(set(vals) - known)}; this file has {sorted(known)}")
        bodies, fittings = ([b.set(**{k: v for k, v in vals.items() if k in b.params}) for b in l] for l in (bodies, fittings)); cell = lambda b: float((b.extent(o.engine)[1] - b.extent(o.engine)[0]).max()) / o.cells if o.cells else None; whole = bodies[0].union(*bodies[1:]).apart(sum(b._apart for b in bodies)) if len(bodies) > 1 else bodies[0]; few = lambda c: c | {k: c[k][:20] for k in ("pieces", "parts", "necks") if k in c}
        if o.command == "info": r = {"bodies": [{"name": b.name, "box": b.box().round(4).tolist(), "color": b.color_ is not None, "attributes": sorted(b.props)} for b in bodies], "fittings": [b.name for b in fittings], "parameters": {k: v for b in bodies + fittings for k, v in b.params.items()}, "sources": [repr(s) for b in bodies for s in fk.sources(b)], "functions": sorted(doc.functions) if doc else [], "step": {p: len(d) for p, d in doc.step.items()} if doc else {}}
        elif o.command == "measure": r = {b.name or f"body {i + 1}": b.measure(cell(b), engine=o.engine) | {"thickness": b.thickness(engine=o.engine), "connections": few(b.connections(o.least, engine=o.engine).as_dict())} for i, b in enumerate(bodies)}
        elif o.command == "preview": c = o.cut.split("=") if o.cut else None; whole.preview(outs[0], views=tuple(o.views.split(",")), size=o.size, cut=None if c is None else c[0] if len(c) == 1 else (c[0], float(c[1])), engine=o.engine); r = {"written": outs[0]}
        elif o.command == "source": print("\n\n".join(b.python() for b in bodies)); return 0
        elif outs[0].lower().endswith(".stl"): m = whole._file_mesh(cell(whole), o.engine); m.save(outs[0]); r = {"written": outs[0], "triangles": len(m.tris)}
        else: r = {"written": outs[0], "bytes": fk.save(outs[0], *bodies, h=cell(whole), mesh=not o.no_mesh, engine=o.engine, fittings=fittings)}
        print(json.dumps(r, indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))); return 0
    except (ValueError, KeyError, OSError) as e: print(f"error: {e.args[0] if isinstance(e, KeyError) else e}", file=sys.stderr); return 1


if __name__ == "__main__": sys.exit(main())
