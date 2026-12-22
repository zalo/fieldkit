"""Writes docs/api.md from the docstrings of the package.

    python tools/api_docs.py            write it
    python tools/api_docs.py --check    fail when it does not match the code (CI does this)"""
import inspect, re, sys, textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "docs/api.md"
if (ROOT / "python").exists(): sys.path.insert(0, str(ROOT / "python"))
import fieldkit as fk   # noqa: E402

GROUPS = [   # module, heading, sentence
    ("body", "Bodies", "Every solid is a `Body`. The operators `|`, `&`, `-`, `~` combine bodies, and `body(points)` gives distances, negative inside."),
    ("connect", "Loose pieces and thin necks", ""), ("printing", "Checks for printing without supports", "These judge the geometry. Nothing was printed to confirm them."), ("quads", "Lattices around a whole body (beta)", "Names and defaults may change."), ("directions", "Rows steered by points (beta)", "Names and defaults may change."), ("fit", "Scans, anchor points and changes of shape (beta)", "Names and defaults may change."), ("foot", "Feet (beta)", "Checked with made-up feet only."), ("photos", "Scans from photos (beta)", "Checked with calculated pictures only."), ("supports", "Tree supports (beta)", "Names and defaults may change. Nothing was printed to confirm them."), ("foam", "Foams that carry themselves", ""),
    ("shapes", "Solids and profiles", ""), ("cad", "Imported and attached geometry", ""), ("lattice", "Lattices", ""), ("suite", "Lattices by name", "26 kinds, each as solid, inverse, thin wall and twin."), ("conform", "Cells that follow faces", ""), ("pattern", "Openings and ribs on surfaces", ""),
    ("stochastic", "Voronoi lattices", ""), ("adaptive", "Adaptive minimal surfaces", ""), ("phasor", "Cells and fibres along free directions", ""), ("sweep", "Sweeps", ""), ("points", "Fields from data", ""),
    ("joints", "Prints in several parts and moving parts", ""), ("study", "Stress, heat and stiffness", ""), ("tets", "Meshes for other FEA programs", ""), ("fluids", "Flow", ""), ("optimize", "Shapes found by the solver", ""), ("hollow", "Hollow shapes", ""), ("gpu", "Solving on a graphics card", ""), ("file", "Files", ""), ("mesh", "Meshes", ""),
    ("slices", "Slices", ""), ("graph", "The graph", "Values, functions and nodes. Most designs need only `param`, `where` and arithmetic on `pos`."), ("native", "Errors", ""),
]
EXTRA = {"connect": ["Connections"], "slices": ["Slices"], "tets": ["SolidMesh"], "study": ["Study", "Result", "Heat", "HeatResult", "Effective"], "joints": ["Split"], "fluids": ["Flow", "FlowResult"], "optimize": ["Topology", "TopologyResult", "Grade", "GradeResult"], "hollow": ["Hollow"]}   # classes that calls return
OPS = {"__call__": "()", "__or__": "|", "__and__": "&", "__sub__": "-", "__invert__": "~"}


def sig(f, name, method=False):
    try: s = inspect.signature(f)
    except (ValueError, TypeError): return f"{name}(...)"
    p = list(s.parameters.values()); p = p[1:] if method and p and p[0].kind in (p[0].POSITIONAL_ONLY, p[0].POSITIONAL_OR_KEYWORD) else p; t = re.sub(r"<([\w.]+)[^>]*>", r"\1", str(s.replace(parameters=p, return_annotation=s.empty)))
    return name + t


def text(o):
    """A docstring as Markdown: indented lines stay as they are in a block"""
    d = inspect.getdoc(o) if not isinstance(o, property) else inspect.getdoc(o.fget)
    if not d: return ""
    out, block = [], []
    def flush():
        while block and not block[-1].strip(): block.pop()
        if block: out.extend(["```text", *textwrap.dedent("\n".join(block)).split("\n"), "```", ""]); block.clear()
    lines = d.split("\n"); table = lambda l: re.match(r"^\S+(, \S+)*  +\S", l)   # "name     what it is", and lines that continue such a row
    for i, l in enumerate(lines):
        if l.startswith("  ") or table(l) or (block and not l.strip() and any(q.startswith("  ") or table(q) for q in lines[i + 1:i + 2])): block.append(l)
        else: flush(); out.append(l)
    flush(); return re.sub(r"(?<!`)<(?=\w)", "&lt;", "\n".join(out)).strip() if "```" not in "\n".join(out) else "\n".join(out).strip()


def own(c):
    """Public methods and properties a class defines, with a docstring"""
    for k, v in {k: v for b in reversed(c.__mro__) if b is c or b.__name__.startswith("_") and b.__module__.startswith("fieldkit") for k, v in vars(b).items()}.items():
        f = v.fget if isinstance(v, property) else v.__func__ if isinstance(v, (classmethod, staticmethod)) else v
        if (k in OPS or not k.startswith("_")) and (inspect.isfunction(f)) and f.__doc__: yield k, v, f


def entry(name, o, deep="###"):
    r = []
    if inspect.isclass(o):
        r += [f"{deep} `{name}`", "", text(o) if o.__doc__ else "", ""]
        for k, v, f in own(o): r += [f"* **`.{k}`**" + (f" `{sig(f, '', True)}`" if not isinstance(v, property) else " (property)") if k not in OPS else f"* **`{OPS[k]}`**", "", textwrap.indent(text(v if isinstance(v, property) else f), "  "), ""]
    elif callable(o): r += [f"{deep} `{name}`", "", "```text", sig(o, "fk." + name), "```", "", text(o), ""]
    else: r += [f"{deep} `{name}`", "", ", ".join(f"`{k}`" for k in o) if isinstance(o, dict) else f"`{o}`" if isinstance(o, (str, int, float)) else ("A value of the graph." if name in ("pos", "x", "y", "z") else ""), ""]
    return r


def build():
    public = {k: v for k, v in vars(fk).items() if not k.startswith("_") and not inspect.ismodule(v)}; mod = lambda v: getattr(v, "__module__", "") or ""; done = set(); out = ["# API reference", "", f"fieldkit {fk.__version__}. Written by `tools/api_docs.py` from the docstrings: do not edit by hand. For explanations and examples see the [guide](README.md). `import fieldkit as fk` gives everything below; any value can be a number, a parameter or a field unless it says otherwise.", ""]
    parts, heads = [], []
    more = [(m, {"tets": "Tetrahedral meshes"}.get(m, m.capitalize()), "") for m in sorted({mod(v).removeprefix("fieldkit.") for v in public.values() if mod(v).startswith("fieldkit.")} - {g[0] for g in GROUPS})]
    if more: print("give these modules a heading in GROUPS:", *(m[0] for m in more), file=sys.stderr)
    for m, title, say in GROUPS + more:
        if not (ROOT / "python/fieldkit" / f"{m}.py").exists(): continue
        module = getattr(sys.modules["fieldkit"], m, None) if inspect.ismodule(getattr(fk, m, None)) else sys.modules.get(f"fieldkit.{m}") or __import__(f"fieldkit.{m}", fromlist=["x"])
        names = [k for k, v in public.items() if k not in done and mod(v) == f"fieldkit.{m}"] + [k for k in EXTRA.get(m, []) if k not in public and hasattr(module, k)]; names += [k for k, v in public.items() if k not in done and k not in names and not mod(v).startswith("fieldkit") and getattr(module, k, None) is v and not callable(v)]
        if m == "graph": quiet = [k for k in names if callable(public.get(k)) and not (public[k].__doc__ or "").strip()]; names = [k for k in names if k not in quiet]
        else: quiet = []
        done.update(names); done.update(quiet)
        if not names: continue
        heads.append(title); parts += [f"## {title}", ""] + ([say, ""] if say else [])
        for k in names: parts += entry(k, public.get(k, getattr(module, k, None)))
        if quiet: parts += ["### Functions of numbers and fields", "", ", ".join(f"`{k}`" for k in quiet) + ". They work on numbers, vectors and fields; the NumPy and PyTorch functions of the same names do the same.", ""]
    left = sorted(k for k in public if k not in done)
    if left: raise SystemExit(f"not covered by GROUPS: {left}")
    out += [f"* [{h}](#{re.sub(r'[^a-z0-9 -]', '', h.lower()).replace(' ', '-')})" for h in heads] + [""] + parts; return re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip() + "\n"


if __name__ == "__main__":
    new = build()
    if "--check" in sys.argv:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != new: raise SystemExit("docs/api.md does not match the docstrings; run: python tools/api_docs.py")
        print("docs/api.md is up to date")
    else: OUT.write_text(new, encoding="utf-8", newline="\n"); print(f"{OUT}: {len(new.splitlines())} lines")
