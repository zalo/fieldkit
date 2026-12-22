"""A pair of shoes for one person, from two scans:   PYTHONPATH=python python examples/custom_shoe.py --left left.ply --right right.ply --out person_0001

Each foot is measured on its own, and the shoe of examples/shoe.py is bent to it: cells stretch, struts keep their thickness. Writes a 3MF for each side and report.json with the sizes, the settings and how the struts lie against the foot. Without scans it makes up a foot, to try it.
Scans are closed or open meshes, or clouds of points (PLY, OBJ, STL, text), in mm, z up. No shoe from here has been printed or worn."""
import argparse, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent)); import fieldkit as fk, shoe as S   # noqa: E402
from fieldkit import foot as F   # noqa: E402


def made_up(seed=1, points=60000):
    """A foot of another size than the last, as a scanner would give it: points with noise, turned, cut off above the ankle. Returns (points, normals, the true body in place)"""
    r = np.random.default_rng(seed); last = S.last(); a = F.marks(last); f = a[:, 0] / a[:, 0].max(); k = np.array([r.uniform(.9, 1.02), r.uniform(.93, 1.1), r.uniform(.94, 1.05)]); b = a * k; b[:, 1] += r.uniform(-3, 3) * np.sin(np.pi * f); true = fk.morph(a, b)(last)
    m = true.mesh(1.5); v = m.verts[m.tris]; n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]); w = np.linalg.norm(n, axis=1); i = r.choice(len(w), points, p=w / w.sum()); u = np.sort(r.random((points, 2)), 1); p = v[i, 0] * u[:, :1] + v[i, 1] * (u[:, 1:] - u[:, :1]) + v[i, 2] * (1 - u[:, 1:]); n = n[i] / w[i, None]; ok = p[:, 2] < 88
    w = r.uniform(0, 2 * np.pi); R = np.array([[np.cos(w), np.sin(w), 0], [-np.sin(w), np.cos(w), 0], [0, 0, 1]]); return (p[ok] + r.normal(0, .3, (ok.sum(), 3))) @ R + [300, -80, 5], n[ok] @ R, true


def make(scan, side, width=2., toes=6., instep=1., base=None):
    """(shoe, sizes, how it fits) for one foot"""
    raw = scan if hasattr(scan, "field") else None
    if raw is None:
        q = str(scan).lower() if isinstance(scan, (str, Path)) else ""
        try: raw = fk.mesh(fk.Mesh.read(scan).repair()) if q.endswith((".stl", ".obj", ".ply")) else None
        except ValueError: raw = None
        raw = raw or fk.from_points(*(scan if isinstance(scan, tuple) else (scan,)))
    foot = F.stand(raw, side); sizes = F.measure(foot); base = base or S.shoe(); last = S.last(); b = F.fit(last, foot, width, toes, instep).struts(base); new, old = fk.sources(b)[0], fk.sources(base)
    def room(q, body): p = q.nodes[q.beams]; l = np.linspace(0, 1, 5)[None, :, None]; x = (p[:, :1] + (p[:, 1:] - p[:, :1]) * l).reshape(-1, 3); r = np.repeat(q.radii.mean(1), 5); d = np.asarray(body(x), float) - r; return d[x[:, 2] < min(body.hi[2], 85) - 8]
    length = lambda q: float(np.linalg.norm(q.nodes[q.beams[:, 0]] - q.nodes[q.beams[:, 1]], axis=1).sum()); d = room(new, foot); d0 = np.concatenate([room(q, last) for q in old])
    good = dict(struts=len(new.beams), longer=round(length(new) / sum(map(length, old)), 3), deepest_in_foot=round(float(max(-d.min(), 0)), 1), deepest_in_last=round(float(max(-d0.min(), 0)), 1), gap_to_foot=[round(float(x), 1) for x in np.quantile(d[d < np.quantile(d, .3)], (.05, .5, .95))])
    if side == "right": b = b.mirror("y")
    return b.color(S.SOFT).named(f"{S.NAME}, {side}"), sizes, good, foot


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0]); [a.add_argument(f"--{s}", help=f"scan of the {s} foot") for s in ("left", "right")]; a.add_argument("--out", default="person"); a.add_argument("--cells", type=float, default=.6, help="cells of the mesh in the file, mm")
    for n, v, h in (("width", 2., "more room at each side"), ("toes", 6., "in front of the toes"), ("instep", 1., "above")):
        a.add_argument(f"--{n}", type=float, default=v, help=h + ", mm"); [a.add_argument(f"--{n}-{s}", type=float, help=f"the same for the {s} foot only") for s in ("left", "right")]
    a = a.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); given = {s: getattr(a, s) for s in ("left", "right") if getattr(a, s)} or {"left": made_up(1)[:2]}; base = S.shoe(); report = {}
    for side, scan in given.items():
        t = time.time(); room = {n: getattr(a, n) if getattr(a, f"{n}_{side}") is None else getattr(a, f"{n}_{side}") for n in ("width", "toes", "instep")}; b, sizes, good, _ = make(scan, side, base=base, **room); b.save(out / f"{side}.3mf", h=a.cells, simplify=.3, metadata={"material": "TPU 85A"}); report[side] = dict(sizes={k: round(v, 1) for k, v in sizes.items()}, room=room, fit=good, seconds=round(time.time() - t, 1)); print(side, json.dumps(report[side]))
    (out / "report.json").write_text(json.dumps(report, indent=1))
