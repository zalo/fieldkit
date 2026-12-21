"""Printing without supports: the check of layers, the check of struts, and the foam that passes"""
import math, re, sys
from pathlib import Path
import numpy as np
import pytest
import fieldkit as fk
from fieldkit.printing import STRUT, NODE

ROOT = Path(__file__).resolve().parents[1]; layers = lambda b, **k: fk.printable(b, how="layers", **k); count = lambda r: {k: v for k, v in r.counts.items() if v}


@pytest.mark.parametrize("lean,ok", [(30, True), (45, True), (50, False), (60, False), (75, False)])
def test_leaning(lean, ok):
    """The limit is found on long slopes, where every single step is small"""
    a = math.radians(lean); assert layers(fk.box(4, 10, 60).rotate(lean, "y") & fk.box(80, 20, 20)).ok == ok
    p = [[0, 0, 0], [20 * math.sin(a), 0, 20 * math.cos(a)]]; b = fk.beams(p, [[0, 1]], .8); assert layers(b).ok == ok and fk.printable(b).ok == ok


@pytest.mark.parametrize("gap", [6., 12.])
def test_bridge_length(gap):
    t = fk.box(4, 10, 20).move(-gap / 2 - 2) | fk.box(4, 10, 20).move(gap / 2 + 2) | fk.box(gap + 8, 10, 2).move(0, 0, 11); r = layers(t)
    if gap < 8: assert r.ok and abs(r.bridges - gap) < .4
    else: assert count(r) == {"bridge": 1} and abs(r.faults[0][4] - gap) < .4 and abs(r.points[0, 0]) < 1


def test_kinds_and_directions():
    hook = fk.box(4, 4, 20) | fk.box(12, 4, 4).move(6, 0, 8) | fk.box(4, 4, 10).move(12, 0, 3); assert layers(hook).counts["island"] == 1
    assert count(layers(fk.box(4, 10, 20) | fk.box(12, 10, 2).move(4, 0, 11))) == {"overhang": 1}
    table = fk.box(30, 20, 3).move(0, 0, 8) | fk.box(3, 20, 16).move(-13) | fk.box(3, 20, 16).move(13); ok = {u: layers(table, up=u).ok for u in ("+z", "-z", "+x", "-x", "+y", "-y")}; assert ok == {"+z": False, "-z": True, "+x": False, "-x": False, "+y": True, "-y": True}
    assert layers(table, up=(0, 0, -2)).ok and fk.orient(table)[0].ok
    with pytest.raises(ValueError): fk.printable(table, up="z+")
    with pytest.raises(ValueError): fk.printable(table, how="struts")


def test_round_shapes():
    """Small holes close by themselves, large ones do not; so do domes; a ring of ceiling is no bridge"""
    hole = lambda r: layers(fk.box(2 * r + 6, 8, 2 * r + 6) - fk.cylinder(r, 30).rotate(90, "x")); assert hole(2).ok and not hole(6).ok
    dome = lambda r: layers(fk.box(2 * r + 6, 2 * r + 6, r + 3) - fk.sphere(r).move(0, 0, -(r + 3) / 2)); assert dome(3).ok and not dome(10).ok


@pytest.mark.parametrize("kind,flat,edge,corner", [("kelvin", 1, 0, 1), ("octet", 1, 0, 1), ("bcc", 0, 1, 0), ("diamond", 0, 1, 0), ("cubic", 0, 0, 0)])
def test_attitude_of_lattices(kind, flat, edge, corner):
    L = fk.strut_lattice(kind, 10, .6); B = fk.box(30); turned = (L, L.rotate(45, "z").rotate(90, "y"), L.rotate(45, "z").rotate(54.7356, "y")); assert [fk.printable(q & B, skin=True).ok for q in turned] == [bool(v) for v in (flat, edge, corner)]
    r = layers(L & B, within=B); assert r.ok == bool(flat)


def test_cut_ends():
    """Perfect inside, but struts that begin at a side face start in the air, and both checks say that the cut is to blame"""
    B = fk.box(30); L = fk.strut_lattice("octet", 10, .6).rotate(45, "z").rotate(54.7356, "y") & B; r = fk.printable(L); assert r.number["nodes in the air"] > 20 and r.cut == len(r.faults) and fk.printable(L, skin=True).ok
    q = layers(L, within=B); assert q.counts["island"] > 20 and all(f[6] for f in q.faults if f[0] == "island")


def test_stretched_bcc(): r = fk.printable(fk.strut_lattice("bcc", (10, 10, 14.5), .6) & fk.box(30, 30, 43.5)); assert r.ok and abs(r.lean - 44).max() < 1


def test_support_through_the_graph():
    """A node held only by a level strut needs both ends; struts in line are one bridge; short pieces print at any angle"""
    P = [[0, 0, 0], [0, 0, 5], [3, 0, 5], [6, 0, 5], [6, 0, 0], [3, 0, 9]]; E = [[0, 1], [1, 2], [2, 3], [3, 4], [2, 5]]; r = fk.printable(fk.Struts(P, E, .5)); assert r.ok and NODE[r.node[2]] == "bridge" and 4 < r.bridges < 6
    r = fk.printable(fk.Struts(P, E, .5), bridge=4); assert not r.ok and {STRUT[k] for k in r.strut[1:3]} == {"long"}
    r = fk.printable(fk.Struts(P, E[:2] + E[4:], .5)); assert STRUT[r.strut[1]] == "leans" and NODE[r.node[2]] == "weak"
    r = fk.printable(fk.Struts([[0, 0, 0], [0, 0, 8], [4, 0, 4]], [[0, 1], [1, 2]], .5)); assert NODE[r.node[2]] == "air" and STRUT[r.strut[1]] == "air"
    assert fk.printable(fk.Struts([[0, 0, 0], [0, 0, 5], [.4, 0, 5]], [[0, 1], [1, 2]], .5)).ok and STRUT[fk.printable(fk.Struts([[0, 0, 0], [0, 0, 5]], [[0, 1]], .2)).strut[0]] == "thin"


def test_struts_follow_the_body(tmp_path):
    v = fk.voronoi(fk.box(24), 8, .5, clip="conforming"); a = fk.struts(v); b = fk.struts(v.rotate(30, "x").move(5, 6, 7).scale(1.5)); assert np.isclose(b.length.sum(), 1.5 * a.length.sum(), rtol=1e-3) and np.allclose(b.radius, .75, atol=1e-3)
    r, q = fk.printable(v), fk.printable(v.rotate(90, "x"), up="-y"); assert np.array_equal(np.bincount(r.strut), np.bincount(q.strut)); assert r.struts().mesh(.4).closed()
    L = fk.strut_lattice("kelvin", 10, .6) & fk.box(30); fk.save(tmp_path / "a.3mf", L); w = fk.load(tmp_path / "a.3mf"); w = w if isinstance(w, fk.Body) else w[0] if not hasattr(w, "bodies") else w.bodies[0]; assert fk.printable(w).number == fk.printable(L).number
    assert abs(fk.struts(L.offset(.1)).radius - .7).max() < .01


def test_fast():
    import time
    s = fk.struts(fk.voronoi(fk.box(40), 8, .5)); s.printable(); t = min((lambda t: (s.printable(), time.perf_counter() - t)[1])(time.perf_counter()) for _ in range(5)); assert len(s.pairs) > 1500 and t < .05


@pytest.mark.parametrize("options", [{}, {"ends": "closed"}, {"jitter": .1, "stretch": 1.}, {"up": "-x"}, {"skin": 1.2}, {"skin": "net"}, {"skin": "net", "up": "-x"}])
def test_foam(options):
    B = fk.box(30); f = fk.foam(B, 8, .6, seed=2, **options); P, E = f.graph; assert f.check.ok and len(E) > 200 and f.print_mesh().pieces() == 1
    u = np.array([-1., 0, 0]) if "up" in options else np.array([0, 0, 1.]); d = P[E[:, 1]] - P[E[:, 0]]; h = np.abs(d @ u); w = np.sqrt(np.maximum((d ** 2).sum(1) - h ** 2, 0)); level = h < .2; assert (w[~level] <= h[~level] * 1.02 + .42).all() and w[level].max() < 9.5   # one of the two classes
    r = layers(f, up=options.get("up", "+z"), within=B); assert not r.counts["island"] and all(q[4] < 1.5 for q in r.faults if q[0] == "overhang") and len(r.faults) < 6   # small ledges where struts pass side by side
    if options.get("ends") == "closed": deg = np.bincount(E.ravel()); assert (P[deg == 1] @ u < -14).all()


def test_graded_foam_and_arrangements():
    B = fk.cylinder(16, 20); f = fk.foam(B, fk.ramp(fk.pos.x, -16, 16, 5, 9), .5, seed=1); P, E = f.graph; assert f.check.ok; x = P[E].mean(1)[:, 0]; assert (x < -4).sum() > 1.5 * (x > 4).sum()
    assert len(fk.foam(B, 8, .5, seed=1).graph[1]) != len(fk.foam(B, 8, .5, seed=2).graph[1])
    with pytest.raises(ValueError): fk.foam(B, fk.ramp(fk.pos.x, -16, 16, 5, 9), .5, jitter=.1)


BLOCKS = re.findall(r"```python\n(.*?)```", (ROOT / "docs/printing.md").read_text(), re.S)
@pytest.mark.parametrize("k", range(len(BLOCKS)))
def test_guide(k, tmp_path, monkeypatch): monkeypatch.chdir(tmp_path); exec(compile(BLOCKS[k], f"printing block {k}", "exec"), {})


def test_sample(monkeypatch, tmp_path):
    import importlib.util
    monkeypatch.setattr(sys, "argv", ["web_samples.py", str(tmp_path)]); s = importlib.util.spec_from_file_location("web_samples_printing", ROOT / "examples/web_samples.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); b = m.foot(); assert layers(b, bridge=5.5).ok and b.print_mesh().pieces() == 1
