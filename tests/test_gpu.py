"""The solver on the graphics card against the one in the core. Skipped where there is no card or no wgpu."""
import warnings
import numpy as np
import pytest
import fieldkit as fk
from fieldkit import gpu

card = pytest.mark.skipif(fk.graphics() is None, reason=f"no graphics card: {gpu._state.get('why')}")


@pytest.fixture(autouse=True)
def back(): yield; fk.use_gpu(None)


def both(make, **k):
    r = []
    for on in (False, True): fk.use_gpu(on); r.append(make().solve(check=False, **k))
    assert r[0].info["solver"] == "CPU" and r[1].info["solver"] == fk.graphics() != "CPU"; return r


CASES = {
    "beam": lambda: fk.study(fk.box(60, 8, 8), "Steel S235", h=1).fix("-x").load("+x", force=(0, 0, -100)),
    "lattice": lambda: fk.study(fk.gyroid(8, 1.2) & fk.box(32), "AlSi10Mg", h=.8).fix("-z").load("+z", force=(30, 0, -200)),
    "sliding": lambda: fk.study(fk.box(40, 20, 10) - fk.cylinder(4, 30), "PLA", h=1).fix("-x", axes="n").fix("-y", axes="n").fix("-z", axes="n").load("+x", pressure=-2).gravity(),   # several supports in one cell
    "elastic support, turning": lambda: fk.study(fk.cylinder(10, 20) - fk.cylinder(4, 30), "PLA", h=1).spring("-z", 1e4).spin(3000),
    "warm, two materials": lambda: fk.study(fk.box(40, 10, 10), [(fk.box(20).move(-10), "Steel S235"), (fk.box(20).move(10), "Al 6061-T6")], h=1).fix("-x").heat(50),
    "moved": lambda: fk.study(fk.box(30, 8, 8) - fk.sphere(3), "PLA", h=1).fix("-x").fix("+x", move=(.02, 0, .01)),
}


@card
@pytest.mark.parametrize("name", CASES)
def test_same_as_the_processor(name):
    c, g = both(CASES[name]); assert g.info["error"] < 1e-4 and abs(g.info["steps"] - c.info["steps"]) <= 2 + .05 * c.info["steps"]
    for q, e in (("deflection", 1e-3), ("p99", 2e-3), ("max_stress", 1e-2), ("energy", 1e-3)): assert getattr(g, q) == pytest.approx(getattr(c, q), rel=e)
    assert np.allclose(g.reactions, c.reactions, atol=.01 * np.abs(c.reactions).max())


@card
def test_topology_with_several_load_cases():
    def run():
        t = fk.topology(fk.box(60, 20, 30), "AlSi10Mg", h=2).fix("-x").load("+x", force=(0, 0, -100)); t.case(.5).load("+x", force=(0, 60, 0)); return t.solve(volume=.3, steps=20)
    fk.use_gpu(False); a = run(); fk.use_gpu(True); b = run(); assert np.allclose(a.history[-1], b.history[-1], rtol=5e-3)
    p = fk.box(60, 20, 30); q = np.random.default_rng(0).uniform(-1, 1, (4000, 3)) * (30, 10, 15); assert ((a.body(q) < 0) == (b.body(q) < 0)).mean() > .985


@card
def test_a_case_takes_the_same_steps_in_a_batch():
    """Three load cases at once, the last like the first: every one runs as if it were alone, and an easy one that is done long before the others keeps its accuracy"""
    fk.use_gpu(True); b = (fk.box(80, 12, 12) - fk.box(90, 9.6, 9.6)).union(fk.cylinder(3, 12).move(30, 0, 0)); h = 1.5; loads = [(0, 0, -100), (500, 0, 0), (0, 0, -100)]; steps, grid = [], None
    for f in loads:
        r = fk.study(b, "Steel S235").fix("-x").load("+x", force=f).solve(h, check=False); steps.append(r.info["steps"]); grid = grid or r.grid
    b = []
    for f in loads: s = fk.study(r.study.body, "Steel S235").fix("-x").load("+x", force=f); k, g, _ = s._prepare(h); s._rhs(k, g); b.append((s, k, g, g.rhs()))
    said = []; card = gpu._state["card"]; read = card.read
    def seen(q, k, m):
        v = read(q, k, m)
        if m == 4 * gpu.STEPS: said.append(np.array(v))
        return v
    card.read = seen
    try: work = gpu.solve(g, [v[3] for v in b], 0)
    finally: del card.read
    q = said[-1]; assert steps[0] == steps[2] and np.array_equal(q[0, 8:8 + 2 * steps[0]], q[2, 8:8 + 2 * steps[0]]) and work[0] == work[2]
    for i, (s, k, _, _) in enumerate(b): s._rhs(k, g); assert gpu.L.fk_gpu_check(g.p, i, gpu.C.c_double(1e-4), None), i


@card
def test_all_loads_of_a_finished_part_at_once():
    """Results of several load cases share a grid; each keeps its own numbers"""
    t = fk.topology(fk.box(60, 16, 20), "AlSi10Mg").fix("-x").load("+x", force=(0, 0, -200)).case().load("+x", force=(0, 150, 0)); r = {}
    for on in (True, False): fk.use_gpu(on); r[on] = t._solved(fk.box(60, 12, 20) - fk.cylinder(5, 30), 1., check=False)
    for a, b in zip(r[True], r[False]):
        assert a.info["solver"] == fk.graphics() and b.info["solver"] == "CPU"; assert a.energy == pytest.approx(b.energy, rel=1e-4) and a.p99 == pytest.approx(b.p99, rel=5e-3) and np.allclose(a.reactions[0], b.reactions[0], atol=1e-3 * np.abs(b.reactions[0]).max())
        assert a.max_stress == pytest.approx(float(np.nanmax(a.at([a.max_stress_at])["von_mises"])), rel=1e-6)   # asked for later, still its own
    assert r[True][0].grid is r[True][1].grid and r[True][0].energy != pytest.approx(r[True][1].energy, rel=.1)


@card
def test_failures_go_to_the_processor(monkeypatch):
    s = CASES["beam"]; fk.use_gpu(False); c = s().solve(check=False); fk.use_gpu(True); k = gpu._state["card"]
    monkeypatch.setattr(k, "top", 1e4); r = s().solve(check=False); assert r.info["solver"] == "CPU" and r.deflection == c.deflection; monkeypatch.undo()   # too large for the card
    real = gpu._Card._some; monkeypatch.setattr(gpu._Card, "_some", lambda q, g, loads, slot, tol, most: real(q, g, loads, slot, tol, 5)); r = s().solve(check=False); assert r.info["solver"] == "CPU" and r.info["steps"] < c.info["steps"] and r.deflection == pytest.approx(c.deflection, rel=1e-3)   # not there yet: goes on from what the card found
    def wrong(q, g, loads, slot, tol, most):   # says it is there, but is not
        w = real(q, g, loads, slot, tol, most); x = np.random.default_rng(1).normal(size=len(loads[0])).astype("f4") * 1e-4; gpu.L.fk_gpu_set(g.p, slot, x.ctypes.data_as(gpu.C.c_void_p), 1, 1, gpu.C.c_double(1e-5)); return w
    monkeypatch.setattr(gpu._Card, "_some", wrong); r = s().solve(check=False); assert r.info["solver"] == "CPU" and r.deflection == pytest.approx(c.deflection, rel=1e-3)
    def lost(*a): raise RuntimeError("device lost\nmore")
    monkeypatch.setattr(gpu._Card, "_some", lost)
    with pytest.warns(UserWarning, match="device lost"): r = s().solve(check=False)
    assert r.info["solver"] == "CPU" and r.deflection == c.deflection; assert fk.graphics() is None
    monkeypatch.undo(); fk.use_gpu(True); assert s().solve(check=False).info["solver"] == fk.graphics() is not None


@card
def test_endless_lattices_stay_on_the_processor():
    fk.use_gpu(True); a = fk.effective(fk.gyroid(8, .8), 8); fk.use_gpu(False); b = fk.effective(fk.gyroid(8, .8), 8); assert np.array_equal(a.matrix, b.matrix)


def test_switch_and_sizes(monkeypatch):
    fk.use_gpu(False); assert gpu.wanted(10 ** 7) is None; fk.use_gpu(None)
    class Fake: fast, name = True, "fake"
    monkeypatch.setitem(gpu._state, "tried", True); monkeypatch.setitem(gpu._state, "card", None); assert gpu.wanted(10 ** 7) is None
    monkeypatch.setitem(gpu._state, "card", Fake()); assert gpu.wanted(10 ** 7) and gpu.wanted(gpu.LATER) and not gpu.wanted(gpu.LATER - 1); Fake.fast = False; assert gpu.wanted(10 ** 7) is None; monkeypatch.setitem(gpu._state, "on", True); assert gpu.wanted(10)
    monkeypatch.setattr(gpu, "_Card", lambda: (_ for _ in ()).throw(ImportError("wgpu"))); monkeypatch.setitem(gpu._state, "card", None); monkeypatch.setitem(gpu._state, "tried", False)
    with pytest.raises(fk.FieldkitError, match="pip install"): fk.use_gpu(True)
    monkeypatch.setitem(gpu._state, "tried", True)
