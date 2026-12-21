"""Hinges have to turn through their whole range without running into themselves."""
import math, runpy, sys
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk

JAW = dict(radius=26, leaf=2.4, count=15, hub=6.5, rim=3, axis="y", at=(16, 0, -42), turn=94, gaps=[(94, 0), (190, 25)])
KNEE = dict(radius=23, leaf=2., count=14, hub=5.5, rim=3, axis="y", turn=90, gaps=[(90, 0), (240, 60)])
FINGER = dict(radius=7, leaf=.8, count=12, hub=1.9, rim=1.4, axis="y", at=(38, 0, .5), gaps=[(0, 0), (151, 58)], clear=.6)


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    old = sys.argv; sys.argv = ["web_samples.py", str(tmp_path_factory.mktemp("designs"))]
    try: return runpy.run_path(str(Path(__file__).parents[1] / "examples/web_samples.py"), run_name="samples")
    finally: sys.argv = old


@pytest.fixture(scope="module")
def shell(samples): return samples["_shell"]()


def rooms(b, h, n=1400):
    """Openings between the leaves in a cut through the middle, and the area of material"""
    from scipy.ndimage import label
    lo, hi = b.extent(); x, z = np.linspace(lo[0] - 1, hi[0] + 1, n), np.linspace(lo[2] - 1, hi[2] + 1, n); X, Z = np.meshgrid(x, z); d = b(np.c_[X.ravel(), np.full(X.size, h), Z.ravel()]).reshape(X.shape); k, _ = label(d > 0); s = np.bincount(k.ravel())[1:] * (x[1] - x[0]) * (z[1] - z[0]); return int((s > .02).sum()), float((d <= 0).mean() * np.ptp(x) * np.ptp(z))


def test_swing_measures_the_room():
    bar, plate = fk.box(20, 4, 4).move(10, 0, 0), fk.box(60, 2, 10).move(30, 11, 0); r = fk.swing(bar, plate, "z", angles=(0, 15, 30, -20), h=.5); far = [10 - 20 * math.sin(math.radians(a)) - 2 * math.cos(math.radians(a)) for a in (0, 15, 30)]
    assert [q["gap"] for q in r[:2]] == pytest.approx(far[:2], abs=.03) and r[2]["gap"] < -1 and r[3]["gap"] > 7 and r[1]["at"][0] == pytest.approx(18.8, abs=.4)


@pytest.mark.parametrize("k, leaves", [(JAW, 14), (KNEE, 12), (FINGER, 10)])
def test_leaves_bend_without_touching(k, leaves):
    h = fk.pivot(height=4, **k); top = max(w for _, w in k["gaps"]); y = k.get("at", (0, 0, 0))[1]; assert len(h.leaves) == leaves
    a, *rest = [rooms(h.turned(h, d), y) for d in (0, top / 2, top)]; assert a[0] == leaves - 2 + 1   # one opening between any two leaves of a part, and the outside
    assert all(q[0] == a[0] and q[1] == pytest.approx(a[1], rel=.005) for q in rest) and h.turned(h, top).print_mesh().pieces() == 1


def test_gaps():
    h = fk.pivot(height=4, **KNEE | {"gaps": [(90, 0), (257, 25)]}); part = ((fk.box(80, 4, 80) - h.solid) | h) - h.gap; assert part.print_mesh().pieces() == 1
    m = part - h.disc.offset(.01); assert m.mesh(.4).pieces() == 2   # the leaves alone hold the two parts together
    r = fk.swing(m & fk.plane("z", 0), m - fk.plane("z", 0), "y", angles=(0, 12, 25, 40), h=.5); assert min(q["gap"] for q in r[:3]) > 2.8 and r[3]["gap"] < 0
    with pytest.raises(ValueError, match="swing"): fk.pivot(gaps=[(0, 200)])
    with pytest.raises(ValueError, match="two gaps"): fk.pivot(gaps=[(0, 0)]).turned(part, 5)


def test_jaw_opens_freely(samples, shell):
    b, wall, _ = shell; o, skin, holes, hinge, sides, jaw, slit = samples["_head"](); keep = ~(hinge.disc & sides); r = fk.swing(b & jaw & keep, (b - jaw) & keep, "y", (16, 0, -42), range(0, 26, 5), h=.7); assert min(q["gap"] for q in r) > 2.8, r
    h = samples["head"](); assert h.print_mesh().pieces() == 2; q = h.set(jaw=25); assert q.print_mesh().pieces() == 2 and q.mesh(.8).volume == pytest.approx(h.mesh(.8).volume, rel=.005)
    p = np.random.default_rng(0).uniform(*b.extent(), (200000, 3)); near = (np.abs(b(p)) < 1) & (p[:, 0] > -30); assert np.allclose(np.sign(h(p[near])), np.sign(b(p[near])))   # with the jaw at 0 it is the shape to print, away from the seam


def test_split_head(shell):
    b, wall, _ = shell; s = fk.split(b, fk.plane("x", -44), within=wall, clearance=.2, magnets=(5, 2), spacing=70); c = s.check(h=.7); assert c["seams"][0]["opens"] and c["seams"][0]["gap"] == 0 and [p["separate"] for p in c["pieces"]] == [1, 1]


def test_knee_bends_freely(samples):
    b, leaves, front = samples["knee"](True); assert b.print_mesh().pieces() == 1; m = b - leaves - front; r = fk.swing(m & fk.plane("z", 0), m - fk.plane("z", 0), "y", angles=range(0, 61, 10), h=.7); assert min(q["gap"] for q in r) > 2.8, r


def test_finger_bends_freely(samples):
    b, joints = samples["finger"](True); assert b.print_mesh().pieces() == 1
    for at, soft in joints: m = b - soft; r = fk.swing(m - fk.plane("x", at), m & fk.plane("x", at), "y", (at, 0, .5), (0, 10, 20, 30, 40, 50, 58), h=.2); assert min(q["gap"] for q in r) > 1.1, r
