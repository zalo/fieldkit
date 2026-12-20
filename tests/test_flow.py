import math
import numpy as np, pytest
import fieldkit as fk


def test_permeability_of_sphere_arrays():
    """Cubic array of spheres: drag from Zick and Homsy (1982)"""
    L = 10.
    for c, drag in ((.343, 15.4), (.5236, 42.1)):
        a = L * (3 * c / (4 * math.pi)) ** (1 / 3); x, y, z = fk.pos; off = lambda q: q - fk.floor(q / L + .5) * L; s = fk.Body(fk.norm(fk.vector(off(x), off(y), off(z))) - a)
        assert fk.permeability(s, L, 32) == pytest.approx(2 * a * a / (9 * c * drag), rel=.015)


def test_pipe():
    """A round pipe at a given pressure (Hagen and Poiseuille), and the longer way in at a given flow"""
    p = fk.cylinder(3, 40); w = fk.FLUIDS["water"]; r = fk.flow(p).inlet("-z", pressure=.05).outlet("+z").solve(h=.4); Q = math.pi * .006 ** 4 * .05 / (128 * w.viscosity * .04) * 60000
    assert r.flow == pytest.approx(Q, rel=.03) and r.swing is None and r.flows[0] == pytest.approx(-r.flows[1], rel=.03)
    r = fk.flow(p).inlet("-z", flow=.02).outlet("+z").solve(h=.4); assert r.flow == pytest.approx(.02, rel=1e-3) and .45 < r.pressure_drop < .6 and r.fastest == pytest.approx(2 * r.mean, rel=.1)
    v = r.at([(0, 0, 10), (2.9, 0, 10)]); assert v["velocity"][0, 2] > .02 > .006 > v["velocity"][1, 2] and v["pressure"][0] < r.pressure_drop / 2
    q = r.streamlines(8); assert len(q) == 8 and np.mean([s[-1, 2] > 19 for s in q]) > .8


def test_fields_and_repeat():
    """A panel with square holes: air through one hole of an endless pattern"""
    sp = fk.box(6, 6, 14) & ~(fk.slab("z", -3, 3) & ~fk.box(4, 4, 20)); r = fk.flow(sp, "air", repeat="xy").inlet("+z", speed=.2).outlet("-z").solve(h=.4)
    assert r.flow == pytest.approx(.2 * 36e-6 * 60000, rel=.01) and .05 < r.pressure_drop < .45 and r.fastest > .2 * 36 / 16
    b = sp.color(fk.colormap(r.speed / r.fastest)); assert float(fk.Body(r.speed)([(0, 0, 0)])[0]) > .4 and b.mesh(.5).verts.shape[0] > 100


def test_messages():
    b = fk.box(10)
    with pytest.raises(ValueError, match="inlet and at least one"): fk.flow(b).inlet("-z", speed=.01).solve()
    with pytest.raises(ValueError, match="one of speed"): fk.flow(b).inlet("-z")
    with pytest.raises(ValueError, match="unknown fluid"): fk.flow(b, "honey")
    with pytest.raises(ValueError, match="no way leads"): fk.flow(b - fk.slab("z", -1, 1)).inlet("-z", speed=.01).outlet("+z").solve(h=.5)
    with pytest.raises(ValueError, match="does not repeat"): fk.permeability(fk.gyroid(10, 1), 9)
