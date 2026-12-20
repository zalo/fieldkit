"""Profiles along curves"""
import math
import numpy as np
import pytest
import fieldkit as fk

PATH = [(0, 0, 0), (30, 0, 10), (50, 20, 10), (50, 50, 30)]


def test_ring_and_arc():
    import build123d as bd
    b = fk.sweep(bd.Edge.make_circle(20), fk.circle(5)); p = np.random.default_rng(0).uniform(-26, 26, (100000, 3)) * (1, 1, .22); d = fk.torus(20, 5)(p); k = np.abs(d) < .5; assert np.abs(b(p) - d)[k].max() < .01 and b.path.closed and b.mesh(.4).closed()
    a = fk.sweep(bd.Edge.make_circle(20, start_angle=0, end_angle=90), fk.rectangle(6, 4)); assert a.measure(.2)["volume"] == pytest.approx(24 * 20 * math.pi / 2, 1e-3)


def test_changing_profiles():
    h = fk.sweep(PATH, lambda t: fk.circle(fk.ramp(t, 0, 1, 3, 9))); L = h.path.length; assert h.measure(.4)["volume"] == pytest.approx(math.pi * L * (9 + 27 + 81) / 3, 5e-3)   # Pappus: bends do not change the volume of a round profile
    c = h.path.at(np.array([.25, .75]) * L); n = c[2]; assert np.abs(h(c[0] + n * np.array([[4.5], [7.5]]))).max() < .02
    s = fk.sweep(PATH, fk.rectangle(8, 8), end=fk.circle(6), twist=90); assert s.measure(.4)["volume"] == pytest.approx(L * 85, .06) and s.mesh(.5).closed()
    r = fk.param("r", 4., min=2, max=6); q = fk.sweep(PATH, fk.circle(r), reach=6); assert q.set(r=6.).measure(.4)["volume"] == pytest.approx(36 * math.pi * L, 5e-3)


def test_up_and_errors():
    s = fk.sweep([(0, 0, 0), (20, 0, 0), (40, 15, 0), (40, 40, 0)], fk.rectangle(10, 2), up=(0, 0, 1)); m = s.mesh(.3).verts; assert np.abs(m[:, 2]).max() == pytest.approx(5, abs=.02)   # the first direction of the profile stands up
    with pytest.raises(ValueError, match="fold"): fk.sweep([(0, 0, 0), (10, 0, 0), (10, 10, 0), (0, 10, 0)], fk.circle(8))
    with pytest.raises(ValueError, match="no end"): fk.sweep(PATH, fk.plane("x"))
    import build123d as bd
    with pytest.raises(ValueError, match="corner"): fk.sweep(bd.Wire([bd.Edge.make_line((0, 0, 0), (20, 0, 0)), bd.Edge.make_line((20, 0, 0), (20, 20, 0))]), fk.circle(2))
