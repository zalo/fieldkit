"""Nets of four-sided cells around a body, and lattices on them (beta)"""
import numpy as np
import pytest
import fieldkit as fk


@pytest.mark.parametrize("part", [fk.sphere(30), fk.ellipsoid(60, 25, 20), fk.box(60, 40, 30, round=6), fk.capsule((0, 0, 0), (60, 0, 20), 18)], ids=["ball", "egg", "box", "capsule"])
def test_wrap(part):
    """Closed, on the surface, facing outwards, and nowhere more than four or fewer than three cells at a point: no pole"""
    n = fk.wrap(part, 7); assert not len(n.border) and len(n.verts) - len(n._pairs()[0]) + len(n.quads) == 2 and np.abs(part(n.verts)).max() < .1
    c = np.bincount(n.quads.ravel()); assert set(np.unique(c)) == {3, 4} and (c == 3).sum() == 8; q = n.verts[n.quads]; assert (np.einsum("ij,ij->i", np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]), n.normals[n.quads].mean(1)) > 0).mean() > .997
    assert np.percentile(n.edges, 95) < 3 * np.percentile(n.edges, 5)


def test_opening_has_a_clean_edge():
    part = fk.ellipsoid(50, 30, 25); keep = ~fk.plane("z", 0).rotate(12, "y").move(0, 0, 9); keep = keep if keep([[0, 0, -20.]])[0] < 0 else ~keep; n = fk.wrap(part, 6); a, b = n.pick(keep), n.pick(keep, smooth=False); at = lambda q: np.abs(keep(q.verts[np.unique(q.border)]))
    assert at(b).max() > 1.5 and at(a).max() < .3 and np.abs(part(a.verts)).max() < .1 and len(a.quads) == len(b.quads)


@pytest.mark.parametrize("unit,layers", [("bcc", 1), ("octet", 2), ("kelvin", 2), (None, 1)])
def test_lattice(unit, layers):
    """One piece, between the two surfaces"""
    part = fk.sphere(25); L = fk.wrap(part, 8).lattice(6, .7, unit=unit, layers=layers, posts=unit is None); m = L.mesh(.35); assert m.pieces() == 1; d = part(m.verts); assert d.min() > -2.2 and d.max() < 6.8


def test_layers_change_without_loose_ends():
    part = fk.ellipsoid(45, 25, 20); n = fk.wrap(part, 7).pick(~fk.plane("z", 5) if fk.plane("z", 5)([[0, 0, 20.]])[0] < 0 else fk.plane("z", 5)); f = lambda p, m: 1 + 2 * (m[:, 2] < -.6); p, e, w = n.struts(lambda p, m: 4 + 12 * np.clip(-m[:, 2], 0, 1), "bcc", f)
    assert n.lattice(lambda p, m: 4 + 12 * np.clip(-m[:, 2], 0, 1), .8, layers=f, rim=1.6).connections(h=.35).whole and (w >= 0).all() and (w <= 1).all() and np.bincount(e.ravel(), minlength=len(p)).min() >= 1


def test_mistakes():
    with pytest.raises(ValueError, match="does not fit"): fk.wrap(fk.torus(30, 6), 5)
    n = fk.wrap(fk.sphere(20), 8)
    with pytest.raises(ValueError, match="no cell"): n.pick(fk.sphere(3))
    with pytest.raises(ValueError, match="skin"): n.lattice(3, skin="net")
