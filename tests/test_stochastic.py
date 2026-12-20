"""Voronoi lattices bounded by a body, in the ways of github.com/zalo/StochasticLatticeGen"""
import numpy as np
import pytest
import fieldkit as fk

BODY = (fk.ellipsoid(24, 18, 15) | fk.capsule((10, 0, 0), (34, 0, 14), 6)).named("blob")


def graph(b):
    P, E = b.graph; deg = np.bincount(E.ravel(), minlength=len(P)); return P, E, deg


@pytest.mark.parametrize("seeds,relax", [("volume", 2), ("surface", 2), ("surface", 0), ("volume", 0)])
def test_conforming(seeds, relax):
    b = fk.voronoi(BODY, 8, .5, clip="conforming", seeds=seeds, relax=relax); P, E, deg = graph(b); d = BODY(P); assert (deg != 1).all()   # no strut ends free
    assert (np.abs(d + .5) < .002).sum() > 100 and d.max() < -.45 and (d < -2).sum() > 10   # the net touches the surface from inside, and there are struts within
    m = b.mesh(.3); assert m.closed() and BODY(m.verts).max() < .12
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    assert connected_components(coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), (len(P),) * 2), directed=False)[0] == 1


def test_struts_are_voronoi_edges():
    """Inner nodes are equally far from four seeds, points of the net from at least two"""
    from scipy.spatial import cKDTree
    b = fk.voronoi(BODY, 8, .5, clip="conforming"); P, E, deg = graph(b); D = cKDTree(b.seeds).query(P, 4)[0]; net = np.abs(BODY(P) + .5) < .002; assert np.abs(D[~net, 3] - D[~net, 0]).max() < 1e-6 and np.percentile(D[net, 1] - D[net, 0], 90) < .06 and (deg[~net] >= 4).mean() > .98


def test_other_ways():
    net = fk.voronoi(BODY, 8, .5, clip="surface"); assert np.abs(BODY(net.graph[0]) + .5).max() < .1 and (graph(net)[2] >= 2).all()
    cut = fk.voronoi(BODY, 8, .5); assert BODY(cut.mesh(.3).verts).max() < .15; trimmed = fk.voronoi(BODY, 8, .5, clip="trimmed"); assert BODY(trimmed.graph[0]).max() < -.45 and (graph(trimmed)[2] == 1).sum() > 20
    lo, hi = BODY.extent(); box = fk.voronoi(BODY, 8, .5, clip="unconstrained").graph[0]; assert (box > lo).all() and (box < hi).all() and BODY(box).max() > 3
    out = fk.voronoi(BODY, 8, .5, clip="surface", inset=-.5); assert np.abs(BODY(out.graph[0]) - .5).max() < .1
    with pytest.raises(ValueError, match="clip is one of"): fk.voronoi(BODY, 8, clip="round")
    with pytest.raises(ValueError, match="no strut"): fk.voronoi(fk.sphere(3), 60, clip="trimmed", seeds="volume", relax=0)


def test_sizes_and_sliders(tmp_path):
    b = fk.voronoi(fk.box(60, 20, 20), fk.ramp(fk.x, -30, 30, 4, 10), .4, clip="conforming"); P, E, _ = graph(b); left, right = ((P[E].mean(1)[:, 0] * s > 15).sum() for s in (-1, 1)); assert left > 3 * right
    r = fk.param("radius", .5, min=.2, max=1); b = fk.voronoi(BODY, 8, r, clip="conforming"); n = [b.set(radius=v).measure(.3)["volume"] for v in (.4, .8)]; assert n[1] > 3 * n[0]; f = tmp_path / "a.3mf"; b.save(f, h=.5); q = fk.load(f).bodies[0]; assert q.set(radius=.8).measure(.3)["volume"] == pytest.approx(n[1], 1e-3)
    t = fk.voronoi(BODY, 8, fk.ramp(fk.x, -24, 34, .3, .9), clip="conforming"); assert t.mesh(.3).closed()


def test_obj(tmp_path):
    f = tmp_path / "a.obj"; f.write_text("v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\nf 4 3 2 1\nf 5/1 6/2 7/3 8/4\nf 1//1 2//1 6//1 5//1\nf 2 3 7 6\nf 3 4 8 7\nf -5 -8 -4 -1\n"); b = fk.mesh(f); assert b.measure()["volume"] == pytest.approx(1) and b([(.5, .5, .5), (2, .5, .5)]) == pytest.approx([-.5, 1])


def test_struts_across_a_wall():
    """Cells on the middle of a wall: every strut between its two nets runs straight across"""
    skin = fk.sphere(30); wall = skin.offset(6) - skin; b = fk.voronoi(wall, 7, .5, clip="conforming", seeds=skin.offset(3)); P, E = b.graph; r = np.linalg.norm(P, axis=1); d = P[E[:, 1]] - P[E[:, 0]]; l = np.linalg.norm(d, axis=1); across = np.abs(r[E[:, 1]] - r[E[:, 0]]) > 3
    assert across.sum() > 300 and (np.minimum(abs(r - 30.5), abs(r - 35.5)) < .05).all(); u = P[E].mean(1)[across]; assert (np.abs((d[across] * u).sum(1)) / l[across] / np.linalg.norm(u, axis=1)).min() > .999
