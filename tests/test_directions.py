"""Direction fields on surfaces, turned by given points, and nets of cells along them."""
import numpy as np, pytest, fieldkit as fk

BALL = fk.sphere(30)
def level(d): return np.linalg.norm(np.cross(d, [0, 0, 1.]), axis=1)
def signs(n): q = n.verts[n.quads]; return (np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]) * n.normals[n.quads].mean(1)).sum(1)
def corners(n): return np.bincount(n._pairs()[0].ravel(), minlength=len(n.verts))


@pytest.mark.parametrize("part,total", [(BALL, 2), (fk.torus(35, 12), 0), (fk.box(60, 40, 20), 2)], ids=["ball", "ring", "box"])
def test_indices_add_up(part, total):
    d = fk.steer(part, detail=1.5); assert d.points[:, 3].sum() == pytest.approx(total) and d.added == len(d.points); assert np.allclose(np.linalg.norm(d.dirs, axis=1), 1) and np.abs((d.dirs * d.normals).sum(1)).max() < 1e-9


def test_given_points_are_kept_and_the_rest_is_found():
    d = fk.steer(BALL, [(0, 0, 30, 1), (0, 0, -30, -.5)], detail=1.5); assert d.points[:2, 3].tolist() == [1, -.5] and d.points[:, 3].sum() == pytest.approx(2); assert np.linalg.norm(d.points[2:, None, :3] - d.points[None, :2, :3], axis=2).min() > 10   # what is added does not cancel them


def test_two_full_points_give_meridians_or_circles():
    d = fk.steer(BALL, [(0, 0, 30, 1), (0, 0, -30, 1)], guides=[(30, 0, 0, 0, 0, 1)], detail=1.5); v = d.verts; m = np.abs(v[:, 2]) < 25; up = np.array([0, 0, 1.]) - d.normals * d.normals[:, 2:]; up /= np.linalg.norm(up, axis=1, keepdims=True); a = np.abs((d.dirs * up).sum(1))[m]; assert d.added == 0 and np.minimum(a, np.sqrt(np.maximum(1 - a * a, 0))).max() < .12


def test_arrows_and_lines():
    d = fk.steer(BALL, ways=1, detail=2.); assert np.allclose(d.points[:, 3], np.rint(d.points[:, 3])) and d.points[:, 3].sum() == 2
    d = fk.steer(BALL, [(0, 0, 30, .5)], ways=2, detail=2.); assert d.points[:, 3].sum() == 2 and d(np.array([[0, 30., 0]])).shape == (1, 3)


def test_net_is_closed_even_and_on_the_surface():
    n = fk.steer(BALL, [(0, 0, 30, 1), (0, 0, -30, 1)]).net(4, stretch=1.6); e, c = n._pairs(); assert (c == 2).all() and len(n.verts) - len(e) + len(n.quads) == 2 and (signs(n) > 0).all(); assert np.abs(BALL(n.verts)).max() < .05; assert np.linalg.norm(n.verts[:, None] - np.array([[0, 0, 30.], [0, 0, -30]]), axis=2).min(0).max() < 1e-6; q = np.percentile(n.edges, [2, 50, 98]); assert 1.5 < q[0] and 3 < q[1] < 5 and q[2] < 9


def test_net_of_a_plate_has_the_corners_where_they_were_put():
    p = fk.box(100, 70, 6); n = fk.steer(p, [(-25, -10, 3, .25), (20, 12, 3, -.25)], where=lambda p: p[:, 2] > 2.9).net(4); c = corners(n); at = [int(np.linalg.norm(n.verts - q, axis=1).argmin()) for q in ((-25, -10, 3), (20, 12, 3))]
    assert np.allclose(n.verts[at], [(-25, -10, 3), (20, 12, 3)]) and c[at[0]] == 3 and c[at[1]] >= 5 and (signs(n) > 0).all(); v = n.verts[np.unique(n.border)]; assert np.minimum(50 - abs(v[:, 0]), 35 - abs(v[:, 1])).max() < 1e-3
    for q in ((50, 35), (-50, 35), (50, -35), (-50, -35)): assert np.linalg.norm(n.verts[:, :2] - q, axis=1).min() < .1


def test_net_keeps_sharp_edges():
    n = fk.steer(fk.box(60, 40, 20)).net(4); a = np.sort(np.abs(np.abs(n.verts) - [30, 20, 10]), axis=1); on = a[:, 1] < 1e-3; assert on.sum() > 4 * (60 + 40 + 20) / 4 * .8 and np.linalg.norm(np.abs(n.verts) - [30, 20, 10], axis=1).min() < .1 and np.abs(n.part(n.verts)).max() < .02


def test_size_field_and_stretch():
    p = fk.box(100, 60, 6); d = fk.steer(p, where=lambda p: p[:, 2] > 2.9); n = d.net(lambda p: np.where(p[:, 0] < 0, 3., 6.), stretch=1); c = n.verts[n.quads]; s = np.linalg.norm(c[:, 0] - c[:, 1], axis=1); x = c.mean(1)[:, 0]; assert 2.5 < np.median(s[x < -15]) < 3.6 and 5 < np.median(s[x > 15]) < 7
    f = fk.steer(p, [(0, 0, 3, 1)], where=lambda p: p[:, 2] > 2.9, align=False); w = lambda n: np.ptp(np.percentile(np.log(n.edges), [5, 95])); assert w(f.net(4, stretch=2.5)) > w(f.net(4, stretch=1)) + .1


def test_lattice_on_a_curved_body_is_one_piece():
    n = fk.steer(BALL, [(0, 0, 30, 1)], where=~fk.plane("z", 0)).net(6); b = n.lattice(-7, .8, rim=1.2); assert b.mesh(.5).pieces() == 1 and len(n.border)


def test_fibres_follow_the_field():
    p = fk.box(60, 60, 10); d = fk.steer(p, [(0, 0, 5, .5)], where=lambda p: p[:, 2] > 4.9, align=False, ways=2); f = fk.fibres(p, d, 7, 1.); assert .2 < f.mesh(.5).volume / p.mesh(.5).volume < .6


def test_errors():
    with pytest.raises(ValueError, match="multiple"): fk.steer(BALL, [(0, 0, 30, .3)])
    with pytest.raises(ValueError, match="nothing is left"): fk.steer(BALL, where=lambda p: p[:, 2] > 99)
    with pytest.raises(ValueError, match="ways=4"): fk.steer(BALL, ways=2, detail=3).net(4)
    d = fk.steer(BALL, detail=3)
    with pytest.raises(ValueError, match="larger than 0"): d.net(0)
    with pytest.raises(ValueError, match="stretch"): d.net(4, stretch=.5)
    with pytest.raises(ValueError, match="too small"): d.net(.05)
