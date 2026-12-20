"""Volume meshes: are they valid, do the files say the same, and do they give the right answers? A small finite element program in this file solves exported cases. It shares no code with fieldkit and reads everything from the file."""
import ctypes as C, warnings, zipfile
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk
from fieldkit import native as N, tets as T

ROOT = Path(__file__).resolve().parents[1]; SIDES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]); EDGE = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]])
quiet = pytest.mark.filterwarnings("ignore::UserWarning")


# --- checks that know nothing of how the mesh was made
def volumes(X, E): p = X[E[:, :4]]; return np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])) / 6


def angles(X, E):
    p = X[E[:, :4]]; n = np.cross(p[:, SIDES[:, 1]] - p[:, SIDES[:, 0]], p[:, SIDES[:, 2]] - p[:, SIDES[:, 0]]); n /= np.linalg.norm(n, axis=2, keepdims=True); return np.degrees(np.arccos(np.clip(-np.stack([(n[:, i] * n[:, j]).sum(1) for i in range(4) for j in range(i)]), -1, 1)))


def valid(X, E, F):
    """Positive elements, each inner side shared by two, the rest exactly the surface; that is closed, has one ring of triangles at every point and does not cross itself"""
    v = volumes(X, E); assert v.min() > 0; n = len(X); F = F.astype("i8")
    def name(f): i = f.argmin(1); r = np.arange(len(f)); return (f[r, i] * n + f[r, (i + 1) % 3]) * n + f[r, (i + 2) % 3]   # the same for a turned triangle, another one for its back
    f = E[:, SIDES].reshape(-1, 3).astype("i8"); k, back = name(f), name(f[:, [0, 2, 1]]); assert len(np.unique(k)) == len(k), "two elements on the same side of a face"; assert np.array_equal(np.sort(k[~np.isin(k, back)]), np.sort(name(F))), "the surface is not the rim of the elements"
    r = T.surface_report(fk.Mesh(X, F.astype("u4"), 1.)); assert r["manifold"] and r["crossings"] == 0 and r["without_area"] == 0, r; assert np.einsum("ij,ij->i", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])).sum() / 6 == pytest.approx(v.sum(), rel=1e-9); return angles(X, E)


def tee(): return fk.box(60, 30, 6) | fk.box(8, 30, 40)
def tilted(i): r = np.random.default_rng(i); return fk.box(*r.uniform(5, 12, 3)).rotate(float(r.uniform(0, 90)), tuple(r.uniform(-1, 1, 3))) - fk.cylinder(2, 30)
def webs(): part = fk.box(60, 40, 30, round=8); return part.shell(3) & fk.ribs(part, 12, .8, 3, "in", kind="triangles")


@pytest.mark.parametrize("seed", range(1, 9))
def test_random_signs_and_cuts(seed):
    """The pattern itself, without a field: random points inside and outside and random crossings, for odd seeds around a solid ball with larger elements in it. This is far worse than any real shape."""
    n = 26 if seed % 2 else 8; box = np.array([0, 0, 0, n, n, n], "f4"); h = N.check(T._core("fk_tets_new")(None, N.ptr(box), N.D(1), 1, 1, 0, N.U64(seed), N.D(0))); m = T.SolidMesh(fk.box(1), 1., h, False); a = valid(m.points, m.tets, m.tris); assert a.min() > 8.6 and a.max() < 165; assert m.report()["valid"]


@quiet
@pytest.mark.parametrize("make, h", [(tee, 3), (tee, 1.7), (lambda: tilted(10), 1), (lambda: tilted(11), .7), (lambda: tilted(3), .5), (lambda: fk.gyroid(10, 1.5) & fk.box(20), 1), (lambda: fk.strut_lattice("octet", 10, 1.6) & fk.box(20), .9), (webs, 1.), (lambda: fk.sphere(6) - fk.sphere(5.5), .6), (lambda: fk.torus(8, 2), .8)])
def test_every_mesh_is_valid(make, h):
    m = T.fea_mesh(make(), h); a = valid(m.points, m.tets, m.tris); r = m.report(); assert r["valid"] and r["angles"]["smallest"] == pytest.approx(a.min(), abs=.01) and r["angles"]["largest"] == pytest.approx(a.max(), abs=.01); assert a.min() > 8.5 and a.max() < 171.5
    w = m.behind >> 2; assert np.array_equal(np.sort(np.c_[m.tris, m.tets[w, m.behind & 3]], 1), np.sort(m.tets[w], 1))   # the element behind each triangle
    s = m.surface(); q = T.surface_report(s); assert s.closed() and q["manifold"] and q["crossings"] == 0 and q["without_area"] == 0   # also in the single precision of an STL


@quiet
def test_edges_and_corners_are_met():
    m = T.fea_mesh(tee(), 2.); assert m.volume == pytest.approx(60 * 30 * 6 + 2 * 8 * 30 * 17, rel=2e-3); assert m.report()["edges_cut_off"] < .01 * len(m.tris); b = fk.box(20, 10, 6); m = T.fea_mesh(b, 1.3); assert m.volume == pytest.approx(1200, rel=1e-6)
    for c in np.array(np.meshgrid([-10, 10], [-5, 5], [-3, 3])).reshape(3, -1).T: assert np.linalg.norm(m.points - c, axis=1).min() < 1e-3
    assert np.abs(b(m.points[m.kind > 0])).max() < 2e-4; ball = fk.sphere(10); assert T.fea_mesh(ball, 2., True).volume == pytest.approx(4000 * np.pi / 3, rel=2e-4); assert T.fea_mesh(ball, 2.).volume == pytest.approx(4000 * np.pi / 3, rel=2e-2)


def test_curved_elements_stay_valid():
    m = T.fea_mesh(fk.box(20, 10, 6) - fk.cylinder(3, 20), 1., True); X = np.concatenate([m.points, m.mids]); e = np.c_[m.tets, m.edges + len(m.points)].astype(int); g = np.random.default_rng(0).dirichlet(np.ones(4), 40); low = 1e9
    for l in np.concatenate([g, np.eye(4)]): low = min(low, np.linalg.det(np.einsum("ak,nkd->nad", slopes(l, 10), X[e])).min())
    assert low > 0; assert np.abs(m.body(m.mids[np.unique(m.sheet()[:, 3:]) - len(m.points)])).max() < 2e-3


def test_crossings_and_report():
    m = fk.sphere(5).mesh(.7); v, t = m.verts, m.tris; assert len(T.crossings(v, t)[0]) == 0; two = fk.Mesh(np.concatenate([v, v + np.float32([4, 0, 0])]), np.concatenate([t, t + len(v)]), .7); r = T.surface_report(two); assert r["manifold"] and r["crossings"] > 50 and np.abs(np.linalg.norm(np.array(r["crossings_at"]), axis=1) - 5).max() < .7
    hole = T.surface_report(fk.Mesh(v, t[1:], .7)); assert not hole["closed"] and hole["open_edges"] == 3
    a = np.array([[0, 0, 0], [4, 0, 0], [0, 4, 0], [1, 1, 0], [1, 1, 2], [2, 1, 2.]]); assert len(T.crossings(a, [[0, 1, 2], [3, 4, 5]])[0]) == 1; a[3, 2] = 1e-13; assert len(T.crossings(a, [[0, 1, 2], [3, 4, 5]])[0]) == 0   # touching counts, a hair's breadth does not


@quiet
def test_simplified_thin_webs_stay_closed():
    """Blocks of the mesh are simplified side by side; two of them must not make the same edge"""
    m = webs().mesh(.35); assert m.closed(); assert all(m.simplify(.01 * 1.3 ** i).closed() for i in range(10))


@quiet
def test_limits_and_warnings():
    with pytest.raises(N.FieldkitError, match="Use an element size of at least"): T.fea_mesh(fk.box(100), .5, memory=5e8)
    with pytest.raises(ValueError, match="too small|large enough|empty|nothing"): T.fea_mesh(fk.sphere(.1), 5.)
    with pytest.warns(UserWarning, match="only one element behind it.*use h ="): m = T.fea_mesh(fk.box(20, 20, 1), 1.4)
    r = m.report(); assert r["one_element_thick"] > .3 and r["thinnest"] == pytest.approx(1, abs=.45); assert T.fea_mesh(fk.box(20, 20, 1), r["h_for_two"] * .95).report()["one_element_thick"] < .1


# --- the finite element program
def slopes(l, k):
    """Derivatives of the shape functions along the last three of four barycentric coordinates"""
    d = np.eye(4) if k == 4 else np.concatenate([np.diag(4 * l - 1), [(np.eye(4)[a] * l[b] + np.eye(4)[b] * l[a]) * 4 for a, b in EDGE]]); return (d[:, 1:] - d[:, :1]).T


def values(l, k): return l if k == 4 else np.concatenate([l * (2 * l - 1), [4 * l[a] * l[b] for a, b in EDGE]])


class Inp:
    """Reads the parts of a CalculiX file that are needed here"""
    def __init__(s, path):
        s.sets, s.elements, s.elsets, s.materials, s.sections, s.surfaces, s.equations, s.fixed, s.load, s.body, s.springs, s.heat = {}, [], {}, {}, [], {}, [], [], [], [], [], None; rows = []; key, par = None, {}; spring = {}
        def num(): return np.array(",".join(r.rstrip(",") for r in rows).split(","), float)
        def end():
            nonlocal key
            if key == "NODE": a = num().reshape(-1, 4); s.nodes = a if not hasattr(s, "nodes") else np.concatenate([s.nodes, a])
            elif key == "ELEMENT" and par["TYPE"] == "SPRING1": spring[par["ELSET"]] = int(rows[0].split(",")[1])
            elif key == "SPRING": s.springs.append((spring[par["ELSET"]], int(rows[0]), float(rows[1])))
            elif key == "ELEMENT": a = num().astype(int).reshape(len(rows), -1); assert a.shape[1] == {"C3D4": 5, "C3D10": 11}[par["TYPE"]]; s.elements.append(a); s.elsets[par["ELSET"]] = a[:, 0]
            elif key == "NSET": s.sets[par["NSET"]] = num().astype(int)
            elif key == "ELSET": s.elsets[par["ELSET"]] = num().astype(int) if rows[0][0].isdigit() else np.concatenate([s.elsets[r.strip(" ,")] for r in rows])
            elif key == "SURFACE": s.surfaces[par["NAME"]] = [(s.elsets[a.strip()], int(b.strip()[1])) for a, b in (r.split(",") for r in rows)]
            elif key == "ELASTIC":
                a = num(); A = np.zeros((6, 6))
                if par.get("TYPE") == "ANISO": A[np.triu_indices(6)] = 0; q = iter(a); [A.__setitem__((i, j), next(q)) for j in range(6) for i in range(j + 1)]; A = np.triu(A) + np.triu(A, 1).T
                else: E, nu = a; la, mu = E * nu / (1 + nu) / (1 - 2 * nu), E / 2 / (1 + nu); A[:3, :3] = la; A += np.diag([2 * mu] * 3 + [mu] * 3)
                s.now["C"] = A   # xx yy zz xy xz yz
            elif key == "DENSITY": s.now["rho"] = num()[0]
            elif key == "EXPANSION": s.now["alpha"] = num()[0]
            elif key == "BOUNDARY":
                for r in rows: a = r.split(","); s.fixed.append((int(a[0]), int(a[1]), float(a[3]) if len(a) > 3 else 0.))
            elif key == "CLOAD": s.load.append(num().reshape(-1, 3))
            elif key == "DLOAD": s.body += [(a[1].strip(), [float(x) for x in a[2:]]) for a in (r.split(",") for r in rows)]
            elif key == "TEMPERATURE": s.heat = num().reshape(-1, 2)
            elif key == "EQUATION":
                i = 0
                while i < len(rows): n = int(rows[i]); a = np.array(rows[i + 1].split(","), float).reshape(-1, 3); assert len(a) == n; s.equations.append(a); i += 2
        for l in open(path):
            if l.startswith("**"): continue
            if l.startswith("*"):
                if rows: end()
                p = [x.strip() for x in l[1:].split(",")]; key = p[0]; par = dict(x.split("=") for x in p[1:] if "=" in x); rows = []
                if key == "MATERIAL": s.materials[par["NAME"]] = s.now = {}
                if key == "SOLID SECTION": s.sections.append((par["ELSET"], par["MATERIAL"]))
            else: rows.append(l.strip())
        s.elements = np.concatenate(s.elements); assert np.array_equal(s.nodes[:, 0], np.arange(len(s.nodes)) + 1); s.x = s.nodes[:, 1:]


def gradients(A, b):
    """Conjugate gradients with the diagonal. Sums by einsum: BLAS would keep all cores spinning for such short vectors"""
    dot = lambda p, q: float(np.einsum("i,i", p, q)); w = 1 / A.diagonal(); x = np.zeros(len(b)); r = b.copy(); z = w * r; p = z.copy(); c = dot(r, z); end = 1e-16 * dot(b, b)
    for _ in range(20000):
        q = A @ p; a = c / dot(p, q); x += a * p; r -= a * q
        if dot(r, r) <= end: return x
        z = w * r; c, old = dot(r, z), c; p = z + c / old * p
    raise AssertionError("no solution")


def solve(path):
    """Displacements, stresses at the middle of the elements (xx yy zz xy xz yz), their positions and volumes, forces that the supports take, and the file"""
    from scipy.sparse import coo_matrix, diags
    f = Inp(path); X = f.x; o = np.argsort(f.elements[:, 0]); num = f.elements[o, 0]; e = f.elements[o, 1:] - 1; k = e.shape[1]; n = len(X); C6 = np.zeros((len(e), 6, 6)); rho, al = np.zeros(len(e)), np.zeros(len(e))
    for es, m in f.sections: i = np.searchsorted(num, f.elsets[es]); m = f.materials[m]; C6[i] = m["C"]; rho[i] = m["rho"]; al[i] = m.get("alpha", 0)
    a, b = .5854101966249685, .1381966011250105; pts = [np.full(4, .25)] if k == 4 else [np.where(np.arange(4) == i, a, b) for i in range(4)]; K, F, V = np.zeros((len(e), 3 * k, 3 * k)), np.zeros(3 * n), 0; t = np.zeros(n)
    if f.heat is not None: t[f.heat[:, 0].astype(int) - 1] = f.heat[:, 1]
    def strain(l): J = np.einsum("ka,nad->nkd", slopes(l, k), X[e]); d = np.linalg.det(J); assert d.min() > 0; g = np.einsum("nkd,ka->nad", np.linalg.inv(J).transpose(0, 2, 1), slopes(l, k)); B = np.zeros((len(e), 6, 3 * k)); x, y, z = g.transpose(2, 0, 1); B[:, 0, 0::3] = x; B[:, 1, 1::3] = y; B[:, 2, 2::3] = z; B[:, 3, 0::3], B[:, 3, 1::3] = y, x; B[:, 4, 0::3], B[:, 4, 2::3] = z, x; B[:, 5, 1::3], B[:, 5, 2::3] = z, y; return B, d / 6
    dof = (3 * e[:, :, None] + np.arange(3)).reshape(len(e), -1)
    for l in pts:
        B, d = strain(l); w = d / len(pts); S = values(l, k); V = V + w; K += np.einsum("nia,nij,njb,n->nab", B, C6, B, w, optimize=True); at = np.einsum("a,nad->nd", S, X[e]); q = np.zeros((len(e), 3))
        for kind, v in f.body:
            if kind == "GRAV": q += rho[:, None] * v[0] * np.array(v[1:4])
            else: r = at - np.array(v[1:4]); ax = np.array(v[4:7]); q += rho[:, None] * v[0] * (r - np.outer(r @ ax, ax))
        load = np.einsum("nd,a,n->nad", q, S, w).reshape(len(e), -1) + np.einsum("nia,nij,j,n->na", B, C6, [1, 1, 1, 0, 0, 0], w * al * (t[e] @ S), optimize=True); np.add.at(F, dof, load)
    out = F.copy()
    for a3 in f.load: np.add.at(F, 3 * a3[:, 0].astype(int) - 4 + a3[:, 1].astype(int), a3[:, 2])
    i, j = np.repeat(dof, 3 * k, 1).ravel(), np.tile(dof, (1, 3 * k)).ravel(); A = coo_matrix((K.ravel(), (i, j)), (3 * n, 3 * n)).tocsr(); D = np.zeros(3 * n)
    for p, d, c in f.springs: D[3 * p - 4 + d] += c
    A = A + diags(D); u0, dep = np.zeros(3 * n), {}
    for p, d, v in f.fixed: dep[3 * p - 4 + d] = []; u0[3 * p - 4 + d] = v
    for q in f.equations: c = 3 * q[:, 0].astype(int) - 4 + q[:, 1].astype(int); assert c[0] not in dep; dep[c[0]] = [(c[i], -q[i, 2] / q[0, 2]) for i in range(1, len(q))]
    free = np.array([i for i in range(3 * n) if i not in dep and A.indptr[i + 1] > A.indptr[i]]); no = np.full(3 * n, -1); no[free] = np.arange(len(free)); r, c, v = [free], [no[free]], [np.ones(len(free))]
    for s, terms in dep.items():
        for m, w in terms:
            if m in dep: assert not dep[m]; u0[s] += w * u0[m]
            else: r.append([s]); c.append([no[m]]); v.append([w])
    Q = coo_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), (3 * n, len(free))).tocsr(); R = (Q.T @ A @ Q).tocsr(); g = Q.T @ (F - A @ u0); u = Q @ gradients(R, g) + u0
    react = (A @ u - F - D * u).reshape(-1, 3).sum(0); B, _ = strain(np.full(4, .25)); s = np.einsum("nij,nj->ni", C6, np.einsum("nia,na->ni", B, u[dof]) - (al * t[e].mean(1))[:, None] * np.array([1, 1, 1, 0, 0, 0])); return u.reshape(-1, 3), s, X[e[:, :4]].mean(1), V, react, f


def mises(s): a, b, c, d, e, f = s.T; return np.sqrt(.5 * ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) + 3 * (d * d + e * e + f * f))
def total(f): F = np.concatenate(f.load); r = np.zeros(6); x = f.x[F[:, 0].astype(int) - 1]; v = np.zeros((len(F), 3)); v[np.arange(len(F)), F[:, 1].astype(int) - 1] = F[:, 2]; return np.r_[v.sum(0), np.cross(x, v).sum(0)]


@pytest.mark.parametrize("quadratic", [False, True])
def test_uniform_tension_is_exact(tmp_path, quadratic):
    """The patch test: sliding supports on three sides and a pull give the same stress in every element"""
    s = fk.study(fk.box(20, 10, 6), "Steel S235").fix("-x", "x").fix("-y", "n").fix("-z", "z").load("+x", force=(600, 0, 0)); s.export(tmp_path / "a.inp", 2.3, quadratic); u, S, _, V, react, f = solve(tmp_path / "a.inp"); assert np.allclose(S, [10, 0, 0, 0, 0, 0], atol=2e-3); assert V.sum() == pytest.approx(1200, rel=1e-6); assert u[:, 0].max() == pytest.approx(20 * 10 / 210e3, rel=1e-3); assert np.allclose(react, [-600, 0, 0], atol=1e-3)


@pytest.mark.parametrize("quadratic, h, off", [(True, 4, .02), (False, 1.7, .06)])
def test_cantilever(tmp_path, quadratic, h, off):
    """Bending against beam theory with shear. Four-node elements are known to be too stiff, ten-node ones are not"""
    s = fk.study(fk.box(80, 10, 10), "Steel S235").fix("-x").load("+x", force=(0, 0, -200)); s.export(tmp_path / "a.inp", h, quadratic); u, S, c, V, react, f = solve(tmp_path / "a.inp"); I, E = 1e4 / 12, 210e3; w = 200 * 80 ** 3 / 3 / E / I + 6 * 200 * 80 / 5 / (E / 2.6) / 100; tip = -u[f.x[:, 0] > 39.999, 2].mean(); assert tip == pytest.approx(w, rel=off); assert np.allclose(react, [0, 0, 200], atol=1e-3); assert np.allclose(total(f)[:3], [0, 0, -200], atol=1e-7)
    if quadratic: k = np.abs(c[:, 0]) < 20; assert np.allclose(S[k, 0], 200 * (40 - c[k, 0]) * c[k, 2] / I, atol=1.)


@quiet
def test_ring_under_pressure(tmp_path):
    """Lame's solution, on curved elements; pressure on a closed ring adds up to nothing, so soft springs are enough to hold it"""
    b = fk.cylinder(10, 5) - fk.cylinder(6, 9); s = fk.study(b, "Steel S235").spring("-z", 3000.).load(lambda p: np.hypot(p[:, 0], p[:, 1]) < 6.02, pressure=20); s.export(tmp_path / "a.inp", 1.2); u, S, c, V, react, f = solve(tmp_path / "a.inp"); r = np.hypot(c[:, 0], c[:, 1]); A = 20 * 36 / (100 - 36); x, y = c[:, 0] / r, c[:, 1] / r; hoop, out = S[:, 0] * y * y + S[:, 1] * x * x - 2 * S[:, 3] * x * y, S[:, 0] * x * x + S[:, 1] * y * y + 2 * S[:, 3] * x * y
    k = np.abs(c[:, 2]) < 2; assert np.abs(hoop[k] - A * (1 + 100 / r[k] ** 2)).max() < 1.2; assert np.abs(out[k] - A * (1 - 100 / r[k] ** 2)).max() < 1.2; assert np.abs(total(f)).max() < 2


@quiet
def test_loads_keep_their_sums(tmp_path):
    part = fk.step(ROOT / "examples/step/machined_bracket.step"); s = fk.study(part, "AlSi10Mg").fix((part, [49, 54])).load((part, 20), force=(0, -283, 283), bearing=True).load("+z", moment=(500, 0, 2000), about=(1, 2, 3)).load((part, 20), pressure=2.); m = s.export(tmp_path / "a.inp", 4.); f = Inp(tmp_path / "a.inp"); assert np.allclose(total(f), m.applied, rtol=1e-6, atol=1e-4); one = fk.study(part, "AlSi10Mg").fix((part, 49)).load("+z", moment=(500, 0, 2000)); one.export(tmp_path / "b.inp", 4.); assert np.allclose(total(Inp(tmp_path / "b.inp")), [0, 0, 0, 500, 0, 2000], atol=1e-4)
    assert {"FACE_49", "FACE_54", "FACE_20", "SUPPORT_1", "Z_MAX"} <= set(f.sets); near = fk.sources(part)[0]; b, e = near.faces[20][1:3]; d = N.Source.mesh(near.verts, near.tris[b:e], signed=False)(f.x[f.sets["FACE_20"] - 1]); assert np.mean(d < .02) > .85 and d.max() < 3   # a triangle that cuts an edge off has a corner on the next face
    t = np.concatenate([near.tris[slice(*near.faces[i][1:3])] for i in (49, 54)]); assert N.Source.mesh(near.verts, t, signed=False)(m.points[(k := f.sets["SUPPORT_1"] - 1)[k < len(m.points)]]).max() < .15   # but such corners are not held


def test_weight_rotation_heat_and_springs(tmp_path):
    b = fk.box(20, 10, 6); st = fk.material("Steel S235"); rho = 7.85e-9; p = tmp_path / "a.inp"
    fk.study(b, st).fix("-z").gravity((0, 0, -9.81)).export(p, 2.5); *_, react, f = solve(p); assert np.allclose(react, [0, 0, 1200 * rho * 9810], rtol=1e-4, atol=1e-6)
    fk.study(b, st).fix("-x").spin(3000, "z", (-10, 0, 0)).export(p, 2.5); *_, react, f = solve(p); assert react[0] == pytest.approx(-1200 * rho * (3000 * 2 * np.pi / 60) ** 2 * 10, rel=1e-3)
    fk.study(b, st).fix("-x", "x").fix("-y", "y").fix("-z", "z").heat(100).export(p, 2.5); u, S, *_ = solve(p); assert np.abs(S).max() < 1e-2; assert u[:, 0].max() == pytest.approx(20 * 12e-6 * 100, rel=1e-4)
    fk.study(b, st).spring("-z", 5000.).load("+z", force=(0, 0, -100)).export(p, 2.5); u, *_, f = solve(p); assert sum(k for _, d, k in f.springs if d == 3) == pytest.approx(5000, rel=1e-6); low = np.abs(f.x[:, 2] + 3) < 1e-6; assert u[low, 2].mean() == pytest.approx(-.02, rel=.02)


def test_sliding_on_a_slope_and_moved_supports(tmp_path):
    """Sliding across the axes needs equations between directions: a tilted block pulled along its own axis behaves like a straight one"""
    turn = 30; c, s_ = np.cos(np.radians(turn)), np.sin(np.radians(turn)); b = fk.box(20, 10, 6).rotate(turn, "y"); Q = np.array([[c, 0, s_], [0, 1, 0], [-s_, 0, c]]); loc = lambda p: p @ Q; end = lambda ax, up: (lambda p: up * loc(p)[:, ax] > [10, 5, 3][ax] - 1e-2); p = tmp_path / "a.inp"
    fk.study(b, "Steel S235").fix(end(0, -1), "n").fix(end(1, -1), "n").fix(end(2, -1), "n").load(end(0, 1), force=tuple(Q @ [600, 0, 0])).export(p, 2.5); u, S, *_, f = solve(p); assert len(f.equations) > 20; assert np.median(mises(S)) == pytest.approx(10, rel=5e-3); assert np.median(loc(u)[loc(f.x)[:, 0] > 9.99, 0]) == pytest.approx(20 * 10 / 210e3, rel=.02)   # the mesh blunts an edge here and there
    fk.study(b, "Steel S235").fix(end(0, -1), "n").fix(end(1, -1), "n").fix(end(2, -1), "n").fix(end(0, 1), "n", move=tuple(Q @ [.01, 0, 0])).export(p, 2.5); u, S, *_ = solve(p); assert np.median(mises(S)) == pytest.approx(210e3 * .01 / 20, rel=.02)


@quiet
def test_two_materials_and_directions(tmp_path):
    b = fk.box(20, 10, 6); left = fk.box(10, 20, 20).move(-5, 0, 0); p = tmp_path / "a.inp"; s = fk.study(b, [(left, "Steel S235"), (b, "PLA")]).fix("-x", "x").fix("-y", "y").fix("-z", "z").load("+x", force=(60, 0, 0)); s.export(p, 1.); u, *_, V, react, f = solve(p); assert len(f.materials) == 2; assert u[:, 0].max() == pytest.approx(10 / 210e3 + 10 / 3e3, rel=.03)
    A = fk.material("PLA").stiffness.copy(); A[0, 0] *= 3; A[5, 5] *= 2; fk.study(b, fk.Material("made up", density=1., matrix=tuple(A.ravel()))).fix("-x", "x").fix("-y", "y").fix("-z", "z").load("+x", force=(60, 0, 0)).export(p, 3.); u, S, *_ = solve(p); assert u[:, 0].max() == pytest.approx(20 * np.linalg.inv(A)[0, 0], rel=2e-3)
    fk.study(b, "PLA", scale=.5).fix("-x", "x").fix("-y", "y").fix("-z", "z").load("+x", force=(60, 0, 0)).export(p, 3.); assert solve(p)[0][:, 0].max() == pytest.approx(20 / 1.5e3, rel=2e-3)


def bracket_case(): part = fk.step(ROOT / "examples/step/machined_bracket.step"); return part, lambda s: s.fix((part, [49, 54])).load((part, 20), force=(0, 0, -800)), 2., 4.
def lattice_case(): return fk.gyroid(10, 2) & fk.box(20), lambda s: s.fix("-z").load("+z", force=(200, 0, -1000)), .5, 1.2
def tee_case(): return tee(), lambda s: s.fix("-x").fix("+x").load("+z", force=(0, 300, -500)), 1.5, 3.


@quiet
@pytest.mark.parametrize("case, off", [(tee_case, .03), (bracket_case, .12), (lattice_case, .04)])
def test_agrees_with_fk_study(tmp_path, case, off):
    """Two independent ways to the same answer: our solver on a grid that the surface cuts through, and tetrahedra solved by this file. Compared are the work of the loads, which measures the stiffness of the whole part, and the stresses in all elements"""
    b, on, cell, h = case(); r = on(fk.study(b, "AlSi10Mg")).solve(cell, check=False); on(fk.study(b, "AlSi10Mg")).export(tmp_path / "a.inp", h); u, S, c, V, react, f = solve(tmp_path / "a.inp"); assert V.sum() == pytest.approx(r.info["volume"], rel=.01)
    F = np.concatenate(f.load); i, d = F[:, 0].astype(int) - 1, F[:, 1].astype(int) - 1; w = r.at(f.x[i])["displacement"][np.arange(len(i)), d]; ok = np.isfinite(w); assert ok.mean() > .98; assert (F[ok, 2] * u[i, d][ok]).sum() == pytest.approx((F[ok, 2] * w[ok]).sum(), rel=off)
    q = r.at(c)["von_mises"]; ok = np.isfinite(q); a, q, w = mises(S)[ok], q[ok], V[ok]; assert np.average(a, weights=w) == pytest.approx(np.average(q, weights=w), rel=.03); assert np.sqrt(np.average((a - q) ** 2, weights=w) / np.average(q ** 2, weights=w)) < .2


# --- files
def read_msh(p): t = open(p).read(); g = lambda n: t.split(f"${n}\n")[1].split(f"$End{n}")[0].splitlines(); assert g("MeshFormat")[0] == "2.2 0 8"; X = np.array([l.split() for l in g("Nodes")[1:]], float); e = [list(map(int, l.split())) for l in g("Elements")[1:]]; assert [i[0] for i in e] == list(range(1, len(e) + 1)); names = {int(l.split()[1]): l.split('"')[1] for l in g("PhysicalNames")[1:]}; back = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]; tet = np.array([i[5:] for i in e if i[1] in (4, 11)]); return X[:, 1:], tet[:, back[:tet.shape[1]]] - 1, [(names[i[3]], np.array(i[5:]) - 1) for i in e if i[1] in (2, 9)]
def read_vol(p): l = [q.strip() for q in open(p)]; f = lambda n: (lambda i: [q.split() for q in l[i + 2:i + 2 + int(l[i + 1])]])(l.index(n)); X = np.array(f("points"), float); e = np.array(f("volumeelements"), int); names = {int(a): b for a, b in f("bcnames")}; assert l[0] == "mesh3d" and l[-1] == "endmesh"; e = e[:, 2:] - 1; tri = [(names[int(q[1])], np.array(q[5:], int) - 1) for q in f("surfaceelements")]; return X, e[:, [1, 0, 2, 3] if e.shape[1] == 4 else [1, 0, 2, 3, 4, 5, 7, 8, 6, 9]], tri
def read_bdf(p):
    X, E, sets = [], [], {}; l = open(p).read().split("BEGIN BULK\n")[1].splitlines(); i = 0
    while i < len(l):
        q = l[i]
        if q.startswith("GRID*"): X.append([float(q[40:56]), float(q[56:72]), float(l[i + 1][8:24])]); assert int(q[8:24]) == len(X) and all("." in w for w in (q[40:56], q[56:72], l[i + 1][8:24])); i += 1
        elif q.startswith("CTETRA"):
            r = [int(q[k:k + 8]) for k in range(24, len(q.rstrip("+")), 8)]
            if q.endswith("+"): i += 1; r += [int(l[i][k:k + 8]) for k in range(8, len(l[i]), 8)]
            E.append(r)
        elif q.startswith("SPC1"): sets.setdefault(int(q[8:16]), []).append(int(q[24:32]))
        i += 1
    assert l[-1] == "ENDDATA"; return np.array(X), np.array(E) - 1, sets
def read_vtu(p):
    import re
    b = open(p, "rb").read(); i = b.index(b'encoding="raw">\n_') + 17; h = b[:i].decode(); at = {m[1]: (m[0], int(m[2])) for m in re.findall(r'<DataArray type="(\w+)" Name="(\w+)".*?offset="(\d+)"', h)}; ty = {"Float64": "f8", "Int32": "i4", "Int64": "i8", "UInt8": "u1"}; g = lambda n: np.frombuffer(b, ty[at[n][0]], int(np.frombuffer(b, "u8", 1, i + at[n][1])[0]) // np.dtype(ty[at[n][0]]).itemsize, i + at[n][1] + 8); c, o, t = g("connectivity"), g("offsets"), g("types"); assert o[-1] == len(c) and len(o) == len(t) == len(g("set")); k = np.isin(t, (10, 24)); return g("Points").reshape(-1, 3), c[:o[k][-1]].reshape(k.sum(), -1), g("set")[~k]


@pytest.mark.parametrize("quadratic", [False, True])
def test_files_say_the_same(tmp_path, quadratic):
    b = fk.box(20, 10, 6) - fk.cylinder(3, 20); m = T.fea_mesh(b, 1.5, quadratic).name("bore", lambda p: np.hypot(p[:, 0], p[:, 1]) < 3.1); X = np.concatenate([m.points, m.mids]); E = m.tets if not quadratic else np.c_[m.tets, m.edges + len(m.points)]; bore = m.on(m.sets["BORE"])
    for e in ("inp", "msh", "vol", "bdf", "vtu"): m.save(tmp_path / f"a.{e}", "Steel S235")
    f = Inp(tmp_path / "a.inp"); assert np.allclose(f.x, X, atol=1e-7) and np.array_equal(f.elements[:, 1:] - 1, E); assert np.array_equal(f.sets["BORE"] - 1, bore); s = f.surfaces["BORE_F"]; k = np.array([[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]]); t = np.concatenate([E[a - 1][:, k[n - 1]] for a, n in s]); assert np.array_equal(np.unique(np.sort(t, 1), axis=0), np.unique(np.sort(m.tris[m.sets["BORE"]], 1), axis=0)); assert f.materials["MATERIAL_1"]["rho"] == pytest.approx(7.85e-9)
    x, e, tri = read_msh(tmp_path / "a.msh"); assert np.allclose(x, X, atol=1e-7) and np.array_equal(e, E); assert np.array_equal(np.unique(np.concatenate([t for n, t in tri if n == "BORE"])), bore) and len(tri) == len(m.tris)
    x, e, tri = read_vol(tmp_path / "a.vol"); assert np.allclose(x, X, atol=1e-7) and np.array_equal(e, E); assert np.array_equal(np.unique(np.concatenate([t for n, t in tri if n == "BORE"])), bore)
    if quadratic: t = np.array([t for _, t in tri]); assert np.abs(x[t[:, 3]] - (x[t[:, 1]] + x[t[:, 2]]) / 2).max() < .25 and np.abs(x[t[:, 5]] - (x[t[:, 0]] + x[t[:, 1]]) / 2).max() < .25
    x, e, sets = read_bdf(tmp_path / "a.bdf"); assert np.allclose(x, X, atol=1e-7) and np.array_equal(e, E); assert np.array_equal(np.array(sets[1]) - 1, bore)
    x, e, of = read_vtu(tmp_path / "a.vtu"); assert np.array_equal(x, X) and np.array_equal(e, E); assert (of == 0).sum() == len(m.sets["BORE"])
    m.save(tmp_path / "a.stl"); m.save(tmp_path / "a.3mf", name='a "part" & more'); q = fk.mesh(tmp_path / "a.stl").mesh(1.); assert q.volume == pytest.approx(volumes(m.points, m.tets).sum(), rel=.02); assert "3D/3dmodel.model" in zipfile.ZipFile(tmp_path / "a.3mf").namelist(); d = fk.load(tmp_path / "a.3mf").bodies[0]; assert d.mesh(1.).volume == pytest.approx(q.volume, rel=1e-3)


def test_mistakes(tmp_path):
    m = T.fea_mesh(fk.box(10), 3.); s = fk.study(fk.box(10), "PLA")
    with pytest.raises(ValueError, match="not a known kind"): m.save(tmp_path / "a.xyz")
    with pytest.raises(ValueError, match="no surface"): m.name("nowhere", lambda p: p[:, 0] > 99)
    with pytest.raises(ValueError, match="not held"): s.export(tmp_path / "a.inp")
    with pytest.raises(ValueError, match="there is no load"): s.fix("-z", "z").export(tmp_path / "a.inp")
    with pytest.raises(ValueError, match="not held completely"): s.load("+z", force=(0, 0, 1)).export(tmp_path / "a.inp", 3.)
    with pytest.raises(ValueError, match=".inp"): s.export(tmp_path / "a.msh")
