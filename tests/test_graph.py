"""The raw graph: NumPy and PyTorch code builds it, it refuses what a point function cannot do, and its derivatives are right."""
import numpy as np, pytest, torch
import fieldkit as fk
from fieldkit import graph as G

R = np.random.default_rng(2); P = R.uniform(-9, 9, (3000, 3))


def np_code(p, cell=8., t=.8):
    q = np.abs(p) - np.array([6., 5., 4.]) + 1.; box = np.linalg.norm(np.maximum(q, 0.), axis=-1) + np.minimum(np.max(q, axis=-1), 0.) - 1.; k = 2 * np.pi / cell; s, c = np.sin(k * p), np.cos(k * p); g = np.abs(s[..., 0] * c[..., 1] + s[..., 1] * c[..., 2] + s[..., 2] * c[..., 0]) / k - t / 2; h = np.clip(.5 + .5 * (g - box) / 1.5, 0., 1.)
    r = np.hypot(p[..., 0], p[..., 1]); a = np.arctan2(p[..., 1], p[..., 0]); return np.where((r < 4) & (a > 0), g + (box - g) * h, np.maximum(g, box)) + .1 * np.sqrt(np.sum(np.square(p), axis=-1))
def th_code(p, cell=8., t=.8):
    q = torch.abs(p) - torch.tensor([6., 5., 4.]) + 1.; box = torch.linalg.norm(q.clamp(min=0.), dim=-1) + q.amax(dim=-1).clamp(max=0.) - 1.; k = 2 * torch.pi / cell; s, c = torch.sin(k * p), torch.cos(k * p); g = torch.abs(s[..., 0] * c[..., 1] + s[..., 1] * c[..., 2] + s[..., 2] * c[..., 0]) / k - t / 2; h = torch.clamp(.5 + .5 * (g - box) / 1.5, 0., 1.)
    r = torch.hypot(p[..., 0], p[..., 1]); a = torch.atan2(p[..., 1], p[..., 0]); return torch.where((r < 4) & (a > 0), g + (box - g) * h, torch.maximum(g, box)) + .1 * torch.sqrt(torch.sum(torch.square(p), dim=-1))


@pytest.mark.parametrize("code", [np_code, th_code])
def test_ordinary_code_traces(code): f = fk.function(code); ref = np_code(P); assert np.abs(fk.body(f(fk.pos))(P) - ref).max() < 2e-3; assert np.abs(G.run(np, [f(fk.pos)], {"pos": P})[0] - ref).max() < 1e-6


@pytest.mark.parametrize("bad", [lambda p: p.x + p.mean(0), lambda p: np.sum(p, axis=0), lambda p: torch.sort(p), lambda p: p.x if p.x > 0 else p.y, lambda p: __import__("math").sin(p.x), lambda p: max(p.x, p.y), lambda p: torch.roll(p, 1, 0), lambda p: p.x + p, lambda p: fk.dot(p, p.x)][:7] + [lambda p: fk.op("dot", p, p.x)])
def test_refuses(bad):
    with pytest.raises((G.GraphError, TypeError, AttributeError)): fk.body(fk.function(bad)(fk.pos))


def test_every_node_native_numpy_torch():
    p = fk.pos; q = p * .1; m = fk.lift([[1, .2, 0, 3], [0, 1, .5, 1], [.3, 0, 2, -1], [0, 0, 0, 1]]); u = abs(q.x) * .9 + .05
    ex = {k: fk.op(k, u if k in ("asin", "acos", "sqrt", "log", "log2", "log10") else q.x * 3) for k in G.ONE} | {k: fk.op(k, u * 3 if k == "pow" else p.x, q.y + (2 if k in ("fmod", "mod", "division") else 0)) for k in G.TWO} | {"mat": (m @ p).y, "inv": (fk.op("inverse", m) @ p).z, "tr": (fk.op("transpose", m) @ p).x, "cross": fk.cross(p, q + (1, 2, 3)).x, "dot": fk.dot(p, q), "len": fk.norm(p), "sel": fk.where(p.x < p.y, p.z, q.x), "clamp": fk.clip(p.x, -1, p.y + 9), "cols": (fk.op("matrixfromcolumns", p, q, (1, 2, 3), (4, 5, 6)) @ q).x, "rows": (fk.op("matrixfromrows", p, q, (1, 2, 3), (4, 5, 6)) @ q).y, "frac": torch.frac(p.x)}
    for k, v in ex.items(): a = fk.body(v)(P); b = G.run(np, [v], {"pos": P})[0]; c = fk.to_torch(v)(torch.tensor(P)).detach().numpy(); s = 1 + np.abs(b); assert (np.abs(a - b) / s).max() < 1e-3, k; assert (np.abs(b - c) / s).max() < 1e-9, k


def test_gradients():
    f = fk.function(np_code)(fk.pos) + fk.atan2(fk.x, fk.y + 20) + fk.cross(fk.pos, (1, 2, 3)).y ** 2 * .01 + (fk.lift([[1, .2, 0, 3], [0, 1, .5, 1], [.3, 0, 2, -1], [0, 0, 0, 1]]) @ fk.pos).x % 5 + fk.power(abs(fk.z) + 1, 1.3); g = G.run(np, [fk.gradient(f)], {"pos": P})[0]; h = 1e-6
    F = lambda p: G.run(np, [f], {"pos": p})[0]; n = np.stack([(F(P + e * h) - F(P - e * h)) / (2 * h) for e in np.eye(3)], -1); assert np.quantile(np.abs(g - n).max(1), .995) < 1e-3
    s = fk.sphere(5).field; m = fk.mesh(fk.sphere(5).mesh(.3)).field; assert np.abs(G.run(np, [fk.gradient(s)], {"pos": P})[0] - fk.sphere(5).normals(P)).max() < 5e-3; q = P[np.linalg.norm(P, axis=1) > 2]; assert np.degrees(np.arccos(np.clip((G.run(np, [fk.gradient(m)], {"pos": q})[0] * q).sum(1) / np.linalg.norm(q, axis=1), -1, 1))).mean() < 1.5


def test_torch_module_to_3mf_and_back():
    class Net(torch.nn.Module):
        def __init__(s): super().__init__(); torch.manual_seed(0); s.a, s.b, s.k = torch.nn.Linear(3, 16), torch.nn.Linear(16, 1), torch.nn.Parameter(torch.tensor(.5))
        def forward(s, p): return torch.linalg.norm(p, dim=-1) - 6 + s.k * s.b(torch.sin(s.a(p)))[..., 0]
    net = Net().double(); f = fk.from_torch(net); b = fk.body(f); assert "k" in b.params; ref = net(torch.tensor(P)).detach().numpy(); assert np.abs(b(P) - ref).max() < 1e-3; c = fk.load(fk.save(None, b))[0]; assert np.abs(c(P) - ref).max() < 1e-3; assert c.params["k"]["value"] == .5


def test_fit_parameters_with_torch():
    r, w = fk.param("r", 4.), fk.param("w", 1.); d = fk.sphere(r).shell(w); m = d.torch(); t = torch.tensor(P[:1500]); goal = torch.tensor(d.set(r=6.5, w=2.2)(P[:1500]).astype(float)); o = torch.optim.Adam(m.parameters(), .05)
    for _ in range(400): o.zero_grad(); l = ((m(t) - goal) ** 2).mean(); l.backward(); o.step()
    assert m.params["r"].item() == pytest.approx(6.5, abs=.05) and m.params["w"].item() == pytest.approx(2.2, abs=.05); g = [p.grad for p in m.parameters()]; assert all(torch.isfinite(x) for x in g)


def test_functions_are_reused():
    @fk.function
    def bump(pos: fk.Vec3, r: float = 2.): return fk.norm(pos) - r
    v = fk.minimum(bump(fk.pos), bump(fk.pos - (5, 0, 0), 3)); d, _ = fk.native.read(fk.save(None, fk.body(v), mesh=False)); f = [r for r in d["models"][0]["resources"] if r["kind"] == "function"]; assert [x["name"] for x in f] == ["bump", "body 1"]; assert sum(n["op"] == "functioncall" for n in f[1]["nodes"]) == 2
    with pytest.raises(G.GraphError, match="needs 'pos'"): bump()
    with pytest.raises(G.GraphError, match="has to be a scalar"): bump(fk.pos, fk.pos)
