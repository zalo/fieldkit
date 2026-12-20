"""Samples of the web viewer that promise something a picture cannot prove"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    old = sys.argv; sys.argv = ["web_samples.py", str(tmp_path_factory.mktemp("designs"))]
    try: s = importlib.util.spec_from_file_location("web_samples_checked", ROOT / "examples/web_samples.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
    finally: sys.argv = old


@pytest.mark.parametrize("values", [{}, dict(cell=10, wall=.6, port=3), dict(cell=10, wall=2, port=7), dict(cell=20, wall=.6, port=7), dict(cell=20, wall=2, port=3)])
def test_exchanger_keeps_its_fluids_apart(samples, values):
    """Fill the empty space from each port: both ports of a fluid are linked, and nothing leads to the other fluid"""
    from scipy.ndimage import label
    parts = [b.set(**{k: v for k, v in values.items() if k in b.params}) for b in samples.exchanger(parts=True)]; h = .4   # less than the thinnest wall, so that no step can cross it
    ax = [np.arange(-e, e, h) for e in (58, 23, 34)]; G = np.meshgrid(*ax, indexing="ij"); P = np.stack(G, -1).reshape(-1, 3).astype("f4"); solid, hot, cold = (b.tape()(P)[:, 0].reshape(G[0].shape) for b in parts)
    space, _ = label((solid > 0) & ((hot < 0) | (cold < 0))); at = lambda *p: space[tuple(int(np.argmin(abs(a - c))) for a, c in zip(ax, p))]; a, b, c, d = at(-50, 0, 0), at(50, 0, 0), at(23, 0, 26), at(-23, 0, -26)
    assert min(a, b, c, d) > 0 and a == b and c == d and a != c
    assert (space == a)[abs(G[0]) < 15].mean() > .05 and (space == c)[abs(G[0]) < 15].mean() > .05   # both reach the core
