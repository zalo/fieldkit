"""Fields from data: values at scattered points (sensors, simulation nodes, test results) and values on a regular grid. The result is an ordinary field, so it can
drive a wall thickness, a cell size, an offset or a colour, and it is stored in the 3MF as an image stack that other programs can read."""
import ctypes as C
import numpy as np
from . import native as N
from .graph import Value, vector
from .source import volume

METHODS = {"nearest": 0, "average": 1, "linear": 2}
N.L.fk_scatter.restype = N.L.fk_fill.restype = None


def _box(within, points, margin):
    if within is None: lo, hi = points.min(0), points.max(0)
    elif hasattr(within, "extent"): lo, hi = within.extent()
    else: lo, hi = (np.asarray(v, float) for v in within)
    return lo - margin, hi + margin


def field_from_points(points, values, method="linear", near=16, smooth=0., voxel=None, within=None, name="data"):
    """A field that passes through values given at scattered points.

    points   (n, 3) array, or the path of a CSV file with a header line whose first three columns are x, y, z
    values   (n,) numbers or (n, 3) vectors; the name of a column when points is a file
    method   "linear"   a plane fitted to the `near` nearest points: smooth, exact for linear data (the default)
             "average"  average of the `near` nearest points, weighted by distance
             "nearest"  value of the nearest point
    smooth   for noisy data: distance over which values are evened out
    voxel    size of the samples that are stored; default: half the usual distance between points, but at most 2 million samples
    within   body or (low corner, high corner) to cover; default: the box of the points. Beyond it the field keeps its value at the border.

    ramp() turns the result into sizes:   wall = fk.ramp(stress, 20, 180, 0.6, 2.4)"""
    if isinstance(points, (str, bytes)) or hasattr(points, "__fspath__"):
        with open(points, encoding="utf-8-sig") as o: cols = [c.strip().strip('"') for c in o.readline().split(",")]
        want = [values] if isinstance(values, str) else list(values); bad = [c for c in want if c not in cols]
        if len(cols) < 4 or bad: raise ValueError(f"no column {bad[0]!r}; the file has {', '.join(cols[3:])}" if bad and len(cols) > 3 else "the file needs a header line and columns x, y, z and at least one value")
        t = np.genfromtxt(points, delimiter=",", skip_header=1, encoding="utf-8-sig", ndmin=2); points = t[:, :3]; values = t[:, [cols.index(c) for c in want]]; name = want[0] if name == "data" else name
    p, f = np.array(points, float).reshape(-1, 3), np.array(values, float); f = f.reshape(len(f), -1); ok = np.isfinite(p).all(1)
    if len(p) != len(f): raise ValueError(f"{len(p)} points but {len(f)} values")
    if f.shape[1] not in (1, 3): raise ValueError("values have to be numbers or vectors of 3")
    if method not in METHODS: raise ValueError(f"method has to be one of {', '.join(METHODS)}, not {method!r}")
    ok &= np.isfinite(f).all(1); p, f = p[ok], f[ok]
    if not len(p): raise ValueError("there are no points with finite values")
    if voxel is None:
        from scipy.spatial import cKDTree
        d = cKDTree(p).query(p, 2)[0][:, 1] if len(p) > 1 else np.ones(1); d = d[d > 0]; voxel = .5 * float(np.median(d)) if len(d) else 1.
    lo, hi = _box(within, p, 0); size = np.maximum(hi - lo, voxel); voxel = max(voxel, float(np.prod(size) / 2e6) ** (1 / 3), float(size.max()) / 1000); n = np.maximum(np.ceil(size / voxel - 1e-6).astype(int) + 1, 2); mid = (lo + hi) / 2; b = np.array([mid - n * voxel / 2, mid + n * voxel / 2])   # samples lie on the border of the box
    p, f = np.ascontiguousarray(p), np.ascontiguousarray(f); out = np.empty((n[2], n[1], n[0], f.shape[1]), "f4"); N.L.fk_scatter(N.U64(len(p)), f.shape[1], N.ptr(p), N.ptr(f), N.ptr(b), N.ptr(n.astype("i4")), METHODS[method], int(near), C.c_double(smooth), N.ptr(out)); return _values(out, b, name)


def field_from_grid(values, lo, hi, name="data"):
    """A field from numbers [i, j, k] or vectors [i, j, k, 3] on a regular grid: the first sample lies at the corner lo, the last one at hi. Linear in between, constant outside."""
    v = np.asarray(values, "f4"); v = v[..., None] if v.ndim == 3 else v; lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    if v.ndim != 4 or v.shape[3] not in (1, 3): raise ValueError("values have to be an array [i, j, k] or [i, j, k, 3]")
    n = np.array(v.shape[:3]); h = (hi - lo) / np.maximum(n - 1, 1); h = np.where(n > 1, h, 1.); return _values(v.transpose(2, 1, 0, 3), np.array([lo - h / 2, hi + h / 2]), name)


def _values(a, b, name): r = volume(a, b[0], b[1], name); return r[0] if len(r) == 1 else vector(*r)
