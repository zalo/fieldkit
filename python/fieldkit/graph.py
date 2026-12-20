"""The raw compute graph. Its nodes are exactly the nodes of 3MF implicit functions, so what you build is what is stored and evaluated.

Build it with operators, with NumPy or PyTorch functions, with the functions exported here, or with method calls; all make the same nodes:

    @fk.function
    def gyroid(pos: fk.Vec3, cell: float, wall: float = 1.0):
        s, c = np.sin(pos * 2 * np.pi / cell), np.cos(pos * 2 * np.pi / cell)      # torch.sin works too
        return abs(s.x * c.y + s.y * c.z + s.z * c.x) - wall

A value belongs to one point. There is no batch axis, so points cannot be mixed by accident.
"""
import inspect, math, re
import numpy as np

S, V, M, R = "scalar", "vector", "matrix", "resourceid"
ONE = "sin cos tan asin acos atan abs sqrt exp log log2 log10 cosh sinh tanh round ceil floor sign fract".split()
TWO = "addition subtraction multiplication division atan2 min max fmod mod pow".split()
# op -> input names, type of the result ("=": like the inputs), output names
OPS = {k: (("A",), "=", ("result",)) for k in ONE} | {k: (("A", "B"), "=", ("result",)) for k in TWO} | {
    "select": (("A", "B", "C", "D"), "=", ("result",)), "clamp": (("A", "min", "max"), "=", ("result",)), "dot": (("A", "B"), S, ("result",)), "cross": (("A", "B"), V, ("result",)), "length": (("A",), S, ("result",)),
    "matvecmultiplication": (("A", "B"), V, ("result",)), "transpose": (("A",), M, ("result",)), "inverse": (("A",), M, ("result",)), "constant": ((), S, ("value",)), "constvec": ((), V, ("vector",)), "constmat": ((), M, ("matrix",)),
    "constresourceid": ((), R, ("value",)), "composevector": (("x", "y", "z"), V, ("result",)), "vectorfromscalar": (("A",), V, ("result",)), "decomposevector": (("A",), S, ("x", "y", "z")),
    "composematrix": (tuple(f"m{i}{j}" for i in range(4) for j in range(4)), M, ("result",)), "matrixfromcolumns": (("A", "B", "C", "D"), M, ("result",)), "matrixfromrows": (("A", "B", "C", "D"), M, ("result",)),
    "mesh": (("pos", "mesh"), S, ("distance",)), "unsignedmesh": (("pos", "mesh"), S, ("distance",)), "beamlattice": (("pos", "beamlattice"), S, ("distance",))}
ALIAS = {"matrixvectormultiplication": "matvecmultiplication"}


class GraphError(TypeError): """The code asks for something a 3MF function cannot express."""


class Vec3: """Annotation: a vector input of a function."""
class Scalar(float): """Annotation: a scalar input of a function."""
class Mat4: """Annotation: a matrix input of a function."""


class Node:
    __slots__ = ("op", "args", "attrs", "outs", "name", "tag", "parts", "wrap")
    def __init__(s, op, args=(), attrs=None, outs=(), name=None, tag=None): s.op, s.args, s.attrs, s.outs, s.name, s.tag, s.parts, s.wrap = op, tuple(args), attrs or {}, tuple(outs), name, tag, None, None


class Cond:
    """The result of a comparison. Combine with & | ~ and use in where()."""
    def __init__(s, pick): s.pick = pick
    def __bool__(s): raise GraphError("a field value has no single truth value; use fk.where(a < b, x, y) instead of `if`")
    def __and__(s, o): return Cond(lambda x, y: s.pick(o.pick(x, y), y))
    def __or__(s, o): return Cond(lambda x, y: s.pick(x, o.pick(x, y)))
    def __invert__(s): return Cond(lambda x, y: s.pick(y, x))
    def __array_function__(s, f, types, a, k): return dispatch(f.__name__, a, k)
    def __array_ufunc__(s, f, how, *a, **k): return dispatch(f.__name__, a, k)
    @classmethod
    def __torch_function__(c, f, types, a=(), k=None): return dispatch(f.__name__, a, k or {})


def less(a, b): a, b = lift(a), lift(b); return Cond(lambda x, y: op("select", a, b, x, y))


class Ops:
    """Arithmetic and the NumPy and PyTorch protocols, shared by Value and Pack."""
    __array_priority__ = 1000
    def __add__(a, b): return op("addition", a, b)
    def __radd__(a, b): return op("addition", b, a)
    def __sub__(a, b): return op("subtraction", a, b)
    def __rsub__(a, b): return op("subtraction", b, a)
    def __mul__(a, b): return op("multiplication", a, b)
    def __rmul__(a, b): return op("multiplication", b, a)
    def __truediv__(a, b): return op("division", a, b)
    def __rtruediv__(a, b): return op("division", b, a)
    def __mod__(a, b): return op("mod", a, b)
    def __rmod__(a, b): return op("mod", b, a)
    def __pow__(a, b): return op("multiplication", a, a) if isinstance(b, (int, float)) and b == 2 else op("sqrt", a) if isinstance(b, (int, float)) and b == .5 else op("pow", a, b)
    def __rpow__(a, b): return op("pow", b, a)
    def __neg__(a): return op("multiplication", a, -1.)
    def __pos__(a): return a
    def __abs__(a): return op("abs", a)
    def __matmul__(a, b): return _matmul(a, b)
    def __rmatmul__(a, b): return _matmul(b, a)
    def __lt__(a, b): return less(a, b)
    def __le__(a, b): return ~less(b, a)
    def __gt__(a, b): return less(b, a)
    def __ge__(a, b): return ~less(a, b)
    def __bool__(s): raise GraphError("a field value has no single truth value; use fk.where(a < b, x, y) instead of `if`, and fk.maximum/minimum instead of max/min")
    def __float__(s): raise GraphError("a field value is not one number; use fk.sin, np.sin or torch.sin instead of math.sin")
    __int__ = __index__ = __float__
    def __getattr__(s, name):   # p.norm(dim=-1), a.clamp(min=0), ...
        if name.startswith("_") or name not in TABLE: raise AttributeError(f"field values have no {name!r}: it has no 3MF equivalent, or would mix points")
        return lambda *a, **k: dispatch(name, (s, *a), k)
    def __array_ufunc__(s, f, how, *a, **k): return dispatch(f.__name__ + (".reduce" if how == "reduce" else ""), a, k) if how in ("__call__", "reduce") else NotImplemented
    def __array_function__(s, f, types, a, k): return dispatch(f.__name__, a, k)
    @classmethod
    def __torch_function__(c, f, types, a=(), k=None): return dispatch(f.__name__, a, k or {})


class Value(Ops):
    """One output of a node: a scalar, a vector or a 4x4 matrix at a point."""
    __slots__ = ("node", "out", "type")
    __hash__ = object.__hash__
    def __init__(s, node, out, type): s.node, s.out, s.type = node, out, type
    def named(s, name): """Label shown in the file and in other programs."""; s.node.name = name; return s
    shape, ndim = property(lambda s: {S: (), V: (3,), M: (4, 4)}[s.type]), property(lambda s: {S: 0, V: 1, M: 2}[s.type])
    x, y, z = (property(lambda s, i=i: s._comp(i)) for i in range(3))
    def __len__(s):
        if s.type == V: return 3
        raise GraphError(f"a {s.type} has no length")
    def _comp(s, i):
        if s.type != V: raise GraphError(f"a {s.type} has no components")
        n = s.node
        if n.op == "composevector": return n.args[i]
        if n.op == "vectorfromscalar": return n.args[0]
        if n.op == "constvec" and not n.tag: return const(n.attrs["xyz"[i]])
        if n.parts is None: n.parts = {}
        d = n.parts.get(s.out) or n.parts.setdefault(s.out, Node("decomposevector", (s,), None, (("x", S), ("y", S), ("z", S)))); return Value(d, "xyz"[i], S)
    def __iter__(s): return iter((s.x, s.y, s.z))
    def __getitem__(s, k): return _index(s, tuple(s) if s.type == V else (s,), k)
    def __repr__(s): return f"<{s.type} {s.node.name or s.node.op}>"


class Pack(Ops, tuple):
    """Any other number of scalars, for example p[:2] or the hidden layer of a small neural field. Exists only while building."""
    __hash__ = tuple.__hash__
    def __new__(c, xs): return tuple.__new__(c, xs)
    shape, ndim = property(lambda s: (len(s),)), 1
    x, y = property(lambda s: tuple.__getitem__(s, 0)), property(lambda s: tuple.__getitem__(s, 1))
    def __getitem__(s, k): return _index(s, tuple(s), k)
    def __add__(a, b): return op("addition", a, b)
    def __mul__(a, b): return op("multiplication", a, b)
    def __rmul__(a, b): return op("multiplication", b, a)
    __lt__, __le__, __gt__, __ge__ = Ops.__lt__, Ops.__le__, Ops.__gt__, Ops.__ge__


def pack(xs):
    xs = [lift(x) for x in xs]; return xs[0] if len(xs) == 1 else op("composevector", *xs) if len(xs) == 3 else Pack(xs)


def _index(v, parts, k):
    k = [i for i in (k if isinstance(k, tuple) else (k,)) if i is not None]; k = k[1:] if len(k) == 2 and (k[0] is Ellipsis or k[0] == slice(None)) else k
    if len(k) == 1 and k[0] is Ellipsis: return v
    if len(k) != 1: raise GraphError(f"cannot index a single point with {tuple(k)}; use p.x or p[..., 0]")
    k = k[0]
    if isinstance(k, (int, np.integer)): return parts[k]
    return pack([parts[i] for i in (range(len(parts))[k] if isinstance(k, slice) else k)])


_learned = {}   # tensors that stand for a named parameter while a torch module is traced


def lift(v):
    """Numbers, 3-sequences, 4x4 nested sequences, arrays, tensors and bodies as graph values."""
    if isinstance(v, (Value, Pack)): return v
    if isinstance(v, (int, float, np.number)): return const(v)
    if hasattr(v, "field"): return v.field
    if id(v) in _learned: return _learned[id(v)]
    if hasattr(v, "detach"): v = v.detach().cpu().numpy()
    if isinstance(v, np.ndarray): v = v.squeeze() if v.size in (1, 3) else v; v = v.tolist()
    if isinstance(v, (int, float)): return const(v)
    if isinstance(v, (tuple, list)):
        if len(v) == 4 and all(isinstance(r, (tuple, list)) for r in v): return Value(Node("constmat", (), {"matrix": [float(c) for r in v for c in r]}, (("matrix", M),)), "matrix", M)
        if len(v) == 3 and all(isinstance(c, (int, float, np.number)) for c in v): return Value(Node("constvec", (), dict(zip("xyz", map(float, v))), (("vector", V),)), "vector", V)
        if 1 < len(v) < 4097: return pack(v)
    if hasattr(v, "X") and hasattr(v, "Z"): return lift((v.X, v.Y, v.Z))   # build123d Vector
    raise GraphError(f"cannot use a {type(v).__name__} in a graph")


def const(v): return Value(Node("constant", (), {"value": float(v)}, (("value", S),)), "value", S)
def _k(a): return a.node.attrs["value"] if a.node.op == "constant" and not a.node.tag and not a.node.name else None


def param(name, value, min=None, max=None, unit=None):
    """A named number that stays editable: in Python, after saving and loading, and with a slider in the web viewer."""
    if isinstance(value, (tuple, list, np.ndarray)): return op("composevector", *(param(f"{name}_{a}", c, min, max, unit) for a, c in zip("xyz", value)))
    tag = " ".join(["param"] + [f"{k}={v:g}" if k != "unit" else f"{k}={v}" for k, v in (("min", min), ("max", max), ("unit", unit)) if v is not None]); return Value(Node("constant", (), {"value": float(value)}, (("value", S),), name, tag), "value", S)


FOLD = {"addition": lambda a, b: a + b, "subtraction": lambda a, b: a - b, "multiplication": lambda a, b: a * b, "division": lambda a, b: a / b if b else None, "min": min, "max": max, "abs": abs, "sqrt": lambda a: math.sqrt(a) if a >= 0 else None, "sin": math.sin, "cos": math.cos}


def op(kind, *args, **attrs):
    """Add any 3MF node by name, for example op("fmod", a, b). Results of plain numbers are folded."""
    names, rule, outs = OPS[kind]; args = [lift(a) for a in args]
    if len(args) != len(names): raise GraphError(f"{kind} takes the inputs {names}")
    if any(isinstance(a, Pack) for a in args):
        n = max(len(a) for a in args if isinstance(a, Pack))
        if rule != "=" or any(isinstance(a, Pack) and len(a) != n or isinstance(a, Value) and a.type != S for a in args): raise GraphError(f"{kind} of values with different lengths")
        return pack([op(kind, *(a[i] if isinstance(a, Pack) else a for a in args)) for i in range(n)])
    if rule == "=":
        t = {a.type for a in args}
        if t == {S, V}: args = [vector(a) for a in args]
        elif len(t) > 1: raise GraphError(f"{kind} of a " + " and a ".join(sorted(t)))
    want = {"dot": V, "cross": V, "length": V, "decomposevector": V, "matrixfromcolumns": V, "matrixfromrows": V, "composevector": S, "vectorfromscalar": S, "composematrix": S, "transpose": M, "inverse": M}.get(kind)
    if want and any(a.type != want for a in args): raise GraphError(f"{kind} needs {want} inputs, got " + ", ".join(a.type for a in args))
    t = args[0].type if rule == "=" else rule
    if t == S and rule == "=":
        k = [_k(a) for a in args]
        if None not in k and kind in FOLD and (r := FOLD[kind](*k)) is not None: return const(r)
        if kind == "addition" and 0 in k: return args[k[0] == 0]
        if kind in ("subtraction", "division", "multiplication") and k[1] == (kind != "subtraction"): return args[0]
        if kind == "multiplication" and k[0] == 1: return args[1]
        if kind == "multiplication" and 0 in k: return const(0)
    if kind == "composevector" and None not in (k := [_k(a) for a in args]): return lift(k)
    if kind == "composevector" and all(a.node is args[0].node and a.out == "xyz"[i] for i, a in enumerate(args)) and args[0].node.op == "decomposevector": return args[0].node.args[0]
    return Value(Node(kind, args, attrs, tuple((o, t) for o in outs)), outs[0], t)


def vector(a, y=None, z=None):
    """A vector from three scalars, a 3-sequence, or one scalar repeated."""
    if y is not None: return op("composevector", a, y, z)
    a = lift(a); return a if a.type != S else lift([_k(a)] * 3) if _k(a) is not None else op("vectorfromscalar", a)


def _axis(k, r=()):
    ax = k.pop("axis", k.pop("dim", r[0] if r else -1)); k.pop("keepdims", None), k.pop("keepdim", None)
    if ax not in (-1, 1, (-1,), [-1], (1,), None): raise GraphError(f"reducing over axis {ax} would mix points; use axis=-1")
def _reduce(kind, xs):
    xs = list(xs); r = xs[0]
    for x in xs[1:]: r = op(kind, r, x)
    return r
def _fold(kind): return lambda a, *r, **k: (_axis(k, r), _reduce(kind, a if not isinstance(a, Value) or a.type == V else (a,)))[1]
def _pick(kind): f = _fold(kind); return lambda a, *r, **k: op(kind, a, r[0]) if r and not isinstance(r[0], (int, tuple, list)) else f(a, *r, **k)
def _norm(a, ord=None, *r, **k):
    ord = k.pop("ord", k.pop("p", ord)); _axis(k, r); a = lift(a)
    if ord not in (None, 2, "fro"): raise GraphError("only the 2-norm exists")
    return op("length", a) if isinstance(a, Value) else op("sqrt", _reduce("addition", [x * x for x in a]))
def _clip(a, lo=None, hi=None, **k):
    lo, hi = k.get("min", k.get("a_min", lo)), k.get("max", k.get("a_max", hi)); return op("min", a, hi) if lo is None else op("max", a, lo) if hi is None else op("clamp", a, lo, hi)
def _where(c, a, b, **k):
    if not isinstance(c, Cond): raise GraphError("the condition of where() has to be a comparison")
    return c.pick(a, b)
def _stack(xs, *r, **k): return pack(xs)
def _dot(a, b, *r, **k):
    a, b = (x if isinstance(x, (Value, Pack)) or getattr(x, "ndim", 1) == 2 else lift(x) for x in (a, b))
    if getattr(b, "ndim", 1) == 2 or getattr(a, "ndim", 1) == 2: return _matmul(a, b)
    return op("dot", a, b) if isinstance(a, Value) and isinstance(b, Value) and a.type == b.type == V else _reduce("addition", [x * y for x, y in zip(a, b, strict=True)])
def _matmul(a, b):
    """matrix @ vector with a 4x4 or 3x3 matrix, or row vector @ matrix as in NumPy code that treats points as rows"""
    if isinstance(a, Value) and a.type == M: return op("matvecmultiplication", a, b)
    m, v, row = (b, a, True) if isinstance(a, (Value, Pack)) else (a, b, False); m = np.asarray(m.detach().cpu() if hasattr(m, "detach") else m, float); m = m.T if row and m.ndim == 2 else m
    if m.ndim == 1: return _dot(v, m)
    if m.shape == (4, 4) and isinstance(v, Value) and v.type == V: return op("matvecmultiplication", m, v)
    return pack([_reduce("addition", [x * c for x, c in zip(v, r, strict=True) if c] or [const(0)]) for r in m.tolist()])
def _linear(x, w, b=None): r = _matmul(w, x); return r if b is None else op("addition", r, pack(b.detach().cpu().tolist()))
def _un(kind): return lambda a, *r, **k: op(kind, a)
def _bi(kind): return lambda a, b, **k: op(kind, a, b)
def _reshape(a, *s, **k):
    s = s[0] if len(s) == 1 and isinstance(s[0], (tuple, list)) else s
    if a.type == S and tuple(s) in ((-1, 1), (-1,), (1,)): return a
    raise GraphError(f"cannot reshape a point to {s}")


# every NumPy, PyTorch and method name that is understood
TABLE = {k: _un(k) for k in ONE} | {n: _un(k) for k, ns in {"asin": "arcsin", "acos": "arccos", "atan": "arctan", "abs": "absolute fabs", "round": "rint around", "transpose": "matrix_transpose", "inverse": "inv linalg_inv"}.items() for n in ns.split()}
TABLE |= {n: _bi(k) for k, ns in {"addition": "add __add__ __radd__", "subtraction": "subtract sub __sub__", "multiplication": "multiply mul __mul__ __rmul__", "division": "divide true_divide div __truediv__", "atan2": "arctan2 atan2", "min": "minimum fmin", "max": "maximum fmax",
          "fmod": "fmod", "mod": "remainder mod __mod__", "pow": "power pow float_power __pow__", "cross": "cross linalg_cross"}.items() for n in ns.split()}
TABLE |= {"__rsub__": lambda a, b: op("subtraction", b, a), "rsub": lambda a, b, **k: op("subtraction", b, a), "__rdiv__": lambda a, b: op("division", b, a), "__rtruediv__": lambda a, b: op("division", b, a), "__rpow__": lambda a, b: op("pow", b, a), "reciprocal": lambda a: 1. / a,
          "negative": lambda a: -a, "neg": lambda a: -a, "positive": lambda a: a, "square": lambda a: a * a, "relu": lambda a, *r, **k: op("max", a, 0.), "clamp_min": lambda a, m: op("max", a, m), "clamp_max": lambda a, m: op("min", a, m), "leaky_relu": lambda a, s=.01, *r: op("max", a, a * s),
          "sigmoid": lambda a: 1. / (1. + op("exp", -a)), "softplus": lambda a, b=1, *r: op("log", 1. + op("exp", a * b)) / b, "frac": lambda a: op("fmod", a, 1.), "exp2": lambda a: op("pow", 2., a), "log1p": lambda a: op("log", a + 1.), "hypot": lambda a, b: op("sqrt", a * a + b * b), "heaviside": lambda a, b: where(a < 0, 0., where(0 < a, 1., b)),
          "deg2rad": lambda a: a * (math.pi / 180), "radians": lambda a: a * (math.pi / 180), "rad2deg": lambda a: a * (180 / math.pi), "degrees": lambda a: a * (180 / math.pi), "lerp": lambda a, b, t: a + (b - a) * t,
          "norm": _norm, "linalg_norm": _norm, "linalg_vector_norm": _norm, "vector_norm": _norm, "vecdot": _dot, "linalg_vecdot": _dot, "dot": _dot, "inner": _dot, "sum": _fold("addition"), "prod": _fold("multiplication"), "amax": _pick("max"), "amin": _pick("min"), "max": _pick("max"), "min": _pick("min"),
          "maximum.reduce": _fold("max"), "minimum.reduce": _fold("min"), "add.reduce": _fold("addition"), "multiply.reduce": _fold("multiplication"), "clip": _clip, "clamp": _clip, "where": _where, "stack": _stack, "column_stack": _stack, "hstack": lambda xs: pack([y for x in xs for y in (x if isinstance(x, Pack) or x.type == V else (x,))]),
          "concatenate": lambda xs, *r, **k: TABLE["hstack"](xs), "cat": lambda xs, *r, **k: TABLE["hstack"](xs), "unbind": lambda a, *r, **k: tuple(a), "matmul": _matmul, "__matmul__": _matmul, "__rmatmul__": lambda a, b: _matmul(b, a), "mv": _matmul, "linear": _linear, "reshape": _reshape, "view": _reshape, "squeeze": lambda a, *r, **k: a, "unsqueeze": lambda a, *r, **k: a,
          "less": less, "lt": less, "__lt__": less, "less_equal": lambda a, b: ~less(b, a), "le": lambda a, b: ~less(b, a), "__le__": lambda a, b: ~less(b, a), "greater": lambda a, b: less(b, a), "gt": lambda a, b: less(b, a), "__gt__": lambda a, b: less(b, a), "greater_equal": lambda a, b: ~less(a, b), "ge": lambda a, b: ~less(a, b), "__ge__": lambda a, b: ~less(a, b),
          "logical_and": lambda a, b: a & b, "logical_or": lambda a, b: a | b, "logical_not": lambda a: ~a, "bitwise_and": lambda a, b: a & b, "bitwise_or": lambda a, b: a | b, "invert": lambda a: ~a, "zeros_like": lambda a, **k: lift([0.] * 3) if a.type == V else const(0), "ones_like": lambda a, **k: lift([1.] * 3) if a.type == V else const(1), "float": lambda a: a, "to": lambda a, *r, **k: a, "contiguous": lambda a: a}


def dispatch(name, a, k):
    f = TABLE.get(name)
    if f is None: raise GraphError(f"{name}() has no 3MF equivalent, or would mix points")
    k = {q: v for q, v in k.items() if q not in ("out", "dtype", "casting", "where") or v is not None and q == "where"}; return f(*a, **k)


# --- the same names as plain functions; numbers give graph constants
sin, cos, tan, asin, acos, atan, sqrt, exp, log, log2, log10, sinh, cosh, tanh, round_, ceil, floor, sign, fract = (_un(k) for k in "sin cos tan asin acos atan sqrt exp log log2 log10 sinh cosh tanh round ceil floor sign fract".split())
atan2, minimum, maximum, fmod, mod, power, cross, dot, norm, clip, where = _bi("atan2"), _bi("min"), _bi("max"), _bi("fmod"), _bi("mod"), _bi("pow"), _bi("cross"), _dot, _norm, _clip, _where
def mix(a, b, t): """a at t = 0, b at t = 1"""; a = lift(a); return a + (b - a) * t


class Function:
    """A named, reusable graph with typed inputs and outputs. Calling it inside another graph adds one functioncall node."""
    def __init__(s, name, inputs, outputs, doc=None): s.name, s.inputs, s.outputs, s.__doc__ = name, inputs, outputs, doc   # inputs: [(name, type, default)], outputs: {name: Value}
    def __call__(s, *a, **k): r = s.call(a, k); return next(iter(r.values())) if len(r) == 1 else r
    def bind(s, a, k):
        names = [n for n, *_ in s.inputs]
        if len(a) > len(names) or set(k) - set(names): raise GraphError(f"{s.name}({', '.join(names)}) was called with {len(a)} positional arguments and {sorted(k)}")
        got = dict(zip(names, a)) | k; r = []
        for n, t, d in s.inputs:
            if n not in got and d is None: raise GraphError(f"{s.name}() needs {n!r}")
            v = lift(got.get(n, d)); v = vector(v) if t == V and v.type == S else v
            if v.type != t: raise GraphError(f"{n!r} of {s.name}() has to be a {t}, not a {v.type}")
            r.append(v)
        return r
    def call(s, a, k, kind="functioncall", extra=(), attrs=None):
        outs = [(n, v.type) for n, v in s.outputs.items()] if kind == "functioncall" else [("vector", V), ("gradient", V), ("magnitude", S)] if kind == "functiongradient" else [("result", S)]
        n = Node(kind, s.bind(a, k) + [lift(e) for e in extra], {"fn": s} | (attrs or {}), outs); return {o: Value(n, o, t) for o, t in outs}
    def gradient(s, *a, step=1e-3, **k):
        """Unit direction, gradient and its length by central differences: works for meshes and images as well."""
        o, i = next((n for n, v in s.outputs.items() if v.type == S), None), next((n for n, t, _ in s.inputs if t == V), None); return s.call(a, k, "functiongradient", (step,), {"scalaroutput": o, "vectorinput": i})
    def __repr__(s): return f"<function {s.name}({', '.join(n for n, *_ in s.inputs)})>"


_TYPES = {Vec3: V, Scalar: S, float: S, int: S, Mat4: M, "Vec3": V, "Scalar": S, "float": S, "int": S, "Mat4": M, "fk.Vec3": V, "fk.Scalar": S, "fk.Mat4": M}


def function(f=None, *, name=None, output="result"):
    """Decorator: trace a Python function once into a named 3MF function. Annotate vector inputs with fk.Vec3; everything else is a scalar.
    Return one value, or a dict of named values."""
    if f is None: return lambda g: function(g, name=name, output=output)
    ins, vals = [], []
    for p in inspect.signature(f).parameters.values():
        t = _TYPES.get(p.annotation, V if p.annotation is p.empty and p.name in ("p", "pos", "position") else S if p.annotation is p.empty else None)
        if t is None: raise GraphError(f"annotation of {p.name!r} has to be fk.Vec3, float or fk.Mat4")
        ins.append((p.name, t, None if p.default is p.empty else p.default)); vals.append(Value(Node("input", (), None, ((p.name, t),), p.name), p.name, t))
    r = f(*vals); r = r if isinstance(r, dict) else {output: r}; return Function(name or getattr(f, "__name__", "function").strip("<>"), ins, {k: _whole(v) for k, v in r.items()}, f.__doc__)


def _whole(v):
    v = lift(v)
    if isinstance(v, Pack): raise GraphError(f"a function cannot return {len(v)} loose scalars; return a dict of named values")
    return v


pos = Value(Node("input", (), None, (("pos", V),), "pos"), "pos", V)
"""The point being evaluated. Every body and field that is not inside an @fk.function is written in terms of it."""


def order(outs):
    """Nodes needed for some values, inputs of a node before the node."""
    seen, r, st = set(), [], [(v.node, 0) for v in reversed(list(outs))]
    while st:
        n, done = st.pop()
        if done: r.append(n); continue
        if id(n) in seen: continue
        seen.add(id(n)); st.append((n, 1)); st.extend((a.node, 0) for a in reversed(n.args) if id(a.node) not in seen)
    return r


def rebuild(outs, f):
    """Copy of a graph in which f(node, new args) may return a replacement {output: Value}."""
    new = {}
    for n in order(outs):
        a = [new[id(v.node)][v.out] for v in n.args]; r = f(n, a)
        if r is None:
            if all(x is y for x, y in zip(a, n.args)): r = {o: Value(n, o, t) for o, t in n.outs}
            elif n.op == "decomposevector": r = dict(zip("xyz", a[0]))
            elif n.op in OPS and not n.name: v = op(n.op, *a); r = {n.outs[0][0]: v}
            else: m = Node(n.op, a, n.attrs, n.outs, n.name, n.tag); r = {o: Value(m, o, t) for o, t in n.outs}
        new[id(n)] = r
    return [new[id(v.node)][v.out] for v in outs]


def at(v, q):
    """The same field evaluated at another position, itself a function of pos."""
    return rebuild([v], lambda n, a: {"pos": q} if n.op == "input" and n.name == "pos" else None)[0]


def inline(v):
    """Replace function calls by the called graphs."""
    def go(n, a):
        if n.op != "functioncall" or not n.attrs["fn"].outputs: return None
        f = n.attrs["fn"]; env = {i[0]: x for i, x in zip(f.inputs, a)}; r = rebuild(list(f.outputs.values()), lambda m, b: {m.name: env[m.name]} if m.op == "input" else go(m, b)); return dict(zip(f.outputs, r))
    return rebuild([v], go)[0]


def gradient(v, step=1e-3):
    """Gradient of a scalar field with respect to pos. Exact where the graph is made of formulas; central differences where it uses meshes, images or beams."""
    v = lift(v)
    if any(n.op in ("mesh", "unsignedmesh", "beamlattice", "functiongradient", "normalizedistance") or n.op == "functioncall" and not n.attrs["fn"].outputs or n.op == "functioncall" and _opaque(n.attrs["fn"]) for n in order([v])): return Function("field", [("pos", V, None)], {"result": v}).gradient(pos, step=step)["gradient"]
    v = inline(v); D = {}; zero = const(0)
    def el(f, *xs):   # elementwise rule on scalars or vectors; xs are (value, derivative) pairs
        return [None if all(d[k] is None for _, d in xs) else f(*[x for x, _ in xs], *[d[k] for _, d in xs]) for k in range(3)]
    mul, add = (lambda a, b: None if a is None or b is None else a * b), (lambda a, b, s=1: b if a is None and s == 1 else a if b is None else -b if a is None else a + b if s == 1 else a - b)
    one = {"sin": lambda a: op("cos", a), "cos": lambda a: -op("sin", a), "tan": lambda a: 1. / (op("cos", a) * op("cos", a)), "asin": lambda a: 1. / sqrt(1. - a * a), "acos": lambda a: -1. / sqrt(1. - a * a), "atan": lambda a: 1. / (1. + a * a), "abs": lambda a: op("sign", a), "sqrt": lambda a: .5 / maximum(sqrt(a), 1e-12), "exp": lambda a: op("exp", a), "log": lambda a: 1. / a,
           "log2": lambda a: 1.4426950408889634 / a, "log10": lambda a: .4342944819032518 / a, "cosh": lambda a: op("sinh", a), "sinh": lambda a: op("cosh", a), "tanh": lambda a: 1. - op("tanh", a) * op("tanh", a), "fract": lambda a: 1.}
    for n in order([v]):
        a, k = n.args, n.op; d = [D[id(x.node)].get(x.out, [None] * 3) for x in a]; r = [None] * 3
        if k == "input": r = [lift([float(i == j) for j in range(3)]) for i in range(3)] if n.name == "pos" else r
        elif k in one: g = one[k](a[0]) if any(x is not None for x in d[0]) else None; r = [mul(x, g) for x in d[0]]
        elif k in ("addition", "subtraction"): r = [add(x, y, 1 if k == "addition" else -1) for x, y in zip(*d)]
        elif k == "multiplication": r = [add(mul(x, a[1]), mul(y, a[0])) for x, y in zip(*d)]
        elif k == "division": r = [None if x is None and y is None else x / a[1] if y is None else add(x, mul(y, a[0] / a[1]), -1) / a[1] for x, y in zip(*d)]
        elif k in ("min", "max"): c = (a[0], a[1]) if k == "min" else (a[1], a[0]); r = [None if x is None and y is None else op("select", *c, *((lift((0., 0., 0.)) if a[0].type == V else zero) if q is None else q for q in (x, y))) for x, y in zip(*d)]
        elif k == "select": r = [None if x is None and y is None else op("select", a[0], a[1], *(op("vectorfromscalar", zero) if q is None and a[2].type == V else zero if q is None else q for q in (x, y))) for x, y in zip(d[2], d[3])]
        elif k == "clamp": z = lift((0., 0., 0.)) if a[0].type == V else zero; r = [None if x is y is w is None else op("select", a[0], a[1], z if y is None else y, op("select", a[2], a[0], z if w is None else w, z if x is None else x)) for x, y, w in zip(*d)]
        elif k == "atan2": q = a[0] * a[0] + a[1] * a[1]; r = [None if x is None and y is None else add(mul(x, a[1]), mul(y, a[0]), -1) / maximum(q, 1e-20) for x, y in zip(*d)]
        elif k in ("mod", "fmod"): r = d[0]
        elif k == "pow": r = [None if x is None and y is None else add(mul(x, a[1] * op("pow", a[0], a[1] - 1.)), mul(y, v0 * op("log", a[0]))) for x, y in zip(*d) for v0 in [Value(n, n.outs[0][0], n.outs[0][1])]]
        elif k == "dot": r = [None if x is None and y is None else add(None if x is None else op("dot", x, a[1]), None if y is None else op("dot", y, a[0])) for x, y in zip(*d)]
        elif k == "length": me = Value(n, "result", S); r = [None if x is None else op("dot", x, a[0]) / maximum(me, 1e-12) for x in d[0]]
        elif k == "cross": r = [None if x is None and y is None else add(None if x is None else op("cross", x, a[1]), None if y is None else op("cross", a[0], y)) for x, y in zip(*d)]
        elif k == "composevector": r = [None if all(x[i] is None for x in d) else op("composevector", *(zero if x[i] is None else x[i] for x in d)) for i in range(3)]
        elif k == "vectorfromscalar": r = [None if x is None else op("vectorfromscalar", x) for x in d[0]]
        elif k == "decomposevector": D[id(n)] = {c: [None if x is None else x._comp(i) for x in d[0]] for i, c in enumerate("xyz")}; continue
        elif k == "matvecmultiplication": r = [None if x is None else op("matvecmultiplication", a[0], x) - op("matvecmultiplication", a[0], (0., 0., 0.)) for x in d[1]]
        elif any(x is not None for q in d for x in q) and k not in ("round", "ceil", "floor", "sign"): raise GraphError(f"no derivative for {k}")
        D[id(n)] = {n.outs[0][0]: r}
    return op("composevector", *(zero if x is None else x for x in D[id(v.node)][v.out]))


def _opaque(f): return not f.outputs or any(n.op in ("mesh", "unsignedmesh", "beamlattice", "functiongradient", "normalizedistance") or n.op == "functioncall" and _opaque(n.attrs["fn"]) for n in order(f.outputs.values()))


def params(outs):
    """{name: node} of every parameter below some values, called functions included"""
    r, seen = {}, set()
    def go(vs):
        for n in order(vs):
            if n.tag and n.tag.startswith("param"): r.setdefault(n.name, n)
            f = n.attrs.get("fn")
            if f is not None and id(f) not in seen: seen.add(id(f)); go(f.outputs.values())
    go(list(outs)); return r


def param_info(n): d = dict(x.split("=", 1) for x in n.tag.split()[1:] if "=" in x); return {"value": n.attrs["value"]} | {k: float(d[k]) for k in ("min", "max") if k in d} | ({"unit": d["unit"]} if "unit" in d else {})


# --- evaluation with NumPy or PyTorch; the compiled evaluator in native.py is the fast path, this one gives gradients and a second opinion
def run(xp, outs, env, values=None):
    """Evaluate values with the functions of numpy or torch. env: {input name: array}, values: {parameter name: number or tensor}"""
    T = xp.__name__ == "torch"; num = (lambda v: xp.as_tensor(v, dtype=xp.float64)) if T else (lambda v: xp.asarray(v, float)); g = lambda *n: next(getattr(xp, k) for k in n if hasattr(xp, k)); values = values or {}; bc = xp.broadcast_tensors if T else xp.broadcast_arrays
    F = {k: g(k) for k in "sin cos tan abs exp log log2 log10 cosh sinh tanh ceil floor sign".split()} | {"asin": g("asin", "arcsin"), "acos": g("acos", "arccos"), "atan": g("atan", "arctan"), "atan2": g("atan2", "arctan2"), "sqrt": (lambda a: xp.sqrt(xp.clamp(a, min=1e-30))) if T else xp.sqrt, "round": lambda a: xp.sign(a) * xp.floor(abs(a) + .5), "addition": lambda a, b: a + b, "subtraction": lambda a, b: a - b, "multiplication": lambda a, b: a * b, "division": lambda a, b: a / b,
         "min": xp.minimum, "max": xp.maximum, "fmod": xp.fmod, "mod": xp.remainder, "pow": lambda a, b: a ** b, "fract": lambda a: a - xp.floor(a), "select": lambda a, b, c, d: xp.where(a < b, c, d), "clamp": lambda a, lo, hi: xp.maximum(lo, xp.minimum(a, hi)), "dot": lambda a, b: (a * b).sum(-1), "length": lambda a: F["sqrt"]((a * a).sum(-1)), "inverse": xp.linalg.inv, "transpose": lambda a: xp.swapaxes(a, -1, -2),
         "cross": lambda a, b: xp.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1], a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2], a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], -1), "matvecmultiplication": lambda a, b: (a[..., :3, :3] @ b[..., None])[..., 0] + a[..., :3, 3], "vectorfromscalar": lambda a: xp.stack([a, a, a], -1), "composevector": lambda *a: xp.stack(tuple(bc(*a)), -1), "composematrix": lambda *a: xp.stack(tuple(bc(*a)), -1).reshape(*bc(*a)[0].shape, 4, 4)}
    val = {}
    def ref(v): return env[v.out] if v.node.op == "input" else val[id(v.node), v.out]
    for n in order(outs):
        k, a = n.op, n.attrs
        if k == "input": continue
        x = [ref(v) for v in n.args] if k != "constresourceid" else []
        if k == "constant": r = num(values[n.name]) if n.tag and n.name in values else num(a["value"])
        elif k == "constvec": r = num([a[c] for c in "xyz"])
        elif k == "constmat": r = num(a["matrix"]).reshape(4, 4)
        elif k == "constresourceid": r = a["value"]
        elif k == "decomposevector": val[id(n), "x"], val[id(n), "y"], val[id(n), "z"] = x[0][..., 0], x[0][..., 1], x[0][..., 2]; continue
        elif k in ("functioncall", "functiongradient", "normalizedistance"):
            f = a["fn"]; e = {i[0]: v for i, v in zip(f.inputs, x)}
            if not f.outputs: val.update({(id(n), o): v for o, v in _pixels(xp, f, x[0]).items()}); continue
            if k == "functioncall": rs = run(xp, list(f.outputs.values()), e, values); val.update({(id(n), o): v for o, v in zip(f.outputs, rs)}); continue
            h, o, i = x[-1], f.outputs[a["scalaroutput"]], a["vectorinput"]; D = xp.stack([(run(xp, [o], e | {i: e[i] + num([float(q == j) for j in range(3)]) * h}, values)[0] - run(xp, [o], e | {i: e[i] - num([float(q == j) for j in range(3)]) * h}, values)[0]) / (2 * h) for q in range(3)], -1); m = F["length"](D); u = xp.maximum(m, num(1e-8))
            if k == "normalizedistance": val[id(n), "result"] = run(xp, [o], e, values)[0] / u
            else: val[id(n), "gradient"], val[id(n), "magnitude"], val[id(n), "vector"] = D, m, D / u[..., None]
            continue
        elif k in ("mesh", "unsignedmesh", "beamlattice"): r = _oracle(xp, x[1], k, x[0])
        elif k in ("matrixfromcolumns", "matrixfromrows"): q = xp.stack(tuple(bc(*x)), -1 if k == "matrixfromcolumns" else -2); z = xp.zeros_like(q[..., :1, :1]); r = xp.concatenate if not T else xp.cat; m = r([r([q[..., :3, :3], q[..., :3, 3:] if k == "matrixfromcolumns" else 0 * q[..., :3, :1]], -1), r([0 * q[..., :1, :3] if k == "matrixfromcolumns" else q[..., 3:, :3], z + 1], -1)], -2); r = m
        elif T and k in ("min", "max", "clamp", "select", "atan2", "fmod", "mod"): r = F[k](*bc(*x)) if k != "select" else F[k](*x)
        else: r = F[k](*x) if n.args and all(v.type == n.args[0].type for v in n.args) or k in ("matvecmultiplication",) else F[k](*x)
        val[id(n), n.outs[0][0]] = r
    return [ref(v) for v in outs]


def _oracle(xp, source, kind, p):
    """Distance to a mesh or beam lattice from the compiled evaluator, with its gradient for torch."""
    f = lambda q: source.distance(np.asarray(q, "f4").reshape(-1, 3), kind).reshape(q.shape[:-1]).astype(float)
    if xp.__name__ != "torch": return f(p)
    q = p.detach().cpu().numpy(); d = f(q); h = 1e-3 * max(1e-3, float(np.ptp(q))); g = np.stack([(f(q + np.eye(3)[i] * h) - f(q - np.eye(3)[i] * h)) / (2 * h) for i in range(3)], -1); return xp.as_tensor(d) + ((p - p.detach()) * xp.as_tensor(g)).sum(-1)


def _pixels(xp, image, p):
    """The outputs of an image stack from the compiled evaluator, with their gradients for torch."""
    if xp.__name__ != "torch": return image.sample(p)
    q = p.detach().cpu().numpy(); r = image.sample(q); h = 1e-3; g = [(image.sample(q + np.eye(3)[i] * h), image.sample(q - np.eye(3)[i] * h)) for i in range(3)]; D = {o: np.stack([(a[o] - b[o]) / (2 * h) for a, b in g], -1) for o in r}
    return {o: xp.as_tensor(v) + ((p - p.detach())[..., None, :] * xp.as_tensor(D[o]) if v.ndim == q.ndim else (p - p.detach()) * xp.as_tensor(D[o])).sum(-1) for o, v in r.items()}


def from_torch(f, name=None):
    """A 3MF function from a PyTorch function or nn.Module of points. Scalar nn.Parameters become editable parameters."""
    if not hasattr(f, "named_parameters"): return function(f, name=name or f.__name__)
    try:
        for n, p in f.named_parameters():
            if p.ndim == 0: _learned[id(p)] = param(n.replace(".", "_"), p.item())
        r = f(Value(Node("input", (), None, (("pos", V),), "pos"), "pos", V)); return Function(name or type(f).__name__, [("pos", V, None)], {"result": _whole(r)} if not isinstance(r, dict) else {k: _whole(v) for k, v in r.items()}, f.__doc__)
    finally: _learned.clear()


def to_torch(f):
    """An nn.Module computing a body, field or function of pos. Its parameters are the parameters of the graph, so designs can be fitted with torch.optim."""
    import torch
    outs = f.outputs if isinstance(f, Function) else {"result": lift(f)}; ps = params(outs.values()); over = getattr(f, "values", {})
    class Field(torch.nn.Module):
        def __init__(s): super().__init__(); s.params = torch.nn.ParameterDict({k: torch.nn.Parameter(torch.tensor(over.get(k, n.attrs["value"]), dtype=torch.float64)) for k, n in ps.items()})
        def forward(s, p, **k): r = run(torch, list(outs.values()), {"pos": p.to(torch.float64)} | {i: torch.as_tensor(v, dtype=torch.float64) for i, v in k.items()}, dict(s.params)); r = [torch.broadcast_to(v, p.shape[:-1] + v.shape[v.ndim - o.ndim:]) if v.ndim < p.ndim - 1 + o.ndim else v for v, o in zip(r, outs.values())]; return r[0] if len(r) == 1 else dict(zip(outs, r))
    return Field()


# --- to and from the function records of a 3MF document
_ID = re.compile(r"\W")


def to_record(f, rid, fid):
    """JSON record of a function. rid(source) gives the resource id of a mesh, fid(function) of a called function."""
    ids, by, nodes, used = {}, {}, [], set(); names = {n for n, *_ in f.inputs}
    def ref(v):
        if v.node.op != "input": return ids[id(v.node)] + "." + v.out
        if v.out not in names: raise GraphError(f"function {f.name!r} uses {v.out!r}, which is not one of its inputs; pass it as an argument")
        return "inputs." + v.out
    def add(op_, a, args, outs, name=None, tag=None):
        key = None if tag else (op_, repr(a), tuple(args), name)
        if key in by: return by[key]
        base = _ID.sub("_", name or "").strip("_") or op_; i = base if name and base not in used and base != "inputs" else None; k = 1 if not name else 2
        while i is None: c = f"{base}_{k}"; k += 1; i = c if c not in used else None
        used.add(i); n = {"op": op_, "id": i}
        if name and name != i: n["name"] = name
        if tag: n["tag"] = tag
        if a: n["attrs"] = a
        if args: n["in"] = [list(x) for x in args]
        n["out"] = [list(o) for o in outs]; nodes.append(n)
        if key: by[key] = i
        return i
    for n in order(f.outputs.values()):
        if n.op == "input": continue
        a, k = dict(n.attrs), n.op
        if "fn" in a:
            g = a.pop("fn"); c = add("constresourceid", {"value": fid(g)}, (), (("value", R),), g.name + "_id"); args = [("functionID", R, c + ".value")] + [(m, v.type, ref(v)) for m, v in zip([i[0] for i in g.inputs] + ["step"], n.args)]
        else:
            if k == "constresourceid": a = {"value": rid(a["value"])}
            args = [(m, v.type, ref(v)) for m, v in zip(OPS[k][0], n.args)]
        ids[id(n)] = add(k, a, args, n.outs, n.name, n.tag)
    return {"id": fid(f), "kind": "function", "name": f.name, "in": [[n, t] for n, t, _ in f.inputs], "nodes": nodes, "out": [[o, v.type, ref(v)] for o, v in f.outputs.items()]}


def from_record(r, source, callee):
    """Function from a JSON record; source(id) gives meshes, callee(id) functions. Accepts forward references and unconnected inputs, which occur in real files."""
    vals = {"inputs." + i[0]: Value(Node("input", (), None, ((i[0], i[1]),), i[0]), i[0], i[1]) for i in r["in"]}; nodes = {n["id"]: n for n in r["nodes"]}; state = {}
    zero = {S: lambda: const(0), V: lambda: lift([0.] * 3), M: lambda: lift([[0.] * 4] * 4), R: lambda: None}
    def make(n):
        k = ALIAS.get(n["op"], n["op"]); a = dict(n.get("attrs", {})); ins = {i[0]: vals[i[2]] if i[2] in vals else zero[i[1]]() for i in n.get("in", [])}; outs = [(o[0], o[1]) for o in n["out"]]; canon = None
        if k in ("functioncall", "functiongradient", "normalizedistance"):
            i = ins.pop("functionID"); g = callee(i.node.attrs["value"] if not isinstance(i.node.attrs["value"], tuple) else i.node.attrs["value"][1]); args = [ins[m] if m in ins else zero[t]() for m, t, _ in g.inputs] + ([ins["step"]] if k != "functioncall" else []); a["fn"] = g
        elif k in OPS:
            names, _, canon = OPS[k]; args = [ins[m] if m in ins else const(0) for m in names]
            if k == "constresourceid": a = {"value": ("id", int(a["value"]))}
            if k in ("mesh", "unsignedmesh", "beamlattice") and "objectid" in a: args[1] = Value(Node("constresourceid", (), {"value": ("id", int(a.pop("objectid")))}, (("value", R),)), "value", R)
            if k in ("mesh", "unsignedmesh", "beamlattice"): q = args[1].node.attrs["value"]; args[1] = Value(Node("constresourceid", (), {"value": source(q[1] if isinstance(q, tuple) else q)}, (("value", R),)), "value", R)
            if len(canon) == 1 and outs: outs = [(canon[0], outs[0][1])] if len(outs) == 1 else outs
        else: raise GraphError(f"unknown node {n['op']!r} in function {r['name']!r}")
        if k == "constmat": a = {"matrix": list(a["matrix"])}
        name = n.get("name") if k == "constant" and n.get("tag") else n.get("name", n["id"]); name = None if not n.get("tag") and re.fullmatch(re.escape(k) + r"_\d+|" + k, name or "") else name or n["id"]
        m = Node(k, args, a, outs, name, n.get("tag"))
        for o in n["out"]: vals[n["id"] + "." + o[0]] = Value(m, canon[0] if canon and len(canon) == 1 else o[0], o[1])
    for first in r["nodes"]:
        st = [(first, 0)]
        while st:
            n, done = st.pop()
            if done: make(n); state[n["id"]] = 2; continue
            if n["id"] in state:
                if state[n["id"]] == 1 and st and st[-1][1] == 0: pass
                continue
            state[n["id"]] = 1; st.append((n, 1))
            for i in n.get("in", []):
                q = nodes.get(i[2].split(".")[0])
                if q is not None and q["id"] not in state: st.append((q, 0))
                elif q is not None and state[q["id"]] == 1: raise GraphError(f"function {r['name']!r} has a loop at {q['id']!r}")
    return Function(r["name"], [(i[0], i[1], None) for i in r["in"]], {o[0]: vals[o[2]] for o in r["out"] if o[2] in vals})


def to_python(f):
    """Editable Python source for a function and everything it calls."""
    out, done = ["import fieldkit as fk\n"], {}; BIN = {"addition": "+", "subtraction": "-", "multiplication": "*", "division": "/", "mod": "%"}; ann = {S: "float", V: "fk.Vec3", M: "fk.Mat4"}; FN = {"min": "minimum", "max": "maximum", "pow": "power", "length": "norm", "round": "round_", "abs": "abs", "clamp": "clip"}
    def py(s): s = _ID.sub("_", s).strip("_") or "f"; return "_" + s if s[0].isdigit() else s
    def emit(g):
        if id(g) in done: return done[id(g)]
        for n in order(g.outputs.values()):
            if n.attrs.get("fn") is not None: emit(n.attrs["fn"])
        name = base = py(g.name); k = 2
        while name in done.values(): name = f"{base}_{k}"; k += 1
        done[id(g)] = name
        if not g.outputs: out.append(f"{name} = ...   # image from the file: doc.functions[{g.name!r}]\n"); return name
        nodes = [n for n in order(g.outputs.values()) if n.op != "input"]; uses = {}; var, body, taken = {}, [], {i[0] for i in g.inputs}
        for n in nodes:
            for a in n.args: uses[id(a.node)] = uses.get(id(a.node), 0) + (3 if n.op == "decomposevector" else 1)
        def r(v):
            n = v.node
            if n.op == "input": return v.out
            multi = n.op == "decomposevector"; return var[id(n)] + ("." + v.out if multi else f"[{v.out!r}]" if n.op in ("functioncall", "functiongradient") and len(n.outs) > 1 else "")
        for n in nodes:
            a, k = [r(v) for v in n.args], n.op
            if k == "constant": i = param_info(n) if n.tag and n.tag.startswith("param") else None; s = f"fk.param({n.name!r}, {', '.join([repr(i.pop('value'))] + [f'{q}={w!r}' for q, w in i.items()])})" if i else f"{n.attrs['value']!r}"; s = f"({s})" if s[0] == "-" else s
            elif k == "constvec": s = f"fk.lift(({', '.join(repr(n.attrs[c]) for c in 'xyz')}))"
            elif k == "constmat": m = n.attrs["matrix"]; s = f"fk.lift({[m[i:i + 4] for i in (0, 4, 8, 12)]})"
            elif k == "decomposevector": var[id(n)] = a[0]; continue
            elif k == "constresourceid": s = f"doc.sources[{getattr(n.attrs['value'], 'name', n.attrs['value'])!r}]"
            elif k in BIN and any(x.node.op != "constant" for x in n.args): s = f"({a[0]} {BIN[k]} {a[1]})"
            elif k == "select": s = f"fk.where({a[0]} < {a[1]}, {a[2]}, {a[3]})"
            elif k == "composevector": s = f"fk.vector({', '.join(a)})"
            elif k == "vectorfromscalar": s = f"fk.vector({a[0]})"
            elif k == "functioncall": s = f"{done[id(n.attrs['fn'])]}({', '.join(a)})"
            elif k in ("functiongradient", "normalizedistance"): s = f"{done[id(n.attrs['fn'])]}.{'gradient' if k == 'functiongradient' else 'normalized'}({', '.join(a[:-1])}, step={a[-1]})"
            elif k == "abs": s = f"abs({a[0]})"
            elif k not in BIN and k in OPS and (k in ONE + TWO or k in ("length", "dot", "cross", "clamp")): s = f"fk.{FN.get(k, k)}({', '.join(a)})"
            else: s = f"fk.op({k!r}, {', '.join(a)})"
            if (uses.get(id(n), 0) <= 1 or k == "constant" and not n.tag) and len(s) < 70 and not n.name: var[id(n)] = s; continue
            b = v = py(n.name or {"functioncall": n.attrs["fn"].name if "fn" in n.attrs else k}.get(k, k)); j = 2
            while v in taken or v in done.values() or v in ("fk", "abs"): v = f"{b}_{j}"; j += 1
            taken.add(v); var[id(n)] = v; body.append(f"    {v} = {s}")
        o = [f"{k!r}: {r(v)}" for k, v in g.outputs.items()]; ret = r(next(iter(g.outputs.values()))) if len(o) == 1 else "{" + ", ".join(o) + "}"; key = f"(output={next(iter(g.outputs))!r})" if len(o) == 1 and next(iter(g.outputs)) != "result" else ""
        out.append(f"@fk.function{key}\ndef {name}({', '.join(f'{n}: {ann[t]}' + (f' = {d!r}' if d is not None and not isinstance(d, Ops) else '') for n, t, d in g.inputs)}):\n" + "\n".join(body + [f"    return {ret}"]) + "\n"); return name
    emit(f); return "\n".join(out)
