"""Solves the equations of study.py and optimize.py on a graphics card, through WebGPU: pip install "fieldkit[gpu]" is all it takes (Vulkan, Metal or DirectX 12).

    fk.graphics()        # name of the card, or None
    fk.use_gpu(False)    # never;  True: for every size of problem;  None, the default: where it saves time

The grid, the loads and the evaluation stay in the core. Only the iteration runs on the card, in single precision; rounding does not add up, because the residual is computed
afresh twice on the way. The shaders are those of the browser (js/shaders.js writes solver.wgsl). Whatever goes wrong on the card, the processor carries on from there."""
import ctypes as C
import os
import re
import warnings
from pathlib import Path
import numpy as np
from . import native as N

L = N.L; L.fk_gpu_guess.restype = C.c_double; L.fk_gpu_size.restype = C.c_uint64
for _n in ("fk_gpu_info", "fk_gpu_level", "fk_gpu_coarse", "fk_gpu_rhs"): getattr(L, _n).restype = None
STEPS, BLOCK, LOCAL = 4008, 6144, 11 ** 3 * 12   # record of a load case; bytes of a block of a vector, and of its local copy with one more layer
FIRST, LATER = 150_000, 30_000   # cells from which a card is worth it: when it has to be started for one solution, which takes about a second, and when it runs already or has many to solve
_state = {"on": {"0": False, "1": True}.get(os.environ.get("FIELDKIT_GPU", ""), None), "card": None, "tried": False}


def use_gpu(on=None):
    """Whether studies and optimisations use the graphics card. None: from about 150 thousand cells (30 thousand in an optimisation, or once the card is running), if it is a separate card or an Apple chip. True: always, also on an integrated chip. False: never. The environment variable FIELDKIT_GPU=0 or 1 does the same."""
    if on is not False and not _state["card"]: _state["tried"] = False   # try again after a failure
    _state["on"] = on
    if on and not _card(): raise N.FieldkitError(f"no graphics card can be used: {_state.get('why')}")


def graphics():
    """Name of the graphics card that studies can use, or None"""
    c = _card(); return c.name if c else None


def _card():
    if not _state["tried"]:
        _state["tried"] = True; _state["card"] = None
        try: _state["card"] = _Card()
        except ImportError: _state["why"] = 'the package wgpu is missing (pip install "fieldkit[gpu]")'
        except Exception as e: _state["why"] = str(e).split("\n")[0] or type(e).__name__
    return _state["card"]


def wanted(cells, many=False):
    """The card if a problem of this size should go there, else None"""
    on = _state["on"]
    if on is False or on is None and cells < (LATER if many or _state["card"] else FIRST): return None
    c = _card(); return c if c and (on or c.fast) else None


def solve(grid, loads, slot=0, tol=1e-4, most=1000, many=False):
    """Solves for right sides from Grid.rhs() into slots slot, slot + 1 ... -> work of every load, 0 where the processor has to finish it, or None when it has to do everything. The caller compares that with the energy, or asks fk_gpu_check. many: keep the memory of the card for the next time"""
    c = wanted(grid.info["cells"], many)
    if not c: return None
    try: ok = c.solve(grid, loads, slot, tol, min(most, 1990), many); return ok
    except Exception as e:
        rest(); _state["card"] = None; _state["why"] = str(e).split("\n")[0]; warnings.warn(f"the graphics card gave up, the processor goes on: {_state['why']}", stacklevel=3); return None


def rest():
    """Free the memory of the card"""
    if _state["card"]:
        try: _state["card"].free()
        except Exception: pass


class _Card:
    def __init__(s):
        import wgpu
        a = wgpu.gpu.request_adapter_sync(power_preference="high-performance")
        if a is None or a.info["adapter_type"] == "CPU": raise N.FieldkitError("there is only software rendering here")
        i = a.info; s.w, s.name = wgpu, i["device"] or i["description"]; s.fast = i["adapter_type"] == "DiscreteGPU" or i["backend_type"] == "Metal"; big = {k: a.limits[k] for k in ("max-storage-buffer-binding-size", "max-buffer-size")}; s.top = min(*big.values(), 2 ** 32 - 4); s.most = a.limits["max-compute-workgroups-per-dimension"]
        s.d = a.request_device_sync(required_limits=big); s.q = s.d.queue; B = wgpu.BufferUsage; s.S, s.U = B.STORAGE | B.COPY_DST | B.COPY_SRC, B.UNIFORM | B.COPY_DST
        text = (Path(__file__).parent / "solver.wgsl").read_text(encoding="utf-8"); parts = re.split(r"^//// (\w+)\n", text, flags=re.M)[1:]; size = 64 if i["vendor_id"] == 0x1002 else 256
        s.p = {k: s.d.create_compute_pipeline(layout="auto", compute={"module": s.d.create_shader_module(code=c.replace("const WG = 256u;", f"const WG = {size}u;")), "entry_point": "main"}) for k, c in zip(parts[::2], parts[1::2])}; s.layout = {}; s.key, s.own, s.V = None, [], []
    def free(s):
        for b in s.own: b.destroy()
        s.key, s.own, s.V = None, [], []
    def buffer(s, n, usage=None): b = s.d.create_buffer(size=(int(n) + 3) // 4 * 4 or 1024, usage=usage or s.S); s.own.append(b); return b   # never larger than asked for: shaders take sizes from the length of `blocks`
    def group(s, p, i, e):
        if (p, i) not in s.layout: s.layout[p, i] = s.p[p].get_bind_group_layout(i)
        return s.d.create_bind_group(layout=s.layout[p, i], entries=[{"binding": b, "resource": {"buffer": v}} for b, v in e.items()])
    def put(s, b, a):
        if a.nbytes: s.q.write_buffer(b, 0, a)
    def uniform(s, *v, t="f4"): a = np.array(v, t); b = s.buffer(a.nbytes, s.U); s.put(b, a); return b

    def matrix(s, g, cases):
        """Takes the levels of a Grid after build() -> load cases that fit at a time, 0 if none does"""
        n = L.fk_gpu_levels(g.p); info = np.zeros((n, 13))
        for i in range(n): L.fk_gpu_info(g.p, i, N.ptr(info[i]))
        if not n or info[0, 0] > s.most or max((info[:, 2] * 256).max(), info[-1, 6] ** 2 * 4) > s.top: return 0
        K = min(cases, int(s.top // ((info[0, 0] + 1) * LOCAL))); key = K, *(tuple(v[[0, 1, 2, 3, 4, 6, 12]]) for v in info)
        if not K: return 0
        new = key != s.key
        if new: s.free()
        for i, (nb, nc, nq, ns, ng, _, nd, hx, hy, hz, vol, top, nm) in enumerate(info):
            nb, nc, nq, ns, ng, nd, nm = map(int, (nb, nc, nq, ns, ng, nd, nm)); a = {k: np.zeros(n, t) for k, n, t in (("blocks", nb * 64, "i4"), ("cells", nc * 4, "u4"), ("quads", nq * 64, "f4"), ("springs", ns * 136, "f4"), ("ghost", ng * 1536, "f4"), ("dinv", (nb + 1) * 3072, "f4"), ("mats", nm * 36, "f4"))}
            L.fk_gpu_level(g.p, i, *map(N.ptr, a.values())); D = a["mats"].reshape(nm, 2, 3, 2, 3); M = np.zeros((nm, 2, 2, 3, 4), "f4"); M[..., :3] = D.transpose(0, 1, 3, 4, 2); a["mats"] = M
            if new: l = {k: s.buffer(v.nbytes) for k, v in a.items()}; l.update({k: s.buffer((nb + 1) * BLOCK * K) for k in "xbrd"}); l.update(n=nb, unknowns=nd, T=s.buffer((nb + 1) * LOCAL * K), L=s.uniform(1 / hx, 1 / hy, 1 / hz, vol), c=[s.uniform(0, 0, 0, 0) for _ in range(2)]); s.V.append(l)
            l = s.V[i]
            for k, v in a.items(): s.put(l[k], v)
            if i == n - 1: break
            lo = top / 30; th, de = (top + lo) / 2, (top - lo) / 2; sg = th / de; rn = 1 / (2 * sg - 1 / sg)   # Chebyshev smoothing as on the CPU, two steps over the range top / 30 .. top
            for b, v in zip(l["c"], ((1 / th, 0, 0, 0), (1 / th, rn / sg, 2 * rn / de, 0))): s.put(b, np.array(v, "f4"))
        e = s.V[-1]; nd = e["unknowns"]; inv, dof = np.empty(nd * nd, "f4"), np.empty(nd, "u4"); L.fk_gpu_coarse(g.p, N.ptr(inv), N.ptr(dof))
        if new: e["inv"], e["dof"], e["nu"] = s.buffer(inv.nbytes), s.buffer(dof.nbytes), s.uniform(nd, (e["n"] + 1) * 1536, 0, 0, t="u4"); s._lists(K)
        s.put(e["inv"], inv); s.put(e["dof"], dof); s.key = key; return K

    def _lists(s, K):
        """The dispatches of one step, see js/solver.js"""
        V = s.V; F, last = V[0], V[-1]; n = s.n = F["n"]; F.update({k: s.buffer((n + 1) * BLOCK * K) for k in ("p", "q", "sol", "base", "hold")}); parts, s.Q = s.buffer(n * 4 * K), s.buffer(STEPS * 4 * K); down, up = [], []
        def app(l, u): return s.p["apply"], l["n"], s.group("apply", 0, dict(enumerate(l[k] for k in ("blocks", "cells", "quads", "springs", "ghost", "mats", "L", "T")))), s.group("apply", 1, {0: l[u]})
        def node(l, p, *e, **k): v = {i: l[q] if isinstance(q, str) else q for i, q in enumerate(e)}; v.update({int(a[1:]): b for a, b in k.items()}); return s.p[p], l["n"], s.group(p, 0, {0: l["blocks"], 1: l["T"], 2: l["dinv"]}), s.group(p, 1, v)
        for i, l in enumerate(V):
            if i: down.append(node(l, "restrict", "b", V[i - 1]["r"], _8=V[i - 1]["blocks"]))
            if l is last: down.append((s.p["coarse"], -(-l["unknowns"] // 64), s.group("coarse", 0, {0: l["inv"], 1: l["dof"], 2: l["b"], 3: l["x"], 4: l["nu"]}))); break
            more = [app(l, "d"), node(l, "step", "x", "d", "r", _8=l["c"][1])]; down += [node(l, "init", "b", "x", "d", "r", _8=l["c"][0]), *more, app(l, "x"), node(l, "left", "b", "r")]; up = [node(l, "prolong", "x", V[i + 1]["x"], _8=V[i + 1]["blocks"]), app(l, "x"), node(l, "again", "b", "x", "d", "r", _8=l["c"][0]), *more] + up
        sums = [(s.p["reduce"], 1, s.group("reduce", 0, {0: parts, 1: s.Q, 2: s.uniform(n, k, 0, 0, t="u4")})) for k in (0, 1)]
        s.step = down + up + [node(F, "dotrz", "b", "x", parts), sums[0], node(F, "dir", "x", "p", _9=s.Q), app(F, "p"), node(F, "dotpq", "p", "q", parts), sums[1], node(F, "move", "p", "q", "sol", "b", _9=s.Q)]; s.fresh = [app(F, "sol"), node(F, "fresh", "base", "b", "sol", "hold")]
    def run(s, e, lists, k):
        p = e.begin_compute_pass(); was = None
        for l in lists:
            for q, n, *g in l:
                if q is not was: p.set_pipeline(q); was = q
                for i, b in enumerate(g): p.set_bind_group(i, b)
                p.dispatch_workgroups(n, k)
        p.end()
    def read(s, b, k, m): return np.frombuffer(s.q.read_buffer(b, 0, m * k), "f4").reshape(k, -1)

    def solve(s, g, loads, slot, tol, most, many):
        try:
            K = s.matrix(g, len(loads)); return sum((s._some(g, loads[i:i + K], slot + i, tol, most) for i in range(0, len(loads), K)), []) if K else None
        finally:
            if not many: s.free()
    def _some(s, g, loads, slot, tol, most):
        """The same steps and the same end as Fem.solve in native/fk/solve.h, for several load cases at a time"""
        k, n, F = len(loads), s.n, s.V[0]; b = np.zeros((k, n + 1, 1536), "f4"); x = np.zeros_like(b); energy = np.zeros(k); known = False
        for i, v in enumerate(loads): b[i, :n] = v.reshape(n, 1536); w = L.fk_gpu_guess(g.p, slot + i, N.ptr(b[i]), N.ptr(x[i])); energy[i] = max(w, 0); known |= w > 0
        e = s.d.create_command_encoder()
        for v in (F["sol"], F["p"], s.Q): e.clear_buffer(v)
        s.q.submit([e.finish()]); s.put(F["b"], b); s.put(F["base"], b); part = 0
        if known: s.put(F["sol"], x)
        def take(h):   # adds a part of the solution to what the core has, in double precision
            nonlocal part
            v = s.read(F[h], k, (n + 1) * BLOCK)
            for i in range(k): work[i] += float(np.vdot(v[i], b[i])); good[i] &= bool(L.fk_gpu_set(g.p, slot + i, N.ptr(v[i]), part, int(steps[i]), C.c_double(err[i])))
            part += 1
        gain = [[] for _ in loads]; first, work = np.zeros(k), [0.] * k; done, good, end = np.zeros(k, bool), np.ones(k, bool), np.zeros(k, bool); err, best = np.ones(k), np.ones(k); steps, last = np.zeros(k, int), np.zeros(k, int); sent = 0
        # the residual is computed afresh whenever a case has come down to one of these errors. Then rounding does not add up
        marks = [1e-2] + [1e-4] * (tol < 1.01e-4); level = np.zeros(k, int); renew = known
        while not done.all() and sent < most:
            due = [i for i in range(k) if not done[i] and level[i] < len(marks) and err[i] < marks[level[i]]]
            if due or renew:
                e = s.d.create_command_encoder(); s.run(e, [s.fresh], k); s.q.submit([e.finish()]); take("hold"); renew = False
                for i in range(k):
                    if done[i] or level[i] and i in due: s.q.write_buffer(s.Q, i * STEPS * 4, np.zeros(1, "f4"))   # start again from the steepest way down: the last residual says nothing about this one
                    while level[i] < len(marks) and err[i] < 5 * marks[level[i]]: level[i] += 1
            e = s.d.create_command_encoder(); s.run(e, [s.step] * 6, k); s.q.submit([e.finish()]); seen, sent = sent, sent + 6; q = s.read(s.Q, k, STEPS * 4)
            for i in np.nonzero(~done)[0]:
                for j in range(seen, sent):
                    rz, a = float(q[i, 8 + 2 * j]), float(q[i, 9 + 2 * j]); steps[i] = j + 1
                    if not (rz > 0 and a > 0): done[i] = True; break
                    first[i] = max(first[i], rz); gain[i].append(a); energy[i] += a; err[i] = (sum(gain[i][-5:]) / energy[i]) ** .5
                    if err[i] < .9 * best[i]: best[i], last[i] = err[i], j
                    if len(gain[i]) >= 5 and err[i] < tol and rz < tol * tol * max(first[i], energy[i]) or a < 1e-24 * energy[i]: done[i] = end[i] = True; break
                    if j - last[i] > 150: done[i] = True; break   # it does not get on: the processor has more digits
        take("sol"); return [w if a and b else 0. for w, a, b in zip(work, good, end)]
