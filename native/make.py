"""Builds the native parts. pip calls this by itself; run it by hand after changing C++ code in a checkout.

    python native/make.py          the core for Python (native/libfieldkit.so) and the engine for exact CAD distances (native/libbrepsdf.so)
    python native/make.py wasm     the core for the browser (js/fieldkit.wasm); needs `pip install ziglang`

A C++20 compiler that is installed is used if it can build the core: $CXX, g++, clang++ or c++. Otherwise, and always on Windows, it is zig,
which pip fetches for the build (the PyPI package `ziglang`). The libraries are called .so on every system; the loader does not mind.

As a PEP 517 build backend this module adds only one thing to setuptools: it asks for ziglang when no compiler was found."""
import functools, os, platform, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
FLAGS = ["-O3", "-fPIC", "-fvisibility=hidden", "-fno-math-errno", "-fno-trapping-math"]
# what the core needs and older standard libraries lack: C++20, and text to double (not in Apple's library)
PROBE = """#include <atomic>
#include <bit>
#include <charconv>
#include <concepts>
#include <cstdio>
#include <span>
#include <thread>
int main() { double v = 0; const char s[] = "1.5"; auto r = std::from_chars(s, s + 3, v); std::thread t([&] { v += std::popcount(3u); }); t.join(); if (r.ec != std::errc() || v != 3.5) return 1;
#if defined(__x86_64__)
  __builtin_cpu_init(); puts(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && __builtin_cpu_supports("bmi2") ? "v3" : "base");
#else
  puts("base");
#endif
}
"""


def versions():
    """(version of the package, number of the interface between core and bindings), from the one file that states them"""
    t = (ROOT / "python/fieldkit/_version.py").read_text(encoding="utf-8"); return re.search(r'^version = "(.+?)"', t, re.M)[1], int(re.search(r"^core = (\d+)", t, re.M)[1])


def defines(): v, c = versions(); return [f'-DFIELDKIT_VERSION="{v}"', f"-DFIELDKIT_CORE={c}"]


def _run(cmd, **k): return subprocess.run([str(c) for c in cmd], capture_output=True, text=True, errors="replace", **k)


def _try(cxx, tmp):
    """Flags for this processor if a compiler can build and run the probe, else None"""
    f, o = Path(tmp) / "probe.cpp", Path(tmp) / "probe.exe"; f.write_text(PROBE)
    if _run([*cxx, "-std=c++20", "-O1", f, "-o", o, *_threads()]).returncode: return None
    r = _run([o]); return None if r.returncode else ["-march=x86-64-v3"] if r.stdout.strip() == "v3" else []


def _threads(): return ["-lpthread"] if sys.platform.startswith("linux") else []


@functools.cache
def compiler():
    """(C++ compiler, C compiler, flags for the processor), or None when only zig can do it"""
    own = os.environ.get("CXX", "").split(); names = [own] if own else [] if sys.platform == "win32" or os.environ.get("FIELDKIT_ZIG") else [["g++"], ["clang++"], ["c++"]]
    for c in names:
        if not shutil.which(c[0]): continue
        with tempfile.TemporaryDirectory() as tmp:
            try: a = _try(c, tmp)
            except OSError: a = None
        if a is not None: return c, os.environ.get("CC", "").split() or [re.sub(r"clang\+\+", "clang", re.sub(r"g\+\+", "gcc", c[0]) if "clang" not in c[0] else c[0]) if c[0] != "c++" else "cc"], a


def _zig():
    try: import ziglang  # noqa: F401
    except ImportError: raise SystemExit("No C++20 compiler was found that can build fieldkit. Install g++ 11 or clang 16, or `pip install ziglang`.") from None
    return [sys.executable, "-m", "ziglang"]


def _tools(tmp):
    c = compiler()
    if c: return c[0], c[1], c[2], dict(os.environ), []
    z = _zig(); env = dict(os.environ); env.setdefault("ZIG_GLOBAL_CACHE_DIR", str(Path(tmp) / "zig")); env.setdefault("ZIG_LOCAL_CACHE_DIR", str(Path(tmp) / "zig-local")); fast = []
    if platform.machine().lower() in ("x86_64", "amd64"):
        f = Path(tmp) / "empty.cpp"; f.write_text(""); has = _run([*z, "c++", "-march=native", "-dM", "-E", f], env=env).stdout   # what this processor can do
        if all(f"#define __{k}__ 1" in has for k in ("AVX2", "FMA", "BMI2", "F16C")): fast = ["-march=x86_64_v3"]
    return [*z, "c++"], [*z, "cc"], fast, env, ["-s"]


def _must(cmd, env):
    r = _run(cmd, env=env)
    if r.returncode: raise SystemExit(f"{' '.join(map(str, cmd))}\n{r.stdout}{r.stderr}")


def _packing(fk): d = fk / "libdeflate/lib"; return [d / n for n in ("deflate_compress.c", "deflate_decompress.c", "crc32.c", "utils.c")]


def build(core, exact):
    """Compile both libraries to the given paths. The exact engine is optional: fieldkit works without it, except for engine="exact" and "bricks"."""
    fk = HERE / "fk"; core, exact = Path(core), Path(exact); core.parent.mkdir(parents=True, exist_ok=True); exact.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor() as pool:
        cxx, cc, fast, env, tail = _tools(tmp); print(f"fieldkit: compiling the core with {' '.join(map(str, cxx[-3:]))} {' '.join(fast)}", flush=True)
        obj = lambda f: Path(tmp) / f"{f.parent.name}_{f.stem}.o"; c = _packing(fk) + [fk / f"libdeflate/lib/{a}/cpu_features.c" for a in ("x86", "arm")]; jobs = [pool.submit(_must, [*cc, "-O3", "-fPIC", "-fvisibility=hidden", "-c", f, "-o", obj(f)], env) for f in c]
        main = Path(tmp) / "capi.o"; jobs.append(pool.submit(_must, [*cxx, *FLAGS, *fast, "-std=c++20", *defines(), "-c", fk / "capi.cpp", "-o", main], env))
        def exactly():
            r = _run([*cxx, "-O3", "-ffast-math", "-fno-finite-math-only", *fast, "-std=gnu++17", "-fvisibility-inlines-hidden", "-shared", "-fPIC", *(HERE / n for n in ("brepsdf.cpp", "brickmap.cpp", "feature.cpp")), "-o", exact, *_threads(), *tail], env=env)
            print("fieldkit: exact engine " + ("built" if r.returncode == 0 else 'left out; only engine="exact" and "bricks" need it\n' + r.stderr[-600:]), flush=True)
        last = pool.submit(exactly)
        for j in jobs: j.result()
        new = core.with_name(core.name + ".new"); _must([*cxx, "-shared", "-o", new, main, *map(obj, c), *_threads(), *tail], env); os.replace(new, core); last.result()
        for f in (core, exact):   # what the linkers of Windows leave beside a library
            for s in (".pdb", ".lib"): f.with_suffix(s).unlink(missing_ok=True)


def wasm(out=ROOT / "js/fieldkit.wasm"):
    fk = HERE / "fk"; z = _zig(); t = ["-target", "wasm32-wasi", "-msimd128", "-mbulk-memory", "-O3", "-fvisibility=hidden"]
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor() as pool:
        env = dict(os.environ); obj = lambda f: Path(tmp) / f"{f.stem}.o"; list(pool.map(lambda f: _must([*z, "cc", *t, "-std=c11", "-c", f, "-o", obj(f)], env), _packing(fk)))
        _must([*z, "c++", *t, "-std=c++20", "-fno-exceptions", "-fno-rtti", "-mexec-model=reactor", *defines(), "-s", "-Wl,--export-dynamic", "-Wl,-z,stack-size=1048576", "-o", out, fk / "capi.cpp", *map(obj, _packing(fk))], env)
    return out


# --- hooks for pip
try:
    from setuptools import build_meta as _meta
    from setuptools.build_meta import *   # noqa: F401,F403
    def _more(r): return [*r, *([] if compiler() else ["ziglang>=0.15"])]
    def get_requires_for_build_wheel(config_settings=None): return _more(_meta.get_requires_for_build_wheel(config_settings))
    def get_requires_for_build_editable(config_settings=None): return _more(_meta.get_requires_for_build_editable(config_settings))
except ImportError: pass


if __name__ == "__main__":
    for what in sys.argv[1:] or ["core"]:
        if what == "wasm": p = wasm(); print(f"{p}: {p.stat().st_size:,} bytes")
        elif what == "core": build(HERE / "libfieldkit.so", HERE / "libbrepsdf.so"); print(f"{HERE / 'libfieldkit.so'}: {(HERE / 'libfieldkit.so').stat().st_size:,} bytes")
        else: raise SystemExit(__doc__)
