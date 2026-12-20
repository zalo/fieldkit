# Contributing

Bug reports with a small script or file that shows the fault help most. For larger changes, please open an issue first.

## Set up

```bash
git clone https://github.com/zalo/fieldkit && cd fieldkit
python -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
python native/make.py wasm
```

`pip install -e` compiles the core into `native/`. After a change in `native/`, run `python native/make.py`, and `python native/make.py wasm` for the browser. Python warns when the sources are newer than the compiled core.

## Test

```bash
python -m pytest
node --test js/test/*.test.js
python tools/api_docs.py --check
```

All Python tests take two to three minutes on a fast desktop. The GPU tests need `npm install` in `js/` and a graphics card, and are skipped otherwise. Set `FIELDKIT_3MF_SPECS` to a folder with the published 3MF schemas to check files against them.

## Where things are

| Path | What it is |
|---|---|
| `native/fk/` | the C++ core: `capi.cpp` is the interface, one header per subject. No dependencies besides a copy of libdeflate |
| `native/*.cpp`, `brep.h` | the engine for exact distances to CAD surfaces |
| `native/make.py` | builds everything native, and is the build backend for pip |
| `python/fieldkit/` | the Python package; `python/cadsdf/` reads CAD surfaces for it |
| `js/` | the JavaScript library. `library.js` is generated: `python -m fieldkit.library js/library.js` |
| `web/` | the viewer |
| `examples/`, `tests/`, `tools/` | samples, tests, scripts for documentation, pictures and the site |
| `docs/` | the guide. `api.md` is generated |
| `research/` | the study of SDF formats this project began with. Not maintained |

## Rules

* **One graph.** Python, JavaScript and the shader have to give the same value at every point. New nodes need all three and a test that compares them (`tests/test_js.py`, `js/test/gpu.test.js`).
* **Numbers over looks.** A new method needs a test against a known solution, a published value or an independent calculation, not only a picture.
* **Say what is wrong.** Errors name the value, the limit and a way out. Nothing fails silently: what is left out of a file or a study appears in its notes.
* **Style.** The code is dense on purpose: short names in a small scope, long lines, one idea per line. Docstrings are written for users, in plain words, and become the API reference. Comments give reasons.
* **Documentation.** Every Python and JavaScript block in `README.md` and `docs/` is run by `tests/test_docs.py`.
* **Interfaces.** When a function in `native/fk/capi.cpp` changes, raise `core` in `python/fieldkit/_version.py` and `CORE` in `js/core.js`. When older versions could misread new files, raise `format` in both languages.

## Release

1. Set `version` in `python/fieldkit/_version.py` and in `js/package.json`, and date the entry in `CHANGELOG.md`. A test compares the versions.
2. Run `python tools/api_docs.py`, commit, and wait for the tests on all systems.
3. Tag the commit `v` plus the version.
