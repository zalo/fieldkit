# The only place that states these. native/make.py compiles both numbers into the core, and the bindings compare `core` when they load it.
version = "0.1.0"
core = 1        # raise it whenever a function of the C interface (native/fk/capi.cpp) changes, and CORE in js/core.js with it
format = 1      # of the fk: metadata in 3MF files, see docs/file-format.md
