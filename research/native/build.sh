#!/bin/bash
# The JPEG XL wrapper of the study. The distance engine itself is built by native/make.py. The NanoVDB baseline is optional: set OPENVDB to an installed OpenVDB 14.
set -e; cd "$(dirname "$0")"
g++ -O2 -std=c++17 -shared -fPIC -o libjxlwrap.so jxlwrap.cpp -ljxl -ljxl_threads
[ -z "$OPENVDB" ] || g++ -O3 -std=c++17 -I"$OPENVDB/include" -o nvdb_baseline nvdb_baseline.cpp -L"$OPENVDB/lib" -L"$OPENVDB/lib64" -Wl,-rpath,"$OPENVDB/lib:$OPENVDB/lib64" -lopenvdb -ltbb
