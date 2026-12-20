# Security

## Files from others

fieldkit reads 3MF, STEP, STL and OBJ files. Files from people you do not know deserve the same care as any other download.

* **3MF** files are read by our own C++ code (`native/fk/zip.h`, `xml.h`, `tmf.h`, `png.h`). Sizes and indices are checked, broken files give an error, and the tests include damaged files. It has not been audited and has not been fuzzed over long runs.
* **A design in a 3MF file is a graph of math nodes, not a program.** Opening one does not run code from the file. It can still ask for a lot of memory or time.
* **STEP** files are read by OpenCascade through build123d. Its faults are its own; keep it up to date.
* `fieldkit source` prints Python code made from a file. Read it before you run it.
* In the browser, the core runs inside the WebAssembly sandbox, and files never leave the machine.

When you process uploads on a server, run fieldkit in a container or a process of its own with limits for memory and time.

## Report a fault

Please use "Report a vulnerability" under the Security tab of the repository, not a public issue. Only the latest version gets fixes.
