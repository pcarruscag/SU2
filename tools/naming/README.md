# Renaming identifiers with clang-tidy

The conventions are in `.clang-tidy` (`readability-identifier-naming`). clang-tidy only renames code
that is compiled, so the fixes of several configurations (MPI/serial, OpenMP, normal/AD/DD, ...) are
merged. Run everything from the repository root.

1. Configure (no need to build) build directories that cover the `#ifdef` branches, and merge their
   compile databases. MPI wrappers are replaced by clang with the MPI include path.
   ```
   ./meson.py setup build_tidy_mpi -Dcustom-mpi=true -Dwith-omp=true -Denable-normal=true \
     -Denable-autodiff=true -Denable-directdiff=true -Denable-tests=true -Denable-cgns=true \
     -Denable-tecio=true -Denable-mlpcpp=true -Denable-coolprop=true -Denable-mpp=true -Denable-openblas=true
   ./meson.py setup build_tidy_serial -Dwith-mpi=disabled -Dwith-omp=false -Denable-normal=true \
     -Denable-autodiff=true -Denable-tests=true -Denable-cgns=true -Denable-tecio=true -Denable-mlpcpp=true
   python3 tools/naming/make_compile_db.py build_tidy build_tidy_mpi build_tidy_serial
   ```
2. Get the fixes, and the shadowing warnings before renaming (`run_tidy.py` merges the results of all
   translation units).
   ```
   python3 tools/naming/run_tidy.py -p build_tidy --out naming --fixes \
     --checks='-*,readability-identifier-naming,clang-diagnostic-shadow*,clang-diagnostic-overloaded-virtual' \
     --extra-arg=-Wshadow-all --extra-arg=-Woverloaded-virtual
   ```
3. Rewrite the new names to preserve acronyms, and apply `overrides.txt`.
   ```
   python3 tools/naming/convert_names.py naming.json renames
   ```
4. Check for renames that make different declarations share a name in a class hierarchy or namespace.
   Resolve them in `overrides.txt` and repeat from 3 until there are none. Needs the libclang 14
   bindings: `python3 -m venv build_tidy/venv && build_tidy/venv/bin/pip install clang==14.0`.
   ```
   build_tidy/venv/bin/python tools/naming/check_collisions.py -p build_tidy renames.json
   ```
5. Apply, build, and compare the warnings (run step 2 again with `--out after`, without `--fixes`).
   ```
   mkdir fixes && mv renames.yaml fixes/ && clang-apply-replacements-14 fixes
   python3 tools/naming/diff_warnings.py naming.json after.json renames.json
   ```
