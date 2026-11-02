# Finding unused code

Two independent static analyses, run on every build configuration of the CI matrix
(`.github/workflows/regression.yml`), because code that one configuration does not use may be needed
when a build flag is turned on. Such code should be moved into the corresponding `#ifdef` rather than
removed. Run everything from the repository root.

## 1. Configure the builds

`gc_sections.py setup` configures the builds of the CI matrix in `build_gc/<config_set>`, with the
flags of the workflow minus the Python wrapper and Cantera (which need SWIG and scons), plus
`-ffunction-sections -fdata-sections` for step 3.
```
python3 tools/dead_code/gc_sections.py setup build_gc
```

## 2. Reference graph (libclang)

`references.py` parses each translation unit of a build and records which declarations (functions,
methods, fields, variables, types, enumerators) every SU2 declaration references, and which lines the
preprocessor skipped. It only needs the configured build directories, and the clang==14 bindings
(`python3 -m venv build_tidy/venv && build_tidy/venv/bin/pip install clang==14.0`).
```
for d in build_gc/*; do
  build_tidy/venv/bin/python tools/dead_code/references.py $d dead_code/refs/$(basename $d).json.gz
done
```
Translation units are parsed with `-UNDEBUG`, so the arguments of `assert` count as uses (and must
compile, see `errors.txt` in the report).

## 3. Linker garbage collection (optional)

`gc_sections.py` relinks every SU2 executable of a build with SU2's static libraries whole and
`--gc-sections`, and records the functions and variables that no executable reaches. This is exact
across translation units, but it only sees functions compiled out-of-line, and it keeps every
virtual method (vtables).
```
python3 tools/dead_code/gc_sections.py build build_gc/*
for d in build_gc/*; do
  python3 tools/dead_code/gc_sections.py analyze $d dead_code/gc/$(basename $d).json.gz
done
```

## 4. Report

```
python3 tools/dead_code/reachability.py dead_code/report dead_code/refs/*.json.gz --gc dead_code/gc/*.json.gz
```
In each build, a declaration is live if it is reachable from: `main`; the public methods of the
headers that SWIG exposes to Python (`SU2_PY/pySU2/*.i`); global variables; overrides of methods of
external libraries; and code outside functions (e.g. the registration of unit tests). Calling a
virtual method makes all its overrides live, a class makes its constructors, destructor and operators
live, and names that cannot be resolved in templates make every declaration with that name live.

`unused.tsv` lists each declaration that is not live everywhere it is compiled:

| Category | Meaning | Action |
|---|---|---|
| `dead` | Not used in any build, nor in code that no build compiles. | Remove. |
| `inactive` | Only named in code that no CI build compiles: `#ifdef` branches (PaStiX, MKL, librom, ...) and CUDA sources, see `inactive_uses`. | Check the uses. |
| `conditional` | Used only in some of the builds that compile it (`used_in`, `unused_in`). | Move into the `#ifdef` of those builds. |
| `tests` | Used only by the unit tests. | Decide. |
| `python` | Used only from Python. | Keep, unless the API changes. |

Members of a class with the same category are counted in `members_hidden` instead of listed.
`linker` is `dead`/`live` when gc_sections.py also saw the function, which confirms (or contradicts)
the result. Also written: `not_compiled.txt` (source files that no build compiles) and
`inactive_lines.txt` (lines per file that no build compiles).

## 5. Removal

`remove.py` removes the declarations of the `dead` category (`dead.json` in the report directory),
with their documentation, finding their exact extent with libclang in a build that compiles them.
Fields declared in one statement with others (`int a, b;`) are removed from the statement.
```
cd tools/dead_code
../../build_tidy/venv/bin/python remove.py ../../dead_code/report/dead.json ../../build_gc/* --keep REGEX
```
`--keep` excludes declarations by qualified name. Then build every configuration, and repair what the
compiler reports with `--fix-errors`: the `override`/`final` of methods that are used but whose base
(never called through the base class) was removed, and the initialization of removed fields in
constructors.
```
../../build_tidy/venv/bin/python remove.py x ../../build_gc/BaseMPI --fix-errors BUILD.log
```
Any other error means that something was used after all (see the limitations); keep it.

Limitations:
- A field that is only initialized in a constructor's initializer list is reported as unused, but
  one that is written and never read is not.
- libclang does not resolve dependent names in templates, nor expose the statements inside OpenMP
  directives (in the OpenMP builds). There, every identifier counts as a use of all declarations with
  that name, which errs on the side of keeping code (and can make something look `conditional`, used
  only in the OpenMP builds).
- The linker matches names without parameters or template arguments, so `live` can come from another
  overload. It also keeps every virtual method, and static variables with constructors.
- Code used only through macros that no build expands, or from Python scripts through methods outside
  the SWIG headers, is not seen. Code that only the Cantera build compiles is reported as `inactive` or
  not compiled.
