# Renaming identifiers with clang-tidy

The conventions are in `.clang-tidy` (`readability-identifier-naming`). clang-tidy only renames code
that is compiled, so the fixes of several configurations (MPI/serial, OpenMP, normal/AD/DD, ...) are
merged, and then a series of passes repair what clang-tidy cannot see. Run everything from the
repository root; the libclang-based scripts need `python3 -m venv build_tidy/venv &&
build_tidy/venv/bin/pip install clang==14.0` and are run with `build_tidy/venv/bin/python`.

Most repair passes rely on the renaming replacing identifiers one for one without changing lines, so
that every token can be traced to the original source (`git HEAD`, same line and token position).
Do not reformat or edit by hand before the renaming is committed.

## 1. Compile database

Configure (no need to build) directories that cover the `#ifdef` branches, and merge them.
```
./meson.py setup build_tidy_mpi -Dcustom-mpi=true -Dwith-omp=true -Denable-normal=true \
  -Denable-autodiff=true -Denable-directdiff=true -Denable-tests=true -Denable-cgns=true \
  -Denable-tecio=true -Denable-mlpcpp=true -Denable-coolprop=true -Denable-mpp=true -Denable-openblas=true
./meson.py setup build_tidy_serial -Dwith-mpi=disabled -Dwith-omp=false -Denable-normal=true \
  -Denable-autodiff=true -Denable-tests=true -Denable-cgns=true -Denable-tecio=true -Denable-mlpcpp=true
python3 tools/naming/make_compile_db.py build_tidy build_tidy_mpi build_tidy_serial
```

## 2. Fixes and checks before applying

| Step | Script |
|---|---|
| clang-tidy fixes (+ `-Wshadow-all` baseline), merged over all translation units | `run_tidy.py -p build_tidy --out naming --fixes --checks='-*,readability-identifier-naming,clang-diagnostic-shadow*,clang-diagnostic-overloaded-virtual' --extra-arg=-Wshadow-all --extra-arg=-Woverloaded-virtual` |
| Preserve acronyms, apply `overrides.txt`, drop invalid replacements | `convert_names.py naming.json renames` |
| Strip `val_` where safe, update `\param` names | `fix_params.py -p build_tidy renames.json params` |
| Different declarations getting the same name in a class hierarchy/namespace (fix in `overrides.txt`) | `check_collisions.py -p build_tidy params.json` |

Apply with `clang-apply-replacements-14` on a directory containing `params.yaml`.

## 3. Repairs on the renamed tree

Run in this order, then repeat `fix_from_errors.py` / `syntax_check.py` until everything compiles.

| Problem | Script |
|---|---|
| Names inside OpenMP pragmas and `assert` (not seen by the compiler) | `fix_macro_args.py --apply` |
| Members renamed to the name of a parameter/local (`Density = density`) | `fix_shadowing.py`, then `fix_member_refs.py` |
| Parameters/locals renamed to the name of a member | `fix_member_clash.py --apply` |
| Locals of a function renamed to the same name (`Area`/`area`) | `check_locals.py --apply` |
| `val` prefix of parameters, on the final names | `strip_val.py --apply` |
| References that missed a declaration rename | `fix_consistency.py --val-scopes --restore-params renames.json --apply` |
| Remaining uses (template specializations, inactive branches), from compiler errors | `fix_from_errors.py renames.json build_tidy_mpi build_tidy_serial` |
| Change the new name of one identifier | `rerename.py OLD NEW BETTER --path REGEX --apply` |
| Identifiers changed inside string literals | `revert_strings.py --apply` |

Also check the declarations clang-tidy could not fix (no replacements in `renames.json`) whose
original name was renamed elsewhere: a stale name in a derived class silently loses a CRTP "override"
(e.g. `static constexpr bool Flag` read as `Derived::FLAG` falls back to the base default).

## 4. Validation

| Check | Script |
|---|---|
| All configurations compile | `syntax_check.py build_tidy_mpi build_tidy_serial` |
| New shadowing (compare by file, line and kind) | `run_tidy.py ... --out after` with the same checks as the baseline |
| Every reference resolves to the same declaration as before | `compare_refs.py OLD_BUILD OLD_ROOT NEW_BUILD NEW_ROOT` |
| Regression cases give identical results | `compare_cases.py OLD_SU2_CFD NEW_SU2_CFD WORK_DIR` |

`compare_refs.py` does not see template instantiations; `compare_cases.py` does, for what the cases
exercise. The original tree for both can be extracted with `git archive HEAD` (link the submodules,
copy `su2preconfig.timestamp` and `ninja`, configure with `externals/meson/meson.py`).
