# Running the CI locally

Scripts that reproduce the GitHub regression workflow (`.github/workflows/regression.yml`) on one Linux
machine: the same build configurations and flags, the same test scripts and data layout, and tools to
compare two runs and update reference values. Everything they create is under `build_gc/` (source
trees) and `build_ci/` (installs, data, test runs, logs), neither of which is tracked.

| Script | Does |
|---|---|
| `make_src.sh TREE [COMMIT]` | Source tree `build_gc/ut/TREE_src` from the working tree (tracked files) or from a commit. |
| `make_data.sh NAME TREE TC_REF TUT_REF` | Test data `build_ci/NAME`: TestCases of TREE + the TestCases repo at TC_REF, Tutorials at TUT_REF. |
| `build.sh TREE CONFIG...` | Configures, builds and installs CI configurations (`BaseMPI`, `ReverseMPI`, `BaseOMP`, ...). |
| `run.sh TREE NAME SCRIPT "ARGS" CONFIG...` | Runs one regression script with the merged installs, writes `build_ci/tests/TREE/NAME/log.txt`. |
| `unit.sh TREE CONFIG...` | Runs the unit test drivers like the CI unit test job. |
| `compare_logs.py OLD NEW [TEST...]` | New and fixed failures, and every changed value, between two runs of a suite. |
| `update_test_vals.py LOG SCRIPT [TEST...]` | Writes the computed values of the failed (or the given) tests into a regression script. |
| `gxx-strictfp` | Compiler wrapper for `CONFIG-strictfp` builds (IEEE arithmetic). |

Requirements: the checkout preconfigured (`./preconfigure.py`, which creates `ninja` and
`su2preconfig.timestamp`) with its submodules, the system Python with numpy, scipy and mpi4py, Open MPI,
SWIG, and the test data repositories next to this one (`../SU2_TestCases`, `../Tutorials`).

## One cycle

```bash
tools/ci/make_src.sh dev                                     # again after every change
tools/ci/build.sh dev BaseMPI ReverseMPI ForwardMPI BaseOMP ReverseOMP ForwardOMP BaseNoMPI-asan
tools/ci/make_data.sh data_dev dev flux-kernels develop      # again after changing test_vals
export DATA=$PWD/build_ci/data_dev
tools/ci/run.sh dev par   parallel_regression.py    "" BaseMPI ReverseMPI ForwardMPI
tools/ci/run.sh dev hyb   hybrid_regression.py      "" BaseOMP
tools/ci/run.sh dev parad parallel_regression_AD.py "" BaseMPI ReverseMPI ForwardMPI
tools/ci/run.sh dev hybad hybrid_regression_AD.py   "" BaseOMP ReverseOMP ForwardOMP
tools/ci/run.sh dev asan  parallel_regression.py    "--asan" BaseNoMPI-asan
tools/ci/run.sh dev tut   tutorials.py              "" BaseMPI ReverseMPI ForwardMPI
tools/ci/run.sh dev vv    vandv.py                  "" BaseMPI ReverseMPI ForwardMPI
tools/ci/unit.sh dev BaseMPI ReverseMPI ForwardMPI
```
Name each run after the change (`run.sh dev phase2_par ...`) to keep the previous one, then compare:
```bash
python3 tools/ci/compare_logs.py build_ci/tests/dev/phase1_par/log.txt build_ci/tests/dev/phase2_par/log.txt
```
A baseline for deciding whether a failure is caused by the branch: `make_src.sh base $(git merge-base
upstream/develop HEAD)`, built and run the same way with data made from that tree.

## Pitfalls

- **Check that the binaries were rebuilt.** A configuration that fails to rebuild leaves its previous
  install in place, and the suites then silently test old code. `build.sh` prints FAILED, but in a long
  chain it is easy to miss; compare the timestamps of `build_ci/install/TREE/*/bin/SU2_CFD*`. The usual
  cause was a leftover `mpp-data` from the Mutation++ install, which `build.sh` now removes.
- **Memory.** One build at a time (`JOBS`, default 10): AD builds take 1.5-2 GB per compile job, and two
  builds, or a build next to several suites, get processes killed (exit 137) on a 32 GB machine.
- **The tree depth matters.** The unit tests include `../../../Common/...`; a tree directly under
  `build_gc/` resolves that to the checkout's `Common`. `make_src.sh` puts trees in `build_gc/ut/`.
- **SWIG 4.0** (Ubuntu 22.04) cannot parse some versions of the headers; build `CONFIG-nopy` then.
- **Python wrapper tests** need an mpi4py built for the MPI of the build. Where mpi4py is built for
  MPICH, build `CONFIG-mpich` and run with `MPI=mpich`; with Open MPI builds these tests fail on import.
- Cantera needs the `BaseMPI` configuration (with Cantera); `BaseMPI-nocantera` skips it and its tests fail.
- `run.sh` takes the scripts and their `test_vals` from the data directory: after editing `test_vals`,
  regenerate the data (or copy the scripts into it) before running again.
