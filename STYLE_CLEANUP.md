# The style-cleanup branch

Notes for whoever continues this work: what was done, the tools used to do and verify it, and what is
still open. Branch `style-cleanup` of `pcarruscag/SU2`, started from upstream `develop` at `a25e0ec6db`.
The work is not meant for the official SU2 repository: do not open pull requests or push to `su2code`
repositories, and do not plan around the GitHub CI (e.g. the aarch64 reference values).

## Tasks

Each task lists its commits (oldest first); the commit messages have the details.

### 1. Naming conventions and formatting

`51477d6fc0` `ad8bcb9b7a` `668c2223d0` `1bc193840b` `a71b6861f2` `323c85349e` `76d5a843ef` `96a461442a`
`a0eb3d01c5` `409d0189bf`

- Every identifier follows one convention, set in `.clang-tidy` (`readability-identifier-naming`):
  CamelCase types and functions, camelBack variables, parameters and members, UPPER_CASE constants and
  enum values, acronyms preserved. The rename was generated with clang-tidy over the MPI/serial, OpenMP
  and normal/AD/DD configurations, then repaired for what clang-tidy cannot see (inactive `#ifdef`
  branches, OpenMP pragmas, `assert`, CUDA sources, configurations not compiled the first time).
- Missing `override` specifiers were added.
- The pre-commit hooks (clang-format, whitespace, end of file) now apply to all SU2 sources, including
  `SU2_CFD`, `CConfig` and the CUDA sources. Only `externals`, `subprojects`, `TestCases` and `legacy`
  are excluded.
- `.git-blame-ignore-revs` lists the rename and reformatting commits
  (`git config blame.ignoreRevsFile .git-blame-ignore-revs`).
- Validation: all configurations compile, every reference resolves to the same declaration as before,
  and the regression cases give identical results.
- Tools: [tools/naming](tools/naming/README.md).

### 2. Revert of the BCGSTAB change

`d9a7ca44a3` `94b8228856`

Upstream #2933 (BCGSTAB returns the iterate with the smallest residual) is reverted. The serial
`rae2822_sa` values were recomputed; the parallel and hybrid ones were restored from before #2933, not
recomputed.

### 3. Removal of the legacy Python scripts

`fb9e984d46`

The SU2 Python package (`SU2_PY/SU2`) and the scripts built on it (`shape_optimization.py`,
`discrete_adjoint.py`, `continuous_adjoint.py`, `direct_differentiation.py`, `finite_differences.py`,
`compute_polar.py`, `parallel_computation*.py`, `topology_optimization.py`, ...) are removed. Kept: the
Python wrapper (`pysu2`, `SU2_CFD.py`, `fsi_computation.py`, `FSI_tools`, `SU2_Nastran`) and FADO.
The regression tests that used the scripts run the same chains of binaries with the shell workflows in
`TestCases/workflows` (`adjoint_gradient.sh`, `direct_diff.sh`, `finite_diff.sh`, `polar.sh`), and the
shape optimizations use FADO (`fado_su2.py`).

### 4. Dead code removal

`3d4f1c4632` `c0ddee21ca` `0ce3292004`

803 declarations that no build configuration of the CI matrix uses, and that no other code names, are
removed (mostly `CConfig`, `CSolver`, `CGeometry` and `CVariable` methods and fields set but never
read). Code used only by some configurations, by the unit tests or from Python is kept.
Tools: [tools/dead_code](tools/dead_code/README.md) (libclang reference graph, linker garbage
collection, report and automated removal).

### 5. Removal of the continuous adjoint

`3478f244db`

The continuous adjoint solvers, variables, numerics and iteration are removed, with everything only they
used (`MATH_PROBLEM= CONTINUOUS_ADJOINT`, the `ADJ_*` solver kinds, the multigrid adjoint, and 16 config
options such as `TIME_DISCRE_ADJFLOW`, `MUSCL_ADJFLOW`, `LIMIT_ADJFLOW`). The discrete adjoint is
unchanged. The Tutorials that used the removed options are updated on the Tutorials branch below.

### 6. Regression suites

`dfc507366c`

The serial suites, mostly a subset of the parallel ones, are merged into the parallel and hybrid suites
(the tests without a counterpart are moved) and removed.

### 7. Numerics owned by the solvers

`2267b54cce` `45326594c4` `6d6fa182e5` `5f2e38099d` `0a4083c349` `d1af16c6a2` `d5ef4e989a`

Each solver creates and owns its numerics (flow, turbulence, transition, species, radiation,
structural); the numerics container of the drivers and the numerics parameters of the iteration,
integration and solver methods are removed. Solvers get the object of a term for the calling thread with
`numericsContainer.Get`. The structural and radiation methods moved out of `CNumerics`.

### 8. Compressible flow on the flux kernels

`584faab0e1` `487acdf4f8` `16e7d57792` `17ddaaabba` `581ab26c0a` `5900380153` `62e94d45cf`

All compressible convective and viscous fluxes, for ideal and real gases, in the interior and on the
boundaries, are computed by the SIMD flux kernels (`SU2_CFD/include/numerics_simd`). The legacy
`CNumerics` classes of the compressible solver and the fallback edge loop are removed.
- L2ROE, LMROE, HLLC and the low-Mach MUSCL correction are vectorized; the AUSM family has kernels with
  the Jacobians of the old classes. The kernels are templated on the scalar type, so the same code runs
  vectorized in the edge loop and with width 1 on the boundaries.
- The Turkel preconditioned Roe scheme (`CUpwTurkel_Flow`) is removed.
- Review fixes (`581ab26c0a`): the stochastic backscatter model is blocked for compressible flow (its
  viscous fluxes have no stochastic stress) and `ROE_LOW_DISSIPATION` for the Euler solver; real-gas Roe
  and HLLC Jacobian fixes; fluid interfaces always use the boundary kernel.

### 9. Incompressible flow on the flux kernels

`1318608929` `85183dcf36` `8fae983071` `3c171b2ade` `e8d9bb179d` `5fbdf429ac`

In five phases, each with a full local CI cycle: FDS and viscous fluxes, centered schemes (JST, LD2,
Lax), weak boundary fluxes, the pressure-based convective fluxes, then the deletion of the legacy
incompressible numerics (`CUpwFDSIncFlow`, `CCentJST/LaxIncFlow`, `CPBConvection*`,
`CAvgGradIncFlow`/`CAvgGradBase` and their `CNumerics` helpers).
- Decisions: the pressure-based convection was ported too, for consistency; the stochastic backscatter
  model stays supported for incompressible flow.
- Bugs fixed on the way: the FDS dissipation and grid motion Jacobian (`85183dcf36`); the grid motion
  Jacobian of all incompressible schemes, which lacked the pressure terms (`5fbdf429ac`); the
  pressure-based symmetry (moving grid) and fluid interface boundaries, which used a stale mass flux and
  now get theirs from `SetGhostFluxData`.
- Convention to keep in mind: the artificial-compressibility Jacobians use dρ/dp = 1/β² (the
  preconditioner), not the exact derivative, so finite-difference Jacobian tests must emulate it. The
  pressure-based method freezes the mass flux and discards row 0 of the Jacobian.
- Unit tests: `UnitTests/SU2_CFD/numerics/CNumericsSIMD_tests.cpp` (`[NumericsSIMD]`): exact flux of a
  uniform flow for every scheme, boundary kernels against the exact flux and finite-difference Jacobians,
  exact viscous flux of a linear flow, and SIMD against scalar kernels.

## Test data

| Repository | Remote | Branch | Contents |
|---|---|---|---|
| SU2 | `origin` = pcarruscag/SU2 | `style-cleanup` | This branch; `test_vals` are in `TestCases/*.py`. |
| TestCases (`../SU2_TestCases`) | `origin` = pcarruscag/TestCases | `flux-kernels` | Reference files and restarts changed by this branch (3 commits on upstream `develop`). |
| Tutorials (`../Tutorials`) | `fork` = pcarruscag/Tutorials | `remove_continuous_adjoint` | Tutorials without the continuous adjoint and its options (1 commit on upstream `develop`). |
| VandV (`../VandV`) | `fork` = pcarruscag/VandV | none | No changes needed: the V&V suite uses `TestCases/vandv`, and no config uses a removed option. |

In Tutorials and VandV, `origin` is the official `su2code` repository: push only to `fork`. On a machine
without GitHub HTTPS credentials, push over SSH with
`git -c url.git@github.com:pcarruscag/.pushInsteadOf=https://github.com/pcarruscag/ push ...`.

## Tooling

| Directory | Use |
|---|---|
| [tools/naming](tools/naming/README.md) | Renaming with clang-tidy, the repair passes and the validation (reference and case comparison). |
| [tools/dead_code](tools/dead_code/README.md) | Finding and removing unused code across the CI build matrix. |
| [tools/ci](tools/ci/README.md) | Local CI: source snapshots, the CI build configurations, the suites and unit tests as in CI, comparing runs, updating `test_vals`. |

How changes were verified: after each step, a snapshot of the working tree (`make_src.sh`), the CI
configurations built one at a time, all suites (parallel, hybrid, both AD suites, address sanitizer,
tutorials, V&V) and the unit tests run, and every log compared with the previous step
(`compare_logs.py`). A changed value is accepted only with an explanation (e.g. a Jacobian change in a
case whose inner iterations do not converge), then written with `update_test_vals.py`. Reference files
go to the TestCases `flux-kernels` branch.

Performance comparisons on a laptop with hybrid cores: `perf` was not available, and back-to-back runs
of the same binary vary by ±2.5%. What worked: short fixed-work runs (RANS ONERA M6, 40 iterations,
median per-iteration time from the history), pinned to one performance core with `taskset`, one
warm-up, 8 interleaved A/B pairs and the median ratio (about ±0.3% resolution). Counting stack moves in
the generated code of a kernel's `ComputeFlux` was a reliable cheap proxy.

## Open items

**Regression status.** The incompressible phases were compared phase to phase. A baseline build of
upstream `a25e0ec6db` (`make_src.sh upstream a25e0ec6db`, configuration `BaseMPI-nocantera-nopy`,
data `build_ci/data_upstream`) was run for V&V and the tutorials; its results are in
`build_ci/tests/upstream/`. Status and what is left:
1. **V&V** (`vandv.py`): `30P30N` and `sandiajet_sst` pass on the baseline and changed on the branch
   (residuals of 30P30N by 1e-3 with identical forces; small changes of the sandia jet solution, from the
   incompressible FDS dissipation fix), so their values were updated. `flatplate_sst1994m`,
   `bump_sst1994m`, `dsma661_sa` and `dsma661_sst` already fail on the baseline on the development
   machine and were left as they are. The branch changes their residuals further (up to 0.9 in log10 for
   the flat plate, 0.5 for DSMA661 SST) with identical forces; check them on a machine where the
   baseline passes.
2. **Tutorials** (`tutorials.py`): every difference from the baseline comes from values the branch
   updated on purpose (mostly `85183dcf36`; e.g. `sudo_bend` restarts from a solution converged with
   the old FDS scheme, hence its higher residuals). `unsteady_naca0012` gives the same values on the
   baseline, so it fails on the development machine only. `design_inv_naca0012` and
   `design_turb_rae2822` fail only because the local data was a copy of Tutorials `develop`: make the data
   with the `remove_continuous_adjoint` branch (`make_data.sh ... flux-kernels
   remove_continuous_adjoint`) and rerun them.
3. **Other known failures** on the development machine, unchanged across the incompressible phases but
   not compared with upstream since the flux kernels. Run the full suites on the baseline and compare:
   - parallel: `ionized`, `invwedge_msw`, `visc_cone`, `turb_naca0012_sa/sst/sst_sust/1c/2c/p1c1/p1c2`,
     `aachen_turbine_restart`, `jones_turbocharger_restart`, `statbeam3d`, `thermal_beam_3d`,
     `linear_plane_strain`, `nonlinear_plane_stress`, `solid_periodic_pins`;
   - hybrid: `poiseuille_profile`, `rae2822_sst`, `turb_flatplate`, `turb_naca0012_sst/sst_sust/1c`,
     `edge_VW`, `jones_turbocharger_restart`, `statbeam3d`, `dyn_fsi`, `fsi_cht_restart`;
   - parallel AD: `transonic_stator`, `discadj_fea`, `discadj_fsi_airfoil`, `dyn_discadj_fsi`;
   - hybrid AD: `discadj_rans_naca0012_sa`, `discadj_fea`.

   Some differences are large (`linear_plane_strain` 5, `dyn_fsi` 1, `jones_turbocharger_restart`
   0.09, `statbeam3d` 0.05, `discadj_fea` 0.4 in the hybrid AD suite); these are the first to check.
4. **Tests that cannot run on the development machine**: the Python wrapper tests (`pywrapper_*`,
   `psi_*` tutorials) fail on import with the Open MPI builds (mpi4py there is built for MPICH; use the
   `-mpich` configurations), and the Cantera tests need the `BaseMPI` configuration. Cantera and thread
   sanitizer failures were left aside by decision.

**Code.**
- NEMO still uses the legacy `CNumerics` convective classes (`SU2_CFD/include/numerics/NEMO`), and for it
  `CFVMFlowSolverBase.inl` keeps the legacy branches of `BCSymPlane` and `BCFluidInterface`. Moving NEMO
  to the flux kernels would let those branches and the remaining flow helpers of `CNumerics` go.
- The scalar (turbulence, transition, species), radiation and structural numerics still derive from
  `CNumerics`; they were moved into their solvers but not otherwise changed.

**Publishing.** Reference-value updates from the items above go to this branch (and reference files to
the TestCases `flux-kernels` branch); push to the forks only, and only when asked.
