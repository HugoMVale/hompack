# AGENTS.md — Project instructions for AI agents

## Environment activation

**Always activate the environment before running any commands:**

```sh
micromamba activate fortran
```

All build tools (`fpm`, `meson`, `gfortran`, etc.) are available inside this environment.

## Project overview

`hompack` is a Fortran library for finding zeros or fixed points of nonlinear systems using globally convergent probability-one homotopy algorithms. It is a modernization of the legacy HOMPACK90 Fortran 77/90 code.

- Language: **Fortran** (free-form `.f90`), with a C API
- Primary build system: **fpm** (Fortran Package Manager)
- Secondary build system: **meson**
- External dependencies: BLAS / LAPACK (linked via OpenBLAS by default)

## Source layout

```
src/          — library source files
test/         — Fortran tests (test_*.f90) and their shared helpers (common/)
example/      — Fortran example programs
external/     — bundled reference BLAS/LAPACK subset (fallback)
c/            — C header, examples and tests
export/       — symbol export lists of the shared library, and their check
legacy/       — sources of the polynomial solver, still to be modernized; not built
scripts/      — installation script, and generator of the reference data of the tests
original/     — untouched HOMPACK90 distribution and papers
```

## Building and testing

### With fpm (preferred)

```sh
micromamba activate fortran
fpm build --profile debug
fpm test --profile debug
fpm build --profile release
fpm test --profile release
```

Run a specific example:

```sh
fpm run --example "example_name" --profile debug
```

### With meson

```sh
micromamba activate fortran
meson setup builddir -Dbuild_tests=true
meson compile -C builddir
meson test -C builddir
```

Optional meson flags:

| Option           | Values                      | Default  |
|------------------|-----------------------------|----------|
| `blas_option`    | `auto`, `openblas`, `refblas` | `auto` |
| `build_tests`    | `true`, `false`             | `false`  |
| `build_examples` | `true`, `false`             | `false`  |
| `build_shared`   | `true`, `false`             | `false`  |

## Code conventions

- **Fortran standard**: Fortran 2018 target for new/modified code.
- **Source form**: Free-form (`.f90`) for new files; the fixed-form sources in `legacy/` are yet to be converted.
- **Case**: Lower case for new/modified Fortran code.
- **Type-bound procedures**: always write `procedure :: binding => typename_binding`, with the full type name, and name the implementation accordingly.
- **Modules**: every module is named `hompack` or `hompack_*`. `hompack` (`src/hompack.f90`) is the whole public Fortran interface: add public entities there, not as re-exports in other modules. Examples use only `hompack`.
- **Solvers**: extend `hompack_solver_base`, `solver_config` and `curve_state` (`src/hompack_solver.f90`); `solve` and `restart` live in the base type. A solver never modifies its configuration.
- **Algorithms and linear algebra**: the algorithms (`hompack_normal_flow`, `hompack_ode_tracker`, `hompack_augmented`) do not depend on how the Jacobian is stored; the solver modules (`hompack_nf`, `hompack_df`, `hompack_qf` for dense Jacobians, `hompack_ns`, `hompack_ds`, `hompack_qs` for sparse ones) combine them with a storage format. The tangent and the Newton step come from an extension of `homotopy_linearization` (dense in `src/hompack_linearization.f90`, sparse in `src/hompack_sparse_linearization.f90`).
- **Type names**: no `_t` suffix for derived types; it is used only for the abstract interfaces of procedures (e.g. `f_t`).
- **Implicit typing**: Not allowed.
- **Thread safety**: no module variables that change, and no `save`. No functions with a `character(len=:), allocatable` result either, because gfortran stores its length in static memory: return a fixed length, or use a subroutine. No Fortran I/O in `src/`, not even an internal `write`, because the I/O library of gfortran has data races.
- **Interfaces**: Explicit interfaces required for BLAS and LAPACK calls — see `src/hompack_blas_interfaces.f90` and `src/hompack_lapack_interfaces.f90`.
- **Precision**: Use kinds defined in `src/hompack_kinds.f90` instead of hard-coded precision specifiers.
- **Tests**: behavior shared by all solvers (life cycle, argument validation, problem types, monitor) belongs in `test/common/test_conformance.f90`, which every solver test runs; solver tests only cover what is specific to the method. Tests of a module's routines go in the test program of that module (e.g. `test_core.f90` for `hompack_homotopy`).
- **Documentation**: comments use FORD syntax (`!!`). `[[name]]` links only resolve to public entities (use backticks for private ones, and `[[type:binding]]` for type-bound procedures); build with `ford ./api-doc-ford.md`, which should give no warnings.
- The project links against **OpenBLAS** (`link = ["openblas"]` in `fpm.toml`).

## Important notes

- Do **not** edit files under `external/` — these are vendored reference BLAS/LAPACK routines.
- Do **not** edit files under `_site/`, `build/`, or `builddir/` — these are generated artifacts.
- Do **not** edit files under `original/`; they are kept for reference.
- Do **not** build on or extend the code in `legacy/`; it is to be ported into `src/` and then deleted.
