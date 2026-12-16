# Plan: modernization of the sparse-Jacobian solvers (`ds`, `ns`, `qs`)

The three sparse methods are the dense methods with different linear algebra. So the algorithms
of v0.2.0 are made independent of the linear algebra, and a sparse backend is added to them,
instead of porting the `fixp*s` and `step*s` routines. Only the sparse kernels are ported.
`hompack_global_legacy` gets no replacement: everything it held belongs to the solver object,
which makes the solvers thread-safe.

## Decisions

1. The symmetric skyline format (`MODE = 1`) is dropped. The only format is CSR.
2. A sparse direct solver is written in wave 6, with no new dependency. Its benchmark decides
   whether it or GMRES is the default.
3. The default `hmax` grows with the problem size, also for `nf` and `qf`:
   `max(1, 0.1*sqrt(n))` (done). Plain `sqrt(n)` is unsafe: it makes `nf` and `qf` jump to
   another curve in the fold problem with `mu = 9`, `n = 25`.

## Findings about the legacy code

| Finding | Evidence | Consequence |
|---|---|---|
| `stepns`, `rootns` and `fixpds` match `stepnf`, `rootnf` and `fixpdf`, except for the tangent | run: `nf` and `df` make exactly as many Jacobian evaluations as the original `ns` and `ds` (wave 0) | share the code |
| `qs` uses full Newton steps in a hyperplane, not Broyden updates | read | needs its own corrector |
| `ILUFDS` reads past the end of a row, and is wrong unless every row stores the last column | run: for the CSR matrix `[2 0 0; 0 2 1; 1 0 2]`, pivot 1.5 instead of 2 | rewrite |
| `qs` stalls if `ansae = 0`, because its ideal error becomes zero | run | use the step-size rule of `qf` |
| `IDLERR` of `STEPQS` is a saved local variable | read | state belongs to the solver |
| After `IFLAG = 2` or `3`, the sparsity arrays of the user are deallocated | read | the solver owns the pattern |
| A GMRES failure is fatal, and reported as a rank loss | read | reduce the step first; new status code |
| The default `hmax = 1` makes the number of steps grow with `sqrt(n)` | run: fold problem, `mu = 9`, `n = 10000`: 119 Jacobians with `ns`, 23 with `hmax = 10` | scale the default |
| GMRES with ILU(0) survives folds, but scales poorly | run: `n = 22500` takes 52 to 138 s | direct solver |

## Target design

```
hompack_sparse_matrix     CSR pattern: validate, sort, add diagonal, colour columns
hompack_gmres, _ilu       pure kernels, no module state
hompack_linearization     abstract: evaluate(y) / tangent / newton_step
  |- dense                QR with column pivoting (`nf`, `df`)
  `- sparse               bordered system [J; ypold], GMRES or direct
hompack_normal_flow       shared core -> nf_solver, ns_solver
hompack_ode_tracker       shared core -> df_solver, ds_solver
hompack_augmented         shared core -> qf_solver (Broyden, own QR), qs_solver (Newton)
```

* The sparsity pattern is given once, to `initialize`; callbacks only fill in values:
  `fjacs(n, nnz, x, values, ierr, data)` and
  `rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)`.
* `drho_dlambda` is a separate dense vector, without the sign change of the legacy code.
* The user does not need to store the diagonal, nor to sort the columns.
* `xf_callbacks` and the new `xs_callbacks` extend `problem_callbacks`, which holds `f`, `rho`, `rhoa`,
  `monitor` and `data`.
* The Jacobian callbacks stay optional: finite differences use a colouring of the columns.

## Waves

Each wave ends with all tests passing, and can be merged on its own.

| # | Content | Done when | Status |
|---|---|---|---|
| 0 | Test problems and reference data from the original code | Data and problems are in `test/common` | done |
| 1 | Dense refactoring: linearization type, three shared cores, split callbacks | Dense results and evaluation counts are unchanged | done |
| 2 | Sparse kernels: CSR, ILU(0), GMRES, colouring | Unit tests pass against dense LAPACK, including the `ILUFDS` case | done |
| 3 | Sparse linearization and `ns_solver` | Conformance suite passes; with a full pattern, `ns` matches `nf` | done |
| 4 | `ds_solver`, then `qs_solver` | As wave 3; `qs` works with zero `answer_atol` | done |
| 5 | C API (0-based indices, ABI version 3), examples, README, FORD | C tests and export check pass | done |
| 6 | Sparse direct LU with a fill-reducing ordering; choice of the default | Fold problem compared up to `n = 22500` | done |
| 7 | Delete the ported legacy files; thread test; prepare release v0.3.0 | Only the polynomial code is left here | done |

Notes:

* `hompack_core_legacy.f` only keeps the routines of the polynomial solver. The "expert" routines
  `STEPNX` and `ROOTNX`, which leave the linear algebra to the caller, were not ported; they
  remain in `original/`.
* GMRES restarts at a dimension of 50, not 8. In the fold problem with `n = 22500`, the hardest
  of four systems needs 1142 iterations instead of 6881 (7 s instead of 20 s). One system still
  takes seconds, so the direct solver of wave 6 matters for large problems.
* The last row of the bordered matrix is the previous tangent, not a unit vector as in the
  legacy code. It takes 20 to 40 % fewer iterations to find the tangent, and needs no choice of
  `k`. If the new tangent is orthogonal to it, another vector is tried before reporting a rank
  loss.
* The Newton step is only solved to a relative residual of `1e-6`, which halves its iterations
  without changing the results.
* `qs` takes its Newton step directly in the hyperplane normal to the previous tangent, which is
  the last row of the bordered matrix. So it solves one linear system per iteration, not two.
* GMRES cannot detect every rank loss: it stops at once if the previous tangent still solves the
  system. Only rows of zeros are checked for. The direct solver detects them, from an
  estimate of the condition number.
* The fold problem with `mu = 9`, `n = 22500` takes 28 s with `ns`, mostly in GMRES.
* Wave 6, direct against iterative (`ns`, release build; both take the same steps):

  | Problem | `n` | Direct | Iterative |
  |---|---:|---:|---:|
  | Fold, `mu = 9` (no folds) | 10000 | 0.7 s | 2.1 s |
  | | 22500 | 2.1 s | 27 s |
  | Fold, two folds | 10000 | 13 s | 39 s |
  | | 22500 | 44 s | 568 s |
  | 3D Bratu | 1000 | 0.14 s | 0.02 s |
  | | 8000 | 12 s | 0.3 s |

  The direct solver is the default, because it never was much slower in 2D, and does not fail or
  miss a rank loss. In 3D the fill-in is large (5.8 million nonzeros in `L` for `n = 27000`, 9 s
  per factorization), so the iterative solver remains as an option, `linear_solver`. Grouping
  columns with the same pattern (supernodes) should make the factorization faster.
* Wave 5 changed the C ABI to version 3, so `hompack-python` needs a matching update. Functions
  were only added, and the existing ones did not change.
* The thread test of wave 7 found a race: gfortran stores the length of `character(len=:),
  allocatable` function results in static memory. About 1 % of the messages about invalid
  patterns were wrong. No function has such a result any more.
* Helgrind and DRD found another race, in the I/O library of gfortran, reached by the internal
  `write` in those same messages. The library does no Fortran I/O any more.

## Reference data

`scripts/reference_sparse.f90` runs the original code on the problems of
`test/common/test_sparse_problems.f90`, and prints the values stored there. See its header for
how to build it.
