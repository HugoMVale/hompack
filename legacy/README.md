# Legacy sources awaiting modernization

The code in this directory is **not built, tested or documented**. It is the starting point for
the modernization of the sparse solvers (`ds`, `ns`, `qs`) and of the polynomial system solver,
and each file is to be deleted once its replacement is in `src` and `test`.

* `src/`: the parts of HOMPACK90 that are still to be ported, split by method.
* `PLAN.md`: the plan for the sparse solvers, and its progress.
* `test/`: the drivers of the sparse (`test_s.f90`) and polynomial (`test_p.f90`) solvers, and
  the input data of the latter, and the generator of the reference data of the sparse tests
  (`reference_sparse.f90`).

The untouched original distribution is in [`../original`](../original).
