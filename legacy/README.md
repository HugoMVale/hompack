# Legacy sources awaiting modernization

The code in this directory is **not built, tested or documented**. It is the starting point for
the modernization of the polynomial system solver (`polsys1h`), and each file is to be deleted
once its replacement is in `src` and `test`.

* `src/`: the driver of the polynomial solver (`hompack_poly.f`), and the routines and global
  arrays that it needs. The global arrays must not be ported: the library is thread-safe.
* `test/`: the test program of the polynomial solver, and its input data.
* `PLAN.md`: the plan for the sparse solvers, which is complete. It is kept for its decisions,
  findings and benchmarks.

The untouched original distribution is in [`../original`](../original).
