# C interface

The public header is [`include/hompack/hompack.h`](include/hompack/hompack.h).
The currently supported interface is the modern object interface of the `nf`
solver.

The API uses an opaque `hompack_nf_solver` handle, C callback functions, and
caller-owned arrays. It can be used directly from C, C++, or through Python's
`ctypes` module. The Jacobian
callbacks `fjac` and `rhojac` are optional; if null, forward finite differences are used. When
provided, they fill the full Jacobian in one call, as a column-major (Fortran-order) matrix with
leading dimension `n`, i.e. `jac[i + j*n]` is the derivative of component `i` with respect to
variable `j`. For `rhojac`, the matrix has `n + 1` columns and column 0 is the derivative with
respect to `lambda`.

An optional `monitor` callback in `hompack_nf_callbacks` is called after every step along the
curve with the step count, the number of evaluations, the arc length, `lambda` and the current
`x`. It replaces the former logical-unit output: log, plot or collect the progress in any way
you like. If it returns a nonzero value, the solve stops at the current point and returns
`HOMPACK_NF_STOPPED`; a stopped solve cannot be restarted.

```c
#include <hompack/hompack.h>

hompack_nf_solver *solver = hompack_nf_create();
hompack_nf_callbacks callbacks = {
    .f = f,
    .fjac = fjac,
    .rho = NULL,
    .rhojac = NULL,
    .data = user_data
};

int status = hompack_nf_initialize(
    solver, HOMPACK_PROBLEM_ZERO_FIND, n, 0, &callbacks, NULL
);

hompack_nf_result result;
double solution[n];
status = hompack_nf_solve(
    solver, initial_guess, (size_t)n, NULL, 0, solution, (size_t)n, &result
);

hompack_nf_destroy(solver);
```

Each callback returns an `int`: `0` on success, or any nonzero value to abort the solve, which
then returns `HOMPACK_NF_CALLBACK_ERROR`. No callback is called after one has failed, and the
solve cannot be resumed with `hompack_nf_restart()`; initialize the solver again to start over.
The callback must catch any exception or error of its own and convert it into a nonzero return
value, since it must not propagate through the library.

The callback arrays have the dimensions supplied to `hompack_nf_initialize()`: `x` and `v`
contain `n` values, while `a` contains `dima` values for curve-tracking problems. The caller
must keep callback code and callback data alive until the solver is destroyed or reinitialized.
