# C interface

The public header is [`include/hompack/hompack.h`](include/hompack/hompack.h).
The currently supported interface is the modern object interface of the `nf`
solver.

The API uses an opaque `hompack_nf_solver` handle, C callback functions, and
caller-owned arrays. It can be used directly from C, C++, or through Python's
`ctypes` module. Jacobian column indices passed to callbacks are zero-based.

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

The callback arrays have the dimensions supplied to `hompack_nf_initialize()`: `x` and `v`
contain `n` values, while `a` contains `dima` values for curve-tracking problems. All elements
of `v` are zero on entry to every callback, so only the nonzero ones need to be set. The caller
must keep callback code and callback data alive until the solver is destroyed or reinitialized.
