# C interface

The public header is [`include/hompack/hompack.h`](include/hompack/hompack.h).
The currently supported interface is the object interface of the normal-flow (`nf`) solver.
It is designed to be used directly from C or C++, and as the base of bindings for other
languages through their C foreign-function interface (for example, Python's `ctypes`).

## Overview

```c
#include <hompack/hompack.h>

hompack_nf_solver *solver = hompack_nf_create();

/* Fixed-point or zero-finding problem: f is required, fjac and monitor may be NULL. */
int status = hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, n,
                               f, fjac, monitor, user_data, NULL);

double x[n];
hompack_nf_result result;
status = hompack_nf_solve(solver, x0, NULL, x, &result);
while (status == HOMPACK_NF_ITER_LIMIT) {
    status = hompack_nf_restart(solver, x, &result);
}
if (status != HOMPACK_NF_SUCCESS) {
    fprintf(stderr, "%s\n", hompack_nf_message(solver));
}

hompack_nf_destroy(solver);
```

Curve tracking is initialized with `hompack_nf_init_rho(solver, n, dima, rho, rhojac,
monitor, user_data, config)`, and the parameter vector `a` is passed to `hompack_nf_solve`.
For the other problem types, `a` must be `NULL`.

A solver is solved once per initialization. A solve that ended with
`HOMPACK_NF_ITER_LIMIT` or `HOMPACK_NF_TOL_INCREASED` can be continued with
`hompack_nf_restart`; any other outcome requires a new initialization.

## Callbacks

Every callback receives the problem dimensions (`n`, and `dima` for `rho` and `rhojac`) and
the `data` pointer given at initialization, and returns `0` on success. Any nonzero value
aborts the solve, which returns `HOMPACK_NF_CALLBACK_ERROR`; for the `monitor`, it stops the
solve at the current point, which returns `HOMPACK_NF_STOPPED`. No callback is called after
one has failed or requested a stop.

- `x`, `v` and `a` are contiguous arrays of `n`, `n` and `dima` values.
- The Jacobian callbacks fill the whole matrix in a single call, column-major (Fortran order)
  with leading dimension `n`: `jac[i + j*n]`. `fjac` fills an `n` by `n` matrix; `rhojac`
  fills `n` by `n + 1`, where column 0 is the derivative with respect to `lambda`.
- `fjac` and `rhojac` are optional. If null, the Jacobian is approximated by forward finite
  differences, at the cost of `n` (or `n + 1`) extra evaluations of `f` (or `rho`).
- The `monitor` is called after every step along the curve with the step count, the number
  of evaluations, the arc length, `lambda` and the current `x`.

Rules for callback code:

- It must not let an exception, `longjmp` or other non-local exit propagate through the
  library. Catch it inside the callback, store it, return a nonzero value, and handle it after
  `hompack_nf_solve` or `hompack_nf_restart` returns.
- It must not call any `hompack_nf_*` function on the solver that is calling it.
- The callback functions and `data` must stay valid until the solver is destroyed or
  reinitialized. Bindings that create callback objects dynamically must keep a reference to
  them for that long.

## Arrays and sizes

The library does not know the size of the arrays it receives: `x0` and `x` must hold `n`
values, and `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left
untouched and the optional result is zeroed.

## Status and messages

Every function that performs an operation returns a `hompack_nf_status_code`. A description
of the most recent operation, including the reason for an input error, is returned by
`hompack_nf_message(solver)`. The string is owned by the solver and is overwritten by the
next operation on it. `hompack_nf_status_string(code)` returns a static description of any
status code.

`hompack_nf_get_config` returns the configuration in effect, including tolerances increased by
the solver and defaults substituted for nonpositive inputs.

## Configuration

Populate a `hompack_nf_config` with `hompack_nf_config_defaults` and change only the fields
of interest. A zero-initialized configuration is rejected, because its tolerances and
`max_steps` are zero. Passing `NULL` selects the defaults.

## Threads

Distinct solver handles are independent and can be used concurrently from different threads.
A single handle must not be used by two threads at the same time.

## ABI version

`HOMPACK_ABI_VERSION` in the header is incremented whenever a function signature, a struct
layout or an enumeration value changes. Bindings that mirror the declarations, rather than
compiling against the header, should check that `hompack_abi_version()` returns the value
they were written for.
