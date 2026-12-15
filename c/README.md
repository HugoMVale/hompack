# C interface

The public header is [`include/hompack/hompack.h`](include/hompack/hompack.h).
The currently supported interfaces are the object interfaces of the normal-flow (`nf`),
ordinary differential equation (`df`) and augmented Jacobian matrix (`qf`) solvers.
It is designed to be used directly from C or C++, and as the base of bindings for other
languages through their C foreign-function interface (for example, Python's `ctypes`).

Status codes (`hompack_status_code`), callback types (`hompack_f_fn`, ...) and the result
structure (`hompack_result`) are shared by all solvers; the handle, the configuration and the
functions of each solver carry its name (`hompack_nf_*`, `hompack_df_*`, `hompack_qf_*`). The
text below uses `nf`; unless noted otherwise, it applies to `df` and `qf` with the names changed.

Complete programs are in [`example/nf_zero_find.c`](example/nf_zero_find.c) (zero finding
with `nf`), [`example/df_curve_track.c`](example/df_curve_track.c) (curve tracking with
`df`) and [`example/qf_fixed_point.c`](example/qf_fixed_point.c) (fixed point with `qf`).

## Overview

```c
#include <hompack/hompack.h>

hompack_nf_solver *solver = hompack_nf_create();

/* Fixed-point or zero-finding problem: f is required, fjac and monitor may be NULL. */
int status = hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, n,
                               f, fjac, monitor, user_data, NULL);

double x[n];
hompack_result result;
status = hompack_nf_solve(solver, x0, NULL, x, &result);
while (status == HOMPACK_ITER_LIMIT) {
    status = hompack_nf_restart(solver, x, &result);
}
if (status != HOMPACK_SUCCESS) {
    fprintf(stderr, "%s\n", hompack_nf_message(solver));
}

hompack_nf_destroy(solver);
```

Curve tracking is initialized with `hompack_nf_init_rho(solver, n, dima, rho, rhojac,
monitor, user_data, config)`, and the parameter vector `a` is passed to `hompack_nf_solve`.
For the other problem types, `a` must be `NULL`. `hompack_df_init_rho` takes one more
callback, `rhoa`, after `rhojac` (see below).

An initialized solver can solve any number of times, each time starting anew from the given
point. A solve that ended with `HOMPACK_ITER_LIMIT` or `HOMPACK_TOL_INCREASED` can instead
be continued with `hompack_nf_restart`.

## Callbacks

Every callback receives the problem dimensions (`n`, and `dima` for `rho` and `rhojac`) and
the `data` pointer given at initialization, and returns `0` on success. Any nonzero value
aborts the solve, which returns `HOMPACK_CALLBACK_ERROR`; for the `monitor`, it stops the
solve at the current point, which returns `HOMPACK_STOPPED`. No callback is called after
one has failed or requested a stop.

- `x`, `v` and `a` are contiguous arrays of `n`, `n` and `dima` values.
- The Jacobian callbacks fill the whole matrix in a single call, column-major (Fortran order)
  with leading dimension `n`: `jac[i + j*n]`. `fjac` fills an `n` by `n` matrix; `rhojac`
  fills `n` by `n + 1`, where column 0 is the derivative with respect to `lambda`.
- `fjac` and `rhojac` are optional. If null, the Jacobian is approximated by forward finite
  differences, at the cost of `n` (or `n + 1`) extra evaluations of `f` (or `rho`).
- The `monitor` is called after every accepted step along the curve with the step count, the
  number of evaluations, the arc length, `lambda` and the current `x`.
- `df` only: `rhoa` (optional) overwrites `a` with the parameter vector for which the zero
  curve passes through the given point. The solver calls it when it restarts the curve, which
  removes the integration error made until then, provided that the solutions of
  `rho(a, 1, x) = 0` do not depend on `a`.
- The arrays passed to a callback are valid only for the duration of the call. Copy what you
  need to keep; do not write to `x`, or to `a` other than in `rhoa`.
- A NaN or Inf in the output of `f`, `rho` or a Jacobian is not an error: the solver reduces
  the step size to avoid it, and returns `HOMPACK_NONFINITE` if it cannot.

Rules for callback code:

- It must not let an exception, `longjmp` or other non-local exit propagate through the
  library. Catch it inside the callback, store it, return a nonzero value, and handle it after
  `hompack_nf_solve` or `hompack_nf_restart` returns.
- It must not call any `hompack_nf_*` function on the solver that is calling it.
- The callback functions and `data` must stay valid until the solver is destroyed or
  reinitialized. Bindings that create callback objects dynamically must keep a reference to
  them for that long.

Notes for Python `ctypes` bindings:

- `ctypes` does not propagate an exception raised inside a `CFUNCTYPE` callback: it prints
  it and returns 0, which the solver reads as success. Wrap every callback body in
  `try`/`except`, store the exception, return a nonzero value, and re-raise it after
  `hompack_nf_solve` or `hompack_nf_restart` returns.
- Arrays received by a callback can be wrapped without copying with
  `numpy.ctypeslib.as_array(ptr, shape=(n,))`; for a Jacobian with `ncols` columns,
  `numpy.ctypeslib.as_array(jac, shape=(ncols, n)).T` is a writable `n` by `ncols` view in
  the expected column-major layout. Such views are subject to the lifetime rule above.

## Arrays and sizes

The library does not know the size of the arrays it receives: `x0` and `x` must hold `n`
values, and `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left
untouched and the optional result is zeroed.

## Status and messages

Every function that performs an operation returns a `hompack_status_code`. A description
of the most recent operation, including the reason for an input error, is returned by
`hompack_nf_message(solver)`. The string is owned by the solver and is overwritten by the
next operation on it. `hompack_status_string(code)` returns a static description of any
status code.

`hompack_nf_get_config` returns the configuration in effect, with the defaults substituted
for nonpositive inputs. Solving does not modify it. When the requested tolerances cannot be
achieved, the solver returns `HOMPACK_TOL_INCREASED` and reports the lower bounds it has set
on them in `rtol_min` and `atol_min` of `hompack_result`; `hompack_nf_restart` continues with
those.

## Configuration

Populate a `hompack_nf_config` with `hompack_nf_config_defaults` and change only the fields
of interest. A zero-initialized configuration is rejected, because its tolerances and
`max_steps` are zero. Passing `NULL` selects the defaults.

`hompack_qf_config` has the same fields as `hompack_nf_config`; the default of `bmax` differs.
The `qf` solver updates an approximation of the Jacobian instead of evaluating it at every
iteration, so it suits problems whose Jacobian is expensive; `njev` counts evaluations of the Jacobian callback, and `nfev` those of `f` or `rho`, including finite differences.

`hompack_df_config` has three fields: `answer_tol`, the tolerance of the solution; `track_tol`, the
tolerance while following the curve (nonpositive: chosen from `answer_tol`); and `max_steps`.
Without a Newton correction, the accuracy of `df` can be limited by finite-difference
Jacobians, and, for curve tracking without `rhoa`, by `track_tol`.

## Threads

Distinct solver handles are independent and can be used concurrently from different threads.
A single handle must not be used by two threads at the same time.

## ABI version

`HOMPACK_ABI_VERSION` in the header is incremented whenever a function signature, a struct
layout or an enumeration value changes. Bindings that mirror the declarations, rather than
compiling against the header, should check that `hompack_abi_version()` returns the value
they were written for.
