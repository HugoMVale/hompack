#ifndef HOMPACK_H
#define HOMPACK_H

#ifdef __cplusplus
#define HOMPACK_EXTERN extern "C"
#else
#define HOMPACK_EXTERN extern
#endif

/**
 * @brief Version of the C ABI declared in this header.
 *
 * It changes whenever a function is added, or a function signature, a struct layout or an
 * enumeration value changes.
 * Bindings that mirror the declarations (for example, Python's `ctypes`) should compare it
 * with hompack_abi_version() before calling anything else.
 */
#define HOMPACK_ABI_VERSION 3

/**
 * @brief Problem types supported by the solvers.
 */
enum hompack_problem_type {
    /** Solve a fixed-point equation `f(x) = x`. */
    HOMPACK_PROBLEM_FIX_POINT = 0,
    /** Solve a zero-finding equation `f(x) = 0`. */
    HOMPACK_PROBLEM_ZERO_FIND = -1,
    /** Track a zero curve of a general homotopy `rho(a, lambda, x) = 0`. */
    HOMPACK_PROBLEM_CURVE_TRACK = -2
};

/**
 * @brief Status codes returned by all solvers.
 */
enum hompack_status_code {
    /** No operation has been performed. */
    HOMPACK_NONE = 0,
    /** The operation completed successfully. */
    HOMPACK_SUCCESS = 1,
    /** Requested tolerances were increased before returning; the solve can be restarted. */
    HOMPACK_TOL_INCREASED = 2,
    /** The configured iteration limit was reached; the solve can be restarted. */
    HOMPACK_ITER_LIMIT = 3,
    /** The Jacobian lost full rank. */
    HOMPACK_RANK_LOSS = 4,
    /** The zero curve was lost. */
    HOMPACK_LOST_CURVE = 5,
    /** A Newton iteration failed to converge. */
    HOMPACK_NEWTON_FAILED = 6,
    /** One or more input arguments are invalid. */
    HOMPACK_INPUT_ERROR = 7,
    /** Memory allocation failed. */
    HOMPACK_MEMORY_ERROR = 8,
    /** A user callback returned a nonzero value. */
    HOMPACK_CALLBACK_ERROR = 9,
    /** A BLAS or LAPACK routine rejected an argument; this is a bug in the library. */
    HOMPACK_INTERNAL_ERROR = 10,
    /** The monitor callback returned a nonzero value; the solve was stopped at the current point. */
    HOMPACK_STOPPED = 11,
    /** A callback returned NaN or Inf at the initial point, or at points that could not be
     *  avoided by reducing the step size. */
    HOMPACK_NONFINITE = 12,
    /** The point at `lambda = 1` could not be located accurately. */
    HOMPACK_INACCURATE = 13,
    /** The solution of a sparse linear system failed. */
    HOMPACK_LINEAR_FAILED = 14
};

/**
 * @brief Methods that solve the linear systems, for the solvers for sparse Jacobians.
 */
enum hompack_linear_solver {
    /** LU factorization, with an ordering that reduces its fill-in. It is the recommended one:
     *  it is accurate, and detects when the Jacobian loses rank. However, the factors can need
     *  much more memory than the Jacobian, above all for problems in three dimensions. */
    HOMPACK_LINEAR_DIRECT = 1,
    /** GMRES method, preconditioned with an incomplete factorization, ILU(0). It needs little
     *  memory, but can take many iterations or fail (`HOMPACK_LINEAR_FAILED`), even if the
     *  Jacobian has full rank: then, try the direct solver. It may not detect a rank loss, and
     *  instead report another failure. */
    HOMPACK_LINEAR_ITERATIVE = 2
};

/*
 * Callbacks
 * ---------
 * All arrays are allocated by the library and contiguous. They are valid only for the
 * duration of the call: a callback must not keep a pointer to them (bindings that wrap them
 * in views, such as NumPy arrays, must copy what they keep). Input arrays must not be
 * modified. Dense matrices are stored in column-major (Fortran) order with leading dimension
 * `n`. Of sparse matrices, only the nonzeros are stored, in the order of the sparsity pattern
 * given at initialization.
 *
 * Each callback returns 0 on success, or any nonzero value to abort the solve, which then
 * returns `HOMPACK_CALLBACK_ERROR` (or `HOMPACK_STOPPED` for the monitor). Non-finite
 * outputs (NaN, Inf) are not errors: the solver reduces the step size to avoid them, and
 * returns `HOMPACK_NONFINITE` if it cannot. A callback must not let an exception,
 * `longjmp` or other non-local exit propagate through the library, and must not call any
 * `hompack_*` function on the solver that is calling it.
 */

/**
 * @brief Evaluate the function of a fixed-point or zero-finding problem.
 *
 * @param n    `==>` Problem dimension.
 * @param x    `==>` Independent variable, `n` values.
 * @param v    `<==` Function value `f(x)`, `n` values.
 * @param data `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_f_fn)(
    int n,
    const double* x,
    double* v,
    void* data);

/**
 * @brief Evaluate the Jacobian of `f`.
 *
 * @param n    `==>` Problem dimension.
 * @param x    `==>` Independent variable, `n` values.
 * @param jac  `<==` `n` by `n` matrix: `jac[i + j*n]` is the derivative of `f[i]` with
 *                   respect to `x[j]`.
 * @param data `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_fjac_fn)(
    int n,
    const double* x,
    double* jac,
    void* data);

/**
 * @brief Evaluate the nonzeros of the Jacobian of `f`.
 *
 * @param n      `==>` Problem dimension.
 * @param nnz    `==>` Number of nonzeros in the sparsity pattern, `row_ptr[n]`.
 * @param x      `==>` Independent variable, `n` values.
 * @param values `<==` Nonzeros of the Jacobian, `nnz` values: `values[p]` is the derivative of
 *                     `f[i]` with respect to `x[col_ind[p]]`, for `p` from `row_ptr[i]` to
 *                     `row_ptr[i + 1] - 1`.
 * @param data   `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_fjacs_fn)(
    int n,
    int nnz,
    const double* x,
    double* values,
    void* data);

/**
 * @brief Evaluate a general homotopy function `rho(a, lambda, x)`.
 *
 * @param n      `==>` Problem dimension.
 * @param dima   `==>` Dimension of the parameter vector `a`.
 * @param a      `==>` Parameter vector, `dima` values.
 * @param lambda `==>` Homotopy parameter.
 * @param x      `==>` Independent variable, `n` values.
 * @param v      `<==` Homotopy function value, `n` values.
 * @param data   `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_rho_fn)(
    int n,
    int dima,
    const double* a,
    double lambda,
    const double* x,
    double* v,
    void* data);

/**
 * @brief Evaluate the Jacobian of `rho` with respect to `(lambda, x)`.
 *
 * @param n      `==>` Problem dimension.
 * @param dima   `==>` Dimension of the parameter vector `a`.
 * @param a      `==>` Parameter vector, `dima` values.
 * @param lambda `==>` Homotopy parameter.
 * @param x      `==>` Independent variable, `n` values.
 * @param jac    `<==` `n` by `n + 1` matrix. Column 0 (`jac[i]`) is the derivative of
 *                     `rho[i]` with respect to `lambda`, and column `j + 1`
 *                     (`jac[i + (j + 1)*n]`) is the derivative with respect to `x[j]`.
 * @param data   `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_rhojac_fn)(
    int n,
    int dima,
    const double* a,
    double lambda,
    const double* x,
    double* jac,
    void* data);

/**
 * @brief Evaluate the nonzeros of the Jacobian of `rho` with respect to `x`, and the
 * derivative of `rho` with respect to `lambda`.
 *
 * @param n            `==>` Problem dimension.
 * @param dima         `==>` Dimension of the parameter vector `a`.
 * @param nnz          `==>` Number of nonzeros in the sparsity pattern, `row_ptr[n]`.
 * @param a            `==>` Parameter vector, `dima` values.
 * @param lambda       `==>` Homotopy parameter.
 * @param x            `==>` Independent variable, `n` values.
 * @param values       `<==` Nonzeros of the Jacobian, `nnz` values: `values[p]` is the
 *                           derivative of `rho[i]` with respect to `x[col_ind[p]]`, for `p`
 *                           from `row_ptr[i]` to `row_ptr[i + 1] - 1`.
 * @param drho_dlambda `<==` Derivative of `rho` with respect to `lambda`, `n` values.
 * @param data         `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_rhojacs_fn)(
    int n,
    int dima,
    int nnz,
    const double* a,
    double lambda,
    const double* x,
    double* values,
    double* drho_dlambda,
    void* data);

/**
 * @brief Recompute the parameter vector `a` such that the zero curve passes through a point.
 *
 * Used by the `df` and `ds` solvers when they restart a curve, to remove the integration error made
 * until then. This only works if the solutions of `rho(a, 1, x) = 0` do not depend on `a`.
 * The solve is abandoned (`HOMPACK_LOST_CURVE`) if a component of `a` changes by more than
 * one plus its previous magnitude.
 *
 * @param n      `==>` Problem dimension.
 * @param dima   `==>` Dimension of the parameter vector `a`.
 * @param a      `<=>` Parameter vector, `dima` values. On input, its current value.
 * @param lambda `==>` Homotopy parameter of the point, less than 1.
 * @param x      `==>` Independent variable of the point, `n` values.
 * @param data   `==>` User data pointer given at initialization.
 * @return 0 on success, nonzero to abort the solve.
 */
typedef int (*hompack_rhoa_fn)(
    int n,
    int dima,
    double* a,
    double lambda,
    const double* x,
    void* data);

/**
 * @brief Monitor the progress of the curve tracking.
 *
 * Called after every accepted step along the curve; a failed step is not reported. The last
 * step taken before convergence crosses `lambda = 1`, so the last reported `lambda` can
 * exceed 1; the solution at `lambda = 1` is then computed by root-finding and is not
 * reported here. The `df` and `ds` solvers can also go back from a step that passed
 * `lambda = 1`, so the next `s` they report can be smaller than the previous one.
 *
 * @param n      `==>` Problem dimension.
 * @param step   `==>` Cumulative number of steps taken along the curve, starting at 1. The
 *                     count continues across restarts.
 * @param nfev   `==>` Number of evaluations of `f` or `rho` performed so far, including
 *                     those of finite differences.
 * @param njev   `==>` Number of evaluations of the Jacobian callback performed so far.
 * @param s      `==>` Arc length of the curve followed so far.
 * @param lambda `==>` Current value of the homotopy parameter.
 * @param x      `==>` Current value of the independent variable, `n` values.
 * @param data   `==>` User data pointer given at initialization.
 * @return 0 to continue. Any nonzero value stops the solve, which then returns
 * `HOMPACK_STOPPED` with the current point as the result. A stopped solve cannot be
 * restarted.
 */
typedef int (*hompack_monitor_fn)(
    int n,
    int step,
    int nfev,
    int njev,
    double s,
    double lambda,
    const double* x,
    void* data);

/**
 * @brief Result metadata returned by solve and restart operations.
 */
typedef struct hompack_result {
    /** Arc length of the tracked zero curve. */
    double arc_length;
    /** Final homotopy parameter. */
    double lambda;
    /** Number of evaluations of `f` or `rho`, including those of finite differences. */
    int nfev;
    /** Number of evaluations of the Jacobian callback; zero if the Jacobian is approximated
     *  by finite differences. */
    int njev;
    /** Cumulative number of steps taken along the curve, across restarts. */
    int steps;
    /** Lower bound on the relative tolerances, set by the solver when the requested ones
     *  cannot be achieved (`HOMPACK_TOL_INCREASED`); zero if none. Requested tolerances
     *  below it are replaced by it. */
    double rtol_min;
    /** Lower bound on the absolute tolerances, like `rtol_min`. */
    double atol_min;
} hompack_result;

/**
 * @brief Return the ABI version of the library; compare with `HOMPACK_ABI_VERSION`.
 */
HOMPACK_EXTERN int hompack_abi_version(
    void);

/**
 * @brief Return a static description of a status code.
 *
 * @param code `==>` One of the `hompack_status_code` values. Unknown codes are allowed.
 * @return NUL-terminated string with static storage duration; never null.
 */
HOMPACK_EXTERN const char* hompack_status_string(
    int code);

/*
 * Normal-flow (nf) solver
 * -----------------------
 */

/**
 * @brief Opaque normal-flow solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_nf_solver hompack_nf_solver;

/**
 * @brief Configuration for the normal-flow solver.
 *
 * Populate it with hompack_nf_config_defaults() and change only the fields of interest. The
 * step-size parameters and `track_rtol`/`track_atol` take an internal default when nonpositive; the
 * values in effect can be read with hompack_nf_get_config() after initialization. The
 * step-size parameters must satisfy `hmin <= hmax`, `bmin <= 1` and `bmax >= 1`.
 */
typedef struct hompack_nf_config {
    /** Relative error tolerance for the tracking iteration; nonpositive: `0.5*sqrt(answer_rtol)`. */
    double track_rtol;
    /** Absolute error tolerance for the tracking iteration; nonpositive: `0.5*sqrt(answer_atol)`. */
    double track_atol;
    /** Relative error tolerance for the final solution; must be positive. */
    double answer_rtol;
    /** Absolute error tolerance for the final solution; must be nonnegative. */
    double answer_atol;
    /** Curvature above which the tolerances are switched to `answer_rtol` and `answer_atol`. */
    double cursw;
    /** Ideal contraction factor of the Newton iteration; nonpositive: 0.5. */
    double lideal;
    /** Ideal residual reduction factor of the Newton iteration; nonpositive: 0.01. */
    double rideal;
    /** Ideal distance factor of the Newton iteration; nonpositive: 0.5. */
    double dideal;
    /** Minimum step size; nonpositive: `(sqrt(n + 1) + 4)*epsilon`. */
    double hmin;
    /** Maximum step size; nonpositive: `max(1, 0.1*sqrt(n))`. */
    double hmax;
    /** Minimum step-size reduction factor; nonpositive: 0.1. */
    double bmin;
    /** Maximum step-size expansion factor; nonpositive: 3. */
    double bmax;
    /** Assumed operating order of the step-size estimate; nonpositive: 2. */
    double p;
    /** Maximum number of tracking steps per solve, or per restart after
     *  `HOMPACK_ITER_LIMIT`. A restart after `HOMPACK_TOL_INCREASED` continues with the
     *  steps left by the interrupted call. */
    int max_steps;
} hompack_nf_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_nf_destroy().
 */
HOMPACK_EXTERN hompack_nf_solver* hompack_nf_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_nf_destroy(
    hompack_nf_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_nf_config_defaults(
    hompack_nf_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of `n` extra evaluations
 * of `f` per Jacobian). `monitor` is optional.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver       `<=>` Opaque solver handle.
 * @param problem_type `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n            `==>` Problem dimension, at least 1.
 * @param f            `==>` Function callback.
 * @param fjac         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor      `==>` Optional progress monitor, or `NULL`.
 * @param data         `==>` User data forwarded unchanged to every callback.
 * @param config       `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_init_f(
    hompack_nf_solver* solver,
    int problem_type,
    int n,
    hompack_f_fn f,
    hompack_fjac_fn fjac,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_nf_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (`n + 1` extra evaluations of `rho` per Jacobian). `monitor` is
 * optional.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver  `<=>` Opaque solver handle.
 * @param n       `==>` Problem dimension, at least 1.
 * @param dima    `==>` Dimension of the parameter vector `a`, at least 1.
 * @param rho     `==>` Homotopy callback.
 * @param rhojac  `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param monitor `==>` Optional progress monitor, or `NULL`.
 * @param data    `==>` User data forwarded unchanged to every callback.
 * @param config  `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_init_rho(
    hompack_nf_solver* solver,
    int n,
    int dima,
    hompack_rho_fn rho,
    hompack_rhojac_fn rhojac,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_nf_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_solve(
    hompack_nf_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_restart(
    hompack_nf_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_nf_get_config(
    const hompack_nf_solver* solver,
    hompack_nf_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_nf_message(
    const hompack_nf_solver* solver);

/*
 * Ordinary differential equation (df) solver
 * ------------------------------------------
 *
 * It follows the zero curve by integrating the differential equation that defines it. It is
 * used like the `nf` solver.
 */

/**
 * @brief Opaque df solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_df_solver hompack_df_solver;

/**
 * @brief Configuration for the df solver.
 *
 * Populate it with hompack_df_config_defaults() and change only the fields of interest. The
 * value of `track_tol` in effect can be read with hompack_df_get_config() after initialization.
 */
typedef struct hompack_df_config {
    /** Local error tolerance used while tracking the curve; nonpositive: `0.5*sqrt(answer_tol)`,
     *  or a hundredth of it for curve tracking without `rhoa`. */
    double track_tol;
    /** Local error tolerance near the solution; must be positive. It is approximately the
     *  accuracy of the solution, except for curve tracking without `rhoa`, where the error
     *  made while tracking with `track_tol` remains. */
    double answer_tol;
    /** Maximum number of tracking steps per solve, or per restart after
     *  `HOMPACK_ITER_LIMIT`. A restart after `HOMPACK_TOL_INCREASED` continues with the
     *  steps left by the interrupted call. */
    int max_steps;
} hompack_df_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_df_destroy().
 */
HOMPACK_EXTERN hompack_df_solver* hompack_df_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_df_destroy(
    hompack_df_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_df_config_defaults(
    hompack_df_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of `n` extra evaluations
 * of `f` per Jacobian; as there is no Newton correction, it can also limit the accuracy of
 * the solution). `monitor` is optional.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver       `<=>` Opaque solver handle.
 * @param problem_type `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n            `==>` Problem dimension, at least 1.
 * @param f            `==>` Function callback.
 * @param fjac         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor      `==>` Optional progress monitor, or `NULL`.
 * @param data         `==>` User data forwarded unchanged to every callback.
 * @param config       `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_df_init_f(
    hompack_df_solver* solver,
    int problem_type,
    int n,
    hompack_f_fn f,
    hompack_fjac_fn fjac,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_df_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (`n + 1` extra evaluations of `rho` per Jacobian). `rhoa` and
 * `monitor` are optional. Without `rhoa`, the parameter vector stays fixed; providing it is
 * recommended if such a function can be written (see hompack_rhoa_fn). The library works on
 * its own copy of `a`, so the array passed to hompack_df_solve() is not modified.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver  `<=>` Opaque solver handle.
 * @param n       `==>` Problem dimension, at least 1.
 * @param dima    `==>` Dimension of the parameter vector `a`, at least 1.
 * @param rho     `==>` Homotopy callback.
 * @param rhojac  `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param rhoa    `==>` Optional parameter callback, or `NULL`.
 * @param monitor `==>` Optional progress monitor, or `NULL`.
 * @param data    `==>` User data forwarded unchanged to every callback.
 * @param config  `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_df_init_rho(
    hompack_df_solver* solver,
    int n,
    int dima,
    hompack_rho_fn rho,
    hompack_rhojac_fn rhojac,
    hompack_rhoa_fn rhoa,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_df_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_df_solve(
    hompack_df_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_df_restart(
    hompack_df_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_df_get_config(
    const hompack_df_solver* solver,
    hompack_df_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_df_message(
    const hompack_df_solver* solver);

/*
 * Augmented Jacobian matrix (qf) solver
 * -------------------------------------
 *
 * It corrects each predicted point with a quasi-Newton iteration, which updates a
 * factorization of the Jacobian instead of evaluating it anew, so it suits problems whose
 * Jacobian is expensive. It is used like the `nf` solver.
 */

/**
 * @brief Opaque qf solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_qf_solver hompack_qf_solver;

/**
 * @brief Configuration for the qf solver.
 *
 * Populate it with hompack_qf_config_defaults() and change only the fields of interest. The
 * step-size parameters and `track_rtol`/`track_atol` take an internal default when nonpositive; the
 * values in effect can be read with hompack_qf_get_config() after initialization. The
 * step-size parameters must satisfy `hmin <= hmax`, `bmin <= 1` and `bmax >= 1`.
 */
typedef struct hompack_qf_config {
    /** Relative error tolerance for the tracking iteration; nonpositive: `0.5*sqrt(answer_rtol)`. */
    double track_rtol;
    /** Absolute error tolerance for the tracking iteration; nonpositive: `0.5*sqrt(answer_atol)`. */
    double track_atol;
    /** Relative error tolerance for the final solution; must be positive. */
    double answer_rtol;
    /** Absolute error tolerance for the final solution; must be nonnegative. */
    double answer_atol;
    /** Minimum step size; nonpositive: `(sqrt(n + 1) + 4)*epsilon`. */
    double hmin;
    /** Maximum step size; nonpositive: `max(1, 0.1*sqrt(n))`. */
    double hmax;
    /** Minimum step-size reduction factor; nonpositive: 0.1. */
    double bmin;
    /** Maximum step-size expansion factor; nonpositive: 7. */
    double bmax;
    /** Maximum number of tracking steps per solve, or per restart after
     *  `HOMPACK_ITER_LIMIT`. A restart after `HOMPACK_TOL_INCREASED` continues with the
     *  steps left by the interrupted call. */
    int max_steps;
} hompack_qf_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_qf_destroy().
 */
HOMPACK_EXTERN hompack_qf_solver* hompack_qf_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_qf_destroy(
    hompack_qf_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_qf_config_defaults(
    hompack_qf_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of `n` extra evaluations
 * of `f` per Jacobian). `monitor` is optional.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver       `<=>` Opaque solver handle.
 * @param problem_type `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n            `==>` Problem dimension, at least 1.
 * @param f            `==>` Function callback.
 * @param fjac         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor      `==>` Optional progress monitor, or `NULL`.
 * @param data         `==>` User data forwarded unchanged to every callback.
 * @param config       `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qf_init_f(
    hompack_qf_solver* solver,
    int problem_type,
    int n,
    hompack_f_fn f,
    hompack_fjac_fn fjac,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_qf_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojac` is optional: if null, the Jacobian is approximated by forward
 * finite differences (`n + 1` extra evaluations of `rho` per Jacobian). `monitor` is
 * optional.
 *
 * The callbacks and `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver  `<=>` Opaque solver handle.
 * @param n       `==>` Problem dimension, at least 1.
 * @param dima    `==>` Dimension of the parameter vector `a`, at least 1.
 * @param rho     `==>` Homotopy callback.
 * @param rhojac  `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param monitor `==>` Optional progress monitor, or `NULL`.
 * @param data    `==>` User data forwarded unchanged to every callback.
 * @param config  `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qf_init_rho(
    hompack_qf_solver* solver,
    int n,
    int dima,
    hompack_rho_fn rho,
    hompack_rhojac_fn rhojac,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_qf_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qf_solve(
    hompack_qf_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qf_restart(
    hompack_qf_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_qf_get_config(
    const hompack_qf_solver* solver,
    hompack_qf_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_qf_message(
    const hompack_qf_solver* solver);

/*
 * Normal-flow solver for sparse Jacobians (ns)
 * --------------------------------------------
 *
 * The sparsity pattern of the Jacobian with respect to `x` is given at initialization in
 * compressed sparse row format, with indices starting at 0: the nonzeros of row `i` are those
 * from `row_ptr[i]` to `row_ptr[i + 1] - 1`, and `col_ind` holds their columns. The columns of a
 * row can be in any order, but must not be repeated. The pattern must include all the elements
 * that are not always zero; the diagonal has no special role. The Jacobian callbacks only fill
 * in the values.
 *
 * The method that solves the linear systems is also chosen at initialization, see
 * hompack_linear_solver.
 *
 * Otherwise, this solver is used like the `nf` solver.
 */

/**
 * @brief Opaque ns solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_ns_solver hompack_ns_solver;

/**
 * @brief Configuration for the ns solver, the same as for the nf solver.
 */
typedef hompack_nf_config hompack_ns_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_ns_destroy().
 */
HOMPACK_EXTERN hompack_ns_solver* hompack_ns_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_ns_destroy(
    hompack_ns_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_ns_config_defaults(
    hompack_ns_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of a few extra
 * evaluations of `f` per Jacobian, depending on the pattern). `monitor` is optional.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param problem_type  `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n             `==>` Problem dimension, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param f             `==>` Function callback.
 * @param fjacs         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ns_init_f(
    hompack_ns_solver* solver,
    int problem_type,
    int n,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_f_fn f,
    hompack_fjacs_fn fjacs,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_ns_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (a few extra evaluations of `rho` per Jacobian, depending on the
 * pattern). `monitor` is optional.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param n             `==>` Problem dimension, at least 1.
 * @param dima          `==>` Dimension of the parameter vector `a`, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param rho           `==>` Homotopy callback.
 * @param rhojacs       `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ns_init_rho(
    hompack_ns_solver* solver,
    int n,
    int dima,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_rho_fn rho,
    hompack_rhojacs_fn rhojacs,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_ns_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ns_solve(
    hompack_ns_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ns_restart(
    hompack_ns_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_ns_get_config(
    const hompack_ns_solver* solver,
    hompack_ns_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_ns_message(
    const hompack_ns_solver* solver);

/*
 * Ordinary differential equation solver for sparse Jacobians (ds)
 * ---------------------------------------------------------------
 *
 * It is the `df` solver with the sparse Jacobian of the `ns` solver, which see.
 */

/**
 * @brief Opaque ds solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_ds_solver hompack_ds_solver;

/**
 * @brief Configuration for the ds solver, the same as for the df solver.
 */
typedef hompack_df_config hompack_ds_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_ds_destroy().
 */
HOMPACK_EXTERN hompack_ds_solver* hompack_ds_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_ds_destroy(
    hompack_ds_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_ds_config_defaults(
    hompack_ds_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of a few extra
 * evaluations of `f` per Jacobian, depending on the pattern; as there is no Newton
 * correction, it can also limit the accuracy of the solution). `monitor` is optional.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param problem_type  `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n             `==>` Problem dimension, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param f             `==>` Function callback.
 * @param fjacs         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ds_init_f(
    hompack_ds_solver* solver,
    int problem_type,
    int n,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_f_fn f,
    hompack_fjacs_fn fjacs,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_ds_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (a few extra evaluations of `rho` per Jacobian, depending on the
 * pattern). `rhoa` and `monitor` are optional. Without `rhoa`, the parameter vector stays
 * fixed; providing it is recommended if such a function can be written (see
 * hompack_rhoa_fn). The library works on its own copy of `a`, so the array passed to
 * hompack_ds_solve() is not modified.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param n             `==>` Problem dimension, at least 1.
 * @param dima          `==>` Dimension of the parameter vector `a`, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param rho           `==>` Homotopy callback.
 * @param rhojacs       `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param rhoa          `==>` Optional parameter callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ds_init_rho(
    hompack_ds_solver* solver,
    int n,
    int dima,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_rho_fn rho,
    hompack_rhojacs_fn rhojacs,
    hompack_rhoa_fn rhoa,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_ds_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ds_solve(
    hompack_ds_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_ds_restart(
    hompack_ds_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_ds_get_config(
    const hompack_ds_solver* solver,
    hompack_ds_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_ds_message(
    const hompack_ds_solver* solver);

/*
 * Augmented Jacobian matrix solver for sparse Jacobians (qs)
 * ----------------------------------------------------------
 *
 * It is the `qf` solver with the sparse Jacobian of the `ns` solver, which see. Unlike `qf`, it
 * evaluates the Jacobian at every iteration of the corrector.
 */

/**
 * @brief Opaque qs solver handle.
 *
 * Distinct handles are independent and can be used concurrently from different threads. A
 * single handle must not be used by two threads at the same time.
 */
typedef struct hompack_qs_solver hompack_qs_solver;

/**
 * @brief Configuration for the qs solver, the same as for the qf solver.
 */
typedef hompack_qf_config hompack_qs_config;

/**
 * @brief Create an uninitialized solver object.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails. Release it with
 * hompack_qs_destroy().
 */
HOMPACK_EXTERN hompack_qs_solver* hompack_qs_create(
    void);

/**
 * @brief Release a solver object and all its state. A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_qs_destroy(
    hompack_qs_solver* solver);

/**
 * @brief Populate a configuration with the default values. A null pointer is allowed.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_qs_config_defaults(
    hompack_qs_config* config);

/**
 * @brief Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
 *
 * `f` is required. `fjacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (accuracy of about `sqrt(epsilon)`, at a cost of a few extra
 * evaluations of `f` per Jacobian, depending on the pattern). `monitor` is optional.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param problem_type  `==>` `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
 * @param n             `==>` Problem dimension, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param f             `==>` Function callback.
 * @param fjacs         `==>` Optional Jacobian callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qs_init_f(
    hompack_qs_solver* solver,
    int problem_type,
    int n,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_f_fn f,
    hompack_fjacs_fn fjacs,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_qs_config* config);

/**
 * @brief Initialize or reinitialize a solver for tracking the zero curve of a homotopy.
 *
 * `rho` is required. `rhojacs` is optional: if null, the Jacobian is approximated by forward
 * finite differences (a few extra evaluations of `rho` per Jacobian, depending on the
 * pattern). `monitor` is optional.
 *
 * The pattern is copied, so the arrays can be released after the call. The callbacks and
 * `data` must stay valid until the solver is destroyed or reinitialized.
 * A failed call leaves the solver uninitialized.
 *
 * @param solver        `<=>` Opaque solver handle.
 * @param n             `==>` Problem dimension, at least 1.
 * @param dima          `==>` Dimension of the parameter vector `a`, at least 1.
 * @param row_ptr       `==>` Position of the first nonzero of each row, `n + 1` values, with
 *                            `row_ptr[0] = 0` and `row_ptr[n]` equal to the number of nonzeros.
 * @param col_ind       `==>` Column of each nonzero, `row_ptr[n]` values from 0 to `n - 1`.
 * @param linear_solver `==>` `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
 * @param rho           `==>` Homotopy callback.
 * @param rhojacs       `==>` Optional homotopy Jacobian callback, or `NULL`.
 * @param monitor       `==>` Optional progress monitor, or `NULL`.
 * @param data          `==>` User data forwarded unchanged to every callback.
 * @param config        `==>` Optional configuration, or `NULL` for the defaults.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qs_init_rho(
    hompack_qs_solver* solver,
    int n,
    int dima,
    const int* row_ptr,
    const int* col_ind,
    int linear_solver,
    hompack_rho_fn rho,
    hompack_rhojacs_fn rhojacs,
    hompack_monitor_fn monitor,
    void* data,
    const hompack_qs_config* config);

/**
 * @brief Solve an initialized problem. Each call starts anew from `x0`.
 *
 * Array sizes are not checked: `x0` and `x` must hold `n` values and, for curve tracking,
 * `a` must hold `dima` values. `x` may alias `x0`. On an input error, `x` is left untouched.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x0     `==>` Initial point: the starting point for fixed-point and zero-finding
 *                     problems, or the solution at `lambda = 0` for curve tracking.
 * @param a      `==>` Parameter vector for curve tracking; must be `NULL` otherwise.
 * @param x      `<==` Final value of the independent variable.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qs_solve(
    hompack_qs_solver* solver,
    const double* x0,
    const double* a,
    double* x,
    hompack_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_TOL_INCREASED` or
 * `HOMPACK_ITER_LIMIT`.
 *
 * @param solver `<=>` Opaque solver handle.
 * @param x      `<==` Final value of the independent variable, `n` values.
 * @param result `<==` Optional result metadata, or `NULL`. Zeroed on an input error.
 *
 * @return One of the `hompack_status_code` values.
 */
HOMPACK_EXTERN int hompack_qs_restart(
    hompack_qs_solver* solver,
    double* x,
    hompack_result* result);

/**
 * @brief Copy the configuration currently in effect.
 *
 * It reflects the defaults substituted for nonpositive inputs. Solving does not modify it;
 * tolerances raised by the solver are reported in `hompack_result`. Does not change the
 * status message.
 *
 * @param solver `==>` Opaque solver handle.
 * @param config `<==` Configuration in effect.
 *
 * @return `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if `solver` or `config` is null
 * or the solver is not initialized.
 */
HOMPACK_EXTERN int hompack_qs_get_config(
    const hompack_qs_solver* solver,
    hompack_qs_config* config);

/**
 * @brief Return the message of the most recent operation on a solver.
 *
 * The string is owned by the solver and is overwritten by the next create, init, solve or
 * restart call on it; copy it to keep it. Queries do not change it.
 *
 * @param solver `==>` Opaque solver handle. A null handle returns a static message.
 * @return NUL-terminated string; never null.
 */
HOMPACK_EXTERN const char* hompack_qs_message(
    const hompack_qs_solver* solver);

#endif
