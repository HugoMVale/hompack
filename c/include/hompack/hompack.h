#ifndef HOMPACK_H
#define HOMPACK_H

#include <stddef.h>

#ifdef __cplusplus
#define HOMPACK_EXTERN extern "C"
#else
#define HOMPACK_EXTERN extern
#endif

/**
 * @brief Problem types supported by the normal-flow solver.
 */
enum hompack_problem_type {
    /** Solve a fixed-point equation. */
    HOMPACK_PROBLEM_FIX_POINT = 0,
    /** Solve a zero-finding equation. */
    HOMPACK_PROBLEM_ZERO_FIND = -1,
    /** Track a general homotopy curve. */
    HOMPACK_PROBLEM_CURVE_TRACK = -2
};

/**
 * @brief Status codes returned by the normal-flow C API.
 */
enum hompack_nf_status_code {
    /** No operation has been performed. */
    HOMPACK_NF_NONE = 0,
    /** The operation completed successfully. */
    HOMPACK_NF_SUCCESS = 1,
    /** Requested tolerances were increased before returning. */
    HOMPACK_NF_TOL_INCREASED = 2,
    /** The configured iteration limit was reached. */
    HOMPACK_NF_ITER_LIMIT = 3,
    /** The Jacobian lost full rank. */
    HOMPACK_NF_RANK_LOSS = 4,
    /** The zero curve was lost. */
    HOMPACK_NF_LOST_CURVE = 5,
    /** The normal-flow Newton iteration failed. */
    HOMPACK_NF_NEWTON_FAILED = 6,
    /** One or more input arguments are invalid. */
    HOMPACK_NF_INPUT_ERROR = 7,
    /** Memory allocation failed. */
    HOMPACK_NF_MEMORY_ERROR = 8,
    /** A user callback returned a nonzero value. */
    HOMPACK_NF_CALLBACK_ERROR = 9,
    /** A BLAS or LAPACK routine rejected an argument; this is a bug in the library. */
    HOMPACK_NF_INTERNAL_ERROR = 10,
    /** The monitor callback returned a nonzero value; the solve was stopped at the current point. */
    HOMPACK_NF_STOPPED = 11
};

/**
 * @brief Evaluate the function for a fixed-point or zero-finding problem.
 * @return 0 on success. Any nonzero value aborts the solve, which then returns
 * `HOMPACK_NF_CALLBACK_ERROR`.
 */
typedef int (*hompack_nf_f_callback)(
    const double* x,
    double* v,
    void* data);

/**
 * @brief Evaluate the full function Jacobian.
 *
 * `jac` points to an `n` by `n` matrix stored in column-major (Fortran) order with leading
 * dimension `n`: `jac[i + j*n]` is the derivative of `f[i]` with respect to `x[j]`.
 * @return 0 on success. Any nonzero value aborts the solve, which then returns
 * `HOMPACK_NF_CALLBACK_ERROR`.
 */
typedef int (*hompack_nf_fjac_callback)(
    const double* x,
    double* jac,
    void* data);

/**
 * @brief Evaluate a general homotopy function.
 * @return 0 on success. Any nonzero value aborts the solve, which then returns
 * `HOMPACK_NF_CALLBACK_ERROR`.
 */
typedef int (*hompack_nf_rho_callback)(
    const double* a,
    double lambda,
    const double* x,
    double* v,
    void* data);

/**
 * @brief Evaluate the full general homotopy Jacobian.
 *
 * `jac` points to an `n` by `n + 1` matrix stored in column-major (Fortran) order with
 * leading dimension `n`. Column 0 (`jac[i]`) is the derivative of `rho[i]` with respect to
 * `lambda`, and column `j + 1` (`jac[i + (j + 1)*n]`) is the derivative with respect to
 * `x[j]`.
 * @return 0 on success. Any nonzero value aborts the solve, which then returns
 * `HOMPACK_NF_CALLBACK_ERROR`.
 */
typedef int (*hompack_nf_rhojac_callback)(
    const double* a,
    double lambda,
    const double* x,
    double* jac,
    void* data);

/**
 * @brief Monitor the progress of the curve tracking.
 *
 * Called after every step taken along the curve, including a step that failed. The last
 * step taken before convergence crosses `lambda = 1`, so the last reported `lambda` can
 * exceed 1; the solution at `lambda = 1` is then computed by root-finding and is not
 * reported. It is returned by the solve.
 *
 * @param step   `==>` Cumulative number of steps taken along the curve, starting at 1.
 *                     The count continues across restarts.
 * @param nfe    `==>` Number of homotopy/Jacobian evaluations performed so far.
 * @param s      `==>` Arc length of the curve followed so far.
 * @param lambda `==>` Current value of the homotopy parameter.
 * @param x      `==>` Current value of the independent variable, `n` values.
 * @param data   `==>` User data pointer from `hompack_nf_callbacks`.
 * @return 0 to continue. Any nonzero value stops the solve, which then returns
 * `HOMPACK_NF_STOPPED` with the current point as the result. A stopped solve cannot be
 * resumed with `hompack_nf_restart()`.
 */
typedef int (*hompack_nf_monitor_callback)(
    int step,
    int nfe,
    double s,
    double lambda,
    const double* x,
    void* data);

/**
 * @brief Opaque normal-flow solver handle.
 */
typedef struct hompack_nf_solver hompack_nf_solver;

/**
 * @brief User callbacks and callback data for a normal-flow solver.
 */
typedef struct hompack_nf_callbacks {
    /** Function callback for fixed-point and zero-finding problems. */
    hompack_nf_f_callback f;
    /** Function Jacobian callback for fixed-point and zero-finding problems. */
    hompack_nf_fjac_callback fjac;
    /** Homotopy callback for curve-tracking problems. */
    hompack_nf_rho_callback rho;
    /** Homotopy Jacobian callback for curve-tracking problems. */
    hompack_nf_rhojac_callback rhojac;
    /** Optional progress monitor, called after every step. May be null. */
    hompack_nf_monitor_callback monitor;
    /** User data forwarded unchanged to every callback. */
    void* data;
} hompack_nf_callbacks;

/**
 * @brief Configuration for the normal-flow solver.
 */
typedef struct hompack_nf_config {
    /** Relative error tolerance for normal-flow curve tracking. */
    double arcre;
    /** Absolute error tolerance for normal-flow curve tracking. */
    double arcae;
    /** Relative error tolerance for the final solution. */
    double ansre;
    /** Absolute error tolerance for the final solution. */
    double ansae;
    /** Curvature threshold used to switch tolerances. */
    double cursw;
    /** Step-size control parameters. */
    double sspar[8];
    /** Maximum number of tracking steps. */
    int max_steps;
} hompack_nf_config;

/**
 * @brief Status information for the most recent operation.
 */
typedef struct hompack_nf_status {
    /** One of the `hompack_nf_status_code` values. */
    int code;
    /** NUL-terminated diagnostic message. */
    char message[512];
} hompack_nf_status;

/**
 * @brief Result metadata returned by solve and restart operations.
 */
typedef struct hompack_nf_result {
    /** Arc length of the tracked zero curve. */
    double arc_length;
    /** Final homotopy parameter. */
    double lambda;
    /** Number of homotopy/Jacobian evaluations. */
    int nfe;
    /** Operation status and diagnostic message. */
    hompack_nf_status status;
} hompack_nf_result;

/**
 * @brief Create an uninitialized solver object.
 *
 * The returned object must be released with hompack_nf_destroy().
 * A null pointer is returned when allocation fails.
 *
 * @return Opaque solver handle, or `NULL` when allocation fails.
 */
HOMPACK_EXTERN hompack_nf_solver* hompack_nf_create(
    void);

/**
 * @brief Release a solver object and all its Fortran-owned state.
 *
 * A null pointer is allowed.
 *
 * @param solver `==>` Opaque solver handle.
 */
HOMPACK_EXTERN void hompack_nf_destroy(
    hompack_nf_solver* solver);

/**
 * @brief Populate a configuration with the Fortran object-interface defaults.
 *
 * @param config `<==` Configuration populated with default values.
 */
HOMPACK_EXTERN void hompack_nf_config_defaults(
    hompack_nf_config* config);

/**
 * @brief Initialize or reinitialize a solver.
 *
 * Fixed-point and zero-finding problems require `f`. Curve tracking requires `rho` and
 * a positive `dima`. The Jacobian callbacks `fjac` and `rhojac` are optional: if the
 * one needed by the problem type is null, the Jacobian is approximated by forward finite
 * differences (accuracy of about `sqrt(epsilon)`, at a cost of `n` or `n + 1` extra
 * evaluations of `f` or `rho` per Jacobian). Unused callback pointers may be null.
 * The callback data pointer is forwarded unchanged to every callback.
 *
 * The Jacobian callbacks fill the whole matrix in a single call, in column-major (Fortran)
 * order with leading dimension `n`. See hompack_nf_fjac_callback and
 * hompack_nf_rhojac_callback.
 *
 * The callback and user-data lifetimes must cover every call to solve or restart.
 * A null config selects the object interface defaults. A config must be populated with
 * hompack_nf_config_defaults() first: a zero-initialized config is rejected, because its
 * tolerances and `max_steps` are zero. A failed call leaves the solver uninitialized.
 *
 * The solver must not be used from inside its own callbacks: calling any `hompack_nf_*`
 * function on the same handle, including hompack_nf_destroy(), is undefined behavior.
 *
 * @param solver       `<=>` Opaque solver handle.
 * @param problem_type `==>` One of the `hompack_problem_type` values.
 * @param n            `==>` Problem dimension.
 * @param dima         `==>` Parameter-vector dimension for curve tracking.
 * @param callbacks    `==>` User callbacks and callback data.
 * @param config       `==>` Optional solver configuration, or `NULL` for defaults.
 *
 * @return One of the `hompack_nf_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_initialize(
    hompack_nf_solver* solver,
    int problem_type,
    int n,
    int dima,
    const hompack_nf_callbacks* callbacks,
    const hompack_nf_config* config);

/**
 * @brief Solve an initialized problem.
 *
 * `x0` and `x` must contain exactly `n` elements. For curve tracking, `a` must contain
 * exactly `dima` elements. For the other problem types, `a` must be null and have
 * length zero. On completion, `x` receives result.x and result is optional.
 *
 * @param solver     `<=>` Opaque solver handle.
 * @param x0         `==>` Initial point containing `x0_length` values.
 * @param x0_length  `==>` Number of values in `x0`; must equal `n`.
 * @param a          `==>` Optional parameter vector containing `a_length` values.
 * @param a_length   `==>` Number of values in `a`.
 * @param x          `<==` Solution buffer containing `x_length` values.
 * @param x_length   `==>` Number of values in `x`; must equal `n`.
 * @param result     `<==` Optional result metadata, or `NULL`.
 *
 * @return One of the `hompack_nf_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_solve(
    hompack_nf_solver* solver,
    const double* x0,
    size_t x0_length,
    const double* a,
    size_t a_length,
    double* x,
    size_t x_length,
    hompack_nf_result* result);

/**
 * @brief Continue a solve that ended with `HOMPACK_NF_TOL_INCREASED` or
 * `HOMPACK_NF_ITER_LIMIT`.
 *
 * `x` must contain exactly `n` elements and is replaced with the updated result.
 * `result` is optional.
 *
 * @param solver    `<=>` Opaque solver handle.
 * @param x         `<==` Solution buffer containing `x_length` values.
 * @param x_length  `==>` Number of values in `x`; must equal `n`.
 * @param result    `<==` Optional result metadata, or `NULL`.
 *
 * @return One of the `hompack_nf_status_code` values.
 */
HOMPACK_EXTERN int hompack_nf_restart(
    hompack_nf_solver* solver,
    double* x,
    size_t x_length,
    hompack_nf_result* result);

/**
 * @brief Copy the most recent operation status into a C status object.
 *
 * @param solver  `==>` Opaque solver handle.
 * @param status  `<==` Status information.
 *
 * @return `HOMPACK_NF_SUCCESS` if the status was copied. The status of the most recent
 * operation is in `status->code`. `HOMPACK_NF_INPUT_ERROR` if `solver` or `status` is null.
 */
HOMPACK_EXTERN int hompack_nf_get_status(
    const hompack_nf_solver* solver,
    hompack_nf_status* status);

#endif