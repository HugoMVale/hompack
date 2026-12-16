/*
 * Tests common to the C interfaces of all solvers, to be included by the test program of
 * each one, after defining:
 *
 *  - `METHOD`: name of the method, e.g. "nf";
 *  - `S(name)`: the function `hompack_<method>_<name>`;
 *  - `S_MAY_DECREASE`: whether the arc length seen by the monitor can decrease;
 *  - the types `solver_t` and `config_t`;
 *  - for dense Jacobians, `init_rho()`, with the arguments of `init_rho` common to all methods;
 *  - for sparse Jacobians, `SPARSE`, and `RHOA_ARG`: `NULL,` if `init_rho` takes `rhoa`, or
 *    nothing.
 */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Unlike assert(), active in every build type. */
#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, \
                    #cond);                                                  \
            exit(EXIT_FAILURE);                                              \
        }                                                                    \
    } while (0)

#define CHECK_CODE(code, expected, solver)                                    \
    do {                                                                      \
        int code_ = (code);                                                   \
        if (code_ != (expected)) {                                            \
            fprintf(stderr, "%s:%d: got status %d, expected %d (%s): %s\n",  \
                    __FILE__, __LINE__, code_, (expected), #code,             \
                    S(message)(solver));                              \
            exit(EXIT_FAILURE);                                               \
        }                                                                     \
    } while (0)

typedef struct probe {
    int n;            /* dimension the callbacks expect */
    int dima;         /* parameter dimension the callbacks expect (rho only) */
    double target;
    double scale;
    int f_calls;
    int jac_calls;
    int fail_f_at;    /* number of the f or rho call that fails; 0 means never */
    int fail_jac_at;  /* number of the fjac or rhojac call that fails; 0 means never */
    int bad_size;     /* set if a callback received unexpected dimensions */
    int monitor_calls;
    int stop_at;      /* number of the monitor call that requests a stop; 0 means never */
    int bad_progress; /* set if the progress data is inconsistent between calls */
    int last_nfev;
    double last_s;
    double last_lambda;
    double last_x;
    int s_may_decrease; /* the df solver can go back along the curve */
    int rhoa_calls;
    int fail_rhoa;      /* set to make rhoa fail */
} probe;

static void check_size(probe *p, int n, int dima)
{
    if (n != p->n || dima != p->dima) {
        p->bad_size = 1;
    }
}

static int linear_f(int n, const double *x, double *v, void *data)
{
    probe *p = data;

    check_size(p, n, p->dima);
    p->f_calls++;
    v[0] = x[0] - p->target;
    return (p->fail_f_at != 0 && p->f_calls == p->fail_f_at) ? 1 : 0;
}

static int linear_jac(int n, const double *x, double *jac, void *data)
{
    probe *p = data;
    (void)x;

    check_size(p, n, p->dima);
    p->jac_calls++;
    jac[0] = 1.0;
    return (p->fail_jac_at != 0 && p->jac_calls == p->fail_jac_at) ? 1 : 0;
}

static int fixed_f(int n, const double *x, double *v, void *data)
{
    probe *p = data;
    (void)x;

    check_size(p, n, p->dima);
    p->f_calls++;
    v[0] = p->target;
    return 0;
}

static int fixed_jac(int n, const double *x, double *jac, void *data)
{
    probe *p = data;
    (void)x;

    check_size(p, n, p->dima);
    p->jac_calls++;
    jac[0] = 0.0;
    return 0;
}

static int curve_rho(int n, int dima, const double *a, double lambda,
                     const double *x, double *v, void *data)
{
    probe *p = data;

    check_size(p, n, dima);
    p->f_calls++;
    v[0] = x[0] - a[0] - lambda * p->scale * a[1];
    return (p->fail_f_at != 0 && p->f_calls == p->fail_f_at) ? 1 : 0;
}

static int curve_rhojac(int n, int dima, const double *a, double lambda,
                        const double *x, double *jac, void *data)
{
    probe *p = data;
    (void)lambda;
    (void)x;

    /* Column-major n by (n + 1) matrix with n = 1: [drho/dlambda, drho/dx] */
    check_size(p, n, dima);
    p->jac_calls++;
    jac[0] = -p->scale * a[1];
    jac[1] = 1.0;
    return (p->fail_jac_at != 0 && p->jac_calls == p->fail_jac_at) ? 1 : 0;
}

static int progress_monitor(int n, int step, int nfev, int njev, double s, double lambda,
                            const double *x, void *data)
{
    probe *p = data;

    p->monitor_calls++;
    if (n != p->n || step != p->monitor_calls || nfev < p->last_nfev || njev < 0 ||
        (!p->s_may_decrease && s < p->last_s) || lambda < 0.0 || !isfinite(x[0])) {
        p->bad_progress = 1;
    }
    p->last_nfev = nfev;
    p->last_s = s;
    p->last_lambda = lambda;
    p->last_x = x[0];
    return (p->stop_at != 0 && p->monitor_calls == p->stop_at) ? 1 : 0;
}

/* ---- A 2-variable problem with a non-symmetric Jacobian -------------------------------- */
/* f(x) = M x - b, M = [[2, 1], [0, 3]] (row-major notation), solution x = (1, 2). */

static const double M[2][2] = {{2.0, 1.0}, {0.0, 3.0}};
static const double B[2] = {4.0, 6.0};

static int nan_f(int n, const double *x, double *v, void *data)
{
    (void)x;
    (void)data;
    for (int i = 0; i < n; i++) {
        v[i] = NAN;
    }
    return 0;
}

static int affine_f(int n, const double *x, double *v, void *data)
{
    probe *p = data;

    check_size(p, n, p->dima);
    p->f_calls++;
    for (int i = 0; i < n; i++) {
        v[i] = M[i][0] * x[0] + M[i][1] * x[1] - B[i];
    }
    return 0;
}

static int affine_jac(int n, const double *x, double *jac, void *data)
{
    probe *p = data;
    (void)x;

    check_size(p, n, p->dima);
    p->jac_calls++;
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            jac[i + j * n] = M[i][j]; /* column-major */
        }
    }
    return 0;
}

/* ---- Storage of the Jacobian ----------------------------------------------------------- */

#ifdef SPARSE

/* The sparse callbacks, `JAC(name)`, take the nonzeros from the result of the dense ones. */
#define JAC(name) name##_sparse

/* Linear solver used by the tests, all of which run with both. */
static int linear_solver = HOMPACK_LINEAR_DIRECT;

/* Patterns of the test problems with 1 and 2 variables; the latter is that of `M`. */
static const int ROW_PTR_1[] = {0, 1}, COL_IND_1[] = {0};
static const int ROW_PTR_2[] = {0, 2, 3}, COL_IND_2[] = {1, 0, 1};

static const int *row_ptr_of(int n)
{
    return n == 2 ? ROW_PTR_2 : ROW_PTR_1;
}

static const int *col_ind_of(int n)
{
    return n == 2 ? COL_IND_2 : COL_IND_1;
}

static void gather(int n, int nnz, const double *jac, double *values, probe *p)
{
    const int *row_ptr = row_ptr_of(n);

    if (nnz != row_ptr[n]) {
        p->bad_size = 1;
    }
    for (int i = 0; i < n; i++) {
        for (int k = row_ptr[i]; k < row_ptr[i + 1]; k++) {
            values[k] = jac[i + col_ind_of(n)[k] * n];
        }
    }
}

#define DEFINE_SPARSE_FJAC(name)                                                           \
    static int JAC(name)(int n, int nnz, const double *x, double *values, void *data)      \
    {                                                                                      \
        double jac[4];                                                                     \
        int code = name(n, x, jac, data);                                                  \
                                                                                           \
        gather(n, nnz, jac, values, data);                                                 \
        return code;                                                                       \
    }

DEFINE_SPARSE_FJAC(linear_jac)
DEFINE_SPARSE_FJAC(fixed_jac)
DEFINE_SPARSE_FJAC(affine_jac)

static int JAC(curve_rhojac)(int n, int dima, int nnz, const double *a, double lambda,
                             const double *x, double *values, double *drho_dlambda, void *data)
{
    double jac[2];
    int code = curve_rhojac(n, dima, a, lambda, x, jac, data);

    drho_dlambda[0] = jac[0];
    gather(n, nnz, jac + n, values, data);
    return code;
}

static int init_f(solver_t *solver, int problem_type, int n, hompack_f_fn f,
                  hompack_fjacs_fn fjacs, hompack_monitor_fn monitor, void *data,
                  const config_t *config)
{
    return S(init_f)(solver, problem_type, n, row_ptr_of(n), col_ind_of(n), linear_solver, f,
                     fjacs, monitor, data, config);
}

static int init_rho(solver_t *solver, int n, int dima, hompack_rho_fn rho,
                    hompack_rhojacs_fn rhojacs, hompack_monitor_fn monitor, void *data,
                    const config_t *config)
{
    return S(init_rho)(solver, n, dima, row_ptr_of(n), col_ind_of(n), linear_solver, rho,
                       rhojacs, RHOA_ARG monitor, data, config);
}

#else

#define JAC(name) name
#define init_f S(init_f)

#endif

/* ---- Tests ----------------------------------------------------------------------------- */

static void test_null_handle(void)
{
    hompack_result result = {1.0, 1.0, 1, 1, 1, 1.0, 1.0};
    config_t config;
    double x[1] = {0.0};
    probe p = {.n = 1};

    CHECK_CODE(init_f(NULL, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                         NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, NULL);
    CHECK_CODE(init_rho(NULL, 1, 2, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, NULL);
    CHECK_CODE(S(solve)(NULL, x, NULL, x, &result), HOMPACK_INPUT_ERROR, NULL);
    /* The result is zeroed, not left with stale values. */
    CHECK(result.arc_length == 0.0 && result.lambda == 0.0);
    CHECK(result.nfev == 0 && result.njev == 0 && result.steps == 0);
    CHECK(result.rtol_min == 0.0 && result.atol_min == 0.0);
    CHECK_CODE(S(restart)(NULL, x, NULL), HOMPACK_INPUT_ERROR, NULL);
    CHECK_CODE(S(get_config)(NULL, &config), HOMPACK_INPUT_ERROR, NULL);
}

static void test_init_errors(solver_t *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double x[1] = {0.0};
    double a[2] = {0.0, 1.0};
    config_t config;

    /* A new solver has a message and is not initialized. */
    CHECK(S(message)(solver)[0] != '\0');
    CHECK_CODE(S(get_config)(solver, &config), HOMPACK_INPUT_ERROR, solver);
    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "not been initialized") != NULL);

    /* Curve tracking goes through init_rho. */
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_CURVE_TRACK, 1, linear_f, NULL,
                         NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "hompack_" METHOD "_init_rho") != NULL);
    CHECK_CODE(init_f(solver, 42, 1, linear_f, NULL, NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);

    /* Required callbacks and dimensions. */
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, NULL, JAC(linear_jac),
                         NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`f`") != NULL);
    CHECK_CODE(init_rho(solver, 1, 2, NULL, JAC(curve_rhojac), NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`rho`") != NULL);
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 0, linear_f, NULL,
                         NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK_CODE(init_rho(solver, 1, 0, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);

    /* A zero-initialized config is rejected; the defaults are not. */
    memset(&config, 0, sizeof config);
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                         NULL, &p, &config),
               HOMPACK_INPUT_ERROR, solver);
    S(config_defaults)(&config);
    CHECK(config.max_steps > 0);
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                         NULL, &p, &config),
               HOMPACK_SUCCESS, solver);

    /* A failed reinitialization leaves the solver uninitialized. */
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, NULL, NULL, NULL,
                         &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "not been initialized") != NULL);

    /* `a` must match the problem type. */
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                         NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x, a, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`a` must be null") != NULL);
    CHECK_CODE(init_rho(solver, 1, 2, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`a` must not be null") != NULL);

    /* Null arrays. */
    CHECK_CODE(S(solve)(solver, NULL, a, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`x0`") != NULL);
    CHECK_CODE(S(solve)(solver, x, a, NULL, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`x`") != NULL);

    CHECK(p.f_calls == 0); /* no input error reached a callback */
}

/* Messages name the C function that was called. */
static void test_message_sources(solver_t *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double x[1] = {0.0};
    config_t config;

    S(config_defaults)(&config);
    config.max_steps = 1;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL,
                         &p, &config),
               HOMPACK_SUCCESS, solver);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_init_f`") != NULL);
    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_ITER_LIMIT, solver);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_solve`") != NULL);
    CHECK_CODE(S(restart)(solver, x, NULL), HOMPACK_ITER_LIMIT, solver);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_restart`") != NULL);
    CHECK_CODE(S(solve)(solver, x, x, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_solve`") != NULL);
    CHECK_CODE(init_rho(solver, 1, 0, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_init_rho`") != NULL);
}

static void test_zero_find_and_restart(solver_t *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double initial[1] = {0.0};
    double solution[1] = {-1.0};
    config_t config;
    hompack_result result;
    int code;
    int restarts = 0;
    int last_steps;

    S(config_defaults)(&config);
    config.max_steps = 1;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                         JAC(linear_jac), NULL, &p, &config),
               HOMPACK_SUCCESS, solver);

    code = S(solve)(solver, initial, NULL, solution, &result);
    CHECK_CODE(code, HOMPACK_ITER_LIMIT, solver);
    CHECK(strstr(S(message)(solver), "Iteration limit") != NULL);
    CHECK(result.nfev > 0 && result.arc_length > 0.0 && result.steps == 1);
    last_steps = result.steps;

    while (code == HOMPACK_ITER_LIMIT && restarts < 100) {
        code = S(restart)(solver, solution, &result);
        restarts++;
        CHECK(result.steps > last_steps); /* the count continues across restarts */
        last_steps = result.steps;
    }

    CHECK_CODE(code, HOMPACK_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-8);
    CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
    CHECK(p.f_calls > 0 && p.jac_calls > 0 && !p.bad_size);

    /* solve starts anew each time; restart needs an unfinished solve. */
    CHECK_CODE(S(restart)(solver, solution, &result), HOMPACK_INPUT_ERROR, solver);
    code = S(solve)(solver, initial, NULL, solution, &result);
    CHECK(code == HOMPACK_SUCCESS || code == HOMPACK_ITER_LIMIT);
}

static void test_finite_difference_jacobian(solver_t *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double initial[1] = {0.0};
    double solution[1] = {-1.0};
    hompack_result result;

    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                         NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, initial, NULL, solution, &result),
               HOMPACK_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-7);
    CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
    CHECK(p.f_calls > 0 && p.jac_calls == 0 && !p.bad_size);
}

static void test_fixed_point(solver_t *solver)
{
    probe p = {.n = 1, .target = 0.25};
    double initial[1] = {0.0};
    double solution[1] = {0.0};

    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_FIX_POINT, 1, fixed_f, JAC(fixed_jac),
                         NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, initial, NULL, solution, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-8);
    CHECK(p.f_calls > 0 && p.jac_calls > 0 && !p.bad_size);
}

static void test_nonsymmetric_jacobian(solver_t *solver)
{
    /* A transposed Jacobian would make the tracking fail or converge elsewhere. */
    for (int analytic = 0; analytic <= 1; analytic++) {
        probe p = {.n = 2};
        double initial[2] = {0.0, 0.0};
        double solution[2] = {-1.0, -1.0};

        CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 2, affine_f,
                             analytic ? JAC(affine_jac) : NULL, NULL, &p, NULL),
                   HOMPACK_SUCCESS, solver);
        CHECK_CODE(S(solve)(solver, initial, NULL, solution, NULL),
                   HOMPACK_SUCCESS, solver);
        CHECK(fabs(solution[0] - 1.0) < 1.0e-7);
        CHECK(fabs(solution[1] - 2.0) < 1.0e-7);
        CHECK(!p.bad_size);
        CHECK(analytic ? p.jac_calls > 0 : p.jac_calls == 0);
    }
}

static void test_curve_tracking(solver_t *solver)
{
    for (int analytic = 0; analytic <= 1; analytic++) {
        probe p = {.n = 1, .dima = 2, .scale = 2.0};
        double a[2] = {1.0, 3.0};
        double initial[1] = {a[0]};
        double solution[1] = {-1.0};
        hompack_result result;

        CHECK_CODE(init_rho(solver, 1, 2, curve_rho,
                            analytic ? JAC(curve_rhojac) : NULL, NULL, &p, NULL),
                   HOMPACK_SUCCESS, solver);
        CHECK_CODE(S(solve)(solver, initial, a, solution, &result),
                   HOMPACK_SUCCESS, solver);
        CHECK(fabs(solution[0] - (a[0] + p.scale * a[1])) < 1.0e-7);
        CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
        /* rho itself may only be called to approximate the Jacobian */
        CHECK(analytic ? p.jac_calls > 0 : p.f_calls > 0 && p.jac_calls == 0);
        CHECK(!p.bad_size);

        /* The solve ended successfully, so it cannot be restarted. */
        CHECK_CODE(S(restart)(solver, solution, &result), HOMPACK_INPUT_ERROR,
                   solver);
        CHECK(result.nfev == 0);
    }
}

static void test_monitor(solver_t *solver)
{
    probe p = {.n = 1, .target = 2.0, .s_may_decrease = S_MAY_DECREASE};
    hompack_result result;
    double x0[1] = {0.0};
    double solution[1] = {-1.0};

    /* The monitor sees every step, with consistent and consecutive progress data. */
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, JAC(linear_jac),
                         progress_monitor, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x0, NULL, solution, &result), HOMPACK_SUCCESS,
               solver);
    CHECK(p.monitor_calls > 0 && p.monitor_calls == result.steps);
    CHECK(!p.bad_progress);
    CHECK(p.last_nfev <= result.nfev);
    /* The last tracked step crosses lambda = 1; the solution is then found by root-finding. */
    CHECK(p.last_lambda >= 1.0);

    /* A nonzero return stops the solve at the current point. */
    memset(&p, 0, sizeof p);
    p.n = 1;
    p.target = 2.0;
    p.stop_at = 1;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, JAC(linear_jac),
                         progress_monitor, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x0, NULL, solution, &result), HOMPACK_STOPPED,
               solver);
    CHECK(strstr(S(message)(solver), "Stopped") != NULL);
    CHECK(p.monitor_calls == 1); /* not called after the stop */
    CHECK(solution[0] == p.last_x);
    CHECK(result.lambda == p.last_lambda);

    /* A stopped solve cannot be restarted. */
    CHECK_CODE(S(restart)(solver, solution, &result), HOMPACK_INPUT_ERROR, solver);
}

static void test_callback_errors(solver_t *solver)
{
    /* kind: 0 = f, 1 = fjac, 2 = rho, 3 = rhojac */
    for (int kind = 0; kind < 4; kind++) {
        for (int fail_at = 1; fail_at <= 3; fail_at += 2) {
            int curve = kind >= 2;
            probe p = {.n = 1, .dima = curve ? 2 : 0, .target = 2.0, .scale = 1.0};
            double a[2] = {0.0, 1.0};
            double x0[1] = {0.0};
            double solution[1] = {-1.0};

            if (kind % 2 == 0) {
                p.fail_f_at = fail_at;
            } else {
                p.fail_jac_at = fail_at;
            }
            if (curve) {
                /* rho is only needed to approximate the Jacobian */
                CHECK_CODE(init_rho(solver, 1, 2, curve_rho,
                                    kind == 2 ? NULL : JAC(curve_rhojac), NULL, &p,
                                    NULL),
                           HOMPACK_SUCCESS, solver);
            } else {
                CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                     JAC(linear_jac), NULL, &p, NULL),
                           HOMPACK_SUCCESS, solver);
            }
            CHECK_CODE(S(solve)(solver, x0, curve ? a : NULL, solution, NULL),
                       HOMPACK_CALLBACK_ERROR, solver);
            CHECK(strstr(S(message)(solver), "callback") != NULL);

            /* No callback is called after the one that failed. */
            CHECK(kind % 2 == 0 ? p.f_calls == fail_at : p.jac_calls == fail_at);

            /* The solve cannot be restarted. */
            CHECK_CODE(S(restart)(solver, solution, NULL), HOMPACK_INPUT_ERROR,
                       solver);
        }
    }
}

static void test_non_finite_inputs(solver_t *solver)
{
    probe p = {.n = 1, .target = 2.0};
    double x0[1] = {NAN};
    double solution[1] = {-1.0};
    hompack_result result;

    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, JAC(linear_jac),
                         NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x0, NULL, solution, &result), HOMPACK_INPUT_ERROR,
               solver);
    CHECK(strstr(S(message)(solver), "finite") != NULL);
    CHECK(solution[0] == -1.0); /* untouched on an input error */
    CHECK(p.f_calls == 0);

    /* A NaN returned by a callback at the initial point is reported at once. */
    double start[1] = {0.0};
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, nan_f, NULL, NULL,
                         NULL, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, start, NULL, solution, &result), HOMPACK_NONFINITE,
               solver);
    CHECK(result.nfev == 2 && result.njev == 0 && result.steps == 0);
}

static void test_independent_solvers(void)
{
    /* Two handles keep separate callbacks, data and state. */
    solver_t *s1 = S(create)();
    solver_t *s2 = S(create)();
    probe p1 = {.n = 1, .target = 5.0};
    probe p2 = {.n = 1, .target = -7.0};
    double x0[1] = {0.0};
    double x1[1], x2[1];

    CHECK(s1 != NULL && s2 != NULL);
    CHECK_CODE(init_f(s1, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, JAC(linear_jac),
                         NULL, &p1, NULL),
               HOMPACK_SUCCESS, s1);
    CHECK_CODE(init_f(s2, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL,
                         &p2, NULL),
               HOMPACK_SUCCESS, s2);
    CHECK_CODE(S(solve)(s2, x0, NULL, x2, NULL), HOMPACK_SUCCESS, s2);
    CHECK_CODE(S(solve)(s1, x0, NULL, x1, NULL), HOMPACK_SUCCESS, s1);
    CHECK(fabs(x1[0] - p1.target) < 1.0e-8);
    CHECK(fabs(x2[0] - p2.target) < 1.0e-7);
    CHECK(p1.jac_calls > 0 && p2.jac_calls == 0);
    S(destroy)(s1);
    S(destroy)(s2);
}

static void run_common_tests(void)
{
    solver_t *solver;

    CHECK(hompack_abi_version() == HOMPACK_ABI_VERSION);
    test_null_handle();

    solver = S(create)();
    CHECK(solver != NULL);
    test_init_errors(solver);
    test_message_sources(solver);
    test_zero_find_and_restart(solver);
    test_finite_difference_jacobian(solver);
    test_fixed_point(solver);
    test_nonsymmetric_jacobian(solver);
    test_curve_tracking(solver);
    test_monitor(solver);
    test_callback_errors(solver);
    test_non_finite_inputs(solver);
    S(destroy)(solver);

    test_independent_solvers();
}
