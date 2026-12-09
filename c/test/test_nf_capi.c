#include <hompack/hompack.h>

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
                    hompack_nf_message(solver));                              \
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
    int last_nfe;
    double last_s;
    double last_lambda;
    double last_x;
} probe;

static void check_size(probe *p, int n, int dima)
{
    if (n != p->n || dima != p->dima) {
        p->bad_size = 1;
    }
}

/* ---- Scalar problems (n = 1) ----------------------------------------------------------- */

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

static int progress_monitor(int n, int step, int nfe, double s, double lambda,
                            const double *x, void *data)
{
    probe *p = data;

    p->monitor_calls++;
    if (n != p->n || step != p->monitor_calls || nfe < p->last_nfe ||
        s < p->last_s || lambda < 0.0 || !isfinite(x[0])) {
        p->bad_progress = 1;
    }
    p->last_nfe = nfe;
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

/* ---- Tests ----------------------------------------------------------------------------- */

static void test_library_info(void)
{
    CHECK(hompack_abi_version() == HOMPACK_ABI_VERSION);

    for (int code = HOMPACK_NF_NONE; code <= HOMPACK_NF_NONFINITE; code++) {
        const char *text = hompack_nf_status_string(code);
        CHECK(text != NULL && text[0] != '\0');
        CHECK(strstr(text, "Unknown") == NULL);
    }
    CHECK(strstr(hompack_nf_status_string(HOMPACK_NF_SUCCESS), "Successful") != NULL);
    CHECK(strstr(hompack_nf_status_string(-5), "Unknown") != NULL);
    CHECK(strstr(hompack_nf_status_string(999), "Unknown") != NULL);

    /* Null arguments are tolerated where documented. */
    CHECK(hompack_nf_message(NULL) != NULL);
    CHECK(strstr(hompack_nf_message(NULL), "null") != NULL);
    hompack_nf_destroy(NULL);
    hompack_nf_config_defaults(NULL);
}

static void test_null_handle(void)
{
    hompack_nf_result result = {1.0, 1.0, 1, 1};
    hompack_nf_config config;
    double x[1] = {0.0};
    probe p = {.n = 1};

    CHECK_CODE(hompack_nf_init_f(NULL, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                                 NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, NULL);
    CHECK_CODE(hompack_nf_init_rho(NULL, 1, 2, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, NULL);
    CHECK_CODE(hompack_nf_solve(NULL, x, NULL, x, &result), HOMPACK_NF_INPUT_ERROR, NULL);
    /* The result is zeroed, not left with stale values. */
    CHECK(result.arc_length == 0.0 && result.lambda == 0.0);
    CHECK(result.nfe == 0 && result.steps == 0);
    CHECK_CODE(hompack_nf_restart(NULL, x, NULL), HOMPACK_NF_INPUT_ERROR, NULL);
    CHECK_CODE(hompack_nf_get_config(NULL, &config), HOMPACK_NF_INPUT_ERROR, NULL);
}

static void test_init_errors(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double x[1] = {0.0};
    double a[2] = {0.0, 1.0};
    hompack_nf_config config;

    /* A new solver has a message and is not initialized. */
    CHECK(hompack_nf_message(solver)[0] != '\0');
    CHECK_CODE(hompack_nf_get_config(solver, &config), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK_CODE(hompack_nf_solve(solver, x, NULL, x, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "not been initialized") != NULL);

    /* Curve tracking goes through init_rho. */
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_CURVE_TRACK, 1, linear_f, NULL,
                                 NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "hompack_nf_init_rho") != NULL);
    CHECK_CODE(hompack_nf_init_f(solver, 42, 1, linear_f, NULL, NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);

    /* Required callbacks and dimensions. */
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, NULL, linear_jac,
                                 NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`f`") != NULL);
    CHECK_CODE(hompack_nf_init_rho(solver, 1, 2, NULL, curve_rhojac, NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`rho`") != NULL);
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 0, linear_f, NULL,
                                 NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK_CODE(hompack_nf_init_rho(solver, 1, 0, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);

    /* A zero-initialized config is rejected; the defaults are not. */
    memset(&config, 0, sizeof config);
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                                 NULL, &p, &config),
               HOMPACK_NF_INPUT_ERROR, solver);
    hompack_nf_config_defaults(&config);
    CHECK(config.max_steps > 0 && config.ansre > 0.0);
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                                 NULL, &p, &config),
               HOMPACK_NF_SUCCESS, solver);

    /* A failed reinitialization leaves the solver uninitialized. */
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, NULL, NULL, NULL,
                                 &p, NULL),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK_CODE(hompack_nf_solve(solver, x, NULL, x, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "not been initialized") != NULL);

    /* `a` must match the problem type. */
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                                 NULL, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, x, a, x, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`a` must be null") != NULL);
    CHECK_CODE(hompack_nf_init_rho(solver, 1, 2, curve_rho, NULL, NULL, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, x, NULL, x, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`a` must not be null") != NULL);

    /* Null arrays. */
    CHECK_CODE(hompack_nf_solve(solver, NULL, a, x, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`x0`") != NULL);
    CHECK_CODE(hompack_nf_solve(solver, x, a, NULL, NULL), HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "`x`") != NULL);

    CHECK(p.f_calls == 0); /* no input error reached a callback */
}

static void test_zero_find_and_restart(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double initial[1] = {0.0};
    double solution[1] = {-1.0};
    hompack_nf_config config;
    hompack_nf_result result;
    int code;
    int restarts = 0;
    int last_steps;

    hompack_nf_config_defaults(&config);
    config.max_steps = 1;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                 linear_jac, NULL, &p, &config),
               HOMPACK_NF_SUCCESS, solver);

    code = hompack_nf_solve(solver, initial, NULL, solution, &result);
    CHECK_CODE(code, HOMPACK_NF_ITER_LIMIT, solver);
    CHECK(strstr(hompack_nf_message(solver), "Iteration limit") != NULL);
    CHECK(result.nfe > 0 && result.arc_length > 0.0 && result.steps == 1);
    last_steps = result.steps;

    while (code == HOMPACK_NF_ITER_LIMIT && restarts < 100) {
        code = hompack_nf_restart(solver, solution, &result);
        restarts++;
        CHECK(result.steps > last_steps); /* the count continues across restarts */
        last_steps = result.steps;
    }

    CHECK_CODE(code, HOMPACK_NF_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-8);
    CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
    CHECK(p.f_calls > 0 && p.jac_calls > 0 && !p.bad_size);

    /* solve can be called only once per initialization. */
    CHECK_CODE(hompack_nf_solve(solver, initial, NULL, solution, &result),
               HOMPACK_NF_INPUT_ERROR, solver);
}

static void test_tolerance_increase(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 1.0};
    double x[1] = {0.0};
    hompack_nf_config config;
    hompack_nf_config in_effect;
    char message[512];

    hompack_nf_config_defaults(&config);
    config.arcre = config.arcae = config.ansre = config.ansae = 0.5 * DBL_EPSILON;
    config.lideal = 0.4;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                 linear_jac, NULL, &p, &config),
               HOMPACK_NF_SUCCESS, solver);

    /* x aliases x0. */
    CHECK_CODE(hompack_nf_solve(solver, x, NULL, x, NULL), HOMPACK_NF_TOL_INCREASED, solver);

    /* get_config reports the increased tolerances, and does not change the message. */
    snprintf(message, sizeof message, "%s", hompack_nf_message(solver));
    CHECK_CODE(hompack_nf_get_config(solver, &in_effect), HOMPACK_NF_SUCCESS, solver);
    CHECK(strcmp(message, hompack_nf_message(solver)) == 0);
    CHECK(in_effect.ansre > config.ansre);
    CHECK(in_effect.arcre > config.arcre);
    CHECK(in_effect.max_steps == config.max_steps);
    CHECK(in_effect.lideal == config.lideal);
    /* Defaults substituted for the nonpositive step-size parameters are visible too. */
    CHECK(in_effect.hmax > 0.0 && in_effect.p > 0.0);

    /* The solve can be restarted. Whether it then converges with the increased tolerances
       depends on the problem, so only check that the restart was accepted and ran. */
    p.f_calls = 0;
    CHECK(hompack_nf_restart(solver, x, NULL) != HOMPACK_NF_INPUT_ERROR);
    CHECK(p.f_calls > 0);
}

static void test_finite_difference_jacobian(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 3.0};
    double initial[1] = {0.0};
    double solution[1] = {-1.0};
    hompack_nf_result result;

    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL,
                                 NULL, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, initial, NULL, solution, &result),
               HOMPACK_NF_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-7);
    CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
    CHECK(p.f_calls > 0 && p.jac_calls == 0 && !p.bad_size);
}

static void test_fixed_point(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 0.25};
    double initial[1] = {0.0};
    double solution[1] = {0.0};

    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_FIX_POINT, 1, fixed_f, fixed_jac,
                                 NULL, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, initial, NULL, solution, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK(fabs(solution[0] - p.target) < 1.0e-8);
    CHECK(p.f_calls > 0 && p.jac_calls > 0 && !p.bad_size);
}

static void test_column_major_jacobian(hompack_nf_solver *solver)
{
    /* A transposed Jacobian would make the tracking fail or converge elsewhere. */
    for (int analytic = 0; analytic <= 1; analytic++) {
        probe p = {.n = 2};
        double initial[2] = {0.0, 0.0};
        double solution[2] = {-1.0, -1.0};

        CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 2, affine_f,
                                     analytic ? affine_jac : NULL, NULL, &p, NULL),
                   HOMPACK_NF_SUCCESS, solver);
        CHECK_CODE(hompack_nf_solve(solver, initial, NULL, solution, NULL),
                   HOMPACK_NF_SUCCESS, solver);
        CHECK(fabs(solution[0] - 1.0) < 1.0e-7);
        CHECK(fabs(solution[1] - 2.0) < 1.0e-7);
        CHECK(!p.bad_size);
        CHECK(analytic ? p.jac_calls > 0 : p.jac_calls == 0);
    }
}

static void test_curve_tracking(hompack_nf_solver *solver)
{
    for (int analytic = 0; analytic <= 1; analytic++) {
        probe p = {.n = 1, .dima = 2, .scale = 2.0};
        double a[2] = {1.0, 3.0};
        double initial[1] = {a[0]};
        double solution[1] = {-1.0};
        hompack_nf_result result;

        CHECK_CODE(hompack_nf_init_rho(solver, 1, 2, curve_rho,
                                       analytic ? curve_rhojac : NULL, NULL, &p, NULL),
                   HOMPACK_NF_SUCCESS, solver);
        CHECK_CODE(hompack_nf_solve(solver, initial, a, solution, &result),
                   HOMPACK_NF_SUCCESS, solver);
        CHECK(fabs(solution[0] - (a[0] + p.scale * a[1])) < 1.0e-7);
        CHECK(fabs(result.lambda - 1.0) < 1.0e-10);
        CHECK(p.f_calls > 0 && !p.bad_size);
        CHECK(analytic ? p.jac_calls > 0 : p.jac_calls == 0);

        /* The solve ended successfully, so it cannot be restarted. */
        CHECK_CODE(hompack_nf_restart(solver, solution, &result), HOMPACK_NF_INPUT_ERROR,
                   solver);
        CHECK(result.nfe == 0);
    }
}

static void test_monitor(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 2.0};
    hompack_nf_result result;
    double x0[1] = {0.0};
    double solution[1] = {-1.0};

    /* The monitor sees every step, with consistent and consecutive progress data. */
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 progress_monitor, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, x0, NULL, solution, &result), HOMPACK_NF_SUCCESS,
               solver);
    CHECK(p.monitor_calls > 0 && p.monitor_calls == result.steps);
    CHECK(!p.bad_progress);
    CHECK(p.last_nfe <= result.nfe);
    /* The last tracked step crosses lambda = 1; the solution is then found by root-finding. */
    CHECK(p.last_lambda >= 1.0);

    /* A nonzero return stops the solve at the current point. */
    memset(&p, 0, sizeof p);
    p.n = 1;
    p.target = 2.0;
    p.stop_at = 1;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 progress_monitor, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, x0, NULL, solution, &result), HOMPACK_NF_STOPPED,
               solver);
    CHECK(strstr(hompack_nf_message(solver), "Stopped") != NULL);
    CHECK(p.monitor_calls == 1); /* not called after the stop */
    CHECK(solution[0] == p.last_x);
    CHECK(result.lambda == p.last_lambda);

    /* A stopped solve cannot be restarted. */
    CHECK_CODE(hompack_nf_restart(solver, solution, &result), HOMPACK_NF_INPUT_ERROR, solver);
}

static void test_callback_errors(hompack_nf_solver *solver)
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
                CHECK_CODE(hompack_nf_init_rho(solver, 1, 2, curve_rho, curve_rhojac, NULL,
                                               &p, NULL),
                           HOMPACK_NF_SUCCESS, solver);
            } else {
                CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                             linear_jac, NULL, &p, NULL),
                           HOMPACK_NF_SUCCESS, solver);
            }
            CHECK_CODE(hompack_nf_solve(solver, x0, curve ? a : NULL, solution, NULL),
                       HOMPACK_NF_CALLBACK_ERROR, solver);
            CHECK(strstr(hompack_nf_message(solver), "callback") != NULL);

            /* No callback is called after the one that failed. */
            CHECK(kind % 2 == 0 ? p.f_calls == fail_at : p.jac_calls == fail_at);

            /* The solve cannot be restarted. */
            CHECK_CODE(hompack_nf_restart(solver, solution, NULL), HOMPACK_NF_INPUT_ERROR,
                       solver);
        }
    }
}

static void test_non_finite_inputs(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 2.0};
    hompack_nf_config config;
    double x0[1] = {NAN};
    double solution[1] = {-1.0};
    hompack_nf_result result;

    hompack_nf_config_defaults(&config);
    config.ansre = NAN;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, &p, &config),
               HOMPACK_NF_INPUT_ERROR, solver);

    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, &p, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, x0, NULL, solution, &result), HOMPACK_NF_INPUT_ERROR,
               solver);
    CHECK(strstr(hompack_nf_message(solver), "finite") != NULL);
    CHECK(solution[0] == -1.0); /* untouched on an input error */
    CHECK(p.f_calls == 0);

    /* A NaN returned by a callback at the initial point is reported at once. */
    double start[1] = {0.0};
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, nan_f, NULL, NULL,
                                 NULL, NULL),
               HOMPACK_NF_SUCCESS, solver);
    CHECK_CODE(hompack_nf_solve(solver, start, NULL, solution, &result), HOMPACK_NF_NONFINITE,
               solver);
    CHECK(result.nfe == 1 && result.steps == 0);
}

static void test_config_resolution(hompack_nf_solver *solver)
{
    hompack_nf_config config;
    hompack_nf_config effective;

    /* Defaults are substituted at initialization. */
    hompack_nf_config_defaults(&config);
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_NF_SUCCESS, solver);
    CHECK(hompack_nf_get_config(solver, &effective) == HOMPACK_NF_SUCCESS);
    CHECK(effective.arcre > 0.0 && effective.hmax == 1.0 && effective.bmax == 3.0);

    /* Inconsistent step-size parameters are rejected. */
    config.hmin = 1.0;
    config.hmax = 1e-3;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_NF_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "hmin") != NULL);
}

static void test_independent_solvers(void)
{
    /* Two handles keep separate callbacks, data and state. */
    hompack_nf_solver *s1 = hompack_nf_create();
    hompack_nf_solver *s2 = hompack_nf_create();
    probe p1 = {.n = 1, .target = 5.0};
    probe p2 = {.n = 1, .target = -7.0};
    double x0[1] = {0.0};
    double x1[1], x2[1];

    CHECK(s1 != NULL && s2 != NULL);
    CHECK_CODE(hompack_nf_init_f(s1, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, &p1, NULL),
               HOMPACK_NF_SUCCESS, s1);
    CHECK_CODE(hompack_nf_init_f(s2, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL,
                                 &p2, NULL),
               HOMPACK_NF_SUCCESS, s2);
    CHECK_CODE(hompack_nf_solve(s2, x0, NULL, x2, NULL), HOMPACK_NF_SUCCESS, s2);
    CHECK_CODE(hompack_nf_solve(s1, x0, NULL, x1, NULL), HOMPACK_NF_SUCCESS, s1);
    CHECK(fabs(x1[0] - p1.target) < 1.0e-8);
    CHECK(fabs(x2[0] - p2.target) < 1.0e-7);
    CHECK(p1.jac_calls > 0 && p2.jac_calls == 0);
    hompack_nf_destroy(s1);
    hompack_nf_destroy(s2);
}

int main(void)
{
    hompack_nf_solver *solver;

    test_library_info();
    test_null_handle();

    solver = hompack_nf_create();
    CHECK(solver != NULL);
    test_init_errors(solver);
    test_zero_find_and_restart(solver);
    test_tolerance_increase(solver);
    test_finite_difference_jacobian(solver);
    test_fixed_point(solver);
    test_column_major_jacobian(solver);
    test_curve_tracking(solver);
    test_monitor(solver);
    test_callback_errors(solver);
    test_non_finite_inputs(solver);
    test_config_resolution(solver);
    hompack_nf_destroy(solver);

    test_independent_solvers();

    puts("All nf C API tests passed.");
    return 0;
}
