/* Tests of the C interface of the ordinary differential equation (`df`) solver. */

#include <hompack/hompack.h>

#include <math.h>
#include <stddef.h>

#define METHOD "df"
#define S(name) hompack_df_##name
#define S_MAY_DECREASE 1

typedef hompack_df_solver solver_t;
typedef hompack_df_config config_t;

static int init_rho(solver_t *solver, int n, int dima, hompack_rho_fn rho,
                    hompack_rhojac_fn rhojac, hompack_monitor_fn monitor, void *data,
                    const config_t *config)
{
    return hompack_df_init_rho(solver, n, dima, rho, rhojac, NULL, monitor, data, config);
}

#include "solver_tests.h"

/* ---- A long curve: rho = lambda*f(x) + (1 - lambda)*(x - a), f(x) = x - sin(x)/2 - 30 --- */

static double blend_target_f(double x)
{
    return x - 0.5 * sin(x) - 30.0;
}

static int blend_rho(int n, int dima, const double *a, double lambda, const double *x,
                     double *v, void *data)
{
    check_size(data, n, dima);
    v[0] = lambda * blend_target_f(x[0]) + (1.0 - lambda) * (x[0] - a[0]);
    return 0;
}

static int blend_rhojac(int n, int dima, const double *a, double lambda, const double *x,
                        double *jac, void *data)
{
    check_size(data, n, dima);
    jac[0] = blend_target_f(x[0]) - (x[0] - a[0]);
    jac[1] = 1.0 - 0.5 * lambda * cos(x[0]);
    return 0;
}

static int blend_rhoa(int n, int dima, double *a, double lambda, const double *x, void *data)
{
    probe *p = data;

    check_size(p, n, dima);
    p->rhoa_calls++;
    a[0] = x[0] + lambda * blend_target_f(x[0]) / (1.0 - lambda);
    return p->fail_rhoa;
}

/* ---- Tests specific to df --------------------------------------------------------------- */

static void test_rhoa(hompack_df_solver *solver)
{
    const double a[1] = {0.2};
    const double x0[1] = {0.2};
    double x[1];
    hompack_df_config config;
    hompack_result fixed_a, updated_a;
    probe p = {.n = 1, .dima = 1};

    /* Without rhoa, the default track_tol is tighter. */
    CHECK_CODE(hompack_df_init_rho(solver, 1, 1, blend_rho, blend_rhojac, NULL, NULL, &p,
                                   NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_get_config(solver, &config), HOMPACK_SUCCESS, solver);
    CHECK(fabs(config.track_tol - 0.005 * sqrt(config.answer_tol)) < 1.0e-14);
    CHECK_CODE(hompack_df_solve(solver, x0, a, x, &fixed_a), HOMPACK_SUCCESS, solver);
    CHECK(fabs(blend_target_f(x[0])) < 1.0e-5);
    CHECK(p.rhoa_calls == 0);

    /* With rhoa, called at each restart, the accuracy is that of answer_tol. */
    CHECK_CODE(hompack_df_init_rho(solver, 1, 1, blend_rho, blend_rhojac, blend_rhoa, NULL,
                                   &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_get_config(solver, &config), HOMPACK_SUCCESS, solver);
    CHECK(fabs(config.track_tol - 0.5 * sqrt(config.answer_tol)) < 1.0e-14);
    CHECK_CODE(hompack_df_solve(solver, x0, a, x, &updated_a), HOMPACK_SUCCESS, solver);
    CHECK(fabs(blend_target_f(x[0])) < 1.0e-8);
    CHECK(p.rhoa_calls >= 2 && !p.bad_size);
    CHECK(updated_a.njev < fixed_a.njev);
    CHECK(a[0] == 0.2); /* the caller's array is not modified */

    /* A failing rhoa aborts the solve. */
    p.fail_rhoa = 1;
    p.rhoa_calls = 0;
    CHECK_CODE(hompack_df_init_rho(solver, 1, 1, blend_rho, blend_rhojac, blend_rhoa, NULL,
                                   &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_solve(solver, x0, a, x, NULL), HOMPACK_CALLBACK_ERROR, solver);
    CHECK(p.rhoa_calls == 1);

    /* A reinitialization without rhoa forgets the previous one. */
    p.rhoa_calls = 0;
    CHECK_CODE(hompack_df_init_rho(solver, 1, 1, blend_rho, blend_rhojac, NULL, NULL, &p,
                                   NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_solve(solver, x0, a, x, NULL), HOMPACK_SUCCESS, solver);
    CHECK(p.rhoa_calls == 0);
}

static void test_tolerance_increase(hompack_df_solver *solver)
{
    probe p = {.n = 1, .target = 1.0};
    double x[1] = {0.0};
    hompack_df_config config;
    hompack_df_config in_effect;
    hompack_result result;
    int code;

    hompack_df_config_defaults(&config);
    config.track_tol = 0.5 * DBL_EPSILON;
    config.answer_tol = 1.0e-6;
    CHECK_CODE(hompack_df_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                 linear_jac, NULL, &p, &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_solve(solver, x, NULL, x, &result), HOMPACK_TOL_INCREASED, solver);

    /* The bound is reported in the result, and the configuration is not modified. */
    CHECK(result.rtol_min > config.track_tol && result.atol_min == result.rtol_min);
    CHECK_CODE(hompack_df_get_config(solver, &in_effect), HOMPACK_SUCCESS, solver);
    CHECK(in_effect.track_tol == config.track_tol);
    CHECK(in_effect.answer_tol == config.answer_tol);
    CHECK(in_effect.max_steps == config.max_steps);

    code = HOMPACK_TOL_INCREASED;
    for (int i = 0; i < 100 && code == HOMPACK_TOL_INCREASED; i++) {
        code = hompack_df_restart(solver, x, NULL);
    }
    CHECK_CODE(code, HOMPACK_SUCCESS, solver);
    CHECK(fabs(x[0] - p.target) < 1.0e-5);
}

static void test_config(hompack_df_solver *solver)
{
    hompack_df_config config;
    hompack_df_config effective;

    /* Defaults are substituted at initialization. */
    hompack_df_config_defaults(&config);
    CHECK(config.track_tol <= 0.0 && config.answer_tol > 0.0);
    CHECK_CODE(hompack_df_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_df_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.track_tol > 0.0 && effective.answer_tol == config.answer_tol);
    CHECK(effective.max_steps == config.max_steps);

    config.answer_tol = NAN;
    CHECK_CODE(hompack_df_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_df_message(solver), "answer_tol") != NULL);
}

int main(void)
{
    hompack_df_solver *solver;

    run_common_tests();

    solver = hompack_df_create();
    CHECK(solver != NULL);
    test_rhoa(solver);
    test_tolerance_increase(solver);
    test_config(solver);
    hompack_df_destroy(solver);

    puts("All df C API tests passed.");
    return 0;
}
