/* Tests of the C interface of the augmented Jacobian matrix (`qf`) solver. */

#include <hompack/hompack.h>

#include <stddef.h>

#define METHOD "qf"
#define S(name) hompack_qf_##name
#define S_MAY_DECREASE 0

typedef hompack_qf_solver solver_t;
typedef hompack_qf_config config_t;

static int init_rho(solver_t *solver, int n, int dima, hompack_rho_fn rho,
                    hompack_rhojac_fn rhojac, hompack_monitor_fn monitor, void *data,
                    const config_t *config)
{
    return hompack_qf_init_rho(solver, n, dima, rho, rhojac, monitor, data, config);
}

#include "solver_tests.h"

/* ---- Tests specific to qf --------------------------------------------------------------- */

static void test_config(hompack_qf_solver *solver)
{
    hompack_qf_config config;
    hompack_qf_config effective;

    /* Defaults are substituted at initialization. */
    hompack_qf_config_defaults(&config);
    CHECK_CODE(hompack_qf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_qf_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.arcre > 0.0 && effective.arcae > 0.0 && effective.hmin > 0.0);
    CHECK(effective.hmax == 1.0 && effective.bmin == 0.1 && effective.bmax == 7.0);

    /* Every field goes through, so the C and Fortran layouts agree. */
    config = (hompack_qf_config){.arcre = 1.0e-3, .arcae = 2.0e-3, .ansre = 3.0e-9,
                                 .ansae = 4.0e-9, .hmin = 5.0e-6, .hmax = 0.75,
                                 .bmin = 0.25, .bmax = 6.0, .max_steps = 123};
    CHECK_CODE(hompack_qf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_qf_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.arcre == config.arcre && effective.arcae == config.arcae);
    CHECK(effective.ansre == config.ansre && effective.ansae == config.ansae);
    CHECK(effective.hmin == config.hmin && effective.hmax == config.hmax);
    CHECK(effective.bmin == config.bmin && effective.bmax == config.bmax);
    CHECK(effective.max_steps == config.max_steps);

    /* Non-finite and inconsistent parameters are rejected. */
    config.ansre = NAN;
    CHECK_CODE(hompack_qf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_INPUT_ERROR, solver);
    hompack_qf_config_defaults(&config);
    config.hmin = 1.0;
    config.hmax = 1.0e-3;
    CHECK_CODE(hompack_qf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_qf_message(solver), "hmin") != NULL);
}

static void test_tolerance_increase(hompack_qf_solver *solver)
{
    probe p = {.n = 1, .target = 1.0};
    double x[1] = {0.0};
    hompack_qf_config config;
    hompack_qf_config in_effect;
    hompack_result result;

    hompack_qf_config_defaults(&config);
    config.arcre = config.arcae = config.ansre = config.ansae = 0.5 * DBL_EPSILON;
    CHECK_CODE(hompack_qf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, &p, &config),
               HOMPACK_SUCCESS, solver);

    /* x aliases x0. */
    CHECK_CODE(hompack_qf_solve(solver, x, NULL, x, &result), HOMPACK_TOL_INCREASED, solver);
    CHECK(result.rtol_min > config.ansre && result.atol_min >= config.ansae);
    CHECK_CODE(hompack_qf_get_config(solver, &in_effect), HOMPACK_SUCCESS, solver);
    CHECK(in_effect.arcre == config.arcre && in_effect.ansre == config.ansre);

    p.f_calls = 0;
    CHECK(hompack_qf_restart(solver, x, NULL) != HOMPACK_INPUT_ERROR);
    CHECK(p.f_calls > 0);
}

int main(void)
{
    hompack_qf_solver *solver;

    run_common_tests();

    solver = hompack_qf_create();
    CHECK(solver != NULL);
    test_config(solver);
    test_tolerance_increase(solver);
    hompack_qf_destroy(solver);

    puts("All qf C API tests passed.");
    return 0;
}
