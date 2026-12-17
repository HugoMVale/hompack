/* Tests of the C interface of the normal-flow (`nf`) solver. */

#include <hompack/hompack.h>

#include <stddef.h>

#define METHOD "nf"
#define S(name) hompack_nf_##name
#define S_MAY_DECREASE 0

typedef hompack_nf_solver solver_t;
typedef hompack_nf_config config_t;

static int init_rho(solver_t *solver, int n, int dima, hompack_rho_fn rho,
                    hompack_rhojac_fn rhojac, hompack_monitor_fn monitor, void *data,
                    const config_t *config)
{
    return hompack_nf_init_rho(solver, n, dima, rho, rhojac, monitor, data, config);
}

#include "solver_tests.h"

static void test_status_strings(void)
{
    for (int code = HOMPACK_NONE; code <= HOMPACK_LINEAR_FAILED; code++) {
        const char *text = hompack_status_string(code);
        CHECK(text != NULL && text[0] != '\0');
        CHECK(strstr(text, "Unknown") == NULL);
    }
    CHECK(strstr(hompack_status_string(HOMPACK_SUCCESS), "Successful") != NULL);
    CHECK(strstr(hompack_status_string(-5), "Unknown") != NULL);
    CHECK(strstr(hompack_status_string(999), "Unknown") != NULL);
}

static void test_tolerance_increase(hompack_nf_solver *solver)
{
    probe p = {.n = 1, .target = 1.0};
    double x[1] = {0.0};
    hompack_nf_config config;
    hompack_nf_config in_effect;
    hompack_result result;
    char message[512];

    hompack_nf_config_defaults(&config);
    config.track_rtol = config.track_atol = config.answer_rtol = config.answer_atol = 0.5 * DBL_EPSILON;
    config.lideal = 0.4;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f,
                                 linear_jac, NULL, &p, &config),
               HOMPACK_SUCCESS, solver);

    /* x aliases x0. */
    CHECK_CODE(hompack_nf_solve(solver, x, NULL, x, &result), HOMPACK_TOL_INCREASED, solver);
    CHECK(result.rtol_min > config.answer_rtol && result.atol_min >= config.answer_atol);

    /* Solving does not modify the configuration, and get_config keeps the message. */
    snprintf(message, sizeof message, "%s", hompack_nf_message(solver));
    CHECK_CODE(hompack_nf_get_config(solver, &in_effect), HOMPACK_SUCCESS, solver);
    CHECK(strcmp(message, hompack_nf_message(solver)) == 0);
    CHECK(in_effect.answer_rtol == config.answer_rtol);
    CHECK(in_effect.track_rtol == config.track_rtol);
    CHECK(in_effect.max_steps == config.max_steps);
    CHECK(in_effect.lideal == config.lideal);
    /* Defaults substituted for the nonpositive step-size parameters are visible too. */
    CHECK(in_effect.hmax > 0.0 && in_effect.p > 0.0);

    /* The solve can be restarted. Whether it then converges with the increased tolerances
       depends on the problem, so only check that the restart was accepted and ran. */
    p.f_calls = 0;
    CHECK(hompack_nf_restart(solver, x, NULL) != HOMPACK_INPUT_ERROR);
    CHECK(p.f_calls > 0);
}

static void test_non_finite_config(hompack_nf_solver *solver)
{
    hompack_nf_config config;

    hompack_nf_config_defaults(&config);
    config.answer_rtol = NAN;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_INPUT_ERROR, solver);
}

static void test_config_resolution(hompack_nf_solver *solver)
{
    hompack_nf_config config;
    hompack_nf_config effective;

    /* Defaults are substituted at initialization. */
    hompack_nf_config_defaults(&config);
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_SUCCESS, solver);
    CHECK(hompack_nf_get_config(solver, &effective) == HOMPACK_SUCCESS);
    CHECK(effective.track_rtol > 0.0 && effective.hmax == 1.0 && effective.bmax == 3.0);

    /* Inconsistent step-size parameters are rejected. */
    config.hmin = 1.0;
    config.hmax = 1e-3;
    CHECK_CODE(hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, linear_jac,
                                 NULL, NULL, &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_nf_message(solver), "hmin") != NULL);
}

int main(void)
{
    hompack_nf_solver *solver;

    test_status_strings();
    run_common_tests();

    solver = hompack_nf_create();
    CHECK(solver != NULL);
    test_tolerance_increase(solver);
    test_non_finite_config(solver);
    test_config_resolution(solver);
    hompack_nf_destroy(solver);

    puts("All nf C API tests passed.");
    return 0;
}
