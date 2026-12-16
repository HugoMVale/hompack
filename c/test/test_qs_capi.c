/* Tests of the C interface of the augmented Jacobian matrix (`qs`) solver. */

#include <hompack/hompack.h>

#include <stddef.h>

#define METHOD "qs"
#define S(name) hompack_qs_##name
#define S_MAY_DECREASE 0
#define SPARSE
#define RHOA_ARG

typedef hompack_qs_solver solver_t;
typedef hompack_qs_config config_t;

#include "solver_tests.h"
#include "sparse_tests.h"

/* ---- Tests specific to qs --------------------------------------------------------------- */

/* The configuration is that of `qf`, with the same defaults. */
static void test_config(hompack_qs_solver *solver)
{
    hompack_qs_config config;
    hompack_qf_config dense;
    hompack_qs_config effective;

    hompack_qs_config_defaults(&config);
    hompack_qf_config_defaults(&dense);
    CHECK(config.answer_rtol == dense.answer_rtol && config.max_steps == dense.max_steps);

    config.answer_rtol = 3.0e-9;
    config.max_steps = 123;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_qs_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.answer_rtol == config.answer_rtol);
    CHECK(effective.hmax > 0.0 && effective.max_steps == config.max_steps);

    config.answer_rtol = NAN;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_qs_message(solver), "answer_rtol") != NULL);
}

int main(void)
{
    hompack_qs_solver *solver;

    for (linear_solver = HOMPACK_LINEAR_DIRECT; linear_solver <= HOMPACK_LINEAR_ITERATIVE;
         linear_solver++) {
        run_common_tests();
        run_sparse_tests();
    }
    linear_solver = HOMPACK_LINEAR_DIRECT;

    solver = hompack_qs_create();
    CHECK(solver != NULL);
    test_config(solver);
    hompack_qs_destroy(solver);

    puts("All qs C API tests passed.");
    return 0;
}
