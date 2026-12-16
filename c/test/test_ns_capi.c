/* Tests of the C interface of the normal-flow (`ns`) solver. */

#include <hompack/hompack.h>

#include <stddef.h>

#define METHOD "ns"
#define S(name) hompack_ns_##name
#define S_MAY_DECREASE 0
#define SPARSE
#define RHOA_ARG

typedef hompack_ns_solver solver_t;
typedef hompack_ns_config config_t;

#include "solver_tests.h"
#include "sparse_tests.h"

/* ---- Tests specific to ns --------------------------------------------------------------- */

/* The configuration is that of `nf`, with the same defaults. */
static void test_config(hompack_ns_solver *solver)
{
    hompack_ns_config config;
    hompack_nf_config dense;
    hompack_ns_config effective;

    hompack_ns_config_defaults(&config);
    hompack_nf_config_defaults(&dense);
    CHECK(config.answer_rtol == dense.answer_rtol && config.max_steps == dense.max_steps);

    config.answer_rtol = 3.0e-9;
    config.max_steps = 123;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_ns_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.answer_rtol == config.answer_rtol);
    CHECK(effective.hmax > 0.0 && effective.max_steps == config.max_steps);

    config.answer_rtol = NAN;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_ns_message(solver), "answer_rtol") != NULL);
}

int main(void)
{
    hompack_ns_solver *solver;

    for (linear_solver = HOMPACK_LINEAR_DIRECT; linear_solver <= HOMPACK_LINEAR_ITERATIVE;
         linear_solver++) {
        run_common_tests();
        run_sparse_tests();
    }
    linear_solver = HOMPACK_LINEAR_DIRECT;

    solver = hompack_ns_create();
    CHECK(solver != NULL);
    test_config(solver);
    hompack_ns_destroy(solver);

    puts("All ns C API tests passed.");
    return 0;
}
