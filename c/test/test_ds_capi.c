/* Tests of the C interface of the ordinary differential equation (`ds`) solver. */

#include <hompack/hompack.h>

#include <stddef.h>

#define METHOD "ds"
#define S(name) hompack_ds_##name
#define S_MAY_DECREASE 1
#define SPARSE
#define RHOA_ARG NULL,

typedef hompack_ds_solver solver_t;
typedef hompack_ds_config config_t;

#include "solver_tests.h"
#include "sparse_tests.h"

/* ---- Tests specific to ds --------------------------------------------------------------- */

/* rho = lambda*f(x) + (1 - lambda)*(x - a), with the `f` of the tridiagonal problem. */
static int band_rhoa(int n, int dima, double *a, double lambda, const double *x, void *data)
{
    band *b = data;
    double v[BAND_N];

    (void)dima;
    band_f(n, x, v, data);
    b->calls--;
    b->rhoa_calls++;
    for (int i = 0; i < n; i++) {
        a[i] = x[i] + lambda * v[i] / (1.0 - lambda);
    }
    return b->fail_rhoa;
}

static void test_rhoa(hompack_ds_solver *solver)
{
    /* Tridiagonal pattern with the columns in order */
    int row_ptr[BAND_N + 1], col_ind[3 * BAND_N];
    const double start[BAND_N] = {0.0};
    double x[BAND_N];
    hompack_ds_config config;
    band b = {.row_ptr = row_ptr, .col_ind = col_ind};
    int nnz = 0;

    row_ptr[0] = 0;
    for (int i = 0; i < BAND_N; i++) {
        for (int j = i > 0 ? i - 1 : 0; j <= i + 1 && j < BAND_N; j++) {
            col_ind[nnz++] = j;
        }
        row_ptr[i + 1] = nnz;
    }

    CHECK_CODE(hompack_ds_init_rho(solver, BAND_N, BAND_N, row_ptr, col_ind,
                                   linear_solver, band_rho, band_rhojacs, band_rhoa, NULL, &b, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_ds_get_config(solver, &config), HOMPACK_SUCCESS, solver);
    CHECK(fabs(config.track_tol - 0.5 * sqrt(config.answer_tol)) < 1.0e-14);
    CHECK_CODE(hompack_ds_solve(solver, start, start, x, NULL), HOMPACK_SUCCESS, solver);
    CHECK(b.rhoa_calls > 0 && !b.bad_size);
    for (int i = 0; i < BAND_N; i++) {
        CHECK(fabs(x[i] - (1.0 + (double)i / BAND_N)) < 1.0e-7);
    }

    /* A failing rhoa aborts the solve. */
    b.fail_rhoa = 1;
    b.rhoa_calls = 0;
    CHECK_CODE(hompack_ds_solve(solver, start, start, x, NULL), HOMPACK_CALLBACK_ERROR, solver);
    CHECK(b.rhoa_calls == 1);
}

/* The configuration is that of `df`, with the same defaults. */
static void test_config(hompack_ds_solver *solver)
{
    hompack_ds_config config;
    hompack_df_config dense;
    hompack_ds_config effective;

    hompack_ds_config_defaults(&config);
    hompack_df_config_defaults(&dense);
    CHECK(config.answer_tol == dense.answer_tol && config.max_steps == dense.max_steps);

    config.answer_tol = 3.0e-9;
    config.max_steps = 123;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(hompack_ds_get_config(solver, &effective), HOMPACK_SUCCESS, solver);
    CHECK(effective.answer_tol == config.answer_tol);
    CHECK(effective.track_tol > 0.0 && effective.max_steps == config.max_steps);

    config.answer_tol = NAN;
    CHECK_CODE(init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, 1, linear_f, NULL, NULL, NULL,
                      &config),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(hompack_ds_message(solver), "answer_tol") != NULL);
}

int main(void)
{
    hompack_ds_solver *solver;

    for (linear_solver = HOMPACK_LINEAR_DIRECT; linear_solver <= HOMPACK_LINEAR_ITERATIVE;
         linear_solver++) {
        run_common_tests();
        run_sparse_tests();
    }
    linear_solver = HOMPACK_LINEAR_DIRECT;

    solver = hompack_ds_create();
    CHECK(solver != NULL);
    test_rhoa(solver);
    test_config(solver);
    hompack_ds_destroy(solver);

    puts("All ds C API tests passed.");
    return 0;
}
