/*
 * Tests common to the C interfaces of the solvers for sparse Jacobians, about what they do not
 * share with those for dense Jacobians. To be included after `solver_tests.h`.
 */

/* Check that a pattern is rejected, with a message that contains `text`. */
static void check_bad_pattern(solver_t *solver, int n, const int *row_ptr, const int *col_ind,
                              const char *text)
{
    CHECK_CODE(S(init_f)(solver, HOMPACK_PROBLEM_ZERO_FIND, n, row_ptr, col_ind,
                         linear_solver, affine_f, NULL, NULL, NULL, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), text) != NULL);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_init_f`") != NULL);

    CHECK_CODE(S(init_rho)(solver, n, 2, row_ptr, col_ind, linear_solver, curve_rho, NULL,
                           RHOA_ARG NULL, NULL, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), text) != NULL);
    CHECK(strstr(S(message)(solver), "`hompack_" METHOD "_init_rho`") != NULL);
}

/* Messages number the rows from 0, like the arrays. */
static void test_pattern_errors(solver_t *solver)
{
    const int row_ptr[] = {0, 2, 3};
    const int col_ind[] = {1, 0, 1};
    double x[2] = {0.0, 0.0};

    check_bad_pattern(solver, 2, NULL, col_ind, "`row_ptr` must not be null");
    check_bad_pattern(solver, 2, row_ptr, NULL, "`col_ind` must not be null");
    check_bad_pattern(solver, 2, (const int[]){1, 3, 4}, (const int[]){1, 0, 1, 0},
                      "start at 0");
    check_bad_pattern(solver, 2, (const int[]){0, 3, 2}, col_ind, "decrease; see row 1");
    check_bad_pattern(solver, 2, (const int[]){0, 1, -1}, col_ind, "decrease; see row 1");
    check_bad_pattern(solver, 2, row_ptr, (const int[]){1, 0, 2}, "out of range in row 1");
    check_bad_pattern(solver, 2, row_ptr, (const int[]){-1, 0, 1}, "out of range in row 0");
    check_bad_pattern(solver, 2, row_ptr, (const int[]){1, 1, 1}, "repeated column in row 0");

    /* The arrays are not read if `n` is invalid. */
    CHECK_CODE(S(init_f)(solver, HOMPACK_PROBLEM_ZERO_FIND, 0, NULL, NULL, linear_solver,
                         affine_f, NULL, NULL, NULL, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`n`") != NULL);

    /* Unknown linear solver */
    CHECK_CODE(S(init_f)(solver, HOMPACK_PROBLEM_ZERO_FIND, 2, row_ptr, col_ind, 0, affine_f,
                         NULL, NULL, NULL, NULL),
               HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "`linear_solver`") != NULL);

    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_INPUT_ERROR, solver);
    CHECK(strstr(S(message)(solver), "not been initialized") != NULL);
}

/* Without nonzeros, `col_ind` can be null. */
static void test_empty_pattern(solver_t *solver)
{
    const int row_ptr[] = {0, 0};
    probe p = {.n = 1, .target = 0.25};
    double x[1] = {0.0};

    CHECK_CODE(S(init_f)(solver, HOMPACK_PROBLEM_FIX_POINT, 1, row_ptr, NULL, linear_solver,
                         fixed_f, NULL, NULL, &p, NULL),
               HOMPACK_SUCCESS, solver);
    CHECK_CODE(S(solve)(solver, x, NULL, x, NULL), HOMPACK_SUCCESS, solver);
    CHECK(fabs(x[0] - p.target) < 1.0e-8);
}

/* ---- A tridiagonal problem ------------------------------------------------------------- */
/* f_i(x) = 3*x_i + x_i^3/10 - 2*x_(i+1) - x_(i-1)/2 - b_i, where b makes x_i = 1 + i/n the
 * solution. The homotopy is rho(a, lambda, x) = lambda*f(x) + (1 - lambda)*(x - a). */

#define BAND_N 12

typedef struct band {
    const int *row_ptr;
    const int *col_ind;
    int bad_size;
    int calls;
    int jac_calls;
    int rhoa_calls; /* used by the ds tests only */
    int fail_rhoa;  /* set to make rhoa fail */
} band;

static double band_term(int i, int j, double x)
{
    return i == j ? 3.0 * x + 0.1 * x * x * x : (j > i ? -2.0 * x : -0.5 * x);
}

static int band_f(int n, const double *x, double *v, void *data)
{
    band *b = data;

    b->calls++;
    for (int i = 0; i < n; i++) {
        v[i] = 0.0;
        for (int j = i > 0 ? i - 1 : 0; j <= i + 1 && j < n; j++) {
            v[i] += band_term(i, j, x[j]) - band_term(i, j, 1.0 + (double)j / n);
        }
    }
    return 0;
}

static int band_fjacs(int n, int nnz, const double *x, double *values, void *data)
{
    band *b = data;

    b->jac_calls++;
    if (nnz != b->row_ptr[n]) {
        b->bad_size = 1;
    }
    for (int i = 0; i < n; i++) {
        for (int k = b->row_ptr[i]; k < b->row_ptr[i + 1]; k++) {
            int j = b->col_ind[k];
            values[k] = i == j ? 3.0 + 0.3 * x[j] * x[j] : (j > i ? -2.0 : -0.5);
        }
    }
    return 0;
}

static int band_rho(int n, int dima, const double *a, double lambda, const double *x,
                    double *v, void *data)
{
    (void)dima;
    band_f(n, x, v, data);
    for (int i = 0; i < n; i++) {
        v[i] = lambda * v[i] + (1.0 - lambda) * (x[i] - a[i]);
    }
    return 0;
}

static int band_rhojacs(int n, int dima, int nnz, const double *a, double lambda,
                        const double *x, double *values, double *drho_dlambda, void *data)
{
    band *b = data;
    int calls = b->calls;

    if (dima != n) {
        b->bad_size = 1;
    }
    band_f(n, x, drho_dlambda, data);
    b->calls = calls; /* only count the evaluations made by the solver */
    band_fjacs(n, nnz, x, values, data);
    for (int i = 0; i < n; i++) {
        drho_dlambda[i] -= x[i] - a[i];
        for (int k = b->row_ptr[i]; k < b->row_ptr[i + 1]; k++) {
            values[k] = lambda * values[k] + (b->col_ind[k] == i ? 1.0 - lambda : 0.0);
        }
    }
    return 0;
}

static void test_tridiagonal(solver_t *solver)
{
    int row_ptr[BAND_N + 1], col_ind[3 * BAND_N];
    int nnz = 0;
    double x0[BAND_N] = {0.0};

    /* The columns of a row are not in order. */
    row_ptr[0] = 0;
    for (int i = 0; i < BAND_N; i++) {
        if (i + 1 < BAND_N) {
            col_ind[nnz++] = i + 1;
        }
        col_ind[nnz++] = i;
        if (i > 0) {
            col_ind[nnz++] = i - 1;
        }
        row_ptr[i + 1] = nnz;
    }

    for (int kind = 0; kind < 4; kind++) {
        int curve = kind >= 2;
        int analytic = kind % 2;
        int row_ptr_arg[BAND_N + 1], col_ind_arg[3 * BAND_N];
        band b = {.row_ptr = row_ptr, .col_ind = col_ind};
        double x[BAND_N];
        hompack_result result;

        memcpy(row_ptr_arg, row_ptr, sizeof row_ptr);
        memcpy(col_ind_arg, col_ind, sizeof col_ind);
        if (curve) {
            CHECK_CODE(S(init_rho)(solver, BAND_N, BAND_N, row_ptr_arg, col_ind_arg,
                                   linear_solver, band_rho, analytic ? band_rhojacs : NULL,
                                   RHOA_ARG NULL, &b, NULL),
                       HOMPACK_SUCCESS, solver);
        } else {
            CHECK_CODE(S(init_f)(solver, HOMPACK_PROBLEM_ZERO_FIND, BAND_N, row_ptr_arg,
                                 col_ind_arg, linear_solver, band_f,
                                 analytic ? band_fjacs : NULL, NULL, &b,
                                 NULL),
                       HOMPACK_SUCCESS, solver);
        }

        /* The solver has its own copy of the pattern. */
        memset(row_ptr_arg, -1, sizeof row_ptr_arg);
        memset(col_ind_arg, -1, sizeof col_ind_arg);

        CHECK_CODE(S(solve)(solver, x0, curve ? x0 : NULL, x, &result), HOMPACK_SUCCESS,
                   solver);
        for (int i = 0; i < BAND_N; i++) {
            CHECK(fabs(x[i] - (1.0 + (double)i / BAND_N)) < 1.0e-5);
        }
        CHECK(!b.bad_size);
        CHECK(result.nfev == b.calls && result.njev == b.jac_calls);
        CHECK(analytic ? result.njev > 0 : result.njev == 0);
    }
}

static void run_sparse_tests(void)
{
    solver_t *solver = S(create)();

    CHECK(solver != NULL);
    test_pattern_errors(solver);
    test_empty_pattern(solver);
    test_tridiagonal(solver);
    S(destroy)(solver);
}
