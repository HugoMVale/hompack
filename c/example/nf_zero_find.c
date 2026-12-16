/*
 * Find a zero of Brown's almost-linear function with the normal-flow (`nf`) solver.
 */

#include <math.h>
#include <stdio.h>

#include <hompack/hompack.h>

#define N 5
#define MAX_RESTARTS 10

/* Brown's almost-linear function. */
static int brown_f(int n, const double* x, double* v, void* data)
{
    double sum = 0.0;
    double prod = 1.0;

    (void)data; /* user data, not used here */

    for (int i = 0; i < n; i++) {
        sum += x[i];
        prod *= x[i];
    }
    v[0] = prod - 1.0;
    for (int i = 1; i < n; i++) {
        v[i] = x[i] + sum - (n + 1);
    }
    return 0;
}

/* Jacobian of Brown's function, stored in column-major order. */
static int brown_fjac(int n, const double* x, double* jac, void* data)
{
    (void)data;

    for (int j = 0; j < n; j++) {
        double prod = 1.0;
        for (int k = 0; k < n; k++) {
            if (k != j) {
                prod *= x[k];
            }
        }
        jac[j * n] = prod; /* first row */
        for (int i = 1; i < n; i++) {
            jac[i + j * n] = (i == j) ? 2.0 : 1.0;
        }
    }
    return 0;
}

int main(void)
{
    const double x0[N] = {0.0};
    double x[N];
    double v[N];

    hompack_nf_solver* solver = hompack_nf_create();
    if (solver == NULL) {
        fprintf(stderr, "Could not create the solver.\n");
        return 1;
    }

    /* Start from the defaults and change only the settings of interest */
    hompack_nf_config config;
    hompack_nf_config_defaults(&config);
    config.answer_rtol = 1e-12;
    config.answer_atol = 1e-12;

    /* The Jacobian is optional; if NULL, finite differences are used */
    int status = hompack_nf_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, N, brown_f, brown_fjac,
                                   NULL, NULL, &config);
    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_nf_message(solver));
        hompack_nf_destroy(solver);
        return 1;
    }

    hompack_result result;
    status = hompack_nf_solve(solver, x0, NULL, x, &result);

    /* These two outcomes are not failures: the solve can be continued where it stopped */
    for (int i = 0; i < MAX_RESTARTS; i++) {
        if (status != HOMPACK_ITER_LIMIT && status != HOMPACK_TOL_INCREASED) {
            break;
        }
        status = hompack_nf_restart(solver, x, &result);
    }

    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_nf_message(solver));
        hompack_nf_destroy(solver);
        return 1;
    }

    brown_f(N, x, v, NULL);
    double norm = 0.0;
    for (int i = 0; i < N; i++) {
        norm += v[i] * v[i];
    }

    printf("Solution x:");
    for (int i = 0; i < N; i++) {
        printf(" %.8f", x[i]);
    }
    printf("\n");
    printf("Residual norm: %.2e\n", sqrt(norm));
    printf("Arc length: %.6f\n", result.arc_length);
    printf("Steps: %d\n", result.steps);
    printf("Function evaluations: %d, Jacobian evaluations: %d\n", result.nfev, result.njev);

    hompack_nf_destroy(solver);
    return 0;
}
