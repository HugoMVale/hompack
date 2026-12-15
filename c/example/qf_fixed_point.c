/*
 * Find a fixed point of Watson's map, f_i(x) = exp(cos(i * sum(x))), with the augmented
 * Jacobian matrix (`qf`) solver. The zero curve of this problem is long and has many turns.
 * The solver updates an approximation of the Jacobian between evaluations, so it needs fewer
 * of them than `nf`.
 */

#include <math.h>
#include <stdio.h>

#include <hompack/hompack.h>

#define N 3
#define MAX_RESTARTS 10

/* Watson's fixed-point map. */
static int watson_f(int n, const double* x, double* v, void* data)
{
    double sum = 0.0;

    (void)data; /* user data, not used here */

    for (int i = 0; i < n; i++) {
        sum += x[i];
    }
    for (int i = 0; i < n; i++) {
        v[i] = exp(cos((i + 1) * sum));
    }
    return 0;
}

/* Jacobian of Watson's map, stored in column-major order. */
static int watson_fjac(int n, const double* x, double* jac, void* data)
{
    double sum = 0.0;

    (void)data;

    for (int i = 0; i < n; i++) {
        sum += x[i];
    }
    for (int i = 0; i < n; i++) {
        double value = -(i + 1) * sin((i + 1) * sum) * exp(cos((i + 1) * sum));
        for (int j = 0; j < n; j++) {
            jac[i + j * n] = value;
        }
    }
    return 0;
}

int main(void)
{
    const double x0[N] = {0.0};
    double x[N];
    double v[N];

    hompack_qf_solver* solver = hompack_qf_create();
    if (solver == NULL) {
        fprintf(stderr, "Could not create the solver.\n");
        return 1;
    }

    /* Start from the defaults and change only the settings of interest */
    hompack_qf_config config;
    hompack_qf_config_defaults(&config);
    config.answer_rtol = 1e-12;
    config.answer_atol = 1e-12;

    /* The Jacobian is optional; if NULL, finite differences are used */
    int status = hompack_qf_init_f(solver, HOMPACK_PROBLEM_FIX_POINT, N, watson_f, watson_fjac,
                                   NULL, NULL, &config);
    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_qf_message(solver));
        hompack_qf_destroy(solver);
        return 1;
    }

    hompack_result result;
    status = hompack_qf_solve(solver, x0, NULL, x, &result);

    /* These two outcomes are not failures: the solve can be continued where it stopped */
    for (int i = 0; i < MAX_RESTARTS; i++) {
        if (status != HOMPACK_ITER_LIMIT && status != HOMPACK_TOL_INCREASED) {
            break;
        }
        status = hompack_qf_restart(solver, x, &result);
    }

    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_qf_message(solver));
        hompack_qf_destroy(solver);
        return 1;
    }

    watson_f(N, x, v, NULL);
    double norm = 0.0;
    for (int i = 0; i < N; i++) {
        norm += (x[i] - v[i]) * (x[i] - v[i]);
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

    hompack_qf_destroy(solver);
    return 0;
}
