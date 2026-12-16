/*
 * Track the zero curve of a homotopy map with the ordinary differential equation (`df`)
 * solver. Fixed-point and zero-finding problems are solved as in the `nf_zero_find`
 * example, with the `hompack_df_*` functions in place of the `hompack_nf_*` ones.
 */

#include <math.h>
#include <stdio.h>

#include <hompack/hompack.h>

#define N 2
#define MAX_RESTARTS 10

/* The function whose zero is sought, i.e., rho(a, 1, x). */
static void f(const double* x, double* v)
{
    v[0] = x[0] - 0.5 * sin(x[1]) - 10.0;
    v[1] = x[1] - 0.5 * cos(x[0]) - 20.0;
}

/* Homotopy map rho(a, lambda, x) = lambda*f(x) + (1 - lambda)*(x - a). */
static int rho(int n, int dima, const double* a, double lambda, const double* x, double* v,
               void* data)
{
    (void)n; /* this problem always has N unknowns */
    (void)dima;
    (void)data; /* user data, not used here */

    f(x, v);
    for (int i = 0; i < N; i++) {
        v[i] = lambda * v[i] + (1.0 - lambda) * (x[i] - a[i]);
    }
    return 0;
}

/* Jacobian with respect to (lambda, x), stored in column-major order. */
static int rhojac(int n, int dima, const double* a, double lambda, const double* x,
                  double* jac, void* data)
{
    double v[N];
    (void)n; /* this problem always has N unknowns */
    (void)dima;
    (void)data;

    f(x, v);
    for (int i = 0; i < N; i++) {
        jac[i] = v[i] - (x[i] - a[i]); /* column 0: lambda */
    }
    jac[0 + 1 * N] = 1.0;
    jac[1 + 1 * N] = 0.5 * lambda * sin(x[0]);
    jac[0 + 2 * N] = -0.5 * lambda * cos(x[1]);
    jac[1 + 2 * N] = 1.0;
    return 0;
}

/* The parameter vector a for which rho(a, lambda, x) = 0, with lambda < 1. */
static int rhoa(int n, int dima, double* a, double lambda, const double* x, void* data)
{
    double v[N];
    (void)n; /* this problem always has N unknowns */
    (void)dima;
    (void)data;

    f(x, v);
    for (int i = 0; i < N; i++) {
        a[i] = x[i] + lambda * v[i] / (1.0 - lambda);
    }
    return 0;
}

int main(void)
{
    /* The curve starts at the solution of rho(a, 0, x) = 0, which is x = a */
    const double a[N] = {0.0, 0.0};
    const double x0[N] = {0.0, 0.0};
    double x[N];
    double v[N];

    hompack_df_solver* solver = hompack_df_create();
    if (solver == NULL) {
        fprintf(stderr, "Could not create the solver.\n");
        return 1;
    }

    /* Start from the defaults and change only the settings of interest */
    hompack_df_config config;
    hompack_df_config_defaults(&config);
    config.answer_tol = 1e-12;

    /* The Jacobian is optional; if NULL, finite differences are used. rhoa is optional too:
       it lets the solver remove the error made while following the curve */
    int status = hompack_df_init_rho(solver, N, N, rho, rhojac, rhoa, NULL, NULL, &config);
    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_df_message(solver));
        hompack_df_destroy(solver);
        return 1;
    }

    hompack_result result;
    status = hompack_df_solve(solver, x0, a, x, &result);

    /* These two outcomes are not failures: the solve can be continued where it stopped */
    for (int i = 0; i < MAX_RESTARTS; i++) {
        if (status != HOMPACK_ITER_LIMIT && status != HOMPACK_TOL_INCREASED) {
            break;
        }
        status = hompack_df_restart(solver, x, &result);
    }

    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_df_message(solver));
        hompack_df_destroy(solver);
        return 1;
    }

    f(x, v);
    printf("Solution x:");
    for (int i = 0; i < N; i++) {
        printf(" %.8f", x[i]);
    }
    printf("\n");
    printf("Residual norm: %.2e\n", sqrt(v[0] * v[0] + v[1] * v[1]));
    printf("Arc length: %.6f\n", result.arc_length);
    printf("Steps: %d\n", result.steps);
    printf("Function evaluations: %d, Jacobian evaluations: %d\n", result.nfev, result.njev);

    hompack_df_destroy(solver);
    return 0;
}
