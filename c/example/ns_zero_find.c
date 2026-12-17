/*
 * Solve the Bratu problem, -laplacian(u) = mu*exp(u) in the unit square with u = 0 on its
 * boundary, with the normal-flow solver for sparse Jacobians (`ns`). The equation is
 * discretized with finite differences on a grid of M by M interior points.
 */

#include <math.h>
#include <stdio.h>

#include <hompack/hompack.h>

#define M 31
#define N (M * M)
#define MAX_RESTARTS 10

/* Parameters of the problem and sparsity pattern of its Jacobian. */
typedef struct bratu_problem {
    double mu;
    int row_ptr[N + 1];
    int col_ind[5 * N];
} bratu_problem;

/* Create the sparsity pattern, with indices starting at 0. The equation of a grid point
 * depends on this point and on its neighbors in the four directions. */
static void bratu_pattern(bratu_problem* problem)
{
    int nnz = 0;

    for (int j = 0; j < M; j++) {
        for (int i = 0; i < M; i++) {
            int k = i + j * M;
            problem->row_ptr[k] = nnz;
            if (j > 0) {
                problem->col_ind[nnz++] = k - M;
            }
            if (i > 0) {
                problem->col_ind[nnz++] = k - 1;
            }
            problem->col_ind[nnz++] = k;
            if (i < M - 1) {
                problem->col_ind[nnz++] = k + 1;
            }
            if (j < M - 1) {
                problem->col_ind[nnz++] = k + M;
            }
        }
    }
    problem->row_ptr[N] = nnz;
}

/* Residuals of the discretized equations. */
static int bratu_f(int n, const double* x, double* v, void* data)
{
    const bratu_problem* problem = data;
    const double h = 1.0 / (M + 1);

    for (int k = 0; k < n; k++) {
        v[k] = 5.0 * x[k] - problem->mu * h * h * exp(x[k]);
        for (int p = problem->row_ptr[k]; p < problem->row_ptr[k + 1]; p++) {
            v[k] -= x[problem->col_ind[p]];
        }
    }
    return 0;
}

/* Nonzeros of the Jacobian, in the order of the sparsity pattern. */
static int bratu_fjacs(int n, int nnz, const double* x, double* values, void* data)
{
    const bratu_problem* problem = data;
    const double h = 1.0 / (M + 1);

    (void)nnz; /* equal to row_ptr[n] */

    for (int k = 0; k < n; k++) {
        for (int p = problem->row_ptr[k]; p < problem->row_ptr[k + 1]; p++) {
            values[p] = problem->col_ind[p] == k ? 4.0 - problem->mu * h * h * exp(x[k]) : -1.0;
        }
    }
    return 0;
}

int main(void)
{
    static const double x0[N] = {0.0};
    static double x[N];
    static double v[N];
    static bratu_problem problem = {.mu = 5.0};

    hompack_ns_solver* solver = hompack_ns_create();
    if (solver == NULL) {
        fprintf(stderr, "Could not create the solver.\n");
        return 1;
    }

    /* The Jacobian is optional; if NULL, finite differences are used. Thanks to the sparsity
     * pattern, they only take a few evaluations of the function. */
    bratu_pattern(&problem);
    int status = hompack_ns_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, N, problem.row_ptr,
                                   problem.col_ind, HOMPACK_LINEAR_DIRECT, bratu_f, bratu_fjacs,
                                   NULL, &problem, NULL);
    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_ns_message(solver));
        hompack_ns_destroy(solver);
        return 1;
    }

    hompack_result result;
    status = hompack_ns_solve(solver, x0, NULL, x, &result);

    /* These two outcomes are not failures: the solve can be continued where it stopped */
    for (int i = 0; i < MAX_RESTARTS; i++) {
        if (status != HOMPACK_ITER_LIMIT && status != HOMPACK_TOL_INCREASED) {
            break;
        }
        status = hompack_ns_restart(solver, x, &result);
    }

    if (status != HOMPACK_SUCCESS) {
        fprintf(stderr, "%s\n", hompack_ns_message(solver));
        hompack_ns_destroy(solver);
        return 1;
    }

    bratu_f(N, x, v, &problem);
    double norm = 0.0;
    for (int i = 0; i < N; i++) {
        norm += v[i] * v[i];
    }

    printf("Unknowns: %d, nonzeros of the Jacobian: %d\n", N, problem.row_ptr[N]);
    printf("Value at the center: %.8f\n", x[N / 2]);
    printf("Residual norm: %.2e\n", sqrt(norm));
    printf("Arc length: %.6f\n", result.arc_length);
    printf("Steps: %d\n", result.steps);
    printf("Function evaluations: %d, Jacobian evaluations: %d\n", result.nfev, result.njev);

    hompack_ns_destroy(solver);
    return 0;
}
