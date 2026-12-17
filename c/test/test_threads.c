/*
 * Test of the concurrent use of independent solvers: several threads run all methods, on
 * problems of different sizes, and must get exactly the same results as a single thread.
 */

#include <hompack/hompack.h>

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 24
#define THREADS 4
#define REPEATS 25

typedef enum method { DF, NF, QF, DS, NS, QS, METHODS } method;

/* A method with a problem. */
typedef struct job {
    method method;
    int linear_solver; /* sparse methods only */
    int n;
} job;

typedef struct outcome {
    int code;
    hompack_result result;
    double x[MAX_N];
} outcome;

/* Data of the callbacks of a solver. */
typedef struct problem {
    int row_ptr[MAX_N + 1];
    int col_ind[3 * MAX_N];
} problem;

/* ---- Problem: f_i(x) = 3*x_i + x_i^3/10 - 2*x_(i+1) - x_(i-1)/2 - i ---------------------- */

static int band_f(int n, const double *x, double *v, void *data)
{
    (void)data;
    for (int i = 0; i < n; i++) {
        v[i] = 3.0 * x[i] + 0.1 * x[i] * x[i] * x[i] - (double)i;
        if (i + 1 < n) {
            v[i] -= 2.0 * x[i + 1];
        }
        if (i > 0) {
            v[i] -= 0.5 * x[i - 1];
        }
    }
    return 0;
}

static double band_derivative(int i, int j, const double *x)
{
    if (i == j) {
        return 3.0 + 0.3 * x[i] * x[i];
    }
    return j == i + 1 ? -2.0 : (j == i - 1 ? -0.5 : 0.0);
}

static int band_fjac(int n, const double *x, double *jac, void *data)
{
    (void)data;
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            jac[i + j * n] = band_derivative(i, j, x);
        }
    }
    return 0;
}

static int band_fjacs(int n, int nnz, const double *x, double *values, void *data)
{
    const problem *p = data;

    if (nnz != p->row_ptr[n]) {
        return 1; /* the pattern of another solver */
    }
    for (int i = 0; i < n; i++) {
        for (int k = p->row_ptr[i]; k < p->row_ptr[i + 1]; k++) {
            values[k] = band_derivative(i, p->col_ind[k], x);
        }
    }
    return 0;
}

static void set_pattern(int n, problem *p)
{
    int nnz = 0;

    p->row_ptr[0] = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i > 0 ? i - 1 : 0; j <= i + 1 && j < n; j++) {
            p->col_ind[nnz++] = j;
        }
        p->row_ptr[i + 1] = nnz;
    }
}

/* ---- Solution of a job ------------------------------------------------------------------- */

#define SOLVE(method, out, ...)                                                           \
    do {                                                                                  \
        hompack_##method##_solver *solver = hompack_##method##_create();                  \
        if (solver == NULL) {                                                             \
            break;                                                                        \
        }                                                                                 \
        (out)->code = hompack_##method##_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND,        \
                                                __VA_ARGS__, NULL, &p, NULL);             \
        if ((out)->code == HOMPACK_SUCCESS) {                                             \
            (out)->code = hompack_##method##_solve(solver, x0, NULL, (out)->x,            \
                                                   &(out)->result);                       \
        }                                                                                 \
        hompack_##method##_destroy(solver);                                               \
    } while (0)

static void run(const job *j, outcome *out)
{
    const double x0[MAX_N] = {0.0};
    problem p;

    memset(out, 0, sizeof *out);
    set_pattern(j->n, &p);
    switch (j->method) {
    case DF:
        SOLVE(df, out, j->n, band_f, band_fjac);
        break;
    case NF:
        SOLVE(nf, out, j->n, band_f, band_fjac);
        break;
    case QF:
        SOLVE(qf, out, j->n, band_f, band_fjac);
        break;
    case DS:
        SOLVE(ds, out, j->n, p.row_ptr, p.col_ind, j->linear_solver, band_f, band_fjacs);
        break;
    case NS:
        SOLVE(ns, out, j->n, p.row_ptr, p.col_ind, j->linear_solver, band_f, band_fjacs);
        break;
    default:
        SOLVE(qs, out, j->n, p.row_ptr, p.col_ind, j->linear_solver, band_f, band_fjacs);
        break;
    }
}

static int same(const outcome *a, const outcome *b)
{
    return a->code == b->code && a->result.nfev == b->result.nfev &&
           a->result.njev == b->result.njev && a->result.steps == b->result.steps &&
           memcmp(a->x, b->x, sizeof a->x) == 0;
}

/* ---- Error messages ---------------------------------------------------------------------- */

#define MESSAGES 100

/* Number of wrong messages about an invalid pattern, for rows of different lengths. */
static int count_wrong_messages(int first)
{
    int wrong = 0;
    hompack_ns_solver *solver = hompack_ns_create();

    for (int k = 0; k < MESSAGES && solver != NULL; k++) {
        int row = (first + k) % 2 == 0 ? 3 : 17;
        char expected_text[64];
        problem p;

        set_pattern(MAX_N, &p);
        p.col_ind[p.row_ptr[row]] = MAX_N;
        snprintf(expected_text, sizeof expected_text, "out of range in row %d.", row);
        hompack_ns_init_f(solver, HOMPACK_PROBLEM_ZERO_FIND, MAX_N, p.row_ptr, p.col_ind,
                          HOMPACK_LINEAR_DIRECT, band_f, NULL, NULL, &p, NULL);
        if (strstr(hompack_ns_message(solver), expected_text) == NULL ||
            strstr(hompack_ns_message(solver), "`hompack_ns_init_f`") == NULL) {
            wrong++;
        }
    }
    hompack_ns_destroy(solver);
    return wrong;
}

/* ---- Threads ----------------------------------------------------------------------------- */

#define MAX_JOBS (4 * METHODS)

static job jobs[MAX_JOBS];
static outcome expected[MAX_JOBS];
static int njobs = 0;

typedef struct worker {
    pthread_t thread;
    int first; /* job to start with */
    int differences;
    int wrong_messages;
} worker;

static void *work(void *argument)
{
    worker *w = argument;

    for (int repeat = 0; repeat < REPEATS; repeat++) {
        for (int k = 0; k < njobs; k++) {
            int i = (w->first + k) % njobs;
            outcome out;

            run(&jobs[i], &out);
            if (!same(&out, &expected[i])) {
                w->differences++;
            }
        }
        w->wrong_messages += count_wrong_messages(w->first);
    }
    return NULL;
}

int main(void)
{
    const int sizes[] = {7, MAX_N};
    worker workers[THREADS];
    int differences = 0;
    int wrong_messages = 0;

    for (int m = 0; m < METHODS; m++) {
        int last = m >= DS ? HOMPACK_LINEAR_ITERATIVE : HOMPACK_LINEAR_DIRECT;
        for (int solver = HOMPACK_LINEAR_DIRECT; solver <= last; solver++) {
            for (int k = 0; k < 2; k++) {
                jobs[njobs] = (job){.method = (method)m, .linear_solver = solver, .n = sizes[k]};
                run(&jobs[njobs], &expected[njobs]);
                if (expected[njobs].code != HOMPACK_SUCCESS) {
                    fprintf(stderr, "Method %d, size %d: %s\n", m, sizes[k],
                            hompack_status_string(expected[njobs].code));
                    return EXIT_FAILURE;
                }
                njobs++;
            }
        }
    }

    for (int t = 0; t < THREADS; t++) {
        workers[t].first = t * njobs / THREADS + t % 2;
        workers[t].differences = 0;
        workers[t].wrong_messages = 0;
        if (pthread_create(&workers[t].thread, NULL, work, &workers[t]) != 0) {
            fprintf(stderr, "Cannot create a thread.\n");
            return EXIT_FAILURE;
        }
    }
    for (int t = 0; t < THREADS; t++) {
        pthread_join(workers[t].thread, NULL);
        differences += workers[t].differences;
        wrong_messages += workers[t].wrong_messages;
    }
    if (differences > 0) {
        fprintf(stderr, "%d of %d results differ from those of a single thread.\n", differences,
                THREADS * REPEATS * njobs);
        return EXIT_FAILURE;
    }

    if (wrong_messages > 0) {
        fprintf(stderr, "%d of %d messages are wrong.\n", wrong_messages,
                THREADS * REPEATS * MESSAGES);
        return EXIT_FAILURE;
    }

    puts("All thread tests passed.");
    return EXIT_SUCCESS;
}
