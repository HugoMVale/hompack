#include <hompack/hompack.h>

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct callback_probe {
    double target;
    double scale;
    int f_calls;
    int jac_calls;
    int bad_index;
} callback_probe;

static void linear_f(const double *x, double *v, void *data)
{
    callback_probe *probe = data;

    probe->f_calls++;
    v[0] = x[0] - probe->target;
}

static void linear_jac(const double *x, double *v, int k, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->jac_calls++;
    if (k != 0) {
        probe->bad_index = 1;
    }
    v[0] = 1.0;
}

static void fixed_f(const double *x, double *v, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->f_calls++;
    v[0] = probe->target;
}

static void fixed_jac(const double *x, double *v, int k, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->jac_calls++;
    if (k != 0) {
        probe->bad_index = 1;
    }
    v[0] = 0.0;
}

static void curve_rho(const double *a, double lambda, const double *x,
                      double *v, void *data)
{
    callback_probe *probe = data;

    probe->f_calls++;
    v[0] = x[0] - a[0] - lambda * probe->scale * a[1];
}

static void curve_rhojac(const double *a, double lambda, const double *x,
                         double *v, int k, void *data)
{
    callback_probe *probe = data;
    (void)lambda;
    (void)x;

    probe->jac_calls++;
    if (k < 0 || k > 1) {
        probe->bad_index = 1;
    }
    if (k == 0) {
        v[0] = -probe->scale * a[1];
    } else {
        v[0] = 1.0;
    }
}

/* Sparse callbacks: set only nonzero elements and check that `v` is zero on entry. */
static void check_zero(const double *v, void *data)
{
    int *dirty_entries = data;

    for (int i = 0; i < 3; i++) {
        if (v[i] != 0.0) {
            (*dirty_entries)++;
        }
    }
}

static void sparse_f(const double *x, double *v, void *data)
{
    check_zero(v, data);
    for (int i = 0; i < 3; i++) {
        v[i] = x[i] - (i + 1);
    }
}

static void sparse_jac(const double *x, double *v, int k, void *data)
{
    (void)x;

    check_zero(v, data);
    v[k] = 1.0;
}

static void sparse_rho(const double *a, double lambda, const double *x,
                       double *v, void *data)
{
    (void)a;

    check_zero(v, data);
    for (int i = 0; i < 3; i++) {
        v[i] = x[i] - lambda * (i + 1);
    }
}

static void sparse_rhojac(const double *a, double lambda, const double *x,
                          double *v, int k, void *data)
{
    (void)a;
    (void)lambda;
    (void)x;

    check_zero(v, data);
    if (k == 0) {
        for (int i = 0; i < 3; i++) {
            v[i] = -(i + 1);
        }
    } else {
        v[k - 1] = 1.0;
    }
}

static void assert_status(int code, const hompack_nf_result *result,
                          const hompack_nf_solver *solver)
{
    hompack_nf_status status;

    assert(result->status.code == code);
    assert(result->status.message[0] != '\0');
    assert(hompack_nf_get_status(solver, &status) == code);
    assert(status.code == code);
    assert(strcmp(status.message, result->status.message) == 0);
}

static void test_zero_find_and_restart(hompack_nf_solver *solver)
{
    callback_probe probe = {
        .target = 3.0,
        .scale = 0.0,
        .f_calls = 0,
        .jac_calls = 0,
        .bad_index = 0
    };
    double initial[1] = {0.0};
    double solution[1] = {-1.0};
    hompack_nf_callbacks callbacks = {
        .f = linear_f,
        .fjac = linear_jac,
        .rho = NULL,
        .rhojac = NULL,
        .data = &probe
    };
    hompack_nf_config config;
    hompack_nf_result result;
    int code;
    int restart_count = 0;

    hompack_nf_config_defaults(&config);
    assert(config.max_steps > 0);
    config.max_steps = 1;

    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, &config) ==
           HOMPACK_NF_SUCCESS);

    code = hompack_nf_solve(
        solver, initial, 1, NULL, 0, solution, 1, &result);
    assert(code == HOMPACK_NF_ITER_LIMIT);
    assert_status(code, &result, solver);
    assert(result.nfe > 0);
    assert(result.arc_length > 0.0);

    while (code == HOMPACK_NF_ITER_LIMIT && restart_count < 100) {
        code = hompack_nf_restart(solver, solution, 1, &result);
        restart_count++;
    }

    assert(code == HOMPACK_NF_SUCCESS);
    assert_status(code, &result, solver);
    assert(fabs(solution[0] - probe.target) < 1.0e-8);
    assert(fabs(result.lambda - 1.0) < 1.0e-10);
    assert(probe.f_calls > 0);
    assert(probe.jac_calls > 0);
    assert(!probe.bad_index);
}

static void test_fixed_point_reinitialization(hompack_nf_solver *solver)
{
    callback_probe probe = {
        .target = 0.25,
        .scale = 0.0,
        .f_calls = 0,
        .jac_calls = 0,
        .bad_index = 0
    };
    double initial[1] = {0.0};
    double solution[1] = {0.0};
    hompack_nf_callbacks callbacks = {
        .f = fixed_f,
        .fjac = fixed_jac,
        .rho = NULL,
        .rhojac = NULL,
        .data = &probe
    };
    hompack_nf_result result;

    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_FIX_POINT, 1, 0, &callbacks, NULL) ==
           HOMPACK_NF_SUCCESS);
    assert(hompack_nf_solve(
               solver, initial, 1, NULL, 0, solution, 1, &result) ==
           HOMPACK_NF_SUCCESS);
    assert(fabs(solution[0] - probe.target) < 1.0e-8);
    assert(probe.f_calls > 0);
    assert(probe.jac_calls > 0);
    assert(!probe.bad_index);
}

static void test_curve_tracking_and_errors(hompack_nf_solver *solver)
{
    callback_probe probe = {
        .target = 0.0,
        .scale = 2.0,
        .f_calls = 0,
        .jac_calls = 0,
        .bad_index = 0
    };
    double parameters[2] = {1.0, 3.0};
    double initial[1] = {parameters[0]};
    double solution[1] = {-1.0};
    hompack_nf_callbacks callbacks = {
        .f = NULL,
        .fjac = NULL,
        .rho = curve_rho,
        .rhojac = curve_rhojac,
        .data = &probe
    };
    hompack_nf_result result;
    hompack_nf_status status;

    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_CURVE_TRACK, 1, 2, &callbacks, NULL) ==
           HOMPACK_NF_SUCCESS);
    assert(hompack_nf_solve(
               solver, initial, 1, parameters, 2, solution, 1, &result) ==
           HOMPACK_NF_SUCCESS);
    assert(fabs(solution[0] - (parameters[0] + probe.scale * parameters[1])) <
           1.0e-8);
    assert(probe.f_calls > 0);
    assert(probe.jac_calls > 0);
    assert(!probe.bad_index);

    assert(hompack_nf_solve(
               solver, initial, 0, parameters, 2, solution, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);
    assert(strstr(result.status.message, "x0") != NULL);
    assert(hompack_nf_get_status(solver, &status) ==
           HOMPACK_NF_INPUT_ERROR);

    assert(hompack_nf_restart(solver, solution, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);
}

static void test_sparse_callbacks(hompack_nf_solver *solver)
{
    int dirty_entries = 0;
    double zeros[3] = {0.0, 0.0, 0.0};
    double solution[3];
    hompack_nf_callbacks callbacks = {
        .f = sparse_f,
        .fjac = sparse_jac,
        .rho = sparse_rho,
        .rhojac = sparse_rhojac,
        .data = &dirty_entries
    };
    int code;

    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_ZERO_FIND, 3, 0, &callbacks, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
    code = hompack_nf_solve(solver, zeros, 3, NULL, 0, solution, 3, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
    for (int i = 0; i < 3; i++) {
        assert(fabs(solution[i] - (i + 1)) < 1.0e-8);
    }

    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_CURVE_TRACK, 3, 3, &callbacks, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
    code = hompack_nf_solve(solver, zeros, 3, zeros, 3, solution, 3, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
    for (int i = 0; i < 3; i++) {
        assert(fabs(solution[i] - (i + 1)) < 1.0e-8);
    }

    assert(dirty_entries == 0);
}

int main(void)
{
    hompack_nf_solver *solver = hompack_nf_create();
    hompack_nf_callbacks missing_callbacks = {0};
    hompack_nf_status status;

    assert(solver != NULL);
    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &missing_callbacks,
               NULL) == HOMPACK_NF_INPUT_ERROR);
    assert(hompack_nf_get_status(solver, &status) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(status.message[0] != '\0');

    test_zero_find_and_restart(solver);
    test_fixed_point_reinitialization(solver);
    test_curve_tracking_and_errors(solver);
    test_sparse_callbacks(solver);

    hompack_nf_destroy(solver);
    hompack_nf_destroy(NULL);
    hompack_nf_config_defaults(NULL);

    puts("All nf C API tests passed.");
    return 0;
}
