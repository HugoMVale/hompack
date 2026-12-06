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
    int fail_f_at;   /* number of the f or rho call that fails; 0 means never */
    int fail_jac_at; /* number of the fjac or rhojac call that fails; 0 means never */
} callback_probe;

static int linear_f(const double *x, double *v, void *data)
{
    callback_probe *probe = data;

    probe->f_calls++;
    v[0] = x[0] - probe->target;
    if (probe->fail_f_at != 0 && probe->f_calls == probe->fail_f_at) {
        return 1;
    }
    return 0;
}

static int linear_jac(const double *x, double *v, int k, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->jac_calls++;
    if (k != 0) {
        probe->bad_index = 1;
    }
    v[0] = 1.0;
    if (probe->fail_jac_at != 0 && probe->jac_calls == probe->fail_jac_at) {
        return 1;
    }
    return 0;
}

static int fixed_f(const double *x, double *v, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->f_calls++;
    v[0] = probe->target;
    return 0;
}

static int fixed_jac(const double *x, double *v, int k, void *data)
{
    callback_probe *probe = data;
    (void)x;

    probe->jac_calls++;
    if (k != 0) {
        probe->bad_index = 1;
    }
    v[0] = 0.0;
    return 0;
}

static int curve_rho(const double *a, double lambda, const double *x,
                      double *v, void *data)
{
    callback_probe *probe = data;

    probe->f_calls++;
    v[0] = x[0] - a[0] - lambda * probe->scale * a[1];
    if (probe->fail_f_at != 0 && probe->f_calls == probe->fail_f_at) {
        return 1;
    }
    return 0;
}

static int curve_rhojac(const double *a, double lambda, const double *x,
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
    if (probe->fail_jac_at != 0 && probe->jac_calls == probe->fail_jac_at) {
        return 1;
    }
    return 0;
}

static void assert_status(int code, const hompack_nf_result *result,
                          const hompack_nf_solver *solver)
{
    hompack_nf_status status;

    assert(result->status.code == code);
    assert(result->status.message[0] != '\0');
    assert(hompack_nf_get_status(solver, &status) == HOMPACK_NF_SUCCESS);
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

static void test_finite_difference_jacobian(hompack_nf_solver *solver)
{
    /* A null Jacobian callback selects forward finite differences. */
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
        .fjac = NULL,
        .rho = NULL,
        .rhojac = NULL,
        .data = &probe
    };
    hompack_nf_result result;

    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, NULL) ==
           HOMPACK_NF_SUCCESS);
    assert(hompack_nf_solve(
               solver, initial, 1, NULL, 0, solution, 1, &result) ==
           HOMPACK_NF_SUCCESS);
    assert(fabs(solution[0] - probe.target) < 1.0e-7);
    assert(fabs(result.lambda - 1.0) < 1.0e-10);
    assert(probe.f_calls > 0);
    assert(probe.jac_calls == 0);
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
    assert(hompack_nf_get_status(solver, &status) == HOMPACK_NF_SUCCESS);
    assert(status.code == HOMPACK_NF_INPUT_ERROR);

    assert(hompack_nf_restart(solver, solution, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);
}

static void test_null_and_failed_init(hompack_nf_solver *solver)
{
    hompack_nf_result result;
    hompack_nf_status status;
    hompack_nf_callbacks callbacks = {0};
    callback_probe probe = {.target = 3.0};
    double x[1] = {0.0};

    /* A null handle is reported through the result, which must not stay untouched. */
    result.status.code = HOMPACK_NF_NONE;
    assert(hompack_nf_solve(NULL, x, 1, NULL, 0, x, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);
    result.status.code = HOMPACK_NF_NONE;
    assert(hompack_nf_restart(NULL, x, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);

    /* A failed initialize leaves the solver uninitialized, also when the failure
       is detected before the Fortran layer is reached (null callbacks). */
    callbacks.f = linear_f;
    callbacks.fjac = linear_jac;
    callbacks.data = &probe;
    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, NULL) ==
           HOMPACK_NF_SUCCESS);
    assert(hompack_nf_initialize(
               solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, NULL, NULL) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(hompack_nf_solve(solver, x, 1, NULL, 0, x, 1, &result) ==
           HOMPACK_NF_INPUT_ERROR);
    assert(strstr(result.status.message, "not been initialized") != NULL);
    assert(hompack_nf_get_status(solver, &status) == HOMPACK_NF_SUCCESS);
}

static void test_logging(hompack_nf_solver *solver)
{
    const char *filename = "test_nf_capi_trace.txt";
    callback_probe probe = {.target = 2.0};
    hompack_nf_callbacks callbacks = {
        .f = linear_f,
        .fjac = linear_jac,
        .data = &probe
    };
    hompack_nf_config config;
    double x0[1] = {0.0};
    double solution[1];
    char text[256];
    int lun = 6; /* the input value must be ignored */
    int ierr = -1;
    int code;
    int found = 0;
    FILE *file;

    hompack_open_file("no_such_directory/trace.txt", &lun, &ierr);
    assert(ierr != 0);
    assert(lun == 0);

    lun = 6;
    hompack_open_file(filename, &lun, &ierr);
    assert(ierr == 0);
    assert(lun != 0 && lun != 6);

    hompack_nf_config_defaults(&config);
    config.lunit = lun;
    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, &config);
    assert(code == HOMPACK_NF_SUCCESS);
    code = hompack_nf_solve(solver, x0, 1, NULL, 0, solution, 1, NULL);
    assert(code == HOMPACK_NF_SUCCESS);

    hompack_close_file(&lun, &ierr);
    assert(ierr == 0);

    file = fopen(filename, "r");
    assert(file != NULL);
    while (fgets(text, sizeof text, file) != NULL) {
        if (strstr(text, "STEP") != NULL) {
            found = 1;
        }
    }
    fclose(file);
    remove(filename);
    assert(found);

    /* A second solve requires a new initialization. */
    code = hompack_nf_solve(solver, x0, 1, NULL, 0, solution, 1, NULL);
    assert(code == HOMPACK_NF_INPUT_ERROR);

    /* Solving after the unit has been closed must not terminate the process. */
    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, &config);
    assert(code == HOMPACK_NF_SUCCESS);
    code = hompack_nf_solve(solver, x0, 1, NULL, 0, solution, 1, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
}

static void test_callback_errors(hompack_nf_solver *solver)
{
    /* kind: 0 = f, 1 = fjac, 2 = rho, 3 = rhojac */
    for (int kind = 0; kind < 4; kind++) {
        for (int fail_at = 1; fail_at <= 3; fail_at += 2) {
            callback_probe probe = {.target = 2.0, .scale = 1.0};
            hompack_nf_callbacks callbacks = {.data = &probe};
            hompack_nf_result result;
            double a[2] = {0.0, 1.0};
            double x0[1] = {0.0};
            double solution[1] = {-1.0};
            int curve = kind >= 2;
            int problem = curve ? HOMPACK_PROBLEM_CURVE_TRACK
                                : HOMPACK_PROBLEM_ZERO_FIND;
            int code;

            if (curve) {
                callbacks.rho = curve_rho;
                callbacks.rhojac = curve_rhojac;
            } else {
                callbacks.f = linear_f;
                callbacks.fjac = linear_jac;
            }
            if (kind % 2 == 0) {
                probe.fail_f_at = fail_at;
            } else {
                probe.fail_jac_at = fail_at;
            }

            code = hompack_nf_initialize(
                solver, problem, 1, curve ? 2 : 0, &callbacks, NULL);
            assert(code == HOMPACK_NF_SUCCESS);
            code = hompack_nf_solve(
                solver, x0, 1, curve ? a : NULL, curve ? 2 : 0, solution, 1,
                &result);
            assert_status(code, &result, solver);
            assert(code == HOMPACK_NF_CALLBACK_ERROR);
            assert(result.status.code == HOMPACK_NF_CALLBACK_ERROR);

            /* No callback is called after the one that failed. */
            if (kind % 2 == 0) {
                assert(probe.f_calls == fail_at);
            } else {
                assert(probe.jac_calls == fail_at);
            }

            /* The solve cannot be resumed. */
            code = hompack_nf_restart(solver, solution, 1, &result);
            assert(code == HOMPACK_NF_INPUT_ERROR);
        }
    }
}

static void test_non_finite_inputs(hompack_nf_solver *solver)
{
    callback_probe probe = {.target = 2.0};
    hompack_nf_callbacks callbacks = {
        .f = linear_f,
        .fjac = linear_jac,
        .data = &probe
    };
    hompack_nf_config config;
    double x0[1] = {NAN};
    double solution[1] = {-1.0};
    hompack_nf_result result;
    int code;

    hompack_nf_config_defaults(&config);
    config.ansre = NAN;
    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, &config);
    assert(code == HOMPACK_NF_INPUT_ERROR);

    code = hompack_nf_initialize(
        solver, HOMPACK_PROBLEM_ZERO_FIND, 1, 0, &callbacks, NULL);
    assert(code == HOMPACK_NF_SUCCESS);
    code = hompack_nf_solve(solver, x0, 1, NULL, 0, solution, 1, &result);
    assert(code == HOMPACK_NF_INPUT_ERROR);
    assert(result.status.code == HOMPACK_NF_INPUT_ERROR);
    assert(strstr(result.status.message, "finite") != NULL);
    assert(solution[0] == -1.0);
    assert(probe.f_calls == 0);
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
    assert(hompack_nf_get_status(solver, &status) == HOMPACK_NF_SUCCESS);
    assert(status.code == HOMPACK_NF_INPUT_ERROR);
    assert(status.message[0] != '\0');

    test_null_and_failed_init(solver);
    test_zero_find_and_restart(solver);
    test_finite_difference_jacobian(solver);
    test_fixed_point_reinitialization(solver);
    test_curve_tracking_and_errors(solver);
    test_logging(solver);
    test_non_finite_inputs(solver);
    test_callback_errors(solver);

    hompack_nf_destroy(solver);
    hompack_nf_destroy(NULL);
    hompack_nf_config_defaults(NULL);

    puts("All nf C API tests passed.");
    return 0;
}
