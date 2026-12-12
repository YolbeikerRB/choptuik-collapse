#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "choptuik/common.h"
#include "choptuik/grid_1d.h"

fd_status rhsEq(double **data, int np, double **fields, double *grid,
                double *a_data, double *alfa, double dim) {
    double dx = grid[1] - grid[0];
    double *fi_rhs = make_1Darray(np + 1);
    double *pi_rhs = make_1Darray(np + 1);
    double *rhs_fi = make_1Darray(np + 1);
    double *rhs_pi = make_1Darray(np + 1);
    double *grid_n = make_1Darray(np + 1);
    double *dgrid_n = make_1Darray(np + 1);

    for (int i = 0; i <= np; ++i) {
        fi_rhs[i] = alfa[i] / a_data[i] * fields[1][i];
        pi_rhs[i] = pow(grid[i], dim) * alfa[i] / a_data[i] * fields[0][i];
        grid_n[i] = pow(grid[i], dim + 1);
    }
    fd_status status = fd_first_derivative(rhs_fi, fi_rhs, (size_t)np + 1, dx, FD_ORDER_2);
    if (status != FD_SUCCESS) goto cleanup;
    status = fd_first_derivative(rhs_pi, pi_rhs, (size_t)np + 1, dx, FD_ORDER_2);
    if (status != FD_SUCCESS) goto cleanup;
    status = fd_first_derivative(dgrid_n, grid_n, (size_t)np + 1, dx, FD_ORDER_2);
    if (status != FD_SUCCESS) goto cleanup;

    for (int i = 1; i < np; ++i) {
        data[0][i] = rhs_fi[i];
        data[1][i] = (dim + 1) * rhs_pi[i] / dgrid_n[i];
    }
    data[0][0] = 0.0;
    data[1][0] = 0.0;
    set_no_incoming_outer_rhs(data, np, grid, fields, a_data, alfa, dim);

cleanup:
    free(fi_rhs);
    free(pi_rhs);
    free(rhs_fi);
    free(rhs_pi);
    free(grid_n);
    free(dgrid_n);
    return status;
}

fd_status RK4_fields(int np, double dt, double *grid, double **fields,
                     double *a_data, double *alfa, double dim) {
    double **sum = make_2Darray(2, np + 1);
    double **k1 = make_2Darray(2, np + 1);
    double **k2 = make_2Darray(2, np + 1);
    double **k3 = make_2Darray(2, np + 1);
    double **k4 = make_2Darray(2, np + 1);
    double *partial_a_data = make_1Darray(np + 1);
    double *partial_alfa = make_1Darray(np + 1);

    for (int i = 0; i <= np; ++i) {
        partial_a_data[i] = a_data[i];
        partial_alfa[i] = alfa[i];
    }

    project_no_incoming_outer(fields, np);
    fd_status status = rhsEq(k1, np, fields, grid, a_data, alfa, dim);
    if (status != FD_SUCCESS) goto cleanup;
    sum2d(sum, np, fields, k1, dt * 0.5);
    set_regular_origin(sum);
    project_no_incoming_outer(sum, np);
    if (strcmp(stencil, "RK4") == 0) RK4_metric(partial_a_data, partial_alfa, np, grid, sum, dim);
    else if (strcmp(stencil, "New") == 0) solve_for_metric(np, grid, sum, partial_a_data, partial_alfa, dim);
    rescale(np, partial_alfa, partial_alfa[np] * partial_a_data[np]);

    status = rhsEq(k2, np, sum, grid, partial_a_data, partial_alfa, dim);
    if (status != FD_SUCCESS) goto cleanup;
    sum2d(sum, np, fields, k2, dt * 0.5);
    set_regular_origin(sum);
    project_no_incoming_outer(sum, np);
    if (strcmp(stencil, "RK4") == 0) RK4_metric(partial_a_data, partial_alfa, np, grid, sum, dim);
    else if (strcmp(stencil, "New") == 0) solve_for_metric(np, grid, sum, partial_a_data, partial_alfa, dim);
    rescale(np, partial_alfa, partial_alfa[np] * partial_a_data[np]);

    status = rhsEq(k3, np, sum, grid, partial_a_data, partial_alfa, dim);
    if (status != FD_SUCCESS) goto cleanup;
    sum2d(sum, np, fields, k3, dt);
    set_regular_origin(sum);
    project_no_incoming_outer(sum, np);
    if (strcmp(stencil, "RK4") == 0) RK4_metric(partial_a_data, partial_alfa, np, grid, sum, dim);
    else if (strcmp(stencil, "New") == 0) solve_for_metric(np, grid, sum, partial_a_data, partial_alfa, dim);
    rescale(np, partial_alfa, partial_alfa[np] * partial_a_data[np]);

    status = rhsEq(k4, np, sum, grid, partial_a_data, partial_alfa, dim);
    if (status != FD_SUCCESS) goto cleanup;
    for (int i = 1; i <= np; ++i) {
        fields[0][i] += dt * (k1[0][i] + 2 * k2[0][i] + 2 * k3[0][i] + k4[0][i]) / 6.0;
        fields[1][i] += dt * (k1[1][i] + 2 * k2[1][i] + 2 * k3[1][i] + k4[1][i]) / 6.0;
    }
    set_regular_origin(fields);
    project_no_incoming_outer(fields, np);

cleanup:
    free_2Darray(k1);
    free_2Darray(k2);
    free_2Darray(k3);
    free_2Darray(k4);
    free_2Darray(sum);
    free(partial_a_data);
    free(partial_alfa);
    return status;
}
