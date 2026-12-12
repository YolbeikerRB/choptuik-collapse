#include "choptuik/Boundary_Conditions.h"

void set_regular_origin(double **fields) {
    fields[0][0] = 0.0;
    fields[1][0] = (-0.25 * fields[1][4] + (4.0 / 3.0) * fields[1][3]
                    - 3.0 * fields[1][2] + 4.0 * fields[1][1]) * (12.0 / 25.0);
}

static double backward_derivative_6_outgoing(double **fields, int np,
                         double dx) {
    return (49.0 / 20.0 * (fields[1][np] - fields[0][np])
        - 6.0 * (fields[1][np - 1] - fields[0][np - 1])
        + 15.0 / 2.0 * (fields[1][np - 2] - fields[0][np - 2])
        - 20.0 / 3.0 * (fields[1][np - 3] - fields[0][np - 3])
        + 15.0 / 4.0 * (fields[1][np - 4] - fields[0][np - 4])
        - 6.0 / 5.0 * (fields[1][np - 5] - fields[0][np - 5])
        + 1.0 / 6.0 * (fields[1][np - 6] - fields[0][np - 6])) / dx;
}

static double backward_derivative_2(double current, double previous,
                                    double before_previous, double dx) {
    return (3.0 * current - 4.0 * previous + before_previous) / (2.0 * dx);
}

void project_no_incoming_outer(double **fields, int np) {
    const double outgoing = fields[1][np] - fields[0][np];
    fields[0][np] = -0.5 * outgoing;
    fields[1][np] = 0.5 * outgoing;
}

void set_no_incoming_outer_rhs(double **rhs, int np, double *grid,
                               double **fields, double *a_data,
                               double *alfa, double dim) {
    const double dx = grid[1] - grid[0];
    const double radius = grid[np];
    const double speed = alfa[np] / a_data[np];
    const double speed_previous = alfa[np - 1] / a_data[np - 1];
    const double speed_before_previous = alfa[np - 2] / a_data[np - 2];
    const double speed_derivative = backward_derivative_2(
        speed, speed_previous, speed_before_previous, dx);

    const double incoming = fields[1][np] + fields[0][np];
    const double outgoing_value = fields[1][np] - fields[0][np];
    const double outgoing_derivative = backward_derivative_6_outgoing(fields, np, dx);
    const double geometric_coupling = dim * speed / (2.0 * radius);
    const double outgoing_rhs = -speed * outgoing_derivative
        + geometric_coupling * incoming
        - (speed_derivative + geometric_coupling) * outgoing_value;

    rhs[0][np] = -0.5 * outgoing_rhs;
    rhs[1][np] = 0.5 * outgoing_rhs;
}
