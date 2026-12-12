#ifndef CHOPTUIK_BOUNDARY_CONDITIONS_H
#define CHOPTUIK_BOUNDARY_CONDITIONS_H

void set_regular_origin(double **fields);
void project_no_incoming_outer(double **fields, int np);
void set_no_incoming_outer_rhs(double **rhs, int np, double *grid,
                               double **fields, double *a_data,
                               double *alfa, double dim);

#endif
