#ifndef CHOPTUIK_GRID_1D_H
#define CHOPTUIK_GRID_1D_H

#include "libfd.h"

extern char *stencil;

fd_status rhsEq(double **data, int np, double **fields, double *grid,
                double *a_data, double *alfa, double dim);
fd_status RK4_fields(int np, double dt, double *grid, double **fields,
                     double *a_data, double *alfa, double dim);

#endif
