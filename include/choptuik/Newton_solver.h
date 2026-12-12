#ifndef CHOPTUIK_NEWTON_SOLVER_H
#define CHOPTUIK_NEWTON_SOLVER_H

void solve_for_metric(int nx, double *grid, double **fields, double *ze_v,
                      double *al_v, double acop);

#endif
