#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "choptuik/grid_1d.h"

char *stencil = "RK4";

int main(void) {
    enum { NP = 6, N = NP + 1 };
    double grid[N], a[N], alpha[N], fi[N], pi[N], fi_rhs[N], pi_rhs[N];
    double *fields[] = {fi, pi};
    double *rhs[] = {fi_rhs, pi_rhs};
    for (int i = 0; i < N; ++i) {
        grid[i] = i == 0 ? 1e-20 : (double)i;
        a[i] = alpha[i] = 1.0;
        fi[i] = grid[i];
        pi[i] = grid[i] * grid[i];
    }

    fd_status status = rhsEq(rhs, NP, fields, grid, a, alpha, 2.0);
    if (status != FD_SUCCESS) {
        fprintf(stderr, "rhsEq: %s\n", fd_status_string(status));
        return EXIT_FAILURE;
    }
    for (int i = 1; i < NP; ++i) {
        if (fabs(fi_rhs[i] - 2.0 * grid[i]) > 1e-12 ||
            fabs(pi_rhs[i] - 3.0) > 1e-12) {
            fprintf(stderr, "Unexpected RHS at grid point %d\n", i);
            return EXIT_FAILURE;
        }
    }

    grid[1] = grid[0];
    status = RK4_fields(NP, 0.1, grid, fields, a, alpha, 2.0);
    if (status != FD_INVALID_ARGUMENT) {
        fprintf(stderr, "Expected invalid-grid error, got: %s\n", fd_status_string(status));
        return EXIT_FAILURE;
    }
    puts("1-grid finite-difference integration passed.");
    return EXIT_SUCCESS;
}
