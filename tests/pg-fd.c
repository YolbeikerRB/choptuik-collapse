#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "choptuik/common.h"
#include "choptuik/pg.h"

int main(void) {
    enum { NP = 10, N = NP + 1 };
    double grid[N], mu[N], zeta[N], alpha[N];
    double **y = make_2Darray(PG_ROWS, N);
    double expected[2][N];
    for (int i = 0; i < N; ++i) {
        grid[i] = i == 0 ? 1e-20 : 0.1 * i;
        mu[i] = zeta[i] = 0.0;
        alpha[i] = 1.0;
        y[PG_FI][i] = i == 0 || i == NP ? 0.0 : 0.0001 * (i % 2 ? i : -i);
        y[PG_PI][i] = i == NP ? 0.0 : 0.001 + 0.0001 * (i % 2 ? i : -i);
    }

    for (int row = PG_FI; row <= PG_PI; ++row) {
        const double parity = row == PG_FI ? -1.0 : 1.0;
        for (int i = 0; i < N; ++i) expected[row][i] = y[row][i];
        for (int i = 0; i <= NP - 2; ++i) {
            double vm2 = i >= 2 ? y[row][i - 2] : parity * y[row][2 - i];
            double vm1 = i >= 1 ? y[row][i - 1] : parity * y[row][1];
            expected[row][i] -= 0.1 / 16.0
                * (y[row][i + 2] - 4.0 * y[row][i + 1] + 6.0 * y[row][i]
                   - 4.0 * vm1 + vm2);
        }
    }
    expected[PG_FI][0] = 0.0;

    PGWorkspace *workspace = pg_workspace_create(NP);
    fd_status status = pg_step(workspace, NP, 0.0, grid, 2.0, y, mu, zeta, alpha);
    if (status != FD_SUCCESS) {
        fprintf(stderr, "PG step: %s\n", fd_status_string(status));
        pg_workspace_free(workspace);
        free_2Darray(y);
        return EXIT_FAILURE;
    }
    for (int row = PG_FI; row <= PG_PI; ++row) {
        for (int i = 0; i < N; ++i) {
            if (fabs(y[row][i] - expected[row][i]) > 1e-15) {
                fprintf(stderr, "Unexpected PG filter value at row %d, point %d\n", row, i);
                pg_workspace_free(workspace);
                free_2Darray(y);
                return EXIT_FAILURE;
            }
        }
    }
    grid[1] = grid[0];
    status = pg_step(workspace, NP, 0.1, grid, 2.0, y, mu, zeta, alpha);
    pg_workspace_free(workspace);
    free_2Darray(y);
    if (status != FD_INVALID_ARGUMENT) {
        fprintf(stderr, "Expected PG invalid-grid error, got: %s\n",
                fd_status_string(status));
        return EXIT_FAILURE;
    }
    puts("PG finite-difference and origin filter integration passed.");
    return EXIT_SUCCESS;
}
