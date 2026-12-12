#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "choptuik/common.h"
#include "choptuik/fmr.h"
#include "../codes/fmr/fmr_internal.h"

static int test_refined_subcycling(void) {
    FMRLevel levels[2] = {{0}};
    for (int level = 0; level < 2; ++level) {
        FMRLevel *current = &levels[level];
        const int slots = level == 0 ? 2 : 3;
        current->np = level == 0 ? 20 : 10;
        current->boundary_index = 4;
        current->dt = 0.01;
        current->grid = make_1Darray(current->np + 1);
        current->fields = make_3Darray(slots, 2, current->np + 1);
        current->a_data = make_2Darray(slots, current->np + 1);
        current->alfa = make_2Darray(slots, current->np + 1);
        for (int i = 0; i <= current->np; ++i) {
            current->grid[i] = 1e-20 + i * (level == 0 ? 0.2 : 0.1);
            for (int slot = 0; slot < slots; ++slot) {
                current->fields[slot][1][i] = slot == 0 || level == 0 ? 1e-5 : 0.0;
                current->alfa[slot][i] = 1.0;
            }
        }
    }

    fd_status status = advance_refined_level(levels, 1, 2, 0, 1, 0.0, 1.0, 2.0);
    int passed = status == FD_SUCCESS && fabs(levels[1].fields[2][1][5]) > 1e-6;
    levels[1].grid[1] = levels[1].grid[0];
    status = advance_refined_level(levels, 1, 2, 0, 1, 0.0, 1.0, 2.0);
    passed = passed && status == FD_INVALID_ARGUMENT;

    for (int level = 0; level < 2; ++level) {
        free(levels[level].grid);
        free_3Darray(levels[level].fields, level == 0 ? 2 : 3, 2);
        free_2Darray(levels[level].a_data);
        free_2Darray(levels[level].alfa);
    }
    return passed;
}

int main(void) {
    enum { NP = 6, N = NP + 1 };
    double grid[N], a[N], alpha[N], fi[N], pi[N], fi_rhs[N], pi_rhs[N];
    double next_fi[N], next_pi[N];
    double *fields[] = {fi, pi}, *next[] = {next_fi, next_pi};
    double **slots[] = {fields, next};
    double *rhs[] = {fi_rhs, pi_rhs};
    for (int i = 0; i < N; ++i) {
        grid[i] = i == 0 ? 1e-20 : (double)i;
        a[i] = alpha[i] = 1.0;
        fi[i] = grid[i];
        pi[i] = grid[i] * grid[i];
    }

    fd_status status = rhsEq(rhs, NP, fields, grid, a, alpha, 2.0, 0);
    if (status != FD_SUCCESS) {
        fprintf(stderr, "FMR rhsEq: %s\n", fd_status_string(status));
        return EXIT_FAILURE;
    }
    for (int i = 1; i < NP; ++i) {
        if (fabs(fi_rhs[i] - 2.0 * grid[i]) > 1e-12 ||
            fabs(pi_rhs[i] - 3.0) > 1e-12) {
            fprintf(stderr, "Unexpected FMR RHS at grid point %d\n", i);
            return EXIT_FAILURE;
        }
    }

    grid[1] = grid[0];
    status = RK4_fields(NP, 0.1, grid, slots, 2.0, 0, 0, -1,
                        NULL, NULL, 1.0, 1.0, 0.0, 1.0);
    if (status != FD_INVALID_ARGUMENT) {
        fprintf(stderr, "Expected FMR invalid-grid error, got: %s\n",
                fd_status_string(status));
        return EXIT_FAILURE;
    }
    if (!test_refined_subcycling()) {
        fprintf(stderr, "FMR refined subcycling or error propagation failed\n");
        return EXIT_FAILURE;
    }
    puts("FMR finite-difference integration passed.");
    return EXIT_SUCCESS;
}
