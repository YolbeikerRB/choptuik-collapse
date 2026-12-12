#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "choptuik/Families.h"

static double derivative_error(char family, int intervals) {
    size_t n = (size_t)intervals + 1;
    double dx = 50.0 / intervals;
    double *grid = malloc(n * sizeof(*grid));
    double *profile = malloc(n * sizeof(*profile));
    double *phi = malloc(n * sizeof(*phi));
    if (!grid || !profile || !phi) {
        fprintf(stderr, "Allocation failed\n");
        exit(EXIT_FAILURE);
    }
    for (size_t i = 0; i < n; ++i) grid[i] = i * dx;
    fd_status status = initialize_family(family, 1.0, grid, n, dx, profile, phi);
    if (status != FD_SUCCESS || phi[0] != 0.0) {
        fprintf(stderr, "Family initialization failed: %s\n", fd_status_string(status));
        exit(EXIT_FAILURE);
    }
    double error = 0.0;
    for (size_t i = 1; i < n; ++i) {
        double r = grid[i];
        double expected;
        if (family == 'A') {
            double offset = r - 20.0;
            expected = r * r * exp(-offset * offset / 9.0)
                     * (3.0 - 2.0 * r * offset / 9.0);
        } else {
            double t = tanh((r * r - 400.0) / 9.0);
            expected = -r / 9.0 * (1.0 - t * t);
        }
        error = fmax(error, fabs(phi[i] - expected));
    }
    free(grid);
    free(profile);
    free(phi);
    return error;
}

int main(void) {
    for (char family = 'A'; family <= 'B'; ++family) {
        double e1 = derivative_error(family, 1000);
        double e2 = derivative_error(family, 2000);
        double e3 = derivative_error(family, 4000);
        printf("Family %c derivative max errors: %.6e %.6e %.6e\n",
               family, e1, e2, e3);
        if (!(e1 > 10.0 * e2 && e2 > 10.0 * e3)) {
            fprintf(stderr, "Family %c derivative did not converge at fourth order\n", family);
            return EXIT_FAILURE;
        }
    }
    double grid[5] = {0, 1, 2, 3, 4}, profile[5], phi[5];
    if (initialize_family('X', 1.0, grid, 5, 1.0, profile, phi) != FD_INVALID_ARGUMENT ||
        initialize_family('A', 1.0, grid, 4, 1.0, profile, phi) != FD_GRID_TOO_SMALL) {
        fprintf(stderr, "Invalid family or grid was not rejected\n");
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
