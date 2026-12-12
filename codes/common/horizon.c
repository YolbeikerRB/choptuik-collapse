#include <math.h>
#include <stdlib.h>
#include "choptuik/common.h"

void mass_function(double *mass, int np, double *a_data) {
    for (int i = 0; i <= np; ++i) mass[i] = 1.0 - pow(1.0 / a_data[i], 2);
}

void detect_EH(int np, double *grid, double *a_data, double *max_z, double *pos_eh) {
    double *z_func = make_1Darray(np + 1);
    mass_function(z_func, np, a_data);
    int location = maxValue(np, z_func);
    double new_max = z_func[location];
    double new_pos = grid[location];
    if (new_max < 1.0 && *max_z <= new_max) {
        *max_z = new_max;
        *pos_eh = new_pos;
    }
    free(z_func);
}
