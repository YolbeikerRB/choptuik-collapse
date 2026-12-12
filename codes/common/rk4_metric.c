#include <math.h>
#include "choptuik/common.h"

double adata_equ(double r, double fi, double pi, double a_data, double dim) {
    return (4.0 / dim * M_PI * r * (pi * pi + fi * fi)
            - (dim - 1) * (a_data * a_data - 1) / (2 * r)) * a_data;
}

double alfa_equ(double r, double fi, double pi, double a_data,
                double alfa, double dim) {
    return (4.0 / dim * M_PI * r * (pi * pi + fi * fi)
            + (dim - 1) * (a_data * a_data - 1) / (2 * r)) * alfa;
}

void rescale(double np, double *vec, double value) {
    for (int i = 0; i <= np; ++i) vec[i] /= value;
}

void RK4_metric(double *a_data, double *alfa, int np, double *grid,
                double **fields, double acop) {
    double h = grid[1] - grid[0];
    double *fi = fields[0];
    double *pi = fields[1];
    a_data[0] = 1.0;
    alfa[0] = 1.0;

    for (int i = 0; i < np; ++i) {
        double r_p = 0.5 * (grid[i] + grid[i + 1]);
        double fi_p = 0.5 * (fi[i] + fi[i + 1]);
        double pi_p = 0.5 * (pi[i] + pi[i + 1]);
        double k1_a = h * adata_equ(grid[i], fi[i], pi[i], a_data[i], acop);
        double k2_a = h * adata_equ(r_p, fi_p, pi_p, a_data[i] + 0.5 * k1_a, acop);
        double k3_a = h * adata_equ(r_p, fi_p, pi_p, a_data[i] + 0.5 * k2_a, acop);
        double k4_a = h * adata_equ(grid[i + 1], fi[i + 1], pi[i + 1], a_data[i] + k3_a, acop);
        a_data[i + 1] = a_data[i] + (k1_a + 2.0 * k2_a + 2.0 * k3_a + k4_a) / 6.0;

        double k1_al = h * alfa_equ(grid[i], fi[i], pi[i], a_data[i], alfa[i], acop);
        double k2_al = h * alfa_equ(r_p, fi_p, pi_p, a_data[i] + 0.5 * k1_a, alfa[i] + 0.5 * k1_al, acop);
        double k3_al = h * alfa_equ(r_p, fi_p, pi_p, a_data[i] + 0.5 * k2_a, alfa[i] + 0.5 * k2_al, acop);
        double k4_al = h * alfa_equ(grid[i + 1], fi[i + 1], pi[i + 1], a_data[i] + k3_a, alfa[i] + k3_al, acop);
        alfa[i + 1] = alfa[i] + (k1_al + 2.0 * k2_al + 2.0 * k3_al + k4_al) / 6.0;
    }
}
