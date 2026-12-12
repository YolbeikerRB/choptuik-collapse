#include <math.h>
#include "choptuik/common.h"

void solve_for_metric(int nx, double *grid, double **fields, double *ze_v,
                      double *al_v, double acop) {
    double err = 0.0;
    const double err_tolerance = 1e-12;
    const double dr = grid[1] - grid[0];
    int order = 0;

    do {
        err = 0.0;
        for (int i = 0; i < nx; ++i) {
            double r = dr * (2 * i + 1) / 2;
            double p = (fields[1][i + 1] + fields[1][i]) / 2;
            double q = (fields[0][i + 1] + fields[0][i]) / 2;
            double al = (al_v[i + 1] + al_v[i]) / 2;
            double ze = (ze_v[i + 1] + ze_v[i]) / 2;
            double r_der_al = (al_v[i + 1] - al_v[i]) / dr;
            double r_der_ze = (ze_v[i + 1] - ze_v[i]) / dr;
            double matter_term = 4.0 * M_PI / acop * r * (q * q + p * p);
            double curvature_term = (acop - 1.0) * (ze * ze - 1.0) / (2.0 * r);
            double alpha_coefficient = matter_term + curvature_term;
            double ze_coefficient = matter_term - curvature_term;
            double res_al = r_der_al - alpha_coefficient * al;
            double jac_al = 1.0 / dr - alpha_coefficient * 0.5;
            double res_ze = r_der_ze - ze_coefficient * ze;
            double jac_ze = 1.0 / dr - ze_coefficient * 0.5
                          + (acop - 1.0) * ze * ze / (2.0 * r);
            al_v[i + 1] -= res_al / jac_al;
            ze_v[i + 1] -= res_ze / jac_ze;
            err += fabs(res_al) + fabs(res_ze);
        }
        al_v[0] = 1.0;
        ze_v[0] = 1.0;
        err /= nx;
        ++order;
    } while (err > err_tolerance && order < 20);
}
