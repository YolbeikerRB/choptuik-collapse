#ifndef CHOPTUIK_RK4_METRIC_H
#define CHOPTUIK_RK4_METRIC_H

double adata_equ(double r, double fi, double pi, double a_data, double dim);
double alfa_equ(double r, double fi, double pi, double a_data,
                double alfa, double dim);
void rescale(double np, double *vec, double value);
void RK4_metric(double *a_data, double *alfa, int np, double *grid,
                double **fields, double acop);

#endif
