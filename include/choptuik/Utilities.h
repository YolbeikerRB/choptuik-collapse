#ifndef CHOPTUIK_UTILITIES_H
#define CHOPTUIK_UTILITIES_H

#include <stdio.h>

int maxValue(int np, double *data);
int minValue(int np, double *data);
int valueinarray(double value, double *array, int len);
double *make_1Darray(long size);
double **make_2Darray(long nrows, long ncolumns);
double ***make_3Darray(long nrows, long ncolumns, long zfiles);
void free_2Darray(double **array);
void free_3Darray(double ***array, long nrows, long ncolumns);
void free_grid_state(double **fields, double *grid, double *a_data, double *alfa);
void sum2d(double **sum, int np, double **u1, double **u2, double factor);
int prepare_output_paths(char *hdf5_path, size_t hdf5_size, char *log_path, size_t log_size,
                         const char *prefix, const char *family,
                         double dim, long double po, int np);
void report_data(FILE *file, long double po, int np, double time,
                 double max_z, double pos_eh);

#endif
