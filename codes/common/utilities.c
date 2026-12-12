#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include <sys/stat.h>
#include "choptuik/common.h"

/** Ensure that a directory exists. */
static int ensure_directory(const char *path) {
    struct stat info;
    if (mkdir(path, 0775) == 0 || errno == EEXIST) {
        if (stat(path, &info) == 0 && S_ISDIR(info.st_mode)) return 0;
    }
    return -1;
}

int prepare_output_paths(char *hdf5_path, size_t hdf5_size, char *log_path, size_t log_size,
                         const char *prefix, const char *family,
                         double dim, long double po, int np) {
    if (ensure_directory("Data") < 0 ||
        ensure_directory("Data/hdf5") < 0 ||
        ensure_directory("Data/logs") < 0) {
        perror("Unable to create Data output directories");
        return -1;
    }
    int hdf5_length = snprintf(hdf5_path, hdf5_size, "Data/hdf5/CC%s%s_%.1fd_%.3Le_%d.hdf5",
                               prefix, family, dim, po, np);
    int log_length = snprintf(log_path, log_size, "Data/logs/f%s%s-ac_%.3f.dat",
                              prefix, family, dim);
    if (hdf5_length < 0 || (size_t)hdf5_length >= hdf5_size ||
        log_length < 0 || (size_t)log_length >= log_size) {
        fprintf(stderr, "Output path is too long\n");
        return -1;
    }
    return 0;
}

/** Find the index of the maximum value in an array. */
int maxValue(int np, double *data) {
    if (np < 0 || data == NULL) return -1;
    int location = 0;
    double maximum = data[0];
    for (int i = 0; i <= np; ++i) {
        if (data[i] > maximum) {
            maximum = data[i];
            location = i;
        }
    }
    return location;
}

/** Find the index of the minimum value in an array. */
int minValue(int np, double *data) {
    if (np < 0 || data == NULL) return -1;
    int location = 0;
    double minimum = data[0];
    for (int i = 0; i <= np; ++i) {
        if (data[i] < minimum) {
            minimum = data[i];
            location = i;
        }
    }
    return location;
}

/** Check if a value is in an array. */
int valueinarray(double value, double *array, int len) {
    for (int i = 0; i <= len; ++i) {
        if (array[i] == value) return 1;
    }
    return 0;
}

/** Allocate a 1D array of doubles and initialize to zero. */
double *make_1Darray(long size) {
    double *array = malloc((size_t)size * sizeof(*array));
    if (array == NULL) exit(2);
    for (long i = 0; i < size; ++i) array[i] = 0.0;
    return array;
}

/** Allocate a 2D array of doubles and initialize to zero. */
double **make_2Darray(long nrows, long ncolumns) {
    double **array = malloc((size_t)nrows * sizeof(*array));
    if (array == NULL) exit(2);
    array[0] = malloc((size_t)nrows * (size_t)ncolumns * sizeof(**array));
    if (array[0] == NULL) exit(2);
    for (long i = 1; i < nrows; ++i) array[i] = array[0] + i * ncolumns;
    for (long i = 0; i < nrows; ++i)
        for (long j = 0; j < ncolumns; ++j) array[i][j] = 0.0;
    return array;
}

/** Allocate a 3D array of doubles and initialize to zero. */
double ***make_3Darray(long nrows, long ncolumns, long zfiles) {
    double ***array = malloc((size_t)nrows * sizeof(*array));
    if (array == NULL) exit(2);
    for (long i = 0; i < nrows; ++i) {
        array[i] = malloc((size_t)ncolumns * sizeof(*array[i]));
        if (array[i] == NULL) exit(2);
        for (long j = 0; j < ncolumns; ++j) {
            array[i][j] = malloc((size_t)zfiles * sizeof(*array[i][j]));
            if (array[i][j] == NULL) exit(2);
            for (long k = 0; k < zfiles; ++k) array[i][j][k] = 0.0;
        }
    }
    return array;
}

/** Free a 2D array of doubles. */
void free_2Darray(double **array) {
    if (array == NULL) return;
    free(array[0]);
    free(array);
}

void free_grid_state(double **fields, double *grid, double *a_data, double *alfa) {
    free_2Darray(fields);
    free(grid);
    free(a_data);
    free(alfa);
}

/** Free a 3D array of doubles. */
void free_3Darray(double ***array, long nrows, long ncolumns) {
    if (array == NULL) return;
    for (long i = 0; i < nrows; ++i) {
        if (array[i] == NULL) continue;
        for (long j = 0; j < ncolumns; ++j) free(array[i][j]);
        free(array[i]);
    }
    free(array);
}

/** Sum two 2D arrays of doubles. */
void sum2d(double **sum, int np, double **u1, double **u2, double factor) {
    for (int i = 0; i <= np; ++i) {
        sum[0][i] = u1[0][i] + factor * u2[0][i];
        sum[1][i] = u1[1][i] + factor * u2[1][i];
    }
}

/** Report data to a file. */
void report_data(FILE *file, long double po, int np, double time,
                 double max_z, double pos_eh) {
    if (max_z >= 0.85)
        fprintf(file, "True \t%.15Le\t%10d\t%10.1f\t%15.10f\t%15.10f\n",
                po, np, time, max_z, pos_eh);
    else
        fprintf(file, "False\t%.15Le\t%10d\t%10.1f\t%15.10f\n",
                po, np, time, max_z);
}
