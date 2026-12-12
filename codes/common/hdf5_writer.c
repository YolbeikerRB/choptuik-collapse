#include <stdio.h>
#include <limits.h>
#include <hdf5.h>
#include "choptuik/common.h"

hid_t fileNew;

static herr_t write_dataset(hid_t file, const char *path, hid_t datatype,
                            hid_t dataspace, const void *values) {
    hid_t dataset = H5Dcreate2(file, path, datatype, dataspace,
                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dataset < 0) return -1;

    herr_t status = H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                             H5P_DEFAULT, values);
    herr_t close_status = H5Dclose(dataset);
    return (status < 0 || close_status < 0) ? -1 : 0;
}

herr_t writting_data(hid_t file, int np, int time, double real_time, double acop,
                     double *grid, double *sfield, double **fields,
                     double *a_data, double *alfa) {
    if (file < 0 || np < 0 || np == INT_MAX || time < 0 || grid == NULL ||
        sfield == NULL || fields == NULL || fields[0] == NULL ||
        fields[1] == NULL || a_data == NULL || alfa == NULL) {
        return -1;
    }

    const hsize_t dimensions[1] = {(hsize_t)np + 1};
    hid_t vector_space = -1;
    hid_t scalar_space = -1;
    hid_t group = -1;
    herr_t result = -1;
    char time_group[32];
    char dataset_path[64];

    int length = snprintf(time_group, sizeof(time_group), "/%06d", time);
    if (length < 0 || (size_t)length >= sizeof(time_group)) goto cleanup;

    vector_space = H5Screate_simple(1, dimensions, NULL);
    if (vector_space < 0) goto cleanup;
    scalar_space = H5Screate(H5S_SCALAR);
    if (scalar_space < 0) goto cleanup;

    if (time == 0) {
        if (write_dataset(file, "grid", H5T_IEEE_F64LE,
                          vector_space, grid) < 0 ||
            write_dataset(file, "Acop", H5T_IEEE_F64LE,
                          scalar_space, &acop) < 0) {
            goto cleanup;
        }
    }

    group = H5Gcreate2(file, time_group, H5P_DEFAULT,
                       H5P_DEFAULT, H5P_DEFAULT);
    if (group < 0) goto cleanup;
    if (H5Gclose(group) < 0) {
        group = -1;
        goto cleanup;
    }
    group = -1;

    length = snprintf(dataset_path, sizeof(dataset_path), "%s/time", time_group);
    if (length < 0 || (size_t)length >= sizeof(dataset_path) ||
        write_dataset(file, dataset_path, H5T_IEEE_F64LE,
                      scalar_space, &real_time) < 0) {
        goto cleanup;
    }

#define WRITE_ARRAY_DATASET(field_name, values) \
    do { \
        length = snprintf(dataset_path, sizeof(dataset_path), "%s/%s", \
                          time_group, field_name); \
        if (length < 0 || (size_t)length >= sizeof(dataset_path) || \
            write_dataset(file, dataset_path, H5T_IEEE_F64LE, \
                          vector_space, values) < 0) { \
            goto cleanup; \
        } \
    } while (0)

    WRITE_ARRAY_DATASET("sfield", sfield);
    WRITE_ARRAY_DATASET("fi", fields[0]);
    WRITE_ARRAY_DATASET("pi", fields[1]);
    WRITE_ARRAY_DATASET("aData", a_data);
    WRITE_ARRAY_DATASET("alfa", alfa);

#undef WRITE_ARRAY_DATASET

    result = 0;

cleanup:
    if (group >= 0 && H5Gclose(group) < 0) result = -1;
    if (scalar_space >= 0 && H5Sclose(scalar_space) < 0) result = -1;
    if (vector_space >= 0 && H5Sclose(vector_space) < 0) result = -1;
    return result;
}
