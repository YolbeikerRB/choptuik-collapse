#ifndef CHOPTUIK_WRITTING_DATA_H
#define CHOPTUIK_WRITTING_DATA_H

#include <hdf5.h>

extern hid_t fileNew;

herr_t writting_data(hid_t file, int np, int time, double real_time, double acop,
                     double *grid, double *sfield, double **fields,
                     double *a_data, double *alfa);

#endif
