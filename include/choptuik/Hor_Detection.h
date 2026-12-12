#ifndef CHOPTUIK_HOR_DETECTION_H
#define CHOPTUIK_HOR_DETECTION_H

void mass_function(double *mass, int np, double *a_data);
void detect_EH(int np, double *grid, double *a_data, double *max_z,
               double *pos_eh);

#endif
