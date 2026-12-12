#ifndef CHOPTUIK_FAMILIES_H
#define CHOPTUIK_FAMILIES_H

#include "libfd.h"

extern const double TANH_BUBBLE_CENTER;
extern const double TANH_BUBBLE_WIDTH;

double Gaussian(double r, long double po);
double TanhBubble(double r, long double amplitude, double r0, double width);
/* Evaluate the profile and its fourth-order derivative on a uniform grid
   starting at the regular origin; profile and phi must not overlap. */
fd_status initialize_family(char family, long double amplitude, const double *grid,
                            size_t n, double dx, double *profile, double *phi);

#endif
