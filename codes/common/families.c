#include <math.h>
#include "choptuik/common.h"

static const double GAUSSIAN_WIDTH = 3.0;
static const double GAUSSIAN_CENTER = 20.0;

const double TANH_BUBBLE_CENTER = 20.0;
const double TANH_BUBBLE_WIDTH = 3.0;

double Gaussian(double r, long double po) {
    const double offset = r - GAUSSIAN_CENTER;
    const double normalized_offset = offset / GAUSSIAN_WIDTH;
    const double envelope = exp(-normalized_offset * normalized_offset);
    return po * r * r * r * envelope;
}

double TanhBubble(double r, long double amplitude, double r0, double width) {
    if (width <= 0.0 || r0 < 0.0) return NAN;

    const double radius_difference = r * r - r0 * r0;
    const double argument = radius_difference / (width * width);
    return 0.5 * amplitude * (1.0 - tanh(argument));
}

fd_status initialize_family(
        char family, long double amplitude, const double *grid,
        size_t n, double dx, double *profile, double *phi) 
    {
    if ((family != 'A' && family != 'B') || grid == NULL ||
        profile == NULL || phi == NULL || profile == phi)
        return FD_INVALID_ARGUMENT;
    for (size_t i = 0; i < n; ++i) {
        profile[i] = family == 'A' ? Gaussian(grid[i], amplitude)
            : TanhBubble(grid[i], amplitude, TANH_BUBBLE_CENTER, TANH_BUBBLE_WIDTH);
    }
    fd_status status = fd_first_derivative(phi, profile, n, dx, FD_ORDER_4);
    if (status == FD_SUCCESS) phi[0] = 0.0;
    return status;
}
