#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "choptuik/Parameters.h"

int parse_parameters(int argc, char **argv, ParameterMethod method,
                     SimulationParameters *p) {
    if (method != PARAMETERS_1_GRID && method != PARAMETERS_PG) {
        fprintf(stderr, "Invalid parameter method.\n");
        return -1;
    }
    if (argc != 7 && argc != 8) {
        fprintf(stderr, "Usage: %s po np tmax Dim typeF saveD [tsave]\n", argv[0]);
        fprintf(stderr, "  typeF: A (gaussian) or B (tanh bubble)\n");
        fprintf(stderr, "  saveD: T (save) or F (do not save)\n");
        return -1;
    }

    char *end[5] = {NULL, NULL, NULL, NULL, NULL};
    int error[5];
    errno = 0;
    p->po = strtold(argv[1], &end[0]);
    error[0] = errno;
    errno = 0;
    long np = strtol(argv[2], &end[1], 10);
    error[1] = errno;
    errno = 0;
    p->tmax = strtod(argv[3], &end[2]);
    error[2] = errno;
    errno = 0;
    p->dim = strtod(argv[4], &end[3]);
    error[3] = errno;
    errno = 0;
    long tsave = argc == 8 ? strtol(argv[7], &end[4], 10) : 10;
    error[4] = errno;
    p->family = argv[5];
    p->save = argv[6][0] == 'T';

    int min_np = method == PARAMETERS_PG ? 10 : 6;
    int invalid_dim = method == PARAMETERS_PG ? p->dim < 1.0 : p->dim <= 0.0;
    if (*end[0] != '\0' || error[0] == ERANGE || !isfinite((double)p->po) || p->po <= 0.0 ||
        *end[1] != '\0' || error[1] == ERANGE || np < min_np || np >= INT_MAX ||
        *end[2] != '\0' || error[2] == ERANGE || !isfinite(p->tmax) || p->tmax <= 0.0 ||
        *end[3] != '\0' || error[3] == ERANGE || !isfinite(p->dim) || invalid_dim ||
        (p->family[0] != 'A' && p->family[0] != 'B') ||
        (argv[6][0] != 'T' && argv[6][0] != 'F') ||
        (argc == 8 && (*end[4] != '\0' || error[4] == ERANGE || tsave <= 0 || tsave > INT_MAX))) {
        if (method == PARAMETERS_PG)
            fprintf(stderr, "Invalid parameters (np >= 10, Dim >= 1). Run %s without arguments to view usage.\n",
                    argv[0]);
        else
            fprintf(stderr, "Invalid parameters (6 <= np < INT_MAX). Run %s without arguments to view usage.\n",
                    argv[0]);
        return -1;
    }
    p->np = (int)np;
    p->tsave = (int)tsave;
    return 0;
}
