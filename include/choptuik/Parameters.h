#ifndef CHOPTUIK_PARAMETERS_H
#define CHOPTUIK_PARAMETERS_H

typedef enum {
    PARAMETERS_1_GRID,
    PARAMETERS_PG
} ParameterMethod;

typedef struct {
    long double po;
    int np;
    double tmax;
    double dim;
    const char *family;
    int save;
    int tsave;
} SimulationParameters;

int parse_parameters(int argc, char **argv, ParameterMethod method,
                     SimulationParameters *parameters);

#endif
