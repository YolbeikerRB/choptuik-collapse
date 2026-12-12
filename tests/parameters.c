#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "choptuik/Parameters.h"

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "Parameter test failed at line %d: %s\n", __LINE__, #condition); \
        return EXIT_FAILURE; \
    } \
} while (0)

int main(void) {
    char *args[] = {"test", "0.25", "6", "5", "0.5", "A", "F", "17"};
    SimulationParameters p;

    CHECK(parse_parameters(7, args, PARAMETERS_1_GRID, &p) == 0);
    CHECK(p.po == 0.25L && p.np == 6 && p.tmax == 5.0 && p.dim == 0.5);
    CHECK(strcmp(p.family, "A") == 0 && p.save == 0 && p.tsave == 10);
    CHECK(parse_parameters(7, args, PARAMETERS_PG, &p) < 0);

    args[2] = "10";
    args[4] = "1";
    args[5] = "B";
    args[6] = "T";
    CHECK(parse_parameters(8, args, PARAMETERS_PG, &p) == 0);
    CHECK(p.np == 10 && p.dim == 1.0 && p.family[0] == 'B' && p.save == 1 && p.tsave == 17);
    CHECK(parse_parameters(8, args, PARAMETERS_1_GRID, &p) == 0);

    args[2] = "9";
    CHECK(parse_parameters(8, args, PARAMETERS_1_GRID, &p) == 0);
    CHECK(parse_parameters(8, args, PARAMETERS_PG, &p) < 0);
    args[2] = "10";
    args[4] = "0.5";
    CHECK(parse_parameters(8, args, PARAMETERS_1_GRID, &p) == 0);
    CHECK(parse_parameters(8, args, PARAMETERS_PG, &p) < 0);
    args[4] = "1";

    const ParameterMethod methods[] = {PARAMETERS_1_GRID, PARAMETERS_PG};
    for (size_t i = 0; i < sizeof(methods) / sizeof(methods[0]); ++i) {
        ParameterMethod method = methods[i];
        args[1] = "0.25junk";
        CHECK(parse_parameters(8, args, method, &p) < 0);
        args[1] = "nan";
        CHECK(parse_parameters(8, args, method, &p) < 0);
        args[1] = "0.25";
        args[5] = "X";
        CHECK(parse_parameters(8, args, method, &p) < 0);
        args[5] = "A";
        args[6] = "X";
        CHECK(parse_parameters(8, args, method, &p) < 0);
        args[6] = "F";
        args[7] = "0";
        CHECK(parse_parameters(8, args, method, &p) < 0);
        args[7] = "17";
        CHECK(parse_parameters(6, args, method, &p) < 0);
    }

    puts("Parameter parsing passed.");
    return EXIT_SUCCESS;
}
