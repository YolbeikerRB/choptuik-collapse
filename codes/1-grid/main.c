#include <stdio.h>
#include <stdlib.h>
#include <string.h>

char* stencil = "RK4";

#include "choptuik/common.h"
#include "choptuik/grid_1d.h"
#include "choptuik/Parameters.h"

/*================================================================================*/
int main(int argc, char **argv) {

	SimulationParameters par;
	if (parse_parameters(argc, argv, PARAMETERS_1_GRID, &par) < 0) return EXIT_FAILURE;
	
	long double po = par.po;
	int np = par.np;
	double tmax = par.tmax;
	double Dim = par.dim;
	const char *typeF = par.family;
	int saveD = par.save;
	int tsave = par.tsave;

	double rini = 1.0E-20;
	float  rfin = 50.0;
	double dx   = (rfin - rini)/np;
	float  CoP  = 0.5;
	double dt   = CoP*dx;
	float  t    = 1.0;
	int i;
	double posEH = 0.0, max_Z = -100.0;
	char output_file[0x100], save_file[0x100];
	if (prepare_output_paths(save_file, sizeof(save_file), output_file, sizeof(output_file),
	                         "", typeF, Dim, po, np) < 0)
		return EXIT_FAILURE;

	double **Fields = make_2Darray(2, np+1);
	double *grid    = make_1Darray(np+1);
	double *aData   = make_1Darray(np+1);
	double *alfa    = make_1Darray(np+1);
	double *profile = make_1Darray(np+1);

	for (i = 0; i < np + 1; i++){
		grid[i] = rini + i*dx;
		Fields[1][i] = 0.0;
		aData[i] = 1.0;
		alfa[i] = 1.0;
	}
	fd_status init_status = initialize_family(typeF[0], po, grid, (size_t)np + 1,
	                                          dx, profile, Fields[0]);
	free(profile);
	if (init_status != FD_SUCCESS) {
		fprintf(stderr, "Failed to initialize family: %s\n", fd_status_string(init_status));
		free_grid_state(Fields, grid, aData, alfa);
		return EXIT_FAILURE;
	}

	project_no_incoming_outer(Fields, np);
	if(strcmp(stencil, "RK4") == 0)      RK4_metric(aData, alfa, np, grid, Fields, Dim);
	else if(strcmp(stencil, "New") == 0) solve_for_metric(np, grid, Fields, aData, alfa, Dim);
	else printf("No metric\n");
	rescale(np, alfa, alfa[np]*aData[np]);

	//=============		Save data ina File		================//
	if(saveD){

		fileNew = H5Fcreate(save_file, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
		if (fileNew < 0 || writting_data(fileNew, np, 0, 0*dt, Dim, grid, aData, Fields, aData, alfa) < 0) {
			fprintf(stderr, "Failed to create initial HDF5 snapshot: %s\n", save_file);
			if (fileNew >= 0) H5Fclose(fileNew);
			free_grid_state(Fields, grid, aData, alfa);
			return EXIT_FAILURE;
		}
	}

	while(t <= tmax){

		//============		RUNGE-KUTTA FOR THE Fields	====================
		fd_status status = RK4_fields(np, dt, grid, Fields, aData, alfa, Dim);
		if (status != FD_SUCCESS) {
			fprintf(stderr, "Finite difference failure at step %d: %s\n", (int)t,
			        fd_status_string(status));
			if (saveD) H5Fclose(fileNew);
			free_grid_state(Fields, grid, aData, alfa);
			return EXIT_FAILURE;
		}
		if(strcmp(stencil, "RK4") == 0)      RK4_metric(aData, alfa, np, grid, Fields, Dim);
		else if(strcmp(stencil, "New") == 0) solve_for_metric(np, grid, Fields, aData, alfa, Dim);
		rescale(np, alfa, alfa[np]*aData[np]);

		//------------------------------------------------------------------
		detect_EH(np, grid, aData, &max_Z, &posEH);
		if( max_Z >= 0.9995)               tmax = 0.0;
		else if(t==tmax && max_Z < 0.9995) tmax += 1;

		if(t >= 3.0*np && max_Z < 0.6) tmax = 0.0;
        if(t >= 5.0*np)                tmax = 0.0;

		//==================	Save Data in a file	==========================
		if( saveD && ((int)t%tsave == 0 || t == tmax || tmax == 0.0))
		if (writting_data(fileNew, np, t, t*dt, Dim, grid, aData, Fields, aData, alfa) < 0) {
			fprintf(stderr, "Failed to write HDF5 snapshot at step %d\n", (int)t);
			H5Fclose(fileNew);
			free_grid_state(Fields, grid, aData, alfa);
			return EXIT_FAILURE;
		}

		t += 1.0;
	}

	if (saveD && H5Fclose(fileNew) < 0) {
		fprintf(stderr, "Failed to close HDF5 output: %s\n", save_file);
		free_grid_state(Fields, grid, aData, alfa);
		return EXIT_FAILURE;
	}

	//==================================================================
	FILE *fa = fopen(output_file, "a");
	if (fa == NULL) {
		fprintf(stderr, "Failed to open output log: %s\n", output_file);
		free_grid_state(Fields, grid, aData, alfa);
		return EXIT_FAILURE;
	}
	report_data(fa, po, np, t-1, max_Z, posEH);
	int log_error = ferror(fa);
	if (fclose(fa) != 0 || log_error) {
		fprintf(stderr, "Failed to write output log: %s\n", output_file);
		free_grid_state(Fields, grid, aData, alfa);
		return EXIT_FAILURE;
	}

	free_grid_state(Fields, grid, aData, alfa);
	return EXIT_SUCCESS;
}
