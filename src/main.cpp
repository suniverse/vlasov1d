#include "Grid.hpp"
#include "../Cow/src/HDF5.hpp"
#include "../Cow/src/MPI.hpp"

#include <iostream>
#include <fstream>
#include <string>
#include <array>
#include <cmath>
#include <sstream>
#include <iomanip>

using namespace Cow;

int main(int argc, char* argv[])
{
	// initialize MPI
	MpiSession Mpi;
	auto world = MpiCommunicator::world();
	auto rank = world.rank();

	// Read Parameters
	UserParameters userParameters(argv[1]);

	// initialize MPI
	Cart mycart(userParameters);

	userParameters.SetPatchDimension(mycart);

	// Initialize Simulation Control
	SimulationControl simulationControl(userParameters);

	// Initialize SolutionData class: field of primitive variables
	SolutionData solution(userParameters, mycart);

	// Initialize Solver Class
	Solver solver(userParameters);

	// set the initial condition
	solution.InitialData();

	// get the array for prim field
	Array& PField = solution.GetPField();

	// set boundary for each patches
	solver.SetBoundaryValue(mycart, PField);

	// write to file in case needed
 	std::ofstream out;
 	out.open("out.txt", std::ios::app);
// 	out << userParameters.vmax << ' ' << userParameters.vmin << ' ' << userParameters.Amplitude << ' ' << userParameters.vth;

	// Output the initial conditions
	simulationControl.OutputData(world, mycart, solution);
	simulationControl.UpdateCheckPoint();

	// INITIALIZATION FINISHED

	// main loop for evolution

	while(simulationControl.ShouldContinue())
	{
		double dt = simulationControl.Getdt();

		if(rank==0){
			//printf("Cycle = %d, Time = %f, dt = %f \n", simulationControl.Cycle, simulationControl.SimTime, dt);
			printf("Cycle = %d, Time = %f, dt = %f \n", simulationControl.Cycle, solver.Time, solver.Eext);
		}
		solver.Setdt(dt);
		solver.UpdateTime();
		solver.ComputeEext();

		solver.ComputeCurrent(mycart, PField);
		solver.AdvanceEin(mycart, PField);
		solver.ComputeEtot(mycart, PField);
        	
		solver.Advance(mycart, PField);
		
		simulationControl.UpdateTimeandCycle(dt);

		// Do some output at check point
		if(simulationControl.ShouldOutput())
		{
			if(rank==0){
				printf("Output Data # %d \n", simulationControl.OutputCheckPoint);
			}

			// output to file
			simulationControl.OutputData(world, mycart, solution);
			// update control info
			simulationControl.UpdateCheckPoint();
			simulationControl.UpdateNextDumpTime();
		}// finish checkpoint
	}// finish main evolution loop

	// Output Final Data

	simulationControl.OutputData(world, mycart, solution);

	out.close();



	return 0;
}
