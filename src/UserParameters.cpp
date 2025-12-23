#include "Grid.hpp"
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <sstream>
#include "../Cow/src/MPI.hpp"


using namespace Cow;

UserParameters::UserParameters(char* datafile)
{
	file = datafile;
	ReadParameters();

	ErrorCheck();

	for (int n = 0; n < 3; ++n)
	{
		if (GridDimensions[n] > 1)
		{
			GridLength[n] = GridDimensions[n] + 2 * NumberOfGhostZones;
			dx[n] = 1./GridDimensions[n];
		}
	}

}

void UserParameters::ReadParameters()
{
	// file name
	FILE * parameterfile;
	int MAX_LINE_LENGTH = 128;
	char line[MAX_LINE_LENGTH];

	parameterfile = fopen(file, "r");

	// read data
	while (fgets(line, MAX_LINE_LENGTH, parameterfile) != NULL) 
	{
		int ret = 0;
		ret += sscanf(line, "NumberOfGhostZones = %d", &NumberOfGhostZones);
		ret += sscanf(line, "GridDimensions = %d %d %d", GridDimensions, GridDimensions+1, GridDimensions+2);
		ret += sscanf(line, "xrange = %lf %lf", &xmin, &xmax);
		ret += sscanf(line, "vrange = %lf %lf", &vmin, &vmax);
		ret += sscanf(line, "qe = %lf", &qe);
		ret += sscanf(line, "qi = %lf", &qi);
		ret += sscanf(line, "me = %lf", &me);
		ret += sscanf(line, "mi = %lf", &mi);
		ret += sscanf(line, "vth = %lf", &vth);
		ret += sscanf(line, "Amplitude = %lf", &Amplitude);
		ret += sscanf(line, "nparticle = %lf", &nparticle);
		ret += sscanf(line, "CFLSafetyNumber = %lf", &CFLSafetyNumber);
		ret += sscanf(line, "DataDumpInterval = %lf", &DataDumpInterval);
		ret += sscanf(line, "StopTime = %lf", &StopTime);
		ret += sscanf(line, "StopCycle = %d", &StopCycle);
		ret += sscanf(line, "dt = %lf", &dt);
	}
	dx[0]= (xmax - xmin)/GridDimensions[0];
	dx[1]= (vmax - vmin)/GridDimensions[1];
}

void UserParameters::ErrorCheck()
{
	// Error check: GridDimensions must be larger than Ghost Zones
	for (int d=0; d<3; ++d)
	{
		if (GridDimensions[d] == 1) continue;
		if (GridDimensions[d] <= NumberOfGhostZones)
		{
			std::ostringstream stream;
			stream << "PARAMETER ERROR: Too Few Grids in Dimension [";
			stream << d << "]!\n";
			throw std::runtime_error(stream.str());
		}
	}

	// Error check: StopTime and StopCycle can't be both negative
	if ((StopCycle < 0) && (StopTime < 0.))
	{
		std::ostringstream stream;
		stream << "PARAMETER ERROR: Either StopTime or StopCycle should be assigned! \n";
		throw std::runtime_error(stream.str());
	}
}

void UserParameters::SetPatchDimension(Cart cart)
{
    for (int d=0; d<3; ++d)
    {
    	if (GridLength[d]==1) continue;
		GridLength[d] = cart.PatchSize[d] + 2 * NumberOfGhostZones;
    }
}
