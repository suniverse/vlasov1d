#include "../Cow/src/Array.hpp"
#include "../Cow/src/MPI.hpp"
#include <string>

class UserParameters;

class Cart
{
/* initialize MPI and apply boundary condition on a parallel machine */

public:
	Cow::MpiCartComm cart;
  	int StartPos[3] = { 0, 0, 0};           // Start position of the block
  	int EndPos[3] = { 0, 0, 0};             // End position of the block
  	int GlobalDim[3] = { 1, 1, 1};          // Total number of grids in the global box
  	int PatchSize[3] = { 1, 1, 1};          // Size of the block patch
  	int Coordinates[3] = { 0, 0,0};        // Coordinate of the block patch in the lattice
  	int LatticeDim = 1;                      // Dimension of the computer lattice
  	int WorldRank = 0;                       // Rank of the block patch in MPICommWorld

  	int NumGhost;                            // Number of Ghost Zones

  	// Constructor
  	Cart(UserParameters userParameters);
  	// Communitate to neighboring cells to apply periodic boundary condition
  	void apply (Cow::Array &A, int ng, int N[3]);
  	// Read global dimension of box from userparameters
  	void SetGlobalDim(UserParameters userParameters);

};

class UserParameters
{
public:
	char* file;
	int GridDimensions[3] = {1, 1,1};        // Computation box dimension
	int NumberOfGhostZones = 1;               // Number of ghost zones
	int GridLength[3] = {1, 1, 1};            // Total size, computation domain + ghost zones

	double dx[3] = {1, 1, 1};                 // Grid spacing in each direction {dx,dv}
	double dt = 1.0;

	double vmin = -1.0;                     // vmin
	double vmax = 1.0;                      // vmax

	double xmin = 0.0;                      // xmin
	double xmax = 1.0;                      // xmax

	double qi = 1.0;
	double qe = -1.0;
	double mi = 1.0;
	double me = 1.0;

	double Amplitude = 0.0;
	double vth = 0.0;
	double nparticle = 1.0;

	double CFLSafetyNumber = 0.5;             // Courant safety number

	double DataDumpInterval = 1.;	          // Interval for data dumping
	double StopTime = -1;                     // Stop time
	int StopCycle = -1;                       // Stop cycle

	// Constructor
	UserParameters(char* file);
	// Read parameters from file
	void ReadParameters();
	// Check for parameter errors
	void ErrorCheck();
	// Set computational dimension for each block
	void SetPatchDimension(Cart cart);
};


class SolutionData
{
private:
	// Field variables
	Cow::Array PField;

	Cow::Array x;
	Cow::Array v;

	Cow::Array fe;
	Cow::Array fi;

	Cow::Array Ein;
	Cow::Array Etot;
	Cow::Array Current;

	// Number of grids in each direction (including ghost zone)
	int N[3] = {1,1,1};
	// Number of grids in each direction (no ghost zone)
	int Nint[3] = {1,1,1};

	// Number dimensions
	int GridDim = 0;

	// start and end index in each dimension (exclude ghost zones)
	int StartIndex[3] = {0, 0, 0};
	int EndIndex[3] = {1, 1, 1};

	// Grid Spacings
	double dx[3] = {1, 1, 1};

	double xmin = 0.0;
	double xmax = 1.0;
	double vmin = -1.0;
	double vmax = 1.0;

        double qi = 1.0;
        double qe = -1.0;
        double mi = 1.0;
        double me = 1.0;

        double Amplitude = 0.0;
        double nparticle = 1.0;
        double vth = 0.0;

public:
	// Constructor
	SolutionData(UserParameters userParameters, Cart cart);

	Cow::Array& GetPField();
	// Return coordinates;
	Cow::Array& Getx();
	Cow::Array& Getv();

	// Return Arrays of Field Variables
	Cow::Array& GetEin();
	Cow::Array& GetEtot();
	Cow::Array& GetCurrent();

	//Return Arrays of distributioon function
	Cow::Array& Getfe();
	Cow::Array& Getfi();

	// Initialize Field Configurations
	void InitialData();
	void CombineftoP();

};

class Solver
{
private:
    	// Flux
	Cow::Array DeltaPe;
	Cow::Array DeltaPi;

	// Number of grids in each direction (including ghost zone)
	int GridLength[3] = {1,1,1};
	// Number of guard zones
	int NumGhost = 0;

	// start and end index in each dimension (exclude ghost zones)
	int StartIndex[3] = {0, 0,0};
	int EndIndex[3] = {1, 1,1};

	double dx[3] = {1, 1, 1};

	double dt = 1.;

	double NumCFL = 0.5;

	double qe = -1.0;
	double qi = 1.0;
	double me = 1.0;
	double mi = 1.0;

public:

	Solver(UserParameters userParameters);

	double Eext = 0.0;
	double amp = 0.0;
	double Time = 0.0;
	void ComputeCurrent(Cart cart, Cow::Array& P);
	void AdvanceEin(Cart cart, Cow::Array& P);
	void ComputeEtot(Cart cart, Cow::Array& P);
	void Advance(Cart cart, Cow::Array& P);
	void SetBoundaryValue(Cart cart, Cow::Array& P);
	void Setdt(double dt);
	void UpdateTime();
	void ComputeEext();
};

class SimulationControl
{
private:
	double dx[3] = {1, 1, 1};
	double dtFixed = 1.;

	double NextDataDumpTime = 0;
	double DataDumpInterval = 0;

	double StopTime = 1;
	int StopCycle = 100;

public:
	SimulationControl(UserParameters userParameters);

	double SimTime = 0;
	int Cycle = 0;
	int OutputCheckPoint = 0;

	double Getdt() const;
	bool ShouldOutput() const;
	bool ShouldContinue() const;

	void UpdateTimeandCycle(double dt);
	void UpdateNextDumpTime();
	void UpdateCheckPoint();

	void OutputData(Cow::MpiCommunicator world, Cart cart, SolutionData solution) const;

};
