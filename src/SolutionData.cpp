#include "Grid.hpp"
#include <cmath>
using namespace Cow;
#include <cstdlib>
#include <string>
#include <algorithm>


SolutionData::SolutionData (UserParameters userParameters, Cart cart)
{
	//EField = Array(Nx);
	int NumGhost = userParameters.NumberOfGhostZones;

	auto StartPos = cart.StartPos;
	auto GlobalDim = cart.GlobalDim;

	xmin = userParameters.xmin;
	xmax = userParameters.xmax;
	vmin = userParameters.vmin;
	vmax = userParameters.vmax;

        me = userParameters.me;
        mi = userParameters.mi;
        qe = userParameters.qe;
        qi = userParameters.qi;
        nparticle = userParameters.nparticle/2.;

	vth = userParameters.vth;

	// loop over three dimensions
	for (int d=0; d<3; ++d)
	{
		// set number of grids in that dimension
		N[d] = userParameters.GridLength[d];

		if (N[d]==1) continue;
		dx[d] = userParameters.dx[d];

		// Calculate Grid Dimension
		GridDim += 1;

		// dimension of interior (no ghost zone)
		Nint[d] = N[d]-2*NumGhost;

		// set start and end index in that dimension (exclude ghost zones)
		StartIndex[d] = NumGhost;
		EndIndex[d] = N[d] - NumGhost;
	}

	// coordinates of each grid point
	PField = Array(N[0], N[1], N[2], 7);

	x = Array(Nint[0], Nint[1], Nint[2]);
	v = Array(Nint[0], Nint[1], Nint[2]);


	for (int i = 0; i < Nint[0]; ++i)
	{
		for (int j = 0; j < Nint[1]; ++j)
		{
			for (int k=0; k < Nint[2]; ++k)
			{
				x(i,j,k) = xmin + (i*dx[0]+dx[0]/2.+double(StartPos[0])/GlobalDim[0])*(xmax-xmin);
				v(i,j,k) = vmin + (j*dx[1]+dx[1]/2.+double(StartPos[1])/GlobalDim[1])*(vmax-vmin);
			}
		}
	}

	// x region
	Region xRegion;

	for (int d=0; d<3; ++d)
	{
		xRegion.lower[d] = StartIndex[d];
		xRegion.upper[d] = EndIndex[d];
	}
	xRegion.lower[3]  = 0;
	xRegion.upper[3]  = 1;

	PField[xRegion] = x;

        // v region
        Region vRegion;

        for (int d=0; d<3; ++d)
        {
                vRegion.lower[d] = StartIndex[d];
                vRegion.upper[d] = EndIndex[d];
        }
        vRegion.lower[3]  = 1;
        vRegion.upper[3]  = 2;

        PField[vRegion] = v;
	
	// fe region
        Region feRegion;

        for (int d=0; d<3; ++d)
        {
                feRegion.lower[d] = StartIndex[d];
                feRegion.upper[d] = EndIndex[d];
        }
        feRegion.lower[3]  = 2;
        feRegion.upper[3]  = 3;

        fe = PField[feRegion];

	// fi region
        Region fiRegion;

        for (int d=0; d<3; ++d)
        {
                fiRegion.lower[d] = StartIndex[d];
                fiRegion.upper[d] = EndIndex[d];
        }
        fiRegion.lower[3]  = 3;
        fiRegion.upper[3]  = 4;

        fi = PField[fiRegion];

        // Ein region
        Region EinRegion;

        for (int d=0; d<3; ++d)
        {
                EinRegion.lower[d] = StartIndex[d];
                EinRegion.upper[d] = EndIndex[d];
        }
        EinRegion.lower[3]  = 4;
        EinRegion.upper[3]  = 5;

        Ein = PField[EinRegion];
	
	Region EtotRegion;
	for (int d=0; d<3; ++d)
        {
                EtotRegion.lower[d] = StartIndex[d];
                EtotRegion.upper[d] = EndIndex[d];
        }
        EtotRegion.lower[3]  = 5;
        EtotRegion.upper[3]  = 6;

        Etot = PField[EtotRegion];

	// Current region
        Region CRegion;

        for (int d=0; d<3; ++d)
        {
                CRegion.lower[d] = StartIndex[d];
                CRegion.upper[d] = EndIndex[d];
        }
        CRegion.lower[3]  = 6;
        CRegion.upper[3]  = 7;

        Current = PField[CRegion];

}

Array& SolutionData::Getx()
{
	Region xRegion;

	for (int d=0; d<3; ++d)
        {
                xRegion.lower[d] = StartIndex[d];
                xRegion.upper[d] = EndIndex[d];
        }
        xRegion.lower[3]  = 0;
        xRegion.upper[3]  = 1;

	x = PField[xRegion];
	return x;
}

Array& SolutionData::Getv()
{
	Region vRegion;

	for (int d=0; d<3; ++d)
        {
                vRegion.lower[d] = StartIndex[d];
               	vRegion.upper[d] = EndIndex[d];
        }
        vRegion.lower[3]  = 1;
        vRegion.upper[3]  = 2;
	v = PField[vRegion];
	return v;
}

Array& SolutionData::GetCurrent()
{
	Region xRegion;
	for (int d=0; d<3; ++d)
        {
                xRegion.lower[d] = StartIndex[d];
                xRegion.upper[d] = EndIndex[d];
        }
        xRegion.lower[3]  = 6;
        xRegion.upper[3]  = 7;
        Current = PField[xRegion];
	return Current;
}

Array& SolutionData::GetEin()
{
	Region xRegion;
	for (int d=0; d<3; ++d)
        {
                xRegion.lower[d] = StartIndex[d];
                xRegion.upper[d] = EndIndex[d];
        }
        xRegion.lower[3]  = 4;
        xRegion.upper[3]  = 5;
        Ein = PField[xRegion];
	return Ein;
}

Array& SolutionData::GetEtot()
{
        Region xRegion;
        for (int d=0; d<3; ++d)
        {
                xRegion.lower[d] = StartIndex[d];
                xRegion.upper[d] = EndIndex[d];
        }
        xRegion.lower[3]  = 5;
        xRegion.upper[3]  = 6;
        Etot = PField[xRegion];
        return Etot;
}

Array& SolutionData::Getfe()
{
	Region fRegion;
	for (int d=0; d<3; ++d)
	{
        	fRegion.lower[d] = StartIndex[d];
        	fRegion.upper[d] = EndIndex[d];
	}
        fRegion.lower[3]  = 2;
        fRegion.upper[3]  = 3;
        fe = PField[fRegion];
	return fe;
}

Array& SolutionData::Getfi()
{
	Region fRegion;
        for (int d=0; d<3; ++d)
        {
                fRegion.lower[d] = StartIndex[d];
                fRegion.upper[d] = EndIndex[d];
        }
        fRegion.lower[3]  = 3;
        fRegion.upper[3]  = 4;
        fi = PField[fRegion];
	return fi;
}

Array& SolutionData::GetPField()
{
	return PField;
}

void SolutionData::CombineftoP()
{
	Region feRegion, fiRegion;

	for (int d=0; d<3; d++)
	{
		feRegion.lower[d] = StartIndex[d];
		feRegion.upper[d] = EndIndex[d];
		fiRegion.lower[d] = StartIndex[d];
		fiRegion.upper[d] = EndIndex[d];
	}

	feRegion.lower[3]  = 2;
	feRegion.upper[3]  = 3;
	fiRegion.lower[3]  = 3;
	fiRegion.upper[3]  = 4;

	PField[feRegion] = fe;
	PField[fiRegion] = fi;
}

void SolutionData::InitialData()
{
	double pi = 3.1415926535898;
	double kT = me*vth*vth/2.; 
        for (int i = 0; i < Nint[0]; ++i)
        {
                for (int j = 0; j < Nint[1]; ++j)
                {
                        for (int k=0; k < Nint[2]; ++k)
                        {
                                fe(i,j,k) = exp(-me*v(i,j,k)*v(i,j,k)/(2*kT))*sqrt(me/(2*pi*kT))*nparticle*(1+0.2*sin(pi*x(i,j,k))+0.1*sin(pi*2*x(i,j,k))+0.05*sin(0.5*pi*x(i,j,k)));
				fi(i,j,k) = fe(i,j,k);
                                //fi(i,j,k) = exp(-mi*v(i,j,k)*v(i,j,k)/(2*kT))*sqrt(mi/(2*pi*kT))*nparticle*(1+0.2*sin(pi*x(i,j,k)));
                        }
                }
        }	
	CombineftoP();	
}

