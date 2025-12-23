#include "Grid.hpp"
#include <cmath>
#include <array>

using namespace Cow;

Solver::Solver(UserParameters userParameters)
{
	NumGhost = userParameters.NumberOfGhostZones;
	NumCFL = userParameters.CFLSafetyNumber;
	amp = userParameters.Amplitude;
	dt = userParameters.dt;
	Time = 0.0;

	// loop over three dimensions
	for (int d=0; d<3; ++d)
	{
		// set number of grids in that dimension
		GridLength[d] = userParameters.GridLength[d];

		if (GridLength[d]==1) continue;

		// set start and end index in that dimension (exclude ghost zones)
		StartIndex[d] = NumGhost;
		EndIndex[d] = GridLength[d] - NumGhost;

		// set dx in that direction
		dx[d] = userParameters.dx[d];
		//dt = fmin(dx[d]*NumCFL, dt);
	}
	
	me = userParameters.me;	
	mi = userParameters.mi;	
	qe = userParameters.qe;	
	qi = userParameters.qi;	

	// Godunov flux
	DeltaPe    = Array(GridLength[0], GridLength[1], GridLength[2]);
	DeltaPi    = Array(GridLength[0], GridLength[1], GridLength[2]);

}
void Solver::ComputeCurrent(Cart cart, Cow::Array& PField)
{
	double pv,pfe,pfi,pj;
	for (int i=StartIndex[0]; i<EndIndex[0]; ++i)
	{
		pj = 0.0;
		for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
		{	
			for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
			{
				PField(i,j,k,6) = 0.0;

				pv = PField(i,j,k,1);
				if (pv>0)
				{
					pfe = PField(i-1,j,k,2);
					pfi = PField(i-1,j,k,3);
				}else{
					pfe = PField(i,j,k,2);
					pfi = PField(i,j,k,3);
				}
				pj += (qe*pfe*pv + qi*pfi*pv)*dx[1];
			}// end for k
		}// end for j
		
		for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
                {
                        for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
                        {
				PField(i,j,k,6) = pj;
			} //end for k
		}// end for j
	}// end for i
}	

void Solver::AdvanceEin(Cart cart, Cow::Array& PField )
{
	for (int i=StartIndex[0]; i<EndIndex[0]; ++i)
	{
		for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
		{
			for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
			{
				PField(i,j,k,4) -= PField(i,j,k,6)*dt;
			}// end for k
	
		}// end for j
	}//end for i
	SetBoundaryValue(cart, PField);
}

void Solver::ComputeEtot(Cart cart, Cow::Array& PField)
{
	for (int i=StartIndex[0]; i<EndIndex[0]; ++i)
        {
                for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
                {
                        for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
			{
                        	PField(i,j,k,5) = (PField(i,j,k,4) + PField(i+1,j,k,4))/2. + Eext;
			}
                }
        }
	SetBoundaryValue(cart,PField);
}

void Solver::ComputeEext()
{
	Eext = amp*sin(Time);
}

void Solver::UpdateTime()
{
	Time += dt;
}
        
void Solver::Advance(Cart cart, Cow::Array& PField)
{ 
	double pv = 0.0;
	double pqe = 0.0;
	double pqi = 0.0;

	for (int i=StartIndex[0]; i<EndIndex[0]; ++i)
	{
		for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
		{
                        for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
			{
				pv = PField(i,j,k,1);
				pqe = PField(i,j,k,5)*qe/me;
				pqi = PField(i,j,k,5)*qi/mi;
				if (pv>0)
				{
					DeltaPe(i,j,k) = pv * (PField(i-1,j,k,2) - PField(i,j,k,2))/dx[0]*dt;
					DeltaPi(i,j,k) = pv * (PField(i-1,j,k,3) - PField(i,j,k,3))/dx[0]*dt;
				}else{
					DeltaPe(i,j,k) = pv * (PField(i,j,k,2) - PField(i+1,j,k,2))/dx[0]*dt;
					DeltaPi(i,j,k) = pv * (PField(i,j,k,3) - PField(i+1,j,k,3))/dx[0]*dt;
				}

				if (pqe>0)
				{
					DeltaPe(i,j,k) += pqe * (PField(i,j-1,k,2) - PField(i,j,k,2))/dx[1]*dt;
				}else{
					DeltaPe(i,j,k) += pqe * (PField(i,j,k,2) - PField(i,j+1,k,2))/dx[1]*dt;
				}

				if (pqi>0)
                        	{
                                	DeltaPi(i,j,k) += pqi * (PField(i,j-1,k,3) - PField(i,j,k,3))/dx[1]*dt;
                        	}else{
                                	DeltaPi(i,j,k) += pqi * (PField(i,j,k,3) - PField(i,j+1,k,3))/dx[1]*dt;
                        	}
			}// end for k
		}// end for j
	}// end for i

	// advance f
	for (int i=StartIndex[0]; i<EndIndex[0]; ++i)
	{
                for (int j=StartIndex[1]; j<EndIndex[1]; ++j)
		{
			for (int k=StartIndex[2]; k<EndIndex[2]; ++k)
			{
				PField(i,j,k,2) += DeltaPe(i,j,k);
				PField(i,j,k,3) += DeltaPi(i,j,k);
			} // end for k
                }// end for j
        }// end for i

	SetBoundaryValue(cart, PField);

}

void Solver::SetBoundaryValue(Cart cart, Array& P)
{// Set values in the ghost zones for each patch
	cart.apply(P, NumGhost, cart.GlobalDim);

}

void Solver::Setdt(double dt_input)
{ // set dt for evolution
	dt = dt_input;
}

