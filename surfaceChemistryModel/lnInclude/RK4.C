/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "RK4.H"
#include "addToRunTimeSelectionTable.H"

/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(RK4, 0);
    addToRunTimeSelectionTable 
    (
    	basicSurfaceChemistrySolver,
	RK4,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::RK4::RK4(const dictionary& solverProperties)
:basicSurfaceChemistrySolver(solverProperties)
{
 
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::RK4::~RK4()
{}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //
void Foam::RK4::solve
(
	basicSurfaceReactionMechanism* pReaction,
     	scalar  T,
     	scalar  deltaT, 
     	scalarField   theta_0,
     	scalarField&  theta
) const
{
	scalarField k1(theta_0.size(),0.);
	scalarField k2(theta_0.size(),0.);
	scalarField k3(theta_0.size(),0.);
	scalarField k4(theta_0.size(),0.);

	scalarField f(theta_0.size(),0.);
	scalarField R(pReaction->speciesProduct().size(),0.);
	PtrList<scalarField> coeffStochio = pReaction->stochiometricCoeff();

	scalarRectangularMatrix A(coeffStochio.size(),coeffStochio[0].size());
	//---- REMPLIT LA MATRICE -------//
	for(int i = 0;i< coeffStochio.size();i++)
	{
		for(int j = 0; j < coeffStochio[i].size();j++)
		{
			A(i,j) = coeffStochio[i][j];
		}
	}
	//-----------------------------//
	
	//- calcul de k1
	R    = pReaction->surfaceReactionRate(theta_0);
	f    = 1.0/pReaction->gamma() * A *R;
	k1   = f;

	//- calcul de k2
	R     = pReaction->surfaceReactionRate(theta_0 + k1*deltaT*0.5);
	f     = 1.0/pReaction->gamma() * A * R;
	k2    = f;

	//- calcul de k3:
	R     = pReaction->surfaceReactionRate(theta_0 + k2*deltaT*0.5);
	f     = 1.0/pReaction->gamma() * A * R;
	k3    = f;
	
	//- calcul de k4:
	R     = pReaction->surfaceReactionRate(theta_0 + k3*deltaT);
	f     = 1.0/pReaction->gamma() * A * R;
	k3    = f;

	theta = theta_0 + 0.17*deltaT*(k1 + 2.*k2 + 2.*k3 + k4);
} 

// ************************************************************************* //
