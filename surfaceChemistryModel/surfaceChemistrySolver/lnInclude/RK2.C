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

#include "RK2.H"
#include "addToRunTimeSelectionTable.H"

/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(RK2, 0);
    addToRunTimeSelectionTable 
    (
    	basicSurfaceChemistrySolver,
	RK2,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::RK2::RK2(const dictionary& solverProperties):basicSurfaceChemistrySolver(solverProperties)
{
 
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::RK2::~RK2()
{}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //
void Foam::RK2::solve
(
     basicSurfaceReactionMechanism* pReaction,  // Eiley/Langmuir-Hinshelwood mechanism
     scalar  T,
     scalar  deltaT, // timestep 
     scalarField theta_0,  // initial surface coverage field
     scalarField&  theta // surface coverage field
) const
{
	scalarField k1(theta_0.size(),0.);
	scalarField k2(theta_0.size(),0.);
	scalarField R(pReaction->speciesProduct().size(),0.);
	scalarField f(pReaction->speciesAdsorbed().size(),0.);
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
	R  = pReaction->surfaceReactionRate(theta_0); 
	f  = 1.0/pReaction->gamma() * A * R;
	k1 = f;

	//- calcul de k2
	R  = pReaction->surfaceReactionRate(theta_0 + deltaT*k1); 
	f  = 1.0/pReaction->gamma() * A * R;
	k2 = f;

	theta = theta_0 + 0.5*deltaT*(k1+k2);
} 

// ************************************************************************* //


