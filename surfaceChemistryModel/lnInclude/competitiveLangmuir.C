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

#include "competitiveLangmuir.H"
#include "addToRunTimeSelectionTable.H"
/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(competitiveLangmuirAdsorption, 0);
    addToRunTimeSelectionTable 
    (
    	basicSurfaceAdsorption,
	competitiveLangmuirAdsorption,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::competitiveLangmuirAdsorption::competitiveLangmuirAdsorption
(
	const dictionary& adsProperties
)
:basicSurfaceAdsorption(adsProperties)
{ 
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::competitiveLangmuirAdsorption::~competitiveLangmuirAdsorption()
{}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //

Foam::scalarField Foam::competitiveLangmuirAdsorption:: adsorptionMethod
(
	scalarField  c,
	const scalar T
) const
{
	scalar num(0.0);
	scalarField theta(this->speciesAdsorbed().size()); // colonne

	scalarField P    (c.size());
	List<scalar> K    = this->adsorptionConstant();
	List<scalar> exp  = this->exponentAds();
	scalar R  = 8.314;

	//------ calcul le numérateur ------//
	for(int i = 0; i<P.size(); i++)
	{
		P[i] = 1e-5*c[i]*R*T; // pression partielle -> gaz parfait
		num += pow(K[i]*P[i],exp[i]); 
	}
	
	for(int i = 0; i<theta.size(); i++)
	{
		theta[i] = pow(K[i]*P[i],exp[i])/(1. + num);
	}

	return theta;
}


// ************************************************************************* //


