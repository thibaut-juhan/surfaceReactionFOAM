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

#include "dissociativeLangmuir.H"
#include "addToRunTimeSelectionTable.H"
/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(dissociativeLangmuirAdsorption, 0);
    addToRunTimeSelectionTable 
    (
    	basicSurfaceAdsorption,
	dissociativeLangmuirAdsorption,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dissociativeLangmuirAdsorption::dissociativeLangmuirAdsorption
(
	const dictionary& adsProperties,
	const word&       specieName	
)
:basicSurfaceAdsorption(adsProperties,specieName)
{ 
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dissociativeLangmuirAdsorption::~dissociativeLangmuirAdsorption()
{}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //

Foam::scalar Foam::dissociativeLangmuirAdsorption:: adsorptionMethod
(
	word nameSpecieB, 
	const scalar C_A,
	const scalar C_B,
	const scalar T
) const
{
	scalar theta(0.);
	scalar R   = 8.314;
	scalar PA  = 1e-5*C_A*T*R;
	scalar PB  = 1e-5*C_B*T*R;
	scalar exp = this->exponent(nameSpecieA);
	scalar KB  = this->adsorptionReactionRateConstant(nameSpecieB,T);
	scalar KA  = this->adsorptionReactionRateConstant(nameSpecieA,T);
	theta      = pow(KA*PA,exp)/(1.+pow(KA*PA,exp)); // surface coverage
	return theta;
}


// ************************************************************************* //


