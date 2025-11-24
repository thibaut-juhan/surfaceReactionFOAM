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

#include "LangmuirHinshelwoodMechanism.H"
#include "addToRunTimeSelectionTable.H"

/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(LangmuirHinshelwoodMechanism, 0);    	
    addToRunTimeSelectionTable 
    (
    	basicSurfaceReactionMechanism,
	LangmuirHinshelwoodMechanism,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::LangmuirHinshelwoodMechanism::LangmuirHinshelwoodMechanism(const dictionary& adsProperties):
	basicSurfaceReactionMechanism(adsProperties)
{	
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::LangmuirHinshelwoodMechanism::~LangmuirHinshelwoodMechanism()
{
}

Foam::scalarField Foam::LangmuirHinshelwoodMechanism:: surfaceReactionRate
(
	scalarField        theta
) const
{
	scalarField   Ri(this->speciesProduct().size(),0.);
	List<scalar>  k (Ri.size());
	PtrList<scalarField> exposant(theta.size());
	for(int i = 0;i<exposant.size();i++)
	{
		exposant.set(i,new scalarField(Ri.size(),0.));
	}
	exposant = this->exponent();
	k        = this->reactionRateConstant();
	for(int i = 0;i<Ri.size();i++) // espece produite
	{
		Ri[i] = 1.;
		for(int j = 0;j < theta.size();j++) // espece adsorbee
		{
			Ri[i] *= pow(theta[j],exposant[j][i]);
		}
		Ri[i] *= k[i];
	}

	return Ri;
}

/*
Foam::PtrList<scalarField> Foam::LangmuirHinshelwoodMechanism:: derivatives
(
 	scalarField theta;
) const
{
	scalarField theta_copy(theta.size());
	theta_copy = swap(theta[0],theta[1]); // swap les valeurs des theta

	scalarField dfdtheta (this->speciesAdsorbed().size());
	for(int i = 0;i<dftheta.size();i++);
	{
		dfdtheta.set(i,new scalarField(this->speciesProduct().size(),0));
	}

	for(int i = 0;i<dfdtheta.size();i++) // parcours les especes produites
	{
		for(int j = 0;j<dfdtheta[i].size();j++) // parous les theta
		{
			dfdtheta[i][j] = this->exponent()[i][j]*pow(theta[i],
					this->exponent()[i][j]-1);
		}
	}
}
*/

// ************************************************************************* //
