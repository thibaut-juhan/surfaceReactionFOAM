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

#include "basicSurfaceAdsorption.H"
/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug     (basicSurfaceAdsorption, 0);
    defineRunTimeSelectionTable(basicSurfaceAdsorption, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::basicSurfaceAdsorption::basicSurfaceAdsorption
(
	const dictionary& adsProperties
)
:adsorptionProperties_(adsProperties)
{
	List<word> speciesAdsorbTemp(adsProperties.lookup("adsorbedSpecies"));
	List<word> speciesProductTemp(adsProperties.lookup("speciesProduct"));
	
	speciesAdsorbed_ = speciesAdsorbTemp;
	speciesProduct_  = speciesProductTemp;
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::basicSurfaceAdsorption::~basicSurfaceAdsorption()
{}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //
Foam::autoPtr<Foam::basicSurfaceAdsorption> Foam::basicSurfaceAdsorption:: New
(
 	const dictionary&   adsPropertiesDict
)
{
    const word& mechType(adsPropertiesDict.get<word>("adsorptionRate") );
    Info << "Selecting adsorption model : " << mechType << endl;
    auto* ctorPtr = dictionaryConstructorTable(mechType);
    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            adsPropertiesDict,
            "mechanism",
            mechType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<basicSurfaceAdsorption>( ctorPtr(adsPropertiesDict) );
}


// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //

Foam::List<Foam::scalar> Foam::basicSurfaceAdsorption:: adsorptionConstant() const
{
	List<scalar> K(speciesAdsorbed_.size());
	for(int i = 0;i < speciesAdsorbed_.size(); i++)
	{
		K[i] = adsorptionProperties_.subDict( "adsorptionRate_" + speciesAdsorbed_[i]).getScalar("K");
	}
	return K;
}

Foam::List<Foam::scalar> Foam::basicSurfaceAdsorption::exponentAds() const
{
	List<scalar> exp(speciesAdsorbed_.size());
	for(int i = 0;i < speciesAdsorbed_.size(); i++)
	{
		exp[i] = adsorptionProperties_.subDict("adsorptionRate_" + speciesAdsorbed_[i]).getScalar("exp");
	}

	return exp;
}



Foam::scalarField Foam::basicSurfaceAdsorption:: adsorptionMethod
(
	scalarField  c,
	const scalar T	
) const
{
	scalarField theta_i(speciesAdsorbed_.size());
	NotImplemented;
	return theta_i;
}


// ************************************************************************* //


