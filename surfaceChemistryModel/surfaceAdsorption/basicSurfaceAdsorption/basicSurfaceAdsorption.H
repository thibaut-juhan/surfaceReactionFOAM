/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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

Class
    Foam::basicSurfaceAdsorption

Description
    Base class for adsorption

SourceFiles
    basicSurfaceAdsorption.C

\*---------------------------------------------------------------------------*/

#ifndef basicSurfaceAdsorption_H
#define basicSurfaceAdsorption_H

#include "dictionary.H"
#include "scalarField.H"
#include "runTimeSelectionTables.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class basicSurfaceAdsorptionModel Declaration
\*---------------------------------------------------------------------------*/

class basicSurfaceAdsorption
{
    // Private Member Functions
        //- Construct as copy (not implemented)
        basicSurfaceAdsorption(const basicSurfaceAdsorption&);
        //- No copy assignment
        void operator=(const basicSurfaceAdsorption&) = delete;

protected:
	List<word>    speciesAdsorbed_;
	List<word>    speciesProduct_;
	dictionary    adsorptionProperties_; // dictionaire contenant les constantes
public:

	TypeName("basicSurfaceAdsorption");

	//- RunTime selector
	declareRunTimeSelectionTable
	(
		autoPtr,
		basicSurfaceAdsorption,
		dictionary,
		(
			const dictionary& adsPropertiesDict
		),
		(adsPropertiesDict)
	);
	
	//-selector
	static autoPtr<basicSurfaceAdsorption> New
	(
		const dictionary&   adsPropertiesDict
	);
	
	inline List<word> speciesProduct() const
	{
		return speciesProduct_;
	}
	inline List<word> speciesAdsorbed() const
	{
		return speciesAdsorbed_;
	}

	//-Constructor
	basicSurfaceAdsorption(const dictionary& adsProperties);
	//-Destructor
	virtual ~basicSurfaceAdsorption();
	// adsorptionReactionRateConstant
	List<scalar> adsorptionConstant() const;
	List<scalar> exponentAds()        const;
	virtual scalarField  adsorptionMethod
	(
		scalarField c,
		const scalar T
	) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
