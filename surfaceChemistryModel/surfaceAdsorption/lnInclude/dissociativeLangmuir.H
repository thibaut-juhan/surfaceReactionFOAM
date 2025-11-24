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
    Foam::dissociativeLangmuirAdsorption

Description
    constant adsorption rate given by user -> 
    adsorptionConstant_[Name of specie]
    {
	K   ...;  // WARNING : K (bar⁻1)
    }

SourceFiles
    dissociativeLangmuirAdsorption.C

\*---------------------------------------------------------------------------*/

#ifndef dissociativeLangmuirAdsorption_H
#define dissociativeLangmuirAdsorption_H

#include "dictionary.H"
#include "scalarField.H"
#include "basicSurfaceAdsorption.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class dissociativeLangmuirAdsorptionModel Declaration
\*---------------------------------------------------------------------------*/

class dissociativeLangmuirAdsorption:
	public basicSurfaceAdsorption
{
    // Private Member Functions
        //- Construct as copy (not implemented)
        dissociativeLangmuirAdsorption(const dissociativeLangmuirAdsorption&);
        //- No copy assignment
        void operator=(const dissociativeLangmuirAdsorption&) = delete;
public:
	TypeName("dissociativeLangmuir");
	dissociativeLangmuirAdsorption(const dictionary& adsProperties);
	//-Destructor
	virtual ~dissociativeLangmuirAdsorption();
	// adsorptionReactionRateConstant
	virtual scalar adsorptionMethod
	(
	 	word  specieA,
		word  specieB,
		const scalar C_A,
		const scalar C_B,
		const scalar T
	) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
