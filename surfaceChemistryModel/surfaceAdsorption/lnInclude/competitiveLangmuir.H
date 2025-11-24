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
    Foam::competitiveLangmuirAdsorption

Description
    constant adsorption rate given by user -> 
    adsorptionConstant_[Name of specie]
    {
	K   ...;  // WARNING : K (bar⁻1)
    }

SourceFiles
    competitiveLangmuirAdsorption.C

\*---------------------------------------------------------------------------*/

#ifndef competitiveLangmuirAdsorption_H
#define competitiveLangmuirAdsorption_H

#include "dictionary.H"
#include "scalarField.H"
#include "basicSurfaceAdsorption.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class competitiveLangmuirAdsorptionModel Declaration
\*---------------------------------------------------------------------------*/

class competitiveLangmuirAdsorption:
	public basicSurfaceAdsorption
{
    // Private Member Functions
        //- Construct as copy (not implemented)
        competitiveLangmuirAdsorption(const competitiveLangmuirAdsorption&);
        //- No copy assignment
        void operator=(const competitiveLangmuirAdsorption&) = delete;
public:
	TypeName("competitiveLangmuir");
	competitiveLangmuirAdsorption(const dictionary& adsProperties);
	//-Destructor
	virtual ~competitiveLangmuirAdsorption();
	// adsorptionReactionRateConstant
	virtual scalarField adsorptionMethod
	(
		scalarField  c,
		const scalar T
	) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
