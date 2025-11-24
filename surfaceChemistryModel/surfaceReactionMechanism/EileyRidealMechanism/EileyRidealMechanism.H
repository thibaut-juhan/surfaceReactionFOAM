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
    Foam::EileyRidealMechanismModel

Description
    Eiley-Rideal Mechanism:
    A+* <-> A(s)
    A(s) + B(g) -> P(g)

SourceFiles
    EileyRidealMechanismModel.C

\*---------------------------------------------------------------------------*/

#ifndef EileyRidealMechanismModel_H
#define EileyRidealMechanismModel_H

#include "basicSurfaceReactionMechanism.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class EileyRidealMechanismModel Declaration
\*---------------------------------------------------------------------------*/

class EileyRidealMechanism
:
    public basicSurfaceReactionMechanism
{
    // Private Member Functions

        //- Construct as copy (not implemented)
        EileyRidealMechanism(const EileyRidealMechanism&);

        //- No copy assignment
        void operator=(const EileyRidealMechanism&) = delete;
public:
	TypeName("EileyRideal");
	EileyRidealMechanism(const dictionary& adsProperties);
	virtual ~EileyRidealMechanism();
	virtual scalarField surfaceReactionRate
	(
		scalarField  theta
	) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
