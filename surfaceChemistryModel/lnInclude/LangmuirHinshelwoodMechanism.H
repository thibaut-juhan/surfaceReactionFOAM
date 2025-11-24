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
    Foam::LangmuirHinshelwoodMechanismModel

Description
	Langmuir-Hinshelwood Mechanism:
	A(g) + *   <-> A(s)
	B(g) + *   <-> B(s)
	A(s) + B(s) -> P(g)

SourceFiles
    LangmuirHinshelwoodMechanismModel.C

\*---------------------------------------------------------------------------*/

#ifndef LangmuirHinshelwoodMechanismModel_H
#define LangmuirHinshelwoodMechanismModel_H

#include "basicSurfaceReactionMechanism.H"
#include "basicSurfaceAdsorption.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class LangmuirHinshelwoodMechanismModel Declaration
\*---------------------------------------------------------------------------*/

class LangmuirHinshelwoodMechanism
:
    public basicSurfaceReactionMechanism
{
    // Private Member Functions

        //- Construct as copy (not implemented)
        LangmuirHinshelwoodMechanism(const LangmuirHinshelwoodMechanism&);

        //- No copy assignment
        void operator=(const LangmuirHinshelwoodMechanism&) = delete;
public:
	TypeName("LangmuirHinshelwood");
	LangmuirHinshelwoodMechanism(const dictionary& adsProperties);
	virtual ~LangmuirHinshelwoodMechanism();
	// virtual PtrList<scalarField> derivatives(scalarField theta) const;
	virtual scalarField surfaceReactionRate
	(
		scalarField        theta
	) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
