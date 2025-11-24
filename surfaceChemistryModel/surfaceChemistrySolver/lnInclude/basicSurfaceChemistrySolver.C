/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "basicSurfaceChemistrySolver.H"

// * * * * * * * * * * * * * * * * Static data  * * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(basicSurfaceChemistrySolver, 0);
    defineRunTimeSelectionTable(basicSurfaceChemistrySolver, dictionary); 
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::basicSurfaceChemistrySolver::basicSurfaceChemistrySolver(const dictionary& solverProperties):solverProperties_(solverProperties)
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::basicSurfaceChemistrySolver::~basicSurfaceChemistrySolver()
{}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::basicSurfaceChemistrySolver> Foam::basicSurfaceChemistrySolver:: New
(
	const dictionary& solverProperties
)
{
    const word& solverType(solverProperties.get<word>("solver"));
    Info << "Selecting surface chemistry solver : " << solverType << endl;
    auto* ctorPtr = dictionaryConstructorTable(solverType);
    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            solverProperties,
            "solver",
            solverType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }
    return autoPtr<basicSurfaceChemistrySolver>( ctorPtr(solverProperties) );
}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //

void Foam::basicSurfaceChemistrySolver::solve
(
     basicSurfaceReactionMechanism* pReaction,  // Eiley/Langmuir-Hinshelwood mechanism
     scalar  T,
     scalar  deltaT,    // timestep 
     scalarField   c0,  // initial concentration field
     scalarField&  c          // concentration field
) const
{
	NotImplemented;
}	



