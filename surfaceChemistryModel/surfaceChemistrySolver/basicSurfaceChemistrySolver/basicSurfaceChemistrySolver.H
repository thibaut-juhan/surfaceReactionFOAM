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

Class
    Foam::basicSurfaceChemistrySolver

Description
    An abstract base class for solving chemistry

SourceFiles
    basicSurfaceChemistrySolver.C

\*---------------------------------------------------------------------------*/

#ifndef basicSurfaceChemistrySolver_H
#define basicSurfaceChemistrySolver_H

#include "IOdictionary.H"
#include "scalarField.H"
#include "runTimeSelectionTables.H"
#include "basicSurfaceReactionMechanism.H"
#include "autoPtr.H"
#include "scalarField.H"
#include "scalarMatrices.H"
#include "LUscalarMatrix.H"
#include "QRMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class basicSurfaceChemistrySolver Declaration
\*---------------------------------------------------------------------------*/

class basicSurfaceChemistrySolver
{
protected:
    dictionary solverProperties_;
public:

    basicSurfaceChemistrySolver(const dictionary& solverProperties);
    virtual ~basicSurfaceChemistrySolver();

    TypeName("basicSurfaceChemistrySolver");

    //- RunTime selector
    declareRunTimeSelectionTable
    (
	autoPtr,
	basicSurfaceChemistrySolver,
	dictionary,
	( 
		const dictionary& solverProperties
        ),
	(solverProperties)
   );

   //-selector
   static autoPtr<basicSurfaceChemistrySolver> New
   (
	const dictionary& solverProperties
   );

   virtual void solve
   (
     basicSurfaceReactionMechanism* pReaction,  // Eiley/Langmuir-Hinshelwood mechanism
     scalar  T,
     scalar  deltaT,    // timestep 
     scalarField   c0,  // initial concentration field
     scalarField&  c          // concentration field
   ) const;

};

} // End namespace Foam


#endif

// ************************************************************************* //
