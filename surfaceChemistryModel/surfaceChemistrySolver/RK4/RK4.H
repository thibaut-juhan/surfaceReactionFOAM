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
    Foam::constantAdsorption

Description
    constant adsorption rate given by user -> 
    adsorptionConstant_[Name of specie]
    {
	K   ...;  // WARNING : K (bar⁻1)
    }

SourceFiles
    constantAdsorption.C

\*---------------------------------------------------------------------------*/

#ifndef constantAdsorption_H
#define constantAdsorption_H

#include "dictionary.H"
#include "scalarField.H"
#include "basicSurfaceChemistrySolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class constantAdsorptionModel Declaration
\*---------------------------------------------------------------------------*/

class RK4 : public basicSurfaceChemistrySolver
{
        //- Construct as copy (not implemented)
        RK4(const RK4&);
        //- No copy assignment
        void operator=(const RK4&) = delete;
public:
	TypeName("RK4");
	RK4(const dictionary& solverProperties);
	//-Destructor
	virtual ~RK4();

   	virtual void solve
   	(
     		basicSurfaceReactionMechanism* pReaction,
     		scalar  T,
     		scalar  deltaT, // timestep 
     		scalarField   theta_0,  // initial surface coverage field
     		scalarField&  theta // surface coverage field
	) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
