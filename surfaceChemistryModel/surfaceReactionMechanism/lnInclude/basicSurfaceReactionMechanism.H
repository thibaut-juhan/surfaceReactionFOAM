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
    Foam::basicSurfaceReactionMechanismModel

Description
    Base class for chemistry surface reaction model

SourceFiles
    basicSurfaceReactionMechanism.C

\*---------------------------------------------------------------------------*/

#ifndef basicSurfaceReactionMechanism_H
#define basicSurfaceReactionMechanism_H

#include "dictionary.H"
#include "basicSurfaceAdsorption.H"
#include "scalarField.H"
#include "runTimeSelectionTables.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     class basicSurfaceReactionMechanismModel Declaration
\*---------------------------------------------------------------------------*/

class basicSurfaceReactionMechanism : public basicSurfaceAdsorption
{
    // Private Member Functions
        //- Construct as copy (not implemented)
        basicSurfaceReactionMechanism(const basicSurfaceReactionMechanism&);
        //- No copy assignment
        void operator=(const basicSurfaceReactionMechanism&) = delete;

protected:
	// attributs: 
	List<word>    speciesRegen_;        // especes regen dans le mecanisme
	scalar        gamma_;               // Nombre de site (mol/m²)
	scalar        I_;
	scalar        m_;
	word          inertSpecie_;
public:

	TypeName("basicSurfaceReactionMechanism");

	//- RunTime selector
	declareRunTimeSelectionTable
	(
		autoPtr,
		basicSurfaceReactionMechanism,
		dictionary,
		(
			const dictionary& adsPropertiesDict
		),
		(adsPropertiesDict)
	);

	//-selector
	static autoPtr<basicSurfaceReactionMechanism> New
	(
		const dictionary&   adsPropertiesDict
	);
	
	//-Constructor
	basicSurfaceReactionMechanism(const dictionary& adsProperties);
	//-Destructor
	virtual ~basicSurfaceReactionMechanism();
	//- Member functions
	//- accesseur : 
	
	inline scalar gamma() const
	{
		return gamma_;
	}
	
	inline scalar massCatalyst() const
	{
		return m_;
	}

	inline scalar I() const
	{
		return I_;
	}

	inline word inertSpecie() const
	{
		return inertSpecie_;
	}
	
	inline List<word> speciesRegen() const
	{
		return speciesRegen_;
	}

	PtrList<scalarField>  exponent()                     const;
	PtrList<scalarField>  stochiometricCoeff()           const;
	List<scalar>          reactionRateConstant()         const;
	List<scalar>          lightIntensityRate()           const;

	PtrList<scalarField>  derivatives(scalarField theta) const;
	// Calcul la vitesse de réaction en fonction du mécanisme	
	virtual scalarField surfaceReactionRate
	(
		scalarField theta
	) const;

	// scalar globalReactionRateConstant    (const scalar T) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
