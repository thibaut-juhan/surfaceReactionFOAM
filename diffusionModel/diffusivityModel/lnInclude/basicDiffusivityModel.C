/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2015-2021 OpenCFD Ltd.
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

#include "basicDiffusivityModel.H"

namespace Foam
{
	defineTypeNameAndDebug (basicDiffusivityModel,0);
	defineRunTimeSelectionTable(basicDiffusivityModel,dictionary);
}

// constructeur
Foam::basicDiffusivityModel::basicDiffusivityModel
(
		Foam::volScalarField& T,
		Foam::volScalarField& p,
		Foam::PtrList<Foam::volScalarField>& Y,
		Foam::List<Foam::scalar>&  W,
		Foam::dictionary&     specieDict
):T_(T),p_(p),Y_(Y),W_(W),specieDict_(specieDict)
{
}

Foam::autoPtr<Foam::basicDiffusivityModel> Foam::basicDiffusivityModel:: New
(
 	Foam::volScalarField& T,
	Foam::volScalarField& p,
	Foam::PtrList<Foam::volScalarField>& Y,
	Foam::List<Foam::scalar>&  W,
        Foam::dictionary& speciesDict
)
{
    const Foam::word& mechType(speciesDict.get<word>("diffusivityModel") );
    Foam::Info << "Selecting diffusivity model : " << mechType << endl;
    auto* ctorPtr = dictionaryConstructorTable(mechType);
    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            speciesDict,
            "mechanism",
            mechType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return Foam::autoPtr<Foam::basicDiffusivityModel>(ctorPtr(T,p,Y,W,speciesDict));
}

// *************************************************** //

// coefficient de diffusion pour le domaine
Foam::PtrList<Foam::volScalarField> Foam::basicDiffusivityModel:: D() const
{
	PtrList<Foam::volScalarField> nullPtr;
	return nullPtr;
}

// Wmean:
Foam::volScalarField Foam::basicDiffusivityModel:: Wmean() const
{
	const fvMesh& mesh = T_.mesh();
	scalar temp(0.);
	volScalarField Wmean
	(
		IOobject
		(
			"Dtemp",
			mesh.time().timeName(),
			mesh,
	 		IOobject::NO_READ,
			IOobject::NO_WRITE
		),
		mesh,
	 	dimensionedScalar(dimensionSet(0,0,0,0,0,0,0),Zero)
	);
	
	forAll(Wmean,cellI)
	{	
		temp *= 0.;
		for(int i = 0 ; i < W_.size(); i++)
		{
			temp += Y_[i][cellI]/W_[i];
		}
		Wmean[cellI] = 1./temp;
	}

	temp = 0.;
	// condition aux limites:
	forAll(T_.boundaryField(),patchI)
	{
		fvPatchScalarField& WmeanPatch = Wmean.boundaryFieldRef()[patchI];
		forAll(WmeanPatch,faceI)
		{
			temp *= 0.;
			for(int i = 0; i < W_.size(); i++)
			{
				fvPatchScalarField YiPatch = Y_[i].boundaryField()[patchI];
				temp += YiPatch[faceI]/W_[i];
			}
			WmeanPatch[faceI] = 1./temp;
		}
	}

	return Wmean;
}
