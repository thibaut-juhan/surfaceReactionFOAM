/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

#include "basicSurfaceReactionMechanism.H"
/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(basicSurfaceReactionMechanism, 0);
    defineRunTimeSelectionTable(basicSurfaceReactionMechanism, dictionary); 
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::basicSurfaceReactionMechanism::basicSurfaceReactionMechanism(const dictionary& adsProperties):basicSurfaceAdsorption(adsProperties)
{ 
	gamma_ = adsProperties.get<scalar>("gamma");
	I_     = adsProperties.subDict("lightIntensity").get<scalar>("I");
	m_     = adsProperties.get<scalar>("massCatalyst");
	inertSpecie_ = adsProperties.get<word>("inertSpecie");
	//-specie product
	List<word> speciesRegenTemp(adsProperties.lookup("speciesRegen"));
	speciesRegen_   = speciesRegenTemp;
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::basicSurfaceReactionMechanism::~basicSurfaceReactionMechanism()
{}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //
Foam::autoPtr<Foam::basicSurfaceReactionMechanism> Foam::basicSurfaceReactionMechanism:: New
(
 	const dictionary&   adsPropertiesDict
)
{
    const word& mechType(adsPropertiesDict.get<word>("mechanism"));
    Info << "Selecting surface reaction mechanism : " << mechType << endl;
    auto* ctorPtr = dictionaryConstructorTable(mechType);
    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            adsPropertiesDict,
            "mechanism",
            mechType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }
    return autoPtr<basicSurfaceReactionMechanism>( ctorPtr(adsPropertiesDict) );
}


// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //
Foam::PtrList<Foam::scalarField> Foam::basicSurfaceReactionMechanism::exponent
(	
) const
{
	PtrList<scalarField> exp(this->speciesAdsorbed().size()); // colonne
	for(int i = 0;i<exp.size();i++) 
	{
		exp.set( i,new scalarField(this->speciesProduct().size(),0.) ); // ligne
	}

	for(int i = 0;i<exp.size();i++)
	{
		for(int j = 0;j<exp[i].size();j++)
		{
			exp[i][j] = adsorptionProperties_.subDict
				("adsorptionRate_" + speciesProduct_[j]).getScalar
				("exp_" + this->speciesAdsorbed()[i]);
		}
	}

	return exp;
}

Foam::PtrList<Foam::scalarField> Foam::basicSurfaceReactionMechanism::stochiometricCoeff
(	
) const
{
	PtrList<scalarField> coeff(this->speciesAdsorbed().size()); // colonne
	for(int i = 0;i<coeff.size();i++) 
	{
		coeff.set( i,new scalarField(this->speciesProduct().size(),0.) ); // ligne
	}

	for(int i = 0;i<coeff.size();i++)
	{
		for(int j = 0;j<coeff[i].size();j++)
		{
			coeff[i][j] = adsorptionProperties_.subDict
				("adsorptionRate_" + speciesProduct_[j]).getScalar
				("stochiometricCoeff_" + this->speciesAdsorbed()[i]);
		}
	}

	return coeff;
}

Foam::List<Foam::scalar> Foam::basicSurfaceReactionMechanism::lightIntensityRate
(
) const
{
	List<scalar> alpha(speciesProduct_.size());
	for(int i = 0;i<alpha.size();i++)
	{
		alpha[i] = adsorptionProperties_.subDict
			("adsorptionRate_" + speciesProduct_[i]).getScalar("alpha");
	}

	return alpha;
}

Foam::List<Foam::scalar> Foam::basicSurfaceReactionMechanism::reactionRateConstant
(	
) const
{
	List<scalar> k(this->speciesProduct().size());
	for(int i = 0;i<k.size();i++) // produit
	{
		k[i] =  adsorptionProperties_.subDict
				("adsorptionRate_" + speciesProduct_[i]).getScalar("k");
		k[i] = k[i]* pow(this->I(),this->lightIntensityRate()[i]);
	}

	return k; 
}

/*Foam::scalar Foam::basicSurfaceReactionMechanism:: globalReactionRateConstant
(	
	const scalar T
) const
{
	scalar K(this->adsorptionProperties_.subDict("globalReaction").getScalar("k"));
	return K*pow(this->I(),this->alpha());
}
*/

Foam::scalarField Foam::basicSurfaceReactionMechanism:: surfaceReactionRate
(
	scalarField  theta
) const
{
	scalarField r(speciesProduct_.size());
	NotImplemented;
	return r; // valeur par defaut
}


Foam::PtrList<Foam::scalarField> Foam::basicSurfaceReactionMechanism:: derivatives
(
	scalarField theta
) const
{
	PtrList<scalarField> dfdx(this->speciesProduct().size());
	for(int i = 0;i<dfdx.size();i++)
	{
		dfdx.set(i,new scalarField(this->speciesAdsorbed().size(),0.0));
	}

	PtrList<scalarField> exp = this->exponent();
	List<scalar>         k   = this->reactionRateConstant();
	//---- JACOBIENNE POUR UNE ADSORPTION COMPETITIVE	
	for (int i = 0; i < dfdx.size(); i++) // ligne -> produit
	{
		for(int j = 0; j < dfdx[i].size();j++) // colonne -> réactif
		{
			if(j == 0) // 1ere espece adsorbee
			{
				if(exp[j][i] == 0.)
				{
					dfdx[i][j] = 0.;
				}
				else
				{
					dfdx[i][j] = k[i]*exp[j][i]*pow(theta[j],exp[j][i]-1)*
						pow(theta[j+1],exp[j+1][i]);
				}
			}
			else // 2eme espece adsorbee
			{
				
				if(exp[j][i] == 0.)
				{
					dfdx[i][j] = 0.;
				}
				else
				{
					dfdx[i][j] = k[i]*exp[j][i]*pow(theta[j],exp[j][i]-1)*
						pow(theta[j-1],exp[j-1][i]); 
				}
			}
		}
	}

	return dfdx;
}


// ************************************************************************* //


