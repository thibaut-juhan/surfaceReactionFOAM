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

#include "implicit.H"
#include "ListListOps.H"
#include "addToRunTimeSelectionTable.H"

/* * * * * * * * * * * * * * * private static data * * * * * * * * * * * * * */

namespace Foam
{
    defineTypeNameAndDebug(implicit, 0);
    addToRunTimeSelectionTable 
    (
    	basicSurfaceChemistrySolver,
	implicit,
	dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::implicit::implicit(const dictionary& solverProperties)
:basicSurfaceChemistrySolver(solverProperties)
{
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::implicit::~implicit()
{}

// * * * * * * * * * * * * * * * * Members  * * * * * * * * * * * * * * * //
void Foam::implicit::solve
(
	basicSurfaceReactionMechanism* pReaction,
     	scalar T,
     	scalar deltaT,
     	scalarField theta_0,
	scalarField& theta
) const
{
	//--------------- METHODE IMPLICITE --------------//
	// Pour un systeme d'equations differentielles -> 
	// necessite la définition de la matrice JACOBIENNE
	// 		METHODE DE NEWTON-RAPHSON 
	// theta^(n+1) - dt/gamma g(theta^(n+1)) - theta^n = 0 -> f(theta_n+1) = 0
	// theta^(n+1)_(k+1) = theta^(n+1)_(k) - J⁻1(f)*f(theta^(n+1)_(k))
	//-----------------------------------------------//	
	PtrList<scalarField> coeffSto = pReaction->stochiometricCoeff(); // matrice des coeff stochio
	PtrList<scalarField> drdtheta = pReaction->derivatives(theta_0); // Jacobienne(R)

	scalarField Ri                = pReaction->surfaceReactionRate(theta_0);
	scalarField theta_k(theta_0.size());
	theta_k = theta_0; // initialise le calcul
	
	scalar criterion(0.);
	scalarRectangularMatrix A(coeffSto.size(),coeffSto[0].size()); // Coeff stochiometrique
	scalarRectangularMatrix J(drdtheta.size(),drdtheta[0].size()); // jacobienne de R

	scalarSquareMatrix I(theta.size(), 0.);    // Matrice Identité
	scalarSquareMatrix jacob(theta.size(),0.); // Jacobienne de f	
	scalarField f(theta.size());
	scalarField fTemp(theta.size());
	//----------- remplit les matrices / vecteurs --------------- // 
	for(int i = 0;i< coeffSto.size();i++)
	{
		for(int j = 0; j < coeffSto[i].size();j++)
		{
			A(i,j) = coeffSto[i][j];
		}
	}
	for(int i = 0;i< drdtheta.size();i++)
	{
		for(int j = 0; j < drdtheta[i].size();j++)
		{
			J(i,j) = drdtheta[i][j];
		}
	}
	for(int i = 0; i < theta.size();i++)
	{
		I(i,i) = 1;
	}
	//---------------------------------------------- // 
	
	//------ initialise la jacobienne + fonction f -----//
	// condition initiale theta_n+1,k=0 = theta_n
	f     = theta_k - theta_0 - deltaT/pReaction->gamma()*A*Ri;
	jacob = I - deltaT/pReaction->gamma()*A*J;
	QRMatrix<scalarSquareMatrix> invJacob(jacob,
			Foam::QRMatrix<scalarSquareMatrix>::modes::FULL,
			Foam::QRMatrix<scalarSquareMatrix>::outputs::BOTH_QR,
			Foam::QRMatrix<scalarSquareMatrix>::pivoting::TRUE);
	// ----------------------------------------------- //	
	do
	{
		fTemp = invJacob.inv()*f;
		theta = theta_k - fTemp;
		// recalcul la jacobienne + vitesse de production R: 	
		//---- redefinition de J -----//	
		PtrList<scalarField> drdtheta = pReaction->derivatives(theta);
		for(int i = 0;i< drdtheta.size();i++)
		{
			for(int j = 0; j < drdtheta[i].size();j++)
			{
				J(i,j) = drdtheta[i][j];
			}
		}
		Ri = pReaction->surfaceReactionRate(theta);
		//--------------------------//	
		jacob    = I - deltaT/pReaction->gamma()*A*J;
		QRMatrix<scalarSquareMatrix> invJacob(jacob,
				Foam::QRMatrix<scalarSquareMatrix>::modes::FULL,
				Foam::QRMatrix<scalarSquareMatrix>::outputs::BOTH_QR,
				Foam::QRMatrix<scalarSquareMatrix>::pivoting::TRUE);
		// recalcule f pour l'itération suivante
		f         = theta - theta_0 - deltaT/pReaction->gamma() * A * Ri;
		criterion = max(theta_k - theta);
		theta_k   = theta;
	}while( criterion > 1e-15 );

}
// ************************************************************************* //


