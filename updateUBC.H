//-------------------- MODIFIE LA CONDITION AU LIMITE SUR CATALYTIC WALL --------------//
const label patchID               = mesh.boundaryMesh().findPatchID(chemistry.namePatch()); 
const fvPatchScalarField rhoPatch = rho.boundaryField()[patchID];
scalarField sumRRi(U.boundaryField()[patchID].size());
fvPatchVectorField& Upatch = U.boundaryFieldRef()[patchID];
vectorField normalFace     = mesh.Sf().boundaryField()[patchID]/(mesh.magSf().boundaryField()[patchID]);
scalarField deltaN         = 1./mesh.deltaCoeffs().boundaryField()[patchID];

if(U.boundaryField()[patchID].type() == fixedValueFvPatchVectorField::typeName)
{
	forAll(rhoPatch,faceI)
	{
		sumRRi[faceI] *= 0.;
		for(int i = 0;i<Y.size();i++)
		{	
			fvPatchScalarField  YiPatch    = Y[i].boundaryField()[patchID];
			fvPatchScalarField& RRiPatchI  =  RR_i[i].boundaryFieldRef()[patchID];
			
			RRiPatchI[faceI] *= fTau;	
			sumRRi[faceI]    += RRiPatchI[faceI];
		}
		
		// parcours le vecteur U :
		for(int j = 0;j<normalFace[faceI].size();j++)
		{
			if(normalFace[faceI][j] > 1e-10) // composante normal
			{
				Upatch[faceI][j] = 1.0/rhoPatch[faceI] * sumRRi[faceI];
			}
			else // sinon fixe la vitesse = 0 le long de la paroi
			{
				Upatch[faceI][j] = 0.0;
			}
		}

	}
}
