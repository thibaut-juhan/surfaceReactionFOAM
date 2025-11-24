{
    //-------------------- MODIFIE LA CONDITION AU LIMITE SUR CATALYTIC WALL --------------//
    const label patchID               = mesh.boundaryMesh().findPatchID(chemistry.namePatch());
    const fvPatchScalarField rhoPatch = rho.boundaryField()[patchID]; 
    const fvPatchVectorField UPatch   = U.boundaryField()[patchID];
    scalarField deltaN                = 1./mesh.deltaCoeffs().boundaryField()[patchID];
    vectorField normalFace            = mesh.Sf().boundaryField()[patchID]/(mesh.magSf().boundaryField()[patchID]); 
    for(int i =0; i<Y.size(); i++)
    {
	volScalarField& Yi = Y[i];
	if( Yi.boundaryField()[patchID].type() == mixedFvPatchScalarField::typeName && i!= inertIndex )
	{
		fvPatchScalarField YiPatch     = Yi.boundaryField()[patchID];
		fvPatchScalarField DiPatch     = Di[i].boundaryField()[patchID];
		fvPatchScalarField& RRiPatch   = RR_i[i].boundaryFieldRef()[patchID];
		
		if(minTau < criterion)
		{
			forAll(RRiPatch,faceI)
			{
				RRiPatch[faceI] *= fTau;
			}
		}
		
		//----- MODIFIE LES VALEURS DES PARAMETRES -----//
	    	mixedFvPatchScalarField& YMixed = refCast<mixedFvPatchField<scalar>>(Yi.boundaryFieldRef()[patchID]);	
		YMixed.refValue()      = 0.;	
		YMixed.refGrad()       = 1./(rhoPatch*DiPatch) * RRiPatch; // amortissement
		YMixed.valueFraction() = (UPatch&normalFace)*deltaN/( (UPatch&normalFace)*deltaN + DiPatch );
		//---------------------------------------------//		
	}
    }

    //------------------------- UPDATE CONDITION LIMITE POUR L'ESPECE INERTE --------------//
    forAll(mesh.boundaryMesh(),patchI)
    {
	const word  namePatchI = mesh.boundaryMesh().names()[patchI];
	const label patchID    = mesh.boundaryMesh().findPatchID(namePatchI);
    	fvPatchScalarField& YInertPatch = Y[inertIndex].boundaryFieldRef()[patchID];
    	scalarField Yt(0.0*Y[0].boundaryField()[patchID]);
	for(int i = 0;i < Y.size();i++)
	{
		if( i != inertIndex )
		{
			fvPatchScalarField  YiPatch  = Y[i].boundaryField()[patchID];
			Yt += YiPatch; 
		}
	}

	forAll(YInertPatch,faceI)
	{
		YInertPatch[faceI] = scalar(1) - Yt[faceI];
	}

    }
    //---------------------------------------------------------------------------------//
}	
