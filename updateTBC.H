{
    //-------------------- MODIFIE LA CONDITION AU LIMITE SUR CATALYTIC WALL --------------//
    const label patchID              = mesh.boundaryMesh().findPatchID(chemistry.namePatch());
    fvPatchScalarField   kappaPatch  = kappa.boundaryField()[patchID];
    fvPatchScalarField&   QdotPatch  = Qdot.boundaryFieldRef() [patchID];  
    if(minTau < criterion)
    {    
    	forAll(QdotPatch,faceI)
    	{
		    QdotPatch[faceI] *= fTau;
	}
    }

    Info<<"maxValue grad = " << gMax(QdotPatch/kappaPatch) << endl;
    Info<<"minValue grad = " << gMin(QdotPatch/kappaPatch) << endl;

    if( T.boundaryField()[patchID].type() == fixedGradientFvPatchScalarField::typeName )
    {
	    fixedGradientFvPatchScalarField& Tgrad = refCast<fixedGradientFvPatchField<scalar>>(T.boundaryFieldRef()[patchID]);
	Tgrad.gradient() = 1./kappaPatch * QdotPatch;
    }
    //----------------------------------------------------------------------------------//
}	
