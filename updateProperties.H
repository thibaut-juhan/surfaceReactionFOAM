{		
	//----------------------- UPDATE PROPERTIES --------------------- //
	
	Cp    = thermo.Cp();
	mu    = thermo.mu();
	kappa = thermo.kappa();
	rho   = thermo.rho();
	Di    = diffusivityModel.D();     // prend deja en compte la CL;

	// ---- ENTHALPIE SPECIFIQUE DE L'ESPECE I ---- //
    	for ( int i = 0 ; i < h_i.size() ; i++)
    	{	
		for( int j = 0 ; j < h_i[i].size(); j++)
		{
			h_i[i][j] = thermo.composition().Hs(i,p[j],T[j]);
		}	
	}
	//---- CONDITION AUX LIMITES --//
    	forAll(mesh.boundaryMesh(),patchI)
    	{
		const word  namePatchI = mesh.boundaryMesh().names()[patchI];
		const label patchID    = mesh.boundaryMesh().findPatchID(namePatchI);
	
		fvPatchScalarField  TPatch     = T.boundaryField()[patchID];
		fvPatchScalarField  pPatch     = p.boundaryField()[patchID];
		fvPatchScalarField& CpPatch    = Cp.boundaryFieldRef()[patchID];
		fvPatchScalarField& muPatch    = mu.boundaryFieldRef()[patchID];
		fvPatchScalarField& kappaPatch = kappa.boundaryFieldRef()[patchID];
		fvPatchScalarField& rhoPatch   = rho.boundaryFieldRef()[patchID];

		kappaPatch = thermo.kappa(patchID);
		muPatch    = thermo.mu(patchID);
		rhoPatch   = thermo.rho(patchID);
		CpPatch    = thermo.Cp(pPatch,TPatch,patchID);

    		for ( int i = 0 ; i < h_i.size() ; i++)
    		{	
			fvPatchScalarField& hiPatch = h_i[i].boundaryFieldRef()[patchID];
			for( int j = 0 ; j < hiPatch.size(); j++)
			{
				hiPatch[j] = thermo.composition().Hs(i,pPatch[j],TPatch[j]);
			}
		}

	}

	if(runTime.write())
	{
		forAll(Di,i)
		{
			Di[i].write();
		}
	}
}
