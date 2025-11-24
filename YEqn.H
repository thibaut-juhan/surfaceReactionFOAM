#include "computeFlux.H"
tmp<fv::convectionScheme<scalar>> mvConvection
(
    fv::convectionScheme<scalar>::New
    (
        mesh,
        fields,
        phi,
        mesh.divScheme("div(phi,Yi)")
    )
);

{
    volScalarField Yt  (0.0*Y[0]);
    for(int i = 0; i < Y.size(); i++)
    {
        if (i != inertIndex )
        {    
        	volScalarField&      Yi      = Y[i];
		volScalarField&      D_mixi  = Di[i];
		
            	fvScalarMatrix YiEqn
            	(
                	  fvm::ddt(rho, Yi) 
			+ mvConvection->fvmDiv(phi, Yi)
			- fvm::laplacian(D_mixi*rho,Yi)  // flux sans correction
             		==
			- fvm::div(Jc,Yi,"div(Jc,Yi)")   // flux corrigé
			+ RR_i[i]
              		+ fvOptions(rho, Yi)
            	);

            	YiEqn.relax();
            	fvOptions.constrain(YiEqn);
            	YiEqn.solve(mesh.solver("Yi"));
            	fvOptions.correct(Yi);
            	Yi.max(0.); // assure que Yi>0
            	Yt += Yi;
        }
    }

    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].max(0.); 

    /*
    //-----  AFTER RESOLVING -> PRINT BC : ----//
    const label patchID               = mesh.boundaryMesh().findPatchID(chemistry.namePatch());
    const fvPatchScalarField rhoPatch = rho.boundaryField()[patchID]; 
    const fvPatchVectorField UPatch   = U.boundaryField()[patchID];
    scalarField deltaN                = 1./mesh.deltaCoeffs().boundaryField()[patchID];
    vectorField normalFace            = mesh.Sf().boundaryField()[patchID]/(mesh.magSf().boundaryField()[patchID]);
    for(int i =0; i<Y.size(); i++)
    {
	fvPatchScalarField YiPatch = Y[i].boundaryField()[patchID];
	if(Y[i].name() == "CO2")
	{
		forAll(YiPatch,faceI)
		{
			const scalar x    = mesh.boundaryMesh()[patchID].faceCentres()[faceI].x();
			const scalar y    = mesh.boundaryMesh()[patchID].faceCentres()[faceI].y();	
			if( mag(x) <= chemistry.catalyticLength() && mag(y) <= chemistry.catalyticLength() )
			{
				Pout << "Yi = " << YiPatch[faceI] << endl;
			}
		}
	}
    }
    //-------------------------------------//
    */
}
