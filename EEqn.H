{
    // *********************** AJOUT ************************* //	    
    if(switchDiffusionTEqn == true)
    {
	diffusionInTEqn *= 0.;
    	forAll(Y,i)
    	{
		diffusionInTEqn -= fvc::div(Ji[i],h_i[i],"div(Ji,hi)"); 
        }
	
	Info << "max sum((div(j.h)): " << max(diffusionInTEqn).value() 
		<< " min(div(j.h)) : " << min(diffusionInTEqn).value() << endl;
    }
    // **************************************************** //	    

    volScalarField&  he  = thermo.he();
     
    fvScalarMatrix EEqn
    (
        fvm::ddt(rho, he) + fvm::div(phi,he)
    //   + fvc::ddt(rho, K) + fvc::div(phi, K)
      + (
            he.name() == "e"
          ? fvc::div
            (
                fvc::absolute(phi/fvc::interpolate(rho), U),
                p,
                "div(phiv,p)"
            )
          : -dpdt 
        )
      - fvm::laplacian(turbulence->alphaEff(), he)
     ==
     // 	rho*(U&g)
        diffusionInTEqn
      + fvOptions(rho,he)
      - Qdot
    );

    EEqn.relax();

    fvOptions.constrain(EEqn);

    EEqn.solve();

    fvOptions.correct(he);

    thermo.correct();

    Info<< "min/max(T) = " << min(T).value() << ", " << max(T).value() << endl;
}
