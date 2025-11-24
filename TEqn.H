{ 
    if(switchDiffusionTEqn == true)
    { 

    	diffusionInTEqn *= 0.;

    	forAll(Y,i)
    	{
		diffusionInTEqn -= fvc::div(Ji[i],h_i[i],"div(Ji,hi)") - h_i[i]*fvc::div(Ji[i]);	
		Info << "specie : " << Y[i].name() << endl;
		Info << "max(Ji)" << max(Ji[i]).value()  << " min(Ji)" << min(Ji[i]).value()  << endl;
	}

		Info << "max(j_i.grad(h_i)) : " << max(diffusionInTEqn).value() << " min(j_i.grad(h_i)) : " 
			<< min(diffusionInTEqn).value() << endl;
    }else
    {
	    	forAll(Y,i)
		{
			Info<<"specie : "   << Y[i].name()         << endl;
			Info<<"max(Ji) :"   << max(Ji[i]).value()  << " min(Ji) :" << min(Ji[i]).value()  << endl;
		}
		Info<<"max(Jc) :"   << max(Jc).value()     << " min(Jc) :" << min(Jc).value()     << endl;
    }
    
    // ------------ RESOLUTION DE L'EQUATION SUR T ------- //     
    fvScalarMatrix TEqn
    (
          Cp*fvm::ddt(rho, T) 
	+ Cp*fvm::div(phi, T)
     ==
          fvm::laplacian(kappa, T)
     	+  diffusionInTEqn
        + thermo.Cp()*fvOptions(rho,T)
    );

    TEqn.relax();

    fvOptions.constrain(TEqn);
    
    TEqn.solve(mesh.solver("T"));

    fvOptions.correct(T);

    Info<< "min/max(T) = " << min(T).value() << ", " << max(T).value() << endl;
}
