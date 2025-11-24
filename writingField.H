// calcul les termes sources : 
{	
	forAll(Wmix,cellI)
	{
		scalar temp(0.);
		for(int i = 0;i<Y.size();i++)
		{
			temp += Y[i][cellI]/Wi[i];
		}
		Wmix[cellI] = 1./temp;
	}

	//--------------- BOUNDARY CONDITIONS -----------//	
	forAll(mesh.boundaryMesh(),patchI)
	{
		const word  namePatchI = mesh.boundaryMesh().names()[patchI];
		const label patchID    = mesh.boundaryMesh().findPatchID(namePatchI);
		fvPatchScalarField& WmixPatchI = Wmix.boundaryFieldRef()[patchID];
		forAll(WmixPatchI,faceI)
		{
			scalar temp(0.);
			for(int i = 0;i < Y.size();i++)
			{
				fvPatchScalarField  YiPatch  = Y[i].boundaryField()[patchID];
				temp += YiPatch[faceI]/Wi[i];
			}
			WmixPatchI[faceI] = 1./temp;
		}
	}
	//---------------------------------------------//

	theta_i = chemistry.surfaceCoverage(&surfaceSolver,&surfaceRR,&adsorptionRate);
	if(runTime.write())
	{
			
		Info << "writing field..." << endl;	
		// tous les procs ecrivent dans le fichier data_...
		rho.write(); // density
		for(int i = 0;i< pAdsorption->speciesAdsorbed().size();i++)
		{
			List<scalarField> gatheredData(Pstream::nProcs());
			gatheredData[Pstream::myProcNo()] = theta_i[i];
			Pstream::gatherList(gatheredData); // tous les procs partagent au master
			Pstream::scatterList(gatheredData);// Master partage aux autres procs	
			if(Pstream::master())
			{

				fileName outputFile("data_" 
						+ pAdsorption->speciesAdsorbed()[i] + 
						"_" + runTime.timeName() + ".dat");

				scalarField thetaGlob_i
				(
					ListListOps::combine<Field<scalar>>
					(
						gatheredData,
						accessOp<Field<scalar>>()
					)
				);

				OFstream os(outputFile);
				os << thetaGlob_i <<endl;
			}
		}

		// reaction rate 
		for(int i = 0;i<Y.size();i++)
		{
			RR_i[i].write();
		}
		
		rho.write();
		Wmix.write(); // g/mol	
	}
}
