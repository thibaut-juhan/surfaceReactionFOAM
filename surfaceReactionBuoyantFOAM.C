/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

Application
    surfaceReactionFOAM

Description
    Solver for combustion with volume/surface chemical reactions

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "rhoReactionThermo.H"
#include "CombustionModel.H"
#include "turbulentFluidThermoModel.H"
#include "BasicChemistryModel.H"
#include "reactingMixture.H"
#include "chemistrySolver.H"
#include "multivariateScheme.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"

// ajout :
#include "constantModel.H"
#include "mixtureAverageModel.H"
#include "basicSpecieMixture.H"
#include "basicSurfaceAdsorption.H"
#include "basicSurfaceReactionMechanism.H"
#include "basicSurfaceChemistrySolver.H"
#include "mixedFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "noSlipFvPatchVectorField.H"
#include "surfaceNormalFixedValueFvPatchVectorField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
    	"chemical surface in volume+ surface"
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createTimeControls.H"
    #include "initContinuityErrs.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "OFstream.H"

    turbulence->validate();

//    fileName outputFile("sumWi");
//    OFstream os(outputFile);

    if (!LTS)
    {
        #include "compressibleCourantNo.H"
        #include "setInitialDeltaT.H"
    }

    Info<<" Compute the effective area.." << endl;
    #include "effectiveArea.H"
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "compressibleCourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;

        Info<< "Time =   " << runTime.timeName() << nl << endl;
	
	if(strangAlgo == "singleIntegration")
	{
		#include "singleIntegration.H"
	}
	else if (strangAlgo == "pimpleIntegration")
	{
		#include "pimpleIntegration.H"
	}
	else if (strangAlgo == "transport")
	{
		#include "transportIntegration.H"
	}
	else if(strangAlgo == "onlyChemistry")
	{
		#include "onlyChemistry.H"
	}
        
        rho = thermo.rho();
    	#include "writingField.H"
        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;
    return 0;
}


// ************************************************************************* //
//
