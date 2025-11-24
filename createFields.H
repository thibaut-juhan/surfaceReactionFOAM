#include "createRDeltaT.H"
Info<< "Reading thermophysical properties\n" << endl;

//autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));
//psiReactionThermo& thermo = pThermo();

autoPtr<rhoReactionThermo> pThermo(rhoReactionThermo::New(mesh));
rhoReactionThermo& thermo = pThermo();
thermo.validate(args.executable(), "h", "e");
basicSpecieMixture& composition = thermo.composition();
PtrList<volScalarField>& Y      = composition.Y();
const word inertSpecie(thermo.get<word>("inertSpecie"));
if (!composition.species().found(inertSpecie))
{
    FatalIOErrorIn(args.executable().c_str(), thermo)
        << "Inert specie " << inertSpecie << " not found in available species "
        << composition.species() << exit(FatalIOError);
}


volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh
    ),
    thermo.rho()
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field T\n" << endl;

/*volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);
*/

volScalarField diffusionInTEqn
(
	IOobject
	(
		"diffusionInTEqn",
		runTime.timeName(),
		mesh,
		IOobject::MUST_READ,
		IOobject::AUTO_WRITE
	),
	mesh,
	dimensionedScalar(dimMass/(dimLength*dimTime*dimTime*dimTime),0)
);

volScalarField& p = thermo.p();
volScalarField& T = thermo.T();

#include "compressibleCreatePhi.H"
pressureControl pressureControl(p, rho, pimple.dict(), false);

mesh.setFluxRequired(p.name());

Info << "Creating turbulence model.\n" << nl;
autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);

// create a reaction model -> reaction en volume 
Info<< "Creating reaction model\n" << endl;
IOdictionary adsorptionPropertiesDict
(   
	IOobject
	(
		"adsorptionProperties",
		runTime.constant(),
		mesh,
		IOobject::MUST_READ,
		IOobject::NO_WRITE
    	)
);

Switch timeStepAdapter     = adsorptionPropertiesDict.get<Switch>("timeStepAdapter");
Switch switchDiffusionTEqn = adsorptionPropertiesDict.get<Switch>("diffusionTEqn");
word   strangAlgo          = adsorptionPropertiesDict.get<word>("strangAlgorithm");
scalar dtChem              = readScalar(adsorptionPropertiesDict.lookup("dtChem"));
scalar alpha               = readScalar(adsorptionPropertiesDict.lookup("alpha"));
scalar criterion           = readScalar(adsorptionPropertiesDict.lookup("criterion"));
scalar minTau(2.*criterion); // definit arbitrairement minTau
scalar fTau(0.);

autoPtr<basicSurfaceAdsorption> pAdsorption
(
	basicSurfaceAdsorption::New
	(
		adsorptionPropertiesDict
	)
);

autoPtr<basicSurfaceReactionMechanism> pSurface
(
	basicSurfaceReactionMechanism::New
	(
		adsorptionPropertiesDict
	)
);

autoPtr<basicSurfaceChemistrySolver> pSolver
(
	basicSurfaceChemistrySolver::New
	(
		adsorptionPropertiesDict
	)
);

autoPtr<BasicChemistryModel<rhoReactionThermo>> pChemistry
(
    BasicChemistryModel<rhoReactionThermo>::New(thermo)
);


multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;
forAll(Y, i)
{
    fields.add(Y[i]);
}
fields.add(thermo.he());

// *************** UN SEUL COEFFICIENT DE DIFFUSION ****************** //
IOdictionary speciesDict
(   
	IOobject
	(
		"speciesDiffusionProperties",
		runTime.constant(),
		mesh,
		IOobject::MUST_READ,
		IOobject::NO_WRITE
    	)
);

wordList speciesName // toutes les especes 
(
    speciesDict.lookup("species")
);

wordList speciesAdsorbed // especes adsorbees
(
   adsorptionPropertiesDict.lookup("adsorbedSpecies")
);

wordList speciesProduct // especes consommées
(
   adsorptionPropertiesDict.lookup("speciesProduct")
);

Info << "Create list of specie molar weight.." << endl;
List<scalar> Wi (Y.size());
for (int i = 0; i < Y.size();i++)
{
	Wi[i] = readScalar(speciesDict.subDict("molarWeight").lookup("M"+Y[i].name()));
}	

autoPtr<basicDiffusivityModel> pDiffusivityModel
(
	basicDiffusivityModel::New
	(
		thermo.T(),
		thermo.p(),
		Y,
		Wi,
		speciesDict
	)
);

//-*******************  FLUID PROPERTIES *******************-//
Info << "Create fields for physical properties.."<<endl;
PtrList<volScalarField> Di(Y.size());
forAll(Di,i)
{
	Di.set(i,new volScalarField
	              (	
		       	 IOobject
			 (
				"D" +  Y[i].name(),
				runTime.timeName(),
				mesh,
				IOobject::NO_READ,
				IOobject::NO_WRITE
			 ),
			 mesh,
    			 dimensionedScalar(dimViscosity,Zero)	 
		      )
       	       );
}

volScalarField Cp
(
	IOobject
	(
		"Cp",
		runTime.timeName(),
		mesh,
		IOobject::MUST_READ,
		IOobject::AUTO_WRITE
	),
	mesh,
	dimensionedScalar(dimEnergy/(dimMass*dimTemperature),0)
);

volScalarField mu
(
	IOobject
	(
		"mu",
		runTime.timeName(),
		mesh,
		IOobject::MUST_READ,
		IOobject::AUTO_WRITE
	),
	mesh,
	dimensionedScalar(dimMass/(dimLength*dimTime),0)
);

volScalarField kappa
(
	IOobject
	(
		"kappa",
		runTime.timeName(),
		mesh,
		IOobject::MUST_READ,
		IOobject::AUTO_WRITE
	),
	mesh,
	dimensionedScalar(dimEnergy/(dimLength*dimTime*dimTemperature),0)
);

//-******************************************************************-//
/*
Info<< "Create field for viscosity.." << endl;
volScalarField mu
(
	IOobject
	(
		"muEff",
		runTime.timeName(),
		mesh,
		IOobject::NO_READ,
		IOobject::NO_WRITE
	),
	mesh,
	dimensionedScalar(dimDynamicViscosity,Zero)
);
*/
//-********************** SPECIFIC ENTHALPY ***********************************-//
Info<<"Create fields for specific enthalpy.. \n"<< endl;
PtrList<volScalarField> h_i (Y.size());
forAll(h_i,i)
{
	h_i.set(i,new volScalarField
	              (	
		       	 IOobject
			 (
				"h_" + Y[i].name(),
				runTime.timeName(),
				mesh,
				IOobject::MUST_READ,
				IOobject::AUTO_WRITE
			 ),
			 mesh,
    			 dimensionedScalar(dimEnergy/dimMass,Zero)	 
		      )
       	       );
}
//taux de reaction de l'espece i 
Info<<"Create fields for reaction rate ..\n"<< endl;
PtrList<volScalarField> RR_i (Y.size());
forAll(RR_i,i)
{
	RR_i.set(i,new volScalarField
	              (	
		       	 IOobject
			 (
				"RR_" + Y[i].name(),
				runTime.timeName(),
				mesh,
				IOobject::NO_READ,
				IOobject::NO_WRITE
			 ),
			 mesh,
    			 dimensionedScalar(dimDensity/dimTime,Zero)	 
		      )
       	       );
}

Info<< "Reading field Wmix \n" << endl;
volScalarField Wmix
(
    IOobject
    (
        "Wmix",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimMass/dimMoles,Zero)
);

Info << "Create surface coverage.. \n" << endl;
const label patchID                  = mesh.boundaryMesh().findPatchID(pChemistry->namePatch());
const fvPatchScalarField rhoPatch    = rho.boundaryField()[patchID]; 
PtrList<scalarField> theta_i(speciesAdsorbed.size());
for(int i = 0;i<theta_i.size();i++)
{
	theta_i.set(i,new scalarField(rhoPatch.size(),0) );
}

Info<<"Create diffusive flux.. \n"<<endl;
PtrList<surfaceScalarField> Ji(Y.size()); // flux defini en tant que surfaceScalarField
forAll(Ji,i)
{
	Ji.set(i,new surfaceScalarField
	              (	
		       	 IOobject
			 (
				"J" + Y[i].name(),
				runTime.timeName(),
				mesh,
				IOobject::NO_READ,
				IOobject::NO_WRITE
			 ),
			 mesh,
    			 dimensionedScalar(dimMass/dimTime,Zero)	 
		      )
       	       );
}
// flux correctif -> la vitesse de diffusion Vi_corrige = Vi + Vc -> modifie le flux
surfaceScalarField Jc
(
 	IOobject
	(
		"Jc",
		runTime.timeName(),
		mesh,
		IOobject::NO_READ,
		IOobject::NO_WRITE
	),
	mesh,
	dimensionedScalar(dimMass/dimTime,Zero)
);
// *********************************************************************** //
volScalarField Qdot
(   
    IOobject
    (
        "Qdot",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimEnergy/dimVolume/dimTime, Zero)
);

// ******************************************************************* //
#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

Info << "Reading filed p_rgh \n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

p_rgh = p - rho*gh;


#include "createDpdt.H"
#include "createK.H"
#include "createMRF.H"
#include "createFvOptions.H"


// ******************************************************************* //
