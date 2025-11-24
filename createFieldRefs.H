const volScalarField& psi = thermo.psi();
basicSurfaceAdsorption&              adsorptionRate = pAdsorption(); // adsorption constant K
basicSurfaceReactionMechanism&       surfaceRR      = pSurface();    // reaction rate model
basicSurfaceChemistrySolver&         surfaceSolver  = pSolver();     // solver
BasicChemistryModel<rhoReactionThermo>& chemistry   = pChemistry();  // chemistry solver
basicDiffusivityModel&  diffusivityModel            = pDiffusivityModel();
const label inertIndex(composition.species()[inertSpecie]);
