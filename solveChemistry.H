// calcul les termes sources : 
{	
	Info << "Solve chemistry and compute surface coverage..." << endl;
	chemistry.solveSurface
	(
		runTime.deltaTValue(),  // temps final d'intégration -> pas de temps fluide
		&dtChem,                // temps chimie -> pas de temps chimie
		&surfaceSolver,         // pointeur sur le solver 	
		&surfaceRR,             // pointeur sur le mécanisme réactionnel
		&adsorptionRate         // pointeur sur le calcul des constantes d'adsorption
	);

	for(int i = 0;i<Y.size();i++)
	{
			RR_i[i]   = chemistry.RR(i); // kg.m^-2.s⁻1
        }	
	Qdot     = chemistry.Qdot();	
}
