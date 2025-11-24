{
	// ---- TEST PAS DE RESOLUTION DE L'ECOULEMENT : ---- ..
	// ---- LE TRANSPORT EST UNIQUEMENT RESOLU

	#include "rhoEqn.H"
	
	//---- EN FONCTION DU TEMPS D'INTEGRATION : 
	if(timeStepAdapter)
	{
		#include "updateProperties.H"
		#include "modifyingTimeStep.H"	
		{
			// chemistry + update boundary conditions after computing theta
			#include "solveChemistry.H"
			#include "updateYBC.H"	
		}
				    
		while (pimple.loop())
		{
		    #include "YEqn.H"
		    #include "updateProperties.H"
		}
	}else
	{	
		// chemistry + update boundary conditions after computing
		{
			#include "updateProperties.H"
			#include "solveChemistry.H"
			#include "updateYBC.H"	
		}

		while (pimple.loop())
		{
			#include "YEqn.H"
			#include "updateProperties.H"
		}
	}
}	
