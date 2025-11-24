{
	if(timeStepAdapter)
	{
	    	#include "updateProperties.H"
		#include "modifyingTimeStep.H"
		{
			#include "solveChemistry.H"
			#include "updateUBC.H"
			#include "updateYBC.H"
			#include "updateTBC.H"
		}    
	
		// --- Pressure corrector loop
		#include "rhoEqn.H"
		while ( pimple.loop() )
		{
	 
		    // transport : 
		    #include "UEqn.H"
		    #include "YEqn.H" 
		    #include "EEqn.H"

		    // update properties :
		    #include "updateProperties.H"

		    // --- Pressure corrector loop
		    while (pimple.correct())
		    {
			    #include "pEqn.H"
		    }
		    if (pimple.turbCorr())
		    {
			turbulence->correct();
		    }
		}
	}
	else
	{
		{
	    		#include "updateProperties.H"
			#include "solveChemistry.H"
			#include "updateUBC.H"
			#include "updateYBC.H"
			#include "updateTBC.H"
		}    
		// --- Pressure corrector loop
		#include "rhoEqn.H"
		while ( pimple.loop() )
		{
	 
		    // transport : 
		    #include "UEqn.H"
		    #include "YEqn.H" 
		    #include "EEqn.H"

		    // update properties :
		    #include "updateProperties.H"

		    // --- Pressure corrector loop
		    while (pimple.correct())
		    {
			    #include "pEqn.H"
		    }
		    if (pimple.turbCorr())
		    {
			turbulence->correct();
		    }
	        }
	}
}	
