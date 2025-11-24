{
	Info<<"Update properties.."<< nl << endl;
	#include "updateProperties.H"
	#include "rhoEqn.H"

	while ( pimple.loop() )
        {
	    // chemistry + update boundary conditions after computing
	    {
		#include "solveChemistry.H"
		#include "updateUBC.H"
		#include "updateYBC.H"	
		#include "updateTBC.H"
	    }    

	    // transport : 
	    #include "UEqn.H"
	    #include "YEqn.H" 
            #include "EEqn.H"

	    // update properties after integration
	    #include "updateProperties.H"

	    // --- Pressure corrector loop -> PISO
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
