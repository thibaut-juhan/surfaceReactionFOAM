// AJOUT d'un correcteur lorsque la contration est proche de 0 => Nécessite un pas temps très faible pour décrire
// la dynamique du transport des espèces. En particulier sur la condition au limite => nécessite un pas de temps 
// adaptatif basé sur le rapport entre une vitesse de diffusion + temps caractérstiques chimiques  <=> Damkhöler

const  scalar k                    = max(surfaceRR.reactionRateConstant()); // recupere le maximum de k
const  label patchID               = mesh.boundaryMesh().findPatchID(chemistry.namePatch());
const  fvPatchScalarField rhoPatch = rho.boundaryField()[patchID]; 
PtrList<scalarField>   c (speciesAdsorbed.size());
PtrList<scalarField> tau (speciesAdsorbed.size());
scalarField minTauTemp(c.size());

for(int i = 0;i<c.size();i++)
{
	c.set  (  i,new scalarField(rhoPatch.size(),0) );
	tau.set(  i,new scalarField(rhoPatch.size(),0) );
}

for(int i = 0;i < Y.size();i++) // parcours toutes les especes
{
	volScalarField  Yi          = Y[i];
	fvPatchScalarField YiPatchI = Yi.boundaryField()[patchID];
	for(int j = 0;j < c.size();j++) // parcours les especes adsorbees
	{
		if( chemistry.specieTab(Yi.name(),speciesAdsorbed[j]) == true)
		{
			forAll(rhoPatch,faceI) // parcours les faces de la CL
			{
				c[j][faceI]     = 1000.*YiPatchI[faceI]*rhoPatch[faceI]/Wi[i]; 
				tau[j][faceI]   = c[j][faceI]*chemistry.catalyticLength()/k; 
			}
		}
	}
}

for(int i = 0; i < c.size(); i++)
{	
	minTauTemp[i] = min(tau[i]);
}
minTau = min(minTauTemp);
reduce(minTau,minOp<scalar>());

// CETTE FONCTION RALENTIT ARTIFICIELLEMENT LA REACTION => la vitesse de production / consommation des produits va êter modifiées artificiellement aussi
// Il faut donc que le lissage se désactive lorsque la diffusion a pris le pas sur la réaction et l'activé lorsque la réaction est trop rapide par rapport à la diffusion
// Utilisation d'une fonction d'Heaviside => variation trop brutale => Il faudrait lisser la variation entre 2 régimes
fTau = 1. - Foam::exp(-minTau/criterion); // multiplication par une fonction sigmoïde
Info << "tau/tau0 = " << minTau/criterion << endl;
Info << "ftau = "     << fTau             << endl;
