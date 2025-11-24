// ------------------------- CALCUL LA SURFACE ACTIVE EFFECTIVE ----------------------- //
// -------------------------  Aeff = Aactive/Atotale            ----------------------- //  	

scalar effSurface = 1.;

/*scalar surfaceAct         = 0.; // surface active 
scalar effSurface         = 0.;
forAll(mesh.boundaryMesh()[patchID],faceI)
{
	const scalar x  = mesh.boundaryMesh()[patchID].faceCentres()[faceI].x();
	const scalar y  = mesh.boundaryMesh()[patchID].faceCentres()[faceI].y();
	if(mag(x) <= chemistry.catalyticLength() && mag(y) <= chemistry.catalyticLength())
	{
		surfaceAct += mesh.magSf().boundaryField()[patchID][faceI];
	}
}

// parallelisé -> faire la somme entre les procs :
reduce(surfaceAct,sumOp<scalar>());
effSurface = surfaceAct/surfaceCatWall;
*/
