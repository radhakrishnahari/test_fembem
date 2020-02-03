#include "main.h"

/*! \brief Runs the test of H-matrices : gemv, solve
 */
int testCHAMELEON(void) {
#if defined(HAVE_CHAMELEON)
    int ierr, rank, NB, np, dims[2] = { 0, 0 };
    double temps_initial, temps_final, temps_cpu, eps;
    size_t vectorSize = (size_t)nbPts * nbRHS * (complexALGO ? 2 : 1);

    ierr = MPI_Comm_rank(MPI_COMM_WORLD, &rank); CHKERRQ(ierr);

    /* ===================================================================================== */
    /* Realise le produit matrice vecteur classique : A.rhs -> solCLA */
    /* ===================================================================================== */
    Mpf_printf(MPI_COMM_WORLD, "\n**** Computing Classical product...\n") ;
    void *solCLA = NULL;
    ierr = produitClassique(&solCLA, MPI_COMM_WORLD) ; CHKERRQ(ierr) ;

    /* ===================================================================================== */
    /* Cree la H-Matrice */
    /* ===================================================================================== */
    testFEMBEM_initChameleon( stype );

    /* Get the default NB parameter */
    ierr = CHAMELEON_Get(CHAMELEON_TILE_SIZE, &NB);
    
    /* Create a 2D grid of processes */
    ierr = MPI_Comm_size(MPI_COMM_WORLD, &np); CHKERRQ(ierr) ;
    ierr = MPI_Dims_create(np, 2, dims); CHKERRQ(ierr) ;

    temps_initial = getTime ();
    Mpf_printf( MPI_COMM_WORLD, "\n**** Creating HMAT...\n" );

    // Assembly driven by chameleon and using the callback CHAMELEON_build_callback_FEMBEM() defined above
    CHAM_desc_t *descA;
    CHAMELEON_generate_matrix( chameleonType, NB, dims, &descA );
    temps_final = getTime ();
    temps_cpu = temps_final - temps_initial ;

    Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuCreation = %f \n", temps_cpu) ;

    if ( verboseTest ) {
	void *lapackA = (void*)MpfCalloc( nbPts * nbPts, sizeof(D_type) ) ; CHKPTRQ(lapackA);
	
	ierr = CHAMELEON_Tile_to_Lapack( descA, lapackA, nbPts ); CHKERRQ(ierr);
	ierr = displayArray("frA", lapackA, nbPts, nbPts) ; CHKERRQ(ierr) ;
	
	MpfFree( lapackA );
    }

    /* ===================================================================================== */
    /* Switch on the various CHAMELEON tests */
    /* ===================================================================================== */
    switch(testedAlgo) {
    case _gemvCHAMELEON:

	/* ===================================================================================== */
	/* Appelle le produit mat.vec : A.rhs -> solHMAT */
	/* ===================================================================================== */
	Mpf_printf(MPI_COMM_WORLD, "\n**** Computing HMAT product...\n") ;
	void *solCHAM = (void*)MpfCalloc( vectorSize, sizeof(D_type) ); CHKPTRQ(solCHAM);
	temps_initial = getTime ();

	if ( simplePrec ) {
	    doubleToSimple( rhs, vectorSize );
	}

	// CHAMELEON descriptor containing rhs
	CHAM_desc_t *descX;
	ierr = CHAMELEON_Desc_Create( &descX, CHAMELEON_MAT_ALLOC_TILE, chameleonType,
				      NB, NB, NB*NB,
				      nbPts, nbRHS, 0, 0,
				      nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
	ierr = CHAMELEON_Lapack_to_Tile(rhs, nbPts, descX); CHKERRQ(ierr);

	// CHAMELEON descriptor containing A.rhs
	CHAM_desc_t *descY;
	ierr = CHAMELEON_Desc_Create( &descY, CHAMELEON_MAT_ALLOC_GLOBAL, chameleonType,
				      NB, NB, NB*NB,
				      nbPts, nbRHS, 0, 0,
				      nbPts, nbRHS, 1, np ); CHKERRQ(ierr);

	/* Compute the mat.vec product A.rhs -> solCHAM */
	CHAMELEON_gemm_Tile( descA, descX, descY );

	/* convert back to lapack format */
	ierr = CHAMELEON_Tile_to_Lapack( descY, solCHAM, nbPts ); CHKERRQ(ierr);

	ierr = CHAMELEON_Desc_Destroy (&descX); CHKERRQ(ierr);
	ierr = CHAMELEON_Desc_Destroy (&descY); CHKERRQ(ierr);

	ierr = MPI_Bcast(solCHAM, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
	if (simplePrec) {
	    simpleToDouble(solCHAM, vectorSize);
	    simpleToDouble(rhs, vectorSize);
	}

	if (rank) {
	    if (solCHAM) MpfFree(solCHAM) ; solCHAM=NULL ;
	}

	temps_final = getTime ();
	temps_cpu = temps_final - temps_initial;
	Mpf_printf( MPI_COMM_WORLD,"<PERFTESTS> TpsCpuGEMV = %f \n", temps_cpu );

	if ( verboseTest ) {
	    ierr = displayArray("solCHAM", solCHAM, nbPts, nbRHS) ; CHKERRQ(ierr) ;
	}

	/* ===================================================================================== */
	/* Compare les 2 produits matrice-vecteur */
	/* ===================================================================================== */
	Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
	ierr = computeRelativeError( solCHAM, solCLA, &eps); CHKERRQ(ierr);

	Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);
	if ( solCHAM ) MpfFree( solCHAM ); solCHAM = NULL;
	break;

    case _solveCHAMELEON:
	/* ===================================================================================== */
	/* Factorize the H-matrix */
	/* ===================================================================================== */
	Mpf_printf(MPI_COMM_WORLD, "\n\n**** Factorizing HMAT...\n") ;
	temps_initial = getTime ();
	if ( symMatSolver ) {
	    ierr = CHAMELEON_sytrf_Tile( ChamLower, descA ); CHKERRQ(ierr);
	} else {
	    ierr = CHAMELEON_getrf_nopiv_Tile( descA ); CHKERRQ(ierr);
	}
	temps_final = getTime ();
	temps_cpu = temps_final - temps_initial ;
	Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuFacto = %f \n", temps_cpu) ;

	if ( verboseTest ) {
	    void *lapackA = (void*)MpfCalloc( nbPts * nbPts, sizeof(D_type) ) ; CHKPTRQ(lapackA);
	    
	    ierr = CHAMELEON_Tile_to_Lapack( descA, lapackA, nbPts ); CHKERRQ(ierr);
	    ierr = displayArray("hmatA", lapackA, nbPts, nbPts) ; CHKERRQ(ierr) ;
	
	    MpfFree( lapackA );
	}

	/* ===================================================================================== */
	/* Solve the system : A-1.solCLA -> solCLA */
	/* ===================================================================================== */
	Mpf_printf(MPI_COMM_WORLD, "\n**** Solve HMAT%s...\n", hmat_refine ? " with Iterative Refinement" : "") ;

	if ( verboseTest ) {
	    ierr = displayArray("b", solCLA, nbPts, nbRHS) ; CHKERRQ(ierr) ;
	}

	// CHAMELEON descriptor containing solCLA
	CHAM_desc_t *descB;
	ierr = CHAMELEON_Desc_Create( &descB, CHAMELEON_MAT_ALLOC_GLOBAL, chameleonType,
				      NB, NB, NB*NB,
				      nbPts, nbRHS, 0, 0,
				      nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
	if ( simplePrec ) {
	    doubleToSimple(solCLA, vectorSize);
	}

	ierr = CHAMELEON_Lapack_to_Tile(solCLA, nbPts, descB); CHKERRQ(ierr);

	/* Solve the system A-1.solCLA -> solCLA */
	temps_initial = getTime ();
	if (symMatSolver) {
	    ierr = CHAMELEON_sytrs_Tile( ChamLower, descA, descB ); CHKERRQ(ierr);
	} else {
	    ierr = CHAMELEON_getrs_nopiv_Tile( descA, descB ); CHKERRQ(ierr);
	}
	temps_final = getTime ();
	temps_cpu = temps_final - temps_initial ;
	Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuSolve = %f \n", temps_cpu) ;

	/* Convert back to lapack, and apply reverse H-Matrix permutation */
	ierr = CHAMELEON_Tile_to_Lapack(descB, solCLA, nbPts); CHKERRQ(ierr);

	ierr = MPI_Bcast(solCLA, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
	if ( simplePrec ) {
	    simpleToDouble( solCLA, vectorSize );
	}

	ierr = CHAMELEON_Desc_Destroy (&descB); CHKERRQ(ierr);

	if ( verboseTest ) {
	    ierr = displayArray("x", solCLA, nbPts, nbRHS) ; CHKERRQ(ierr) ;
	}

	/* Compare the two vectors solCLA and rhs */
	Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
	ierr=computeRelativeError(solCLA, rhs, &eps) ; CHKERRQ(ierr) ;
	Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);
	break ;
    default:
	break;
    }

    /* ===================================================================================== */
    /* Finish execution */
    /* ===================================================================================== */

    ierr = CHAMELEON_Desc_Destroy (&descA); CHKERRQ(ierr);
    if (solCLA) MpfFree(solCLA) ; solCLA=NULL ;

#else
    Mpf_printf(MPI_COMM_WORLD, "No CHAMELEON support.\n") ;
#endif

    return 0;
}
/* ============================================================================================================ */
