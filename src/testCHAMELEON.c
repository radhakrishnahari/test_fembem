#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "main.h"
/* ============================================================================================================ */
void Morse_build_callback_FEMBEM(int row_min, int row_max, int col_min, int col_max, void *buffer, int ld, void *user_context) {
  ASSERTA(user_context);

  // To have 1-based index, as expected in createmultiblock()
  row_min++ ;
  row_max++ ;
  col_min++ ;
  col_max++ ;

  int size_of_buffer = (row_max-row_min+1) * (col_max-col_min+1);

  (simplePrec ? computeDenseBlockFEMBEM_Cprec : computeDenseBlockFEMBEM)( &row_min, &row_max, &col_min, &col_max,
                                                                          &Mpf_i_zero,&Mpf_i_one, &Mpf_i_one, &Mpf_i_one,
                                                                          &size_of_buffer, &ld, buffer, user_context);

}
/* ============================================================================================================ */
/*! \brief Runs the test using CHAMELEON solver
   */
int testCHAMELEON(void) {
#ifdef HAVE_CHAMELEON
  int ierr;
  double temps_initial, temps_final, temps_cpu ;
  double eps;

  /* ===================================================================================== */
  /* Realise le produit matrice vecteur classique : A.rhs -> solCLA */
  /* ===================================================================================== */
  Mpf_printf(MPI_COMM_WORLD, "\n**** Computing Classical product...\n") ;
  void *solCLA=NULL;
  ierr = produitClassique(&solCLA, MPI_COMM_WORLD) ; CHKERRQ(ierr) ;

  /* Create a 2D grid of processes */
  int dims[2]={0,0}, np;
  ierr = MPI_Comm_size(MPI_COMM_WORLD, &np); CHKERRQ(ierr) ;
  ierr = MPI_Dims_create(np, 2, dims); CHKERRQ(ierr) ;

  int NB ;
  ierr = MORSE_Get(MORSE_TILE_SIZE, &NB);

  /* Set the scalar type and the functions used by CHAMELEON */
  MORSE_enum morseType;
  int (*MORSE_sytrf_Tile)(MORSE_enum uplo, MORSE_desc_t *A)=NULL; // LLt facto
  int (*MORSE_sytrs_Tile)(MORSE_enum uplo, MORSE_desc_t *A, MORSE_desc_t *B)=NULL; // LLt solve
  int (*MORSE_getrf_nopiv_Tile)(MORSE_desc_t *A)=NULL; // LU facto
  int (*MORSE_getrs_nopiv_Tile)(MORSE_desc_t *A, MORSE_desc_t *B)=NULL; // LU Solve
  int (*MORSE_build_Tile)(MORSE_enum uplo,  MORSE_desc_t *A, void *user_data, void* user_build_callback )=NULL; // Assembly
  switch(stype) {
    case (SIMPLE_PRECISION) :
      morseType = MorseRealFloat;
      //      MORSE_sytrf_Tile = MORSE_ssytrf_Tile;
      //      MORSE_sytrs_Tile = MORSE_ssytrs_Tile;
      MORSE_getrf_nopiv_Tile = MORSE_sgetrf_nopiv_Tile;
      MORSE_getrs_nopiv_Tile = MORSE_sgetrs_nopiv_Tile;
      MORSE_build_Tile = MORSE_sbuild_Tile;
      break ;
    case (DOUBLE_PRECISION) :
      morseType = MorseRealDouble;
      //      MORSE_sytrf_Tile = MORSE_dsytrf_Tile;
      //      MORSE_sytrs_Tile = MORSE_dsytrs_Tile;
      MORSE_getrf_nopiv_Tile = MORSE_dgetrf_nopiv_Tile;
      MORSE_getrs_nopiv_Tile = MORSE_dgetrs_nopiv_Tile;
      MORSE_build_Tile = MORSE_dbuild_Tile;
      break ;
    case (SIMPLE_COMPLEX) :
      morseType = MorseComplexFloat;
      MORSE_sytrf_Tile = MORSE_csytrf_Tile;
      MORSE_sytrs_Tile = MORSE_csytrs_Tile;
      MORSE_getrf_nopiv_Tile = MORSE_cgetrf_nopiv_Tile;
      MORSE_getrs_nopiv_Tile = MORSE_cgetrs_nopiv_Tile;
      MORSE_build_Tile = MORSE_cbuild_Tile;
      break ;
    case (DOUBLE_COMPLEX) :
      morseType = MorseComplexDouble;
      MORSE_sytrf_Tile = MORSE_zsytrf_Tile;
      MORSE_sytrs_Tile = MORSE_zsytrs_Tile;
      MORSE_getrf_nopiv_Tile = MORSE_zgetrf_nopiv_Tile;
      MORSE_getrs_nopiv_Tile = MORSE_zgetrs_nopiv_Tile;
      MORSE_build_Tile = MORSE_zbuild_Tile;
      break ;
    default :
      SETERRQ(1, "MatCreate_CHAMELEON : unknown scalar type\n") ;
      break ;
  }

  // Morse matrix descriptor for A
  MORSE_desc_t    *descA;
  ierr = MORSE_Desc_Create( &descA,
                            NULL, morseType,
                            NB, NB, NB*NB, // Tiles' dimensions
                            nbPts, nbPts,       // Matrix's dimension
                            0, 0, nbPts, nbPts, // Work with the whole matrix
                            dims[0], dims[1]    // number of rows and columns of the 2D distribution grid
      ); CHKERRQ(ierr);

  // Assembly driven by chameleon and using the callback Morse_build_callback_FEMBEM() defined above
  temps_initial = getTime ();
  MORSE_enum uplo = symMatSolver ? MorseLower : MorseUpperLower;
  contextTestFEMBEM *myCtx = (contextTestFEMBEM*)MpfCalloc(1, sizeof(contextTestFEMBEM)) ; CHKPTRQ(myCtx);
  ASSERTQ(MORSE_build_Tile);
  ierr = MORSE_build_Tile(uplo, descA, myCtx, (void*)Morse_build_callback_FEMBEM); CHKERRQ(ierr);
  temps_final = getTime ();
  temps_cpu = temps_final - temps_initial ;
  Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuCHAMELEONCreation = %f \n", temps_cpu) ;

  /* ===================================================================================== */
  /* Switch on the various HMAT tests */
  /* ===================================================================================== */
  switch(testedAlgo) {
    case _gemvCHAMELEON:

      if (simplePrec)
        doubleToSimple(rhs, nbPts*nbRHS*(complexALGO?2:1));

      // Morse descriptor containing rhs
      MORSE_desc_t *descX;
      ierr = MORSE_Desc_Create( &descX, NULL, morseType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
      ierr = MORSE_Lapack_to_Tile(rhs, nbPts, descX); CHKERRQ(ierr);

      // Morse descriptor containing A.rhs
      MORSE_desc_t *descY;
      ierr = MORSE_Desc_Create( &descY, NULL, morseType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);

      /* Compute the mat.vec product A.rhs -> solCHAM */
      temps_initial = getTime ();
      switch(stype) {
        case (SIMPLE_PRECISION) :
          ierr = MORSE_sgemm_Tile(MorseNoTrans, MorseNoTrans, (float)1., descA, descX, (float)0., descY); CHKERRQ(ierr);
          break ;
        case (DOUBLE_PRECISION) :
          ierr = MORSE_dgemm_Tile(MorseNoTrans, MorseNoTrans, (double)1., descA, descX, (double)0., descY); CHKERRQ(ierr);
          break ;
        case (SIMPLE_COMPLEX) :
          ierr = MORSE_cgemm_Tile(MorseNoTrans, MorseNoTrans, (MORSE_Complex32_t)1., descA, descX, (MORSE_Complex32_t)0., descY); CHKERRQ(ierr);
          break ;
        case (DOUBLE_COMPLEX) :
          ierr = MORSE_zgemm_Tile(MorseNoTrans, MorseNoTrans, (MORSE_Complex64_t)1., descA, descX, (MORSE_Complex64_t)0., descY); CHKERRQ(ierr);
          break ;
        default :
          SETERRQ(1, "MatCreate_CHAMELEON : unknown scalar type\n") ;
          break ;
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuGEMVCHAMELEON = %f \n", temps_cpu) ;

      ierr = MORSE_Desc_Destroy (&descX); CHKERRQ(ierr);
      void* solCHAM=(void*)MpfCalloc(nbPts*nbRHS, complexALGO ? sizeof(Z_type) : sizeof(D_type)) ; CHKPTRQ(solCHAM) ;
      ierr = MORSE_Tile_to_Lapack(descY, solCHAM, nbPts); CHKERRQ(ierr);
      ierr = MORSE_Desc_Destroy (&descY); CHKERRQ(ierr);
      ierr = MPI_Bcast(solCHAM, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
      if (simplePrec)
        simpleToDouble(solCHAM, nbPts*nbRHS*(complexALGO?2:1));

      /* Compare the two vectors solCLA and solCHAM */
      Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
      ierr=computeRelativeError(solCLA, solCHAM, &eps) ; CHKERRQ(ierr) ;
      Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);

      break;
    case _solveCHAMELEON:
      // Factorisation of A
      temps_initial = getTime ();
      if (symMatSolver) {
        ASSERTQ(MORSE_sytrf_Tile);
        ierr = MORSE_sytrf_Tile (MorseLower, descA); CHKERRQ(ierr);
      } else {
        ASSERTQ(MORSE_getrf_nopiv_Tile);
        ierr = MORSE_getrf_nopiv_Tile (descA); CHKERRQ(ierr);
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuCHAMELEONFacto = %f \n", temps_cpu) ;

      // Morse descriptor containing solCLA
      MORSE_desc_t *descB;
      ierr = MORSE_Desc_Create( &descB, NULL, morseType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
      if (simplePrec)
        doubleToSimple(solCLA, nbPts*nbRHS*(complexALGO?2:1));
      ierr = MORSE_Lapack_to_Tile(solCLA, nbPts, descB); CHKERRQ(ierr);

      /* Solve the system A-1.solCLA -> solCLA */
      temps_initial = getTime ();
      if (symMatSolver) {
        ASSERTQ(MORSE_sytrs_Tile);
        ierr = MORSE_sytrs_Tile (MorseLower, descA, descB); CHKERRQ(ierr);
      } else {
        ASSERTQ(MORSE_getrs_nopiv_Tile);
        ierr = MORSE_getrs_nopiv_Tile (descA, descB); CHKERRQ(ierr);
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuSolveCHAMELEON = %f \n", temps_cpu) ;

      ierr = MORSE_Tile_to_Lapack(descB, solCLA, nbPts); CHKERRQ(ierr);
      ierr = MPI_Bcast(solCLA, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
      if (simplePrec)
        simpleToDouble(solCLA, nbPts*nbRHS*(complexALGO?2:1));

      ierr = MORSE_Desc_Destroy (&descB); CHKERRQ(ierr);

      /* Compare the two vectors solCLA and rhs */
      Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
      ierr=computeRelativeError(solCLA, rhs, &eps) ; CHKERRQ(ierr) ;
      Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);
      break ;
    default:
      break;
  }

  ierr = MORSE_Desc_Destroy (&descA); CHKERRQ(ierr);
  if (solCLA) MpfFree(solCLA) ; solCLA=NULL ;

#else
  Mpf_printf(MPI_COMM_WORLD, "No CHAMELEON support.\n") ;
#endif

  return 0;
}
/* ============================================================================================================ */
