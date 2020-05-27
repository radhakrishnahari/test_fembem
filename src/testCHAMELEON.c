#include "main.h"
/* ============================================================================================================ */
// indices are 0 based, bounds included
void CHAMELEON_build_callback_FEMBEM(int row_min, int row_max, int col_min, int col_max, void *buffer, int ld, void *user_context) {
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
  ierr = CHAMELEON_Get(CHAMELEON_TILE_SIZE, &NB);

  /* Set the scalar type and the functions used by CHAMELEON */
  cham_flttype_t chameleonType;
  int (*CHAMELEON_sytrf_Tile)(cham_uplo_t uplo, CHAM_desc_t *A)=NULL; // LLt facto
  int (*CHAMELEON_sytrs_Tile)(cham_uplo_t uplo, CHAM_desc_t *A, CHAM_desc_t *B)=NULL; // LLt solve
  int (*CHAMELEON_getrf_nopiv_Tile)(CHAM_desc_t *A)=NULL; // LU facto
  int (*CHAMELEON_getrs_nopiv_Tile)(CHAM_desc_t *A, CHAM_desc_t *B)=NULL; // LU Solve
  int (*CHAMELEON_build_Tile)(cham_uplo_t uplo,  CHAM_desc_t *A, void *user_data, void* user_build_callback )=NULL; // Assembly
  switch(stype) {
    case (SIMPLE_PRECISION) :
      chameleonType = ChamRealFloat;
      //      CHAMELEON_sytrf_Tile = CHAMELEON_ssytrf_Tile;
      //      CHAMELEON_sytrs_Tile = CHAMELEON_ssytrs_Tile;
      CHAMELEON_getrf_nopiv_Tile = CHAMELEON_sgetrf_nopiv_Tile;
      CHAMELEON_getrs_nopiv_Tile = CHAMELEON_sgetrs_nopiv_Tile;
      CHAMELEON_build_Tile = CHAMELEON_sbuild_Tile;
      break ;
    case (DOUBLE_PRECISION) :
      chameleonType = ChamRealDouble;
      //      CHAMELEON_sytrf_Tile = CHAMELEON_dsytrf_Tile;
      //      CHAMELEON_sytrs_Tile = CHAMELEON_dsytrs_Tile;
      CHAMELEON_getrf_nopiv_Tile = CHAMELEON_dgetrf_nopiv_Tile;
      CHAMELEON_getrs_nopiv_Tile = CHAMELEON_dgetrs_nopiv_Tile;
      CHAMELEON_build_Tile = CHAMELEON_dbuild_Tile;
      break ;
    case (SIMPLE_COMPLEX) :
      chameleonType = ChamComplexFloat;
      CHAMELEON_sytrf_Tile = CHAMELEON_csytrf_Tile;
      CHAMELEON_sytrs_Tile = CHAMELEON_csytrs_Tile;
      CHAMELEON_getrf_nopiv_Tile = CHAMELEON_cgetrf_nopiv_Tile;
      CHAMELEON_getrs_nopiv_Tile = CHAMELEON_cgetrs_nopiv_Tile;
      CHAMELEON_build_Tile = CHAMELEON_cbuild_Tile;
      break ;
    case (DOUBLE_COMPLEX) :
      chameleonType = ChamComplexDouble;
      CHAMELEON_sytrf_Tile = CHAMELEON_zsytrf_Tile;
      CHAMELEON_sytrs_Tile = CHAMELEON_zsytrs_Tile;
      CHAMELEON_getrf_nopiv_Tile = CHAMELEON_zgetrf_nopiv_Tile;
      CHAMELEON_getrs_nopiv_Tile = CHAMELEON_zgetrs_nopiv_Tile;
      CHAMELEON_build_Tile = CHAMELEON_zbuild_Tile;
      break ;
    default :
      SETERRQ(1, "testCHAMELEON : unknown scalar type\n") ;
      break ;
  }

  // CHAMELEON matrix descriptor for A
  CHAM_desc_t    *descA;
  ierr = CHAMELEON_Desc_Create( &descA,
                            NULL, chameleonType,
                            NB, NB, NB*NB, // Tiles' dimensions
                            nbPts, nbPts,       // Matrix's dimension
                            0, 0, nbPts, nbPts, // Work with the whole matrix
                            dims[0], dims[1]    // number of rows and columns of the 2D distribution grid
      ); CHKERRQ(ierr);

  // Assembly driven by chameleon and using the callback CHAMELEON_build_callback_FEMBEM() defined above
  temps_initial = getTime ();
  cham_uplo_t uplo = symMatSolver ? ChamLower : ChamUpperLower;
  contextTestFEMBEM *myCtx = (contextTestFEMBEM*)MpfCalloc(1, sizeof(contextTestFEMBEM)) ; CHKPTRQ(myCtx);
  myCtx->colDim = nbPts;
  ASSERTQ(CHAMELEON_build_Tile);
  ierr = CHAMELEON_build_Tile(uplo, descA, myCtx, (void*)CHAMELEON_build_callback_FEMBEM); CHKERRQ(ierr);
  temps_final = getTime ();
  temps_cpu = temps_final - temps_initial ;
  Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuCHAMELEONCreation = %f \n", temps_cpu) ;

  /* ===================================================================================== */
  /* Switch on the various CHAMELEON tests */
  /* ===================================================================================== */
  switch(testedAlgo) {
    case _gemvCHAMELEON:

      if (simplePrec)
        doubleToSimple(rhs, (size_t)nbPts*nbRHS*(complexALGO?2:1));

      // CHAMELEON descriptor containing rhs
      CHAM_desc_t *descX;
      ierr = CHAMELEON_Desc_Create( &descX, NULL, chameleonType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
      ierr = CHAMELEON_Lap2Desc( ChamUpperLower, rhs, nbPts, descX); CHKERRQ(ierr);

      // CHAMELEON descriptor containing A.rhs
      CHAM_desc_t *descY;
      ierr = CHAMELEON_Desc_Create( &descY, NULL, chameleonType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);

      /* Compute the mat.vec product A.rhs -> solCHAM */
      temps_initial = getTime ();
      switch(stype) {
        case (SIMPLE_PRECISION) :
          ierr = CHAMELEON_sgemm_Tile(ChamNoTrans, ChamNoTrans, (float)1., descA, descX, (float)0., descY); CHKERRQ(ierr);
          break ;
        case (DOUBLE_PRECISION) :
          ierr = CHAMELEON_dgemm_Tile(ChamNoTrans, ChamNoTrans, (double)1., descA, descX, (double)0., descY); CHKERRQ(ierr);
          break ;
        case (SIMPLE_COMPLEX) :
          ierr = CHAMELEON_cgemm_Tile(ChamNoTrans, ChamNoTrans, (CHAMELEON_Complex32_t)1., descA, descX, (CHAMELEON_Complex32_t)0., descY); CHKERRQ(ierr);
          break ;
        case (DOUBLE_COMPLEX) :
          ierr = CHAMELEON_zgemm_Tile(ChamNoTrans, ChamNoTrans, (CHAMELEON_Complex64_t)1., descA, descX, (CHAMELEON_Complex64_t)0., descY); CHKERRQ(ierr);
          break ;
        default :
          SETERRQ(1, "testCHAMELEON : unknown scalar type\n") ;
          break ;
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuGEMVCHAMELEON = %f \n", temps_cpu) ;

      ierr = CHAMELEON_Desc_Destroy (&descX); CHKERRQ(ierr);
      void* solCHAM=(void*)MpfCalloc((size_t)nbPts*nbRHS, complexALGO ? sizeof(Z_type) : sizeof(D_type)) ; CHKPTRQ(solCHAM) ;
      ierr = CHAMELEON_Desc2Lap( ChamUpperLower, descY, solCHAM, nbPts); CHKERRQ(ierr);
      ierr = CHAMELEON_Desc_Destroy (&descY); CHKERRQ(ierr);
      ierr = MPI_Bcast(solCHAM, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
      if (simplePrec)
        simpleToDouble(solCHAM, (size_t)nbPts*nbRHS*(complexALGO?2:1));

      /* Compare the two vectors solCLA and solCHAM */
      Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
      ierr=computeRelativeError(solCLA, solCHAM, &eps) ; CHKERRQ(ierr) ;
      Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);

      break;
    case _solveCHAMELEON:
      // Factorisation of A
      temps_initial = getTime ();
      if (symMatSolver) {
        ASSERTQ(CHAMELEON_sytrf_Tile);
        ierr = CHAMELEON_sytrf_Tile (ChamLower, descA); CHKERRQ(ierr);
      } else {
        ASSERTQ(CHAMELEON_getrf_nopiv_Tile);
        ierr = CHAMELEON_getrf_nopiv_Tile (descA); CHKERRQ(ierr);
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuCHAMELEONFacto = %f \n", temps_cpu) ;

      // CHAMELEON descriptor containing solCLA
      CHAM_desc_t *descB;
      ierr = CHAMELEON_Desc_Create( &descB, NULL, chameleonType,
                                NB, NB, NB*NB,
                                nbPts, nbRHS, 0, 0,
                                nbPts, nbRHS, 1, np ); CHKERRQ(ierr);
      if (simplePrec)
        doubleToSimple(solCLA, (size_t)nbPts*nbRHS*(complexALGO?2:1));
      ierr = CHAMELEON_Lap2Desc( ChamUpperLower, solCLA, nbPts, descB); CHKERRQ(ierr);

      /* Solve the system A-1.solCLA -> solCLA */
      temps_initial = getTime ();
      if (symMatSolver) {
        ASSERTQ(CHAMELEON_sytrs_Tile);
        ierr = CHAMELEON_sytrs_Tile (ChamLower, descA, descB); CHKERRQ(ierr);
      } else {
        ASSERTQ(CHAMELEON_getrs_nopiv_Tile);
        ierr = CHAMELEON_getrs_nopiv_Tile (descA, descB); CHKERRQ(ierr);
      }
      temps_final = getTime ();
      temps_cpu = temps_final - temps_initial ;
      Mpf_printf(MPI_COMM_WORLD,"<PERFTESTS> TpsCpuSolveCHAMELEON = %f \n", temps_cpu) ;

      ierr = CHAMELEON_Desc2Lap( ChamUpperLower, descB, solCLA, nbPts); CHKERRQ(ierr);
      ierr = MPI_Bcast(solCLA, nbRHS*nbPts, Mpf_mpitype[stype], 0, MPI_COMM_WORLD ); CHKERRQ(ierr);
      if (simplePrec)
        simpleToDouble(solCLA, (size_t)nbPts*nbRHS*(complexALGO?2:1));

      ierr = CHAMELEON_Desc_Destroy (&descB); CHKERRQ(ierr);

      /* Compare the two vectors solCLA and rhs */
      Mpf_printf(MPI_COMM_WORLD, "\n**** Comparing results...\n") ;
      ierr=computeRelativeError(solCLA, rhs, &eps) ; CHKERRQ(ierr) ;
      Mpf_printf(MPI_COMM_WORLD, "<PERFTESTS> Error = %.4e \n", eps);
      break ;
    default:
      break;
  }

  ierr = CHAMELEON_Desc_Destroy (&descA); CHKERRQ(ierr);
  if (solCLA) MpfFree(solCLA) ; solCLA=NULL ;
  if (myCtx) MpfFree(myCtx) ; myCtx=NULL ;

#else
  Mpf_printf(MPI_COMM_WORLD, "No CHAMELEON support.\n") ;
#endif

  return 0;
}
/* ============================================================================================================ */
