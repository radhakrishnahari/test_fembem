#ifndef __MAIN_H_INCLUDE
#define __MAIN_H_INCLUDE 1

#include "config.h"

/* ================================================================================= */
/*! \brief  Flag allowing unique global data declaration

  \sa  ___TEST_FEMBEM___ */
#ifdef ___TEST_FEMBEM___
#define _EXTERN_TEST_FEMBEM_
#else
#define _EXTERN_TEST_FEMBEM_ extern
#endif
/* ================================================================================= */
#include <math.h>
#include "mpi.h"
#ifdef HAVE_HMAT
#include "hmat/hmat.h"
#endif
#ifdef HAVE_CHAMELEON
#include "chameleon.h"
#endif
#if defined(HMAT_HAVE_TOYRT) || defined(HMAT_HAVE_STARPU)
#include "hmat/hmat_parallel.h" // from hmat (not oss)
#endif
#include "util.h"
/* ================================================================================= */
/*! \brief  List of numerical model (and matrix content) that we can test.

  _bem yields dense matrices, _fem sparse matrices, _fembem couples dense and sparse matrices.
*/
enum numModel {
  _bem  = 0,
  _fem = 1,
  _fembem = 2
} ;

/*! \brief  Numerical model (and matrix content) we want to test.

  Default is _bem. Can be set with --bem, --fem, --fembem.
*/
_EXTERN_TEST_FEMBEM_ enum numModel testedModel
#ifdef ___TEST_FEMBEM___
=_bem
#endif
  ;

/*! \brief Number of right hand sides for the test */
_EXTERN_TEST_FEMBEM_ int nbRHS
#ifdef ___TEST_FEMBEM___
= 1
#endif
  ;
  
/*! \brief Sparsity of the right hand sides (1 non-zero value every 'n' values). Default is nbpts/80.log10(nbpts).

The objective of using 'sparseRHS' is to speed-up the computation in produitClassique() in classic.c.
*/
_EXTERN_TEST_FEMBEM_ int sparseRHS
#ifdef ___TEST_FEMBEM___
= -1
#endif
  ;
  
/*! \brief Use new way to compute RHS. Default is True. */
_EXTERN_TEST_FEMBEM_ int newRHS
#ifdef ___TEST_FEMBEM___
= 1
#endif
  ;

/*! \brief Number of points in the points cloud (BEM+FEM) */
_EXTERN_TEST_FEMBEM_ int nbPts
#ifdef ___TEST_FEMBEM___
= 16000
#endif
  ;

/*! \brief Number of points in the points cloud (BEM main cylinder only) */
_EXTERN_TEST_FEMBEM_ int nbPtsMain ;

/*! \brief Number of points in the points cloud (BEM part only) */
_EXTERN_TEST_FEMBEM_ int nbPtsBEM ;

/*! \brief RHS for my tests */
_EXTERN_TEST_FEMBEM_ void *rhs
#ifdef ___TEST_FEMBEM___
= NULL
#endif
  ;

/*! \brief Using partial interactions between BEM and FEM unknowns

 It is set with --partial-fembem
 If true, then only one third of the BEM unknowns will interact with FEM unknowns.
 It is used to mimic the case where a part of the BEM mesh is NOT the outer surface of the FEM mesh.
 It changes the content of the matrix and hence the results, timings, accuracy, etc.
*/
_EXTERN_TEST_FEMBEM_ int partial_fembem
#ifdef ___TEST_FEMBEM___
= 0
#endif
  ;

/*! \brief Verbosity flag */
_EXTERN_TEST_FEMBEM_ int verboseTest
#ifdef ___TEST_FEMBEM___
= 0
#endif
  ;

/*! \brief flag to active an overmeshed detail */
_EXTERN_TEST_FEMBEM_ int useDetail
#ifdef __TEST_FEMBEM__
= 0
#endif
  ;

/*! \brief Flag to compute and display matrix norms during Hmat tests */
_EXTERN_TEST_FEMBEM_ int computeNorm
#ifdef __TEST_FEMBEM__
= 0
#endif
  ;

/*! \brief Symmetry flag for the content of the matrices (0=nosym, 1=sym, 2=sym pos def, 1 by default) */
_EXTERN_TEST_FEMBEM_ int symMatContent
#ifdef ___TEST_FEMBEM___
= 1
#endif
  ;

/*! \brief Symmetry flag for the solver (true by default) */
_EXTERN_TEST_FEMBEM_ int symMatSolver
#ifdef ___TEST_FEMBEM___
= 1
#endif
  ;

/*! \brief Simple precision accuracy flag */
_EXTERN_TEST_FEMBEM_ int simplePrec
#ifdef ___TEST_FEMBEM___
= 0
#endif
  ;

/*! \brief Complex scalar type flag */
_EXTERN_TEST_FEMBEM_ int complexALGO
#ifdef ___TEST_FEMBEM___
= 1
#endif
  ;

/*! \brief Scalar type used by the tests */
_EXTERN_TEST_FEMBEM_ ScalarType stype
#ifdef ___TEST_FEMBEM___
= DOUBLE_COMPLEX
#endif
  ;

/*! \brief  Wavelength (for oscillatory kernels). */
_EXTERN_TEST_FEMBEM_ double lambda
#ifdef ___TEST_FEMBEM___
=-1.
#endif
  ;

/*! \brief  Number of points per wavelength (for oscillatory kernels) on the main cylinder. */
_EXTERN_TEST_FEMBEM_ double ptsPerLambda
#ifdef ___TEST_FEMBEM___
=10.
#endif
  ;

/*! \brief  Number of points per wavelength (for oscillatory kernels) on the detail. */
_EXTERN_TEST_FEMBEM_ double ptsPerLambdaDetail
#ifdef ___TEST_FEMBEM___
=-1.
#endif
  ;

/*! \brief  Radius of the leaves in the trees. */
_EXTERN_TEST_FEMBEM_ double radiusLeaf
#ifdef ___TEST_FEMBEM___
=0.
#endif
  ;

/*! \brief  Write a VTK file of the mesh. */
_EXTERN_TEST_FEMBEM_ int writeMesh
#ifdef ___TEST_FEMBEM___
=0
#endif
  ;

/*! \brief  List of  algorithms that we can test. */
enum algo {
  _undefined,
  _gemvHMAT,
  _solveHMAT,
  _inverseHMAT,
  _gemvCHAMELEON,
  _solveCHAMELEON,
  _gemvHLIBPRO,
  _solveHLIBPRO
} ;

/*! \brief  Algorithms that we want to test. */
_EXTERN_TEST_FEMBEM_ enum algo testedAlgo
#ifdef ___TEST_FEMBEM___
=_undefined
#endif
  ;

/*! \brief  Flag to use simple assembly routine for HMAT (default is 0).

  It can be changed with --use_simple_assembly (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int use_simple_assembly
#ifdef ___TEST_FEMBEM___
=0
#endif
  ;

/*! \brief Value of the Hmat clustering divider (number of children per box, default is 2)

  It can be changed with "--hmat_divider" (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int divider
#ifdef ___TEST_FEMBEM___
=2
#endif
  ;

/*! \brief  Flag to compute the residual norm after the Hmat solve (default is 0).

  It can be changed with --hmat_residual (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int hmat_residual
#ifdef ___TEST_FEMBEM___
=0
#endif
  ;

/*! \brief  Flag to use Hmat iterative refinement (default is 0).

  It can be changed with --hmat_refine (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int hmat_refine
#ifdef ___TEST_FEMBEM___
=0
#endif
  ;
/*! \brief  Flag to use Hmat shuffle clustering (default is 0).

  It can be changed with --use_hmat_shuffle (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int use_hmat_shuffle
#ifdef ___TEST_FEMBEM___
=0
#endif
  ;

/*! \brief Value of the Hmat shuffle clustering minimum divider (minimum number of children per box, default is 2)

  It can be changed with "--hmat_divider_min" (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int divider_min
#ifdef ___TEST_FEMBEM___
=2
#endif
  ;

/*! \brief Value of the Hmat shuffle clustering maximum divider (maximum number of children per box, default is 4)

  It can be changed with "--hmat_divider_max" (read in readFlagsTestHMAT() in hmat.c)
*/
_EXTERN_TEST_FEMBEM_ int divider_max
#ifdef ___TEST_FEMBEM___
=4
#endif
  ;

/*! \brief number of elements in z_matComp_FEM[]
   */
_EXTERN_TEST_FEMBEM_ size_t nnz_FEM
#ifdef ___TEST_FEMBEM___
=0
#endif
;

/*! \brief  allocated size of z_matComp_FEM[]
   */
_EXTERN_TEST_FEMBEM_ size_t nbEl_FEM
#ifdef ___TEST_FEMBEM___
=0
#endif
;

/*! \brief  Array of non-zero values of the FEM matrix
*/
_EXTERN_TEST_FEMBEM_ ZnonZero*z_matComp_FEM
#ifdef ___TEST_FEMBEM___
=NULL
#endif
;

/*! \brief  beginning of each line in z_matComp_FEM[]
   */
_EXTERN_TEST_FEMBEM_ size_t *ptr_ordered_FEM
#ifdef ___TEST_FEMBEM___
=NULL
#endif
;
/* ============================================================================================================ */
  /*! \brief User context for building MPF matrices and vectors in testMPF */
typedef struct {
  /*! \brief Pointer on the data used to assembly Mat/vec with computeDenseBlockRHS() */
  void *dataVec;
  /*! \brief Offset on row and column when building sub-part of the FEM-BEM matrix */
  int rowOffset, colOffset;
  /*! \brief Dimensions in columns of the matrix

      Used in prepare_hmat() - and indirectly in computeDenseBlockFEMBEM() and CHAMELEON_build_callback_FEMBEM()
  */
  int colDim;
} contextTestFEMBEM;
/* ============================================================================================================ */
#ifndef HAVE_HMAT
// If we compile without hmat, we need these phony declarations to use prepare_block()/advanced_compute_hmat() in computeDenseBlockFEMBEM()
typedef struct hmat_block_info_struct {
  void * user_data;
  void (*release_user_data)(void*);
  char (*is_guaranteed_null_row)(const struct hmat_block_info_struct * block_info, int block_row_offset, int stratum);
  char (*is_guaranteed_null_col)(const struct hmat_block_info_struct * block_info, int block_col_offset, int stratum);
} hmat_block_info_t;
struct hmat_block_compute_context_t {
    void* user_data;
    int row_start, row_count, col_start, col_count;
    int stratum;
    void* block;
};
typedef enum {
    hmat_factorization_none = -1,
    hmat_factorization_lu,
    hmat_factorization_ldlt,
    hmat_factorization_llt
} hmat_factorization_t;
#endif
/* ============================================================================================================ */
int computeKernelBEM(double *coord1, double *coord2, int self, Z_type *kernel) ;
int produitClassiqueBEM(int ffar, void *sol, MPI_Comm myComm) ;
int produitClassique(void **sol, MPI_Comm myComm) ;
int computeRelativeError(void *sol, void *ref, double *eps) ;
int computeVecNorm(void *ref, double *norm);
int sommePara(double *buf) ;
int computeCoordCylinderMain(int i, double *coord) ;
int computeCoordCylinder(int i, double *coord) ;
int computeCoordCylinderDetail(int i, double *coord) ;
int initCylinder(int *argc, char ***argv) ;
int initCylinderDetail(int *argc, char ***argv) ;
int getMeshStep(double *m) ;
int getMeshStepDetail(double *m) ;
int initPipe(int *argc, char ***argv) ;
int computeCoordPipe(int i, double *coord) ;
int createFemMatrix() ;
int produitClassiqueFEM(void *sol, MPI_Comm myComm) ;
double* createPipe(void) ;
int computeKernelFEM(int i, int j, Z_type *kernel) ;
void computeSparseBlockFEMBEM(int *LigInf, int *LigSup, int *ColInf, int *ColSup, int *___Inf, int *___Sup, int *iloc, int *jloc, int *nnz, void **matComp, void *context);
int main(int argc, char **argv) ;
int computeRhs(void) ;
void computeDenseBlockData (int *LigInf, int *LigSup, int *ColInf, int *ColSup, int *___Inf, int *___Sup, int *iloc, int *jloc, int *tailleS, int *tailleL, void *bloc, void *context);
double getTime() ;
int displayArray(char *s, void *f, int m, int n) ;
int testHMAT(void) ;
int prepareTEST(void);
double* createCylinder(void) ;
void interactionKernel(void* data, int i, int j, void* result) ;
int printHelp() ;
void computeDenseBlockFEMBEM(int *LigInf, int *LigSup, int *ColInf, int *ColSup, int *___Inf, int *___Sup, int *iloc, int *jloc, int *tailleS, int *tailleL, void *bloc, void *context);
void computeDenseBlockFEMBEM_Cprec(int *LigInf, int *LigSup, int *ColInf, int *ColSup, int *___Inf, int *___Sup, int *iloc, int *jloc, int *tailleS, int *tailleL, void *bloc, void *context);
void prepare_hmat(int, int, int, int, int*, int*, int*, int*, void*, hmat_block_info_t *);
void advanced_compute_hmat(struct hmat_block_compute_context_t*);
int init_hmat_interface() ;
int readFlagsTestHMAT(int *argc, char ***argv) ;
int testCHAMELEON(void);
int testHLIBPRO(void);
int initHLIBPRO(int* argc, char*** argv) ;
/* ============================================================================================================ */
#endif
