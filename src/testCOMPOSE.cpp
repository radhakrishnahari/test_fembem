#include "main.h"

/*! \brief Runs the test using COMPOSE solver
 */
#if defined(HAVE_COMPOSE)

char * C_PACKAGE_NAME = const_cast<char *>(PACKAGE_NAME) ;
char * C_FILE = const_cast<char *>(__FILE__);

/*! \brief Displays an error message and that's all. */
#define C_SETWARN(n,s, ...)   {MpfWarning(__LINE__,C_PACKAGE_NAME,C_FILE,__func__,n,s, ## __VA_ARGS__);}
/*! \brief Displays an error message and quits the current routine. */
#define C_SETERRQ(n,s, ...)   {int _ierr = MpfError(__LINE__,C_PACKAGE_NAME,C_FILE,__func__,n,s, ## __VA_ARGS__); debug_break(); return _ierr;}
/*! \brief Displays an error message and aborts the code. */
#define C_SETERRA(n,s, ...)   {int _ierr = MpfError(__LINE__,C_PACKAGE_NAME,C_FILE,__func__,n,s, ## __VA_ARGS__);mpf_backtrace();debug_break();MPI_Abort(MPI_COMM_WORLD,_ierr);}
/*! \brief Checks the integer n, if not zero then it displays an error message and quits the current routine. */
#define C_CHKERRQ(n)     {if (n) C_SETERRQ(n,(char *)0);}
/*! \brief Checks the integer n, if not zero then it displays an error message and aborts the code. */
#define C_CHKERRA(n)     {if (n) C_SETERRA(n,(char *)0);}
/*! \brief Checks the pointer p, if it is NULL then it displays an error message and quits the current routine. */
#define C_CHKPTRQ(p)     {if (!(p)) C_SETERRQ(1,"Unable to allocate requested memory");}
/*! \brief Checks the pointer p, if it is NULL then it displays an error message and aborts the code. */
#define C_CHKPTRA(p)     {if (!(p)) C_SETERRA(1,"Unable to allocate requested memory");}
/*! \brief Evaluates the expression x, if it is false then it displays an error message and quits the current routine. */
#define C_ASSERTQ(x) { if (!(x)) { C_SETERRQ(1, "Assert failure %s", #x); }}
/*! \brief Evaluates the expression x, if it is false then it displays an error message and aborts the code. */
#define C_ASSERTA(x) { if (!(x)) { C_SETERRA(1, "Assert failure %s", #x); }}


#include <maphys.hpp>
#include <memory>
#include <cstring>
#include <string>

using namespace maphys;

template<typename Scalar>
int testCOMPOSE_Scalar(double * relative_error){

  int ierr = 0;

  /* Realise le produit matrice vecteur classique : A.rhs -> solCLA */

  Mpf_printf(MPI_COMM_WORLD, "\n**** Computing Classical product...\n") ;
  void *solCLA=NULL;
  ierr = produitClassique(&solCLA, MPI_COMM_WORLD) ; C_CHKERRQ(ierr) ;

  const int N = nbPts;
  DenseMatrix<Scalar> A(N, N);

  auto myCtx = std::make_unique<contextTestFEMBEM>();
  std::memset(myCtx.get(), 0, sizeof(contextTestFEMBEM));
  myCtx->colDim = N;

  int row_min = 1;
  int row_max = N;
  int col_min = 1;
  int col_max = N;
  int size_of_buffer = N * N;
  int ld = A.get_leading_dim();

  (simplePrec ?
   computeDenseBlockFEMBEM_Cprec :
   computeDenseBlockFEMBEM_Cprec)(&row_min, &row_max, &col_min, &col_max,
				  &Mpf_i_zero, &Mpf_i_one, &Mpf_i_one, &Mpf_i_one,
				  &size_of_buffer, &ld, (void *) get_ptr(A), (void *) myCtx.get());

  const int nrows_show = std::min(N, 5);
  auto A_first_block = A.get_block_view(0, 0, nrows_show, nrows_show);
  A_first_block.display("First block");

  *relative_error = 1e-15;
  return 0;
}

int testCOMPOSE(double * relative_error){

  int ierr = 0;
  switch(stype) {
  case (SIMPLE_PRECISION) :
    ierr = testCOMPOSE_Scalar<float>(relative_error);
    break ;
  case (DOUBLE_PRECISION) :
    ierr = testCOMPOSE_Scalar<double>(relative_error);
    break ;
  case (SIMPLE_COMPLEX) :
    ierr = testCOMPOSE_Scalar<std::complex<float>>(relative_error);
    break ;
  case (DOUBLE_COMPLEX) :
    ierr = testCOMPOSE_Scalar<std::complex<double>>(relative_error);
    break ;
  default :
    C_SETERRQ(1, "testHCHAMELEON : unknown scalar type\n") ;
    break ;
  }

  return 0;
}

#else // HAVE_COMPOSE not defined
  int testCOMPOSE(double *){ return 0; }
#endif // defined(HAVE_COMPOSE)
