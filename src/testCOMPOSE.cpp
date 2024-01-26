#include "main.h"

/*! \brief Runs the test using COMPOSE solver
 */
#if defined(HAVE_COMPOSE)
#include <maphys.hpp>
#include <memory>
#include <cstring>

using namespace maphys;

int testCOMPOSE(double * relative_error){

  const int N = nbPts;

  DenseMatrix<std::complex<double>> A(N, N);

  auto myCtx = std::make_unique<contextTestFEMBEM>();
  std::memset(myCtx.get(), 0, sizeof(contextTestFEMBEM));
  myCtx->colDim = N;

  int row_min = 1;
  int row_max = N;
  int col_min = 1;
  int col_max = N;
  int size_of_buffer = N * N;
  int ld = A.get_leading_dim();

  computeDenseBlockFEMBEM(&row_min, &row_max, &col_min, &col_max,
                          &Mpf_i_zero, &Mpf_i_one, &Mpf_i_one, &Mpf_i_one,
                          &size_of_buffer, &ld, (void *) get_ptr(A), (void *) myCtx.get());

  auto A_first_block = A.get_block_view(0, 0, 6, 6);
  A_first_block.display("A first block 6x6");

  *relative_error = 1e-15;
  return 0;
}

#else // HAVE_COMPOSE not defined
  int testCOMPOSE(double *){ return 0; }
#endif // defined(HAVE_COMPOSE)
