#include "main.h"

#if defined(HAVE_CHAMELEON)
#include <maphys.hpp>

using namespace maphys;

void maphyspp_say_hello(){
  DenseMatrix<double> A({1, 2, 3, 4}, 2, 2);
  A.display("Hello A");
}

#endif // defined(HAVE_CHAMELEON)
