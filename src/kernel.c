#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "main.h"
extern double meshStep;
int computeKernelBEM(double *coord1, double *coord2, int self, Z_type *kernel) {
  double r, v[3], k=0. ;

  v[0]=coord1[0]-coord2[0] ;
  v[1]=coord1[1]-coord2[1] ;
  v[2]=coord1[2]-coord2[2] ;
  r=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]) ;
  if (r<meshStep/2.) r=meshStep/2.;

  if (complexALGO) {
    k=2*M_PI/lambda;

    kernel->r=cos(k*r)/(M_PI*4.*r) ;
    kernel->i=sin(k*r)/(M_PI*4.*r) ;
  } else
    kernel->r=1./(M_PI*4.*r) ;

  if (symMatContent==0) { // non symmetric case
    // s = prod scal nu.r avec nu=(1,1,1)/sqrt(3)
    double s = (v[0]+v[1]+v[2])/1.7320508075688772;
    double fs=1+atan(s)/M_PI;
    kernel->r *= fs;
    kernel->i *= fs;
  }
  if (symMatContent==2 && self) { // symmetric positive definite case : add 'n.max(A)' times Identity
    kernel->r *= (double)nbPts;
  }
  return 0;
}

