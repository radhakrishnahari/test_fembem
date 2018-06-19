#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "main.h"

int computeRelativeError(void *sol, void *ref, double *eps) {
  int i, ierr, rank ;
  double normRef, normDelta ;
  Z_type *z_sol=sol, *z_ref=ref ;
  D_type *d_sol=sol, *d_ref=ref ;

  ierr = MPI_Comm_rank(MPI_COMM_WORLD, &rank); CHKERRQ(ierr);
  *eps=0.;
  if (rank==0) {
    normDelta=0. ;
    normRef=0. ;
    for (i=0 ; i<nbPts*nbRHS ; i++) {
      if (complexALGO) {
        normDelta += (z_sol[i].r-z_ref[i].r)*(z_sol[i].r-z_ref[i].r)+(z_sol[i].i-z_ref[i].i)*(z_sol[i].i-z_ref[i].i) ;
        normRef += z_ref[i].r*z_ref[i].r+z_ref[i].i*z_ref[i].i ;
      } else {
        normDelta += (d_sol[i]-d_ref[i])*(d_sol[i]-d_ref[i]);
        normRef += d_ref[i]*d_ref[i] ;
      }
    }
    if (normDelta==0.) /* To handle correctly the case where both vectors are null */
      *eps=0.;
    else
      *eps = sqrt(normDelta/normRef) ;
  }

  return 0 ;
}

int computeVecNorm(void *ref, double *norm) {
  int i, ierr, rank ;
  double normRef ;
  Z_type *z_ref=ref ;
  D_type *d_ref=ref ;

  ierr = MPI_Comm_rank(MPI_COMM_WORLD, &rank); CHKERRQ(ierr);
  *norm=0.;
  if (rank==0) {
    normRef=0. ;
    for (i=0 ; i<nbPts*nbRHS ; i++) {
      if (complexALGO) {
        normRef += z_ref[i].r*z_ref[i].r+z_ref[i].i*z_ref[i].i ;
      } else {
        normRef += d_ref[i]*d_ref[i] ;
      }
    }
    *norm = sqrt(normRef) ;
  }

  return 0 ;
}

int sommePara(double *buf) {
  int ierr, n ;

  n = (complexALGO?2:1)*nbPts*nbRHS ;
  /* En parallele, somme les resultats des differents processeurs vers tous les proc */
  /* MPI_Allreduce(sendbuf, recvbuf, count, datatype, op, comm) */
  ierr=MPI_Allreduce(MPI_IN_PLACE, buf, n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD) ; CHKERRQ(ierr) ;

  return 0 ;
}
