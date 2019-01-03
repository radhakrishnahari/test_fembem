#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "main.h"

int computeRhs(void) {
  double coord[3] ;
  int i, j, ierr ;
  Z_type *z_rhs=rhs ;
  D_type *d_rhs=rhs ;
  double small = simplePrec ? 1.e-20 : 1.e-100;
  int (*computeCoord)(int, double*) = testedModel == _bem ? computeCoordCylinder : computeCoordPipe ;

  for (i=0 ; i<nbPts ; i++)
    if (i % sparseRHS == 0) {
      ierr = computeCoord(i, &(coord[0])) ; CHKERRQ(ierr);
      for (j=0 ; j<nbRHS ; j++) {
        if (complexALGO) {
          z_rhs[i+j*nbPts].r=cos(coord[0]+coord[1]+coord[2])+sin(j) ;
          z_rhs[i+j*nbPts].i=coord[0]-coord[1]+coord[2]-cos(j) ;
        } else {
          d_rhs[i+j*nbPts]=cos(coord[0]+coord[1]+coord[2])+sin(j) ;
        }
      }
    } else {
      for (j=0 ; j<nbRHS ; j++) {
        if (complexALGO) {
          z_rhs[i+j*nbPts].r=small ;
          z_rhs[i+j*nbPts].i=small ;
        } else {
          d_rhs[i+j*nbPts]=small ;
        }
      }
    }
  
  return 0 ;
}

void computeDenseBlockData (int *LigInf, int *LigSup, int *ColInf, int *ColSup, int *___Inf, int *___Sup, int *iloc, int *jloc, int *tailleS, int *tailleL, void *bloc, void *context) {
  int tailleL__  ;
  int iloc_____  ;
  int jloc_____  ;
  int il,ic,inxBloc, inxGlob ;
  S_type *s_bloc=bloc ;
  D_type *d_bloc=bloc ;
  C_type *c_bloc=bloc ;
  Z_type *z_bloc=bloc ;
  ASSERTA(context);
  contextTestFEMBEM *myCtx = (contextTestFEMBEM *)context;
  Z_type *z_data=(Z_type *)myCtx->dataVec ;
  D_type *d_data=(D_type *)myCtx->dataVec ;

  tailleL__ = *tailleL   ;
  iloc_____ = *iloc   - 1;
  jloc_____ = *jloc   - 1;

  for (ic = ColInf[0]-1; ic < ColSup[0] ; ic++) {
    for (il = LigInf[0]-1; il < LigSup[0] ; il++) {
      inxBloc = tailleL__*(ic-ColInf[0]+1)  + il-LigInf[0]+1  + iloc_____ + jloc_____ * tailleL__ ;
      inxGlob = (ic + myCtx->colOffset) * nbPts + (il  + myCtx->rowOffset);

      switch (stype) {
        case SIMPLE_PRECISION:
          s_bloc[inxBloc] = (S_type)d_data[inxGlob];
          break;
        case DOUBLE_PRECISION:
          d_bloc[inxBloc] = d_data[inxGlob];
          break;
        case SIMPLE_COMPLEX:
          c_bloc[inxBloc].r = (S_type)z_data[inxGlob].r;
          c_bloc[inxBloc].i = (S_type)z_data[inxGlob].i;
          break;
        case DOUBLE_COMPLEX:
          z_bloc[inxBloc] = z_data[inxGlob];
          break;
        default:
          break;
      } /* switch (stype) ... */
    }
  }
}
