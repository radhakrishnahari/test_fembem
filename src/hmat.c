#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "main.h"

int readFlagsTestHMAT(int *argc, char ***argv) {

  /* Flag to use optimized assembly or simple assembly */
  if (MpfArgHasName(argc, *argv, 1, "--use_simple_assembly")) {
    use_simple_assembly=1 ;
    Mpf_printf(MPI_COMM_WORLD, "Using simple assembly routine for HMAT\n") ;
  }

  /* Value of the Hmat clustering divider (number of children per box) */
  if (MpfArgGetInt(argc, *argv, 1, "--hmat_divider", &divider)) {
    Mpf_printf(MPI_COMM_WORLD, "Reading Hmat clustering divider = %d\n", divider) ;
    ASSERTQ(divider>1);
  }

  /* Flag to use Hmat shuffle clustering */
  if (MpfArgHasName(argc, *argv, 1, "--use_hmat_shuffle")) {
    use_hmat_shuffle=1;
    Mpf_printf(MPI_COMM_WORLD, "Using Hmat shuffle clustering\n") ;
  }

  /* Value of the Hmat shuffle clustering minimum divider (minimum number of children per box) */
  if (MpfArgGetInt(argc, *argv, 1, "--hmat_divider_min", &divider_min)) {
    Mpf_printf(MPI_COMM_WORLD, "Reading Hmat shuffle clustering minimum divider = %d\n", divider_min) ;
  }

  /* Value of the Hmat shuffle clustering maximum divider (maximum number of children per box) */
  if (MpfArgGetInt(argc, *argv, 1, "--hmat_divider_max", &divider_max)) {
    Mpf_printf(MPI_COMM_WORLD, "Reading Hmat shuffle clustering maximum divider = %d\n", divider_max) ;
    ASSERTQ(divider_max>1);
    ASSERTQ(divider_max>=divider_min);
  }

  return 0;
}

/* Simple assembly function, as needed by hmat */
void interactionKernel(void* data, int i, int j, void* result) {
  int ierr;
  double coord_i[4], coord_j[3];
  Z_type Aij=Mpf_z_zero, Bij=Mpf_z_zero ;

  // BEM part
  if (i<nbPtsBEM && j<nbPtsBEM) { // if testedModel is not _bem or _fembem, nbPtsBEM is 0
    ierr=computeCoordCylinder(i, &(coord_i[0])); CHKERRA(ierr);
    ierr=computeCoordCylinder(j, &(coord_j[0])); CHKERRA(ierr);
    ierr=computeKernelBEM(&(coord_i[0]), &(coord_j[0]), i==j, &Aij); CHKERRA(ierr);
  }

  // FEM part
  if (testedModel == _fembem || testedModel == _fem) {
    ierr=computeKernelFEM(i, j, &Bij); CHKERRA(ierr);
    Aij.r += Bij.r;
    Aij.i += Bij.i;
  }

  switch(stype) {
    case SIMPLE_PRECISION:
    case DOUBLE_PRECISION:
      *((double*)result) = Aij.r;
      break;
    case SIMPLE_COMPLEX:
    case DOUBLE_COMPLEX:
      *((Z_type*)result) = Aij;
      break;
    default:
      SETERRA(1, "Unknown stype");
  }

  return;
}

#ifdef HAVE_HMAT
/**
  This structure is a glue between hmat library and application.
*/
typedef struct {
  int row_start;
  int col_start;
  int row_count;
  int col_count;
  int* row_hmat2client;
  int* col_hmat2client;
  double (*row_points)[3];
  double (*col_points)[3];
  void* user_context;
  // To tag dofs used
  int *dof_col_used, *dof_row_used;
} block_data_t;

static void free_block_data(void *v) {
  block_data_t* p = (block_data_t*) v;
  if (p->col_points) MpfFree(p->col_points); p->col_points=NULL;
  if (p->row_points) MpfFree(p->row_points); p->row_points=NULL;
  if (p->dof_col_used) MpfFree(p->dof_col_used); p->dof_col_used=NULL;
  if (p->dof_row_used) MpfFree(p->dof_row_used); p->dof_row_used=NULL;
  if (p) MpfFree(p); p=NULL;
}

/** Callback for hmat block info */
static char is_guaranteed_null_row(const hmat_block_info_t * info, int index, int stratum) {
  block_data_t* b_data = (block_data_t*) info->user_data;
  ASSERTA(b_data);
  ASSERTA(b_data->dof_row_used);
  ASSERTA(index>=0 && index<b_data->row_count);
  ASSERTA (stratum == -1);
  return(!b_data->dof_row_used[index]);
}

/** Callback for hmat block info */
static char is_guaranteed_null_col(const hmat_block_info_t * info, int index, int stratum) {
  block_data_t* b_data = (block_data_t*) info->user_data;
  ASSERTA(b_data);
  ASSERTA(b_data->dof_col_used);
  ASSERTA(index>=0 && index<b_data->col_count);
  ASSERTA (stratum == -1);
  return(!b_data->dof_col_used[index]);
}

/**
  prepare_hmat is called by hmat library to prepare assembly of
  a cluster block.  We allocate a block_data_t, which is then
  passed to the advanced_compute_hmat function.  We have to store all
  datas needed by advanced_compute_hmat into this block_data_t structure.
*/
void
prepare_hmat(int row_start,
             int row_count,
             int col_start,
             int col_count,
             int *row_hmat2client,
             int *row_client2hmat,
             int *col_hmat2client,
             int *col_client2hmat,
             void *user_context,
             hmat_block_info_t * info)
{
  // silent unused variables warning
  (void)row_count, (void)col_count, (void)row_client2hmat, (void)col_client2hmat;
  info->user_data = MpfCalloc(1, sizeof(block_data_t));
  block_data_t* bdata = (block_data_t*) info->user_data;

  bdata->row_start       = row_start;
  bdata->col_start       = col_start;
  bdata->row_count       = row_count;
  bdata->col_count       = col_count;
  bdata->row_hmat2client = row_hmat2client;
  bdata->col_hmat2client = col_hmat2client;
  bdata->user_context    = (void*) user_context;
  info->release_user_data = free_block_data;

  /* Arrays to store non-null rows and columns */
  bdata->dof_row_used=(int*)MpfCalloc(row_count, sizeof(int)); CHKPTRA(bdata->dof_row_used);
  bdata->dof_col_used=(int*)MpfCalloc(col_count, sizeof(int)); CHKPTRA(bdata->dof_col_used);

  /* precompute and store the coordinates of the points (rows and columns)
     and tag BEM rows and columns as non-null
  */
  int i, j, col, row, ierr, pos;
  bdata->row_points=(double(*)[3])MpfCalloc(row_count, 3*sizeof(double)); CHKPTRA(bdata->row_points);
  for (i = 0; i < row_count; ++i) {
    row = bdata->row_hmat2client[i + bdata->row_start];
    if (row < nbPtsBEM) {
      ierr=computeCoordCylinder(row, (double*)&(bdata->row_points[i])); CHKERRA(ierr);
      bdata->dof_row_used[i]=1; // tag this row as non-null
    }
  }
  bdata->col_points=(double(*)[3])MpfCalloc(col_count, 3*sizeof(double)); CHKPTRA(bdata->col_points);
  for (j = 0; j < col_count; ++j) {
    col = bdata->col_hmat2client[j + bdata->col_start];
    if (col < nbPtsBEM) {
      ierr=computeCoordCylinder(col, (double*)&(bdata->col_points[j])); CHKERRA(ierr);
      bdata->dof_col_used[j]=1; // tag this column as non-null
    }
  }

  /* Identify non-null rows and columns in the FEM matrix */
  if (testedModel == _fembem || testedModel == _fem)
    for (i = 0; i < row_count; ++i) {
      // row index: 'i+row_start' in h-numbering, 'row' in client numbering
      row = bdata->row_hmat2client[i + row_start];
      // Line 'row' begins at position ptr_ordered_FEM[row] and ends before ptr_ordered_FEM[row+1]
      for (pos = ptr_ordered_FEM[row]; pos < ptr_ordered_FEM[row+1]; ++pos) {
        ASSERTA(z_matComp_FEM[pos].i == row);
        // column index: 'j+col_start' in h-numbering, 'col' in client numbering
        col = z_matComp_FEM[pos].j ;
        j = col_client2hmat[col]-col_start;
        if (j >= 0 && j < col_count) {
          // we have a non zero element in this block at position (i,j)
          bdata->dof_row_used[i]=1;
          bdata->dof_col_used[j]=1;
        }
      }
    }

  info->is_guaranteed_null_col = is_guaranteed_null_col;
  info->is_guaranteed_null_row = is_guaranteed_null_row;

}

/**
  Compute all values of a block and store them into an array,
  which had already been allocated by hmat.  There is no
  padding, all values computed in this block are contiguous,
  and stored in a column-major order.
  This block is not necessarily identical to the one previously
  processed by prepare_hmat, it may be a sub-block.  In fact,
  it is either the full block, or a full column, or a full row.
*/
void
advanced_compute_hmat(struct hmat_block_compute_context_t *b) {
  int i, j, ierr;
  double *dValues = (double *) b->block;
  block_data_t* bdata = (block_data_t*) b->user_data;
  int step = complexALGO ? 2 : 1;
  double (*row_point)[3];
  double (*col_point)[3];

  col_point=&(bdata->col_points[b->col_start]);
  for (j = 0; j < b->col_count; ++j, col_point++) {
    int col = bdata->col_hmat2client[j + b->col_start + bdata->col_start];

    row_point=&(bdata->row_points[b->row_start]);
    for (i = 0; i < b->row_count; ++i, dValues+=step, row_point++) {
      int row = bdata->row_hmat2client[i + b->row_start + bdata->row_start];
      Z_type Aij=Mpf_z_zero, Bij=Mpf_z_zero ;

      // BEM part
      if (row < nbPtsBEM && col < nbPtsBEM) {
        ierr=computeKernelBEM((double*)row_point, (double*)col_point, row==col, &Aij); CHKERRA(ierr);
      }

      // FEM part
      if (testedModel == _fembem || testedModel == _fem) {
        ierr=computeKernelFEM(row, col, &Bij); CHKERRA(ierr);
        Aij.r += Bij.r;
        Aij.i += Bij.i;
      }

      switch(stype) {
        case SIMPLE_PRECISION:
        case DOUBLE_PRECISION:
          *((double*)dValues) = Aij.r;
          break;
        case SIMPLE_COMPLEX:
        case DOUBLE_COMPLEX:
          *((Z_type*)dValues) = Aij;
          break;
        default:
          SETERRA(1, "Unknown stype");
      }

    } /* for (i = 0; ... */
  } /* for (j = 0; ... */
}
#endif
