#include "math.h"
#include "stdlib.h"
#include "string.h"
#include "fix_aero_temp.h"
#include "domain.h"
#include "comm.h"
#include "surf.h"
#include "modify.h"
#include "compute.h"
#include "fix.h"
#include "input.h"
#include "universe.h"
#include "update.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

// Stefan-Boltzmann constants for different units and dimensions

#define SB_SI 5.670374419e-8
#define SB_CGS 5.670374419e-5

enum{INT,DOUBLE};                      // several files
enum{COMPUTE,FIX};

/* ---------------------------------------------------------------------- */

FixAeroTemp::FixAeroTemp(SPARTA *sparta, int narg, char **arg) :
  Fix(sparta, narg, arg)
{
  if (narg != 8) error->all(FLERR,"Illegal fix aero/temp command");

  if (surf->implicit)
    error->all(FLERR,"Cannot use fix aero/temp with implicit surfs");

  int igroup = surf->find_group(arg[2]);
  if (igroup < 0) error->all(FLERR,"Fix aero/temp group ID does not exist");
  groupbit = surf->bitmask[igroup];

  nevery = atoi(arg[3]);

  if (strncmp(arg[4],"c_",2) == 0) {
    source = COMPUTE;
    int n = strlen(arg[4]);
    id_qw = new char[n];
    strcpy(id_qw,&arg[4][2]);

    char *ptr = strchr(id_qw,'[');
    if (ptr) {
      if (id_qw[strlen(id_qw)-1] != ']')
        error->all(FLERR,"Invalid source in fix aero/temp command");
      qwindex = atoi(ptr+1);
      *ptr = '\0';
    } else qwindex = 0;

    // error checks

    icompute = modify->find_compute(id_qw);
    cqw = modify->compute[icompute];
    if (icompute < 0) error->all(FLERR,"Could not find fix aero/temp compute ID");
    if (cqw->per_surf_flag == 0)
      error->all(FLERR,"Fix aero/temp compute does not compute per-surf info");
    if (qwindex == 0 && cqw->size_per_surf_cols > 0)
      error->all(FLERR,"Fix aero/temp compute does not compute per-surf vector");
    if (qwindex > 0 && cqw->size_per_surf_cols == 0)
      error->all(FLERR,"Fix aero/temp compute does not compute per-surf array");
    if (qwindex > 0 && qwindex > cqw->size_per_surf_cols)
      error->all(FLERR,"Fix aero/temp compute array is accessed out-of-range");

  } else if (strncmp(arg[4],"f_",2) == 0) {
    source = FIX;
    int n = strlen(arg[4]);
    id_qw = new char[n];
    strcpy(id_qw,&arg[4][2]);

    char *ptr = strchr(id_qw,'[');
    if (ptr) {
      if (id_qw[strlen(id_qw)-1] != ']')
        error->all(FLERR,"Invalid source in fix aero/temp command");
      qwindex = atoi(ptr+1);
      *ptr = '\0';
    } else qwindex = 0;

    // error checks

    ifix = modify->find_fix(id_qw);
    fqw = modify->fix[ifix];
    if (ifix < 0) error->all(FLERR,"Could not find fix aero/temp fix ID");
    if (fqw->per_surf_flag == 0)
      error->all(FLERR,"Fix aero/temp fix does not compute per-surf info");
    if (qwindex == 0 && fqw->size_per_surf_cols > 0)
      error->all(FLERR,"Fix aero/temp fix does not compute per-surf vector");
    if (qwindex > 0 && fqw->size_per_surf_cols == 0)
      error->all(FLERR,"Fix aero/temp fix does not compute per-surf array");
    if (qwindex > 0 && qwindex > fqw->size_per_surf_cols)
      error->all(FLERR,"Fix aero/temp fix array is accessed out-of-range");
    if (nevery % fqw->per_surf_freq)
      error->all(FLERR,"Fix aero/temp source not computed at compatible times");

  } else error->all(FLERR,"Invalid source in fix aero/temp command");

  twall = input->numeric(FLERR,arg[5]);
  if (twall <= 0.0) error->all(FLERR,"Fix aero/temp initial temp <= 0.0");

  int n = strlen(arg[6]) + 1;
  char *id_custom = new char[n];
  strcpy(id_custom,arg[6]);

  // check if custom attribute already exists, due to restart file
  // else create per-surf temperature vector

  tindex = surf->find_custom(id_custom);
  if (tindex < 0) tindex = surf->add_custom(id_custom,DOUBLE,0);
  delete [] id_custom;

  aerorank = atoi(arg[7]);

  // Establishes intercommunicator with AERO-S
  setup_aero_comm();
  firstflag = 1;
}

/* ---------------------------------------------------------------------- */

FixAeroTemp::~FixAeroTemp()
{
  delete [] id_qw;
  delete [] localqwvector;
  delete [] tempfromaero;
  surf->remove_custom(tindex);
}

/* ---------------------------------------------------------------------- */

int FixAeroTemp::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixAeroTemp::init()
{
  if (!firstflag) return;
  firstflag = 0;

  // one-time initialization of temperature for all surfs in custom vector

  double *tvector = surf->edvec[surf->ewhich[tindex]];
  int nsown = surf->nown;
  localqwvector = new double[nsown];
  tempfromaero = new double[nsown];

  for (int i = 0; i < nsown; i++) {
    tvector[i] = twall;
  }
}

/* ----------------------------------------------------------------------
   compute new surface element temperatures based on heat flux
   only invoked once every Nevery steps
------------------------------------------------------------------------- */

void FixAeroTemp::end_of_step()
{
  int m,mask;
  double qw;

  int me = comm->me;
  int nprocs = comm->nprocs;
  int dimension = domain->dimension;
  int distributed = surf->distributed;

  Surf::Line *lines;
  Surf::Tri *tris;

  if (distributed) {
    lines = surf->mylines;
    tris = surf->mytris;
  } else {
    lines = surf->lines;
    tris = surf->tris;
  }

  double *tcustom = surf->edvec[surf->ewhich[tindex]];
  int nsown = surf->nown;
  
  
  if (qwindex == 0) {
    double *qwvector;
    if (source == COMPUTE) {
      cqw->post_process_surf();
      qwvector = cqw->vector_surf;
    } else qwvector = fqw->vector_surf;

    // Send element fluxes
    send_nodal_flux(qwvector);

    // Receive temperature from AERO-S
    recv_elem_temp(tempfromaero);

    for (int i = 0; i < nsown; i++) {
      if (!distributed) m = me + i*nprocs;
      else m = i;
      if (dimension == 2) mask = lines[m].mask;
      else mask = tris[m].mask;
      if (mask & groupbit) {
        tcustom[i] = tempfromaero[i];
      }
    }
  } else {
    double **qwarray;
    if (source == COMPUTE) {
      cqw->post_process_surf();
      qwarray = cqw->array_surf;
    } else qwarray = fqw->array_surf;

    int icol = qwindex - 1;

    for (int i = 0; i < nsown; i++) {
      localqwvector[i] = qwarray[i][icol];
    }

    // 2. Gather all fluxes to AERO root (rank 0 on AERO side)
    send_nodal_flux(localqwvector);

    // 3. Receive temperature data from AERO
    recv_elem_temp(tempfromaero);

    for (int i = 0; i < nsown; i++) {
      if (!distributed) m = me + i*nprocs;
      else m = i;
      if (dimension == 2) mask = lines[m].mask;
      else mask = tris[m].mask;
      if (mask & groupbit) {
        tcustom[i] = tempfromaero[i];
      }
    }
  }

  // flag custom attribute as updated
  surf->estatus[tindex] = 0;
}

void FixAeroTemp::send_nodal_flux(double* qwvector) {
  int nsown = surf->nown;
  MPI_Gatherv(qwvector, nsown, MPI_DOUBLE,
              nullptr, nullptr, nullptr, MPI_DOUBLE,
              0, aero_comm);
}

void FixAeroTemp::recv_elem_temp(double* tvector) {
  int nsown = surf->nown;
  MPI_Scatterv(nullptr, nullptr, nullptr, MPI_DOUBLE,
                tvector, nsown, MPI_DOUBLE,
                0, aero_comm);
}

void FixAeroTemp::setup_aero_comm() {

#define MAX_CODES 6
#define SPARTA_ID 5

if (aero_comm == MPI_COMM_NULL) {
  int i = 2;
  int tag;
  if (SPARTA_ID < i)
    tag = MAX_CODES*(SPARTA_ID+1)+i+1;
  else
    tag = MAX_CODES*(i+1)+SPARTA_ID+1;
  
  MPI_Intercomm_create(universe->uorig, 0, MPI_COMM_WORLD, aerorank, tag, &aero_comm);

  int nsown = surf->nown;
  MPI_Gather(&nsown, 1, MPI_INT,
            nullptr, 0, MPI_INT,
            0, aero_comm);  // Use root rank of receiver group
}
  

}