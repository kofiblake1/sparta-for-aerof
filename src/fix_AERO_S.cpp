#include "math.h"
#include "stdlib.h"
#include "string.h"
#include "fix_AERO_S.h"
#include "domain.h"
#include "comm.h"
#include "surf.h"
#include "modify.h"
#include "compute.h"
#include "fix.h"
#include "input.h"
#include "variable.h"
#include "universe.h"
#include "update.h"
#include "memory.h"
#include "error.h"

#include "grid.h"

using namespace SPARTA_NS;

// Stefan-Boltzmann constants for different units and dimensions

#define SB_SI 5.670374419e-8
#define SB_CGS 5.670374419e-5

enum{INT,DOUBLE};                      // several files
enum{COMPUTE,FIX};
enum{UNKNOWN,OUTSIDE,INSIDE,OVERLAP};           // several files

/* ---------------------------------------------------------------------- */

FixAERO_S::FixAERO_S(SPARTA *sparta, int narg, char **arg) :
  Fix(sparta, narg, arg)
{
  // Number of arguments check
  if (narg != 13) error->all(FLERR,"Illegal fix AERO_S command");

  // Surface check
  if (!surf->exist) {
    error->all(FLERR,"Cannot fix AERO_S with no surf elements are defined");
  }
  if (surf->implicit)
    error->all(FLERR,"Cannot use fix AERO_S with implicit surfs");
  dim = domain->dimension;
  // Sets group bitmask
  int igroup = surf->find_group(arg[2]);
  if (igroup < 0) error->all(FLERR,"Fix AERO_S group ID does not exist");
  groupbit = surf->bitmask[igroup];

  // Sets wall temperature
  twall = atof(arg[3]);

  // Subcycle frequencies for thermal and structural updates
  nevery = 1;
  nevery_thermal = atoi(arg[4]);
  nevery_structural = atoi(arg[5]);
  

  /* ------------ Surface heat flux source ------------ */
  // arg[5] needs a compute or fix for surface heat flux
  if (strncmp(arg[6],"c_",2) == 0) {
    source_qw = COMPUTE;
    int n = strlen(arg[6]);
    id_qw = new char[n];
    strcpy(id_qw,&arg[6][2]);

    char *ptr = strchr(id_qw,'[');
    if (ptr) {
      if (id_qw[strlen(id_qw)-1] != ']')
        error->all(FLERR,"Invalid source_qw in fix AERO_S command");
      qwindex = atoi(ptr+1);
      *ptr = '\0';
    } else qwindex = 0;

    // error checks

    icompute_qw = modify->find_compute(id_qw);
    cqw = modify->compute[icompute_qw];
    if (icompute_qw < 0) error->all(FLERR,"Could not find fix AERO_S compute ID");
    if (cqw->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf info");
    if (qwindex == 0 && cqw->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf vector");
    if (qwindex > 0 && cqw->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf array");
    if (qwindex > 0 && qwindex > cqw->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S compute array is accessed out-of-range");

  } else if (strncmp(arg[6],"f_",2) == 0) {
    source_qw = FIX;
    int n = strlen(arg[6]);
    id_qw = new char[n];
    strcpy(id_qw,&arg[6][2]);

    char *ptr = strchr(id_qw,'[');
    if (ptr) {
      if (id_qw[strlen(id_qw)-1] != ']')
        error->all(FLERR,"Invalid source_qw in fix AERO_S command");
      qwindex = atoi(ptr+1);
      *ptr = '\0';
    } else qwindex = 0;

    // error checks

    ifix_qw = modify->find_fix(id_qw);
    fqw = modify->fix[ifix_qw];
    if (ifix_qw < 0) error->all(FLERR,"Could not find fix AERO_S fix ID");
    if (fqw->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf info");
    if (qwindex == 0 && fqw->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf vector");
    if (qwindex > 0 && fqw->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf array");
    if (qwindex > 0 && qwindex > fqw->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S fix array is accessed out-of-range");
    if (nevery_thermal % fqw->per_surf_freq)
      error->all(FLERR,"Fix AERO_S source_qw not computed at compatible times");

  } else error->all(FLERR,"Invalid source_qw in fix AERO_S command");

  /* ------------ Surface pressure source ------------ */
  // arg[6] needs a compute or fix for surface pressure in x direction
  if (strncmp(arg[7],"c_",2) == 0) {
    source_px = COMPUTE;
    int n = strlen(arg[7]);
    id_px = new char[n];
    strcpy(id_px,&arg[7][2]);

    char *ptr = strchr(id_px,'[');
    if (ptr) {
      if (id_px[strlen(id_px)-1] != ']')
        error->all(FLERR,"Invalid source_px in fix AERO_S command");
      pxindex = atoi(ptr+1);
      *ptr = '\0';
    } else pxindex = 0;

    // error checks

    icompute_px = modify->find_compute(id_px);
    cpx = modify->compute[icompute_px];
    if (icompute_px < 0) error->all(FLERR,"Could not find fix AERO_S compute ID");
    if (cpx->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf info");
    if (pxindex == 0 && cpx->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf vector");
    if (pxindex > 0 && cpx->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf array");
    if (pxindex > 0 && pxindex > cpx->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S compute array is accessed out-of-range");

  } else if (strncmp(arg[7],"f_",2) == 0) {
    source_px = FIX;
    int n = strlen(arg[7]);
    id_px = new char[n];
    strcpy(id_px,&arg[7][2]);

    char *ptr = strchr(id_px,'[');
    if (ptr) {
      if (id_px[strlen(id_px)-1] != ']')
        error->all(FLERR,"Invalid source_px in fix AERO_S command");
      pxindex = atoi(ptr+1);
      *ptr = '\0';
    } else pxindex = 0;

    // error checks

    ifix_px = modify->find_fix(id_px);
    fpx = modify->fix[ifix_px];
    if (ifix_px < 0) error->all(FLERR,"Could not find fix AERO_S fix ID");
    if (fpx->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf info");
    if (pxindex == 0 && fpx->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf vector");
    if (pxindex > 0 && fpx->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf array");
    if (pxindex > 0 && pxindex > fpx->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S fix array is accessed out-of-range");
    if (nevery_structural % fpx->per_surf_freq)
      error->all(FLERR,"Fix AERO_S source_px not computed at compatible times");

  } else error->all(FLERR,"Invalid source_px in fix AERO_S command");

// arg[7] needs a compute or fixfor surface pressure in y direction
  if (strncmp(arg[8],"c_",2) == 0) {
    source_py = COMPUTE;
    int n = strlen(arg[8]);
    id_py = new char[n];
    strcpy(id_py,&arg[8][2]);

    char *ptr = strchr(id_py,'[');
    if (ptr) {
      if (id_py[strlen(id_py)-1] != ']')
        error->all(FLERR,"Invalid source_py in fix AERO_S command");
      pyindex = atoi(ptr+1);
      *ptr = '\0';
    } else pyindex = 0;

    // error checks

    icompute_py = modify->find_compute(id_py);
    cpy = modify->compute[icompute_py];
    if (icompute_py < 0) error->all(FLERR,"Could not find fix AERO_S compute ID");
    if (cpy->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf info");
    if (pyindex == 0 && cpy->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf vector");
    if (pyindex > 0 && cpy->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S compute does not compute per-surf array");
    if (pyindex > 0 && pyindex > cpy->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S compute array is accessed out-of-range");

  } else if (strncmp(arg[8],"f_",2) == 0) {
    source_py = FIX;
    int n = strlen(arg[8]);
    id_py = new char[n];
    strcpy(id_py,&arg[8][2]);

    char *ptr = strchr(id_py,'[');
    if (ptr) {
      if (id_py[strlen(id_py)-1] != ']')
        error->all(FLERR,"Invalid source_py in fix AERO_S command");
      pyindex = atoi(ptr+1);
      *ptr = '\0';
    } else pyindex = 0;

    // error checks

    ifix_py = modify->find_fix(id_py);
    fpy = modify->fix[ifix_py];
    if (ifix_py < 0) error->all(FLERR,"Could not find fix AERO_S fix ID");
    if (fpy->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf info");
    if (pyindex == 0 && fpy->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf vector");
    if (pyindex > 0 && fpy->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S fix does not compute per-surf array");
    if (pyindex > 0 && pyindex > fpy->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S fix array is accessed out-of-range");
    if (nevery_structural % fpy->per_surf_freq)
      error->all(FLERR,"Fix AERO_S source_py not computed at compatible times");

  } else error->all(FLERR,"Invalid source_py in fix AERO_S command");
  

  // Create per-surf temperature vector
  int n = strlen(arg[9]) + 1;
  char *id_temp = new char[n];
  strcpy(id_temp,arg[9]);

  // check if custom attribute already exists, due to restart file
  // else create per-surf temperature vector

  tindex = surf->find_custom(id_temp);
  if (tindex < 0) tindex = surf->add_custom(id_temp,DOUBLE,0);
  delete [] id_temp;


  // Create per-surf velocity array
  // always 3 columns (vx,vy,vz), even for 2D runs, so this custom
  // attribute can be referenced directly by surf_collide diffuse's
  // "translate/custom" option, which requires a 3-column double array;
  // update_vel() zeroes the 3rd (z) column for 2D runs

  n = strlen(arg[10]) + 1;
  char *id_vel = new char[n];
  strcpy(id_vel,arg[10]);

  // check if custom attribute already exists, due to restart file
  // else create per-surf velocity array

  velindex = surf->find_custom(id_vel);
  if (velindex < 0) velindex = surf->add_custom(id_vel,DOUBLE,3);
  delete [] id_vel;

  firstflag = 1;

  // STRUCTURAL SIDE
  ntimestep_original = update->ntimestep;

  // make copy of original lines or tris
  // to pass to movesurf->move_lines() or movesurf->move_tris()

  nsurf = surf->nsurf;
  lastlines = NULL;
  lasttris = NULL;
  
  if (dim == 2) {
    lastlines = (Surf::Line *)
      memory->smalloc(nsurf*sizeof(Surf::Line),"fix/AERO_S:lastlines");
    memcpy(lastlines,surf->lines,nsurf*sizeof(Surf::Line));
  } else if (dim == 3) {
    lasttris = (Surf::Tri *)
      memory->smalloc(nsurf*sizeof(Surf::Tri),"fix/AERO_S:lasttris");
    memcpy(lasttris,surf->tris,nsurf*sizeof(Surf::Tri));
  }

  // pselect = 1 if point is moved, else 0

  if (dim == 2)
    memory->create(pselect,2*surf->nsurf,"move_surf:pselect");
  else
    memory->create(pselect,3*surf->nsurf,"move_surf:pselect");



}

/* ---------------------------------------------------------------------- */

FixAERO_S::~FixAERO_S()
{
  // fprintf(stderr, "About to delete ids\n");
  delete [] id_qw;
  delete [] id_px;
  delete [] id_py;
  // delete [] localqwvector;
  // delete [] tempfromaero;

  // fprintf(stderr, "About to delete buffers\n");
  delete [] qw_buf;
  delete [] p_buf;
  delete [] px_buf;
  delete [] py_buf;
  delete [] t_buf;
  delete [] disp_buf_aero;
  delete [] vel_buf;
  delete [] p_t0;
  delete [] disp_buf_sparta;
  delete [] disp_buf_prev;

  // fprintf(stderr, "deleting the rest\n");
  surf->remove_custom(tindex);
  surf->remove_custom(velindex);
  memory->destroy(pselect);
}

/* ---------------------------------------------------------------------- */

int FixAERO_S::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixAERO_S::init()
{
  if (!firstflag) return;
  firstflag = 0;

  // Set timesteps
  dt_thermal = nevery_thermal * update->dt;
  dt_struct = nevery_structural * update->dt;

  // Establish intercommunicator with AERO-S
  //dim = domain->dimension;
  setup_aero_comm();

  // Initialize buffers for data transfer
  int nsown = surf->nown;
  int nsurf = surf->nsurf;
  int numDOF = nsurf * dim * 2;
  
  qw_buf    = new double[nsown];
  t_buf     = new double[nsown];
  p_buf     = new double[nsown * dim];
  px_buf    = new double[nsown];
  py_buf    = new double[nsown];
  disp_buf_aero   = new double[nsurf * dim];
  vel_buf   = new double[nsown * dim];

  disp_buf_sparta = new double[numDOF];
  disp_buf_prev = new double[numDOF];
  p_t0 = new double[numDOF];

  if (AERO_HEAT_RANK >= 0) {
    // Initialize temperature and displacements at initial timestep
    recv_temp();
    update_temp();
  }

  if (AERO_STRUCT_RANK >= 0) {

    // one-time initialization of temperature for all surfs in custom vector
    double *tvector = surf->edvec[surf->ewhich[tindex]];
    // int nsown = surf->nown;
    for (int i = 0; i < nsown; i++)
      tvector[i] = twall;

    // Initialize buffer of initial positions
    Surf::Line *lines = surf->lines;
    double *p1, *p2;
    int elemInd = 0;
    for (int elem = 0; elem < surf->nsurf; elem++) {
      p1 = lines[elem].p1;
      p2 = lines[elem].p2;
      p_t0[elemInd] = p1[0];
      p_t0[elemInd+1] = p1[1];
      p_t0[elemInd+2] = p2[0];
      p_t0[elemInd+3] = p2[1];
      
      disp_buf_sparta[elemInd]   = 0.0;
      disp_buf_sparta[elemInd+1] = 0.0;
      disp_buf_sparta[elemInd+2] = 0.0;
      disp_buf_sparta[elemInd+3] = 0.0;

      disp_buf_prev[elemInd]   = 0.0;
      disp_buf_prev[elemInd+1] = 0.0;
      disp_buf_prev[elemInd+2] = 0.0;
      disp_buf_prev[elemInd+3] = 0.0;

      elemInd += dim * 2;
    }
    // [DEBUG - disabled for clean production output]
    // fprintf(stderr, "Calling SPARTA side init\n");
    update_force();
    send_force();
  }
}

void FixAERO_S::do_thermal_update() {
  update_heat_flux();
  send_heat_flux();
  recv_temp();
  update_temp();
}

void FixAERO_S::do_structural_update() {
  update_force();
  send_force();
  recv_disp();
  update_pos();
  recv_vel();
  update_vel();
}

// NOTE: the experimental incremental-motion path (update_pos_experiment(),
// see below) expects disp_buf_prev to be snapshotted from disp_buf_sparta
// right before recv_disp() overwrites it, and structural_substep reset to
// 0, each time a new target arrives. That bookkeeping was removed from
// the active do_structural_update() above when reverting to the original
// one-shot-jump behavior; re-add it here if re-enabling the experiment.

void FixAERO_S::send_heat_flux() {
  int nsown = surf->nown;
  MPI_Gatherv(qw_buf, nsown, MPI_DOUBLE,
              nullptr, nullptr, nullptr, MPI_DOUBLE,
              0, AERO_S_heat_comm);
}

void FixAERO_S::send_force() {
  int nsown = surf->nown;
  MPI_Gatherv(p_buf, nsown * dim, MPI_DOUBLE,
              nullptr, nullptr, nullptr, MPI_DOUBLE,
              0, AERO_S_struct_comm);
}

void FixAERO_S::recv_temp() {
  int nsown = surf->nown;
  MPI_Scatterv(nullptr, nullptr, nullptr, MPI_DOUBLE,
                t_buf, nsown, MPI_DOUBLE,
                0, AERO_S_heat_comm);
}

void FixAERO_S::recv_disp() {
  // [DEBUG - disabled for clean production output]
  // if (comm->me == 0)
  //   fprintf(stderr, "Receiving displacements from AERO-S\n");
  int nsurf = surf->nsurf;
  int numDOF = nsurf * dim * 2;
  // fprintf(stderr, "nsurf: %d\n", nsurf);
  // All SPARTA ranks participate in the broadcast
  // AERO root uses MPI_ROOT, SPARTA ranks use MPI_PROC_NULL
  MPI_Bcast(disp_buf_sparta, numDOF, MPI_DOUBLE,
            0, AERO_S_struct_comm);

  // [DEBUG - disabled for clean production output]
  // if (comm->me == 0)
  //   fprintf(stderr, "Finished receiving displacements from AERO-S\n");
}

void FixAERO_S::recv_vel() {
  int nsown = surf->nown;
  MPI_Scatterv(nullptr, nullptr, nullptr, MPI_DOUBLE,
                vel_buf, nsown * dim, MPI_DOUBLE,
                0, AERO_S_struct_comm);
}

void FixAERO_S::update_temp() {
  int m,mask;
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

  // Reference to actual temperature to update
  double *t_act = surf->edvec[surf->ewhich[tindex]];

  // Loop thorugh surface elements and update temperature
  int nsown = surf->nown;
  for (int i = 0; i < nsown; i++) {
      if (!distributed) m = me + i*nprocs;
      else m = i;
      if (dimension == 2) mask = lines[m].mask;
      else mask = tris[m].mask;
      if (mask & groupbit) {
        t_act[i] = t_buf[i];
      }
  }

  // flag custom attribute as updated
  surf->estatus[tindex] = 0;
}

void FixAERO_S::update_pos() {
  // fraction = fraction of Nlarge represented by this timestep

  bigint nelapsed = update->ntimestep - ntimestep_original;
  // double fraction = 1.0*nelapsed / nlarge;

  // sort particles

  if (particle->exist) particle->sort();

  // movesurf moves surface vertices

  if (dim == 2) {
    move_lines();
  } else {
    error->all(FLERR,"Cannot yet support AERO-S with three dimensions");
  }

  // assign split cell particles to parent split cell
  // assign surfs to grid cells

  grid->unset_neighbors();
  grid->remove_ghosts();

  if (grid->nsplitlocal) {
    Grid::ChildCell *cells = grid->cells;
    int nglocal = grid->nlocal;
    for (int icell = 0; icell < nglocal; icell++)
      if (cells[icell].nsplit > 1)
        grid->combine_split_cell_particles(icell,1);
  }

  grid->clear_surf();
  grid->surf2grid(1,0);

  // re-setup owned and ghost cell info

  grid->setup_owned();
  grid->acquire_ghosts();
  grid->reset_neighbors();
  comm->reset_neighbors();

  // flag cells and corners as OUTSIDE or INSIDE

  grid->set_inout();
  grid->type_check(0);

  // remove particles as needed due to surface move
  // set ndeleted for scalar output

  if (particle->exist) ndeleted = remove_particles();

  // notify all classes that store per-grid data that grid may have changed

  grid->notify_changed();
}

/* ----------------------------------------------------------------------
   Experimental incremental (interpolated) surface-position update - moves
   the surface a fraction of the way from disp_buf_prev (the displacement
   last fully applied) toward disp_buf_sparta (the latest target received
   from AERO-S) every timestep, instead of jumping straight to the target
   in one shot like update_pos() above. Mirrors how fix move/surf
   (move_surf.cpp) spreads its own surface motion over "nlarge" steps via
   a fraction. Not currently called anywhere - do_structural_update() no
   longer maintains disp_buf_prev/structural_substep (see the NOTE just
   above do_structural_update()), so re-enabling this requires restoring
   that bookkeeping too.
------------------------------------------------------------------------- */

void FixAERO_S::update_pos_experiment() {
  structural_substep++;
  double fraction = (double) structural_substep / nevery_structural;
  if (fraction > 1.0) fraction = 1.0;

  // sort particles

  if (particle->exist) particle->sort();

  // movesurf moves surface vertices

  if (dim == 2) {
    move_lines_experiment(fraction);
  } else {
    error->all(FLERR,"Cannot yet support AERO-S with three dimensions");
  }

  // assign split cell particles to parent split cell
  // assign surfs to grid cells

  grid->unset_neighbors();
  grid->remove_ghosts();

  if (grid->nsplitlocal) {
    Grid::ChildCell *cells = grid->cells;
    int nglocal = grid->nlocal;
    for (int icell = 0; icell < nglocal; icell++)
      if (cells[icell].nsplit > 1)
        grid->combine_split_cell_particles(icell,1);
  }

  grid->clear_surf();
  grid->surf2grid(1,0);

  // re-setup owned and ghost cell info

  grid->setup_owned();
  grid->acquire_ghosts();
  grid->reset_neighbors();
  comm->reset_neighbors();

  // flag cells and corners as OUTSIDE or INSIDE

  grid->set_inout();
  grid->type_check(0);

  // remove particles as needed due to surface move
  // set ndeleted for scalar output
  //
  // aggressive (wipe every particle in any surface-adjacent split/overlap
  // cell) only on the final sub-step of this coupling interval, i.e. once
  // the surface has reached its full new position - see
  // remove_particles_experiment()

  int aggressive = (structural_substep >= nevery_structural) ? 1 : 0;
  if (particle->exist) ndeleted = remove_particles_experiment(aggressive);

  // notify all classes that store per-grid data that grid may have changed

  grid->notify_changed();
}

void FixAERO_S::update_vel() {
  int m,mask;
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

  // reference to actual per-surf velocity array (owned surfs) to update
  // columns are always vx,vy,vz (3 columns, see constructor), but
  // vel_buf received from AERO-S only carries "dim" components per
  // element (AERO-S has no 3rd structural DOF to track in a 2D run),
  // so the z component is explicitly zeroed here for 2D

  double **v_act = surf->edarray[surf->ewhich[velindex]];

  // loop through surface elements and update velocity, same pattern as
  // update_temp(): index i is this rank's owned-surf index, m is the
  // corresponding global surf index (used only for the group mask check)

  int nsown = surf->nown;
  for (int i = 0; i < nsown; i++) {
      if (!distributed) m = me + i*nprocs;
      else m = i;
      if (dimension == 2) mask = lines[m].mask;
      else mask = tris[m].mask;
      if (mask & groupbit) {
        v_act[i][0] = vel_buf[i*dim];
        v_act[i][1] = vel_buf[i*dim + 1];
        v_act[i][2] = (dim == 3) ? vel_buf[i*dim + 2] : 0.0;

        // [DEBUG - disabled for clean production output]
        // fprintf(stderr,
        //         "[fix AERO_S] rank %d: owned surf %d (global %d) vel = "
        //         "(%.6e, %.6e, %.6e)\n",
        //         me, i, m, v_act[i][0], v_act[i][1], v_act[i][2]);
      }
  }

  // flag custom attribute as updated, so any consumer of it
  // (e.g. surf_collide diffuse's "translate/custom" option) knows to
  // re-spread the owned values to its local+ghost copy

  surf->estatus[velindex] = 0;
}

void FixAERO_S::update_heat_flux() {
  // int m,mask;
  // double qw;

  int me = comm->me;
  int nprocs = comm->nprocs;
  int dimension = domain->dimension;
  int distributed = surf->distributed;
  int nsown = surf->nown;
  
  if (qwindex == 0) {
    // double *qwvector;
    if (source_qw == COMPUTE) {
      cqw->post_process_surf();
      qw_buf = cqw->vector_surf;
    } else qw_buf = fqw->vector_surf;
  } else {
    double **qwarray;
    if (source_qw == COMPUTE) {
      cqw->post_process_surf();
      qwarray = cqw->array_surf;
    } else {
      qwarray = fqw->array_surf;
      }

    int icol = qwindex - 1;
    for (int i = 0; i < nsown; i++) {
      qw_buf[i] = qwarray[i][icol];
    }
  }
}

void FixAERO_S::update_force() {
  int me = comm->me;
  int nprocs = comm->nprocs;
  int dimension = domain->dimension;
  int distributed = surf->distributed;
  int nsown = surf->nown;
  
  // Loads up px buffer
  if (pxindex == 0) {
    // if (comm->me == 0) fprintf(stderr,"debug: made it here1\n");
    if (source_px == COMPUTE) {
      cpx->post_process_surf();
      px_buf = cpx->vector_surf;
    } else px_buf = fpx->vector_surf;

  } else {
    // if (comm->me == 0) fprintf(stderr,"debug: made it here2\n");
    double **pxarray;
    if (source_px == COMPUTE) {
      cpx->post_process_surf();
      pxarray = cpx->array_surf;
    } else pxarray = fpx->array_surf;
    // if (comm->me == 0) fprintf(stderr,"debug: made it here3\n");
    int icol = pxindex - 1;
 //    fprintf(stderr, "alright\n");
    for (int i = 0; i < nsown; i++) {
      
      px_buf[i] = pxarray[i][icol];
      // if (comm->me == 0) fprintf(stderr, "pxarray[%d][%d] = %f\n", i, icol, pxarray[i][icol]);
    }
  }
  // fprintf(stderr, "here2\n");
  // Loads up py buffer
  if (pyindex == 0) {
    if (source_py == COMPUTE) {
      cpy->post_process_surf();
      py_buf = cpy->vector_surf;
    } else py_buf = fpy->vector_surf;

  } else {
    double **pyarray;
    if (source_py == COMPUTE) {
      cpy->post_process_surf();
      pyarray = cpy->array_surf;
    } else pyarray = fpy->array_surf;

    int icol = pyindex - 1;

    for (int i = 0; i < nsown; i++) {
      py_buf[i] = pyarray[i][icol];
    }
  }
   //fprintf(stderr, "here3\n");
  // Should implement for more than two dimensions eventually
  int global_ind = 0;
  if (dim == 2) {
    for (int i = 0; i < nsown; i++) {
      p_buf[global_ind]     = px_buf[i];
      p_buf[global_ind + 1] = py_buf[i];
      // if (comm->me == 0) {
      //   fprintf(stderr, "p_buf[%d] = %.12f\n", global_ind, p_buf[global_ind]);
      //   fprintf(stderr, "p_buf[%d] = %.12f\n", global_ind+1, p_buf[global_ind+1]);
      // }
      global_ind += dim;
      
    }
  }
  else {
  }
}

void FixAERO_S::move_lines()
{
  if (groupbit == 1) {
    connect_2d_pre();
  }
  translate_2d();
  if (groupbit == 1) {
    connect_2d_post();
  }

  surf->compute_line_normal(0);

  // check that all points are still inside simulation box

  surf->check_point_inside(0);
}

void FixAERO_S::translate_2d()
{
  double *p1,*p2;

  Surf::Line *lines = surf->lines;
  int nsurf = surf->nsurf;

  for (int i = 0; i < 2*nsurf; i++) pselect[i] = 0;

  double DS = 1.0; //debug scale
  int surfindex = 0;
  for (int i = 0; i < nsurf; i++) {
    if (!(lines[i].mask & groupbit)) continue;
    p1 = lines[i].p1;
    p2 = lines[i].p2;

    p1[0] = p_t0[surfindex]+ DS*disp_buf_sparta[surfindex];
    p1[1] = p_t0[surfindex+1] + DS*disp_buf_sparta[surfindex+1];
    pselect[2*i] = 1;

    p2[0] = p_t0[surfindex+2] + DS*disp_buf_sparta[surfindex+2];
    p2[1] = p_t0[surfindex+3] + DS*disp_buf_sparta[surfindex+3];
    pselect[2*i+1] = 1;

    surfindex += 2*dim;
  }
}

// Experimental incremental (interpolated) counterpart to move_lines()/
// translate_2d() above. Not currently called anywhere; kept for
// reference. See update_pos_experiment().

void FixAERO_S::move_lines_experiment(double fraction)
{
  if (groupbit == 1) {
    connect_2d_pre();
  }
  translate_2d_experiment(fraction);
  if (groupbit == 1) {
    connect_2d_post();
  }

  surf->compute_line_normal(0);

  // check that all points are still inside simulation box

  surf->check_point_inside(0);
}

void FixAERO_S::translate_2d_experiment(double fraction)
{
  double *p1,*p2;

  Surf::Line *lines = surf->lines;
  int nsurf = surf->nsurf;

  for (int i = 0; i < 2*nsurf; i++) pselect[i] = 0;

  // interpolate from the displacement last fully applied (disp_buf_prev)
  // toward the latest target received from AERO-S (disp_buf_sparta),
  // rather than jumping straight to the target - see update_pos_experiment()

  int surfindex = 0;
  for (int i = 0; i < nsurf; i++) {
    if (!(lines[i].mask & groupbit)) continue;
    p1 = lines[i].p1;
    p2 = lines[i].p2;

    p1[0] = p_t0[surfindex] + disp_buf_prev[surfindex] +
      fraction*(disp_buf_sparta[surfindex]-disp_buf_prev[surfindex]);
    p1[1] = p_t0[surfindex+1] + disp_buf_prev[surfindex+1] +
      fraction*(disp_buf_sparta[surfindex+1]-disp_buf_prev[surfindex+1]);
    pselect[2*i] = 1;

    p2[0] = p_t0[surfindex+2] + disp_buf_prev[surfindex+2] +
      fraction*(disp_buf_sparta[surfindex+2]-disp_buf_prev[surfindex+2]);
    p2[1] = p_t0[surfindex+3] + disp_buf_prev[surfindex+3] +
      fraction*(disp_buf_sparta[surfindex+3]-disp_buf_prev[surfindex+3]);
    pselect[2*i+1] = 1;

    surfindex += 2*dim;
  }
}

bigint FixAERO_S::remove_particles()
{
  int isurf,nsurf;
  surfint *csurfs;

  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;
  int delflag = 0;

  for (int icell = 0; icell < nglocal; icell++) {

    // cell is inside surfs
    // remove particles in case it wasn't before

    if (cinfo[icell].type == INSIDE) {
      if (cinfo[icell].count) delflag = 1;
      particle->remove_all_from_cell(cinfo[icell].first);
      cinfo[icell].count = 0;
      cinfo[icell].first = -1;
      continue;
    }

    // cell has surfs or is split
    // if m < nsurf, loop over csurfs did not finish
    // which means cell contains a moved surf, so delete all its particles

    if (cells[icell].nsurf && cells[icell].nsplit >= 1) {
      nsurf = cells[icell].nsurf;
      csurfs = cells[icell].csurfs;

      int m;
      if (dim == 2) {
        for (m = 0; m < nsurf; m++) {
          isurf = csurfs[m];
          if (pselect[2*isurf]) break;
          if (pselect[2*isurf+1]) break;
        }
      } else {
        for (m = 0; m < nsurf; m++) {
          isurf = csurfs[m];
          if (pselect[3*isurf]) break;
          if (pselect[3*isurf+1]) break;
          if (pselect[3*isurf+2]) break;
        }
      }

      if (m < nsurf) {
        if (cinfo[icell].count) delflag = 1;
        particle->remove_all_from_cell(cinfo[icell].first);
        cinfo[icell].count = 0;
        cinfo[icell].first = -1;
      }
    }

    if (cells[icell].nsplit > 1)
      grid->assign_split_cell_particles(icell);
  }

  int nlocal_old = particle->nlocal;
  if (delflag) particle->compress_rebalance();
  bigint delta = nlocal_old - particle->nlocal;
  bigint ndeleted;
  MPI_Allreduce(&delta,&ndeleted,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  return ndeleted;
}

// Experimental counterpart to remove_particles() above: adds a per-cell
// degenerate-cut-volume check (run every call, catching cells whose cut
// volume went to ~0 from the surface sweeping through a slightly
// different intersection configuration - the same quantity
// Collide::collisions() checks at collide.cpp:481) and gates the original
// "any surface-adjacent cell touched by the moved surf" wipe behind an
// "aggressive" flag, intended to only be set on the final sub-step of a
// structural coupling interval (see update_pos_experiment()) rather than
// every sub-step - see the discussion in the conversation history around
// why running that branch every sub-step drains particles out of the
// whole domain. Not currently called anywhere; kept for reference.

bigint FixAERO_S::remove_particles_experiment(int aggressive)
{
  int isurf,nsurf;
  surfint *csurfs;

  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;
  int delflag = 0;

  for (int icell = 0; icell < nglocal; icell++) {

    if (cinfo[icell].type == INSIDE) {
      if (cinfo[icell].count) delflag = 1;
      particle->remove_all_from_cell(cinfo[icell].first);
      cinfo[icell].count = 0;
      cinfo[icell].first = -1;
      continue;
    }

    if (cells[icell].nsurf && cells[icell].nsplit >= 1) {

      int degenerate = (cinfo[icell].volume / cinfo[icell].weight == 0.0);

      int touched = 0;
      if (aggressive) {
        nsurf = cells[icell].nsurf;
        csurfs = cells[icell].csurfs;

        int m;
        if (dim == 2) {
          for (m = 0; m < nsurf; m++) {
            isurf = csurfs[m];
            if (pselect[2*isurf]) break;
            if (pselect[2*isurf+1]) break;
          }
        } else {
          for (m = 0; m < nsurf; m++) {
            isurf = csurfs[m];
            if (pselect[3*isurf]) break;
            if (pselect[3*isurf+1]) break;
            if (pselect[3*isurf+2]) break;
          }
        }
        touched = (m < nsurf);
      }

      if (degenerate || touched) {
        if (cinfo[icell].count) delflag = 1;
        particle->remove_all_from_cell(cinfo[icell].first);
        cinfo[icell].count = 0;
        cinfo[icell].first = -1;
      }
    }

    if (cells[icell].nsplit > 1)
      grid->assign_split_cell_particles(icell);
  }

  int nlocal_old = particle->nlocal;
  if (delflag) particle->compress_rebalance();
  bigint delta = nlocal_old - particle->nlocal;
  bigint ndeleted;
  MPI_Allreduce(&delta,&ndeleted,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  return ndeleted;
}

void FixAERO_S::connect_2d_pre()
{
  // hash for end points of moved lines
  // key = end point
  // value = global index (0 to 2*Nline-1) of the point
  // NOTE: could prealloc hash to correct size here

  hash = new MyHash();

  // add moved points to hash

  double *p1,*p2;
  OnePoint3d key;

  Surf::Line *lines = surf->lines;
  int nsurf_loc = surf->nsurf;

  for (int i = 0; i < nsurf_loc; i++) {
    if (!(lines[i].mask & groupbit)) continue;
    p1 = lines[i].p1;
    p2 = lines[i].p2;
    key.pt[0] = p1[0]; key.pt[1] = p1[1]; key.pt[2] = 0.0;
    if (hash->find(key) == hash->end()) (*hash)[key] = 2*i+0;
    key.pt[0] = p2[0]; key.pt[1] = p2[1]; key.pt[2] = 0.0;
    if (hash->find(key) == hash->end()) (*hash)[key] = 2*i+1;
  }
}

void FixAERO_S::connect_2d_post()
{
  // check if non-moved points are in hash
  // if so, set their coords to matching point
  // set pselect for newly moved points so remove_particles() will work

  int m,value,j,jwhich;
  double *p[2],*q;
  OnePoint3d key;

  Surf::Line *lines = surf->lines;
  int nsurf_loc = surf->nsurf;

  for (int i = 0; i < nsurf_loc; i++) {
    if (lines[i].mask & groupbit) continue;
    p[0] = lines[i].p1;
    p[1] = lines[i].p2;

    for (m = 0; m < 2; m++) {
      key.pt[0] = p[m][0]; key.pt[1] = p[m][1]; key.pt[2] = 0.0;
      if (hash->find(key) != hash->end()) {
        value = (*hash)[key];
        j = value/2;
        jwhich = value % 2;
        if (jwhich == 0) q = lines[j].p1;
        else q = lines[j].p2;
        p[m][0] = q[0];
        p[m][1] = q[1];
        if (m == 0) pselect[2*i] = 1;
        else pselect[2*i+1] = 1;
      }
    }
  }

  // free the hash

  delete hash;
}


void FixAERO_S::end_of_step() {
  counter++;
  thermal_counter++;
  if (thermal_counter % nevery_thermal == 0 && AERO_HEAT_RANK >= 0) {
    do_thermal_update();
    thermal_counter = 0;
  }

  structural_counter++;
  if (structural_counter % nevery_structural == 0 && AERO_STRUCT_RANK >= 0) {
    do_structural_update();
    structural_counter = 0;
  }

  // if (comm->me == 0) fprintf(stderr,"counter: %d\n", counter);
}

/* Sets up intercommunicators between heat and structural AERO runs */
void FixAERO_S::setup_aero_comm() {

#define MAX_CODES 6
#define FLUID_ID 0
#define STRUC_ID 1
#define HEAT_ID  2
#define EMBED_ID 3
#define HYGRO_ID 4
#define SPARTA_ID 5

int* newleaders = new int[MAX_CODES];

int idx = input->variable->find("newleaders");
if (idx < 0) error->all(FLERR, "Variable 'newleaders' not found");

char *varname = (char*)"newleaders";
for (int i = 0; i < MAX_CODES; i++) {
    char *val = input->variable->retrieve(varname);
    if (!val) {
        newleaders[i] = -1;  // default if variable is exhausted
    } else {
        newleaders[i] = atoi(val);
        // advance to next value
        int flag = input->variable->next(1, &varname);
        if (flag) {
            // variable is exhausted after this
            for (int j = i + 1; j < MAX_CODES; j++)
                newleaders[j] = -1;
            break;
        }
    }
}

AERO_HEAT_RANK = newleaders[HEAT_ID] >= 0 ? newleaders[HEAT_ID] : -1;
AERO_STRUCT_RANK = newleaders[STRUC_ID] >= 0 ? newleaders[STRUC_ID] : -1;

for (int i=0; i<MAX_CODES; ++i) {
  if (i != SPARTA_ID && newleaders[i] >= 0) {
    int tag;
    if (SPARTA_ID < i)
    tag = MAX_CODES*(SPARTA_ID+1)+i+1;
    else
    tag = MAX_CODES*(i+1)+SPARTA_ID+1;
    
    if (i == STRUC_ID) {
      MPI_Intercomm_create(universe->uorig, 0, MPI_COMM_WORLD, newleaders[i], tag, &AERO_S_struct_comm);
    } else if (i == HEAT_ID) {
      MPI_Intercomm_create(universe->uorig, 0, MPI_COMM_WORLD, newleaders[i], tag, &AERO_S_heat_comm);
    }
  }
}

int sparta_rank;
MPI_Comm_rank(universe->uorig, &sparta_rank);

// Setup for fluid thermal sim, might move to own function
if (AERO_HEAT_RANK >= 0) {
  if (sparta_rank == 0) {
    fprintf(stderr,"Initializing SPARTA with AERO-S: Thermal \n", AERO_HEAT_RANK);
    fprintf(stderr,"Thermal subcycling every %d SPARTA timesteps \n", nevery_thermal);
  }
  int nsown = surf->nown;
  MPI_Gather(&nsown, 1, MPI_INT,
            nullptr, 0, MPI_INT,
            AERO_HEAT_RANK, AERO_S_heat_comm);  // Use root rank of receiver group
#define SUBCYCLE_THERM_INT 954956
#define DT_THERMAL_INT 954957
  if (sparta_rank == 0) {
      MPI_Send(&nevery_thermal, 1, MPI_INT, 0, SUBCYCLE_THERM_INT, AERO_S_heat_comm);
      MPI_Send(&dt_thermal, 1, MPI_DOUBLE, 0, DT_THERMAL_INT, AERO_S_heat_comm);
    }
}

if (AERO_STRUCT_RANK >= 0) {
  // fprintf(stderr,"Running SPARTA with AERO-S: Structural\n");
  int nsown = surf->nown;
  MPI_Gather(&nsown, 1, MPI_INT,
            nullptr, 0, MPI_INT,
            AERO_STRUCT_RANK, AERO_S_struct_comm);  // Use root rank of receiver group
#define DIM_INT 954954
#define SUBCYCLE_STRUCT_INT 954955
#define DT_STRUCT_INT 954958
  // SPARTA side (sending)
  if (sparta_rank == 0) {
    fprintf(stderr,"Initializing SPARTA with AERO-S: Structural \n", AERO_HEAT_RANK);
    fprintf(stderr,"Structural subcycling every %d SPARTA timesteps \n", nevery_structural);
  }

  if (sparta_rank == 0) {
      MPI_Send(&dim, 1, MPI_INT, 0, DIM_INT, AERO_S_struct_comm);
      MPI_Send(&nevery_structural, 1, MPI_INT, 0, SUBCYCLE_STRUCT_INT, AERO_S_struct_comm);
      MPI_Send(&dt_struct, 1, MPI_DOUBLE, 0, DT_STRUCT_INT, AERO_S_struct_comm);
  }

}

  
delete [] newleaders;

}
