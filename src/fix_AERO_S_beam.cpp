#include "math.h"
#include "stdlib.h"
#include "string.h"
#include <fstream>
#include <sstream>
#include <string>
#include "fix_AERO_S_beam.h"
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

enum{INT,DOUBLE};
enum{COMPUTE,FIX};
enum{UNKNOWN,OUTSIDE,INSIDE,OVERLAP};

// Must match Hetero.d/SpartaBeamExchanger.h on the AERO-S side exactly -
// these are raw MPI tags, not shared via any common header since SPARTA
// and AERO-S are separate binaries/codebases.
#define SUBCYCLE_BEAM_INT 954959
#define DT_BEAM_INT        954960

/* ---------------------------------------------------------------------- */

FixAEROSBeam::FixAEROSBeam(SPARTA *sparta, int narg, char **arg) :
  Fix(sparta, narg, arg)
{
  // fix ID AERO_S_beam group-ID nevery_structural px-source py-source
  //     mapping-file vel-attr-name
  // Reads the "newleaders" input variable, matching fix_AERO_S.cpp exactly
  // - SpartaAeroInterface/main.cpp injects a variable by that literal,
  // hardcoded name (define_index(sparta_ptr, "newleaders", ...)) and is
  // not modified for this coupling path, so this fix must read the same
  // name. Safe because this fix always runs in its own separate MPMD job
  // (see plan) - fix_AERO_S is never loaded in the same SPARTA process, so
  // there is no shared-cursor conflict in practice.
  if (narg != 8) error->all(FLERR,"Illegal fix AERO_S_beam command");

  if (!surf->exist)
    error->all(FLERR,"Cannot fix AERO_S_beam with no surf elements are defined");
  if (surf->implicit)
    error->all(FLERR,"Cannot use fix AERO_S_beam with implicit surfs");
  dim = domain->dimension;
  if (dim != 2)
    error->all(FLERR,"Fix AERO_S_beam only supports 2D SPARTA runs (v1)");

  int igroup = surf->find_group(arg[2]);
  if (igroup < 0) error->all(FLERR,"Fix AERO_S_beam group ID does not exist");
  groupbit = surf->bitmask[igroup];

  nevery = 1;
  nevery_structural = atoi(arg[3]);

  /* ------------ Surface pressure source (px) ------------ */
  if (strncmp(arg[4],"c_",2) == 0) {
    source_px = COMPUTE;
    int n = strlen(arg[4]);
    id_px = new char[n];
    strcpy(id_px,&arg[4][2]);

    char *ptr = strchr(id_px,'[');
    if (ptr) {
      if (id_px[strlen(id_px)-1] != ']')
        error->all(FLERR,"Invalid source_px in fix AERO_S_beam command");
      pxindex = atoi(ptr+1);
      *ptr = '\0';
    } else pxindex = 0;

    icompute_px = modify->find_compute(id_px);
    cpx = modify->compute[icompute_px];
    if (icompute_px < 0) error->all(FLERR,"Could not find fix AERO_S_beam compute ID");
    if (cpx->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf info");
    if (pxindex == 0 && cpx->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf vector");
    if (pxindex > 0 && cpx->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf array");
    if (pxindex > 0 && pxindex > cpx->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S_beam compute array is accessed out-of-range");

  } else if (strncmp(arg[4],"f_",2) == 0) {
    source_px = FIX;
    int n = strlen(arg[4]);
    id_px = new char[n];
    strcpy(id_px,&arg[4][2]);

    char *ptr = strchr(id_px,'[');
    if (ptr) {
      if (id_px[strlen(id_px)-1] != ']')
        error->all(FLERR,"Invalid source_px in fix AERO_S_beam command");
      pxindex = atoi(ptr+1);
      *ptr = '\0';
    } else pxindex = 0;

    ifix_px = modify->find_fix(id_px);
    fpx = modify->fix[ifix_px];
    if (ifix_px < 0) error->all(FLERR,"Could not find fix AERO_S_beam fix ID");
    if (fpx->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf info");
    if (pxindex == 0 && fpx->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf vector");
    if (pxindex > 0 && fpx->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf array");
    if (pxindex > 0 && pxindex > fpx->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S_beam fix array is accessed out-of-range");
    if (nevery_structural % fpx->per_surf_freq)
      error->all(FLERR,"Fix AERO_S_beam source_px not computed at compatible times");

  } else error->all(FLERR,"Invalid source_px in fix AERO_S_beam command");

  /* ------------ Surface pressure source (py) ------------ */
  if (strncmp(arg[5],"c_",2) == 0) {
    source_py = COMPUTE;
    int n = strlen(arg[5]);
    id_py = new char[n];
    strcpy(id_py,&arg[5][2]);

    char *ptr = strchr(id_py,'[');
    if (ptr) {
      if (id_py[strlen(id_py)-1] != ']')
        error->all(FLERR,"Invalid source_py in fix AERO_S_beam command");
      pyindex = atoi(ptr+1);
      *ptr = '\0';
    } else pyindex = 0;

    icompute_py = modify->find_compute(id_py);
    cpy = modify->compute[icompute_py];
    if (icompute_py < 0) error->all(FLERR,"Could not find fix AERO_S_beam compute ID");
    if (cpy->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf info");
    if (pyindex == 0 && cpy->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf vector");
    if (pyindex > 0 && cpy->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S_beam compute does not compute per-surf array");
    if (pyindex > 0 && pyindex > cpy->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S_beam compute array is accessed out-of-range");

  } else if (strncmp(arg[5],"f_",2) == 0) {
    source_py = FIX;
    int n = strlen(arg[5]);
    id_py = new char[n];
    strcpy(id_py,&arg[5][2]);

    char *ptr = strchr(id_py,'[');
    if (ptr) {
      if (id_py[strlen(id_py)-1] != ']')
        error->all(FLERR,"Invalid source_py in fix AERO_S_beam command");
      pyindex = atoi(ptr+1);
      *ptr = '\0';
    } else pyindex = 0;

    ifix_py = modify->find_fix(id_py);
    fpy = modify->fix[ifix_py];
    if (ifix_py < 0) error->all(FLERR,"Could not find fix AERO_S_beam fix ID");
    if (fpy->per_surf_flag == 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf info");
    if (pyindex == 0 && fpy->size_per_surf_cols > 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf vector");
    if (pyindex > 0 && fpy->size_per_surf_cols == 0)
      error->all(FLERR,"Fix AERO_S_beam fix does not compute per-surf array");
    if (pyindex > 0 && pyindex > fpy->size_per_surf_cols)
      error->all(FLERR,"Fix AERO_S_beam fix array is accessed out-of-range");
    if (nevery_structural % fpy->per_surf_freq)
      error->all(FLERR,"Fix AERO_S_beam source_py not computed at compatible times");

  } else error->all(FLERR,"Invalid source_py in fix AERO_S_beam command");

  // Per-surf velocity array (3 columns always, matches surf_collide diffuse
  // "translate/custom" convention - see fix_AERO_S.cpp)
  int n_velname = strlen(arg[7]) + 1;
  id_vel = new char[n_velname];
  strcpy(id_vel, arg[7]);

  velindex = surf->find_custom(id_vel);
  if (velindex < 0) velindex = surf->add_custom(id_vel,DOUBLE,3);

  read_mapping_file(arg[6]);

  firstflag = 1;
  structural_counter = 0;
  ntimestep_original = update->ntimestep;

  nsurf = surf->nsurf;
  lastlines = (Surf::Line *)
    memory->smalloc(nsurf*sizeof(Surf::Line),"fix/AERO_S_beam:lastlines");
  memcpy(lastlines,surf->lines,nsurf*sizeof(Surf::Line));

  memory->create(pselect,2*nsurf,"fix/AERO_S_beam:pselect");

  px_buf = py_buf = p_buf = nullptr;
  nodeDispVel_ = p_t0_node_ = nullptr;
}

/* ---------------------------------------------------------------------- */

FixAEROSBeam::~FixAEROSBeam()
{
  delete [] id_px;
  delete [] id_py;
  delete [] id_vel;
  delete [] lineNode0_;
  delete [] lineNode1_;

  delete [] px_buf;
  delete [] py_buf;
  delete [] p_buf;
  delete [] nodeDispVel_;
  delete [] p_t0_node_;

  memory->sfree(lastlines);
  surf->remove_custom(velindex);
  memory->destroy(pselect);
}

/* ---------------------------------------------------------------------- */

// Parses only what this fix needs from the {title}_beam_mapping.txt file:
// the NODE_PROJECTIONS row count (numBoundaryNodes_) and the
// SPARTA_LINE_TOPOLOGY section (which surf line connects which two SPARTA
// nodes). xi/gap/beam_elem/adjacency are AERO-S-side-only data (consumed by
// SpartaBeamExchanger) and are not needed here.
void FixAEROSBeam::read_mapping_file(const char *filename)
{
  std::ifstream in(filename);
  if (!in) error->all(FLERR,"Fix AERO_S_beam: cannot open mapping file");

  std::string line;
  auto seekSection = [&](const std::string &name) -> bool {
    in.clear();
    in.seekg(0);
    std::string marker = "# SECTION " + name;
    while (std::getline(in, line))
      if (line.compare(0, marker.size(), marker) == 0) return true;
    return false;
  };
  auto nextData = [&]() -> bool {
    while (std::getline(in, line)) {
      while (!line.empty() && (line.back()=='\r' || line.back()=='\n' || line.back()==' '))
        line.pop_back();
      if (line.empty()) continue;
      if (line.compare(0, 10, "# SECTION ") == 0) return false; // hit next section header
      if (line[0] == '#') continue; // column-header comment - skip, not a stop
      return true;
    }
    return false;
  };

  if (!seekSection("NODE_PROJECTIONS"))
    error->all(FLERR,"Fix AERO_S_beam: mapping file has no NODE_PROJECTIONS section");
  int count = 0;
  while (nextData()) {
    std::istringstream ss(line);
    int a;
    if (!(ss >> a)) break;
    count++;
  }
  numBoundaryNodes_ = count;
  if (numBoundaryNodes_ == 0)
    error->all(FLERR,"Fix AERO_S_beam: no NODE_PROJECTIONS rows read from mapping file");

  if (!seekSection("SPARTA_LINE_TOPOLOGY"))
    error->all(FLERR,"Fix AERO_S_beam: mapping file has no SPARTA_LINE_TOPOLOGY section");

  int nsurf_local = surf->nsurf;
  lineNode0_ = new int[nsurf_local];
  lineNode1_ = new int[nsurf_local];
  for (int i = 0; i < nsurf_local; i++) { lineNode0_[i] = -1; lineNode1_[i] = -1; }

  while (nextData()) {
    std::istringstream ss(line);
    int elemId, n1, n2;
    if (!(ss >> elemId >> n1 >> n2)) break;
    if (elemId < 1 || elemId > nsurf_local)
      error->all(FLERR,"Fix AERO_S_beam: SPARTA_LINE_TOPOLOGY element id out of range");
    lineNode0_[elemId-1] = n1 - 1; // 0-based
    lineNode1_[elemId-1] = n2 - 1;
  }
}

/* ---------------------------------------------------------------------- */

int FixAEROSBeam::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixAEROSBeam::init()
{
  if (!firstflag) return;
  firstflag = 0;

  dt_struct = nevery_structural * update->dt;

  setup_aero_comm_beam();

  int nsown = surf->nown;
  px_buf = new double[nsown];
  py_buf = new double[nsown];
  p_buf  = new double[nsown * 2];

  nodeDispVel_ = new double[4 * numBoundaryNodes_];
  p_t0_node_   = new double[2 * numBoundaryNodes_];
  for (int i = 0; i < numBoundaryNodes_; i++) {
    nodeDispVel_[4*i+0] = nodeDispVel_[4*i+1] = 0.0;
    nodeDispVel_[4*i+2] = nodeDispVel_[4*i+3] = 0.0;
  }

  // Record reference (x,y) per SPARTA node from the current (undeformed)
  // surface line endpoints. Every line touching a given node writes the
  // same physical coordinate, so redundant writes are harmless.
  Surf::Line *lines = surf->lines;
  for (int i = 0; i < surf->nsurf; i++) {
    if (!(lines[i].mask & groupbit)) continue;
    int n0 = lineNode0_[i], n1 = lineNode1_[i];
    if (n0 < 0 || n1 < 0) continue;
    p_t0_node_[2*n0+0] = lines[i].p1[0];
    p_t0_node_[2*n0+1] = lines[i].p1[1];
    p_t0_node_[2*n1+0] = lines[i].p2[0];
    p_t0_node_[2*n1+1] = lines[i].p2[1];
  }

  if (AERO_BEAM_RANK >= 0) {
    update_force_beam();
    send_force_beam();
  }
}

void FixAEROSBeam::do_structural_update_beam() {
  update_force_beam();
  send_force_beam();
  recv_nodal_disp_vel_beam();
  update_pos_beam();
  update_vel_beam();
}

/* ---------------------------------------------------------------------- */

void FixAEROSBeam::update_force_beam() {
  int nsown = surf->nown;

  if (pxindex == 0) {
    if (source_px == COMPUTE) { cpx->post_process_surf(); px_buf = cpx->vector_surf; }
    else px_buf = fpx->vector_surf;
  } else {
    double **pxarray;
    if (source_px == COMPUTE) { cpx->post_process_surf(); pxarray = cpx->array_surf; }
    else pxarray = fpx->array_surf;
    int icol = pxindex - 1;
    for (int i = 0; i < nsown; i++) px_buf[i] = pxarray[i][icol];
  }

  if (pyindex == 0) {
    if (source_py == COMPUTE) { cpy->post_process_surf(); py_buf = cpy->vector_surf; }
    else py_buf = fpy->vector_surf;
  } else {
    double **pyarray;
    if (source_py == COMPUTE) { cpy->post_process_surf(); pyarray = cpy->array_surf; }
    else pyarray = fpy->array_surf;
    int icol = pyindex - 1;
    for (int i = 0; i < nsown; i++) py_buf[i] = pyarray[i][icol];
  }

  for (int i = 0; i < nsown; i++) {
    p_buf[2*i]   = px_buf[i];
    p_buf[2*i+1] = py_buf[i];
  }
}

void FixAEROSBeam::send_force_beam() {
  int nsown = surf->nown;
  MPI_Gatherv(p_buf, nsown * 2, MPI_DOUBLE,
              nullptr, nullptr, nullptr, MPI_DOUBLE,
              0, AERO_S_beam_comm);
}

void FixAEROSBeam::recv_nodal_disp_vel_beam() {
  MPI_Bcast(nodeDispVel_, 4 * numBoundaryNodes_, MPI_DOUBLE,
            0, AERO_S_beam_comm);
}

/* ---------------------------------------------------------------------- */

void FixAEROSBeam::update_pos_beam() {
  if (particle->exist) particle->sort();

  move_lines_beam();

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

  grid->setup_owned();
  grid->acquire_ghosts();
  grid->reset_neighbors();
  comm->reset_neighbors();

  grid->set_inout();
  grid->type_check(0);

  if (particle->exist) ndeleted = remove_particles();

  grid->notify_changed();
}

void FixAEROSBeam::move_lines_beam()
{
  if (groupbit == 1) connect_2d_pre();
  translate_2d_beam();
  if (groupbit == 1) connect_2d_post();

  surf->compute_line_normal(0);
  surf->check_point_inside(0);
}

void FixAEROSBeam::translate_2d_beam()
{
  Surf::Line *lines = surf->lines;
  int nsurf_local = surf->nsurf;

  for (int i = 0; i < 2*nsurf_local; i++) pselect[i] = 0;

  for (int i = 0; i < nsurf_local; i++) {
    if (!(lines[i].mask & groupbit)) continue;
    int n0 = lineNode0_[i], n1 = lineNode1_[i];
    if (n0 < 0 || n1 < 0)
      error->one(FLERR,"Fix AERO_S_beam: surf line in group has no mapping entry");

    double *p1 = lines[i].p1;
    double *p2 = lines[i].p2;

    p1[0] = p_t0_node_[2*n0+0] + nodeDispVel_[4*n0+0];
    p1[1] = p_t0_node_[2*n0+1] + nodeDispVel_[4*n0+1];
    pselect[2*i] = 1;

    p2[0] = p_t0_node_[2*n1+0] + nodeDispVel_[4*n1+0];
    p2[1] = p_t0_node_[2*n1+1] + nodeDispVel_[4*n1+1];
    pselect[2*i+1] = 1;
  }
}

void FixAEROSBeam::update_vel_beam() {
  int me = comm->me;
  int nprocs = comm->nprocs;
  int distributed = surf->distributed;

  Surf::Line *lines = distributed ? surf->mylines : surf->lines;

  double **v_act = surf->edarray[surf->ewhich[velindex]];

  int nsown = surf->nown;
  for (int i = 0; i < nsown; i++) {
    int m = distributed ? i : me + i*nprocs;
    if (!(lines[m].mask & groupbit)) continue;

    int n0 = lineNode0_[m], n1 = lineNode1_[m];
    if (n0 < 0 || n1 < 0) continue;

    v_act[i][0] = 0.5 * (nodeDispVel_[4*n0+2] + nodeDispVel_[4*n1+2]);
    v_act[i][1] = 0.5 * (nodeDispVel_[4*n0+3] + nodeDispVel_[4*n1+3]);
    v_act[i][2] = 0.0;
  }

  surf->estatus[velindex] = 0;
}

/* ----------------------------------------------------------------------
   Identical logic to fix_AERO_S.cpp's connect_2d_pre/post and
   remove_particles() - duplicated rather than shared, so this file has no
   compile-time or runtime dependency on fix_AERO_S.{h,cpp}.
------------------------------------------------------------------------- */

void FixAEROSBeam::connect_2d_pre()
{
  hash = new MyHash();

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

void FixAEROSBeam::connect_2d_post()
{
  int m,value,jwhich;
  double *p[2],*q;
  OnePoint3d key;

  Surf::Line *lines = surf->lines;
  int nsurf_loc = surf->nsurf;

  for (int i = 0; i < nsurf_loc; i++) {
    if (lines[i].mask & groupbit) continue;
    p[0] = lines[i].p1;
    p[1] = lines[i].p2;

    for (int m2 = 0; m2 < 2; m2++) {
      key.pt[0] = p[m2][0]; key.pt[1] = p[m2][1]; key.pt[2] = 0.0;
      if (hash->find(key) != hash->end()) {
        value = (*hash)[key];
        m = value/2;
        jwhich = value % 2;
        if (jwhich == 0) q = lines[m].p1;
        else q = lines[m].p2;
        p[m2][0] = q[0];
        p[m2][1] = q[1];
        if (m2 == 0) pselect[2*i] = 1;
        else pselect[2*i+1] = 1;
      }
    }
  }

  delete hash;
}

bigint FixAEROSBeam::remove_particles()
{
  int isurf,nsurf_local;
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
      nsurf_local = cells[icell].nsurf;
      csurfs = cells[icell].csurfs;

      int m;
      for (m = 0; m < nsurf_local; m++) {
        isurf = csurfs[m];
        if (pselect[2*isurf]) break;
        if (pselect[2*isurf+1]) break;
      }

      if (m < nsurf_local) {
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
  bigint ndeleted_local;
  MPI_Allreduce(&delta,&ndeleted_local,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  return ndeleted_local;
}

/* ---------------------------------------------------------------------- */

void FixAEROSBeam::end_of_step() {
  structural_counter++;
  if (structural_counter % nevery_structural == 0 && AERO_BEAM_RANK >= 0) {
    do_structural_update_beam();
    structural_counter = 0;
  }
}

/* ---------------------------------------------------------------------- */

void FixAEROSBeam::setup_aero_comm_beam() {
#define MAX_CODES_BEAM 6
#define STRUC_ID_BEAM 1
#define SPARTA_ID_BEAM 5

  int* newleaders = new int[MAX_CODES_BEAM];

  int idx = input->variable->find((char*)"newleaders");
  if (idx < 0) error->all(FLERR, "Fix AERO_S_beam: newleaders variable not found");

  char *varname = (char*)"newleaders";
  for (int i = 0; i < MAX_CODES_BEAM; i++) {
    char *val = input->variable->retrieve(varname);
    if (!val) {
      newleaders[i] = -1;
    } else {
      newleaders[i] = atoi(val);
      int flag = input->variable->next(1, &varname);
      if (flag) {
        for (int j = i + 1; j < MAX_CODES_BEAM; j++) newleaders[j] = -1;
        break;
      }
    }
  }

  AERO_BEAM_RANK = newleaders[STRUC_ID_BEAM] >= 0 ? newleaders[STRUC_ID_BEAM] : -1;

  if (AERO_BEAM_RANK >= 0) {
    int tag;
    if (SPARTA_ID_BEAM < STRUC_ID_BEAM) tag = MAX_CODES_BEAM*(SPARTA_ID_BEAM+1)+STRUC_ID_BEAM+1;
    else tag = MAX_CODES_BEAM*(STRUC_ID_BEAM+1)+SPARTA_ID_BEAM+1;
    MPI_Intercomm_create(universe->uorig, 0, MPI_COMM_WORLD, AERO_BEAM_RANK, tag, &AERO_S_beam_comm);
  }

  int sparta_rank;
  MPI_Comm_rank(universe->uorig, &sparta_rank);

  if (AERO_BEAM_RANK >= 0) {
    if (sparta_rank == 0) {
      fprintf(stderr,"Initializing SPARTA with AERO-S: 1D-beam structural coupling\n");
      fprintf(stderr,"Beam-structural subcycling every %d SPARTA timesteps\n", nevery_structural);
    }
    int nsown = surf->nown;
    MPI_Gather(&nsown, 1, MPI_INT,
               nullptr, 0, MPI_INT,
               0, AERO_S_beam_comm);

    if (sparta_rank == 0) {
      MPI_Send(&nevery_structural, 1, MPI_INT, 0, SUBCYCLE_BEAM_INT, AERO_S_beam_comm);
      MPI_Send(&dt_struct, 1, MPI_DOUBLE, 0, DT_BEAM_INT, AERO_S_beam_comm);
    }
  }

  delete [] newleaders;
}
