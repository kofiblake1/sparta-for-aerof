#ifdef FIX_CLASS

FixStyle(AERO_S_beam,FixAEROSBeam)

#else

#ifndef SPARTA_FIX_AERO_S_BEAM_H
#define SPARTA_FIX_AERO_S_BEAM_H

#include "fix.h"
#include "surf.h"

namespace SPARTA_NS {

// Additive, standalone counterpart to fix_AERO_S.{h,cpp} for coupling a 2D
// SPARTA surface to a 1D AERO-S beam (SpartaBeamExchanger on the AERO-S
// side) that does NOT share nodes with the SPARTA surface. Does not modify
// or depend on FixAERO_S - a run uses one or the other, launched as its own
// separate MPMD job with its own MPI_COMM_WORLD (see plan/handoff notes).
//
// Force still flows per-SPARTA-LINE (px, py), exactly like fix_AERO_S's
// update_force()/send_force() - AERO-S lumps adjacent lines' forces into a
// per-node force before calling EulerBeam::getFlLoad. Position/velocity
// come back per-SPARTA-NODE (dx, dy, vx, vy), broadcast to all ranks (a
// rank may not own both endpoints of a line it needs to move) and applied
// as p_t0[node] + disp[node], the same convention as fix_AERO_S's
// translate_2d().

class FixAEROSBeam : public Fix {
 public:
  FixAEROSBeam(class SPARTA *, int, char **);
  virtual ~FixAEROSBeam();
  int setmask();
  virtual void init();
  virtual void end_of_step();

  void setup_aero_comm_beam();
  void do_structural_update_beam();

  void update_force_beam();
  void send_force_beam();
  void recv_nodal_disp_vel_beam();
  void update_pos_beam();
  void move_lines_beam();
  void translate_2d_beam();
  void update_vel_beam();

  void connect_2d_pre();
  void connect_2d_post();

  bigint remove_particles();

 private:
  void read_mapping_file(const char *filename);

  int groupbit;
  int dim;

  int velindex;      // per-surf 3-column velocity custom attribute (surf_collide diffuse)
  char *id_vel;      // its name, from arg[7]

  // MPI
  MPI_Comm AERO_S_beam_comm;
  int AERO_BEAM_RANK;

  int source_px, icompute_px, ifix_px, pxindex;
  char *id_px;
  class Compute *cpx;
  class Fix *fpx;

  int source_py, icompute_py, ifix_py, pyindex;
  char *id_py;
  class Compute *cpy;
  class Fix *fpy;

  double *px_buf, *py_buf, *p_buf; // per-owned-line force buffers (dim=2 always, v1)

  // per-SPARTA-node buffers (broadcast from AERO-S)
  int numBoundaryNodes_;
  double *nodeDispVel_;  // [4 * numBoundaryNodes_]: dx,dy,vx,vy per node
  double *p_t0_node_;    // [2 * numBoundaryNodes_]: reference (x,y) per node

  // SPARTA_LINE_TOPOLOGY, 0-based node index per surf line (only for lines
  // in this fix's group; -1 for lines not in the mapping file)
  int *lineNode0_, *lineNode1_;

  int firstflag;
  int nevery_structural;
  int structural_counter;
  double dt_struct;
  bigint ntimestep_original;
  bigint ndeleted;

  int nsurf;
  Surf::Line *lastlines;
  int *pselect;

#include "hash_options.h"

#ifdef SPARTA_MAP
  typedef std::map<OnePoint3d,int> MyHash;
#elif SPARTA_UNORDERED_MAP
  typedef std::unordered_map<OnePoint3d,int,OnePoint3dHash> MyHash;
#else
  typedef std::tr1::unordered_map<OnePoint3d,int,OnePoint3dHash> MyHash;
#endif

  MyHash *hash;
};

}

#endif
#endif
