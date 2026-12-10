#ifdef FIX_CLASS

FixStyle(AERO_S,FixAERO_S)

#else

#ifndef SPARTA_FIX_AERO_S_H
#define SPARTA_FIX_AERO_S_H

#include "fix.h"
#include "surf.h"

namespace SPARTA_NS {

class FixAERO_S : public Fix {
 public:
  FixAERO_S(class SPARTA *, int, char **);
  virtual ~FixAERO_S();
  int setmask();
  virtual void init();
  virtual void end_of_step();
  // void end_of_step_AAA();
  // void end_of_step_legacy();
  // void send_nodal_flux(double* qwvector);
  // void recv_elem_temp(double* tvector);
  void setup_aero_comm();

  void do_thermal_update();
  void do_structural_update();
  void send_heat_flux();
  void send_force();
  void recv_temp();
  void recv_disp();
  void recv_vel();

  void update_temp();
  void update_pos();
  void update_vel();
  void update_heat_flux();
  void update_force();

  void connect_2d_pre();
  void connect_2d_post();
  void translate_2d();
  void move_lines();

  // Experimental incremental (interpolated) surface-update path: moves the
  // surface a fraction of the way toward the newly received displacement
  // every timestep instead of jumping to it in one shot. Not currently
  // called anywhere - update_pos()/move_lines()/translate_2d()/
  // remove_particles() above are the active (original, one-shot-jump)
  // implementations. See do_structural_update()/end_of_step() for how the
  // two approaches differ in calling cadence. Kept here for reference
  // while investigating the underlying cut-cell degeneracy issue further.
  void update_pos_experiment();
  void move_lines_experiment(double fraction);
  void translate_2d_experiment(double fraction);
  bigint remove_particles_experiment(int aggressive);

  bigint remove_particles();

 private:
  int source,icompute,ifix,firstflag;
  int aerorank=0;
  int groupbit;
  double twall,emi;
  int tindex,qwindex;
  int pxindex, pyindex;
  int velindex;
  double dt, dt_struct, dt_thermal;
  
  // char *id_qw;
  // class Compute *cqw;
  // class Fix *fqw;

// Communicator with AERO-S
  // MPI_Comm aero_comm = MPI_COMM_NULL;
  MPI_Comm AERO_S_heat_comm;
  MPI_Comm AERO_S_struct_comm;
  int AERO_HEAT_RANK, AERO_STRUCT_RANK;

  int dim;
//   double prefactor,threshold;
  double *tvector_me;
  double *localqwvector;
  double *tempfromaero;
  
  double *qw_buf;
  double *p_buf;
  double *px_buf;
  double *py_buf;
  double *t_buf;
  double *disp_buf_aero;
  double *vel_buf;
  double *disp_buf_sparta;
  double *disp_buf_prev;   // displacement fully applied as of the last
                            // completed structural coupling update - the
                            // interpolation "from" state; disp_buf_sparta
                            // itself is the "to" state (latest target
                            // received from AERO-S)
  double *p_t0;

  int counter;
  int thermal_counter = 0;
  int structural_counter = 0;
  int structural_substep = 0;  // steps elapsed since disp_buf_sparta was
                                // last refreshed with a new target, used
                                // to interpolate the surface incrementally
                                // toward it instead of jumping in one shot
  int nevery_thermal;
  int nevery_structural;

  int source_qw,icompute_qw,ifix_qw;
  char *id_qw;
  class Compute *cqw;
  class Fix *fqw;

  int source_px,icompute_px,ifix_px;
  char *id_px;
  class Compute *cpx;
  class Fix *fpx;

  int source_py,icompute_py,ifix_py;
  char *id_py;
  class Compute *cpy;
  class Fix *fpy;

  // Pulled from fix_move_surf and move_surf
  int nsurf;
  Surf::Line *lastlines;
  Surf::Tri *lasttris;

  int *pselect;                    // 1 if point is moved, else 0
  bigint ntimestep_original;
  bigint ndeleted;
  int connectflag;

  //
  int particle_deletion_flag;
  int displacement_on_flag;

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