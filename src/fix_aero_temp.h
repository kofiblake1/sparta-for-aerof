#ifdef FIX_CLASS

FixStyle(aero/temp,FixAeroTemp)

#else

#ifndef SPARTA_FIX_AERO_TEMP_H
#define SPARTA_FIX_AERO_TEMP_H

#include "fix.h"
#include "surf.h"

namespace SPARTA_NS {

class FixAeroTemp : public Fix {
 public:
  FixAeroTemp(class SPARTA *, int, char **);
  virtual ~FixAeroTemp();
  int setmask();
  virtual void init();
  virtual void end_of_step();
  void send_nodal_flux(double* qwvector);
  void recv_elem_temp(double* tvector);
  void setup_aero_comm();

 private:
  int source,icompute,ifix,firstflag;
  int aerorank=0;
  int groupbit;
  double twall,emi;
  int tindex,qwindex;

  char *id_qw;
  class Compute *cqw;
  class Fix *fqw;

//   double prefactor,threshold;
  double *tvector_me;
  double *localqwvector;
  double *tempfromaero;

// Communicator with AERO-S
  MPI_Comm aero_comm = MPI_COMM_NULL;
};

}

#endif
#endif