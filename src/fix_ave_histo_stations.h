/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.github.io
   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
   Sandia National Laboratories
   Copyright (2014) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.
   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   fix ave/histo_stations (DSMC-GPR / rarefied-surrogate):
   one fix that bins the velocities of particles in MANY near-wall stations
   into a 3D histogram per station, in each station's own wall frame.

   fix ID ave/histo_stations Nevery Nrepeat Nfreq stationfile lo hi nbins prefix
       keyword value ...
     keywords: weight cell|none  (default cell: add fnum x cell weight)
               mix mixture-ID    (only species in this mixture)
               start N           (first Nfreq output on/after step N)
               erot NE EMAX      (also sample internal energy: per station and per half
                                  h = 0 incoming v_n < 0, 1 outgoing v_n >= 0, the moments
                                  MOM = [S w, S w|v_n|, S w erot, S w|v_n| erot, S w|v_n| erot^2,
                                         S w evib, S w|v_n| evib]  (NMOM = 7)
                                  and a 1D erot histogram: NE bins on erot/k_B in [0, EMAX] K
                                  plus one overflow bin; output format version 2)

   stationfile (text, written by rarefied.sparta.stations.write_station_file):
     nstations N
     station ID nparts P frame nx ny tx ty bbox xlo xhi ylo yhi
     part nplanes M circle 0|1 [cx cy r]
     plane px py nx ny          (M lines; inside = (x - p).n >= 0)
   A particle is in a station if it is inside ANY of its parts (a part is the
   intersection of its half-planes and optional circle); it is assigned to the
   FIRST station that contains it, so overlapping stations never double count.
   Binned: (v_t, v_n, v_z) = (v.t, v.n, vz), nbins interior bins on [lo,hi]
   per axis plus one below/above edge bin PER AXIS (nb = nbins + 2).

   Output every Nfreq (ave one): prefix.<step>.bin, little-endian:
     char[8] "HSTATION", int32 version (1), int64 step, int64 nsamples,
     double lo, hi, int32 nbins, int32 nb, int32 nstations, int32 weightflag,
     per station: int32 id, int64 nnz, double total_weight, int64 total_raw,
       double nx, ny, tx, ty,
       uint32 flat[nnz]  (flat = (bt*nb + bn)*nb + bz, 0-based incl. edge bins)
       double weight[nnz], uint32 raw[nnz]
   version 2 (erot keyword): after weightflag the header adds int32 nmom, int32 ne,
   double emax; after each station's bins: double mom[2][nmom], double ehist[2][ne+1].
------------------------------------------------------------------------- */

#ifdef FIX_CLASS

FixStyle(ave/histo_stations,FixAveHistoStations)

#else

#ifndef SPARTA_FIX_AVE_HISTO_STATIONS_H
#define SPARTA_FIX_AVE_HISTO_STATIONS_H

#include <vector>
#include <string>
#include "fix.h"

namespace SPARTA_NS {

class FixAveHistoStations : public Fix {
 public:
  FixAveHistoStations(class SPARTA *, int, char **);
  virtual ~FixAveHistoStations() {}
  int setmask();
  void init();
  void setup();
  virtual void end_of_step();

 protected:
  struct Part {
    std::vector<double> planes;   // px py nx ny per plane
    int circle;
    double cx, cy, r2;
  };
  struct Station {
    int id;
    double nx, ny, tx, ty;
    double xlo, xhi, ylo, yhi;
    std::vector<Part> parts;
  };

  int me, nrepeat, nfreq, irepeat;
  bigint nvalid, startstep;
  double lo, hi, bininv;
  int nbins, nb, weightflag, imix;
  bigint nsamples;
  std::string prefix;
  std::vector<Station> stations;
  double gxlo, gxhi, gylo, gyhi;              // bbox of all stations
  std::vector<std::vector<double> > wbin;     // per station, nb^3 weighted counts
  std::vector<std::vector<unsigned int> > rbin;   // per station, nb^3 raw counts
  static const int NMOM = 7;
  int eflag, nebins;                          // internal-energy sampling (erot keyword)
  double emax, ebininv;                       // erot/k_B histogram range [0, emax] K
  std::vector<std::vector<double> > emom;     // per station, 2 x NMOM moments
  std::vector<std::vector<double> > ehist;    // per station, 2 x (nebins + 1) weighted counts

  void read_stations(const char *);
  inline int bin1(double v) const {
    if (v < lo) return 0;
    if (v >= hi) return nb - 1;
    int b = static_cast<int>((v - lo) * bininv) + 1;
    return b > nbins ? nbins : b;
  }
  int find_station(const double *x) const;
  void write_output(bigint);
  bigint nextvalid();
};

}

#endif
#endif
