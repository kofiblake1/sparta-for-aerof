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

/* fix ave/histo_stations -- see fix_ave_histo_stations.h for the syntax,
   the station-file format and the binary output layout.  Scheduling
   (nvalid / irepeat / nextvalid, start) follows fix ave/histo. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <algorithm>
#include <fstream>
#include <sstream>
#include "fix_ave_histo_stations.h"
#include "update.h"
#include "particle.h"
#include "mixture.h"
#include "grid.h"
#include "input.h"
#include "error.h"

using namespace SPARTA_NS;

/* ---------------------------------------------------------------------- */

FixAveHistoStations::FixAveHistoStations(SPARTA *spa, int narg, char **arg) :
  Fix(spa, narg, arg)
{
  if (narg < 11) error->all(FLERR,"Illegal fix ave/histo_stations command");
  MPI_Comm_rank(world,&me);

  nevery = input->inumeric(FLERR,arg[2]);
  nrepeat = input->inumeric(FLERR,arg[3]);
  nfreq = input->inumeric(FLERR,arg[4]);
  const char *stationfile = arg[5];
  lo = input->numeric(FLERR,arg[6]);
  hi = input->numeric(FLERR,arg[7]);
  nbins = input->inumeric(FLERR,arg[8]);
  prefix = arg[9];

  weightflag = 1;
  imix = -1;
  eflag = 0; nebins = 0; emax = 0.0; ebininv = 0.0;
  startstep = 0;
  int iarg = 10;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"weight") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix ave/histo_stations command");
      if (strcmp(arg[iarg+1],"cell") == 0) weightflag = 1;
      else if (strcmp(arg[iarg+1],"none") == 0) weightflag = 0;
      else error->all(FLERR,"Illegal fix ave/histo_stations command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"mix") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix ave/histo_stations command");
      imix = particle->find_mixture(arg[iarg+1]);
      if (imix < 0) error->all(FLERR,"Fix ave/histo_stations mixture ID does not exist");
      iarg += 2;
    } else if (strcmp(arg[iarg],"erot") == 0) {
      if (iarg+3 > narg) error->all(FLERR,"Illegal fix ave/histo_stations command");
      eflag = 1;
      nebins = input->inumeric(FLERR,arg[iarg+1]);
      emax = input->numeric(FLERR,arg[iarg+2]);
      if (nebins <= 0 || emax <= 0.0) error->all(FLERR,"Illegal fix ave/histo_stations erot values");
      ebininv = nebins / emax;
      iarg += 3;
    } else if (strcmp(arg[iarg],"start") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix ave/histo_stations command");
      startstep = input->inumeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else error->all(FLERR,"Illegal fix ave/histo_stations command");
  }

  if (nevery <= 0 || nrepeat <= 0 || nfreq <= 0)
    error->all(FLERR,"Illegal fix ave/histo_stations command");
  if (nfreq % nevery || nrepeat*nevery > nfreq)
    error->all(FLERR,"Illegal fix ave/histo_stations command");
  if (lo >= hi || nbins <= 0)
    error->all(FLERR,"Illegal fix ave/histo_stations command");

  nb = nbins + 2;
  bininv = nbins / (hi - lo);
  read_stations(stationfile);

  const size_t nb3 = (size_t) nb * nb * nb;
  wbin.assign(stations.size(), std::vector<double>(nb3, 0.0));
  rbin.assign(stations.size(), std::vector<unsigned int>(nb3, 0u));
  if (eflag) {
    emom.assign(stations.size(), std::vector<double>(2*NMOM, 0.0));
    ehist.assign(stations.size(), std::vector<double>(2*(nebins+1), 0.0));
  }

  irepeat = 0;
  nsamples = 0;
  nvalid = nextvalid();
}

/* ---------------------------------------------------------------------- */

void FixAveHistoStations::read_stations(const char *file)
{
  std::ifstream in(file);
  if (!in) error->one(FLERR,"Cannot open fix ave/histo_stations station file");
  std::string tok;
  int n = 0;
  in >> tok >> n;
  if (tok != "nstations" || n <= 0) error->one(FLERR,"Bad fix ave/histo_stations station file");
  stations.resize(n);
  gxlo = gylo = 1.0e300; gxhi = gyhi = -1.0e300;
  for (int s = 0; s < n; s++) {
    Station &st = stations[s];
    int nparts = 0;
    std::string a,b,c,d;
    in >> tok >> st.id >> a >> nparts >> b >> st.nx >> st.ny >> st.tx >> st.ty
       >> c >> st.xlo >> st.xhi >> st.ylo >> st.yhi;
    if (tok != "station" || a != "nparts" || b != "frame" || c != "bbox" || nparts <= 0)
      error->one(FLERR,"Bad station record in fix ave/histo_stations station file");
    st.parts.resize(nparts);
    for (int p = 0; p < nparts; p++) {
      Part &pt = st.parts[p];
      int nplanes = 0;
      in >> tok >> a >> nplanes >> b >> pt.circle;
      if (tok != "part" || a != "nplanes" || b != "circle")
        error->one(FLERR,"Bad part record in fix ave/histo_stations station file");
      double r = 0.0;
      pt.cx = pt.cy = pt.r2 = 0.0;
      if (pt.circle) { in >> pt.cx >> pt.cy >> r; pt.r2 = r*r; }
      pt.planes.resize(4*nplanes);
      for (int m = 0; m < nplanes; m++) {
        in >> tok;
        if (tok != "plane") error->one(FLERR,"Bad plane record in fix ave/histo_stations station file");
        in >> pt.planes[4*m] >> pt.planes[4*m+1] >> pt.planes[4*m+2] >> pt.planes[4*m+3];
      }
    }
    if (!in) error->one(FLERR,"Truncated fix ave/histo_stations station file");
    if (st.xlo < gxlo) gxlo = st.xlo;
    if (st.xhi > gxhi) gxhi = st.xhi;
    if (st.ylo < gylo) gylo = st.ylo;
    if (st.yhi > gyhi) gyhi = st.yhi;
  }
}

/* ---------------------------------------------------------------------- */

int FixAveHistoStations::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixAveHistoStations::init() {}

/* ---------------------------------------------------------------------- */

void FixAveHistoStations::setup()
{
  end_of_step();
}

/* ---------------------------------------------------------------------- */

int FixAveHistoStations::find_station(const double *x) const
{
  if (x[0] < gxlo || x[0] > gxhi || x[1] < gylo || x[1] > gyhi) return -1;
  const int ns = stations.size();
  for (int s = 0; s < ns; s++) {
    const Station &st = stations[s];
    if (x[0] < st.xlo || x[0] > st.xhi || x[1] < st.ylo || x[1] > st.yhi) continue;
    const int np = st.parts.size();
    for (int p = 0; p < np; p++) {
      const Part &pt = st.parts[p];
      if (pt.circle) {
        double dx = x[0] - pt.cx, dy = x[1] - pt.cy;
        if (dx*dx + dy*dy > pt.r2) continue;
      }
      const double *pl = pt.planes.data();
      const int m4 = pt.planes.size();
      int ok = 1;
      for (int m = 0; m < m4; m += 4)
        if ((x[0]-pl[m])*pl[m+2] + (x[1]-pl[m+1])*pl[m+3] < 0.0) { ok = 0; break; }
      if (ok) return s;
    }
  }
  return -1;
}

/* ---------------------------------------------------------------------- */

void FixAveHistoStations::end_of_step()
{
  bigint ntimestep = update->ntimestep;
  if (ntimestep != nvalid) return;

  Particle::OnePart *particles = particle->particles;
  const int nlocal = particle->nlocal;
  const int cellweight = weightflag && grid->cellweightflag;
  const double fnum = update->fnum;
  int *s2g = (imix >= 0) ? particle->mixture[imix]->species2group : NULL;

  for (int i = 0; i < nlocal; i++) {
    const Particle::OnePart &p = particles[i];
    if (s2g && s2g[p.ispecies] < 0) continue;
    const int s = find_station(p.x);
    if (s < 0) continue;
    const Station &st = stations[s];
    const double vt = p.v[0]*st.tx + p.v[1]*st.ty;
    const double vn = p.v[0]*st.nx + p.v[1]*st.ny;
    const size_t flat = ((size_t) bin1(vt) * nb + bin1(vn)) * nb + bin1(p.v[2]);
    double w = 1.0;
    if (weightflag) w = cellweight ? fnum * grid->cinfo[p.icell].weight : fnum;
    wbin[s][flat] += w;
    rbin[s][flat] += 1u;
    if (eflag) {
      const int h = (vn < 0.0) ? 0 : 1;
      const double avn = fabs(vn), er = p.erot, ev = p.evib;
      double *m = &emom[s][h*NMOM];
      m[0] += w; m[1] += w*avn; m[2] += w*er; m[3] += w*avn*er; m[4] += w*avn*er*er;
      m[5] += w*ev; m[6] += w*avn*ev;
      const double ek = er / update->boltz;
      const int b = (ek >= emax) ? nebins : static_cast<int>(ek*ebininv);
      ehist[s][h*(nebins+1) + (b > nebins ? nebins : b)] += w;
    }
  }
  nsamples++;

  irepeat++;
  if (irepeat < nrepeat) {
    nvalid += nevery;
    return;
  }
  irepeat = 0;
  nvalid = ntimestep + nfreq - (nrepeat-1)*nevery;

  write_output(ntimestep);
  nsamples = 0;
}

/* ----------------------------------------------------------------------
   reduce each station to rank 0 and write the nonzero bins (binary)
------------------------------------------------------------------------- */

void FixAveHistoStations::write_output(bigint step)
{
  const size_t nb3 = (size_t) nb * nb * nb;
  FILE *fp = NULL;
  if (me == 0) {
    char name[1024];
    snprintf(name,1024,"%s.%lld.bin",prefix.c_str(),(long long) step);
    fp = fopen(name,"wb");
    if (!fp) error->one(FLERR,"Cannot open fix ave/histo_stations output file");
    const char magic[8] = {'H','S','T','A','T','I','O','N'};
    int32_t version = eflag ? 2 : 1, inb = nbins, inbe = nb, ns = stations.size(), wf = weightflag;
    int64_t istep = step, isamp = nsamples;
    fwrite(magic,1,8,fp);
    fwrite(&version,4,1,fp); fwrite(&istep,8,1,fp); fwrite(&isamp,8,1,fp);
    fwrite(&lo,8,1,fp); fwrite(&hi,8,1,fp);
    fwrite(&inb,4,1,fp); fwrite(&inbe,4,1,fp); fwrite(&ns,4,1,fp); fwrite(&wf,4,1,fp);
    if (eflag) {
      int32_t nm = NMOM, ne = nebins;
      fwrite(&nm,4,1,fp); fwrite(&ne,4,1,fp); fwrite(&emax,8,1,fp);
    }
  }

  std::vector<uint32_t> idx;
  std::vector<double> wv;
  std::vector<uint32_t> rv;
  for (size_t s = 0; s < stations.size(); s++) {
    std::vector<double> &w = wbin[s];
    std::vector<unsigned int> &r = rbin[s];
    if (me == 0) {
      MPI_Reduce(MPI_IN_PLACE,w.data(),(int) nb3,MPI_DOUBLE,MPI_SUM,0,world);
      MPI_Reduce(MPI_IN_PLACE,r.data(),(int) nb3,MPI_UNSIGNED,MPI_SUM,0,world);
      idx.clear(); wv.clear(); rv.clear();
      double wtot = 0.0;
      int64_t rtot = 0;
      for (size_t k = 0; k < nb3; k++)
        if (r[k]) {
          idx.push_back((uint32_t) k); wv.push_back(w[k]); rv.push_back(r[k]);
          wtot += w[k]; rtot += r[k];
        }
      int32_t id = stations[s].id;
      int64_t nnz = idx.size();
      double frame[4] = {stations[s].nx,stations[s].ny,stations[s].tx,stations[s].ty};
      fwrite(&id,4,1,fp); fwrite(&nnz,8,1,fp); fwrite(&wtot,8,1,fp); fwrite(&rtot,8,1,fp);
      fwrite(frame,8,4,fp);
      if (nnz) {
        fwrite(idx.data(),4,nnz,fp); fwrite(wv.data(),8,nnz,fp); fwrite(rv.data(),4,nnz,fp);
      }
      if (eflag) {
        MPI_Reduce(MPI_IN_PLACE,emom[s].data(),2*NMOM,MPI_DOUBLE,MPI_SUM,0,world);
        MPI_Reduce(MPI_IN_PLACE,ehist[s].data(),2*(nebins+1),MPI_DOUBLE,MPI_SUM,0,world);
        fwrite(emom[s].data(),8,2*NMOM,fp);
        fwrite(ehist[s].data(),8,2*(nebins+1),fp);
      }
    } else {
      MPI_Reduce(w.data(),NULL,(int) nb3,MPI_DOUBLE,MPI_SUM,0,world);
      MPI_Reduce(r.data(),NULL,(int) nb3,MPI_UNSIGNED,MPI_SUM,0,world);
      if (eflag) {
        MPI_Reduce(emom[s].data(),NULL,2*NMOM,MPI_DOUBLE,MPI_SUM,0,world);
        MPI_Reduce(ehist[s].data(),NULL,2*(nebins+1),MPI_DOUBLE,MPI_SUM,0,world);
      }
    }
    if (eflag) {
      std::fill(emom[s].begin(),emom[s].end(),0.0);
      std::fill(ehist[s].begin(),ehist[s].end(),0.0);
    }
    std::fill(w.begin(),w.end(),0.0);
    std::fill(r.begin(),r.end(),0u);
  }
  if (me == 0) fclose(fp);
}

/* ----------------------------------------------------------------------
   next step to sample on: back up from the next output step. Output steps
   are startstep + k*nfreq (k >= 1), i.e. counted FROM startstep, so a
   sampling window can begin right after a decorrelation run of any length.
   With startstep = 0 (default) this is fix ave/histo's schedule (multiples
   of nfreq).
------------------------------------------------------------------------- */

bigint FixAveHistoStations::nextvalid()
{
  bigint t = update->ntimestep - startstep;
  bigint nv = (t < 0) ? startstep + nfreq : startstep + (t/nfreq)*nfreq + nfreq;
  if (nv-nfreq == update->ntimestep && nrepeat == 1)
    nv = update->ntimestep;
  else
    nv -= (nrepeat-1)*nevery;
  if (nv < update->ntimestep) nv += nfreq;
  return nv;
}
