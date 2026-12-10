#include "dEdxMCCorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "pdDataFiles.hxx"
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include "Calorimetry.hxx"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>


//********************************************************************
dEdxMCCorrection::dEdxMCCorrection(const std::string& file){
//********************************************************************

  const std::string fname = file.empty() ? pd::DataDir("pdCorrections") + "/dEdxMC_charge.dat" : file;
  std::ifstream in(fname.c_str());
  if(!in)throw std::runtime_error("dEdxMCCorrection: cannot open " + fname);
  _hitQMax = 16;
  std::string line;
  std::vector<std::vector<std::pair<double,double> > > pts;
  while(std::getline(in, line)){
    const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
    std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
    double v;
    if(key == "ANGLES"){ while(ss >> v)_angles.push_back(v); pts.resize(_angles.size() - 1); }
    else if(key == "TRKSMEAR"){ while(ss >> v)_trkSmear.push_back(v); }
    else if(key == "HITSMEAR"){ while(ss >> v)_hitSmear.push_back(v); }
    else if(key == "HITQMAX")ss >> _hitQMax;
    else if(key == "MIP" || key == "RQ"){
      int ib; double q, r; ss >> ib >> q >> r;
      if(ib < 0 || ib >= (int)pts.size())throw std::runtime_error("dEdxMCCorrection: bad interval in " + fname);
      pts[ib].push_back(std::make_pair(q, r));
    }
  }
  const size_t nb = pts.size();
  if(nb == 0 || _trkSmear.size() != nb || _hitSmear.size() != nb)throw std::runtime_error("dEdxMCCorrection: incomplete table " + fname);
  _q.resize(nb); _r.resize(nb);
  _meanHitSmear = 0;
  for(size_t ib = 0; ib < nb; ib++){
    std::sort(pts[ib].begin(), pts[ib].end());
    for(auto& p : pts[ib]){ _q[ib].push_back(p.first); _r[ib].push_back(p.second); }
    _meanHitSmear += _hitSmear[ib]/nb;
  }
  std::cout << "dEdxMCCorrection: charge correction of the MC from " << fname << std::endl;
}

//********************************************************************
int dEdxMCCorrection::AngleBin(double th) const{
//********************************************************************

  for(size_t i = 0; i + 1 < _angles.size(); i++)if(th >= _angles[i] && th < _angles[i+1])return i;
  return _angles.size() - 2;
}

//********************************************************************
double dEdxMCCorrection::RQ(int ib, double q) const{
//********************************************************************

  // linear interpolation in q, constant outside the measured range (as TGraph::Eval with a clamped argument)
  const std::vector<double>& x = _q[ib];
  const std::vector<double>& y = _r[ib];
  if(x.empty())return 1;
  if(q <= x.front())return y.front();
  if(q >= x.back())return y.back();
  const size_t k = std::upper_bound(x.begin(), x.end(), q) - x.begin();
  const double t = (q - x[k-1])/(x[k] - x[k-1]);
  return y[k-1] + t*(y[k] - y[k-1]);
}

//********************************************************************
double dEdxMCCorrection::AngleXZ(const Float_t* s, const Float_t* e, const Float_t* d) const{
//********************************************************************

  double dx = 0, dz = 0;
  if(s[0] > -900 && e[0] > -900 && s[2] > -900 && e[2] > -900){ dx = e[0] - s[0]; dz = e[2] - s[2]; }
  if(dx == 0 && dz == 0 && d[0] > -900 && d[2] > -900){ dx = d[0]; dz = d[2]; }
  return std::atan2(std::fabs(dx), std::fabs(dz))*180/M_PI;
}

//********************************************************************
double dEdxMCCorrection::Factor(int ib, double q, double fTrack){
//********************************************************************

  double q2 = RQ(ib, q)*q*fTrack;
  q2 += _random.Gaus(0, _hitSmear[ib]*std::min(q2, _hitQMax));
  // the Gaussian tail can not make the charge negative
  q2 = std::max(q2, 0.01*q);
  return q2/q;
}

//********************************************************************
void dEdxMCCorrection::CorrectHit(AnaHitPD& hit, int ib, double fTrack, const CaloContext& ctx){
//********************************************************************

  if(hit.dQdx <= 0)return;
  const double q = hit.dQdx/RecombinationDataCorrection::kCcalMC*1e-4;
  const double f = Factor(ib, q, fTrack);
  hit.dQdx *= f;
  if(hit.Integral > 0)hit.Integral *= f;
  if(hit.dEdx < 0 || hit.dEdx > 1000)return;   // dE/dx not valid in the reconstruction: left as it is
  // dE/dx of the corrected charge with the chain of the data: ModBox of the reconstruction at the local field, then the
  // recombination correction of the data
  const Calorimetry& cal = pd::services().Calo();
  const double rho = 1.38877, Wion = 1000./4.237e7;
  const double E = cal.GetLocalEfield(hit, ctx);
  const double beta = ctx.ModBoxB/(rho*E);
  const double dEdxReco = (std::exp(beta*Wion*q*f*1e4) - ctx.ModBoxA)/beta;
  hit.dEdx = RecombinationDataCorrection::DataRecombination(dEdxReco, E);
}

//********************************************************************
void dEdxMCCorrection::Apply(AnaSpillC& spillC){
//********************************************************************

  AnaSpill& spill = *static_cast<AnaSpill*>(&spillC);
  if(spill.Bunches.empty())return;
  if(!spill.GetIsMC())return;
  AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill.Bunches[0]);

  const CaloContext ctx = pd::services().Calo().NominalContext();
  const AnaEventInfoB* info = spill.EventInfo;
  const ULong64_t evkey = info ? (ULong64_t(info->Run)*1000003ULL + ULong64_t(info->SubRun))*1000003ULL + ULong64_t(info->Event) : 0;

  for(UInt_t ipart = 0; ipart < bunch->Particles.size(); ipart++){
    AnaParticlePD* part = static_cast<AnaParticlePD*>(bunch->Particles[ipart]);
    if(!part->Original)continue;

    // seed per event and particle: the same event gives the same correction in every job and toy
    ULong64_t seed = (evkey*2654435761ULL + ULong64_t(part->UniqueID + 1)*40503ULL) & 0xFFFFFFFFULL;
    if(seed == 0)seed = 1;
    _random.SetSeed(seed);

    // coherent scale of the track, common to its hits (and to those of its forced track)
    const int ib = AngleBin(AngleXZ(part->PositionStart, part->PositionEnd, part->DirectionStart));
    const double fTrack = 1 + _random.Gaus(0, _trkSmear[ib]);

    // factor applied to each corrected hit, to propagate it to the same hit in HitsNoCalo
    std::map<Int_t, double> fac;
    for(AnaHitPD& h : part->Hits[2]){
      const double q0 = h.dQdx; CorrectHit(h, ib, fTrack, ctx);
      if(q0 > 0)fac[h.UniqueID] = h.dQdx/q0;
    }
    pdAnaUtils::RecomputeChi2PID(*part);

    for(AnaForcedTrackPD& ft : part->ForcedTrack){
      const int ibf = AngleBin(AngleXZ(ft.PositionStart, ft.PositionEnd, ft.DirectionStart));
      for(AnaHitPD& h : ft.Hits[2]){
        const double q0 = h.dQdx; CorrectHit(h, ibf, fTrack, ctx);
        if(q0 > 0 && !fac.count(h.UniqueID))fac[h.UniqueID] = h.dQdx/q0;
      }
      pdAnaUtils::RecomputeChi2PID(ft);
    }

    // hits without calorimetry: the same factor if they are one of the corrected hits of the particle; the rest, only the
    // per-hit smearing (relative, average a)
    for(AnaHitPD& h : part->HitsNoCalo[2]){
      if(h.Integral <= 0)continue;
      auto it = fac.find(h.UniqueID);
      h.Integral *= it != fac.end() ? it->second : std::max(0.01, 1 + _random.Gaus(0, _meanHitSmear));
    }
  }

  // unassociated hits (collection plane): per-hit smearing only, seeded per event
  _random.SetSeed(((evkey*2654435761ULL) & 0xFFFFFFFFULL) | 1ULL);
  for(AnaHitPD& h : bunch->UnassociatedHits){
    if(h.WireID.Plane != 2 || h.Integral <= 0)continue;
    h.Integral *= std::max(0.01, 1 + _random.Gaus(0, _meanHitSmear));
  }
}
