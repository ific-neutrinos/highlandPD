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
  _hitQMax = 16; _model = 0; _nw = 2; _recE = 0.525; _truePStop = -1; _trueDSat = -1;
  std::string line;
  std::vector<std::vector<std::pair<double,double> > > pts;
  auto perBin = [&](std::istringstream& ss, std::vector<double>& v, const std::string& key){
    int ib; double x; ss >> ib >> x;
    if(ib < 0 || ib >= (int)pts.size())throw std::runtime_error("dEdxMCCorrection: bad interval in " + key + ", " + fname);
    v[ib] = x; };
  while(std::getline(in, line)){
    const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
    std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
    double v;
    if(key == "ANGLES"){ while(ss >> v)_angles.push_back(v); const size_t nb = _angles.size() - 1; pts.resize(nb);
      _mipX.assign(nb, -1); _mipA.assign(nb, 1); _c1.assign(nb, 0); _qs.assign(nb, 1e9); _n.assign(nb, 1); _k.assign(nb, 1); _tL.assign(nb, 0); }
    else if(key == "TRKSMEAR"){ while(ss >> v)_trkSmear.push_back(v); }
    else if(key == "TRKSMEARP"){ double p; ss >> p; std::vector<double> w; while(ss >> v)w.push_back(v); _trkSmearP[(int)std::lround(p)] = w; }
    else if(key == "HITSMEAR"){ while(ss >> v)_hitSmear.push_back(v); }
    else if(key == "HITQMAX")ss >> _hitQMax;
    else if(key == "MODEL")ss >> _model;
    else if(key == "NEIGHBORS")ss >> _nw;
    else if(key == "RECE")ss >> _recE;
    else if(key == "TRUESAT")ss >> _truePStop >> _trueDSat;
    else if(key == "DET")perBin(ss, _c1, key);
    else if(key == "HITSCALE")perBin(ss, _k, key);
    else if(key == "SKEW")perBin(ss, _tL, key);
    else if(key == "SAT"){ int ib; double qs, n; ss >> ib >> qs >> n;
      if(ib < 0 || ib >= (int)pts.size())throw std::runtime_error("dEdxMCCorrection: bad interval in SAT, " + fname);
      _qs[ib] = qs; _n[ib] = n; }
    else if(key == "MIP" || key == "RQ"){
      int ib; double q, r; ss >> ib >> q >> r;
      if(ib < 0 || ib >= (int)pts.size())throw std::runtime_error("dEdxMCCorrection: bad interval in " + fname);
      pts[ib].push_back(std::make_pair(q, r));
      if(key == "MIP"){ _mipX[ib] = q; _mipA[ib] = r; }
    }
  }
  const size_t nb = pts.size();
  if(nb == 0 || _trkSmear.size() != nb || _hitSmear.size() != nb)throw std::runtime_error("dEdxMCCorrection: incomplete table " + fname);
  for(auto& kv : _trkSmearP)if(kv.second.size() != nb)throw std::runtime_error("dEdxMCCorrection: bad TRKSMEARP line in " + fname);
  if(_model != 0 && _model != 2)throw std::runtime_error("dEdxMCCorrection: unknown MODEL in " + fname);
  _q.resize(nb); _r.resize(nb);
  _meanHitSmear = 0;
  for(size_t ib = 0; ib < nb; ib++){
    std::sort(pts[ib].begin(), pts[ib].end());
    for(auto& p : pts[ib]){ _q[ib].push_back(p.first); _r[ib].push_back(p.second); }
    _meanHitSmear += _k[ib]*_hitSmear[ib]/nb;
    if(_model == 2 && _mipX[ib] <= 0)throw std::runtime_error("dEdxMCCorrection: MODEL 2 needs the MIP anchor of every interval, " + fname);
  }
  if(_model == 2){
    // Rrec tabulated as in calib_fit.C: Q_data(dE/dx)/Q_sim(dE/dx) with dE/dx = ModBox of the simulation of x, at E = _recE
    const double rho = 1.38877, Wion = 1000./4.237e7, A = 0.930, B = 0.212, b = B/(rho*_recE);
    auto fMC = [&](double q){ return (std::exp(b*Wion*q*1e4) - A)/b; };
    auto fData = [&](double q){ return RecombinationDataCorrection::DataRecombination(fMC(q), _recE); };
    for(double x = 3; x <= 60 + 1e-9; x += 0.25){
      const double de = fMC(x);
      double lo = 0.1, hi = 80;
      for(int i = 0; i < 60; i++){ const double m = 0.5*(lo + hi); if(fData(m) < de)lo = m; else hi = m; }
      _rx.push_back(x); _ry.push_back(0.5*(lo + hi)/x);
    }
  }
  std::cout << "dEdxMCCorrection: charge correction of the MC from " << fname << " (model " << _model << ", " << _trkSmearP.size() << " periods with their own TRKSMEAR)" << std::endl;
}

//********************************************************************
double dEdxMCCorrection::TrackSmear(int ib, double pmom) const{
//********************************************************************

  auto it = _trkSmearP.find((int)std::lround(pmom));
  return it != _trkSmearP.end() ? it->second[ib] : _trkSmear[ib];
}

//********************************************************************
double dEdxMCCorrection::Rrec(double x) const{
//********************************************************************

  if(_rx.empty())return 1;
  if(x <= _rx.front())return _ry.front();
  if(x >= _rx.back())return _ry.back();
  const size_t k = std::upper_bound(_rx.begin(), _rx.end(), x) - _rx.begin();
  return _ry[k-1] + (x - _rx[k-1])/(_rx[k] - _rx[k-1])*(_ry[k] - _ry[k-1]);
}

//********************************************************************
double dEdxMCCorrection::ModelFactor(int ib, double x, bool sat) const{
//********************************************************************

  const double c0 = _mipA[ib]/Rrec(_mipX[ib]);
  const double a = Rrec(x)*(c0 + _c1[ib]*(x - _mipX[ib]));
  if(!sat)return a;
  return a*std::pow(1 + std::pow(a*x/_qs[ib], _n[ib]), -1./_n[ib]);
}

//********************************************************************
bool dEdxMCCorrection::SatGate(const AnaHitPD& hit, const AnaTrueParticleB* t) const{
//********************************************************************

  if(_truePStop < 0)return true;
  if(!t || t->MomentumEnd >= _truePStop)return false;
  const double dx = hit.Position.X() - t->PositionEnd[0], dy = hit.Position.Y() - t->PositionEnd[1], dz = hit.Position.Z() - t->PositionEnd[2];
  return dx*dx + dy*dy + dz*dz < _trueDSat*_trueDSat;
}

//********************************************************************
std::vector<double> dEdxMCCorrection::LocalDensity(const std::vector<AnaHitPD>& hits) const{
//********************************************************************

  // hits with charge ordered by residual range (only to find the neighbours), median of +-_nw of them
  std::vector<double> x(hits.size(), -1);
  std::vector<std::pair<double,size_t> > o;
  for(size_t i = 0; i < hits.size(); i++)if(hits[i].dQdx > 0)o.push_back(std::make_pair(hits[i].ResidualRange, i));
  std::stable_sort(o.begin(), o.end(), [](const std::pair<double,size_t>& a, const std::pair<double,size_t>& b){ return a.first < b.first; });
  const int n = o.size();
  std::vector<double> w;
  for(int k = 0; k < n; k++){
    w.clear();
    for(int j = std::max(0, k - _nw); j <= std::min(n - 1, k + _nw); j++)w.push_back(hits[o[j].second].dQdx/RecombinationDataCorrection::kCcalMC*1e-4);
    std::nth_element(w.begin(), w.begin() + w.size()/2, w.end());
    x[o[k].second] = w[w.size()/2];
  }
  return x;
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
double dEdxMCCorrection::Factor(int ib, double q, double fTrack, double x, bool sat){
//********************************************************************

  double q2;
  if(_model == 2){
    // same order of operations as calib_fit.C (gModel 2)
    q2 = ModelFactor(ib, x > 0 ? x : q, sat)*q*fTrack;
    q2 *= 1 + _tL[ib]*(std::fabs(_random.Gaus(0, 1)) - 0.67449);
    q2 += _k[ib]*_hitSmear[ib]*std::min(q2, _hitQMax)*_random.Gaus(0, 1);
  }
  else {
    q2 = RQ(ib, q)*q*fTrack;
    q2 += _random.Gaus(0, _hitSmear[ib]*std::min(q2, _hitQMax));
  }
  // the Gaussian tail can not make the charge negative
  q2 = std::max(q2, 0.01*q);
  return q2/q;
}

//********************************************************************
void dEdxMCCorrection::CorrectHit(AnaHitPD& hit, int ib, double fTrack, const CaloContext& ctx, double x, bool sat){
//********************************************************************

  if(hit.dQdx <= 0)return;
  const double q = hit.dQdx/RecombinationDataCorrection::kCcalMC*1e-4;
  const double f = Factor(ib, q, fTrack, x, sat);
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
  // period of the MC sample (nominal beam momentum) for the coherent smearing
  const double pmom = info ? static_cast<const AnaEventInfoPD*>(info)->NominalBeamMom : -1;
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
    const double fTrack = 1 + _random.Gaus(0, TrackSmear(ib, pmom));
    // TRUESAT: true particle of the reconstructed particle, for the saturation only on its true Bragg peak
    const AnaTrueParticleB* truePart = static_cast<const AnaTrueParticleB*>(part->TrueObject);

    // factor applied to each corrected hit, to propagate it to the same hit in HitsNoCalo
    std::map<Int_t, double> fac;
    {
      // local density of every hit from the uncorrected charges (MODEL 2), before any hit is changed
      const std::vector<double> xd = _model == 2 ? LocalDensity(part->Hits[2]) : std::vector<double>(part->Hits[2].size(), -1);
      for(size_t i = 0; i < part->Hits[2].size(); i++){
        AnaHitPD& h = part->Hits[2][i];
        const double q0 = h.dQdx; CorrectHit(h, ib, fTrack, ctx, xd[i], SatGate(h, truePart));
        if(q0 > 0)fac[h.UniqueID] = h.dQdx/q0;
      }
    }
    pdAnaUtils::RecomputeChi2PID(*part);

    for(AnaForcedTrackPD& ft : part->ForcedTrack){
      const int ibf = AngleBin(AngleXZ(ft.PositionStart, ft.PositionEnd, ft.DirectionStart));
      const std::vector<double> xd = _model == 2 ? LocalDensity(ft.Hits[2]) : std::vector<double>(ft.Hits[2].size(), -1);
      for(size_t i = 0; i < ft.Hits[2].size(); i++){
        AnaHitPD& h = ft.Hits[2][i];
        const double q0 = h.dQdx; CorrectHit(h, ibf, fTrack, ctx, xd[i], SatGate(h, truePart));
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
