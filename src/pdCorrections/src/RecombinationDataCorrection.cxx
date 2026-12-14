#include "RecombinationDataCorrection.hxx"
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include <cassert>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <algorithm>


const double RecombinationDataCorrection::kCcalData = 1.038e-3;
const double RecombinationDataCorrection::kCcalMC   = 1.0156e-3;

//********************************************************************
RecombinationDataCorrection::RecombinationDataCorrection(bool dataChargeUnits, const std::string& chargeScaleFile):
  _dataChargeUnits(dataChargeUnits), _xAnode(358.){
//********************************************************************

  if(chargeScaleFile.empty())return;
  std::ifstream in(chargeScaleFile.c_str());
  if(!in)throw std::runtime_error("RecombinationDataCorrection: cannot open " + chargeScaleFile);
  std::string line;
  while(std::getline(in, line)){
    const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
    std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
    if(key == "XANODE")ss >> _xAnode;
    else if(key == "RUN"){ int run; double a, b, dmin; if(!(ss >> run >> a >> b >> dmin))throw std::runtime_error("RecombinationDataCorrection: bad line in " + chargeScaleFile);
      _runScale[run] = std::vector<double>{a, b, dmin}; }
  }
  std::cout << "RecombinationDataCorrection: charge scale of the data for " << _runScale.size() << " runs from " << chargeScaleFile << std::endl;
}

//********************************************************************
double RecombinationDataCorrection::ChargeScale(int run, double x) const{
//********************************************************************

  auto it = _runScale.find(run);
  if(it == _runScale.end())return 1;
  const double d = std::max((_xAnode - std::fabs(x))/_xAnode, it->second[2]);
  return std::exp(it->second[0] + it->second[1]*d);
}

//********************************************************************
double RecombinationDataCorrection::DataRecombination(double dEdx, double Efield){
//********************************************************************

  // LAr density, recombination parameters of the reconstruction and new ones, calibration constant ratio
  const double rho = 1.38877;
  const double alpha = 0.930, beta = 0.212, alpha_new = 0.92, beta_new = 0.195, C_ratio = 0.995;
  return (C_ratio * exp(beta_new/beta * log(alpha + (beta*dEdx)/(rho*Efield) )) - alpha_new) * (rho*Efield/beta_new);
}

//********************************************************************
void RecombinationDataCorrection::Apply(AnaSpillC& spillC){
//********************************************************************

  //cast bunch
  AnaSpill& spill = *static_cast<AnaSpill*>(&spillC);
  // spills without bunch (bad DAQ) have nothing to correct
  if(spill.Bunches.empty())return;
  AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill.Bunches[0]);

  //this correction is only applied to data
  if(spill.GetIsMC())return;

  // The electric field is the local one of each hit (nominal field corrected with the SCE calibration map), the same that
  // the reconstruction (CalibrationdEdXPDSP) used to compute dEdx (9-dic-2026: before, a fixed 0.553 kV/cm of unknown origin
  // was used, which does not undo the reconstruction exactly)
  const Calorimetry& cal = pd::services().Calo();
  const CaloContext ctx = cal.NominalContext();

  // charge scale of the run (1 without table): scale of each hit from its position
  const int run = spill.EventInfo ? spill.EventInfo->Run : -1;
  const bool scale = !_runScale.empty() && _runScale.count(run);
  const double rho = 1.38877;
  // dE/dx of the reconstruction after dividing the charge by s: ModBox of the reconstruction at the local field
  auto Rescale = [&](double dEdx, double E, double s){
    if(s == 1 || dEdx <= 0 || dEdx > 1000)return dEdx;
    const double bp = ctx.ModBoxB/(rho*E), u = ctx.ModBoxA + bp*dEdx;
    if(u <= 0)return dEdx;
    return (std::pow(u, 1./s) - ctx.ModBoxA)/bp;
  };
  auto CorrectHit = [&](AnaHitPD& h, const AnaHitPD& h0){
    const double E = cal.GetLocalEfield(h0, ctx);
    const double s = scale ? ChargeScale(run, h0.Position.X()) : 1;
    const double dEdx0 = h0.dEdx, dQdx0 = h0.dQdx, int0 = h0.Integral;   // h and h0 can be the same hit
    h.dEdx = DataRecombination(Rescale(dEdx0, E, s), E);
    if(_dataChargeUnits || scale)h.dQdx = dQdx0*(_dataChargeUnits ? kCcalMC/kCcalData : 1.)/s;
    if(scale)h.Integral = int0/s;
    return s;
  };

  // scale at the end of the beam particle: for the hits without position (unassociated hits, saved only near the beam slice, and
  // hits without calorimetry of particles without calorimetry)
  double sBeam = 1;
  if(scale){
    double xb = -60.; // without beam particle: |x| of the typical beam stop
    AnaBeamPD* beam = static_cast<AnaBeamPD*>(spill.Beam);
    if(beam && beam->BeamParticle){ const double x = static_cast<AnaParticlePD*>(beam->BeamParticle)->PositionEnd[0]; if(std::fabs(x) < 1000)xb = x; }
    sBeam = ChargeScale(run, xb);
  }

  // Loop over particles
  for(Int_t ipart = 0; ipart < (Int_t)bunch->Particles.size(); ipart++){
    AnaParticlePD* part = static_cast<AnaParticlePD*>(bunch->Particles[ipart]);
    
    // The un-corrected particle
    const AnaParticlePD* original = static_cast<const AnaParticlePD*>(part->Original);
    
    if (!original) continue; //?

    // factor of each hit (by UniqueID) and their x, for the hits without calorimetry
    std::map<Int_t, double> fac; std::vector<double> xs;

    //loop over hits
    for(Int_t ihit = 0; ihit < (Int_t)part->Hits[2].size(); ihit++){
      const Int_t uid = original->Hits[2][ihit].UniqueID; const double x = original->Hits[2][ihit].Position.X();
      const double s = CorrectHit(part->Hits[2][ihit], original->Hits[2][ihit]);
      if(scale){ fac[uid] = s; xs.push_back(x); }
    }
    // 10-dic-2026: also the hits of the forced track (the calorimetry of the shower candidates; before, they kept the dE/dx of
    // the reconstruction in data). Their chi2 (Chi2Proton/Muon of the forced track) is recomputed
    for(size_t ift = 0; ift < part->ForcedTrack.size() && ift < original->ForcedTrack.size(); ift++){
      AnaForcedTrackPD& ft = part->ForcedTrack[ift];
      const AnaForcedTrackPD& ft0 = original->ForcedTrack[ift];
      if(ft.Hits[2].size() != ft0.Hits[2].size())continue;
      for(size_t ihit = 0; ihit < ft.Hits[2].size(); ihit++){
        const Int_t uid = ft0.Hits[2][ihit].UniqueID; const double x = ft0.Hits[2][ihit].Position.X();
        const double s = CorrectHit(ft.Hits[2][ihit], ft0.Hits[2][ihit]);
        if(scale){ if(!fac.count(uid))fac[uid] = s; xs.push_back(x); }
      }
      pdAnaUtils::RecomputeChi2PID(ft);
    }

    // hits without calorimetry: the factor of the same hit in the calorimetry, else the scale at the median x of the particle
    // (at the end of the beam particle if the particle has no calorimetry)
    if(scale && part->HitsNoCalo[2].size() == original->HitsNoCalo[2].size()){
      double sMed = sBeam;
      if(!xs.empty()){ std::nth_element(xs.begin(), xs.begin() + xs.size()/2, xs.end()); sMed = ChargeScale(run, xs[xs.size()/2]); }
      for(size_t ihit = 0; ihit < part->HitsNoCalo[2].size(); ihit++){
        const double int0 = original->HitsNoCalo[2][ihit].Integral;
        if(int0 <= 0)continue;
        auto it = fac.find(original->HitsNoCalo[2][ihit].UniqueID);
        part->HitsNoCalo[2][ihit].Integral = int0/(it != fac.end() ? it->second : sMed);
      }
    }

    //the chi2 PID depends on the hit dE/dx
    pdAnaUtils::RecomputeChi2PID(*part);
  }

  // unassociated hits (collection plane, saved only near the beam slice): the scale at the end of the beam particle. They have
  // no original copy: corrected in place (the correction is applied once per spill)
  if(scale)for(AnaHitPD& h : bunch->UnassociatedHits){
    if(h.WireID.Plane != 2 || h.Integral <= 0)continue;
    h.Integral /= sBeam;
  }
}
