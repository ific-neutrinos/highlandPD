#include "RecombinationDataCorrection.hxx"
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include <cassert>
#include <cmath>


const double RecombinationDataCorrection::kCcalData = 1.038e-3;
const double RecombinationDataCorrection::kCcalMC   = 1.0156e-3;

//********************************************************************
RecombinationDataCorrection::RecombinationDataCorrection(bool dataChargeUnits): _dataChargeUnits(dataChargeUnits){
//********************************************************************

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
  AnaBunch* bunch = static_cast<AnaBunch*>(spill.Bunches[0]);

  //this correction is only applied to data
  if(spill.GetIsMC())return;

  // The electric field is the local one of each hit (nominal field corrected with the SCE calibration map), the same that
  // the reconstruction (CalibrationdEdXPDSP) used to compute dEdx (9-dic-2026: before, a fixed 0.553 kV/cm of unknown origin
  // was used, which does not undo the reconstruction exactly)
  const Calorimetry& cal = pd::services().Calo();
  const CaloContext ctx = cal.NominalContext();

  // Loop over particles
  for(Int_t ipart = 0; ipart < (Int_t)bunch->Particles.size(); ipart++){
    AnaParticlePD* part = static_cast<AnaParticlePD*>(bunch->Particles[ipart]);
    
    // The un-corrected particle
    const AnaParticlePD* original = static_cast<const AnaParticlePD*>(part->Original);
    
    if (!original) continue; //?

    //loop over hits
    for(Int_t ihit = 0; ihit < (Int_t)part->Hits[2].size(); ihit++){
      double dEdx = original->Hits[2][ihit].dEdx;
      const double Efield = cal.GetLocalEfield(original->Hits[2][ihit], ctx);
      part->Hits[2][ihit].dEdx = DataRecombination(dEdx, Efield);
      if(_dataChargeUnits)part->Hits[2][ihit].dQdx = original->Hits[2][ihit].dQdx*kCcalMC/kCcalData;
    }
    // 10-dic-2026: also the hits of the forced track (the calorimetry of the shower candidates; before, they kept the dE/dx of
    // the reconstruction in data). Their chi2 (Chi2Proton/Muon of the forced track) is recomputed
    for(size_t ift = 0; ift < part->ForcedTrack.size() && ift < original->ForcedTrack.size(); ift++){
      AnaForcedTrackPD& ft = part->ForcedTrack[ift];
      const AnaForcedTrackPD& ft0 = original->ForcedTrack[ift];
      if(ft.Hits[2].size() != ft0.Hits[2].size())continue;
      for(size_t ihit = 0; ihit < ft.Hits[2].size(); ihit++){
        ft.Hits[2][ihit].dEdx = DataRecombination(ft0.Hits[2][ihit].dEdx, cal.GetLocalEfield(ft0.Hits[2][ihit], ctx));
        if(_dataChargeUnits)ft.Hits[2][ihit].dQdx = ft0.Hits[2][ihit].dQdx*kCcalMC/kCcalData;
      }
      pdAnaUtils::RecomputeChi2PID(ft);
    }

    //the chi2 PID depends on the hit dE/dx
    pdAnaUtils::RecomputeChi2PID(*part);
  }
}

