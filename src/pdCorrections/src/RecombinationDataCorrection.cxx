#include "RecombinationDataCorrection.hxx"
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include <cassert>
#include <cmath>


//********************************************************************
RecombinationDataCorrection::RecombinationDataCorrection(){
//********************************************************************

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

  // LAr density. The electric field is the local one of each hit (nominal field corrected with the SCE calibration map),
  // the same that the reconstruction (CalibrationdEdXPDSP) used to compute dEdx (9-dic-2026: before, a fixed 0.553 kV/cm
  // of unknown origin was used, which does not undo the reconstruction exactly)
  double rho = 1.38877;
  const Calorimetry& cal = pd::services().Calo();
  const CaloContext ctx = cal.NominalContext();

  //recombination parameters
  double alpha = 0.930;
  double beta  = 0.212;
  double alpha_new = 0.92;
  double beta_new  = 0.195;

  //calibration constant ratio
  double C_ratio = 0.995;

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
      part->Hits[2][ihit].dEdx = (C_ratio * exp(beta_new/beta * log(alpha + (beta*dEdx)/(rho*Efield) )) - alpha_new) * (rho*Efield/beta_new);
    }

    //the chi2 PID depends on the hit dE/dx
    pdAnaUtils::RecomputeChi2PID(*part);
  }
}

