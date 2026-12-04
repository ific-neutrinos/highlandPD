#include "ParticlePositionSCECorrection.hxx"
#include "pdServiceManager.hxx"
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include <cassert>


//********************************************************************
ParticlePositionSCECorrection::ParticlePositionSCECorrection(){
//********************************************************************

  _sce = &pd::services().SCE();
}

//********************************************************************
void ParticlePositionSCECorrection::Apply(AnaSpillC& spillC){
//********************************************************************

  //cast bunch
  AnaSpill& spill = *static_cast<AnaSpill*>(&spillC);
  // spills without bunch (bad DAQ) have nothing to correct
  if(spill.Bunches.empty())return;
  AnaBunch* bunch = static_cast<AnaBunch*>(spill.Bunches[0]);

  // Loop over particles
  for(UInt_t ipart = 0; ipart < bunch->Particles.size(); ipart++){
    
    AnaParticlePD* part = static_cast<AnaParticlePD*>(bunch->Particles[ipart]);

    // The un-corrected particle
    const AnaParticlePD* original = static_cast<const AnaParticlePD*>(part->Original);
    
    if (!original) continue; //?

    int ntps = part->TrjPoints.size();
    //if no trajectory points correct only position start end
    if(ntps<1){
      _sce->ApplyParticlePositionCorrection(part);
    }
    else{
      //correct trajectory points
      _sce->ApplyTrjPointPositionCorrection(part);
      _sce->ApplyTrjPointDirectionCorrection(part);
      
      //correct length
      part->Length = pdAnaUtils::ComputeTrackLengthFromTrajectoryPoints(part);
      
      //correct end and start position/direction
      pdAnaUtils::ComputeParticlePositionAndDirection(part);
    }
    // forced track of the showers and space points (4-dic-2026)
    for(AnaForcedTrackPD& ft : part->ForcedTrack)_sce->ApplyForcedTrackCorrection(ft);
    _sce->ApplySpacePointCorrection(part);
  }
}

