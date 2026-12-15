#include "BeamMomentumWeight.hxx"
#include "pdDataFiles.hxx"
#include "pdDataClasses.hxx"

//********************************************************************
BeamMomentumWeight::BeamMomentumWeight(const std::string& name):EventWeightBase(), BinnedParams(pd::DataDir("pdSystematics"), name, BinnedParams::k2D_SYMMETRIC){
//********************************************************************

  SetNParameters(GetNBins());
}

//********************************************************************
double BeamMomentumWeight::MomentumFraction(double pBI, double pNominal){
//********************************************************************

  if(pBI <= 0 || pNominal <= 0)return -1;
  // MC de 3 y 7 GeV (Prod4a, NominalP "1" en el generador): p_BI ya viene en fracción del nominal
  if(pNominal > 1.5 && pBI < 0.5*pNominal)return pBI;
  return pBI/pNominal;
}

//********************************************************************
Weight_h BeamMomentumWeight::ComputeWeight(const ToyExperiment& toy, const AnaEventC& event, const ToyBoxB& box){
//********************************************************************

  (void)box;
  Weight_h eventWeight = 1;

  const AnaEventPD& ev = *static_cast<const AnaEventPD*>(&event);
  const AnaEventInfoPD* info = static_cast<const AnaEventInfoPD*>(ev.EventInfo);
  const AnaBeamPD* beam = static_cast<const AnaBeamPD*>(ev.Beam);
  if(!info || !beam)return eventWeight;

  const double x = MomentumFraction(beam->BeamMomentum, info->NominalBeamMom);
  if(x < 0)return eventWeight;

  Float_t mean, error; Int_t index;
  if(!GetBinValues(info->NominalBeamMom, x, mean, error, index))return eventWeight;

  eventWeight.Systematic = mean + error*toy.GetToyVariations(_index)->Variations[index];
  eventWeight.Correction = mean;
  return eventWeight;
}
