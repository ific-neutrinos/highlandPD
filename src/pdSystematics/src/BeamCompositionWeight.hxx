#ifndef BeamCompositionWeight_h
#define BeamCompositionWeight_h

#include "EventWeightBase.hxx"
#include "BinnedParams.hxx"


class BeamCompositionWeight: public EventWeightBase, public BinnedParams {
public:
  
  /// name: fichero data/<name>.dat (la tesis usa "beamComp"; secondaryKaonProductionXS, "beamComp_d01", 15-dic-2026)
  BeamCompositionWeight(const std::string& name = "beamComp");
  virtual ~BeamCompositionWeight(){}
  
  using EventWeightBase::ComputeWeight;
  Weight_h ComputeWeight(const ToyExperiment& toy, const AnaEventC& event, const ToyBoxB& box);

};

#endif
