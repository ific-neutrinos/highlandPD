#ifndef BeamPartIdEffWeight_h
#define BeamPartIdEffWeight_h

#include "EventWeightBase.hxx"
#include "BinnedParams.hxx"


class BeamPartIdEffWeight: public EventWeightBase, public BinnedParams {
public:
  
  /// name: fichero data/<name>.dat (la tesis usa "BeamPartIdEffWeight", con la columna de la eficiencia del MC de la
  /// muestra de análisis en %; secondaryKaonProductionXS, "BeamPartIdEffWeight_d01", en fracción, 15-dic-2026)
  BeamPartIdEffWeight(const std::string& name = "BeamPartIdEffWeight");
  virtual ~BeamPartIdEffWeight(){}

  /// computes the weight for this event
  using EventWeightBase::ComputeWeight;
  Weight_h ComputeWeight(const ToyExperiment& toy, const AnaEventC& event, const ToyBoxB& box);

  /// Is this true object relevant for this systematic
  bool IsRelevantTrueObject(const AnaEventC& event, const AnaTrueObjectC& trueObj) const;

};

#endif
