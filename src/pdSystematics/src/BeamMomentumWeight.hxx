#ifndef BeamMomentumWeight_h
#define BeamMomentumWeight_h

#include "EventWeightBase.hxx"
#include "BinnedParams.hxx"

/// Peso por el momento del haz medido por el espectrómetro (BI), para que el espectro del MC reproduzca el de los datos
/// (15-dic-2026). Variable: x = p_BI / p_nominal; en el MC de 3 y 7 GeV de Prod4a el generador (NominalP "1") deja
/// p_BI ya en fracción del nominal, y se usa tal cual. Tabla (BinnedParams k2D_SYMMETRIC, data/<name>.dat):
///   min_pnom max_pnom min_x max_x peso error
/// con peso = datos/MC por intervalo de x (MC normalizado a los datos) y error = su error estadístico; cada intervalo
/// es un parámetro independiente en los toys. Fuera de la tabla, peso 1. Solo MC.
class BeamMomentumWeight: public EventWeightBase, public BinnedParams {
public:

  BeamMomentumWeight(const std::string& name = "BeamMomentum");
  virtual ~BeamMomentumWeight(){}

  using EventWeightBase::ComputeWeight;
  Weight_h ComputeWeight(const ToyExperiment& toy, const AnaEventC& event, const ToyBoxB& box);

  /// x = p_BI / p_nominal (en el MC con p_BI en fracción del nominal, p_BI); -1 si no hay momento
  static double MomentumFraction(double pBI, double pNominal);
};

#endif
