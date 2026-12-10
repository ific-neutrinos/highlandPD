#ifndef RecombinationDataCorrection_h
#define RecombinationDataCorrection_h

#include "CorrectionBase.hxx"
#include "BaseDataClasses.hxx"
#include "Calorimetry.hxx"

/// This class corrects data tracks dEdx for different
/// recombination parameters. With dataChargeUnits (10-dic-2026, secondaryKaonProductionXS and pairXS) it also converts the
/// data hit dQdx (collection plane) to the MC ADC units: dQdx * 1.0156e-3/1.038e-3 (the data reconstruction used
/// C_cal = 1.038e-3, the MC 1.0156e-3), so that dQdx/C_cal(MC) is the charge in electrons in data and MC alike (dEdx unchanged)

class RecombinationDataCorrection: public CorrectionBase {

public:
  
  RecombinationDataCorrection(bool dataChargeUnits = false);

  virtual ~RecombinationDataCorrection() {}

  /// Apply the sce correction
  void Apply(AnaSpillC& spill);

  /// dE/dx of the data chain from the dE/dx of the reconstruction (ModBox 0.930/0.212) at the local field Efield (kV/cm):
  /// recombination 0.92/0.195 and calibration constant ratio 0.995. Also used by dEdxMCCorrection on the corrected MC charge
  static double DataRecombination(double dEdxReco, double Efield);

  static const double kCcalData;   ///< 1.038e-3, plane 2
  static const double kCcalMC;     ///< 1.0156e-3, plane 2

protected:

  bool _dataChargeUnits;

};

#endif
