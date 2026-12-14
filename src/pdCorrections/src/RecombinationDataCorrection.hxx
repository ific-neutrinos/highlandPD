#ifndef RecombinationDataCorrection_h
#define RecombinationDataCorrection_h

#include "CorrectionBase.hxx"
#include "BaseDataClasses.hxx"
#include "Calorimetry.hxx"
#include <map>
#include <string>
#include <vector>

/// This class corrects data tracks dEdx for different
/// recombination parameters. With dataChargeUnits (10-dic-2026, secondaryKaonProductionXS and pairXS) it also converts the
/// data hit dQdx (collection plane) to the MC ADC units: dQdx * 1.0156e-3/1.038e-3 (the data reconstruction used
/// C_cal = 1.038e-3, the MC 1.0156e-3), so that dQdx/C_cal(MC) is the charge in electrons in data and MC alike (dEdx unchanged)
///
/// With a charge scale table (14-dic-2026, dataChargeScale.dat, test/phase2/calib_runscale.C) it also corrects the calibration
/// of the data charge run by run and with the drift distance (the 7 GeV runs drift by up to 12 %, lifetime-like): the charge of
/// every collection-plane hit is divided by s = exp(a + b max(D, Dmin)), D = (XANODE - |x|)/XANODE, with (a, b, Dmin) of the
/// run (1 for runs not in the table), relative to the 6 GeV data on which the MC correction was measured. dQdx and Integral are
/// divided by s and the dE/dx is redone from the reconstruction one, ((alpha + beta' dEdx)^(1/s) - alpha)/beta' (the ModBox of
/// the reconstruction at the local field), before the recombination of the data. x of each hit: its position (calorimetry
/// hits); hits without calorimetry take the factor of the same hit in the calorimetry, else the scale at the median x of the
/// calorimetry hits of their particle (at the end of the beam particle if it has none); unassociated hits, the scale at the end
/// of the beam particle (they are only saved near the beam slice).

class RecombinationDataCorrection: public CorrectionBase {

public:
  
  RecombinationDataCorrection(bool dataChargeUnits = false, const std::string& chargeScaleFile = "");

  virtual ~RecombinationDataCorrection() {}

  /// Apply the sce correction
  void Apply(AnaSpillC& spill);

  /// dE/dx of the data chain from the dE/dx of the reconstruction (ModBox 0.930/0.212) at the local field Efield (kV/cm):
  /// recombination 0.92/0.195 and calibration constant ratio 0.995. Also used by dEdxMCCorrection on the corrected MC charge
  static double DataRecombination(double dEdxReco, double Efield);

  static const double kCcalData;   ///< 1.038e-3, plane 2
  static const double kCcalMC;     ///< 1.0156e-3, plane 2

  /// charge scale of the data of run at x (cm), 1 without table or for runs not in it
  double ChargeScale(int run, double x) const;

protected:

  bool _dataChargeUnits;
  double _xAnode;
  std::map<int, std::vector<double> > _runScale;   ///< run -> a, b, Dmin

};

#endif
