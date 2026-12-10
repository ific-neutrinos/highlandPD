#ifndef dEdxMCCorrection_h
#define dEdxMCCorrection_h

#include "CorrectionBase.hxx"
#include "BaseDataClasses.hxx"

#include "TRandom3.h"
#include <map>
#include <string>
#include <vector>

class AnaHitPD;
class AnaParticlePD;
struct CaloContext;

/// Correction of the MC calorimetry in CHARGE, collection plane (10-dic-2026; replaces the old dE/dx scaling with
/// BinnedParams dEdxMC_1/2, which no analysis used). Measured with stopping secondary protons (r_Q, smearing) and cosmics with
/// T0 (MIP anchor); tables in pdCorrections/data/dEdxMC_charge.dat (test/phase2/export_rQ_table.C). For every MC particle:
///
///   Q   = dQdx / C_cal(MC), in 10^4 e/cm
///   Q'  = r_Q(Q, theta_XZ) * Q * f_track + N(0, a(theta_XZ) * min(Q', QMAX))
///         f_track = 1 + N(0, sigma_track(theta_XZ)), one per particle (coherent scale of the track)
///   dQdx and Integral scaled by Q'/Q (the calibration factor dQdx*pitch/Integral does not change)
///   dEdx = the DATA chain on Q': ModBox of the reconstruction with the local field, then RecombinationDataCorrection::DataRecombination
///
/// theta_XZ of the particle from its SCE corrected start and end (SCE correction applied before). The hits of the forced
/// track (shower candidates) get the same treatment, with the angle of the forced track and the f_track of the particle; the
/// HitsNoCalo of a particle that are also one of its corrected hits get the same factor. The rest of the hits without
/// calorimetry (HitsNoCalo of other hits, unassociated hits) only get the per-hit smearing, with the average a, as a relative
/// smearing of the Integral (no charge is known for them; at the MIP r_Q ~ 1). The chi2 PID is recomputed.
/// Random numbers seeded per event and particle (run, subrun, event, UniqueID): reproducible event by event.
class dEdxMCCorrection: public CorrectionBase {

public:

  dEdxMCCorrection(const std::string& file = "");
  virtual ~dEdxMCCorrection(){}

  void Apply(AnaSpillC& spill);

  /// r_Q at charge q (10^4 e/cm) in the theta_XZ interval ib
  double RQ(int ib, double q) const;
  int AngleBin(double thXZ) const;

protected:

  void CorrectHit(AnaHitPD& hit, int ib, double fTrack, const CaloContext& ctx);
  double Factor(int ib, double q, double fTrack);
  double AngleXZ(const Float_t* start, const Float_t* end, const Float_t* dir) const;

  std::vector<double> _angles;               ///< theta_XZ interval edges (deg)
  std::vector<double> _trkSmear, _hitSmear;  ///< per interval
  double _hitQMax;
  std::vector<std::vector<double> > _q, _r;  ///< r_Q points (sorted in q, MIP anchor included) per interval
  double _meanHitSmear;

  TRandom3 _random;
};

#endif
