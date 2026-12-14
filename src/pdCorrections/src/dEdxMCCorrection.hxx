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
///
/// MODEL 2 (14-dic-2026, test/phase2/calib_fit.C; selected by a line "MODEL 2" in the table). The diagnosis with quantiles
/// (calib_quant.C) showed that (1) the data charge saturates at the Bragg peak (local density above ~24 x 10^4 e/cm, rr < 1.5 cm of
/// stopping protons), which the r_Q table did not have; (2) below that, the data/MC charge ratio is the difference between the
/// recombination of the data chain and that of the simulation, plus a small detector term; (3) the ratio is not a function of
/// the charge of the hit but of the local ionization density. So, per MC hit:
///
///   X   = median of Q of the hit and of its +-NEIGHBORS neighbours along the particle (hits ordered by residual range, only to
///         find the neighbours: no use of rr as a variable), the local density with less Landau fluctuation
///   A   = Rrec(X) (c0 + c1 (X - X_MIP)),  Rrec(X) = Q_data/Q_sim at the same true dE/dx (data chain: ModBox ArgoNeuT +
///         DataRecombination; simulation: ModBox ArgoNeuT; E fixed RECE), c0 such that A(X_MIP) = A_MIP (MIP anchor)
///   (f_track = 1 + N(0, TRKSMEAR): per period, from the TRKSMEARP line of the nominal beam momentum of the event, if any)
///   Q'  = A Sat(A X) Q f_track (1 + t_L (|N(0,1)| - 0.67449)) + N(0, k a min(Q', QMAX)),  Sat(x) = (1 + (x/Q_s)^n)^(-1/n)
///
/// TRUESAT pStop dSat (14-dic-2026, optional line): Sat only on the hits of the true Bragg peak. The saturation of the data charge
/// is a property of the ionization density of ONE particle (stopping protons), not of the collected charge: applied to every hit
/// with high charge it also cut the vertex overlaps, which in data do not saturate (k_dedx, test/phase2/kd_matched.C). With this
/// line, Sat is applied only to the hits whose particle's true particle (TrueObject) stops (MomentumEnd < pStop GeV) and that are
/// at less than dSat cm (SCE corrected hit position) from its true end; the rest get A Q only. Without the line, Sat everywhere.
class dEdxMCCorrection: public CorrectionBase {

public:

  dEdxMCCorrection(const std::string& file = "");
  virtual ~dEdxMCCorrection(){}

  void Apply(AnaSpillC& spill);

  /// r_Q at charge q (10^4 e/cm) in the theta_XZ interval ib
  double RQ(int ib, double q) const;
  int AngleBin(double thXZ) const;

protected:

  void CorrectHit(AnaHitPD& hit, int ib, double fTrack, const CaloContext& ctx, double x, bool sat = true);
  double Factor(int ib, double q, double fTrack, double x, bool sat = true);
  double AngleXZ(const Float_t* start, const Float_t* end, const Float_t* dir) const;

public:
  /// MODEL 2: local density X of each hit (median of the charge of the hit and its neighbours), in 10^4 e/cm, -1 without charge
  std::vector<double> LocalDensity(const std::vector<AnaHitPD>& hits) const;
  /// MODEL 2: Q_data/Q_sim at the same true dE/dx, at charge x (10^4 e/cm) of the simulation
  double Rrec(double x) const;
  /// MODEL 2: deterministic factor A(X) Sat(A(X) X) of the interval ib
  double ModelFactor(int ib, double x, bool sat = true) const;
  /// TRUESAT: whether the hit gets the saturation (true Bragg peak of its particle's true particle); always true without TRUESAT
  bool SatGate(const AnaHitPD& hit, const AnaTrueParticleB* truePart) const;
  int Model() const { return _model; }

protected:
  int _model;                                ///< 0: r_Q table (RQ lines); 2: MODEL 2
  std::map<int, std::vector<double> > _trkSmearP;   ///< TRKSMEARP lines: coherent smearing per period (nominal beam momentum, GeV)

public:
  /// coherent smearing of the interval ib for the period of nominal beam momentum pmom (GeV): its TRKSMEARP line, else TRKSMEAR
  double TrackSmear(int ib, double pmom) const;
protected:
  int _nw;                                   ///< MODEL 2: neighbours on each side for the local density
  double _recE;                              ///< MODEL 2: field (kV/cm) of Rrec
  double _truePStop, _trueDSat;              ///< TRUESAT (pStop GeV, dSat cm); -1: saturation on every hit
  std::vector<double> _mipX, _mipA, _c1, _qs, _n, _k, _tL;   ///< MODEL 2, per interval
  std::vector<double> _rx, _ry;              ///< MODEL 2: Rrec tabulated

  std::vector<double> _angles;               ///< theta_XZ interval edges (deg)
  std::vector<double> _trkSmear, _hitSmear;  ///< per interval
  double _hitQMax;
  std::vector<std::vector<double> > _q, _r;  ///< r_Q points (sorted in q, MIP anchor included) per interval
  double _meanHitSmear;

  TRandom3 _random;
};

#endif
