#ifndef muCandidateUtils_h
#define muCandidateUtils_h
// Candidatos a mu+ de K+ -> mu+ nu en reposo: variables de cada candidato (PFParticle con traza, o sin traza con su
// traza forzada) a partir de un minitree del módulo CreateHighlandMiniTree (highlandAnalysis). Una sola definición
// para el análisis (secondaryKaonProductionXS) y las macros de test/phase2 (mu_candidates_minitrees.C): mismos
// números en los dos sitios. Solo cabecera (funciones inline) para que la usen también las macros con ACLiC.
//
// Uso: MakeContext una vez por evento (partículas del bunch, hits no asociados, truth, haz) y Compute para cada
// partícula; Compute devuelve false si la partícula no es candidato (preselección: longitud y extremos válidos, p de
// rango de mu en [kPMin, ctx.pMax] MeV/c; ctx.pMax = kPMax salvo en el modo de 1 GeV). Las variables y su significado, en Candidate.
//
// Eventos con volcado completo (AnaEventInfoPD::FullDump, MC con un K+ en la cadena del haz): el módulo guarda
// completos todos los PFParticles, más de lo que guardaría en un evento normal (y en datos). Para tratarlos como uno
// normal sin perder nada, MakeNormalView da la "vista normal" del evento (lo que el módulo habría guardado), sin
// tocar el spill; la vista completa es la lista original. Ver NormalSaveMode.
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include "PIDTables.hxx"
#include "pdDataFiles.hxx"
#include <fstream>
#include <sstream>
#include "TProfile.h"
#include "TVector3.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
#include "TVectorD.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <set>
#include <vector>

namespace muCandUtils {

  // Como el módulo (CreateHighlandMiniTree.fcl)
  const double kActive[6] = {-360., 360., 0., 607.5, 0., 695.};
  const TVector3 kAxisStart[2] = {TVector3(-28.6, 424.6, 0.96), TVector3(-30.1, 423.0, 0.0)};   // datos, MC
  const TVector3 kAxisDir = TVector3(-0.18, -0.20, 0.96).Unit();
  const double kAxisLength = 700.;
  const double kPMin = 100., kPMax = 600.;      // MeV/c, candidato amplio
  const double kPMax1GeV = 1500.;               // MeV/c, modo de 1 GeV (muestras de control: mu del haz que paran)
  const double kWinMin = 180., kWinMax = 300.;  // MeV/c, ventana del módulo (MuCandidateLength)
  const double kNear = 10.;                     // cm, actividad en un extremo
  const double kBragg = 5.;                     // cm, dE/dx en el extremo

  inline bool Valid(const Float_t* x){ return x[0] > -900 && x[1] > -900 && x[2] > -900; }
  inline TVector3 V(const Float_t* x){ return TVector3(x[0], x[1], x[2]); }

  inline double DistToFaces(const TVector3& p){
    return std::min({p.X()-kActive[0], kActive[1]-p.X(), p.Y()-kActive[2], kActive[3]-p.Y(), p.Z()-kActive[4], kActive[5]-p.Z()});
  }
  inline double DistToSegment(const TVector3& p, const TVector3& a, const TVector3& b){
    const TVector3 ab = b - a;
    const double l2 = ab.Mag2();
    double t = l2 > 0 ? (p - a).Dot(ab)/l2 : 0.;
    t = std::max(0., std::min(1., t));
    return (p - (a + t*ab)).Mag();
  }
  inline double DistToAxis(const TVector3& p, int isMC){
    return DistToSegment(p, kAxisStart[isMC], kAxisStart[isMC] + kAxisLength*kAxisDir);
  }
  inline double MuRangeP(double length){   // MeV/c
    return length > 0 ? 1000.*pdAnaUtils::ComputeRangeMomentum(length, 13) : -1;
  }
  inline bool HasHits(const AnaParticlePD* p){ return !p->Hits[2].empty() || p->NHits > 0; }

  // Hits de calorimetría del plano 2 del candidato: los de la traza o, en un PFParticle sin traza (tipo shower), los de su
  // traza forzada, que el módulo guarda solo con SaveForcedTrackHits (25-nov). En las trazas no cambia nada (no tienen
  // traza forzada). Todas las variables de dE/dx, chi2 y Michel propio del candidato salen de aquí.
  inline const std::vector<AnaHitPD>& CaloHits(const AnaParticlePD* p){
    if(p->Hits[2].empty() && !p->ForcedTrack.empty())return p->ForcedTrack[0].Hits[2];
    return p->Hits[2];
  }

  // Los dos extremos en la escala del rango residual (RR) de la calorimetría (plano 2): B, el final de Pandora, en
  // RR = 0; A, el inicio, en RRMax, el RR del hit más lejano. No se usa p->Length: es la longitud reconstruida sin
  // corregir de SCE, y el RR de los hits está corregido (y la calorimetría puede no tener hits en los primeros cm de
  // la traza): RRMax - Length va de -14 a +14 cm (percentiles 5 y 95, trazas de 30-90 cm), y con Length la ventana
  // del extremo A quedaba vacía en el 14 % de las trazas (corregido el 24-nov). -1 sin hits con RR.
  inline double RRMax(const AnaParticlePD* p){
    double m = -1;
    for(const AnaHitPD& h : CaloHits(p))if(h.ResidualRange >= 0 && h.ResidualRange > m)m = h.ResidualRange;
    return m;
  }

  // Hits con dE/dx utilizable (los demás se ignoran en todas las variables de dE/dx y chi2)
  inline bool GooddEdx(const AnaHitPD& h){ return h.dEdx > 0 && h.dEdx <= 100 && h.ResidualRange >= 0; }

  // Factor de calibración local de la carga en un extremo (4-dic): mediana, en los hits de calorimetría propios a < win cm
  // del extremo (B: RR < win; A: RRMax - RR < win), de dQdx·Pitch/Integral (energy = false: carga calibrada por unidad de
  // área del hit en ADC x tick) o de dEdx·Pitch/Integral (energy = true: MeV por ADC x tick). Recoge la ganancia, el tiempo
  // de vida y las correcciones X, YZ y de normalización de la calorimetría de ese punto; multiplicado por las sumas de
  // Integral (HitsAround: hits de otras partículas y no asociados, sin calorimetría) da carga o energía calibradas.
  // -1 sin hits utilizables.
  inline double EndCalFactor(const AnaParticlePD* p, bool atB, bool energy, double win = 5.){
    std::vector<double> v;
    const double L = atB ? 0 : RRMax(p);
    for(const AnaHitPD& h : CaloHits(p)){
      if(!GooddEdx(h) || h.Integral <= 0 || h.Pitch <= 0)continue;
      const double rr = atB ? h.ResidualRange : L - h.ResidualRange;
      if(rr < 0 || rr >= win)continue;
      const double num = (energy ? h.dEdx : h.dQdx)*h.Pitch;
      if(num > 0)v.push_back(num/h.Integral);
    }
    if(v.empty())return -1;
    std::nth_element(v.begin(), v.begin() + v.size()/2, v.end());
    return v[v.size()/2];
  }

  // dE/dx medio de los hits del plano 2 a < kBragg cm de cada extremo (por residual range: RR
  // pequeño = cerca de PositionEnd, en la convención de la calorimetría de Pandora; el extremo A, en RRMax). -1 sin hits
  inline void EndsdEdx(const AnaParticlePD* p, double& dEdxA, double& dEdxB, int& nA, int& nB){
    double sA = 0, sB = 0; nA = nB = 0;
    const double L = RRMax(p);
    for(const AnaHitPD& h : CaloHits(p)){
      if(!GooddEdx(h))continue;
      if(h.ResidualRange < kBragg){ sB += h.dEdx; nB++; }
      if(h.ResidualRange > L - kBragg){ sA += h.dEdx; nA++; }
    }
    dEdxA = nA ? sA/nA : -1; dEdxB = nB ? sB/nB : -1;
  }

  inline double Chi2Trimmed(const AnaParticlePD* p, int pdg, bool stopAtB, double trim);

  // chi2/ndf de una hipótesis con la orientación de Pandora (fwd: se para en PositionEnd) y al revés
  // (rev: RR' = RRMax - RR, se para en PositionStart). -1 si no hay. Con Chi2Trimmed (sin recorte), no con
  // pdAnaUtils::Chi2PID: mismo filtro de hits (GooddEdx) y misma referencia del extremo A que el resto de variables
  inline void Chi2Both(const AnaParticlePD* p, int pdg, double& fwd, double& rev){
    fwd = Chi2Trimmed(p, pdg, true, 0);
    rev = Chi2Trimmed(p, pdg, false, 0);
  }

  // chi2/ndf de la hipótesis pdg con la parada en B (stopAtB, el final de Pandora) o en A, quitando los hits a menos
  // de trim cm de la parada y restando trim al rango residual de los demás: la parada se mueve trim cm hacia dentro.
  // Para trazas con hits de otra partícula pegados al final (el Michel) o que se pasan de la parada. Fórmula de
  // pdAnaUtils::Chi2PID (plano 2, sin el primer ni el último hit en el orden guardado, plantilla de dE/dx frente al
  // rango residual, resolución en dE/dx de la calorimetría), pero solo con hits GooddEdx (Chi2PID solo quita dE/dx >
  // 1000 y -999) y la orientación contraria referida a RRMax. Con trim = 0, el chi2 de Chi2Both. -1 sin hits.
  inline double Chi2Trimmed(const AnaParticlePD* p, int pdg, bool stopAtB, double trim){
    const std::vector<AnaHitPD>& hits = CaloHits(p);
    if(hits.size() < 3)return -1;
    TProfile* profile = const_cast<TProfile*>(pd::services().PID().GetdEdxTemplate(pdg));
    if(!profile)return -1;
    const double L = stopAtB ? 0 : RRMax(p);
    double chi2 = 0; int npt = 0;
    for(size_t i = 1; i + 1 < hits.size(); i++){
      const AnaHitPD& h = hits[i];
      if(!GooddEdx(h))continue;
      double rr = stopAtB ? h.ResidualRange : std::max(0., L - h.ResidualRange);
      if(trim > 0){ if(rr < trim)continue; rr -= trim; }
      const int bin = profile->FindBin(rr);
      if(bin < 1 || bin > profile->GetNbinsX())continue;
      double t = profile->GetBinContent(bin), te = profile->GetBinError(bin);
      if(t < 1e-6)t = (profile->GetBinContent(bin - 1) + profile->GetBinContent(bin + 1))/2.;
      if(te < 1e-6)te = (profile->GetBinError(bin - 1) + profile->GetBinError(bin + 1))/2.;
      const double res = (0.04231 + 0.0001783*h.dEdx*h.dEdx)*h.dEdx;
      chi2 += std::pow(h.dEdx - t, 2)/(te*te + res*res);
      npt++;
    }
    return npt > 0 ? chi2/npt : -1;
  }

  // Mejor chi2/ndf (el menor) recortando trim = 0, kTrimStep, ..., kTrimMax cm de la parada (Chi2Trimmed); en bestTrim,
  // el recorte que lo da (-1 sin chi2)
  const double kTrimMax = 10., kTrimStep = 1.;
  inline double Chi2BestTrim(const AnaParticlePD* p, int pdg, bool stopAtB, double& bestTrim){
    double best = -1; bestTrim = -1;
    for(double trim = 0; trim <= kTrimMax + 1e-6; trim += kTrimStep){
      const double c = Chi2Trimmed(p, pdg, stopAtB, trim);
      if(c >= 0 && (best < 0 || c < best)){ best = c; bestTrim = trim; }
    }
    return best;
  }

  // Puntuación CNN de Michel media de los hits propios (plano 2) a < kBragg cm de cada extremo
  inline void OwnMichel(const AnaParticlePD* p, double& mA, double& mB){
    double sA = 0, sB = 0; int nA = 0, nB = 0;
    const double L = RRMax(p);
    for(const AnaHitPD& h : CaloHits(p)){
      if(h.ResidualRange < 0 || h.CNN[2] < 0)continue;
      if(h.ResidualRange < kBragg){ sB += h.CNN[2]; nB++; }
      if(h.ResidualRange > L - kBragg){ sA += h.CNN[2]; nA++; }
    }
    mA = nA ? sA/nA : -1; mB = nB ? sB/nB : -1;
  }

  // Hits propios (plano 2) con CNN de Michel > 0,5 a < kBragg cm del extremo atB (B = final de Pandora, RR pequeño;
  // A = inicio, RR cerca de RRMax): el Michel que Pandora mete en la traza del mu no aparece en los hits de alrededor
  inline int OwnMichelHits(const AnaParticlePD* p, bool atB){
    const double L = RRMax(p);
    int n = 0;
    for(const AnaHitPD& h : CaloHits(p)){
      if(h.ResidualRange < 0 || h.CNN[2] <= 0.5)continue;
      if(atB ? h.ResidualRange < kBragg : h.ResidualRange > L - kBragg)n++;
    }
    return n;
  }

  // Pico de Bragg interior: máximo de la media de 5 hits consecutivos (plano 2, por residual range)
  // con todos a > kBragg cm de los dos extremos. Trazas K+mu fundidas: el pico de la K a ~54 cm del
  // final del mu
  inline void InteriorPeak(const AnaParticlePD* p, double& peak, double& rrPeak){
    peak = -1; rrPeak = -1;
    std::vector<std::pair<double,double>> h;   // (RR, dE/dx)
    for(const AnaHitPD& x : CaloHits(p))if(GooddEdx(x))h.push_back({x.ResidualRange, x.dEdx});
    std::sort(h.begin(), h.end());
    const int w = 5;
    const double L = RRMax(p);
    for(int i = 0; i + w <= int(h.size()); i++){
      if(h[i].first < kBragg || h[i+w-1].first > L - kBragg)continue;
      double m = 0; for(int k = 0; k < w; k++)m += h[i+k].second; m /= w;
      if(m > peak){ peak = m; rrPeak = h[i+w/2].first; }
    }
  }

  struct Activity { int nParts = 0, nHits = 0; double michel = -1; };
  // Otros PFParticles con algún extremo a < kNear cm de x: cuántos, sus hits del plano 2 y la
  // puntuación CNN de Michel media de esos hits
  inline Activity ActivityAt(const TVector3& x, const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts){
    Activity a; double sm = 0; int nm = 0;
    for(const AnaParticlePD* q : parts){
      if(q == self)continue;
      bool near = false;
      if(Valid(q->PositionStart) && (V(q->PositionStart) - x).Mag() < kNear)near = true;
      if(Valid(q->PositionEnd)   && (V(q->PositionEnd)   - x).Mag() < kNear)near = true;
      if(!near)continue;
      a.nParts++;
      a.nHits += q->Hits[2].size();
      for(const AnaHitPD& h : q->Hits[2])if(h.CNN[2] >= 0){ sm += h.CNN[2]; nm++; }
    }
    if(nm)a.michel = sm/nm;
    return a;
  }

  // ---- Variables añadidas el 20-nov ----
  const double kWirePitch = 0.479;   // cm, plano de colección
  const double kTickCm = 0.0785;     // cm por tick (0,5 us x ~1,57 mm/us)
  const double kRadii[3] = {5., 10., 20.};

  // Hit de calorimetría del plano 2 más cercano a un extremo (por residual range): atB = PositionEnd
  inline const AnaHitPD* EndHit(const AnaParticlePD* p, bool atB){
    const AnaHitPD* best = nullptr;
    for(const AnaHitPD& h : CaloHits(p)){
      if(h.ResidualRange < 0)continue;
      if(!best || (atB ? h.ResidualRange < best->ResidualRange : h.ResidualRange > best->ResidualRange))best = &h;
    }
    return best;
  }

  // Hits del plano 2 alrededor de un hit (distancia 2D hilo-tiempo en la misma TPC), para kRadii: todos los
  // PFParticles (salvo los hits de calorimetría del propio candidato) y los hits no asociados
  struct Around { int n[3] = {0, 0, 0}, nMichel[3] = {0, 0, 0}; double michel[3] = {-1, -1, -1}, charge[3] = {0, 0, 0}; };
  inline Around HitsAround(const AnaHitPD* h0, const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts, const std::vector<AnaHitPD>& unassoc){
    Around a;
    if(!h0)return a;
    double sm[3] = {0, 0, 0}; int nm[3] = {0, 0, 0};
    auto add = [&](const AnaHitPD& h){
      if(h.WireID.Plane != 2 || h.WireID.TPC != h0->WireID.TPC)return;
      const double dw = (h.WireID.Wire - h0->WireID.Wire)*kWirePitch, dt = (h.PeakTime - h0->PeakTime)*kTickCm;
      if(std::abs(dw) >= kRadii[2] || std::abs(dt) >= kRadii[2])return;
      const double d = std::hypot(dw, dt);
      for(int r = 0; r < 3; r++){
        if(d >= kRadii[r])continue;
        a.n[r]++; a.charge[r] += h.Integral;
        if(h.CNN[2] >= 0){ sm[r] += h.CNN[2]; nm[r]++; if(h.CNN[2] > 0.5)a.nMichel[r]++; }
      }
    };
    // en un candidato tipo shower con los hits de la traza forzada, sus HitsNoCalo incluyen esos mismos hits: se quitan,
    // como los hits de calorimetría de una traza (el resto de sus HitsNoCalo, p. ej. un Michel pegado, sí cuenta)
    std::set<Int_t> own;
    if(self && self->Hits[2].empty())for(const AnaHitPD& h : CaloHits(self))own.insert(h.UniqueID);
    for(const AnaParticlePD* q : parts){
      if(q != self)for(const AnaHitPD& h : q->Hits[2])add(h);
      for(const AnaHitPD& h : q->HitsNoCalo[2])if(q != self || !own.count(h.UniqueID))add(h);
    }
    for(const AnaHitPD& h : unassoc)add(h);
    for(int r = 0; r < 3; r++)if(nm[r])a.michel[r] = sm[r]/nm[r];
    return a;
  }

  // Media truncada del dE/dx (plano 2): se ordenan y se quitan el 10 % más bajo y el 40 % más alto.
  // body: sin los kBragg cm de cada extremo. -1 con menos de 5 hits
  inline double TruncMean(const AnaParticlePD* p, bool body){
    std::vector<double> v;
    const double L = RRMax(p);
    for(const AnaHitPD& h : CaloHits(p)){
      if(!GooddEdx(h))continue;
      if(body && (h.ResidualRange < kBragg || h.ResidualRange > L - kBragg))continue;
      v.push_back(h.dEdx);
    }
    if(v.size() < 5)return -1;
    std::sort(v.begin(), v.end());
    const size_t i0 = size_t(0.1*v.size()), i1 = size_t(0.6*v.size());
    double sum = 0; for(size_t i = i0; i < i1; i++)sum += v[i];
    return i1 > i0 ? sum/(i1 - i0) : -1;
  }

  // Lo que acaba en el inicio del mu (la K): otros PFParticles con un extremo a < kNear cm de x; el de mayor
  // dE/dx (kBragg cm) en ese extremo
  struct KAtStart { int n = 0, isTrack = -1; double dEdx = -1, length = -1, pRangeK = -1; const AnaParticlePD* best = nullptr; };
  inline KAtStart KAt(const TVector3& x, const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts){
    KAtStart k;
    for(const AnaParticlePD* q : parts){
      if(q == self)continue;
      const bool nearA = Valid(q->PositionStart) && (V(q->PositionStart) - x).Mag() < kNear;
      const bool nearB = Valid(q->PositionEnd) && (V(q->PositionEnd) - x).Mag() < kNear;
      if(!nearA && !nearB)continue;
      k.n++;
      double dA, dB; int nA, nB; EndsdEdx(q, dA, dB, nA, nB);
      const double d = std::max(nearA ? dA : -1., nearB ? dB : -1.);
      if(d > k.dEdx || !k.best){   // sin dE/dx en ninguno, el primero (26-nov: para la truth de la medida C; k.dEdx sigue a -1)
        k.dEdx = d; k.length = q->Length; k.isTrack = q->Type == AnaParticlePD::kTrack; k.best = q;
        // ComputeRangeMomentum solo tiene mu y p: escalado con la masa (mismo beta*gamma), R_K(p) = (mK/mmu) R_mu(p mmu/mK)
        const double r = pdAnaUtils::kKaonMass/pdAnaUtils::kMuonMass;
        k.pRangeK = q->Length > 0 ? 1000.*r*pdAnaUtils::ComputeRangeMomentum(q->Length/r, 13) : -1;
      }
    }
    return k;
  }

  // ---- Forced mother (27-nov-2026, medida C) ----
  // Como la forced daughter de la tesis (secondaryKaonPairXS) pero al revés: la K que se para en el inicio del mu. Se
  // miran las partículas del evento (trazas, o PFParticles con traza forzada) con un extremo a < kFMMax cm del inicio
  // del mu; para cada una, la parada es ese extremo: chi2 de K, p y mu (Chi2Trimmed, sin recorte), dE/dx (kBragg cm) en
  // él, longitud. Se devuelven la más cercana y la de menor chi2 de K (los cortes se eligen después, fuera).
  const double kFMMax = 10.;
  // angMax, angMaxRR: mayor cambio de dirección a lo largo de la madre (KinkOnTrack) y su distancia a la parada (rango
  // residual); prev*: el trozo anterior (partícula con un extremo a < kFMMax del otro extremo de la madre: Pandora parte la
  // K en una dispersión grande), su distancia, el ángulo entre los dos trozos, su longitud y si es la misma K true
  struct KMother { Float_t dist = -1, length = -1, chi2K = -1, chi2P = -1, chi2Mu = -1, dEdx = -1; Int_t isTrack = -1, isParent = 0, nHits = -1, tTrueK = -1, tPDG = 0;
                   Float_t angMax = -1, angMaxRR = -1, prevDist = -1, prevAngle = -1, prevLength = -1; Int_t prevTrueSame = -1;
                   // 30-nov (medida C: separar el vértice de producción de la K de un quasi-elástico): truth del trozo
                   // anterior (PDG; si es la K madre de la K, el paso K+ -> K+), chi2 de K y dE/dx del trozo anterior en el
                   // extremo de la unión, y actividad en el extremo lejano: partículas (trazas o con traza forzada, ni la K
                   // ni el mu) con un extremo a < 5 y < 10 cm, y sus hits de calorimetría (plano 2) a < 10 cm
                   Int_t prevTruePDG = 0, prevTrueIsMother = -1, farN5 = -1, farN10 = -1, farHits10 = -1; Float_t prevChi2K = -1, prevdEdx = -1;
                   // 1-dic (medida C: clasificador de uniones con variables que no dependen del haz; ForcedMotherExtras): hits del
                   // plano 2 alrededor de la unión (distancia 2D hilo-tiempo al hit de calorimetría de la K más cercano al extremo
                   // lejano, sin los hits de la K, del trozo anterior ni del mu) a < 5, 10 y 20 cm, su carga y cuántos con CNN EM >
                   // 0,5 a < 10 cm (-1 sin hit); dE/dx de la K en el extremo lejano (kBragg cm); trozo anterior: media truncada
                   // de dE/dx, puntuación CNN EM, si es traza, distancia de su otro extremo a las caras del volumen activo
                   // (negativa fuera); partículas con un extremo a < 5 cm de la unión con media truncada > 3,5 MeV/cm (protones),
                   // showers con un extremo a < 10 cm, y distancia de la unión al cuerpo de otra traza (puntos a más de 5 cm de
                   // sus extremos; la K sale de en medio de una traza; -1 si no hay a < 10 cm)
                   Int_t jnHits[3] = {-1, -1, -1}, jnEM10 = -1, prevIsTrack = -1, farNHIP5 = -1, farNShw10 = -1;
                   Float_t jnCharge[3] = {-1, -1, -1}, fardEdx = -1, prevTrMean = -1, prevCnnEM = -1, prevFarFaces = -999, farOnBody = -1;
                   // 2-dic (medida C, enfoque ingenuo: el QE tiene 0-1 visibles y una K+ cargada que entra; la producción, mucha
                   // actividad y el pi del haz o un K0L): multiplicidad contando solo objetos guardados completos (con hits o
                   // trayectoria; los de resumen inflaban la cuenta fuera de la beam slice): trazas o showers con un extremo a
                   // < 5 y < 10 cm, showers (Type kShower) a < 10 cm, trazas a < 5 cm; traza entrante = la traza completa más
                   // larga (ni la K ni el mu) con un extremo a < 5 cm de la unión: longitud, media truncada de dE/dx (TruncMean),
                   // ángulo con la dirección de la K en la unión, distancia de su otro extremo a las caras (negativa fuera)
                   Int_t farN5c = -1, farN10c = -1, farNShw10c = -1, farNTrk5c = -1;
                   Float_t inLength = -1, inTrMean = -1, inAngle = -1, inFaces = -999;
                   const AnaParticlePD* part = nullptr, *prevPart = nullptr;   // la partícula y su trozo anterior (no se guardan)
                   // extremo lejano (el inicio de la K) y sus distancias a la traza del primario de la beam slice y al vértice
                   // (27-nov, medida A: una K de la primera interacción empieza donde acaba el haz); -1 sin beam slice
                   Float_t farX = -999, farY = -999, farZ = -999, farBeam = -1, farVtx = -1; };

  // Puntos válidos (posición corregida por SCE, 4-dic) de la trayectoria de una traza o de su traza forzada; si no hay (trazas forzadas),
  // las posiciones de sus hits de calorimetría ordenadas por rango residual (27-nov: en d01 los hits de las trazas forzadas
  // no tienen posición 3D, así que en la práctica la dispersión reconstruida solo existe para las trazas)
  inline std::vector<TVector3> TrackPoints(const AnaParticlePD* q){
    std::vector<TVector3> v;
    const bool isTrk = q->Type == AnaParticlePD::kTrack;
    const std::vector<AnaTrajectoryPointPD>* tp = isTrk ? &q->TrjPoints : (!q->ForcedTrack.empty() ? &q->ForcedTrack[0].TrjPoints : nullptr);
    if(tp)for(const AnaTrajectoryPointPD& x : *tp)if(x.Position_NoSCE.X() > -900 && x.Position_NoSCE.Y() > -900 && x.Position_NoSCE.Z() > -900)v.push_back(x.Position);
    if(v.size() >= 3)return v;
    // sin trayectoria (las trazas forzadas no la guardan): hits de calorimetría del plano 2 ordenados por rango residual
    v.clear();
    std::vector<std::pair<double, TVector3>> h;
    for(const AnaHitPD& x : CaloHits(q))if(x.ResidualRange >= 0 && x.Position_NoSCE.X() > -900 && x.Position_NoSCE.Mag2() > 0)h.push_back({x.ResidualRange, x.Position});
    std::sort(h.begin(), h.end(), [](const std::pair<double, TVector3>& a, const std::pair<double, TVector3>& b){ return a.first > b.first; });
    for(auto& x : h)v.push_back(x.second);
    return v;
  }
  // Mayor cambio de dirección a lo largo de una traza (puntos de su trayectoria): en cada punto, ángulo entre la cuerda de
  // los kKinkSeg cm anteriores y la de los kKinkSeg cm siguientes; rr: distancia (a lo largo de la traza) del punto al
  // extremo más cercano a stop. -1 si no hay puntos suficientes
  const double kKinkSeg = 3.;
  inline void KinkOnTrack(const std::vector<TVector3>& pts, const TVector3& stop, double& angMax, double& rr){
    angMax = -1; rr = -1;
    if(pts.size() < 3)return;
    std::vector<double> s(pts.size(), 0);
    for(size_t i = 1; i < pts.size(); i++)s[i] = s[i - 1] + (pts[i] - pts[i - 1]).Mag();
    const bool stopAtEnd = (pts.back() - stop).Mag() < (pts.front() - stop).Mag();
    for(size_t i = 1; i + 1 < pts.size(); i++){
      size_t j = i, k = i;
      while(j > 0 && s[i] - s[j] < kKinkSeg)j--;
      while(k + 1 < pts.size() && s[k] - s[i] < kKinkSeg)k++;
      if(s[i] - s[j] < 0.5*kKinkSeg || s[k] - s[i] < 0.5*kKinkSeg)continue;
      const TVector3 a = pts[i] - pts[j], b = pts[k] - pts[i];
      if(a.Mag() <= 0 || b.Mag() <= 0)continue;
      const double ang = a.Angle(b)*180./M_PI;
      if(ang > angMax){ angMax = ang; rr = stopAtEnd ? s.back() - s[i] : s[i]; }
    }
  }
  inline void ForcedMother(const TVector3& x, const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts,
                           const AnaTrueParticleB* selfTrue, KMother& closest, KMother& bestK, Int_t& n, Float_t& parentDist){
    closest = KMother(); bestK = KMother(); n = 0; parentDist = -1;
    double dBest = 1e9, kBest = 1e9;
    for(const AnaParticlePD* q : parts){
      if(q == self)continue;
      const bool isTrk = q->Type == AnaParticlePD::kTrack;
      const AnaForcedTrackPD* ft = (!isTrk && !q->ForcedTrack.empty()) ? &q->ForcedTrack[0] : nullptr;
      const Float_t* qa = isTrk ? q->PositionStart : (ft ? ft->PositionStart : q->PositionStart);
      const Float_t* qb = isTrk ? q->PositionEnd : (ft ? ft->PositionEnd : q->PositionEnd);
      if(!Valid(qa) || !Valid(qb))continue;
      const double da = (V(qa) - x).Mag(), db = (V(qb) - x).Mag(), d = std::min(da, db);
      if(q->UniqueID == self->ParentID)parentDist = d;
      if(d > kFMMax || (!isTrk && !ft))continue;
      n++;
      KMother f;
      const bool stopAtB = db <= da;   // la parada de la K es el extremo cercano al inicio del mu
      f.dist = d; f.length = isTrk ? q->Length : ft->Length; f.isTrack = isTrk; f.isParent = q->UniqueID == self->ParentID;
      f.chi2K = Chi2Trimmed(q, 321, stopAtB, 0); f.chi2P = Chi2Trimmed(q, 2212, stopAtB, 0); f.chi2Mu = Chi2Trimmed(q, 13, stopAtB, 0);
      double dA, dB; int nA, nB; EndsdEdx(q, dA, dB, nA, nB); f.dEdx = stopAtB ? dB : dA;
      f.nHits = CaloHits(q).size();
      { const TVector3 stopP = stopAtB ? V(qb) : V(qa), farP = stopAtB ? V(qa) : V(qb);
        f.farX = farP.X(); f.farY = farP.Y(); f.farZ = farP.Z();
        double am, ar; KinkOnTrack(TrackPoints(q), stopP, am, ar); f.angMax = am; f.angMaxRR = ar;
        // trozo anterior: lo más cercano al otro extremo de la madre
        double best = kFMMax; const AnaParticlePD* rb = nullptr; TVector3 rFar;
        for(const AnaParticlePD* r : parts){
          if(r == q || r == self)continue;
          const bool rTrk = r->Type == AnaParticlePD::kTrack;
          const AnaForcedTrackPD* rf = (!rTrk && !r->ForcedTrack.empty()) ? &r->ForcedTrack[0] : nullptr;
          if(!rTrk && !rf)continue;
          const Float_t* ra = rTrk ? r->PositionStart : rf->PositionStart; const Float_t* rbp = rTrk ? r->PositionEnd : rf->PositionEnd;
          if(!Valid(ra) || !Valid(rbp))continue;
          const double d0 = (V(ra) - farP).Mag(), d1 = (V(rbp) - farP).Mag();
          if(std::min(d0, d1) < best){ best = std::min(d0, d1); rb = r; rFar = d0 < d1 ? V(rbp) : V(ra); }
        }
        f.part = q;
        if(rb){
          f.prevDist = best; f.prevLength = rb->Type == AnaParticlePD::kTrack ? rb->Length : rb->ForcedTrack[0].Length;
          f.prevPart = rb;   // chi2 y dE/dx del trozo anterior: después, solo para las dos que se guardan
          const TVector3 din = farP - rFar, dout = stopP - farP;
          if(din.Mag() > 0 && dout.Mag() > 0)f.prevAngle = din.Angle(dout)*180./M_PI;
          const AnaTrueParticleB* rt = static_cast<const AnaTrueParticleB*>(rb->TrueObject);
          const AnaTrueParticleB* qt0 = static_cast<const AnaTrueParticleB*>(q->TrueObject);
          f.prevTrueSame = (rt && qt0) ? (rt->ID == qt0->ID) : -1;
          f.prevTruePDG = rt ? rt->PDG : 0;
          f.prevTrueIsMother = (rt && qt0) ? (rt->ID == qt0->ParentID && rt->PDG == qt0->PDG) : -1;
        } }
      const AnaTrueParticleB* qt = static_cast<const AnaTrueParticleB*>(q->TrueObject);
      f.tPDG = qt ? qt->PDG : 0; f.tTrueK = (!qt || !selfTrue) ? -1 : (qt->ID == selfTrue->ParentID ? 1 : 0);
      if(d < dBest){ dBest = d; closest = f; }
      if(f.chi2K >= 0 && f.chi2K < kBest){ kBest = f.chi2K; bestK = f; }
    }
  }

  // Extras de la forced mother (30-nov, medida C): chi2 de K y dE/dx del trozo anterior en la unión y actividad en el
  // extremo lejano. Aparte de ForcedMother para calcularlos solo en los candidatos del rango del ajuste (cuestan).
  // Hits del plano 2 a < kRadii de h0 (misma TPC, distancia 2D hilo-tiempo), sin ningún hit de las partículas excluidas
  struct JnAct { int n[3] = {0, 0, 0}, nEM10 = 0; double charge[3] = {0, 0, 0}; };
  inline JnAct JunctionActivity(const AnaHitPD* h0, const std::vector<const AnaParticlePD*>& excl, const std::vector<AnaParticlePD*>& parts,
                                const std::vector<AnaHitPD>* unassoc){
    JnAct a;
    std::set<Int_t> ex;
    for(const AnaParticlePD* q : excl)if(q){ for(const AnaHitPD& h : q->Hits[2])ex.insert(h.UniqueID); for(const AnaHitPD& h : q->HitsNoCalo[2])ex.insert(h.UniqueID);
                                             for(const AnaHitPD& h : CaloHits(q))ex.insert(h.UniqueID); }
    std::set<Int_t> seen;
    auto add = [&](const AnaHitPD& h){
      if(h.WireID.Plane != 2 || h.WireID.TPC != h0->WireID.TPC || ex.count(h.UniqueID) || !seen.insert(h.UniqueID).second)return;
      const double dw = (h.WireID.Wire - h0->WireID.Wire)*kWirePitch, dt = (h.PeakTime - h0->PeakTime)*kTickCm;
      if(std::abs(dw) >= kRadii[2] || std::abs(dt) >= kRadii[2])return;
      const double d = std::hypot(dw, dt);
      for(int r = 0; r < 3; r++)if(d < kRadii[r]){ a.n[r]++; a.charge[r] += h.Integral; }
      if(d < kRadii[1] && h.CNN[1] > 0.5)a.nEM10++;
    };
    for(const AnaParticlePD* q : parts){ for(const AnaHitPD& h : q->Hits[2])add(h); for(const AnaHitPD& h : q->HitsNoCalo[2])add(h); }
    if(unassoc)for(const AnaHitPD& h : *unassoc)add(h);
    return a;
  }
  // Extremos (track o traza forzada) de una partícula; false si no los tiene
  inline bool Ends(const AnaParticlePD* q, TVector3& a, TVector3& b){
    const bool trk = q->Type == AnaParticlePD::kTrack;
    const AnaForcedTrackPD* f = (!trk && !q->ForcedTrack.empty()) ? &q->ForcedTrack[0] : nullptr;
    const Float_t* pa = trk ? q->PositionStart : (f ? f->PositionStart : q->PositionStart);
    const Float_t* pb = trk ? q->PositionEnd : (f ? f->PositionEnd : q->PositionEnd);
    if(!Valid(pa) || !Valid(pb))return false;
    a = V(pa); b = V(pb); return true;
  }

  inline void ForcedMotherExtras(const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts, KMother& closest, KMother& bestK,
                                 const std::vector<AnaHitPD>* unassoc = nullptr){
    for(KMother* m : {&closest, &bestK}){
      if(!m->part || m->farX < -900)continue;
      const TVector3 farP(m->farX, m->farY, m->farZ);
      // 1-dic: variables de la unión que no dependen del haz
      { TVector3 ka, kb; const bool farAtB = Ends(m->part, ka, kb) && (kb - farP).Mag() < (ka - farP).Mag();
        double dA, dB; int nA, nB; EndsdEdx(m->part, dA, dB, nA, nB); m->fardEdx = farAtB ? dB : dA;
        if(const AnaHitPD* h0 = EndHit(m->part, farAtB)){
          const JnAct ja = JunctionActivity(h0, {m->part, m->prevPart, self}, parts, unassoc);
          for(int r = 0; r < 3; r++){ m->jnHits[r] = ja.n[r]; m->jnCharge[r] = ja.charge[r]; }
          m->jnEM10 = ja.nEM10; } }
      if(const AnaParticlePD* rb = m->prevPart){
        m->prevTrMean = TruncMean(rb, false); m->prevCnnEM = rb->CNNscore[1]; m->prevIsTrack = rb->Type == AnaParticlePD::kTrack;
        TVector3 ra, rbp; if(Ends(rb, ra, rbp))m->prevFarFaces = DistToFaces((rbp - farP).Mag() <= (ra - farP).Mag() ? ra : rbp);
      }
      m->farNHIP5 = m->farNShw10 = 0;
      double onBody = 1e9;
      for(const AnaParticlePD* r : parts){
        if(r == m->part || r == self)continue;
        TVector3 ra, rbp;
        if(Ends(r, ra, rbp)){
          const double dd = std::min((ra - farP).Mag(), (rbp - farP).Mag());
          if(dd < 5 && TruncMean(r, false) > 3.5)m->farNHIP5++;
          if(dd < 10 && r->Type != AnaParticlePD::kTrack)m->farNShw10++;
        }
        if(r->Type != AnaParticlePD::kTrack || r->TrjPoints.size() < 3)continue;
        { TVector3 ra2, rb2; if(Ends(r, ra2, rb2) && DistToSegment(farP, ra2, rb2) > 50)continue; }   // lejos: no se recorre
        const std::vector<TVector3> pts = TrackPoints(r);
        if(pts.size() < 3)continue;
        for(const TVector3& x : pts){
          if((x - pts.front()).Mag() < 5 || (x - pts.back()).Mag() < 5)continue;
          onBody = std::min(onBody, (x - farP).Mag());
        }
      }
      m->farOnBody = onBody < 10 ? onBody : -1;
      if(const AnaParticlePD* rb = m->prevPart){
        const bool rTrk = rb->Type == AnaParticlePD::kTrack;
        const Float_t* ra = rTrk ? rb->PositionStart : rb->ForcedTrack[0].PositionStart;
        const Float_t* rbp = rTrk ? rb->PositionEnd : rb->ForcedTrack[0].PositionEnd;
        const bool joinAtB = (V(rbp) - farP).Mag() <= (V(ra) - farP).Mag();   // extremo del trozo anterior en la unión
        m->prevChi2K = Chi2Trimmed(rb, 321, joinAtB, 0);
        double dA, dB; int nA, nB; EndsdEdx(rb, dA, dB, nA, nB); m->prevdEdx = joinAtB ? dB : dA;
      }
      // 2-dic: multiplicidad con objetos completos y traza entrante
      { m->farN5c = m->farN10c = m->farNShw10c = m->farNTrk5c = 0;
        TVector3 ka, kb, kDir; const bool okK = Ends(m->part, ka, kb);
        if(okK){ const bool farAtB = (kb - farP).Mag() < (ka - farP).Mag(); kDir = (farAtB ? ka - kb : kb - ka).Unit(); }   // de la unión hacia la parada
        double bestL = -1;
        for(const AnaParticlePD* r : parts){
          if(r == m->part || r == self)continue;
          const bool complete = !r->Hits[2].empty() || !r->TrjPoints.empty() || !CaloHits(r).empty();
          if(!complete)continue;
          TVector3 ra, rbp; if(!Ends(r, ra, rbp))continue;
          const bool nearA = (ra - farP).Mag() <= (rbp - farP).Mag();
          const double dd = std::min((ra - farP).Mag(), (rbp - farP).Mag());
          if(dd < 5)m->farN5c++;
          if(dd < 10){ m->farN10c++; if(r->Type == AnaParticlePD::kShower)m->farNShw10c++; }
          const bool trk = r->Type == AnaParticlePD::kTrack || !r->ForcedTrack.empty();
          if(dd >= 5 || !trk)continue;
          m->farNTrk5c++;
          const double L = (rbp - ra).Mag();
          if(L <= bestL)continue;
          bestL = L; m->inLength = L; m->inTrMean = TruncMean(r, false);
          const TVector3 other = nearA ? rbp : ra, near = nearA ? ra : rbp;
          m->inFaces = DistToFaces(other);
          if(okK && L > 0){ const TVector3 rDir = (near - other).Unit();   // sentido de llegada a la unión
            m->inAngle = std::acos(std::max(-1., std::min(1., rDir.Dot(kDir))))*180/M_PI; }
        } }
      m->farN5 = m->farN10 = m->farHits10 = 0;
      for(const AnaParticlePD* r : parts){
        if(r == m->part || r == self)continue;
        const bool rTrk = r->Type == AnaParticlePD::kTrack;
        const AnaForcedTrackPD* rf = (!rTrk && !r->ForcedTrack.empty()) ? &r->ForcedTrack[0] : nullptr;
        const Float_t* ra = rTrk ? r->PositionStart : (rf ? rf->PositionStart : r->PositionStart);
        const Float_t* rbp = rTrk ? r->PositionEnd : (rf ? rf->PositionEnd : r->PositionEnd);
        if(!Valid(ra) || !Valid(rbp))continue;
        const double dd = std::min((V(ra) - farP).Mag(), (V(rbp) - farP).Mag());
        if(dd < 5)m->farN5++;
        if(dd < 10){ m->farN10++; m->farHits10 += CaloHits(r).size(); }
      }
    }
  }

  // ---- Ángulos locales con los hits crudos (30-nov-2026, medida C: ajuste de las desviaciones con la dispersión múltiple
  // modelada) ----
  // Hits de calorimetría del plano de colección (CaloHits: también los de las trazas forzadas), posición 2D cruda: u = hilo x
  // kSegPitch, v = PeakTime x kSegTick (el signo de la deriva no importa para los ángulos). Segmentos de kSegLen cm en rango
  // residual dentro de un mismo TPC, recta por componentes principales (>= 3 hits), ángulo entre segmentos consecutivos.
  // Se guarda el número de pares, cuántos pasan de 5 y 10 grados, el mayor y su rango residual, y la mediana de |ángulo|.
  // Como segment_angles_minitrees.C (resolución 0,7 grados de mediana en 1.000 ficheros de v1_00). kSegTick supone
  // 1,6 mm/us de deriva: en datos habrá que poner la velocidad medida.
  const double kSegLen = 3., kSegPitch = 0.4794, kSegTick = 0.0800;
  struct HitSeg { Int_t n = -1, n5 = -1, n10 = -1; Float_t max = -1, maxRR = -1, med = -1; };
  inline HitSeg HitSegments(const AnaParticlePD* p){
    HitSeg r;
    if(!p)return r;
    struct H { double u, v, rr; int tpc; };
    std::vector<H> h;
    for(const AnaHitPD& x : CaloHits(p))if(x.ResidualRange >= 0)h.push_back({x.WireID.Wire*kSegPitch, x.PeakTime*kSegTick, x.ResidualRange, x.WireID.TPC});
    if(h.size() < 6)return r;
    std::sort(h.begin(), h.end(), [](const H& a, const H& b){ return a.rr > b.rr; });
    const int ns = int(h.front().rr/kSegLen);
    if(ns < 2)return r;
    std::vector<std::vector<const H*>> seg(ns);
    for(const H& x : h){ const int k = int(x.rr/kSegLen); if(k < ns)seg[k].push_back(&x); }
    auto fit = [](const std::vector<const H*>& v, double& dx, double& dy, int& tpc){
      if(v.size() < 3)return false;
      tpc = v.front()->tpc; for(const H* x : v)if(x->tpc != tpc)return false;
      double mu = 0, mv = 0; for(const H* x : v){ mu += x->u; mv += x->v; } mu /= v.size(); mv /= v.size();
      double suu = 0, svv = 0, suv = 0;
      for(const H* x : v){ suu += (x->u - mu)*(x->u - mu); svv += (x->v - mv)*(x->v - mv); suv += (x->u - mu)*(x->v - mv); }
      const double th = 0.5*std::atan2(2*suv, suu - svv);
      dx = std::cos(th); dy = std::sin(th);
      if((v.back()->u - v.front()->u)*dx + (v.back()->v - v.front()->v)*dy < 0){ dx = -dx; dy = -dy; }   // del inicio a la parada
      return true;
    };
    std::vector<float> a;
    r.n = r.n5 = r.n10 = 0;
    for(int k = ns - 1; k >= 1; k--){
      double ax, ay, bx, by; int ta, tb;
      if(!fit(seg[k], ax, ay, ta) || !fit(seg[k - 1], bx, by, tb) || ta != tb)continue;
      const double ang = std::fabs(std::atan2(ax*by - ay*bx, ax*bx + ay*by))*180./M_PI;
      a.push_back(ang); r.n++; if(ang > 5)r.n5++; if(ang > 10)r.n10++;
      if(ang > r.max){ r.max = ang; r.maxRR = k*kSegLen; }
    }
    if(!a.empty()){ std::sort(a.begin(), a.end()); r.med = a[a.size()/2]; }
    return r;
  }

  // ---- Dispersiones true de una K (27-nov-2026, medida C) ----
  // Con la trayectoria true (el módulo la guarda para las K+-, TrueTrajPDGs): ángulo entre los momentos de puntos
  // consecutivos (una elástica de Geant4 no crea partícula: es un cambio brusco de dirección). Mayor ángulo, energía
  // cinética de la K justo antes (MeV), cuántos pasos con ángulo > 10, 20 y 30 grados, energía cinética inicial (MeV) y
  // número de puntos. Todo a -1 sin trayectoria.
  struct TrueScat { Float_t angMax = -1, keAtMax = -1, ke0 = -1; Int_t n10 = -1, n20 = -1, n30 = -1, nPts = 0; };
  inline TrueScat TrueScatter(const AnaTrueParticleB* tb){
    TrueScat r;
    const AnaTrueParticlePD* t = static_cast<const AnaTrueParticlePD*>(tb);
    if(!t || t->TrjPoints.size() < 2)return r;
    const double m = pdAnaUtils::kKaonMass;   // MeV
    auto ke = [m](const Float_t* p){ const double pp = 1000.*std::sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]); return std::sqrt(pp*pp + m*m) - m; };
    r.nPts = t->TrjPoints.size(); r.n10 = r.n20 = r.n30 = 0; r.ke0 = ke(t->TrjPoints[0].Momentum);
    for(size_t i = 0; i + 1 < t->TrjPoints.size(); i++){
      const TVector3 a(t->TrjPoints[i].Momentum[0], t->TrjPoints[i].Momentum[1], t->TrjPoints[i].Momentum[2]);
      const TVector3 b(t->TrjPoints[i + 1].Momentum[0], t->TrjPoints[i + 1].Momentum[1], t->TrjPoints[i + 1].Momentum[2]);
      if(a.Mag() <= 0 || b.Mag() <= 0)continue;
      const double ang = a.Angle(b)*180./M_PI;
      if(ang > 10)r.n10++; if(ang > 20)r.n20++; if(ang > 30)r.n30++;
      if(ang > r.angMax){ r.angMax = ang; r.keAtMax = ke(t->TrjPoints[i].Momentum); }
    }
    return r;
  }

  // ---- Cadena true de la K (27-nov-2026, medida C: dispersión con un K+ en el estado final, decisión del usuario) ----
  // Desde la K que para hacia atrás por los pasos K+ -> K+ (la madre es K+: kaon+Inelastic con un K+ en el estado final,
  // quasi-elástico). Por cada trozo: su longitud (inicio-final) y sus dispersiones elásticas (TrueScatter, trayectoria); por
  // cada paso: el ángulo entre la dirección final de la madre y la inicial de la hija, y la energía cinética de la madre al
  // final. Cuenta las dispersiones > 20 y > 30 grados (elásticas y quasi-elásticas, todas y con la K por debajo de 400 MeV),
  // la mayor y su energía, la longitud total y la energía cinética inicial del primer trozo. -1 sin K.
  // Verdad por proceso (30-nov, definición nueva de C, decisión del usuario: dispersión hadrónica con un K+ en el estado
  // final por encima de un umbral bajo, no 20 grados): los puntos de la trayectoria llevan el proceso de Geant4 que cerró
  // el paso (el codo de una hadElastic en el punto i está entre los momentos i-1 e i; comprobado en los minitrees). Por
  // la cadena: elásticas hadrónicas (hadElastic) en total y por encima de 5 y 10 grados, la mayor y la energía cinética de
  // la K antes de ella; quasi-elásticos por encima de 5 y 10 grados; dispersiones de Coulomb simples (CoulombScat,
  // electromagnéticas: fondo conocido) por encima de 5 grados. Las elásticas de K+ en argón de Geant4 son de pocos grados
  // (0,5-9 en la muestra local): el ángulo entre puntos (nEl20) casi no las ve.
  struct TrueKChainInfo { Int_t nPieces = -1, nEl20 = -1, nEl30 = -1, nQE20 = -1, nQE30 = -1, nEl20Low = -1, nQE20Low = -1, maxIsQE = -1;
                          Float_t length = -1, angMax = -1, keAtMax = -1, ke0 = -1;
                          Int_t nHE = -1, nHE5 = -1, nHE10 = -1, nQE5 = -1, nQE10 = -1, nCS5 = -1; Float_t heAngMax = -1, heKEAtMax = -1;
                          // cada elástica (hadElastic) y cada paso quasi-elástico de la cadena, desde la parada hacia atrás
                          // (hasta kNScat; -1 si no hay): ángulo (grados) y energía cinética de la K antes (MeV), para el
                          // thin slice de C
                          static const int kNScat = 5;
                          Float_t heAng[kNScat] = {-1, -1, -1, -1, -1}, heKE[kNScat] = {-1, -1, -1, -1, -1};
                          Float_t qeAng[kNScat] = {-1, -1, -1, -1, -1}, qeKE[kNScat] = {-1, -1, -1, -1, -1};
                          // transporte (1-dic): ingredientes de los pesos de las variaciones de las secciones eficaces de K+ en
                          // Ar (KaonXS), dentro del volumen activo: elásticas (hadElastic) e inelásticas (pasos K+ -> K+) que
                          // ocurren, y n_Ar int sigma dx de cada una a lo largo de la cadena; trOK = 0 si algún trozo no tiene
                          // trayectoria (se toma la recta entre sus extremos)
                          Int_t trNEl = -1, trNInel = -1, trOK = -1; Float_t trIEl = -1, trIInel = -1;
                          // longitud de la cadena en el volumen activo por intervalo de energía cinética de la K (kTBins, MeV):
                          // denominador por intervalos (thin slice) de la medida C; -1 sin tabla
                          static const int kNT = 8;
                          Float_t lenT[kNT] = {-1, -1, -1, -1, -1, -1, -1, -1}; };
  const double kTBins[TrueKChainInfo::kNT + 1] = {0, 50, 100, 200, 300, 400, 600, 1000, 1e6};   // MeV

  // ---- Secciones eficaces de K+ en Ar para el transporte (1-dic-2026) ----
  // Tabla de pdSystematics/data/kaonArXS.txt (T en MeV, sigma elástica e inelástica en mb; tools/g4models/kxsec de la nota
  // técnica), interpolada en log T. El peso de una cadena para escalar la sección eficaz elástica por s_el y la inelástica
  // por s_in es s_el^trNEl s_in^trNInel exp(-(s_el - 1) trIEl - (s_in - 1) trIInel): se calcula en las macros.
  const double kNAr = 1.396*6.02214e23/39.95;   // cm^-3
  struct KXSTable { std::vector<double> lt, el, in; };
  inline const KXSTable& KaonXSTable(){
    static const KXSTable tab = []{
      KXSTable t;
      std::ifstream f(pd::DataDir("pdSystematics") + "/kaonArXS.txt");
      std::string line;
      while(std::getline(f, line)){
        if(line.empty() || line[0] == '#')continue;
        std::istringstream is(line); double T, se, si;
        if(is >> T >> se >> si && T > 0){ t.lt.push_back(std::log(T)); t.el.push_back(se); t.in.push_back(si); }
      }
      if(t.lt.size() < 2)std::cerr << "muCandUtils::KaonXSTable(): no se puede leer kaonArXS.txt; pesos de transporte sin calcular" << std::endl;
      return t;
    }();
    return tab;
  }
  // sigma elástica e inelástica (mb) a energía cinética T (MeV); fuera de la tabla, el extremo
  inline bool KaonXS(double T, double& el, double& in){
    const KXSTable& t = KaonXSTable();
    if(t.lt.size() < 2)return false;
    const double x = std::log(std::max(T, 1e-3));
    if(x <= t.lt.front()){ el = t.el.front(); in = t.in.front(); return true; }
    if(x >= t.lt.back()){ el = t.el.back(); in = t.in.back(); return true; }
    const size_t j = std::upper_bound(t.lt.begin(), t.lt.end(), x) - t.lt.begin();
    const double f = (x - t.lt[j - 1])/(t.lt[j] - t.lt[j - 1]);
    el = t.el[j - 1] + f*(t.el[j] - t.el[j - 1]); in = t.in[j - 1] + f*(t.in[j] - t.in[j - 1]);
    return true;
  }
  inline bool InActive(const TVector3& p){ return DistToFaces(p) > 0; }
  inline TrueKChainInfo TrueKChain(const AnaTrueParticleB* k, const std::map<int, AnaTrueParticleB*>& byID){
    TrueKChainInfo c;
    if(!k || k->PDG != 321)return c;
    const double m = pdAnaUtils::kKaonMass;   // MeV
    auto ke = [m](double pGeV){ const double p = 1000.*pGeV; return std::sqrt(p*p + m*m) - m; };
    c.nPieces = 0; c.nEl20 = c.nEl30 = c.nQE20 = c.nQE30 = c.nEl20Low = c.nQE20Low = 0; c.length = 0; c.maxIsQE = 0;
    c.nHE = c.nHE5 = c.nHE10 = c.nQE5 = c.nQE10 = c.nCS5 = 0;
    const bool xs = KaonXSTable().lt.size() >= 2;
    if(xs){ c.trNEl = c.trNInel = 0; c.trIEl = c.trIInel = 0; c.trOK = 1; for(int b = 0; b < TrueKChainInfo::kNT; b++)c.lenT[b] = 0; }
    // transporte: n_Ar sigma(T) dx de un tramo recto entre a y b, con T en su punto medio, si ese punto está en el volumen activo
    auto addPath = [&](const TVector3& a, const TVector3& b, double T){
      if(!xs || !InActive(0.5*(a + b)))return;
      double se, si; if(!KaonXS(T, se, si))return;
      const double dx = (b - a).Mag();
      c.trIEl += kNAr*se*1e-27*dx; c.trIInel += kNAr*si*1e-27*dx;
      int bt = 0; while(bt < TrueKChainInfo::kNT - 1 && T >= kTBins[bt + 1])bt++;
      c.lenT[bt] += dx;
    };
    const AnaTrueParticleB* piece = k;
    for(int depth = 0; depth < 50 && piece; depth++){
      c.nPieces++;
      c.length += (V(piece->PositionEnd) - V(piece->Position)).Mag();
      c.ke0 = ke(piece->Momentum);
      // elásticas del trozo: pasos de la trayectoria
      const AnaTrueParticlePD* tp = static_cast<const AnaTrueParticlePD*>(piece);
      // transporte del trozo: tramos entre puntos de la trayectoria (o la recta entre los extremos si no la hay)
      if(xs){
        if(tp->TrjPoints.size() >= 2){
          for(size_t i = 0; i + 1 < tp->TrjPoints.size(); i++){
            const auto& pa = tp->TrjPoints[i]; const auto& pb = tp->TrjPoints[i + 1];
            const double ma = std::sqrt(pa.Momentum[0]*pa.Momentum[0] + pa.Momentum[1]*pa.Momentum[1] + pa.Momentum[2]*pa.Momentum[2]);
            const double mb = std::sqrt(pb.Momentum[0]*pb.Momentum[0] + pb.Momentum[1]*pb.Momentum[1] + pb.Momentum[2]*pb.Momentum[2]);
            addPath(V(pa.Position), V(pb.Position), ke(0.5*(ma + mb)));
            if(pb.Process == AnaTrueParticleB::hadElastic && InActive(V(pb.Position)))c.trNEl++;
          }
        }
        else {
          c.trOK = 0;
          addPath(V(piece->Position), V(piece->PositionEnd), ke(0.5*(piece->Momentum + piece->MomentumEnd)));
        }
      }
      for(size_t i = 0; i + 1 < tp->TrjPoints.size(); i++){
        const TVector3 a(tp->TrjPoints[i].Momentum[0], tp->TrjPoints[i].Momentum[1], tp->TrjPoints[i].Momentum[2]);
        const TVector3 b(tp->TrjPoints[i + 1].Momentum[0], tp->TrjPoints[i + 1].Momentum[1], tp->TrjPoints[i + 1].Momentum[2]);
        if(a.Mag() <= 0 || b.Mag() <= 0)continue;
        const double ang = a.Angle(b)*180./M_PI, t = ke(a.Mag());
        if(ang > 20){ c.nEl20++; if(t < 400)c.nEl20Low++; } if(ang > 30)c.nEl30++;
        if(ang > c.angMax){ c.angMax = ang; c.keAtMax = t; c.maxIsQE = 0; }
        // por proceso: el codo del punto i + 1 (cerrado por ese proceso) está entre los momentos i e i + 1
        const int pr = tp->TrjPoints[i + 1].Process;
        if(pr == AnaTrueParticleB::hadElastic){
          if(c.nHE < TrueKChainInfo::kNScat){ c.heAng[c.nHE] = ang; c.heKE[c.nHE] = t; }
          c.nHE++; if(ang > 5)c.nHE5++; if(ang > 10)c.nHE10++;
          if(ang > c.heAngMax){ c.heAngMax = ang; c.heKEAtMax = t; }
        }
        else if(pr == AnaTrueParticleB::CoulombScat && ang > 5)c.nCS5++;
      }
      // paso quasi-elástico al inicio del trozo
      auto im = byID.find(piece->ParentID);
      const AnaTrueParticleB* mo = (im != byID.end() && im->second->PDG == 321) ? im->second : nullptr;
      if(!mo)break;
      if(xs && InActive(V(piece->Position)))c.trNInel++;   // el paso K+ -> K+ es una interacción inelástica de la madre
      const TVector3 de(mo->DirectionEnd[0], mo->DirectionEnd[1], mo->DirectionEnd[2]), ds(piece->Direction[0], piece->Direction[1], piece->Direction[2]);
      if(de.Mag() > 0 && ds.Mag() > 0){
        const double ang = de.Angle(ds)*180./M_PI, t = ke(mo->MomentumEnd);
        if(ang > 20){ c.nQE20++; if(t < 400)c.nQE20Low++; } if(ang > 30)c.nQE30++;
        { const int iq = c.nPieces - 1;   // paso al inicio del trozo nPieces (0: el de la K que para)
          if(iq < TrueKChainInfo::kNScat){ c.qeAng[iq] = ang; c.qeKE[iq] = t; } }
        if(ang > 5)c.nQE5++; if(ang > 10)c.nQE10++;
        if(ang > c.angMax){ c.angMax = ang; c.keAtMax = t; c.maxIsQE = 1; }
      }
      piece = mo;
    }
    return c;
  }

  // ---- Interacción del haz a lo largo de su traza (27-nov-2026, medida A) ----
  // Como skim_survivor_reco.C (25-nov): hits de calorimetría del primario (plano 2, GooddEdx, posición con SCE), s = RRMax -
  // RR (distancia desde el inicio). En cada hit, codo = ángulo entre las direcciones principales de los hits en [s - kBIL, s]
  // y [s, s + kBIL] (al menos kBIMinHits a cada lado), y pico = mayor dE/dx a < kBIWin cm. Se guardan el codo máximo (y
  // su s y z), el pico máximo (y su s) y el primer punto con codo > kBIKink y pico > kBIdEdx (la interacción "encontrada").
  const double kBIL = 10., kBIWin = 2., kBIKink = 1., kBIdEdx = 15.; const int kBIMinHits = 5;
  struct BeamInt { Float_t kinkMax = -1, kinkMaxS = -1, kinkMaxZ = -999, peakMax = -1, peakMaxS = -1, intS = -1, intZ = -999, intKink = -1, intdEdx = -1; Int_t nHits = 0; };
  inline bool PrincipalDir(const std::vector<TVector3>& x, size_t i0, size_t i1, TVector3& d){
    if(i1 <= i0 || int(i1 - i0) < kBIMinHits)return false;
    TVector3 c(0, 0, 0); for(size_t i = i0; i < i1; i++)c += x[i]; c *= 1./(i1 - i0);
    double m[3][3] = {{0}};
    for(size_t i = i0; i < i1; i++){ const TVector3 v = x[i] - c; for(int a = 0; a < 3; a++)for(int b = 0; b < 3; b++)m[a][b] += v[a]*v[b]; }
    TVector3 v(1, 1, 1);
    for(int it = 0; it < 30; it++){
      TVector3 w(m[0][0]*v[0] + m[0][1]*v[1] + m[0][2]*v[2], m[1][0]*v[0] + m[1][1]*v[1] + m[1][2]*v[2], m[2][0]*v[0] + m[2][1]*v[1] + m[2][2]*v[2]);
      if(w.Mag() <= 0)return false; v = w.Unit();
    }
    d = v; return true;
  }
  inline BeamInt BeamInteraction(const AnaParticlePD* prim){
    BeamInt r;
    if(!prim)return r;
    const double L = RRMax(prim);
    struct H { double s, dEdx; TVector3 x; };
    std::vector<H> h;
    for(const AnaHitPD& x : CaloHits(prim)){
      if(!GooddEdx(x) || x.Position_NoSCE.X() < -900 || x.Position_NoSCE.Mag2() == 0)continue;
      h.push_back({L - x.ResidualRange, x.dEdx, x.Position});
    }
    std::sort(h.begin(), h.end(), [](const H& a, const H& b){ return a.s < b.s; });
    r.nHits = h.size();
    if(h.size() < size_t(2*kBIMinHits))return r;
    std::vector<TVector3> xs; std::vector<double> ss; for(auto& x : h){ xs.push_back(x.x); ss.push_back(x.s); }
    for(size_t i = 0; i < h.size(); i++){
      const double s0 = h[i].s;
      const size_t a = std::lower_bound(ss.begin(), ss.end(), s0 - kBIL) - ss.begin();
      const size_t b = std::upper_bound(ss.begin(), ss.end(), s0 + kBIL) - ss.begin();
      const size_t w0 = std::lower_bound(ss.begin(), ss.end(), s0 - kBIWin) - ss.begin();
      const size_t w1 = std::upper_bound(ss.begin(), ss.end(), s0 + kBIWin) - ss.begin();
      double pk = -1; for(size_t k = w0; k < w1; k++)pk = std::max(pk, h[k].dEdx);
      if(pk > r.peakMax){ r.peakMax = pk; r.peakMaxS = s0; }
      TVector3 d1, d2;
      if(!PrincipalDir(xs, a, i + 1, d1) || !PrincipalDir(xs, i, b, d2))continue;
      const double kink = std::acos(std::min(1., std::abs(d1.Dot(d2))))*180./M_PI;
      if(kink > r.kinkMax){ r.kinkMax = kink; r.kinkMaxS = s0; r.kinkMaxZ = h[i].x.Z(); }
      if(r.intS < 0 && kink > kBIKink && pk > kBIdEdx){ r.intS = s0; r.intZ = h[i].x.Z(); r.intKink = kink; r.intdEdx = pk; }
    }
    return r;
  }

  // ---- Conexión con el vértice primario (23-nov) ----
  // Si la K sale del vértice del haz V y se para en el inicio S del mu, entre V y S hay una traza (casi recta) que
  // acaba con su pico de Bragg en S. Nube de puntos 3D del evento: hits de calorimetría del plano 2
  // (Position, corregida por SCE como los extremos de las trazas desde el 4-dic) y space points de los PFParticles sin
  // traza. Corredor de radio kVcRadius alrededor del segmento V -> S; se ignoran los kVcSkipV cm junto a V (ahí
  // se juntan todas las trazas del vértice).
  const double kVcRadius = 2., kVcSkipV = 3., kVcBragg = 5.;
  struct VcPoint { TVector3 x; Int_t owner; double dEdx; };
  inline std::vector<VcPoint> VcCloud(const std::vector<AnaParticlePD*>& parts){
    std::vector<VcPoint> cloud;
    for(const AnaParticlePD* q : parts){
      for(const AnaHitPD& h : q->Hits[2])
        if(h.Position_NoSCE.X() > -900 && h.Position_NoSCE.Mag2() > 0)cloud.push_back({h.Position, q->UniqueID, (h.dEdx > 0 && h.dEdx < 100) ? h.dEdx : -1.});
      for(const AnaSpacePointPD& sp : q->SpacePoints)
        if(Valid(sp.Position))cloud.push_back({V(sp.Position), q->UniqueID, -1.});
    }
    return cloud;
  }
  struct VtxConn { double dist = -1, cover = -1, maxGap = -1, bragg = -1; int owners = -1, nPts = -1; };
  inline VtxConn VertexConnection(const TVector3& vtx, const TVector3& start, Int_t self, const std::vector<VcPoint>& cloud){
    VtxConn v;
    const TVector3 d = start - vtx;
    const double L = d.Mag();
    v.dist = L;
    if(L < kVcSkipV + 2.)return v;   // demasiado cerca: sin corredor que mirar (dist sí vale)
    const TVector3 u = d.Unit();
    const int nb = int(L - kVcSkipV);   // pasos de 1 cm desde kVcSkipV hasta S
    std::vector<char> hit(nb, 0);
    std::set<Int_t> owners;
    double sb = 0; int nbg = 0; v.nPts = 0;
    for(const VcPoint& p : cloud){
      if(p.owner == self)continue;
      const TVector3 w = p.x - vtx;
      const double t = w.Dot(u);
      if(t < kVcSkipV || t > L)continue;
      if((w - t*u).Mag() > kVcRadius)continue;
      v.nPts++;
      hit[std::min(nb - 1, int(t - kVcSkipV))] = 1;
      owners.insert(p.owner);
      if(t > L - kVcBragg && p.dEdx > 0){ sb += p.dEdx; nbg++; }
    }
    int nOn = 0, gap = 0, maxGap = 0;
    for(char h : hit){ if(h){ nOn++; gap = 0; } else maxGap = std::max(maxGap, ++gap); }
    v.cover = double(nOn)/nb; v.maxGap = maxGap; v.owners = owners.size(); v.bragg = nbg ? sb/nbg : -1;
    return v;
  }

  // Conexión topológica (23-nov): la K de 1 GeV/c recorre > 1 m y se curva, así que el corredor recto V -> S falla
  // aunque Pandora la haya reconstruido. Se busca el PFParticle (no el candidato) con un extremo cerca de V y el
  // otro cerca de un extremo E del mu, minimizando |extremo - V| + |otro extremo - E|. Se hace con los dos
  // extremos del mu (las K cortas ponen su pico de Bragg en el inicio del mu y la orientación por dE/dx falla).
  struct Link { double dV = -1, dE = -1, length = -1, dEdxE = -1; int isTrack = -1; Int_t uid = -1; };
  inline Link BestLink(const TVector3& vtx, const TVector3& e, const AnaParticlePD* self, const std::vector<AnaParticlePD*>& parts){
    Link l; double best = 1e9;
    for(const AnaParticlePD* q : parts){
      if(q == self || !Valid(q->PositionStart) || !Valid(q->PositionEnd))continue;
      const TVector3 qa = V(q->PositionStart), qb = V(q->PositionEnd);
      for(int o = 0; o < 2; o++){   // o = 0: qa en V y qb en E; o = 1 al revés
        const TVector3& nv = o ? qb : qa; const TVector3& ne = o ? qa : qb;
        const double sc = (nv - vtx).Mag() + (ne - e).Mag();
        if(sc >= best)continue;
        best = sc; l.dV = (nv - vtx).Mag(); l.dE = (ne - e).Mag(); l.length = q->Length; l.isTrack = q->Type == AnaParticlePD::kTrack; l.uid = q->UniqueID;
        double dA, dB; int nA, nB; EndsdEdx(q, dA, dB, nA, nB); l.dEdxE = o ? dA : dB;   // dE/dx en el extremo que toca al mu
      }
    }
    return l;
  }

  // ---- Longitud de los candidatos tipo shower desde sus space points (23-nov) ----
  // La traza forzada de los mu que Pandora llama shower no da la longitud (forzada/true 0,25-1,6). Con los space
  // points del PFParticle (uno por hit 2D): eje principal (PCA), rehecho con los puntos a < kShCore cm del eje (el
  // Michel no lo tuerce); longitud del núcleo entre los cuantiles 2 % y 98 % a lo largo del eje; y longitud hasta el
  // pico de Bragg: perfil de carga del plano de colección en pasos de 1 cm, la parada es el extremo con más carga en
  // sus últimos 5 cm, el pico el máximo de la media de 3 cm en los últimos 15 cm, y la longitud va del otro extremo
  // al pico (sin el Michel). lin = mayor valor propio / suma (1 = recta; para separar de cascadas EM).
  const double kShCore = 3.;
  struct ShowerLen { int nSP = -1; double lin = -1, lenExt = -1, lenCore = -1, lenBragg = -1, braggRatio = -1; };
  inline bool PCAxis(const std::vector<TVector3>& pts, TVector3& c, TVector3& u, double& lin){
    if(pts.size() < 3)return false;
    c = TVector3(0, 0, 0); for(const TVector3& x : pts)c += x; c *= 1./pts.size();
    TMatrixDSym m(3);
    for(const TVector3& x : pts){ const TVector3 d = x - c; const double v[3] = {d.X(), d.Y(), d.Z()}; for(int i = 0; i < 3; i++)for(int j = 0; j < 3; j++)m(i, j) += v[i]*v[j]; }
    TMatrixDSymEigen e(m);
    const TVectorD& ev = e.GetEigenValues();   // en orden decreciente
    const TMatrixD& vec = e.GetEigenVectors();
    u = TVector3(vec(0, 0), vec(1, 0), vec(2, 0)).Unit();
    const double sum = ev(0) + ev(1) + ev(2);
    lin = sum > 0 ? ev(0)/sum : -1;
    return true;
  }
  inline double QuantileOf(std::vector<double> v, double f){ std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(f*v.size()))]; }
  inline ShowerLen ShowerLength(const AnaParticlePD* p){
    ShowerLen s;
    s.nSP = p->SpacePoints.size();
    if(s.nSP < 5)return s;
    std::map<Int_t, double> q2;   // UniqueID -> carga, plano de colección
    for(const AnaHitPD& h : p->HitsNoCalo[2])q2[h.UniqueID] = h.Integral;
    for(const AnaHitPD& h : p->Hits[2])q2[h.UniqueID] = h.Integral;
    std::vector<TVector3> pts; std::vector<double> q;
    for(const AnaSpacePointPD& sp : p->SpacePoints){
      if(!Valid(sp.Position))continue;
      pts.push_back(V(sp.Position));
      auto it = q2.find(sp.HitID); q.push_back(it == q2.end() ? -1. : it->second);
    }
    TVector3 c, u; double lin;
    if(!PCAxis(pts, c, u, lin))return s;
    s.lin = lin;
    std::vector<TVector3> core;
    for(const TVector3& x : pts){ const TVector3 d = x - c; if((d - d.Dot(u)*u).Mag() < kShCore)core.push_back(x); }
    if(core.size() >= 5){ TVector3 c2, u2; double l2; if(PCAxis(core, c2, u2, l2)){ c = c2; u = u2; } }
    std::vector<double> sAll, sCore; std::vector<std::pair<double, double>> prof;
    for(size_t i = 0; i < pts.size(); i++){
      const TVector3 d = pts[i] - c; const double t = d.Dot(u);
      sAll.push_back(t);
      if((d - t*u).Mag() < kShCore){ sCore.push_back(t); if(q[i] > 0)prof.push_back({t, q[i]}); }
    }
    if(sCore.size() < 5)return s;
    s.lenExt = QuantileOf(sAll, 0.98) - QuantileOf(sAll, 0.02);
    const double lo = QuantileOf(sCore, 0.02), hi = QuantileOf(sCore, 0.98);
    s.lenCore = hi - lo;
    if(prof.size() < 10 || s.lenCore < 6)return s;
    const int nb = int(std::ceil(s.lenCore));
    std::vector<double> qb(nb, 0.);
    for(const auto& x : prof){ const int b = int(x.first - lo); if(b >= 0 && b < nb)qb[b] += x.second; }
    auto meanBins = [&](int a, int b){ double sm = 0; int n = 0; for(int i = std::max(0, a); i < std::min(nb, b); i++){ sm += qb[i]; n++; } return n ? sm/n : 0.; };
    const bool stopHi = meanBins(nb - 5, nb) >= meanBins(0, 5);
    std::vector<double> nz; for(double x : qb)if(x > 0)nz.push_back(x);
    const double med = nz.empty() ? 0. : QuantileOf(nz, 0.5);
    int best = -1; double bq = -1;
    const int i0 = stopHi ? std::max(1, nb - 15) : 1, i1 = stopHi ? nb - 1 : std::min(nb - 1, 15);
    for(int i = i0; i < i1; i++){ const double m3 = (qb[i-1] + qb[i] + qb[i+1])/3.; if(m3 > bq){ bq = m3; best = i; } }
    if(best < 0)return s;
    const double sb = lo + best + 0.5;
    s.lenBragg = stopHi ? sb - lo : hi - sb;
    s.braggRatio = med > 0 ? bq/med : -1;
    return s;
  }

  // Hijas de Pandora del candidato
  struct Dau { int nTrk = 0, nShw = 0, hits = 0, nearStop = 0; double maxMichel = -1; };
  inline Dau Daughters(const AnaParticlePD* p, const TVector3& stop, const std::map<UInt_t, const AnaParticlePD*>& byUID){
    Dau d;
    for(UInt_t id : p->DaughtersIDs){
      auto it = byUID.find(id);
      if(it == byUID.end())continue;
      const AnaParticlePD* q = it->second;
      (q->Type == AnaParticlePD::kTrack ? d.nTrk : d.nShw)++;
      d.hits += q->Hits[2].size() + q->HitsNoCalo[2].size();
      d.maxMichel = std::max(d.maxMichel, double(q->CNNscore[2]));
      double dist = 1e9;
      if(Valid(q->PositionStart))dist = std::min(dist, (V(q->PositionStart) - stop).Mag());
      if(Valid(q->PositionEnd))dist = std::min(dist, (V(q->PositionEnd) - stop).Mag());
      if(dist < kNear)d.nearStop++;
    }
    return d;
  }

  // Signal muon (nota técnica, sec. "The signal muon"): mu+ de K+ -> mu+ nu de una K+ en reposo. En la truth: mu+
  // creado en una desintegración, no cósmico, cuya madre es una K+ que acaba en Decay con momento final cero
  // (desintegración en reposo de Geant4). El canal mu nu se identifica por el momento del mu, que en reposo es
  // 235,5 MeV/c (K -> pi0 mu nu da como mucho ~215 MeV/c): no es un corte de la definición.
  inline bool IsSignalMuon(const AnaTrueParticleB* mu, const std::map<int, AnaTrueParticleB*>& byID){
    if(!mu || mu->PDG != -13 || mu->ProcessStart != AnaTrueParticleB::Decay || static_cast<const AnaTrueParticlePD*>(mu)->Origin == 2)return false;
    auto itK = byID.find(mu->ParentID);
    if(itK == byID.end())return false;
    const AnaTrueParticleB* k = itK->second;
    if(k->PDG != 321 || k->ProcessEnd != AnaTrueParticleB::Decay || k->MomentumEnd > 1e-6)return false;   // en reposo
    return mu->Momentum > 0.230 && mu->Momentum < 0.241;   // canal mu nu (GeV/c)
  }

  // Señal de cada medida, en capas sobre el signal muon: C cualquier signal muon; B la K viene de la cascada del haz
  // que dispara (KOrigin 0-3); A la K se produce en la primera interacción (KOrigin 0-1)
  enum Measurement { kMeasC = 0, kMeasB = 1, kMeasA = 2 };
  inline bool IsSignalOf(int measurement, bool signalMuon, int kOrigin){
    if(!signalMuon)return false;
    if(measurement == kMeasB)return kOrigin >= 0 && kOrigin <= 3;
    if(measurement == kMeasA)return kOrigin == 0 || kOrigin == 1;
    return true;
  }

  // Origen de la K de un mu+ (como kaon_origin_minitrees.C): 0 primera interacción del haz que dispara,
  // 1 primera interacción con K+ -> K+ intermedias, 2 interacción secundaria, 3 la K+ del haz tras K+ -> K+,
  // 4 cadena cortada (falta un antecesor de la K), 6 otra raíz (no el haz que dispara), -1 no es un mu+ de
  // desintegración no cósmico con madre K+ (si la madre no está guardada no es señal: -1)
  inline int KOrigin(const AnaTrueParticleB* mu, const AnaTrueParticleB* beamTrue, const std::map<int, AnaTrueParticleB*>& byID){
    if(!mu || mu->PDG != -13 || mu->ProcessStart != AnaTrueParticleB::Decay || static_cast<const AnaTrueParticlePD*>(mu)->Origin == 2)return -1;
    auto itK = byID.find(mu->ParentID);
    if(itK == byID.end())return -1;
    if(itK->second->PDG != 321)return -1;
    std::vector<const AnaTrueParticleB*> chain{itK->second};
    const AnaTrueParticleB* cur = itK->second;
    for(int depth = 0; depth < 1000 && cur->ParentID != 0; depth++){
      auto it = byID.find(cur->ParentID);
      if(it == byID.end())return 4;
      cur = it->second; chain.push_back(cur);
    }
    if(!beamTrue || cur->ID != beamTrue->ID)return 6;
    size_t i0 = 0;
    while(i0 + 1 < chain.size() && chain[i0 + 1]->PDG == 321)i0++;
    if(i0 + 1 == chain.size())return 3;
    if(i0 + 2 == chain.size())return i0 == 0 ? 0 : 1;
    return 2;
  }


  // ¿Desciende la partícula id de ancestor? (por ParentID; como kfate::DescendsFrom de las macros)
  inline bool IsDescendantOf(int id, int ancestor, const std::map<int, AnaTrueParticleB*>& byID){
    for(int depth = 0; depth < 1000; depth++){
      if(id == ancestor)return true;
      auto it = byID.find(id);
      if(it == byID.end() || it->second->ParentID == 0)return false;
      id = it->second->ParentID;
    }
    return false;
  }

  // Variables de un candidato. "A" = PositionStart y "B" = PositionEnd de Pandora (o de la traza forzada); la parada es
  // el extremo de mayor dE/dx (stopAtB). -1 o -999: no se puede calcular. t*: truth (0 o -1 sin truth).
  struct Candidate {
    const AnaParticlePD* part = nullptr;   // no se guarda en los árboles
    Int_t hasSlice, inSlice, complete, isPrimary, nDaughters;
    Float_t length, pRange, chi2p, chi2mu, ndf, cnnTrk, cnnEM, cnnMichel;
    Float_t facesA, facesB, axisA, axisB, sliceA, sliceB, vtxA, vtxB;
    Float_t dEdxA, dEdxB; Int_t nHitsA, nHitsB, nHits2;
    Int_t actPartsA, actPartsB, actHitsA, actHitsB; Float_t actMichelA, actMichelB;
    Int_t clearCosmic, hasT0, cosmicCriteria; Float_t beamCosmicScore;
    Float_t t0 = -999;   // 8-dic: T0 de Pandora (ns; -999 sin T0), para la muestra de control de cósmicos
    Float_t chi2muF, chi2muR, chi2pF, chi2pR, michelOwnA, michelOwnB, intPeak, intPeakRR, dirYStop; Int_t stopAtB;
    // añadidas el 24-nov: chi2 de mu recortando la parada (Chi2BestTrim) con la parada elegida (trim, trimCm) y el
    // mejor de las dos orientaciones (trimBoth); -1 sin chi2
    Float_t chi2muTrim, chi2muTrimCm, chi2muTrimBoth;
    // añadidas el 24-nov: Michel en los hits propios de la parada (CNN media y hits con CNN > 0,5 a < kBragg cm)
    Float_t michelOwnStop; Int_t nMichelOwnStop;
    // truth
    Int_t tPDG, tParentPDG, tProcStart, tOrigin, tFromBeam, tSignal, tGen, tFromBeamK; Float_t tKMomEnd, tPur, tEff, tLength;
    Int_t tSignalMuon = 0;   // signal muon (IsSignalMuon)
    Float_t tEnd[3] = {-999, -999, -999};   // 8-dic: posición final true (cm, sin SCE)
    // añadidas el 20-nov
    Int_t isShower;
    Float_t startX, startY, startZ, stopX, stopY, stopZ, cosBeam, trMean, trMeanBody;
    Int_t arN[3], arNMichel[3]; Float_t arMichel[3], arCharge[3];
    Int_t asN5, asN10; Float_t asCharge5, asCharge10;
    Float_t qcalStop, qcalStart, ecalStop, ecalStart;   // EndCalFactor en la parada y en el inicio (4-dic)
    Int_t kN, kIsTrack; Float_t kDEdx, kLength, kPRange;
    // añadidas el 26-nov (medida C): truth del candidato a K al inicio (1 si su partícula true es la madre del mu, 0 si no,
    // -1 sin candidato o sin truth), su pureza y completitud, y la longitud true de la K madre (inicio-fin; -1 si la madre no es K+)
    Int_t kTrueK; Float_t kTruePur, kTrueEff, tKLength;
    // añadidas el 27-nov (medida C, forced mother): posibles madres K del mu (ForcedMother): la más cercana (fmc) y la
    // más parecida a una K (fmk, menor chi2 de K con la parada en el extremo cercano); cuántas hay a < kFMMax cm y la
    // distancia del extremo más cercano de la madre de Pandora (-1 si no tiene)
    KMother fmc, fmk; Int_t fmN = 0; Float_t fmParentDist = -1;
    // añadida el 27-nov (medida C): dispersiones true de la K madre (TrueScatter)
    TrueScat tKScat;
    // añadida el 27-nov (medida C): cadena true de la K madre (TrueKChain)
    TrueKChainInfo tKChain;
    // añadidas el 30-nov (medida C): ángulos locales con los hits del candidato (control: dispersión múltiple y resolución
    // con los mu) y de la forced mother más cercana (la K); solo en el rango del ajuste de B (p de rango 150-400 MeV/c)
    HitSeg hSeg, fmcSeg;
    // 1-dic (medida C): la madre forzada más cercana es una K+ anterior de la cadena de la K madre del candidato (pasos K+ -> K+
    // hacia atrás, sin contar la propia K madre): 1 sí, 0 no, -1 sin madre forzada o sin K madre true
    Int_t fmcTrueKChain = -1;
    Int_t nDauTrk, nDauShw, dauHits, dauNearStop; Float_t dauMaxMichel;
    Int_t tKOrigin; Float_t tStartZ, tEndZ, tMom;
    // añadidas el 23-nov: conexión con el vértice primario (vc*, -1 sin vértice) y error del vértice (truth)
    Float_t vcDist, vcCover, vcMaxGap, vcBragg; Int_t vcOwners, vcNPts; Float_t tVtxErr;
    // conexión topológica (lk*): con el inicio (S, orientación por dE/dx) y con la parada (P); distancia de cada extremo
    // del mu a V; truth: ¿el PFParticle del enlace con S es la K madre del mu? (1 sí, 0 no, -1 sin enlace o sin truth)
    Float_t lkSdV, lkSdE, lkSLen, lkSdEdx; Int_t lkSIsTrack; Float_t lkPdV, lkPdE, lkPLen, lkPdEdx; Int_t lkPIsTrack;
    Float_t dStartV, dStopV; Int_t tLkSIsK, tLkPIsK;
    // MC, añadidas el 23-nov: lo mismo con el vértice perfecto (EventContext::tvtx; -1 sin él) y la posición true de la
    // interacción del haz que dispara (final de la partícula true del haz; -999 sin ella)
    Float_t lktSdV, lktSdE, lktPdV, lktPdE, dStartTV, dStopTV; Float_t tBeamEndX, tBeamEndY, tBeamEndZ;
    // candidatos tipo shower: longitud desde los space points (sh*; -1 en las trazas o sin space points)
    Int_t shNSP; Float_t shLin, shLenExt, shLenCore, shLenBragg, shBraggRatio, shPRangeCore, shPRangeBragg;
  };

  // Lo que se calcula una vez por evento
  struct EventContext {
    std::vector<AnaParticlePD*> parts, slice;   // todas las partículas del bunch y las de la beam slice
    bool hasSlice = false;
    std::map<UInt_t, const AnaParticlePD*> byUID;
    const std::vector<AnaHitPD>* unassoc = nullptr;
    TVector3 vtx; bool hasVtx = false;           // vértice: final del primario de la beam slice
    std::vector<VcPoint> cloud;                  // nube de puntos 3D (solo con vértice)
    std::map<int, AnaTrueParticleB*> byID;
    const AnaTrueParticleB* beamTrue = nullptr;  // partícula true del haz que dispara
    int isMC = 1;
    // Máximo del p de rango de mu del candidato: kPMax; en las muestras de control de 1 GeV (NominalBeamMom < 1,5 GeV/c,
    // GetMuCandidatesAction), kPMax1GeV, para que los mu del haz (hasta ~4 m) sean candidatos
    double pMax = kPMax;
    // MC: "vértice perfecto" en el sistema de la reconstrucción: el último hit (plano 2, con posición 3D) que la truth
    // atribuye a la partícula del haz, a lo largo del eje del haz. Es donde el haz deja de depositar carga, con las
    // mismas distorsiones (SCE) que las trazas: sirve para saber qué daría un buscador de vértice perfecto.
    TVector3 tvtx; bool hasTVtx = false;
  };

  // ---- Vista normal de los eventos con volcado completo ----
  //
  // Cómo guardaría el módulo el PFParticle p en un evento normal, con la configuración de la producción (CosmicsMode
  // 2, MuCandidates, MuCandidatesWithoutBeamSlice; CreateHighlandMiniTree.fcl): la beam slice, completa; con beam
  // slice en el evento, las jerarquías de cósmicos completas si están cerca de la beam slice (bit 1 de CosmicCriteria)
  // o tienen un candidato a mu (bit 4), y en resumen las demás; sin beam slice, solo las jerarquías con un candidato a
  // mu, completas. CosmicCriteria es de la jerarquía entera (las hijas lo heredan) y el módulo lo rellena también en
  // los eventos con volcado. Sin CosmicCriteria (-999 fuera de la beam slice: minitrees anteriores o CosmicsMode < 2)
  // no se sabe: se deja completa.
  enum NormalSave { kNotSaved = 0, kSummary = 1, kComplete = 2 };
  inline int NormalSaveMode(const AnaParticlePD* p, bool hasSlice){
    if(p->BeamOrigin)return kComplete;
    const int crit = p->CosmicCriteria;
    if(crit < 0)return kComplete;
    if(hasSlice)return (crit & (AnaParticlePD::kCosmicNearBeamSlice | AnaParticlePD::kCosmicMuCandidate)) ? kComplete : kSummary;
    return (crit & AnaParticlePD::kCosmicMuCandidate) ? kComplete : kNotSaved;
  }

  // Copia de p como la guarda el módulo en resumen (fFillDetail = false en CreateHighlandMiniTree): sin hits (ni
  // HitsNoCalo), puntos de trayectoria, space points ni traza forzada, y sin pureza ni completitud. Conserva el resto
  // (NHits, extremos, longitud, chi2, CNN, TrueObject...).
  inline std::shared_ptr<AnaParticlePD> SummaryCopy(const AnaParticlePD* p){
    std::shared_ptr<AnaParticlePD> s(const_cast<AnaParticlePD*>(p)->Clone());
    for(int i = 0; i < 3; i++){ s->Hits[i].clear(); s->HitsNoCalo[i].clear(); }
    s->TrjPoints.clear(); s->SpacePoints.clear(); s->ForcedTrack.clear();
    s->TruePur = -999; s->TrueEff = -999;   // kFloatUnassigned (no está en ninguna cabecera)
    return s;
  }

  // Vista normal de un evento con volcado completo: las partículas que el módulo guardaría completas, tal cual; las
  // que guardaría en resumen, sustituidas por su SummaryCopy (que se guardan en copies, para que vivan lo que la
  // vista); las que no guardaría, fuera. El orden es el de parts. En un evento normal, la vista es parts.
  inline void MakeNormalView(const std::vector<AnaParticlePD*>& parts, bool fullDump, std::vector<AnaParticlePD*>& view,
                             std::vector<std::shared_ptr<AnaParticlePD>>& copies){
    view.clear();
    if(!fullDump){ view = parts; return; }
    bool hasSlice = false;
    for(const AnaParticlePD* p : parts)if(p->BeamOrigin){ hasSlice = true; break; }
    for(AnaParticlePD* p : parts){
      const int mode = NormalSaveMode(p, hasSlice);
      if(mode == kComplete)view.push_back(p);
      else if(mode == kSummary){ copies.push_back(SummaryCopy(p)); view.push_back(copies.back().get()); }
    }
  }

  inline void MakeContext(EventContext& ctx, const std::vector<AnaParticlePD*>& parts, const std::vector<AnaHitPD>& unassoc,
                          const std::vector<AnaTrueParticleB*>& trueParts, const AnaTrueParticleB* beamTrue, int isMC){
    ctx = EventContext();
    ctx.parts = parts;
    for(AnaParticlePD* p : parts)if(p->BeamOrigin)ctx.slice.push_back(p);
    ctx.hasSlice = !ctx.slice.empty();
    for(const AnaParticlePD* p : parts)ctx.byUID[p->UniqueID] = p;
    ctx.unassoc = &unassoc;
    if(ctx.hasSlice && Valid(ctx.slice[0]->PositionEnd)){ ctx.vtx = V(ctx.slice[0]->PositionEnd); ctx.hasVtx = true; }
    if(ctx.hasVtx)ctx.cloud = VcCloud(parts);
    for(AnaTrueParticleB* t : trueParts)ctx.byID[t->ID] = t;
    ctx.beamTrue = beamTrue;
    ctx.isMC = isMC;
    if(beamTrue){
      double best = -1e9;
      for(const AnaParticlePD* p : parts)
        for(const AnaHitPD& h : p->Hits[2]){
          if(h.TrueID != beamTrue->ID || h.Position_NoSCE.X() < -900 || h.Position_NoSCE.Mag2() == 0)continue;
          const double t = h.Position.Dot(kAxisDir);
          if(t > best){ best = t; ctx.tvtx = h.Position; ctx.hasTVtx = true; }
        }
    }
  }

  // Distancia a la beam slice (segmentos de sus partículas); -1 sin beam slice
  inline double DistToSlice(const TVector3& x, const EventContext& ctx){
    double d = 1e9;
    for(const AnaParticlePD* q : ctx.slice){
      if(Valid(q->PositionStart) && Valid(q->PositionEnd))d = std::min(d, DistToSegment(x, V(q->PositionStart), V(q->PositionEnd)));
      else if(Valid(q->PositionStart))d = std::min(d, (x - V(q->PositionStart)).Mag());
    }
    return d < 1e8 ? d : -1.;
  }

  // Alcance del haz (27-nov-2026, denominador de la medida B: separar mu+ de pi+ en el grupo e/mu/pi). Pandora corta
  // las trazas largas del haz en los huecos entre APAs (z ~ 230 y ~ 462 cm) y la continuación no suele ser hija del
  // primario. Se empalma el primario con la partícula del evento (de las que el módulo guardaría en un evento normal;
  // en resumen basta: solo se usan los extremos) que tiene un extremo a < dMax del final actual y sigue hacia delante,
  // colineal (cos > cosMin entre la dirección actual y la del trozo); se repite desde su otro extremo. Devuelve el
  // número de trozos añadidos (-1 sin primario) y en reach el final empalmado.
  inline int BeamReach(const AnaParticlePD* prim, const std::vector<AnaParticlePD*>& parts, bool fullDump, TVector3& reach,
                       double dMax = 30., double cosMin = 0.95){
    if(!prim || !Valid(prim->PositionStart) || !Valid(prim->PositionEnd))return -1;
    bool hasSlice = false;
    for(const AnaParticlePD* p : parts)if(p->BeamOrigin){ hasSlice = true; break; }
    reach = V(prim->PositionEnd);
    TVector3 dir = reach - V(prim->PositionStart);
    if(dir.Mag() < 1e-3)return 0;
    dir = dir.Unit();
    const TVector3 de(prim->DirectionEnd[0], prim->DirectionEnd[1], prim->DirectionEnd[2]);
    if(de.Mag() > 0.5 && de.Unit().Dot(dir) > 0)dir = de.Unit();   // dirección al final, si es razonable
    std::vector<const AnaParticlePD*> used = {prim};
    int n = 0;
    for(int it = 0; it < 20; it++){
      const AnaParticlePD* best = nullptr; TVector3 bestFar, bestDir; double bestGain = 0;
      for(const AnaParticlePD* q : parts){
        if(std::find(used.begin(), used.end(), q) != used.end())continue;
        if(fullDump && NormalSaveMode(q, hasSlice) == kNotSaved)continue;
        if(!Valid(q->PositionStart) || !Valid(q->PositionEnd))continue;
        const TVector3 a = V(q->PositionStart), b = V(q->PositionEnd);
        const double da = (a - reach).Mag(), db = (b - reach).Mag();
        if(std::min(da, db) > dMax)continue;
        const TVector3 nearP = da < db ? a : b, farP = da < db ? b : a, seg = farP - nearP;
        if(seg.Mag() < 1)continue;
        if(seg.Unit().Dot(dir) < cosMin)continue;
        const double gain = (farP - reach).Dot(dir);
        if(gain > bestGain){ bestGain = gain; best = q; bestFar = farP; bestDir = seg.Unit(); }
      }
      if(!best)break;
      used.push_back(best); reach = bestFar; dir = bestDir; n++;
    }
    return n;
  }

  // Señal antigua (tSignal): mu+ cuya madre es una K+ que acaba en Decay y desciende del haz que dispara; kMomEnd en MeV/c
  inline bool IsOldSignal(const AnaTrueParticleB* t, const EventContext& ctx, double& kMomEnd){
    kMomEnd = -1;
    if(!t || t->PDG != -13 || !ctx.beamTrue)return false;
    auto ip = ctx.byID.find(t->ParentID);
    if(ip == ctx.byID.end() || ip->second->PDG != 321 || ip->second->ProcessEnd != AnaTrueParticleB::Decay)return false;
    if(!IsDescendantOf(ip->second->ID, ctx.beamTrue->ID, ctx.byID))return false;
    kMomEnd = 1000.*ip->second->MomentumEnd;
    return true;
  }

  // Variables de la partícula p como candidato; false si no pasa la preselección
  inline bool Compute(const AnaParticlePD* p, const EventContext& ctx, Candidate& c){
    const std::vector<AnaParticlePD*>& parts = ctx.parts;
    const std::vector<AnaHitPD>& unassoc = *ctx.unassoc;
    const auto& byID = ctx.byID; const auto& byUID = ctx.byUID;
    const AnaTrueParticleB* beamTrue = ctx.beamTrue;
    const bool hasVtx = ctx.hasVtx; const TVector3& vtx = ctx.vtx;
    const int isMC = ctx.isMC;
    // trazas, o PFParticles sin traza con traza forzada (candidatos tipo shower)
    const bool isTrk = p->Type == AnaParticlePD::kTrack;
    const AnaForcedTrackPD* ft = (!isTrk && !p->ForcedTrack.empty()) ? &p->ForcedTrack[0] : nullptr;
    if(!isTrk && !ft)return false;
    const double L = isTrk ? p->Length : ft->Length;
    const Float_t* pa = isTrk ? p->PositionStart : ft->PositionStart;
    const Float_t* pb = isTrk ? p->PositionEnd : ft->PositionEnd;
    if(L <= 0 || !Valid(pa) || !Valid(pb))return false;
    const double pr = MuRangeP(L);
    if(pr < kPMin || pr > ctx.pMax)return false;
    const TVector3 a = V(pa), b = V(pb);
    c = Candidate();
    c.part = p;
    c.isShower = !isTrk;
    c.hasSlice = ctx.hasSlice; c.inSlice = p->BeamOrigin; c.complete = HasHits(p);
    c.isPrimary = p->isPandora; c.nDaughters = p->DaughtersIDs.size();
    c.length = L; c.pRange = pr;
    c.chi2p = isTrk ? p->Chi2Proton : ft->Chi2Proton; c.chi2mu = isTrk ? p->Chi2Muon : ft->Chi2Muon; c.ndf = isTrk ? p->Chi2ndf : ft->Chi2ndf;
    c.cnnTrk = p->CNNscore[0]; c.cnnEM = p->CNNscore[1]; c.cnnMichel = p->CNNscore[2];
    c.facesA = DistToFaces(a); c.facesB = DistToFaces(b);
    c.axisA = DistToAxis(a, isMC); c.axisB = DistToAxis(b, isMC);
    c.sliceA = p->BeamOrigin ? 0 : DistToSlice(a, ctx); c.sliceB = p->BeamOrigin ? 0 : DistToSlice(b, ctx);
    c.vtxA = hasVtx ? (a - vtx).Mag() : -1; c.vtxB = hasVtx ? (b - vtx).Mag() : -1;
    double dA, dB; EndsdEdx(p, dA, dB, c.nHitsA, c.nHitsB); c.dEdxA = dA; c.dEdxB = dB;
    c.nHits2 = CaloHits(p).size();
    const Activity actA = ActivityAt(a, p, parts), actB = ActivityAt(b, p, parts);
    c.actPartsA = actA.nParts; c.actPartsB = actB.nParts; c.actHitsA = actA.nHits; c.actHitsB = actB.nHits;
    c.actMichelA = actA.michel; c.actMichelB = actB.michel;
    { double f, r; Chi2Both(p, 13, f, r); c.chi2muF = f; c.chi2muR = r; Chi2Both(p, 2212, f, r); c.chi2pF = f; c.chi2pR = r; }
    { double mA, mB; OwnMichel(p, mA, mB); c.michelOwnA = mA; c.michelOwnB = mB; }
    { double pk, rr; InteriorPeak(p, pk, rr); c.intPeak = pk; c.intPeakRR = rr; }
    // extremo de parada: el de mayor dE/dx (pico de Bragg); sin dE/dx en los dos, la orientación
    // con mejor chi2 de mu; sin nada, la de Pandora
    if(c.dEdxA > 0 && c.dEdxB > 0)c.stopAtB = c.dEdxB >= c.dEdxA;
    else c.stopAtB = !(c.chi2muR >= 0 && (c.chi2muF < 0 || c.chi2muR < c.chi2muF));
    c.dirYStop = c.stopAtB ? (b - a).Unit().Y() : (a - b).Unit().Y();
    { double cm, cmO; c.chi2muTrim = Chi2BestTrim(p, 13, c.stopAtB, cm); c.chi2muTrimCm = cm;
      const double other = Chi2BestTrim(p, 13, !c.stopAtB, cmO);
      c.chi2muTrimBoth = (other >= 0 && (c.chi2muTrim < 0 || other < c.chi2muTrim)) ? other : c.chi2muTrim; }
    c.michelOwnStop = c.stopAtB ? c.michelOwnB : c.michelOwnA;
    c.nMichelOwnStop = OwnMichelHits(p, c.stopAtB);
    c.clearCosmic = p->IsClearCosmic; c.hasT0 = p->T0 > -900; c.t0 = p->T0; c.cosmicCriteria = p->CosmicCriteria; c.beamCosmicScore = p->BeamCosmicScore;
    const AnaTrueParticlePD* t = static_cast<const AnaTrueParticlePD*>(p->TrueObject);
    c.tPDG = t ? t->PDG : 0;
    { auto ip = t ? byID.find(t->ParentID) : byID.end(); c.tParentPDG = ip != byID.end() ? ip->second->PDG : 0; }   // ParentPDG no lo rellena el módulo
    c.tFromBeamK = t && beamTrue && beamTrue->PDG == 321 && t->PDG == -13 && t->ParentID == beamTrue->ID; c.tProcStart = t ? int(t->ProcessStart) : -1;
    c.tOrigin = t ? t->Origin : -1; c.tGen = t ? t->Generation : -999;
    c.tFromBeam = (t && beamTrue) ? IsDescendantOf(t->ID, beamTrue->ID, byID) : 0;
    double km; c.tSignal = IsOldSignal(t, ctx, km);
    // momento final de la K madre para cualquier mu cuya madre sea una K+ (no solo la señal antigua)
    c.tKMomEnd = -1;
    if(t){ auto ik = ctx.byID.find(t->ParentID); if(ik != ctx.byID.end() && ik->second->PDG == 321)c.tKMomEnd = 1000.*ik->second->MomentumEnd; }
    c.tSignalMuon = IsSignalMuon(t, ctx.byID);
    c.tPur = p->TruePur; c.tEff = p->TrueEff; c.tLength = t ? (V(t->PositionEnd) - V(t->Position)).Mag() : -1;   // distancia inicio-fin
    if(t)for(int k = 0; k < 3; k++)c.tEnd[k] = t->PositionEnd[k];
    // añadidas el 20-nov
    const TVector3 stop = c.stopAtB ? b : a, start = c.stopAtB ? a : b;
    c.startX = start.X(); c.startY = start.Y(); c.startZ = start.Z(); c.stopX = stop.X(); c.stopY = stop.Y(); c.stopZ = stop.Z();
    c.cosBeam = (stop - start).Unit().Dot(kAxisDir);
    c.trMean = TruncMean(p, false); c.trMeanBody = TruncMean(p, true);
    { const Around ar = HitsAround(EndHit(p, c.stopAtB), p, parts, unassoc);
      for(int r = 0; r < 3; r++){ c.arN[r] = ar.n[r]; c.arNMichel[r] = ar.nMichel[r]; c.arMichel[r] = ar.michel[r]; c.arCharge[r] = ar.charge[r]; }
      if(!EndHit(p, c.stopAtB))for(int r = 0; r < 3; r++){ c.arN[r] = c.arNMichel[r] = -1; c.arCharge[r] = -1; }
      const AnaHitPD* hs = EndHit(p, !c.stopAtB);
      const Around as = HitsAround(hs, p, parts, unassoc);
      c.asN5 = hs ? as.n[0] : -1; c.asN10 = hs ? as.n[1] : -1; c.asCharge5 = hs ? as.charge[0] : -1; c.asCharge10 = hs ? as.charge[1] : -1; }
    c.qcalStop = EndCalFactor(p, c.stopAtB, false); c.qcalStart = EndCalFactor(p, !c.stopAtB, false);
    c.ecalStop = EndCalFactor(p, c.stopAtB, true);  c.ecalStart = EndCalFactor(p, !c.stopAtB, true);
    { const KAtStart k = KAt(start, p, parts); c.kN = k.n; c.kIsTrack = k.isTrack; c.kDEdx = k.dEdx; c.kLength = k.length; c.kPRange = k.pRangeK;
      const AnaTrueParticleB* kt = k.best ? static_cast<const AnaTrueParticleB*>(k.best->TrueObject) : nullptr;
      c.kTrueK = (!k.best || !kt || !t) ? -1 : (kt->ID == t->ParentID ? 1 : 0);
      c.kTruePur = k.best ? k.best->TruePur : -1; c.kTrueEff = k.best ? k.best->TrueEff : -1;
      ForcedMother(start, p, parts, t, c.fmc, c.fmk, c.fmN, c.fmParentDist);
      if(c.pRange >= 150 && c.pRange <= 400){
        ForcedMotherExtras(p, parts, c.fmc, c.fmk, &unassoc);
        c.hSeg = HitSegments(p); if(c.fmc.dist >= 0)c.fmcSeg = HitSegments(c.fmc.part); }
      for(KMother* f : {&c.fmc, &c.fmk}){
        if(f->dist < 0 || !ctx.hasSlice)continue;
        const TVector3 far(f->farX, f->farY, f->farZ);
        const AnaParticlePD* prim = ctx.slice[0];
        if(Valid(prim->PositionStart) && Valid(prim->PositionEnd))f->farBeam = DistToSegment(far, V(prim->PositionStart), V(prim->PositionEnd));
        if(ctx.hasVtx)f->farVtx = (far - ctx.vtx).Mag();
      }
      auto im = t ? byID.find(t->ParentID) : byID.end();
      c.tKLength = (im != byID.end() && im->second->PDG == 321) ? (V(im->second->PositionEnd) - V(im->second->Position)).Mag() : -1;
      c.tKScat = (im != byID.end() && im->second->PDG == 321) ? TrueScatter(im->second) : TrueScat();
      c.tKChain = (im != byID.end() && im->second->PDG == 321) ? TrueKChain(im->second, byID) : TrueKChainInfo();
      if(c.fmc.dist >= 0 && c.fmc.part && im != byID.end() && im->second->PDG == 321){
        const AnaTrueParticleB* ft = static_cast<const AnaTrueParticleB*>(c.fmc.part->TrueObject);
        c.fmcTrueKChain = 0;
        const AnaTrueParticleB* q = im->second;
        for(int depth = 0; ft && depth < 50; depth++){
          auto iq = byID.find(q->ParentID);
          if(iq == byID.end() || iq->second->PDG != 321)break;
          q = iq->second;
          if(q->ID == ft->ID){ c.fmcTrueKChain = 1; break; }
        }
      } }
    { const Dau d = Daughters(p, stop, byUID); c.nDauTrk = d.nTrk; c.nDauShw = d.nShw; c.dauHits = d.hits; c.dauNearStop = d.nearStop; c.dauMaxMichel = d.maxMichel; }
    c.tKOrigin = KOrigin(t, beamTrue, byID);
    c.tStartZ = t ? t->Position[2] : -999; c.tEndZ = t ? t->PositionEnd[2] : -999; c.tMom = t ? 1000.*t->Momentum : -1;
    // añadidas el 23-nov
    { VtxConn vc; if(hasVtx)vc = VertexConnection(vtx, start, p->UniqueID, ctx.cloud);
      c.vcDist = vc.dist; c.vcCover = vc.cover; c.vcMaxGap = vc.maxGap; c.vcBragg = vc.bragg; c.vcOwners = vc.owners; c.vcNPts = vc.nPts;
      c.tVtxErr = (hasVtx && beamTrue) ? (vtx - V(beamTrue->PositionEnd)).Mag() : -1; }
    { Link ls, lp; if(hasVtx){ ls = BestLink(vtx, start, p, parts); lp = BestLink(vtx, stop, p, parts); }
      c.lkSdV = ls.dV; c.lkSdE = ls.dE; c.lkSLen = ls.length; c.lkSdEdx = ls.dEdxE; c.lkSIsTrack = ls.isTrack;
      c.lkPdV = lp.dV; c.lkPdE = lp.dE; c.lkPLen = lp.length; c.lkPdEdx = lp.dEdxE; c.lkPIsTrack = lp.isTrack;
      c.dStartV = hasVtx ? (start - vtx).Mag() : -1; c.dStopV = hasVtx ? (stop - vtx).Mag() : -1;
      // truth del enlace: ¿su partícula true es la madre del mu?
      auto isK = [&](const Link& l) -> int {
        if(l.uid < 0 || !t)return -1;
        auto iq = byUID.find(l.uid); if(iq == byUID.end() || !iq->second->TrueObject)return -1;
        return static_cast<AnaTrueParticleB*>(iq->second->TrueObject)->ID == t->ParentID ? 1 : 0;
      };
      c.tLkSIsK = isK(ls); c.tLkPIsK = isK(lp); }
    { Link ls, lp; if(ctx.hasTVtx){ ls = BestLink(ctx.tvtx, start, p, parts); lp = BestLink(ctx.tvtx, stop, p, parts); }
      c.lktSdV = ls.dV; c.lktSdE = ls.dE; c.lktPdV = lp.dV; c.lktPdE = lp.dE;
      c.dStartTV = ctx.hasTVtx ? (start - ctx.tvtx).Mag() : -1; c.dStopTV = ctx.hasTVtx ? (stop - ctx.tvtx).Mag() : -1;
      c.tBeamEndX = beamTrue ? beamTrue->PositionEnd[0] : -999; c.tBeamEndY = beamTrue ? beamTrue->PositionEnd[1] : -999;
      c.tBeamEndZ = beamTrue ? beamTrue->PositionEnd[2] : -999; }
    { ShowerLen sl; if(!isTrk)sl = ShowerLength(p);
      c.shNSP = sl.nSP; c.shLin = sl.lin; c.shLenExt = sl.lenExt; c.shLenCore = sl.lenCore; c.shLenBragg = sl.lenBragg; c.shBraggRatio = sl.braggRatio;
      c.shPRangeCore = sl.lenCore > 0 ? MuRangeP(sl.lenCore) : -1; c.shPRangeBragg = sl.lenBragg > 0 ? MuRangeP(sl.lenBragg) : -1; }
    return true;
  }
}
#endif
