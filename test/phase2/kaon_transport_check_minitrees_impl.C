// Implementación de kaon_transport_check_minitrees.C (se compila con ACLiC).
// Por cada K+ true con al menos dos puntos de trayectoria: tramos entre puntos consecutivos con el punto medio en el volumen
// activo; esperado = n_Ar sigma(T) dx con T del momento medio del tramo (muCandUtils::KaonXS), en el intervalo de T del
// tramo; observado: punto con proceso hadElastic en el volumen activo (T del punto anterior) y final de la K con
// kaonplusInelastic en el volumen activo (T del momento final). También la longitud por intervalo.
#include "kaon_fate_minitrees_impl.C"
#include "minitree_loop.h"
#include "muCandidateUtils.hxx"
#include "Parameters.hxx"
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

namespace ktrcheck {
  const int kNB = 8;
  const double kTB[kNB + 1] = {0, 50, 100, 200, 400, 800, 1500, 3000, 1e5};   // MeV
  int Bin(double T){ int b = 0; while(b < kNB - 1 && T >= kTB[b + 1])b++; return b; }
  struct Study {
    double expEl[kNB] = {0}, expIn[kNB] = {0}, len[kNB] = {0}; long obsEl[kNB] = {0}, obsIn[kNB] = {0};
    long nK = 0, nKtraj = 0, nEndIn = 0, nEndInNoTraj = 0;
    void Process(AnaSpillPD* spill){
      const AnaEventInfoPD* info = static_cast<AnaEventInfoPD*>(spill->EventInfo);
      if(!info || !info->IsMC)return;
      const double m = pdAnaUtils::kKaonMass;
      auto ke = [m](double pGeV){ const double p = 1000.*pGeV; return std::sqrt(p*p + m*m) - m; };
      auto mag = [](const Float_t* p){ return std::sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]); };
      for(AnaTrueParticleB* tb : spill->TrueParticles){
        if(tb->PDG != 321)continue;
        nK++;
        const AnaTrueParticlePD* k = static_cast<const AnaTrueParticlePD*>(tb);
        const bool endIn = k->ProcessEnd == AnaTrueParticleB::kaonplusInelastic && muCandUtils::InActive(muCandUtils::V(k->PositionEnd));
        if(k->TrjPoints.size() < 2){ if(endIn)nEndInNoTraj++; continue; }
        nKtraj++;
        for(size_t i = 0; i + 1 < k->TrjPoints.size(); i++){
          const auto& a = k->TrjPoints[i]; const auto& b = k->TrjPoints[i + 1];
          const TVector3 xa = muCandUtils::V(a.Position), xb = muCandUtils::V(b.Position);
          if(muCandUtils::InActive(0.5*(xa + xb))){
            const double T = ke(0.5*(mag(a.Momentum) + mag(b.Momentum))), dx = (xb - xa).Mag();
            double se, si; if(!muCandUtils::KaonXS(T, se, si))continue;
            const int j = Bin(T);
            expEl[j] += muCandUtils::kNAr*se*1e-27*dx; expIn[j] += muCandUtils::kNAr*si*1e-27*dx; len[j] += dx;
          }
          if(b.Process == AnaTrueParticleB::hadElastic && muCandUtils::InActive(xb))obsEl[Bin(ke(mag(a.Momentum)))]++;
        }
        if(endIn){ obsIn[Bin(ke(k->MomentumEnd))]++; nEndIn++; }
      }
    }
  };
}

int kaon_transport_check_minitrees_impl(const char* input, Long64_t maxEntries){
  using namespace kfate; using namespace ktrcheck;
  const std::vector<std::string> files = InputFiles(input);
  if(files.empty()){ std::cerr << "No hay ficheros en " << input << std::endl; return -1; }
  const std::string treeName = TreeName(TString(files[0]).Contains("*") ? std::string("") : files[0]);
  TChain chain(treeName.empty() ? "highlandana/MiniTree" : treeName.c_str());
  for(const std::string& f : files)chain.Add(f.c_str());
  if(chain.LoadTree(0) < 0){ std::cerr << "No hay entradas" << std::endl; return -1; }
  AnaSpillPD* spill = nullptr;
  chain.SetBranchAddress("Spill", &spill);
  ND::params().SetReadParamOverrideFilePointPassed();
  Study s;
  LoopMiniTree(chain, spill, maxEntries, files.size(), [&s](AnaSpillPD* sp){ s.Process(sp); });
  std::cout << "K+ true: " << s.nK << ", con trayectoria: " << s.nKtraj << "; acaban con kaonplusInelastic en el volumen activo: "
            << s.nEndIn << " (sin trayectoria, no contadas: " << s.nEndInNoTraj << ")" << std::endl;
  std::cout << "Tabla: pdSystematics/data/kaonArXS.txt. Observado frente a esperado (n_Ar sum sigma dx), por T (MeV):" << std::endl;
  std::cout << "      T       | longitud (cm) | inelásticas obs / esp (cociente)   | elásticas obs / esp (cociente)" << std::endl;
  double tl = 0, toi = 0, tei = 0, toe = 0, tee = 0;
  for(int j = 0; j < kNB; j++){
    tl += s.len[j]; toi += s.obsIn[j]; tei += s.expIn[j]; toe += s.obsEl[j]; tee += s.expEl[j];
    auto r = [](double o, double e){ return e > 0 ? o/e : -1.; };
    auto er = [](double o, double e){ return e > 0 && o > 0 ? std::sqrt(o)/e : 0.; };
    std::cout << Form("  %5.0f-%5.0f | %13.0f | %6ld / %8.1f (%5.3f +- %5.3f) | %6ld / %8.1f (%5.3f +- %5.3f)", kTB[j], std::min(kTB[j + 1], 99999.), s.len[j],
                      s.obsIn[j], s.expIn[j], r(s.obsIn[j], s.expIn[j]), er(s.obsIn[j], s.expIn[j]),
                      s.obsEl[j], s.expEl[j], r(s.obsEl[j], s.expEl[j]), er(s.obsEl[j], s.expEl[j])) << std::endl;
  }
  std::cout << Form("  total       | %13.0f | %6.0f / %8.1f (%5.3f)            | %6.0f / %8.1f (%5.3f)", tl, toi, tei, tei > 0 ? toi/tei : -1., toe, tee, tee > 0 ? toe/tee : -1.) << std::endl;
  return 0;
}
