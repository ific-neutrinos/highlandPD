#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

// Sensibilidad de la medida B al transporte de las K+ (1-dic-2026): K+ parados en el volumen activo por partícula del haz
// (pi+ o K+ true) que entra en el TPC, como measB_models.C, con las secciones eficaces elástica e inelástica de K+ en Ar
// escaladas por s_el y s_in. Peso de cada signal muon (cadena de su K, solo en el volumen activo; muCandUtils::TrueKChain):
//   w = s_el^truekc_trnel s_in^truekc_trninel exp(-(s_el - 1) truekc_triel - (s_in - 1) truekc_triinel).
// Necesita las variables truekc_tr* (pasada d01f o posterior). Las K que se destruyen no están en el numerador: el factor
// exponencial de las que sobreviven lleva su efecto (la probabilidad total se conserva).
//
//   root -l -b -q 'test/phase2/measB_transport.C+("xs_v100d01f.root,xs_v101d01f.root")'

int measB_transport(const char* files){
  const double kBR = 0.6356, act[6] = {-360., 360., 0., 607.5, 0., 695.};
  // variaciones (s_el, s_in)
  const std::vector<std::pair<double, double>> var = {{1, 1}, {0.8, 1}, {1.2, 1}, {0.5, 1}, {2, 1}, {1, 0.9}, {1, 1.1}, {1, 0.8}, {1, 1.2}};
  const int kNV = var.size();
  TChain ana("ana"), tru("truth");
  TObjArray* fl = TString(files).Tokenize(",");
  for(int i = 0; i < fl->GetEntries(); i++){ ana.Add(((TObjString*)fl->At(i))->GetString()); tru.Add(((TObjString*)fl->At(i))->GetString()); }
  if(!tru.GetBranch("truekc_triinel")){ printf("ERROR: sin truekc_tr* (hace falta la pasada d01f o posterior)\n"); return 1; }
  using Key = std::tuple<int, int, int>;
  std::map<Key, std::vector<double>> w;   // por evento: suma de pesos de los mu de B en el volumen activo, por variación
  long nBad = 0, nMu = 0;
  { Int_t run, sub, evt, kor, nel, nin, ok; Float_t st[3], iel, iin;
    tru.SetBranchStatus("*", 0);
    auto B = [&](const char* b, void* a){ tru.SetBranchStatus(b, 1); tru.SetBranchAddress(b, a); };
    B("run", &run); B("subrun", &sub); B("evt", &evt); B("truemu_korigin", &kor); B("truemu_start", st);
    B("truekc_trnel", &nel); B("truekc_trninel", &nin); B("truekc_triel", &iel); B("truekc_triinel", &iin); B("truekc_trok", &ok);
    for(Long64_t e = 0; e < tru.GetEntries(); e++){
      tru.GetEntry(e); if(kor < 0 || kor > 3)continue;
      if(!(st[0] > act[0] && st[0] < act[1] && st[1] > act[2] && st[1] < act[3] && st[2] > act[4] && st[2] < act[5]))continue;
      nMu++; if(ok != 1)nBad++;
      auto& v = w[Key{run, sub, evt}]; if(v.empty())v.assign(kNV, 0.);
      for(int k = 0; k < kNV; k++){
        const double se = var[k].first, si = var[k].second;
        v[k] += (ok < 0) ? 1. : std::pow(se, nel)*std::pow(si, nin)*std::exp(-(se - 1)*iel - (si - 1)*iin);
      }
    } }
  double nReach[2] = {0}; std::vector<double> sum[2] = {std::vector<double>(kNV, 0.), std::vector<double>(kNV, 0.)};
  { Int_t run, sub, evt, tpdg; Float_t tend[4];
    ana.SetBranchStatus("*", 0);
    auto B = [&](const char* b, void* a){ ana.SetBranchStatus(b, 1); ana.SetBranchAddress(b, a); };
    B("run", &run); B("subrun", &sub); B("evt", &evt); B("beam_truepdg", &tpdg); B("beam_trueendpos", tend);
    for(Long64_t e = 0; e < ana.GetEntries(); e++){
      ana.GetEntry(e);
      const int s = tpdg == 211 ? 0 : tpdg == 321 ? 1 : -1;
      if(s < 0 || tend[2] <= 0)continue;
      nReach[s]++;
      auto it = w.find(Key{run, sub, evt}); if(it == w.end())continue;
      for(int k = 0; k < kNV; k++)sum[s][k] += it->second[k];
    } }
  printf("Sensibilidad de B al transporte de las K+ (%s; %lld eventos; %ld mu de B en el volumen activo, %ld con algún trozo sin trayectoria)\n",
         files, ana.GetEntries(), nMu, nBad);
  for(int s = 0; s < 2; s++){
    const double R0 = sum[s][0]/nReach[s]/kBR;
    printf("== haz %s: %.0f partículas que entran en el TPC; nominal %.5f (%.0f mu)\n", s ? "K+" : "pi+", nReach[s], R0, sum[s][0]);
    for(int k = 1; k < kNV; k++)printf("   sigma_el x %.2f, sigma_inel x %.2f: %.5f (%+6.1f %%)\n", var[k].first, var[k].second,
                                       sum[s][k]/nReach[s]/kBR, 100*(sum[s][k]/sum[s][0] - 1));
  }
  return 0;
}
