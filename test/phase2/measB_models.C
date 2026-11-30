// Predicción de la medida B por modelo de producción (30-nov-2026): K+ parados en el volumen activo por partícula del
// haz (pi+ o K+ true) que entra en el TPC, con los pesos de producción truemu_kmodel_w (d01d o posterior), en todos los
// eventos de los ficheros dados (solo truth: no hace falta selección ni BDT). Misma definición que la verdad de
// measB_mock.C: mu de B (KOrigin 0-3) con su inicio en el volumen activo, / BR(K -> mu nu) = 0,6356. Error estadístico
// binomial aproximado del nominal y diferencia de cada modelo con el nominal (los pesos están correlacionados con él).
//
//   root -l -b -q 'test/phase2/measB_models.C+("xs_v100d01d.root,xs_v101d01d.root")'
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

int measB_models(const char* files){
  const int kNM = 8;
  const char* mn[kNM] = {"BERT 10.6", "FTFP_BERT 10.6 (nominal)", "FTF 10.6", "INCL 10.6", "BERT 11.2", "FTFP_BERT 11.2", "FTF 11.2", "INCL 11.2"};
  const double kBR = 0.6356, act[6] = {-360., 360., 0., 607.5, 0., 695.};
  TChain ana("ana"), tru("truth");
  TObjArray* fl = TString(files).Tokenize(",");
  for(int i = 0; i < fl->GetEntries(); i++){ ana.Add(((TObjString*)fl->At(i))->GetString()); tru.Add(((TObjString*)fl->At(i))->GetString()); }
  if(!tru.GetBranch("truemu_kmodel_w")){ printf("ERROR: sin truemu_kmodel_w (hace falta d01d o posterior)\n"); return 1; }
  using Key = std::tuple<int, int, int>;
  std::map<Key, std::vector<double>> w;   // por evento: [0] mu de B en el volumen activo sin peso, [1..kNM] con cada peso
  { Int_t run, sub, evt, kor; Float_t st[3], kw[10];
    tru.SetBranchStatus("*", 0);
    auto B = [&](const char* b, void* a){ tru.SetBranchStatus(b, 1); tru.SetBranchAddress(b, a); };
    B("run", &run); B("subrun", &sub); B("evt", &evt); B("truemu_korigin", &kor); B("truemu_start", st); B("truemu_kmodel_w", kw);
    for(Long64_t e = 0; e < tru.GetEntries(); e++){
      tru.GetEntry(e); if(kor < 0 || kor > 3)continue;
      if(!(st[0] > act[0] && st[0] < act[1] && st[1] > act[2] && st[1] < act[3] && st[2] > act[4] && st[2] < act[5]))continue;
      auto& v = w[Key{run, sub, evt}]; if(v.empty())v.assign(kNM + 1, 0.);
      v[0] += 1; for(int m = 0; m < kNM; m++)v[m + 1] += kw[m];
    } }
  double nReach[2] = {0}, sum[2][kNM + 1] = {{0}};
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
      for(int m = 0; m <= kNM; m++)sum[s][m] += it->second[m];
    } }
  printf("Predicción de B por modelo de producción (%s; %lld eventos)\n", files, ana.GetEntries());
  for(int s = 0; s < 2; s++){
    const double n0 = sum[s][0], R0 = n0/nReach[s]/kBR;
    printf("== haz %s: %.0f partículas que entran en el TPC, %.0f mu de B en el volumen activo; sin peso %.5f +- %.5f (%.1f %%)\n",
           s ? "K+" : "pi+", nReach[s], n0, R0, R0/std::sqrt(std::max(1., n0)), 100./std::sqrt(std::max(1., n0)));
    for(int m = 0; m < kNM; m++){ const double R = sum[s][m + 1]/nReach[s]/kBR;
      printf("   %-26s %.5f  (%+6.1f %% frente al nominal)\n", mn[m], R, 100*(sum[s][m + 1]/sum[s][2] - 1)); }
  }
  return 0;
}
