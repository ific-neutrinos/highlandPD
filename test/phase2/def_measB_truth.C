// Definición de la medida B (27-nov-2026): rendimiento true (mu de B por partícula del haz) con distintas definiciones
// del denominador y del numerador, para decidir el observable físico. Sobre el microtree de secondaryKaonProductionXS
// (ana: haz y calidad por evento; truth: un registro por signal muon).
//   Denominadores (partícula del haz true de la especie): todas; las que llegan al TPC (final true a z > 0); las que
//   pasan la calidad del haz con SCE (con beam slice); las dos cosas.
//   Numeradores (mu de B, KOrigin 0-3, de esos eventos): todos; con la K parada (inicio del mu) en el volumen activo;
//   en el volumen fiducial de A.
// Si la calidad del haz no está correlacionada con lo que pasa después, el rendimiento true con y sin ella es el mismo,
// y la calidad es solo una eficiencia.
//
//   root -l -b -q 'test/phase2/def_measB_truth.C+("xs_v100to105d01b.root")'
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

int def_measB_truth(const char* xs){
  const double act[6] = {-360., 360., 0., 607.5, 0., 695.}, fv[6] = {-340., 340., 20., 587.5, 0., 600.};
  auto in = [](const double* b, const float* p){ return p[0] > b[0] && p[0] < b[1] && p[1] > b[2] && p[1] < b[3] && p[2] > b[4] && p[2] < b[5]; };
  TFile f(xs); TTree* a = (TTree*)f.Get("ana"); TTree* t = (TTree*)f.Get("truth");
  using Key = std::tuple<int, int, int>;
  struct Mu { int all = 0, act = 0, fv = 0; };
  std::map<Key, Mu> mu;
  { Int_t run, sub, evt, kor; Float_t st[3];
    t->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt", "truemu_korigin", "truemu_start"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("truemu_korigin", &kor); t->SetBranchAddress("truemu_start", st);
    for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e); if(kor < 0 || kor > 3)continue; Mu& m = mu[Key{run, sub, evt}];
      m.all++; if(in(act, st))m.act++; if(in(fv, st))m.fv++; } }
  Int_t run, sub, evt, tpdg, hs, q; Float_t tend[4];
  a->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt", "beam_truepdg", "beam_trueendpos", "hasslice", "beam_quality_sce"})a->SetBranchStatus(b, 1);
  a->SetBranchAddress("run", &run); a->SetBranchAddress("subrun", &sub); a->SetBranchAddress("evt", &evt); a->SetBranchAddress("beam_truepdg", &tpdg);
  a->SetBranchAddress("beam_trueendpos", tend); a->SetBranchAddress("hasslice", &hs); a->SetBranchAddress("beam_quality_sce", &q);
  // [especie 0 pi+, 1 K+][denominador 0 todas, 1 llegan al TPC, 2 calidad, 3 calidad y llegan]
  double nP[2][4] = {{0}}, nM[2][4][3] = {{{0}}};
  for(Long64_t e = 0; e < a->GetEntries(); e++){
    a->GetEntry(e);
    const int s = tpdg == 211 ? 0 : tpdg == 321 ? 1 : -1; if(s < 0)continue;
    const bool reach = tend[2] > 0, bq = hs && q == 1;
    const bool d[4] = {true, reach, bq, bq && reach};
    auto it = mu.find(Key{run, sub, evt}); const Mu m = it == mu.end() ? Mu() : it->second;
    for(int k = 0; k < 4; k++){ if(!d[k])continue; nP[s][k]++; nM[s][k][0] += m.all; nM[s][k][1] += m.act; nM[s][k][2] += m.fv; }
  }
  const char* sn[2] = {"pi+", "K+"};
  const char* dn[4] = {"todas", "llegan al TPC (z final > 0)", "calidad del haz (SCE)", "calidad y llegan al TPC"};
  printf("Rendimiento true de la medida B (mu de B por partícula del haz) según la definición\n");
  for(int s = 0; s < 2; s++){
    printf("\n== haz %s\n  %-30s %9s | %24s | %24s | %24s\n", sn[s], "denominador", "partículas", "todos los mu de B", "K parada en el vol. activo", "K parada en el FV de A");
    for(int k = 0; k < 4; k++)printf("  %-30s %9.0f | %8.0f  R = %.5f | %8.0f  R = %.5f | %8.0f  R = %.5f\n", dn[k], nP[s][k],
                                     nM[s][k][0], nM[s][k][0]/nP[s][k], nM[s][k][1], nM[s][k][1]/nP[s][k], nM[s][k][2], nM[s][k][2]/nP[s][k]);
    printf("  calidad frente a llegan al TPC (todos los mu de B): %+.1f %%; con la K parada en el volumen activo: %+.1f %%\n",
           100*(nM[s][2][0]/nP[s][2]/(nM[s][1][0]/nP[s][1]) - 1), 100*(nM[s][2][1]/nP[s][2]/(nM[s][1][1]/nP[s][1]) - 1));
    printf("  partículas que acaban antes del TPC: %.1f %% de todas, %.1f %% de las de calidad\n", 100*(1 - nP[s][1]/nP[s][0]), 100*(1 - nP[s][3]/nP[s][2]));
  }
  return 0;
}
