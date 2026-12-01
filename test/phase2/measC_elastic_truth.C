// Medida C (1-dic-2026): verdad de la elástica hadrónica (hadElastic) y del quasi-elástico en las cadenas de las K que
// paran (árbol truth, un signal muon por entrada; d01e: truekc_nhe*, nqe*, ncs5, heang/heke[5], qeang/qeke[5]).
// Fracción de K con cada proceso por encima de 5, 10 y 20 grados, ángulos de las elásticas y de los quasi-elásticos,
// y energía cinética de la K en cada elástica (solo se guardan las 5 primeras de cada cadena).
//   root -l -b -q 'test/phase2/measC_elastic_truth.C+("xs_v100to105d01e.root")'
#include <algorithm>
#include <vector>
#include <cstdio>
#include "TFile.h"
#include "TTree.h"
// Verdad de la elástica hadrónica (hadElastic) en las cadenas de las K que paran (árbol truth, un mu de K por entrada)
void measC_elastic_truth(const char* file){
  TFile f(file); TTree* t = (TTree*)f.Get("truth");
  Int_t nhe, nhe5, nhe10, nqe5, nqe10, ncs5, nqe20, np, kor; Float_t heang[5], heke[5], qeang[5], qeke[5], len, ke0;
  t->SetBranchAddress("truekc_nhe", &nhe); t->SetBranchAddress("truekc_nhe5", &nhe5); t->SetBranchAddress("truekc_nhe10", &nhe10);
  t->SetBranchAddress("truekc_nqe5", &nqe5); t->SetBranchAddress("truekc_nqe10", &nqe10); t->SetBranchAddress("truekc_ncs5", &ncs5);
  t->SetBranchAddress("truekc_nqe20", &nqe20); t->SetBranchAddress("truekc_npieces", &np); t->SetBranchAddress("truemu_korigin", &kor);
  t->SetBranchAddress("truekc_heang", heang); t->SetBranchAddress("truekc_heke", heke); t->SetBranchAddress("truekc_qeang", qeang); t->SetBranchAddress("truekc_qeke", qeke);
  t->SetBranchAddress("truekc_length", &len); t->SetBranchAddress("truekc_ke0", &ke0);
  long n = 0, a0 = 0, a5 = 0, a10 = 0, q5 = 0, q10 = 0, c5 = 0, q20 = 0; double L = 0, NHE = 0;
  std::vector<float> ang, ke, qa, qk;
  const double kb[7] = {0, 100, 200, 400, 800, 1500, 1e9}; long hk[6] = {0}, hk5[6] = {0}, qk5[6] = {0};
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e); if(np < 1)continue; n++; L += len; NHE += nhe;
    if(nhe > 0)a0++; if(nhe5 > 0)a5++; if(nhe10 > 0)a10++; if(nqe5 > 0)q5++; if(nqe10 > 0)q10++; if(ncs5 > 0)c5++; if(nqe20 > 0)q20++;
    for(int i = 0; i < std::min(nhe, 5); i++){ ang.push_back(heang[i]); ke.push_back(heke[i]);
      int k = 0; while(k < 5 && heke[i] >= kb[k + 1])k++; hk[k]++; if(heang[i] > 5)hk5[k]++; }
    for(int i = 0; i < std::min(nqe5, 5); i++){ if(qeang[i] < 0)continue; qa.push_back(qeang[i]); qk.push_back(qeke[i]);
      int k = 0; while(k < 5 && qeke[i] >= kb[k + 1])k++; qk5[k]++; }
  }
  auto q = [](std::vector<float> v, double p){ if(v.empty())return -1.f; std::sort(v.begin(), v.end()); return v[size_t(p*(v.size() - 1))]; };
  auto fr = [&](const std::vector<float>& v, double c){ return 100.*std::count_if(v.begin(), v.end(), [&](float x){ return x > c; })/std::max<size_t>(1, v.size()); };
  printf("K que paran (cadena true): %ld; longitud media de la cadena %.1f cm\n", n, L/n);
  printf("  con alguna hadElastic: %.1f %%; > 5 grados: %.1f %%; > 10: %.1f %%   (elásticas por K %.2f; por metro de cadena %.2f)\n", 100.*a0/n, 100.*a5/n, 100.*a10/n, NHE/n, 100.*NHE/L);
  printf("  con quasi-elástico > 5: %.1f %%; > 10: %.1f %%; > 20: %.1f %%   con Coulomb simple > 5: %.1f %%\n", 100.*q5/n, 100.*q10/n, 100.*q20/n, 100.*c5/n);
  printf("\nÁngulo de las elásticas (%zu): mediana %.2f, 84 %% %.2f, 95 %% %.2f, 99 %% %.2f grados; > 3: %.1f %%, > 5: %.1f %%, > 10: %.1f %%, > 20: %.1f %%\n",
         ang.size(), q(ang, .5), q(ang, .84), q(ang, .95), q(ang, .99), fr(ang, 3), fr(ang, 5), fr(ang, 10), fr(ang, 20));
  printf("Ángulo de los quasi-elásticos > 5 (%zu): mediana %.1f, 16 %% %.1f, 84 %% %.1f grados\n", qa.size(), q(qa, .5), q(qa, .16), q(qa, .84));
  printf("\nEnergía cinética de la K en la elástica (MeV)  |  elásticas  | de ellas > 5 grados | quasi-elásticos > 5\n");
  for(int k = 0; k < 6; k++)printf("  %5.0f - %5.0f   | %6ld | %5ld (%4.1f %%) | %5ld\n", kb[k], std::min(kb[k + 1], 99999.), hk[k], hk5[k], 100.*hk5[k]/std::max(1L, hk[k]), qk5[k]);
}
