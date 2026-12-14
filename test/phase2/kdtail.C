// 14-dic-2026: diagnóstico de por qué k_dedx empeora con la corrección del MC (modelo 2): fracción de k_dedx > 6, 10, 15 MeV/cm
// por tipo (traza/shower) y longitud de la partícula del inicio, protones limpios y cósmicos con T0.
//   root -l -b -q -e ".L kdtail.C+" -e 'kdtail("mc/xs_v100to105d01k.root","MC_k")'
// fracción de k_dedx y dedx_stop por encima de umbrales, protones limpios y cósmicos con T0 (selección de cmp_corr_pass.C)
#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <algorithm>
#include <cmath>
void kdtail(const char* fn, const char* lab){
  TFile f(fn); TTree* t = (TTree*)f.Get("ana"); const int N = 1000;
  Int_t hs, nc, pop[N], lev[N], sv[N], cc[N], nd[N], dns[N], shw[N], kn[N], kit[N];
  Float_t fs[N], fa[N], chi2mu[N], c2p[N], tmb[N], ct0[N], stp[N][3], dstop[N], kd[N], kl[N];
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("hasslice", &hs); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc);
  I("cand_ndau", nd); I("cand_dau_nearstop", dns); I("cand_isshower", shw); I("cand_faces_stop", fs); I("cand_faces_start", fa);
  I("cand_chi2mu", chi2mu); I("cand_chi2p", c2p); I("cand_trmean_body", tmb); I("cand_t0", ct0); I("cand_stop", stp);
  I("cand_dedx_stop", dstop); I("cand_k_dedx", kd); I("cand_k_istrack", kit); I("cand_k_length", kl); I("cand_k_n", kn);
  // [muestra][istrack 0/1][clase]: 0 válidos, 1 >6, 2 >10, 3 >15 ; y por longitud de la partícula: <5 cm, 5-20, >20
  double n[2][2][4] = {{{0}}}, nl[2][3][4] = {{{0}}};
  for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e);
    for(int j = 0; j < std::min(nc, N); j++){
      if(lev[j] < 1 || sv[j] != 2 || std::min(fs[j], fa[j]) <= 10)continue;
      const double gap = stp[j][2] < -900 ? 1e9 : std::min(std::abs(stp[j][2] - 230.), std::abs(stp[j][2] - 462.));
      int s = -1;
      if(pop[j] == 0 && hs && gap >= 10 && nd[j] == 0 && dns[j] == 0 && tmb[j] > 3.0 && c2p[j] >= 0 && c2p[j] < 10 && shw[j] == 0)s = 0;
      else if(pop[j] == 1 && cc[j] == 1 && chi2mu[j] >= 0 && chi2mu[j] < 20 && stp[j][0] < 0 && ct0[j] > -900)s = 1;
      if(s < 0 || kd[j] <= 0)continue;
      const int it = kit[j] == 1, il = kl[j] < 5 ? 0 : kl[j] < 20 ? 1 : 2;
      const double v = kd[j]; const bool c[4] = {true, v > 6, v > 10, v > 15};
      for(int k = 0; k < 4; k++)if(c[k]){ n[s][it][k]++; nl[s][il][k]++; }
    }
  }
  const char* sn[2] = {"protones", "cósmicos T0"};
  for(int s = 0; s < 2; s++){
    for(int it = 0; it < 2; it++)printf("%-6s %-12s %s n=%7.0f  >6: %5.1f%%  >10: %5.1f%%  >15: %5.1f%%\n", lab, sn[s], it ? "traza " : "shower",
      n[s][it][0], 100*n[s][it][1]/n[s][it][0], 100*n[s][it][2]/n[s][it][0], 100*n[s][it][3]/n[s][it][0]);
    const char* ln[3] = {"L<5   ", "L5-20 ", "L>20  "};
    for(int il = 0; il < 3; il++)printf("%-6s %-12s %s n=%7.0f  >6: %5.1f%%  >10: %5.1f%%  >15: %5.1f%%\n", lab, sn[s], ln[il],
      nl[s][il][0], 100*nl[s][il][1]/nl[s][il][0], 100*nl[s][il][2]/nl[s][il][0], 100*nl[s][il][3]/nl[s][il][0]);
  }
}
