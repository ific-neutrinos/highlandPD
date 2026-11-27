// Puntos abiertos del capítulo de selección de la nota (27-nov-2026), sobre el microtree de secondaryKaonProductionXS
// (todos los eventos, vista normal):
//   (1) corte de Michel contando también los hits propios de la parada (cand_nmichel_own): el corte nominal (hits de
//       Michel de otros a < 10 cm >= 2; sin hits, CNN Michel de la partícula > 0,02) o nmichel_own >= k, con el resto de
//       la cadena (dentro: desde los huecos de las APA; fuera: desde chi2_p, sin el corte de dE/dx al inicio, quitado);
//   (2) propiedades reconstruidas de los signal muons: cascadas, p de rango, longitud reconstruida frente a la true;
//   (3) por qué la traza forzada de las cascadas falla chi2_mu: sin calorimetría, orientación, hits del Michel.
//
//   root -l -b -q 'test/phase2/sel_open_points.C+("xs_v100to105d01b.root")'
#include "TFile.h"
#include "TTree.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

int sel_open_points(const char* xs){
  TFile f(xs); TTree* t = (TTree*)f.Get("ana");
  const int N = 100;
  Int_t nc, pop[N], lev[N], sig[N], kor[N], nm10[N], nmo[N], shw[N];
  Float_t pr[N], cnnm[N], st[N][3], sp[N][3], len[N], tlen[N], tpur[N], teff[N], c2[N], c2o[N], c2t[N], c2tb[N], dstop[N];
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_truekorigin", kor);
  I("cand_ar_nmichel10", nm10); I("cand_nmichel_own", nmo); I("cand_isshower", shw); I("cand_prange", pr); I("cand_cnn_michel", cnnm);
  I("cand_start", st); I("cand_stop", sp); I("cand_length", len); I("cand_truelength", tlen); I("cand_truepur", tpur); I("cand_trueeff", teff);
  I("cand_chi2mu", c2); I("cand_chi2mu_other", c2o); I("cand_chi2mu_trim", c2t); I("cand_chi2mu_trimboth", c2tb); I("cand_dedx_stop", dstop);
  auto gap = [](float z){ return std::min(std::abs(z - 230.f), std::abs(z - 462.f)); };
  // (1) [pob][variante 0 nominal, 1-3 nominal o propios >= k][A, B no A, C no B, fondo]
  double m[2][4][4] = {{{0}}};
  // (2) [pob]: signal muons emparejados (pureza y completitud > 0,5) en la población
  std::vector<double> prS[2], ratio[2], dl[2]; double nS[2] = {0}, nShw[2] = {0}, nShort[2] = {0};
  std::vector<double> prEnd;   // al final de la cadena dentro (cand_level >= 8)
  // (3) cascadas y trazas, signal muons dentro que pasan los cortes geométricos (nivel >= 3)
  double n3[2] = {0}, noCal[2] = {0}, pass[2][5] = {{0}}, ownMichel[2] = {0}, ownMichelFail[2] = {0}, fail[2] = {0};
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e);
    for(int j = 0; j < nc && j < N; j++){
      const int p = pop[j]; if(p < 0 || p > 1 || lev[j] < 1)continue;
      const int cl = sig[j] == 1 ? ((kor[j] == 0 || kor[j] == 1) ? 0 : (kor[j] == 2 || kor[j] == 3) ? 1 : 2) : 3;
      // (1)
      const bool pre = p == 0 ? lev[j] >= 6 : (lev[j] >= 6 && gap(st[j][2]) >= 5 && gap(sp[j][2]) >= 5);
      if(pre && pr[j] >= 205 && pr[j] <= 240){
        const bool nom = nm10[j] < 0 ? cnnm[j] > 0.02 : nm10[j] >= 2;
        for(int v = 0; v < 4; v++)if(nom || (v > 0 && nmo[j] >= v))m[p][v][cl]++;
      }
      // (2)
      if(sig[j] == 1 && tpur[j] > 0.5 && teff[j] > 0.5){
        nS[p]++; if(shw[j] == 1)nShw[p]++; prS[p].push_back(pr[j]);
        if(tlen[j] > 0){ ratio[p].push_back(len[j]/tlen[j]); dl[p].push_back(len[j] - tlen[j]); if(len[j] < 0.9*tlen[j])nShort[p]++; }
        if(p == 0 && lev[j] >= 8)prEnd.push_back(pr[j]);
      }
      // (3)
      if(p == 0 && sig[j] == 1 && lev[j] >= 3){
        const int k = shw[j] == 1 ? 1 : 0; n3[k]++;
        if(c2[j] < 0){ noCal[k]++; continue; }
        const double v5[5] = {c2[j], std::min(c2[j], c2o[j] >= 0 ? c2o[j] : 1e9f), c2t[j], c2tb[j], 0};
        for(int i = 0; i < 4; i++)if(v5[i] >= 0 && v5[i] < 6)pass[k][i]++;
        if(!(c2[j] < 6)){ fail[k]++; if(nmo[j] >= 1)ownMichelFail[k]++; }
        if(nmo[j] >= 1)ownMichel[k]++;
        if(dstop[j] > 3)pass[k][4]++;
      }
    }
  }
  auto q = [](std::vector<double> v, double f){ if(v.empty())return -1.; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(f*v.size()))]; };
  const char* pn[2] = {"dentro", "fuera"};
  printf("(1) Corte de Michel con los hits propios de la parada (nominal, o nmichel_own >= k), resto de la cadena y ventana\n");
  printf("  %-7s %-24s %6s %6s %6s %7s  S/sqrt(S+B) de B\n", "", "variante", "A", "B-A", "C-B", "fondo");
  for(int p = 0; p < 2; p++)for(int v = 0; v < 4; v++){
    const double S = m[p][v][0] + m[p][v][1], B = m[p][v][2] + m[p][v][3];
    printf("  %-7s %-24s %6.0f %6.0f %6.0f %7.0f  %.2f\n", pn[p], v == 0 ? "nominal" : Form("nominal o propios >= %d", v), m[p][v][0], m[p][v][1], m[p][v][2], m[p][v][3], S/std::sqrt(S + B));
  }
  printf("\n(2) Signal muons emparejados (pureza y completitud > 0,5) en la población\n");
  for(int p = 0; p < 2; p++)printf("  %-7s %6.0f; cascadas %.1f %%; p de rango q10/50/90 %.0f/%.0f/%.0f MeV/c; longitud reco/true q10/50/90 %.2f/%.2f/%.2f; reco - true mediana %.1f cm; más corta un 10 %% %.1f %%\n",
                                   pn[p], nS[p], 100*nShw[p]/nS[p], q(prS[p], .1), q(prS[p], .5), q(prS[p], .9), q(ratio[p], .1), q(ratio[p], .5), q(ratio[p], .9), q(dl[p], .5), 100*nShort[p]/ratio[p].size());
  printf("  dentro, al final de la cadena de cortes: %zu; p de rango q10/50/90 %.0f/%.0f/%.0f MeV/c\n", prEnd.size(), q(prEnd, .1), q(prEnd, .5), q(prEnd, .9));
  printf("\n(3) Signal muons dentro que pasan los cortes geométricos: trazas frente a cascadas (traza forzada)\n");
  const char* kn[2] = {"trazas", "cascadas"};
  for(int k = 0; k < 2; k++){
    const double w = n3[k] - noCal[k];
    printf("  %-8s %6.0f; sin calorimetría %.1f %%; con ella (%.0f): chi2_mu < 6 %.1f %%, la mejor orientación %.1f %%, parada recortada 0-10 cm %.1f %%, las dos %.1f %%; dE/dx parada > 3 %.1f %%\n",
           kn[k], n3[k], 100*noCal[k]/n3[k], w, 100*pass[k][0]/w, 100*pass[k][1]/w, 100*pass[k][2]/w, 100*pass[k][3]/w, 100*pass[k][4]/w);
    printf("           Michel pegado (hits propios con CNN Michel > 0,5 en la parada): %.1f %% de todos, %.1f %% de los que fallan chi2_mu\n", 100*ownMichel[k]/w, fail[k] > 0 ? 100*ownMichelFail[k]/fail[k] : 0.);
  }
  return 0;
}
