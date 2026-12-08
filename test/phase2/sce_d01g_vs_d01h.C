// SCE (8-dic-2026), paso 0: qué ha cambiado de la pasada d01g (sin SCE geométrico) a la d01h (SCE encendido), evento a
// evento y candidato a candidato, en datos o en MC de 6 GeV.
//
// Emparejamiento: eventos por (run, subrun, evt); candidatos (no hay ID) por extremos: para cada par (g, h) del mismo evento
// d = min(|ini_g - ini_h| + |fin_g - fin_h|, cruzado) y se emparejan de menor a mayor d (greedy) con d < dmax. Los que
// quedan sueltos son candidatos perdidos (solo en g) o ganados (solo en h).
//
// Salida: (1) candidatos por población; (2) desplazamientos h - g de las variables geométricas (media, rms, percentiles);
// (3) migración de población; (4) candidatos que pasan cada nivel de la cadena en g y en h (MC: señal candmu 1-3 y fondo);
// (5) primer corte que falla, g frente a h. Sin cortes del haz (selección sin cortes del haz) y, aparte, el nivel final
// con calidad del haz con SCE.
//
//   root -l -b -q 'test/phase2/sce_d01g_vs_d01h.C+("g1.root,g2.root", "h1.root,h2.root", 1)'   // isMC = 1

#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TMath.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace sgh {
  const int NC = 100;
  struct Ev {
    Int_t run, sub, evt, ncand, bqs;
    Int_t pop[NC], level[NC], candmu[NC];
    Float_t start[NC][3], stop[NC][3], length[NC], prange[NC], fstop[NC], fstart[NC], vtx[NC], axis[NC], cosb[NC];
    Float_t chi2mu[NC], dedx[NC], qcal[NC], vertex[3];
  };
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  void Attach(TChain* t, Ev& e, bool isMC){
    t->SetBranchStatus("*", 0);
    auto B = [&](const char* n, void* a){ t->SetBranchStatus(n, 1); t->SetBranchAddress(n, a); };
    B("run", &e.run); B("subrun", &e.sub); B("evt", &e.evt); B("ncand", &e.ncand); B("beam_quality_sce", &e.bqs);
    B("cand_pop", e.pop); B("cand_level", e.level); B("cand_start", e.start); B("cand_stop", e.stop);
    B("cand_length", e.length); B("cand_prange", e.prange); B("cand_faces_stop", e.fstop); B("cand_faces_start", e.fstart);
    B("cand_vtx_min", e.vtx); B("cand_axis_min", e.axis); B("cand_cosbeam", e.cosb); B("cand_chi2mu", e.chi2mu);
    B("cand_dedx_stop", e.dedx); B("cand_qcal_stop", e.qcal); B("vertex", e.vertex);
    if(isMC)B("candmu", e.candmu);
  }
  double D3(const Float_t* a, const Float_t* b){ return std::sqrt(std::pow(a[0]-b[0],2)+std::pow(a[1]-b[1],2)+std::pow(a[2]-b[2],2)); }
  struct Stat { std::vector<double> v; void Fill(double x){ if(std::isfinite(x))v.push_back(x); }
    void Print(const char* n){ if(v.empty()){ printf("  %-22s vacío\n", n); return; }
      std::sort(v.begin(), v.end()); double s = 0, s2 = 0; for(double x : v){ s += x; s2 += x*x; }
      const double m = s/v.size(), r = std::sqrt(std::max(0., s2/v.size() - m*m));
      auto P = [&](double q){ return v[std::min(v.size()-1, (size_t)(q*v.size()))]; };
      printf("  %-22s n %8zu  media %+8.3f  rms %7.3f  p5 %+8.3f  p25 %+8.3f  p50 %+8.3f  p75 %+8.3f  p95 %+8.3f\n",
             n, v.size(), m, r, P(0.05), P(0.25), P(0.5), P(0.75), P(0.95)); } };
}

int sce_d01g_vs_d01h(const char* gFiles, const char* hFiles, int isMC = 1, double dmax = 40., Long64_t maxEv = -1){
  using namespace sgh;
  TChain* tg = new TChain("ana"); Add(tg, gFiles);
  TChain* th = new TChain("ana"); Add(th, hFiles);
  static Ev g, h;
  Attach(tg, g, isMC); Attach(th, h, isMC);
  // índice de g por clave
  std::map<std::tuple<int,int,int>, Long64_t> idx;
  { TChain* tk = new TChain("ana"); Add(tk, gFiles); tk->SetBranchStatus("*", 0); Int_t r, s, e;
    for(const char* b : {"run", "subrun", "evt"})tk->SetBranchStatus(b, 1);
    tk->SetBranchAddress("run", &r); tk->SetBranchAddress("subrun", &s); tk->SetBranchAddress("evt", &e);
    for(Long64_t i = 0; i < tk->GetEntries(); i++){ tk->GetEntry(i); idx[{r, s, e}] = i; } delete tk; }
  const Long64_t nh = th->GetEntries();
  printf("Eventos: g %zu, h %lld\n", idx.size(), nh);

  // contadores. Nivel máximo: 8 dentro (pop 0), 10 fuera (pop 1). cls: 0 todos, 1 señal (candmu 1-3), 2 fondo
  const int NL = 11;
  long nLev[2][2][3][NL] = {}; // [g/h][pop][cls][nivel >= L]
  long nLevBQ[2][2][3][NL] = {};
  long ncG[2] = {}, ncH[2] = {}, nMatch = 0, nLost[2][3] = {}, nGain[2][3] = {}, popMig[3][3] = {};
  long firstFail[2][NL][NL] = {}; // [pop][nivel g][nivel h] de los emparejados con la misma población
  long levDiffSig[2][3] = {};     // emparejados, misma población: [pop][h < g, =, h > g] solo señal
  long levDiffAll[2][3] = {};
  Stat sLen[2], sPr[2], sFstop[2], sFstart[2], sFmin[2], sVtx[2], sAxis[2], sCos[2], sZs[2], sZe[2], sXs[2], sYs[2], sChi[2], sDedx[2], sQ[2], sDm[2];
  Stat sVert[3];
  long nCommon = 0;
  for(Long64_t ih = 0; ih < nh; ih++){
    if(maxEv > 0 && ih >= maxEv)break;
    th->GetEntry(ih);
    auto it = idx.find({h.run, h.sub, h.evt}); if(it == idx.end())continue;
    tg->GetEntry(it->second); nCommon++;
    if(g.vertex[2] > -900 && h.vertex[2] > -900)for(int k = 0; k < 3; k++)sVert[k].Fill(h.vertex[k] - g.vertex[k]);
    const int ng = std::min(g.ncand, NC), nhc = std::min(h.ncand, NC);
    auto cls = [&](const Ev& e, int i){ if(!isMC)return 0; return (e.candmu[i] >= 1 && e.candmu[i] <= 3) ? 1 : 2; };
    auto count = [&](const Ev& e, int n, int w){ for(int i = 0; i < n; i++){ const int p = e.pop[i]; if(p < 0 || p > 1)continue;
        const int c = cls(e, i); for(int L = 0; L < NL; L++)if(e.level[i] >= L){ nLev[w][p][0][L]++; if(c)nLev[w][p][c][L]++;
          if(e.bqs == 1){ nLevBQ[w][p][0][L]++; if(c)nLevBQ[w][p][c][L]++; } } (w ? ncH : ncG)[p]++; } };
    count(g, ng, 0); count(h, nhc, 1);
    // emparejamiento greedy
    std::vector<std::tuple<double,int,int>> pr;
    for(int i = 0; i < ng; i++)for(int j = 0; j < nhc; j++){
      const double d1 = D3(g.start[i], h.start[j]) + D3(g.stop[i], h.stop[j]);
      const double d2 = D3(g.start[i], h.stop[j]) + D3(g.stop[i], h.start[j]);
      const double d = std::min(d1, d2); if(d < dmax)pr.emplace_back(d, i, j); }
    std::sort(pr.begin(), pr.end());
    std::vector<int> mg(ng, -1), mh(nhc, -1);
    for(auto& [d, i, j] : pr){ if(mg[i] >= 0 || mh[j] >= 0)continue; mg[i] = j; mh[j] = i;
      nMatch++; sDm[0].Fill(d);
      const int pg = g.pop[i], ph = h.pop[j];
      popMig[std::clamp(pg, -1, 1) + 1][std::clamp(ph, -1, 1) + 1]++;
      if(pg != ph || pg < 0 || pg > 1)continue;
      const int p = pg;
      sLen[p].Fill(h.length[j] - g.length[i]); sPr[p].Fill(h.prange[j] - g.prange[i]);
      sFstop[p].Fill(h.fstop[j] - g.fstop[i]); sFstart[p].Fill(h.fstart[j] - g.fstart[i]);
      sFmin[p].Fill(std::min(h.fstop[j], h.fstart[j]) - std::min(g.fstop[i], g.fstart[i]));
      if(g.vtx[i] > -900 && h.vtx[j] > -900)sVtx[p].Fill(h.vtx[j] - g.vtx[i]);
      if(g.axis[i] > -900 && h.axis[j] > -900)sAxis[p].Fill(h.axis[j] - g.axis[i]);
      sCos[p].Fill(h.cosb[j] - g.cosb[i]);
      sXs[p].Fill(h.stop[j][0] - g.stop[i][0]); sYs[p].Fill(h.stop[j][1] - g.stop[i][1]);
      sZe[p].Fill(h.stop[j][2] - g.stop[i][2]); sZs[p].Fill(h.start[j][2] - g.start[i][2]);
      if(g.chi2mu[i] >= 0 && h.chi2mu[j] >= 0)sChi[p].Fill(h.chi2mu[j] - g.chi2mu[i]);
      sDedx[p].Fill(h.dedx[j] - g.dedx[i]); sQ[p].Fill(h.qcal[j] - g.qcal[i]);
      // a ciegas en datos: la ventana de p de rango (último nivel) se junta con el anterior
      const int Lb = isMC ? NL-1 : (p ? 9 : 7);
      const int lg = std::clamp(g.level[i], 0, Lb), lh = std::clamp(h.level[j], 0, Lb);
      firstFail[p][lg][lh]++;
      const int k = lh < lg ? 0 : lh == lg ? 1 : 2; levDiffAll[p][k]++; if(cls(g, i) == 1)levDiffSig[p][k]++;
    }
    for(int i = 0; i < ng; i++)if(mg[i] < 0 && g.pop[i] >= 0 && g.pop[i] <= 1){ nLost[g.pop[i]][0]++; if(isMC)nLost[g.pop[i]][cls(g, i)]++; }
    for(int j = 0; j < nhc; j++)if(mh[j] < 0 && h.pop[j] >= 0 && h.pop[j] <= 1){ nGain[h.pop[j]][0]++; if(isMC)nGain[h.pop[j]][cls(h, j)]++; }
  }
  printf("Eventos comunes: %ld\n", nCommon);
  printf("\n(1) Candidatos: dentro g %ld h %ld (%.3f) | fuera g %ld h %ld (%.3f); emparejados %ld (d < %.0f cm)\n",
         ncG[0], ncH[0], double(ncH[0])/ncG[0], ncG[1], ncH[1], double(ncH[1])/ncG[1], nMatch, dmax);
  for(int p = 0; p < 2; p++)printf("    pop %d: perdidos (solo g) %ld, ganados (solo h) %ld%s\n", p, nLost[p][0], nGain[p][0],
         isMC ? Form("  [señal: perdidos %ld ganados %ld]", nLost[p][1], nGain[p][1]) : "");
  sDm[0].Print("d emparejamiento (cm)");
  printf("    vértice h - g (cm):\n"); sVert[0].Print("x"); sVert[1].Print("y"); sVert[2].Print("z");
  printf("\n(2) Desplazamientos h - g de los emparejados con la misma población\n");
  for(int p = 0; p < 2; p++){
    printf(" pop %d (%s la beam slice)\n", p, p ? "fuera de" : "dentro de");
    sLen[p].Print("length (cm)"); sPr[p].Print("prange (MeV/c)"); sFstop[p].Print("faces_stop (cm)"); sFstart[p].Print("faces_start (cm)");
    sFmin[p].Print("min faces (cm)"); sVtx[p].Print("vtx_min (cm)"); sAxis[p].Print("axis_min (cm)"); sCos[p].Print("cosbeam");
    sXs[p].Print("stop x (cm)"); sYs[p].Print("stop y (cm)"); sZe[p].Print("stop z (cm)"); sZs[p].Print("start z (cm)");
    sChi[p].Print("chi2mu"); sDedx[p].Print("dedx_stop"); sQ[p].Print("qcal_stop");
  }
  printf("\n(3) Migración de población (filas g, columnas h; -1 = otra):\n");
  for(int a = 0; a < 3; a++)printf("    g %+d: %9ld %9ld %9ld\n", a-1, popMig[a][0], popMig[a][1], popMig[a][2]);
  const char* names[2][NL] = {{"todos", "pop", "faces", "vertex", "chi2mu", "dedxstop", "gaps", "michel", "ventana", "", ""},
                              {"todos", "pop", "clearcosmic", "axis", "chi2mu", "dedxstop", "chi2p", "(7)", "gaps", "michel", "ventana"}};
  for(int bq = 0; bq < 2; bq++){
    printf("\n(4%s) Candidatos con nivel >= L, g / h (cociente)%s\n", bq ? "b" : "", bq ? ", eventos con beam_quality_sce" : ", sin cortes del haz");
    auto& N = bq ? nLevBQ : nLev;
    for(int p = 0; p < 2; p++){
      const int Lmax = p ? 10 : 8;
      printf(" pop %d\n", p);
      for(int L = 1; L <= Lmax; L++){
        if(L == Lmax){ printf("    %2d %-12s (a ciegas)\n", L, names[p][L]); continue; }
        printf("    %2d %-12s todos %9ld / %9ld (%.3f)", L, names[p][L], N[0][p][0][L], N[1][p][0][L], N[0][p][0][L] ? double(N[1][p][0][L])/N[0][p][0][L] : 0.);
        if(isMC)printf(" | señal %7ld / %7ld (%.3f) | fondo %9ld / %9ld (%.3f)", N[0][p][1][L], N[1][p][1][L],
                       N[0][p][1][L] ? double(N[1][p][1][L])/N[0][p][1][L] : 0., N[0][p][2][L], N[1][p][2][L],
                       N[0][p][2][L] ? double(N[1][p][2][L])/N[0][p][2][L] : 0.);
        printf("\n");
      }
    }
  }
  printf("\n(5) Nivel g (filas) frente a nivel h (columnas), emparejados con la misma población\n");
  for(int p = 0; p < 2; p++){
    const int Lmax = p ? 10 : 8;
    printf(" pop %d: nivel h <, =, > g: todos %ld %ld %ld%s\n", p, levDiffAll[p][0], levDiffAll[p][1], levDiffAll[p][2],
           isMC ? Form(" | señal %ld %ld %ld", levDiffSig[p][0], levDiffSig[p][1], levDiffSig[p][2]) : "");
    printf("      ");
    for(int b = 1; b <= Lmax; b++)printf(" %8d", b); printf("\n");
    for(int a = 1; a <= Lmax; a++){ printf("    %2d", a); for(int b = 1; b <= Lmax; b++)printf(" %8ld", firstFail[p][a][b]); printf("\n"); }
  }
  return 0;
}
