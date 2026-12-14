// Corrección del MC en carga deducida sin ajustes, por iteración sobre las medianas de las rodajas de rr (14-dic-2026), con el
// árbol plano de calib_flat.C (protones secundarios que paran, 6 GeV).
//
// Modelo (por hit del MC, intervalo ib de theta_XZ de la traza):
//   Q' = S_ib(X) * Q * f_traza + N(0, a_ib * min(Q', QMAX)),   f_traza = 1 + N(0, sigma_traza,ib)
// X = argumento del mapa: mode 0 = la Q del propio hit (como dEdxMCCorrection); mode 1 = Q~, mediana de la Q del hit y de sus
// vecinos a lo largo de la traza (+-nw hits ordenados por rango residual, solo para encontrar los vecinos), estimador local de la
// densidad de ionización con menos fluctuación de Landau (la saturación de la carga de datos en el pico de Bragg depende de la
// densidad verdadera, no de la Q fluctuada del hit; y el último hit, con pitch parcial, tiene Q baja aunque la densidad sea alta).
// S_ib = interpolación lineal en X de puntos (X_r, S_r), uno por rodaja de rr: X_r = mediana de X en el MC de la rodaja,
// S_r se actualiza en cada iteración con mediana(Q datos)/mediana(Q' MC). Constante fuera. Números aleatorios fijos por hit y
// por traza (los mismos en cada iteración). Hits de trazas con etiqueta de Bragg en todas las rodajas (braggAll) o solo rr >= 3.
//
// Salida: tabla de cierre (cuantiles 10/25/50/75/90 de Q y del dE/dx con la cadena de datos, datos/MC corregido), dedx_stop por
// traza (media a rr < 5 cm), y los puntos de S por intervalo (fichero de texto en el formato de dEdxMC_charge.dat, con ARG).
//
//   root -l -b -q 'test/phase2/calib_iter.C+("calib/flat.root", "calib/iter_m1", 1)'
#include "TFile.h"
#include "TTree.h"
#include "TRandom3.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace ci {
  const double kE = 0.525;
  double FData(double q){
    const double kRho = 1.38877, kW = 23.6e-6, b = 0.212/(kRho*kE);
    const double d0 = (std::exp(b*kW*q*1e4) - 0.93)/b, u = 0.93 + 0.212*d0/(kRho*kE);
    if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195;
  }
  const std::vector<double> kRR = {0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};
  int Bin(const std::vector<double>& b, double x){ for(size_t i = 0; i + 1 < b.size(); i++)if(x >= b[i] && x < b[i + 1])return i; return -1; }
  double Quant(std::vector<float> v, double p){ if(v.empty())return -1; const size_t k = std::min(v.size() - 1, size_t(p*v.size())); std::nth_element(v.begin(), v.begin() + k, v.end()); return v[k]; }
  struct Hit { float rr, q, x, g; bool good; };
  struct Trk { int s, ib; bool bragg; float ft; std::vector<Hit> h; };
  // valores actuales de dEdxMC_charge.dat
  const double kTrk[5] = {0.047, 0.043, 0.036, 0.028, 0.028}, kHit[5] = {0.0317, 0.0349, 0.0381, 0.0468, 0.0468}, kQMax = 16;
  struct Map { std::vector<double> x, s;
    double Eval(double v) const { if(x.empty())return 1; if(v <= x.front())return s.front(); if(v >= x.back())return s.back();
      const size_t k = std::upper_bound(x.begin(), x.end(), v) - x.begin(); return s[k-1] + (v - x[k-1])/(x[k] - x[k-1])*(s[k] - s[k-1]); } };
}

void calib_iter(const char* flat, const char* outBase, int mode = 1, int nw = 2, bool braggAll = true, int nIter = 6,
                double trkScale = 1, double hitScale = 1, int seed = 4357){
  using namespace ci;
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg; Float_t rr, q, dedx;
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q); t->SetBranchAddress("dedx", &dedx);
  std::vector<Trk> T; int cur = -1;
  TRandom3 rnd(seed);
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(trk != cur){ cur = trk; Trk x; x.s = s; x.ib = ib; x.bragg = bragg; x.ft = rnd.Gaus(0, 1); T.push_back(x); }
    if(q <= 0)continue;
    Hit h; h.rr = rr; h.q = q; h.good = dedx > 0 && dedx <= 100 && rr >= 0; h.g = rnd.Gaus(0, 1); h.x = q;
    T.back().h.push_back(h);
  }
  // argumento del mapa: Q~ = mediana de la Q de los hits vecinos (ordenados por rr; todos los hits con carga)
  for(auto& tr : T){
    std::sort(tr.h.begin(), tr.h.end(), [](const Hit& a, const Hit& b){ return a.rr < b.rr; });
    if(mode == 1){
      const int n = tr.h.size();
      for(int k = 0; k < n; k++){ std::vector<float> w; for(int j = std::max(0, k - nw); j <= std::min(n - 1, k + nw); j++)w.push_back(tr.h[j].q);
        std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); tr.h[k].x = w[w.size()/2]; }
    }
  }
  printf("Trazas: %zu; argumento del mapa: %s; Bragg %s; smearing por traza x%.2f, por hit x%.2f\n", T.size(),
         mode == 1 ? Form("mediana de +-%d hits vecinos", nw) : "Q del hit", braggAll ? "en todas las rodajas" : "rr >= 3", trkScale, hitScale);
  const int NR = kRR.size() - 1;
  auto use = [&](const Trk& tr, const Hit& h){ return h.good && tr.ib >= 0 && tr.ib < 5 && (h.rr < 3 && !braggAll ? true : tr.bragg); };
  // datos por rodaja
  std::vector<std::vector<std::vector<float>>> D(5, std::vector<std::vector<float>>(NR)), XM(5, std::vector<std::vector<float>>(NR));
  for(auto& tr : T)for(auto& h : tr.h){ if(!use(tr, h))continue; const int r = Bin(kRR, h.rr); if(r < 0)continue;
    if(tr.s == 0)D[tr.ib][r].push_back(h.q); else XM[tr.ib][r].push_back(h.x); }
  Map M[5];
  for(int b = 0; b < 5; b++){
    for(int r = 0; r < NR; r++)if(XM[b][r].size() >= 200 && D[b][r].size() >= 200){ M[b].x.push_back(Quant(XM[b][r], 0.5)); M[b].s.push_back(1.0); }
    // puntos ordenados en X (si dos rodajas dan el mismo X, se quedan las dos: la iteración dirá si son compatibles)
    std::vector<size_t> idx(M[b].x.size()); for(size_t i = 0; i < idx.size(); i++)idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](size_t i, size_t j){ return M[b].x[i] < M[b].x[j]; });
    Map m2; for(size_t i : idx){ m2.x.push_back(M[b].x[i]); m2.s.push_back(1.0); } M[b] = m2;
  }
  auto qcorr = [&](const Trk& tr, const Hit& h){
    double v = M[tr.ib].Eval(h.x)*h.q*(1 + trkScale*kTrk[tr.ib]*tr.ft);
    v += hitScale*kHit[tr.ib]*std::min(v, kQMax)*h.g; return std::max(v, 0.01*h.q); };
  // iteración: S en el X de cada rodaja *= mediana datos / mediana MC corregido
  for(int it = 0; it < nIter; it++){
    std::vector<std::vector<std::vector<float>>> C(5, std::vector<std::vector<float>>(NR));
    for(auto& tr : T)if(tr.s == 1)for(auto& h : tr.h){ if(!use(tr, h))continue; const int r = Bin(kRR, h.rr); if(r >= 0)C[tr.ib][r].push_back(qcorr(tr, h)); }
    double maxdev = 0;
    for(int b = 0; b < 5; b++){
      std::vector<double> xs, rs;
      for(int r = 0; r < NR; r++){ if(XM[b][r].size() < 200 || D[b][r].size() < 200)continue;
        xs.push_back(Quant(XM[b][r], 0.5)); rs.push_back(Quant(D[b][r], 0.5)/Quant(C[b][r], 0.5)); }
      for(size_t i = 0; i < xs.size(); i++){ maxdev = std::max(maxdev, std::fabs(rs[i] - 1));
        for(size_t k = 0; k < M[b].x.size(); k++)if(M[b].x[k] == xs[i]){ M[b].s[k] *= rs[i]; break; } }
    }
    printf("  iteración %d: máxima desviación de la mediana %.4f\n", it, maxdev);
  }
  // cierre
  const double P[5] = {0.10, 0.25, 0.50, 0.75, 0.90};
  std::vector<std::vector<std::vector<float>>> C(5, std::vector<std::vector<float>>(NR)), U(5, std::vector<std::vector<float>>(NR));
  for(auto& tr : T)if(tr.s == 1)for(auto& h : tr.h){ if(!use(tr, h))continue; const int r = Bin(kRR, h.rr); if(r >= 0){ C[tr.ib][r].push_back(qcorr(tr, h)); U[tr.ib][r].push_back(h.q); } }
  FILE* fo = fopen(Form("%s_map.txt", outBase), "w");
  fprintf(fo, "# calib_iter.C: mode %d (%s), nw %d, braggAll %d, trkScale %.2f, hitScale %.2f\n# ib X S\n", mode, mode == 1 ? "Q~ mediana de vecinos" : "Q del hit", nw, braggAll, trkScale, hitScale);
  for(int b = 0; b < 5; b++){
    printf("\n=== theta_XZ intervalo %d: mapa S(X) y cierre (datos / MC corregido)\n  S:", b);
    for(size_t k = 0; k < M[b].x.size(); k++){ printf(" (%.2f, %.3f)", M[b].x[k], M[b].s[k]); fprintf(fo, "MAP %d %.4f %.5f\n", b, M[b].x[k], M[b].s[k]); }
    printf("\n  rr (cm)      Q d/corr: p10   p25   p50   p75   p90 | dE/dx d/corr: p10   p50   p90 | ancho p10-p90 d/corr | (sin corregir p50)\n");
    for(int r = 0; r < NR; r++){
      if(D[b][r].size() < 200 || C[b][r].size() < 200)continue;
      double qd[5], qc[5]; for(int k = 0; k < 5; k++){ qd[k] = Quant(D[b][r], P[k]); qc[k] = Quant(C[b][r], P[k]); }
      printf("  %5.2f-%5.2f       %.3f %.3f %.3f %.3f %.3f |      %.3f %.3f %.3f |      %.3f | (%.3f)\n", kRR[r], kRR[r + 1],
             qd[0]/qc[0], qd[1]/qc[1], qd[2]/qc[2], qd[3]/qc[3], qd[4]/qc[4], FData(qd[0])/FData(qc[0]), FData(qd[2])/FData(qc[2]), FData(qd[4])/FData(qc[4]),
             (qd[4] - qd[0])/(qc[4] - qc[0]), qd[2]/Quant(U[b][r], 0.5));
    }
  }
  fclose(fo);
  // dedx_stop por traza (media de FData a rr < 5 con hits válidos), todas las trazas (como el candidato: sin etiqueta)
  printf("\n=== dedx_stop por traza (media a rr < 5 cm), todas las trazas seleccionadas: datos / MC sin corregir / MC corregido\n");
  printf("  ib   trazas d / MC | media d  MC  corr | mediana d  MC  corr | media d/corr  mediana d/corr\n");
  for(int b = 0; b < 5; b++){
    std::vector<float> v[3];
    for(auto& tr : T){ if(tr.ib != b)continue; double s0 = 0, s1 = 0; int n = 0;
      for(auto& h : tr.h){ if(!h.good || h.rr >= 5)continue; s0 += FData(h.q); if(tr.s == 1)s1 += FData(qcorr(tr, h)); n++; }
      if(!n)continue; if(tr.s == 0)v[0].push_back(s0/n); else { v[1].push_back(s0/n); v[2].push_back(s1/n); } }
    double m[3], md[3]; for(int k = 0; k < 3; k++){ double su = 0; for(float y : v[k])su += y; m[k] = su/std::max<size_t>(1, v[k].size()); md[k] = Quant(v[k], 0.5); }
    printf("  %d  %6zu / %6zu | %.3f %.3f %.3f | %.3f %.3f %.3f | %.3f %.3f\n", b, v[0].size(), v[1].size(), m[0], m[1], m[2], md[0], md[1], md[2], m[0]/m[2], md[0]/md[2]);
  }
}
