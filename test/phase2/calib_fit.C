// Ajuste regularizado de la corrección del MC en carga (14-dic-2026), sobre el árbol plano de calib_flat.C (protones secundarios
// que paran, 6 GeV). Sustituye a la tabla de cocientes de MPV (export_rQ_table.C) tras el diagnóstico de calib_quant.C /
// calib_iter.C: (1) la carga de datos se satura en el pico de Bragg (rr < 1,5 cm, dE/dx > ~14 MeV/cm) y la tabla no lo tenía;
// (2) por debajo, el factor es la diferencia de recombinación datos/simulación más un término de respuesta del detector con el
// ángulo; (3) la diferencia no es función de la Q del hit sino de la densidad de ionización local.
//
// Modelo por hit del MC (intervalo ib de theta_XZ de la traza):
//   X   = Q~ = mediana de la Q del hit y de sus +-nw vecinos a lo largo de la traza (densidad local; el orden por rr solo
//         sirve para encontrar los vecinos)
//   X'  = A(X) X,  A = interpolación lineal en X de nodos (X_MIP fijo al ancla de la MIP; nodos libres en kKnots), constante
//         fuera
//   Q'  = A(X) Sat(X') Q f_traza + N(0, k_hit a_ib min(Q', QMAX)),  Sat(x) = (1 + (x/Q_s)^n)^(-1/n),  f_traza = 1 + N(0, sigma_ib)
// Parámetros por intervalo: los nodos de A, Q_s, n y k_hit. Se minimiza la suma, en todas las rodajas de rr con estadística, de
// w_p ln(Q_p,datos / Q_p,MC corregido)^2 para los cuantiles p = 10, 25, 50, 75, 90 % (w = 0,5 en 10 y 90 %: el bulto de
// trazas mal identificadas pesa en las colas). Números aleatorios fijos por hit y por traza.
//
//   root -l -b -q 'test/phase2/calib_fit.C+("calib/flat.root", "calib/fit")'
#include "TFile.h"
#include "TObjString.h"
#include "TObjArray.h"
#include <map>
#include <sstream>
#include <fstream>
#include "TTree.h"
#include "TRandom3.h"
#include "TString.h"
#include "TMinuit.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace cf {
  const double kE = 0.525;
  double FData(double q){
    const double kRho = 1.38877, kW = 23.6e-6, b = 0.212/(kRho*kE);
    const double d0 = (std::exp(b*kW*q*1e4) - 0.93)/b, u = 0.93 + 0.212*d0/(kRho*kE);
    if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195;
  }
  const std::vector<double> kRR = {0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};
  int Bin(const std::vector<double>& b, double x){ for(size_t i = 0; i + 1 < b.size(); i++)if(x >= b[i] && x < b[i + 1])return i; return -1; }
  double Quant(std::vector<float>& v, double p){ if(v.empty())return -1; const size_t k = std::min(v.size() - 1, size_t(p*v.size())); std::nth_element(v.begin(), v.begin() + k, v.end()); return v[k]; }
  struct Hit { float rr, q, x, g, l; int r; };
  // ancla de la MIP (dEdxMC_charge.dat, decisión del usuario: dE/dx datos/MC = 1,00 en la MIP): X y A por intervalo
  const double kMipX[5] = {7.9672, 7.9844, 7.6348, 6.9384, 5.9332}, kMipA[5] = {1.01014, 1.01022, 1.00866, 1.00523, 0.99931};
  double kTrk[5] = {0.047, 0.043, 0.036, 0.028, 0.028};   // smearing por traza; calib_fit(..., trk) lo cambia (14-dic)
  const double kHit[5] = {0.0317, 0.0349, 0.0381, 0.0468, 0.0468}, kQMax = 16;
  const std::vector<double> kKnots = {11, 14, 17, 20, 23};
  // gModel = 0: A = nodos libres (más el ancla de la MIP); gModel = 1: A = Rrec(X) (c0 + c1 (X - X_MIP)), con Rrec = cociente de
  // carga entre la recombinación de datos (0,92 / 0,195, C 0,995) y la de la simulación (0,93 / 0,212) al mismo dE/dx verdadero
  // (dE/dx = la cadena del MC de X), y c0 fijado por el ancla de la MIP
  int gModel = 0;
  // gModel = 3: como 2, pero la saturación solo sobre el núcleo: Q' = A [Sat(A X) X + (Q - X)] f_traza (...)
  // gModel = 2: como 1 y además una fluctuación por hit asimétrica, Q' *= 1 + t_L L con L = |N(0,1)| - mediana (0,6745): los datos
  // son más anchos que el MC sobre todo en el "hombro" alto (p90-p95 de Q/mediana 3-7 % por encima; p98-p99,5 igual: no es una
  // cola de Landau, la probamos y el ajuste la dejó en 0); la media de cada rodaja entra en el chi2
  const double kHalfMed = 0.67449;
  double gWMean = 0;                  // peso del término de la media en el chi2
  double FMC(double q){ const double kRho = 1.38877, kWi = 23.6e-6, b = 0.212/(kRho*kE); return (std::exp(b*kWi*q*1e4) - 0.93)/b; }
  double FDataInv(double de){ double lo = 0.1, hi = 80; for(int i = 0; i < 60; i++){ const double m = 0.5*(lo + hi); if(FData(m) < de)lo = m; else hi = m; } return 0.5*(lo + hi); }
  std::vector<double> gRx, gRy;   // tabla de Rrec
  double Rrec(double x){ if(gRx.empty()){ for(double q = 3; q <= 60; q += 0.25){ gRx.push_back(q); gRy.push_back(FDataInv(FMC(q))/q); } }
    if(x <= gRx.front())return gRy.front(); if(x >= gRx.back())return gRy.back();
    const size_t k = std::upper_bound(gRx.begin(), gRx.end(), x) - gRx.begin();
    return gRy[k-1] + (x - gRx[k-1])/(gRx[k] - gRx[k-1])*(gRy[k] - gRy[k-1]); }
  const int kNP = 6;
  const double kP[kNP] = {0.10, 0.25, 0.50, 0.75, 0.90, 0.95}, kW[kNP] = {0.5, 1, 1, 1, 0.5, 0.5};

  // muestra de un intervalo
  int gIb = 0;
  std::vector<Hit> gMC; std::vector<float> gFt; std::vector<int> gTrkOf;   // hits del MC, f de su traza
  std::vector<std::vector<float>> gD;      // datos por rodaja
  std::vector<double> gDq[6];              // cuantiles de datos por rodaja
  std::vector<double> gDMean;              // media del dE/dx (< 100) de datos por rodaja
  std::vector<int> gUse;                   // rodajas usadas
  int gNPar = 0;

  double A(const double* p, double x){
    if(gModel >= 1){ const double c0 = kMipA[gIb]/Rrec(kMipX[gIb]); return Rrec(x)*(c0 + p[0]*(x - kMipX[gIb])); }
    // nodos: (kMipX, kMipA) fijo + (kKnots[i], p[i])
    std::vector<double> X = {kMipX[gIb]}, Y = {kMipA[gIb]};
    for(size_t i = 0; i < kKnots.size(); i++){ X.push_back(kKnots[i]); Y.push_back(p[i]); }
    if(x <= X.front())return Y.front(); if(x >= X.back())return Y.back();
    const size_t k = std::upper_bound(X.begin(), X.end(), x) - X.begin();
    return Y[k-1] + (x - X[k-1])/(X[k] - X[k-1])*(Y[k] - Y[k-1]);
  }
  double Sat(double x, double qs, double n){ return std::pow(1 + std::pow(x/qs, n), -1./n); }
  double Corr(const double* p, const Hit& h, float ft){
    const size_t K = gModel >= 1 ? 1 : kKnots.size(); const double qs = p[K], n = p[K + 1], kh = p[K + 2];
    const double a = A(p, h.x);
    // gModel 3: la saturación actúa sobre el núcleo (la mediana local X) y se conserva la fluctuación del hit (Q - X)
    double v = gModel == 3 ? a*(Sat(a*h.x, qs, n)*h.x + (h.q - h.x))*(1 + kTrk[gIb]*ft) : a*Sat(a*h.x, qs, n)*h.q*(1 + kTrk[gIb]*ft);
    if(gModel >= 2)v *= 1 + p[K + 3]*h.l;
    v += kh*kHit[gIb]*std::min(v, kQMax)*h.g; return std::max(v, 0.01*h.q);
  }
  std::vector<std::vector<float>> gC;
  double Chi2(const double* p, bool print = false){
    for(auto& v : gC)v.clear();
    for(size_t i = 0; i < gMC.size(); i++)gC[gMC[i].r].push_back(Corr(p, gMC[i], gFt[gTrkOf[i]]));
    double c = 0;
    for(int r : gUse){
      double qc[kNP]; for(int k = 0; k < kNP; k++){ qc[k] = Quant(gC[r], kP[k]); const double l = std::log(gDq[k][r]/qc[k]); c += kW[k]*l*l; }
      if(gWMean > 0){ double sc = 0; long nc = 0; for(float y : gC[r]){ const double d = FData(y); if(d < 100){ sc += d; nc++; } }
        const double l = std::log(gDMean[r]/(sc/std::max(1L, nc))); c += gWMean*l*l; }
      if(print){
        // media del dE/dx (cadena de datos) con los hits de dE/dx < 100 (como GooddEdx), datos / MC corregido
        double sd = 0, sc = 0; long nd = 0, nc = 0;
        for(float y : gD[r]){ const double d = FData(y); if(d < 100){ sd += d; nd++; } }
        for(float y : gC[r]){ const double d = FData(y); if(d < 100){ sc += d; nc++; } }
        printf("  %5.2f-%5.2f  %7zu / %7zu |  %.3f %.3f %.3f %.3f %.3f |      %.3f %.3f %.3f |      %.3f | media dE/dx %.2f / %.2f = %.3f\n", kRR[r], kRR[r + 1], gD[r].size(), gC[r].size(),
                      gDq[0][r]/qc[0], gDq[1][r]/qc[1], gDq[2][r]/qc[2], gDq[3][r]/qc[3], gDq[4][r]/qc[4],
                      FData(gDq[0][r])/FData(qc[0]), FData(gDq[2][r])/FData(qc[2]), FData(gDq[4][r])/FData(qc[4]), (gDq[4][r] - gDq[0][r])/(qc[4] - qc[0]),
                      sd/std::max(1L, nd), sc/std::max(1L, nc), (sd/std::max(1L, nd))/(sc/std::max(1L, nc)));
      }
    }
    return c;
  }
  void Fcn(int&, double*, double& f, double* p, int){ f = 1e4*Chi2(p); }
}

// trk (14-dic): smearing por traza de los cinco intervalos, "a,b,c,d,e" ("" = el de la tabla de la d01j); dataScale: escala de la
// carga de datos por run y deriva (calib_runscale.C), aplicada a los datos antes del ajuste ("" = sin ella)
void calib_fit(const char* flat, const char* outBase, int nw = 2, int ibOnly = -1, double rrMin = 0.0, int model = 0, double wMean = 0, int seed = 4357,
               const char* trkSmear = "", const char* dataScale = ""){
  using namespace cf;
  if(trkSmear && trkSmear[0]){ TObjArray* a = TString(trkSmear).Tokenize(","); for(int i = 0; i < 5 && i < a->GetEntries(); i++)kTrk[i] = ((TObjString*)a->At(i))->GetString().Atof(); delete a; }
  printf("smearing por traza: %.4f %.4f %.4f %.4f %.4f\n", kTrk[0], kTrk[1], kTrk[2], kTrk[3], kTrk[4]);
  std::map<int, std::vector<double>> rsc; double xAn = 358;
  if(dataScale && dataScale[0]){ std::ifstream in(dataScale); std::string line;
    while(std::getline(in, line)){ const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
      std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
      if(key == "XANODE")ss >> xAn; else if(key == "RUN"){ int r; double a, b, dm; ss >> r >> a >> b >> dm; rsc[r] = {a, b, dm}; } }
    printf("escala de datos: %zu runs de %s\n", rsc.size(), dataScale); }
  auto DataScale = [&](int r, double x){ auto it = rsc.find(r); if(it == rsc.end())return 1.0; const double d = std::max((xAn - std::fabs(x))/xAn, it->second[2]);
    return std::exp(it->second[0] + it->second[1]*d); };
  gModel = model; gWMean = wMean;
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg, run; Float_t rr, q, dedx, xstop;
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q); t->SetBranchAddress("dedx", &dedx);
  t->SetBranchAddress("run", &run); t->SetBranchAddress("xstop", &xstop);
  // por traza: hits ordenados por rr, Q~ de vecinos
  struct T0 { int s, ib; bool bragg; float ft; std::vector<Hit> h; std::vector<bool> good; };
  std::vector<T0> T; int cur = -1; TRandom3 rnd(seed);
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(trk != cur){ cur = trk; T0 x; x.s = s; x.ib = ib; x.bragg = bragg; x.ft = rnd.Gaus(0, 1); T.push_back(x); }
    if(q <= 0)continue;
    if(s == 0 && !rsc.empty())q /= DataScale(run, xstop);
    Hit h; h.rr = rr; h.q = q; h.g = rnd.Gaus(0, 1); h.x = q; h.r = -1;
    h.l = std::fabs(rnd.Gaus(0, 1)) - kHalfMed;   // fluctuación asimétrica acotada (semi-normal) con mediana 0: el "hombro" alto
    T.back().h.push_back(h); T.back().good.push_back(dedx > 0 && dedx <= 100 && rr >= 0);
  }
  for(auto& tr : T){
    std::vector<size_t> o(tr.h.size()); for(size_t i = 0; i < o.size(); i++)o[i] = i;
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b){ return tr.h[a].rr < tr.h[b].rr; });
    std::vector<Hit> h2; std::vector<bool> g2; for(size_t i : o){ h2.push_back(tr.h[i]); g2.push_back(tr.good[i]); } tr.h = h2; tr.good = g2;
    const int n = tr.h.size();
    for(int k = 0; k < n; k++){ std::vector<float> w; for(int j = std::max(0, k - nw); j <= std::min(n - 1, k + nw); j++)w.push_back(tr.h[j].q);
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); tr.h[k].x = w[w.size()/2]; }
  }
  const int NR = kRR.size() - 1;
  FILE* fo = fopen(Form("%s_par.txt", outBase), "w");
  fprintf(fo, "# calib_fit.C: model %d, nw %d, rrMin %.2f, trk %.4f %.4f %.4f %.4f %.4f, dataScale %s. ib, ", model, nw, rrMin, kTrk[0], kTrk[1], kTrk[2], kTrk[3], kTrk[4], dataScale && dataScale[0] ? dataScale : "-");
  if(model >= 1)fprintf(fo, "c1, Q_s, n, k_hit%s (wMean %.1f)\n", model >= 2 ? ", t_L" : "", wMean); else { fprintf(fo, "nodos de A en X ="); for(double k : kKnots)fprintf(fo, " %.0f", k); fprintf(fo, ", Q_s, n, k_hit\n"); }
  for(int b = 0; b < 5; b++){
    if(ibOnly >= 0 && b != ibOnly)continue;
    gIb = b; gMC.clear(); gFt.clear(); gTrkOf.clear(); gD.assign(NR, {}); gC.assign(NR, {});
    for(auto& tr : T){
      if(tr.ib != b || !tr.bragg)continue;
      if(tr.s == 1){ gFt.push_back(tr.ft); }
      for(size_t k = 0; k < tr.h.size(); k++){
        if(!tr.good[k])continue; const int r = Bin(kRR, tr.h[k].rr); if(r < 0)continue;
        if(tr.s == 0)gD[r].push_back(tr.h[k].q);
        else { Hit h = tr.h[k]; h.r = r; gMC.push_back(h); gTrkOf.push_back(gFt.size() - 1); }
      }
    }
    std::vector<int> nMC(NR, 0); for(auto& h : gMC)nMC[h.r]++;
    gUse.clear(); for(int k = 0; k < kNP; k++)gDq[k].assign(NR, -1); gDMean.assign(NR, -1);
    for(int r = 0; r < NR; r++){ double sd = 0; long nd = 0; for(float y : gD[r]){ const double d = FData(y); if(d < 100){ sd += d; nd++; } } gDMean[r] = nd ? sd/nd : -1; }
    for(int r = 0; r < NR; r++)if(gD[r].size() >= 300 && nMC[r] >= 300 && kRR[r] >= rrMin){ gUse.push_back(r); for(int k = 0; k < kNP; k++)gDq[k][r] = Quant(gD[r], kP[k]); }
    const size_t K = gModel >= 1 ? 1 : kKnots.size(); gNPar = K + 3 + (gModel >= 2 ? 1 : 0);
    TMinuit m(gNPar); m.SetPrintLevel(-1); m.SetFCN(Fcn); int ierr;
    if(gModel >= 1)m.mnparm(0, "c1", 0.0, 0.001, -0.05, 0.05, ierr);
    else for(size_t i = 0; i < K; i++)m.mnparm(i, Form("A%zu", i), 1.03, 0.01, 0.8, 1.3, ierr);
    m.mnparm(K, "Qs", 27, 0.5, 15, 60, ierr); m.mnparm(K + 1, "n", 8, 1, 1.5, 80, ierr); m.mnparm(K + 2, "khit", 1.0, 0.1, 0, 4, ierr);
    if(gModel >= 2)m.mnparm(K + 3, "tL", 0.02, 0.005, 0, 0.3, ierr);
    double arg[2] = {4000, 0.1}; m.mnexcm("SIMPLEX", arg, 2, ierr); m.mnexcm("SIMPLEX", arg, 2, ierr); m.mnexcm("MIGRAD", arg, 2, ierr);
    double p[16], e[16]; for(int i = 0; i < gNPar; i++)m.GetParameter(i, p[i], e[i]);
    printf("\n=== theta_XZ intervalo %d: %zu hits de MC, %zu rodajas; chi2 = %.5f\n  A:", b, gMC.size(), gUse.size(), Chi2(p));
    printf(" (MIP %.2f, %.4f)", kMipX[b], kMipA[b]);
    if(gModel >= 1)printf(" Rrec x (c0 = %.4f + c1 = %.5f (X - X_MIP))", kMipA[b]/Rrec(kMipX[b]), p[0]); else for(size_t i = 0; i < K; i++)printf(" (%.0f, %.4f)", kKnots[i], p[i]);
    printf("  Q_s = %.2f, n = %.2f, k_hit = %.3f%s\n", p[K], p[K + 1], p[K + 2], gModel >= 2 ? Form(", t_L = %.4f", p[K + 3]) : "");
    printf("  factor total A*Sat frente a X:"); for(double x : {8., 12., 16., 20., 22., 24., 26., 28., 30., 34.}){ printf(" %.0f:%.3f", x, A(p, x)*Sat(A(p, x)*x, p[K], p[K + 1])); } printf("\n");
    printf("  rr (cm)      hits d / MC  |  Q d/corr: p10   p25   p50   p75   p90 | dE/dx d/corr: p10   p50   p90 | ancho p10-p90 d/corr\n");
    Chi2(p, true);
    fprintf(fo, "%d", b); for(int i = 0; i < gNPar; i++)fprintf(fo, " %.5f", p[i]); fprintf(fo, "\n"); fflush(fo);
    // dedx_stop por traza (todas las trazas del intervalo, sin etiqueta): media de FData a rr < 5 cm
    std::vector<float> v[3];
    for(auto& tr : T){ if(tr.ib != b)continue; double s0 = 0, s1 = 0; int n = 0;
      for(size_t k = 0; k < tr.h.size(); k++){ if(!tr.good[k] || tr.h[k].rr >= 5)continue; s0 += FData(tr.h[k].q); if(tr.s == 1)s1 += FData(Corr(p, tr.h[k], tr.ft)); n++; }
      if(!n)continue; if(tr.s == 0)v[0].push_back(s0/n); else { v[1].push_back(s0/n); v[2].push_back(s1/n); } }
    double mm[3], md[3]; for(int k = 0; k < 3; k++){ double su = 0; for(float y : v[k])su += y; mm[k] = su/std::max<size_t>(1, v[k].size()); md[k] = Quant(v[k], 0.5); }
    printf("  dedx_stop (todas las trazas): media datos %.3f, MC %.3f, MC corregido %.3f (d/corr %.3f); mediana %.3f %.3f %.3f (d/corr %.3f)\n",
           mm[0], mm[1], mm[2], mm[0]/mm[2], md[0], md[1], md[2], md[0]/md[2]);
  }
  fclose(fo);
}
