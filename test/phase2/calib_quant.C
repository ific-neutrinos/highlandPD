// Diagnóstico de la corrección del MC en carga SIN ajustes (14-dic-2026), sobre el árbol de calib_flat.C.
//
// Tres versiones de cada hit: datos, MC sin corregir y MC corregido con una tabla en el formato de dEdxMCCorrection
// (r_Q(Q, theta_XZ) interpolado y constante fuera, f_traza = 1 + N(0, sigma_traza), smearing N(0, a min(Q', QMAX)); mismo
// algoritmo que dEdxMCCorrection::Factor). El dE/dx de las tres se calcula con LA MISMA función de la carga, la cadena de datos
// con E fijo (FData de stopping_protons_angle.C): si la carga casa, el dE/dx casa.
//
// (1) Cuantiles (10, 25, 50, 75, 90 %) de Q por intervalo de theta_XZ y rodaja de rr (desde rr = 0) y cociente datos/MC.
// (2) Localidad: en cada rodaja, pares de cuantiles (Q_MC, Q_datos) de 5 a 95 %; si la diferencia es función solo de Q, los
//     pares de todas las rodajas caen en una curva. Se guardan como TGraph por intervalo (q_pairs_<ib>).
// (3) dedx_stop por traza (MEDIA del dE/dx de los hits con rr < 5 cm y dE/dx válido, como muCandUtils::EndsdEdx): media,
//     mediana y cuantiles de la distribución por intervalo.
// Hits: rr >= 3 solo de trazas con etiqueta de Bragg (como la medida de r_Q); rr < 3 de todas (opción braggAll = true: todas
// las rodajas con la etiqueta). mcTrue = true: en el MC solo protones que paran de verdad (tpdg 2212, tproc != 8).
//
//   root -l -b -q 'test/phase2/calib_quant.C+("calib/flat.root", "../../src/pdCorrections/data/dEdxMC_charge.dat", "calib/quant")'
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace cq {
  const double kE = 0.525;
  double FData(double q){
    const double kRho = 1.38877, kW = 23.6e-6, b = 0.212/(kRho*kE);
    const double d0 = (std::exp(b*kW*q*1e4) - 0.93)/b, u = 0.93 + 0.212*d0/(kRho*kE);
    if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195;
  }

  struct Table {
    std::vector<double> angles, trk, hit; double qmax = 16; std::vector<std::vector<double>> q, r; bool ok = false;
    bool Read(const char* fn){
      std::ifstream in(fn); if(!in)return false;
      std::string line; std::vector<std::vector<std::pair<double,double>>> pts;
      while(std::getline(in, line)){
        const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
        std::istringstream ss(line); std::string key; if(!(ss >> key))continue; double v;
        if(key == "ANGLES"){ while(ss >> v)angles.push_back(v); pts.resize(angles.size() - 1); }
        else if(key == "TRKSMEAR"){ while(ss >> v)trk.push_back(v); }
        else if(key == "HITSMEAR"){ while(ss >> v)hit.push_back(v); }
        else if(key == "HITQMAX")ss >> qmax;
        else if(key == "MIP" || key == "RQ"){ int ib; double x, y; ss >> ib >> x >> y; pts[ib].push_back({x, y}); }
      }
      q.resize(pts.size()); r.resize(pts.size());
      for(size_t ib = 0; ib < pts.size(); ib++){ std::sort(pts[ib].begin(), pts[ib].end()); for(auto& p : pts[ib]){ q[ib].push_back(p.first); r[ib].push_back(p.second); } }
      ok = !pts.empty(); return ok;
    }
    double RQ(int ib, double x) const {
      const auto& X = q[ib]; const auto& Y = r[ib];
      if(X.empty())return 1; if(x <= X.front())return Y.front(); if(x >= X.back())return Y.back();
      const size_t k = std::upper_bound(X.begin(), X.end(), x) - X.begin();
      return Y[k-1] + (x - X[k-1])/(X[k] - X[k-1])*(Y[k] - Y[k-1]);
    }
  };

  const std::vector<double> kRR = {0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};
  int Bin(const std::vector<double>& b, double x){ for(size_t i = 0; i + 1 < b.size(); i++)if(x >= b[i] && x < b[i + 1])return i; return -1; }
  double Quant(std::vector<float>& v, double p){ if(v.empty())return -1; const size_t k = std::min(v.size() - 1, size_t(p*v.size())); std::nth_element(v.begin(), v.begin() + k, v.end()); return v[k]; }
}

void calib_quant(const char* flat, const char* table, const char* outBase, bool braggAll = false, bool mcTrue = false, int seed = 4357){
  using namespace cq;
  Table tab; if(!tab.Read(table)){ printf("No puedo leer la tabla %s\n", table); return; }
  const int NB = tab.angles.size() - 1, NR = kRR.size() - 1;
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg, tpdg, tproc; Float_t rr, q, dedx;
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("tpdg", &tpdg); t->SetBranchAddress("tproc", &tproc); t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q);
  t->SetBranchAddress("dedx", &dedx);
  // v[k][ib][ir]: k = 0 datos, 1 MC, 2 MC corregido; carga
  std::vector<std::vector<std::vector<std::vector<float>>>> v(3, std::vector<std::vector<std::vector<float>>>(NB, std::vector<std::vector<float>>(NR)));
  // dedx_stop por traza
  std::vector<std::vector<std::vector<float>>> ds(3, std::vector<std::vector<float>>(NB));
  // comprobación: dE/dx guardado de datos frente a FData(q)
  double sumRatio = 0, sumRatio2 = 0; long nRatio = 0;
  TRandom3 rnd(seed);
  int curTrk = -1, curS = -1, curIb = -1; double fTrack = 1; double sd[3] = {0, 0, 0}; int nd = 0; bool curOK = false;
  auto flush = [&](){ if(curTrk >= 0 && curOK && nd > 0 && curIb >= 0){ if(curS == 0)ds[0][curIb].push_back(sd[0]/nd); else { ds[1][curIb].push_back(sd[1]/nd); ds[2][curIb].push_back(sd[2]/nd); } } };
  const Long64_t N = t->GetEntries();
  for(Long64_t i = 0; i < N; i++){
    t->GetEntry(i);
    if(trk != curTrk){
      flush();
      curTrk = trk; curS = s; curIb = ib; sd[0] = sd[1] = sd[2] = 0; nd = 0;
      curOK = !(s == 1 && mcTrue && !(tpdg == 2212 && tproc != 8));
      fTrack = (s == 1 && ib >= 0) ? 1 + rnd.Gaus(0, tab.trk[ib]) : 1;
    }
    if(!curOK || ib < 0 || q <= 0)continue;
    // versión corregida del MC (como dEdxMCCorrection::Factor)
    double qc = q;
    if(s == 1){ qc = tab.RQ(ib, q)*q*fTrack; qc += rnd.Gaus(0, tab.hit[ib]*std::min(qc, tab.qmax)); qc = std::max(qc, 0.01*q); }
    const bool good = dedx > 0 && dedx <= 100 && rr >= 0;   // GooddEdx
    if(good && rr < 5){
      if(s == 0){ sd[0] += FData(q); nd++; }
      else { sd[1] += FData(q); sd[2] += FData(qc); nd++; }
    }
    if(s == 0 && good && rr > 3 && rr < 30){ const double x = dedx/FData(q); sumRatio += x; sumRatio2 += x*x; nRatio++; }
    if(!good)continue;
    const int ir = Bin(kRR, rr); if(ir < 0)continue;
    if((braggAll || rr >= 3) && !bragg)continue;
    if(s == 0)v[0][ib][ir].push_back(q);
    else { v[1][ib][ir].push_back(q); v[2][ib][ir].push_back(qc); }
  }
  flush();
  {
    const double m = sumRatio/nRatio;
    printf("Comprobación: dE/dx guardado de datos / FData(q) en rr 3-30: media %.4f, RMS %.4f (%ld hits; FData con E = %.3f fijo)\n",
           m, std::sqrt(sumRatio2/nRatio - m*m), nRatio, kE);
  }
  printf("Tabla %s; Bragg %s; MC %s\n", table, braggAll ? "en todas las rodajas" : "en rr >= 3", mcTrue ? "solo protones que paran (verdad)" : "todo");

  const double P[5] = {0.10, 0.25, 0.50, 0.75, 0.90};
  TFile fo(Form("%s.root", outBase), "RECREATE");
  for(int b = 0; b < NB; b++){
    printf("\n=== theta_XZ [%.0f, %.0f): cuantiles de Q (10^4 e/cm) y cocientes datos/MC; a la derecha, el mismo cociente en dE/dx (FData)\n", tab.angles[b], tab.angles[b + 1]);
    printf("  rr (cm)    hits d / MC  |   Q datos p10 p25 p50 p75 p90          | d/MC sin corr: p10  p25  p50  p75  p90 | d/MC corr: p10  p25  p50  p75  p90 | dE/dx d/MC corr: p10  p50  p90\n");
    TGraph* gp = new TGraph(); gp->SetName(Form("q_pairs_%d", b));
    TGraph* gpr = new TGraph(); gpr->SetName(Form("q_pairs_rr_%d", b));
    for(int r = 0; r < NR; r++){
      auto& d = v[0][b][r]; auto& m = v[1][b][r]; auto& c = v[2][b][r];
      if(d.size() < 200 || m.size() < 200){ printf("  %4.1f-%4.1f   %6zu / %6zu   (pocos)\n", kRR[r], kRR[r + 1], d.size(), m.size()); continue; }
      double qd[5], qm[5], qc[5];
      for(int k = 0; k < 5; k++){ qd[k] = Quant(d, P[k]); qm[k] = Quant(m, P[k]); qc[k] = Quant(c, P[k]); }
      printf("  %4.1f-%4.1f %7zu / %6zu | %6.2f %6.2f %6.2f %6.2f %6.2f | %.3f %.3f %.3f %.3f %.3f | %.3f %.3f %.3f %.3f %.3f | %.3f %.3f %.3f\n",
             kRR[r], kRR[r + 1], d.size(), m.size(), qd[0], qd[1], qd[2], qd[3], qd[4],
             qd[0]/qm[0], qd[1]/qm[1], qd[2]/qm[2], qd[3]/qm[3], qd[4]/qm[4],
             qd[0]/qc[0], qd[1]/qc[1], qd[2]/qc[2], qd[3]/qc[3], qd[4]/qc[4],
             FData(qd[0])/FData(qc[0]), FData(qd[2])/FData(qc[2]), FData(qd[4])/FData(qc[4]));
      for(int k = 1; k < 20; k++){ const double p = 0.05*k; const double xm = Quant(m, p), xd = Quant(d, p);
        gp->SetPoint(gp->GetN(), xm, xd/xm); gpr->SetPoint(gpr->GetN(), xm, 0.5*(kRR[r] + kRR[r + 1])); }
    }
    gp->Write(); gpr->Write();
  }
  printf("\n=== dedx_stop por traza (media del dE/dx a rr < 5 cm, FData de la carga), datos / MC sin corregir / MC corregido\n");
  printf("  theta_XZ   trazas d / MC | media: d  MC  corr | mediana: d  MC  corr | p90: d  MC  corr | media d/corr, mediana d/corr\n");
  for(int b = 0; b < NB; b++){
    double mean[3], med[3], p90[3];
    for(int k = 0; k < 3; k++){ auto& x = ds[k][b]; double su = 0; for(float y : x)su += y; mean[k] = x.empty() ? -1 : su/x.size(); med[k] = Quant(x, 0.5); p90[k] = Quant(x, 0.9); }
    printf("  [%2.0f,%2.0f)  %6zu / %6zu | %.3f %.3f %.3f | %.3f %.3f %.3f | %.3f %.3f %.3f | %.3f %.3f\n", tab.angles[b], tab.angles[b + 1],
           ds[0][b].size(), ds[1][b].size(), mean[0], mean[1], mean[2], med[0], med[1], med[2], p90[0], p90[1], p90[2], mean[0]/mean[2], med[0]/med[2]);
    for(int k = 0; k < 3; k++){ TH1D h(Form("dstop_%d_%d", k, b), ";dedx_stop (MeV/cm);tracks", 120, 0, 30); for(float y : ds[k][b])h.Fill(y); h.Write(); }
  }
  fo.Close();
}
