// Ancla de la MIP de la corrección del MC en CARGA (10-dic-2026), para dEdxMCCorrection (líneas MIP de dEdxMC_charge.dat):
// muones cósmicos que paran con T0 (volcado dump_stopping_hits.C sample 1: clearcosmic, T0, chi2_mu en [0, 20)), hits del plano
// de colección con rango residual desde la parada en [rrMin, rrMax) (zona MIP; por defecto 30-150 cm), Q = dQdx/C_cal en
// 10^4 e/cm (C_cal 1.038e-3 datos, 1.0156e-3 MC), por intervalo de theta_XZ de la cuerda primer-último hit. Ajuste
// Landau(x)Gauss alrededor del pico; MPV = par[1] (MPV de la Landau, como en stopping_protons_angle.C). Escribe las líneas
// "MIP ib Q_MC r_Q" listas para dEdxMC_charge.dat (Q_MC = MPV del MC, r_Q = MPV datos/MC); cruce: cociente de medianas.
// Cortes: parada en x < 0 (xNeg, como cosmic_anchor_t0.C), caras de la parada > 10 cm.
//   root -l -b -q 'test/phase2/cosmic_anchor_q.C+("mc/cos_t0_mc_v100.root", "data/cos_t0_data_6GeV.root")'
#include "TChain.h"
#include "TF1.h"
#include "TH1D.h"
#include "TMath.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace caq {
  double LanGau(double* x, double* p){
    // p[0] anchura de la Landau, p[1] MPV de la Landau, p[2] área, p[3] sigma de la Gauss
    const double np = 100, sc = 5;
    const double xlow = x[0] - sc*p[3], xupp = x[0] + sc*p[3], step = (xupp - xlow)/np;
    double sum = 0;
    for(int i = 1; i <= np/2; i++){
      double xx = xlow + (i - .5)*step; sum += TMath::Landau(xx, p[1], p[0])/p[0]*TMath::Gaus(x[0], xx, p[3]);
      xx = xupp - (i - .5)*step;        sum += TMath::Landau(xx, p[1], p[0])/p[0]*TMath::Gaus(x[0], xx, p[3]);
    }
    return p[2]*step*sum/std::sqrt(2*M_PI)/p[3];
  }
  double Median(std::vector<double> v){ if(v.empty())return -1; std::sort(v.begin(), v.end()); return v[v.size()/2]; }
}

void cosmic_anchor_q(const char* mcFiles, const char* dataFiles, double rrMin = 30, double rrMax = 150, bool xNeg = true){
  using namespace caq;
  const double kAB[6] = {0, 15, 30, 45, 60, 90};
  std::vector<double> q[2][5]; long ntrk[2][5] = {{0}};
  for(int side = 0; side < 2; side++){
    TChain t("trk"); TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    const double qScale = 1e-4/(side ? 1.038e-3 : 1.0156e-3);
    std::vector<float> *dqdx = nullptr, *rrs = nullptr, *hx = nullptr, *hz = nullptr;
    Float_t xStop, facesStop, t0;
    t.SetBranchAddress("dqdx", &dqdx); t.SetBranchAddress("rr_stop", &rrs); t.SetBranchAddress("hx", &hx); t.SetBranchAddress("hz", &hz);
    t.SetBranchAddress("xstop", &xStop); t.SetBranchAddress("faces_stop", &facesStop); t.SetBranchAddress("t0", &t0);
    for(Long64_t i = 0; i < t.GetEntries(); i++){
      t.GetEntry(i);
      if(t0 < -900 || facesStop <= 10 || (xNeg && xStop >= 0) || dqdx->size() < 10)continue;
      const size_t n = hx->size() - 1;
      const double th = std::atan2(std::fabs((*hx)[n] - (*hx)[0]), std::fabs((*hz)[n] - (*hz)[0]))*180/M_PI;
      int ib = 4; for(int k = 0; k < 5; k++)if(th >= kAB[k] && th < kAB[k+1]){ ib = k; break; }
      int nh = 0;
      for(size_t k = 0; k < dqdx->size(); k++){
        const double r = (*rrs)[k]; if(r < rrMin || r >= rrMax || (*dqdx)[k] <= 0)continue;
        q[side][ib].push_back((*dqdx)[k]*qScale); nh++;
      }
      if(nh)ntrk[side][ib]++;
    }
  }
  printf("Ancla de la MIP en carga: cósmicos con T0 que paran, rr %.0f-%.0f cm%s\n", rrMin, rrMax, xNeg ? ", parada en x < 0" : "");
  printf(" ib  theta_XZ | trazas MC/datos | MPV MC +- e | MPV datos +- e | r_Q = datos/MC +- e | medianas d/MC\n");
  double mpv[2][5], emp[2][5];
  for(int ib = 0; ib < 5; ib++){
    for(int side = 0; side < 2; side++){
      mpv[side][ib] = -1; emp[side][ib] = 0;
      if(q[side][ib].size() < 200)continue;
      TH1D h(Form("h%d%d", side, ib), "", 200, 0, 20);
      for(double v : q[side][ib])h.Fill(v);
      const double pk = h.GetBinCenter(h.GetMaximumBin());
      TF1 f(Form("f%d%d", side, ib), LanGau, 0.6*pk, 1.6*pk, 4);
      f.SetParameters(0.05*pk, pk, h.Integral("width"), 0.08*pk);
      f.SetParLimits(0, 0.005*pk, 0.5*pk); f.SetParLimits(3, 0.005*pk, 0.5*pk);
      h.Fit(&f, "QNRL");
      mpv[side][ib] = f.GetParameter(1); emp[side][ib] = f.GetParError(1);
    }
    const double r = mpv[0][ib] > 0 && mpv[1][ib] > 0 ? mpv[1][ib]/mpv[0][ib] : -1;
    const double er = r > 0 ? r*std::hypot(emp[0][ib]/mpv[0][ib], emp[1][ib]/mpv[1][ib]) : 0;
    const double md = Median(q[0][ib]) > 0 ? Median(q[1][ib])/Median(q[0][ib]) : -1;
    printf(" %d  %2.0f-%2.0f    | %6ld / %6ld | %6.3f +- %.3f | %6.3f +- %.3f | %.4f +- %.4f | %.4f\n", ib, kAB[ib], kAB[ib+1], ntrk[0][ib], ntrk[1][ib],
      mpv[0][ib], emp[0][ib], mpv[1][ib], emp[1][ib], r, er, md);
  }
  printf("Líneas para dEdxMC_charge.dat (sustituyen a las MIP provisionales):\n");
  for(int ib = 0; ib < 5; ib++)if(mpv[0][ib] > 0 && mpv[1][ib] > 0)printf("MIP %d %.4f %.5f\n", ib, mpv[0][ib], mpv[1][ib]/mpv[0][ib]);
}
