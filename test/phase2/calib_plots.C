// Figuras para elegir el modelo de la corrección del MC en carga (14-dic-2026). Protones secundarios que paran (árbol de
// calib_flat.C), por intervalo de theta_XZ: datos frente a MC sin corregir, tabla de la d01j (cocientes de MPV,
// dEdxMC_charge.dat del 10-dic) y los modelos 1 y 2 de calib_fit.C (parámetros de calib/fitm<m>_ib<ib>_par.txt; mismas funciones
// y mismos números aleatorios que el ajuste).
//   <out>_dist_q_ib<ib>.png     distribuciones de Q (10^4 e/cm) en seis rodajas de rr (trazas con etiqueta de Bragg)
//   <out>_dist_dedx_ib<ib>.png  lo mismo en dE/dx (cadena de datos, E fijo)
//   <out>_ratios.png            frente a rr y por intervalo: datos/MC de la mediana de Q, del p90 de Q y de la media del dE/dx (< 100)
//   <out>_dedxstop.png          dedx_stop por traza (media del dE/dx a rr < 5 cm), todas las trazas seleccionadas, y cociente
//
//   root -l -b -q 'test/phase2/calib_plots.C+("calib/flat.root", "/ruta/dEdxMC_charge.dat", "calib", "plots/calib_models/cm")'
#include "calib_fit.C"
#include "TCanvas.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <fstream>
#include <sstream>
#include <map>
#include "TObjArray.h"
#include "TObjString.h"

namespace cpl {
  struct OldTable { std::vector<double> q[5], r[5];
    void Read(const char* fn){ std::ifstream in(fn); std::string line;
      while(std::getline(in, line)){ const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
        std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
        if(key == "MIP" || key == "RQ"){ int ib; double x, y; ss >> ib >> x >> y; if(ib >= 0 && ib < 5){ q[ib].push_back(x); r[ib].push_back(y); } } }
      for(int b = 0; b < 5; b++){ std::vector<size_t> o(q[b].size()); for(size_t i = 0; i < o.size(); i++)o[i] = i;
        std::sort(o.begin(), o.end(), [&](size_t i, size_t j){ return q[b][i] < q[b][j]; });
        std::vector<double> q2, r2; for(size_t i : o){ q2.push_back(q[b][i]); r2.push_back(r[b][i]); } q[b] = q2; r[b] = r2; } }
    double RQ(int b, double x) const { const auto& X = q[b]; const auto& Y = r[b]; if(X.empty())return 1;
      if(x <= X.front())return Y.front(); if(x >= X.back())return Y.back();
      const size_t k = std::upper_bound(X.begin(), X.end(), x) - X.begin(); return Y[k-1] + (x - X[k-1])/(X[k] - X[k-1])*(Y[k] - Y[k-1]); } };
  bool ReadPar(const char* fn, std::vector<double>& p){ std::ifstream in(fn); std::string line;
    while(std::getline(in, line)){ if(line.empty() || line[0] == '#')continue; std::istringstream ss(line); int ib; ss >> ib; double v; p.clear(); while(ss >> v)p.push_back(v); return true; }
    return false; }
  const int NV = 5;   // 0 datos, 1 MC sin corregir, 2 tabla d01j, 3 modelo 1, 4 modelo 2
  const char* kName[NV] = {"data", "MC uncorrected", "MC, d01j table (MPV ratios)", "MC, model 1", "MC, model 2 (final)"};
  const int kCol[NV] = {kBlack, kGray + 1, kBlue + 1, kGreen + 2, kRed + 1};
  const int kSty[NV] = {1, 2, 1, 1, 1};
}

// m2prefix / trkSmear / dataScale (14-dic): prefijo de los parámetros del modelo 2 ("fitm2", o "fitm2t" el ajuste final), smearing
// por traza del modelo 1 y 2 ("a,b,c,d,e"; "" = el de la d01j) y escala de la carga de datos por run (dataChargeScale.dat; "" sin ella)
void calib_plots(const char* flat, const char* oldTable, const char* parDir, const char* out, int nw = 2, int seed = 4357,
                 const char* m2prefix = "fitm2", const char* trkSmear = "", const char* dataScale = ""){
  using namespace cf; using namespace cpl;
  const double kTrkD01j[5] = {0.047, 0.043, 0.036, 0.028, 0.028};
  if(trkSmear && trkSmear[0]){ TObjArray* a = TString(trkSmear).Tokenize(","); for(int i = 0; i < 5 && i < a->GetEntries(); i++)kTrk[i] = ((TObjString*)a->At(i))->GetString().Atof(); delete a; }
  std::map<int, std::vector<double>> rsc; double xAn = 358;
  if(dataScale && dataScale[0]){ std::ifstream in(dataScale); std::string line;
    while(std::getline(in, line)){ const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
      std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
      if(key == "XANODE")ss >> xAn; else if(key == "RUN"){ int r; double a, b, dm; ss >> r >> a >> b >> dm; rsc[r] = {a, b, dm}; } } }
  auto DataScale = [&](int r, double x){ auto it = rsc.find(r); if(it == rsc.end())return 1.0; const double d = std::max((xAn - std::fabs(x))/xAn, it->second[2]);
    return std::exp(it->second[0] + it->second[1]*d); };
  gStyle->SetOptStat(0); gStyle->SetTitleFontSize(0.05);
  gSystem->mkdir(gSystem->DirName(out), true);
  OldTable old; old.Read(oldTable);
  std::vector<double> par[2][5];
  for(int m = 0; m < 2; m++)for(int b = 0; b < 5; b++)if(!ReadPar(m == 0 ? Form("%s/fitm1_ib%d_par.txt", parDir, b) : Form("%s/%s_ib%d_par.txt", parDir, m2prefix, b), par[m][b])){ printf("faltan parámetros %d %d\n", m, b); return; }
  // carga, como calib_fit.C (mismo orden de números aleatorios)
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg, run; Float_t rr, q, dedx, xstop;
  t->SetBranchAddress("run", &run); t->SetBranchAddress("xstop", &xstop);
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q); t->SetBranchAddress("dedx", &dedx);
  struct T0 { int s, ib; bool bragg; float ft; std::vector<Hit> h; std::vector<bool> good; };
  std::vector<T0> T; int cur = -1; TRandom3 rnd(seed);
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(trk != cur){ cur = trk; T0 x; x.s = s; x.ib = ib; x.bragg = bragg; x.ft = rnd.Gaus(0, 1); T.push_back(x); }
    if(q <= 0)continue;
    if(s == 0 && !rsc.empty())q /= DataScale(run, xstop);
    Hit h; h.rr = rr; h.q = q; h.g = rnd.Gaus(0, 1); h.x = q; h.r = -1;
    h.l = std::fabs(rnd.Gaus(0, 1)) - kHalfMed;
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
  // carga de cada versión
  auto Version = [&](int v, const T0& tr, const Hit& h)->double{
    if(v <= 1)return h.q;
    gIb = tr.ib;
    if(v == 2){ double x = old.RQ(tr.ib, h.q)*h.q*(1 + kTrkD01j[tr.ib]*tr.ft); x += kHit[tr.ib]*std::min(x, kQMax)*h.g; return std::max(x, 0.01*h.q); }
    gModel = v == 3 ? 1 : 2; return Corr(par[v - 3][tr.ib].data(), h, tr.ft);
  };
  const int NR = kRR.size() - 1;
  // V[v][ib][r]: cargas por rodaja (trazas con etiqueta de Bragg)
  std::vector<std::vector<std::vector<std::vector<float>>>> V(NV, std::vector<std::vector<std::vector<float>>>(5, std::vector<std::vector<float>>(NR)));
  std::vector<std::vector<std::vector<float>>> DS(NV, std::vector<std::vector<float>>(5));   // dedx_stop por traza (todas)
  for(auto& tr : T){
    if(tr.ib < 0 || tr.ib > 4)continue;
    for(int v = 0; v < NV; v++){
      if((v == 0) != (tr.s == 0))continue;
      double su = 0; int n = 0;
      for(size_t k = 0; k < tr.h.size(); k++){
        if(!tr.good[k])continue; const Hit& h = tr.h[k];
        const double qv = Version(v, tr, h);
        if(h.rr < 5){ su += FData(qv); n++; }
        const int r = Bin(kRR, h.rr); if(r >= 0 && tr.bragg)V[v][tr.ib][r].push_back(qv);
      }
      if(n)DS[v][tr.ib].push_back(su/n);
    }
  }
  const char* kAng[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"};
  // (1) y (2) distribuciones
  const int kSl[6][2] = {{2, 4}, {4, 6}, {6, 8}, {9, 12}, {15, 17}, {18, 21}};   // rodajas (índices de kRR) juntadas
  for(int var = 0; var < 2; var++)for(int b = 0; b < 5; b++){
    TCanvas c(Form("c%d%d", var, b), "", 1500, 900); c.Divide(3, 2);
    std::vector<TObject*> keep;
    for(int p = 0; p < 6; p++){
      c.cd(p + 1); gPad->SetLeftMargin(0.13);
      const double lo = kRR[kSl[p][0]], hi = kRR[kSl[p][1]];
      TH1D* h[NV]; double ymax = 0;
      for(int v = 0; v < NV; v++){
        h[v] = var == 0 ? new TH1D(Form("h%d%d%d%d", var, b, p, v), Form("#theta_{XZ} %s#circ, rr %.1f-%.1f cm;Q (10^{4} e/cm);fraction of hits", kAng[b], lo, hi), 80, 0, 45)
                        : new TH1D(Form("h%d%d%d%d", var, b, p, v), Form("#theta_{XZ} %s#circ, rr %.1f-%.1f cm;dE/dx (MeV/cm, data chain);fraction of hits", kAng[b], lo, hi), 80, 0, var == 1 && lo < 2 ? 40 : 25);
        for(int r = kSl[p][0]; r < kSl[p][1]; r++)for(float x : V[v][b][r])h[v]->Fill(var == 0 ? x : FData(x));
        if(h[v]->Integral() > 0)h[v]->Scale(1./h[v]->Integral());
        h[v]->SetLineColor(kCol[v]); h[v]->SetLineStyle(kSty[v]); h[v]->SetLineWidth(v == 0 ? 1 : 2); h[v]->SetMarkerStyle(20); h[v]->SetMarkerSize(0.6);
        ymax = std::max(ymax, h[v]->GetMaximum()); keep.push_back(h[v]);
      }
      h[1]->SetMaximum(1.15*ymax); h[1]->Draw("hist");
      for(int v = 2; v < NV; v++)h[v]->Draw("hist same");
      h[0]->Draw("pe same");
      if(p == 0){ TLegend* lg = new TLegend(0.14, 0.60, 0.55, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
        lg->AddEntry(h[0], kName[0], "pe"); for(int v = 1; v < NV; v++)lg->AddEntry(h[v], kName[v], "l"); lg->Draw(); keep.push_back(lg); }
    }
    c.SaveAs(Form("%s_dist_%s_ib%d.png", out, var == 0 ? "q" : "dedx", b));
    for(auto o : keep)delete o;
  }
  // (3) cocientes frente a rr
  {
    TCanvas c("cr", "", 2000, 1100); c.Divide(5, 3);
    std::vector<TObject*> keep;
    const char* kQt[3] = {"data/MC, median of Q", "data/MC, p90 of Q", "data/MC, mean dE/dx (< 100)"};
    for(int row = 0; row < 3; row++)for(int b = 0; b < 5; b++){
      c.cd(row*5 + b + 1); gPad->SetLogx(); gPad->SetGridy(); gPad->SetLeftMargin(0.14);
      TGraph* g[NV];
      for(int v = 1; v < NV; v++){
        g[v] = new TGraph(); g[v]->SetLineColor(kCol[v]); g[v]->SetMarkerColor(kCol[v]); g[v]->SetLineStyle(kSty[v]); g[v]->SetLineWidth(2); g[v]->SetMarkerStyle(20); g[v]->SetMarkerSize(0.5);
        for(int r = 0; r < NR; r++){
          auto& d = V[0][b][r]; auto& m = V[v][b][r];
          if(d.size() < 200 || m.size() < 200)continue;
          double y;
          if(row < 2){ const double pp = row == 0 ? 0.5 : 0.9; y = Quant(d, pp)/Quant(m, pp); }
          else { double sd = 0, sm = 0; long nd = 0, nm = 0; for(float x : d){ const double e = FData(x); if(e < 100){ sd += e; nd++; } }
            for(float x : m){ const double e = FData(x); if(e < 100){ sm += e; nm++; } } y = (sd/nd)/(sm/nm); }
          g[v]->SetPoint(g[v]->GetN(), 0.5*(kRR[r] + kRR[r + 1]), y);
        }
        keep.push_back(g[v]);
      }
      TH1D* fr = new TH1D(Form("fr%d%d", row, b), Form("#theta_{XZ} %s#circ;residual range (cm);%s", kAng[b], kQt[row]), 10, 0.1, 30); fr->SetMinimum(row == 2 ? 0.75 : 0.80); fr->SetMaximum(row == 2 ? 1.15 : 1.12);
      fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetTitleSize(0.05); fr->Draw(); keep.push_back(fr);
      TLine* l = new TLine(0.1, 1, 30, 1); l->SetLineStyle(3); l->Draw(); keep.push_back(l);
      for(int v = 1; v < NV; v++)g[v]->Draw("lp same");
      if(row == 0 && b == 0){ TLegend* lg = new TLegend(0.16, 0.14, 0.75, 0.42); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
        for(int v = 1; v < NV; v++)lg->AddEntry(g[v], kName[v], "lp"); lg->Draw(); keep.push_back(lg); }
    }
    c.SaveAs(Form("%s_ratios.png", out));
    for(auto o : keep)delete o;
  }
  // (4) dedx_stop por traza
  {
    TCanvas c("cd", "", 2000, 800); c.Divide(5, 2);
    std::vector<TObject*> keep;
    for(int b = 0; b < 5; b++){
      c.cd(b + 1); gPad->SetLeftMargin(0.14);
      TH1D* h[NV]; double ymax = 0;
      for(int v = 0; v < NV; v++){ h[v] = new TH1D(Form("ds%d%d", b, v), Form("#theta_{XZ} %s#circ;dedx_stop (MeV/cm, mean rr < 5 cm);fraction of tracks", kAng[b]), 60, 0, 24);
        for(float x : DS[v][b])h[v]->Fill(x); if(h[v]->Integral() > 0)h[v]->Scale(1./h[v]->Integral());
        h[v]->SetLineColor(kCol[v]); h[v]->SetLineStyle(kSty[v]); h[v]->SetLineWidth(v == 0 ? 1 : 2); h[v]->SetMarkerStyle(20); h[v]->SetMarkerSize(0.6);
        ymax = std::max(ymax, h[v]->GetMaximum()); keep.push_back(h[v]); }
      h[1]->SetMaximum(1.15*ymax); h[1]->Draw("hist"); for(int v = 2; v < NV; v++)h[v]->Draw("hist same"); h[0]->Draw("pe same");
      if(b == 0){ TLegend* lg = new TLegend(0.15, 0.55, 0.60, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
        lg->AddEntry(h[0], kName[0], "pe"); for(int v = 1; v < NV; v++)lg->AddEntry(h[v], kName[v], "l"); lg->Draw(); keep.push_back(lg); }
      c.cd(b + 6); gPad->SetLeftMargin(0.14); gPad->SetGridy();
      for(int v = 1; v < NV; v++){ TH1D* r = (TH1D*)h[0]->Clone(Form("rs%d%d", b, v)); r->Divide(h[v]); r->SetLineColor(kCol[v]); r->SetMarkerColor(kCol[v]);
        r->SetLineStyle(kSty[v]); r->SetMarkerStyle(20); r->SetMarkerSize(0.5); r->GetYaxis()->SetTitle("data / MC"); r->SetMinimum(0); r->SetMaximum(2.5);
        r->GetXaxis()->SetRangeUser(2, 20); r->Draw(v == 1 ? "p" : "p same"); keep.push_back(r); }
      // medias en el título del panel de abajo
      double mean[NV]; for(int v = 0; v < NV; v++){ double su = 0; for(float x : DS[v][b])su += x; mean[v] = su/std::max<size_t>(1, DS[v][b].size()); }
      TLatex* tx = new TLatex(); tx->SetNDC(); tx->SetTextSize(0.033);
      tx->DrawLatex(0.15, 0.93, Form("mean d/MC: unc %.3f  d01j %.3f  m1 %.3f  m2 %.3f", mean[0]/mean[1], mean[0]/mean[2], mean[0]/mean[3], mean[0]/mean[4])); keep.push_back(tx);
    }
    c.SaveAs(Form("%s_dedxstop.png", out));
    for(auto o : keep)delete o;
  }
}
