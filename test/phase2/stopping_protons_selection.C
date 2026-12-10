// Selección de la muestra de control de protones secundarios que paran, corte a corte (10-dic-2026, para la nota técnica):
// para cada corte, la distribución de su variable en las trazas que pasan los cortes anteriores, datos frente a MC apilado por
// categoría true (normalizado al número de trazas de datos), y la tabla de trazas y composición del MC tras cada corte.
// Misma selección que stopping_protons_angle.C (los volcados de dump_stopping_hits.C y, para la rectitud, el árbol xs):
//   1 >= 5 hits de calorimetría        2 extremos a > 10 cm de las caras       3 parada a > 10 cm de los huecos de las APA
//   4 sin hijas                        5 sin Michel                            6 media truncada rr 10-30 cm > tmCut
//   7 parada aislada (dend_stop > 10)  8 recta (cand_hseg_max < hsegMax)       9 pico de Bragg (mediana rr < 2 cm > braggCut)
// El pico de Bragg solo se exige en las rodajas con rr >= 3 cm en el ajuste (stopping_protons_angle.C); aquí se cuenta como
// un corte más para dar la pureza de esas rodajas.
//
//   cd files/minitrees; root -l -b -q 'test/phase2/stopping_protons_selection.C+("data/prot_data_6GeV.root,...",
//       "data/xs_data_6GeV_p00_d01i.root,...", "mc/prot_mc_v100.root,...", "mc/xs_v100to105d01h.root", "figs_stopping_protons/sel")'
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

namespace sps {
  const int kNCut = 10;   // 0 = todos los candidatos del volcado
  const char* kCutName[kNCut] = {"secondary candidates", ">= 5 calorimetry hits", "ends > 10 cm from faces", "stop > 10 cm from APA gaps",
                                 "no daughters", "no Michel electron", "trunc. mean (rr 10-30 cm) > cut", "isolated stop",
                                 "straight track", "Bragg peak"};
  enum { kPStop = 0, kPInt, kMuPi, kOther, kNoTrue, kNCat };
  const char* kCatName[kNCat] = {"stopping p", "interacting p", "#mu / #pi", "other", "no truth"};
  const int kCatCol[kNCat] = {kAzure - 4, kOrange + 1, kGreen + 2, kGray + 1, kGray + 3};
  const int kProtonInelastic = 8;
  int Category(int pdg, int proc){
    if(pdg == 0)return kNoTrue;
    if(pdg == 2212)return proc == kProtonInelastic ? kPInt : kPStop;
    if(std::abs(pdg) == 13 || std::abs(pdg) == 211)return kMuPi;
    return kOther;
  }
  // variable de cada corte (k >= 1) y su histograma
  struct VarDef { const char* title; int nb; double lo, hi; double cutLo, cutHi; };
  VarDef kVar[kNCut] = {{"", 1, 0, 1, 0, 0},
    {"calorimetry hits;tracks", 50, 0, 200, 5, -999}, {"min. distance of the ends to the faces (cm);tracks", 55, -20, 200, 10, -999},
    {"distance of the stop to the nearest APA gap (cm);tracks", 60, 0, 240, 10, -999}, {"daughters;tracks", 6, -0.5, 5.5, -999, 0.5},
    {"Michel hits near the stop + own Michel;tracks", 6, -0.5, 5.5, -999, 0.5},
    {"truncated mean dE/dx, rr 10-30 cm (MeV/cm);tracks", 50, 0, 10, 3.0, -999},
    {"distance to the nearest foreign end (cm);tracks", 50, 0, 50, 10, -999},
    {"largest angle between 3 cm segments (deg);tracks", 45, 0, 45, -999, 10},
    {"median dE/dx at rr < 2 cm (MeV/cm);tracks", 50, 0, 25, 6.0, -999}};

  struct Key { int run, sub, evt, l10; bool operator<(const Key& o) const { return std::tie(run, sub, evt, l10) < std::tie(o.run, o.sub, o.evt, o.l10); } };
  struct Geo { float zs, zp, hseg; };
  TChain* MakeChain(const char* files, const char* tree){
    TChain* c = new TChain(tree); TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)c->Add(((TObjString*)fl->At(i))->GetString());
    delete fl; return c; }
  std::multimap<Key, Geo> LoadXS(const char* file){
    std::multimap<Key, Geo> m;
    TChain* t = MakeChain(file, "ana");
    const int N = 1000; Int_t run, sub, evt, nc; Float_t len[N], st[N][3], sp[N][3], hs[N];
    t->SetBranchStatus("*", 0);
    for(const char* b : {"run", "subrun", "evt", "ncand", "cand_length", "cand_start", "cand_stop", "cand_hseg_max"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt); t->SetBranchAddress("ncand", &nc);
    t->SetBranchAddress("cand_length", len); t->SetBranchAddress("cand_start", st); t->SetBranchAddress("cand_stop", sp); t->SetBranchAddress("cand_hseg_max", hs);
    for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e);
      for(int j = 0; j < std::min(nc, N); j++)m.insert({{run, sub, evt, (int)std::lround(len[j]*100)}, {st[j][2], sp[j][2], hs[j]}}); }
    return m;
  }
  double TruncMean(const std::vector<float>& de, const std::vector<float>& rr){
    std::vector<double> v;
    for(size_t k = 0; k < de.size(); k++)if(de[k] > 0 && de[k] <= 100 && rr[k] >= 10 && rr[k] < 30)v.push_back(de[k]);
    if(v.size() < 5)return -1;
    std::sort(v.begin(), v.end());
    const size_t i0 = size_t(0.1*v.size()), i1 = size_t(0.6*v.size());
    double s = 0; for(size_t i = i0; i < i1; i++)s += v[i];
    return i1 > i0 ? s/(i1 - i0) : -1;
  }

  struct Sample { long n[kNCut] = {0}; long cat[kNCut][kNCat] = {{0}}; TH1D* h[kNCut][kNCat]; };

  void Fill(const char* dump, const char* xs, Sample& s, const char* tag, double tmCut, double hsegMax, double braggCut){
    for(int k = 1; k < kNCut; k++)for(int c = 0; c < kNCat; c++){
      s.h[k][c] = new TH1D(Form("h_%s_%d_%d", tag, k, c), Form(";%s", kVar[k].title), kVar[k].nb, kVar[k].lo, kVar[k].hi); s.h[k][c]->SetDirectory(nullptr); }
    const std::multimap<Key, Geo> geo = LoadXS(xs);
    TChain* t = MakeChain(dump, "trk");
    Int_t run, sub, evt, ndau, ndauTrk, ndauShw, nMichOwn, arNMich[3], tpdg, tproc;
    Float_t dEndStop, length, facesStart, facesStop, zStart, zStop;
    std::vector<float> *dedx = nullptr, *rrStop = nullptr;
    t->SetBranchStatus("*", 0);
    for(const char* b : {"run", "subrun", "evt", "length", "faces_start", "faces_stop", "zstart", "zstop", "dend_stop", "ndau", "ndau_trk",
                         "ndau_shw", "nmichel_own", "ar_nmichel", "truepdg", "trueprocend", "dedx", "rr_stop"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("length", &length); t->SetBranchAddress("faces_start", &facesStart); t->SetBranchAddress("faces_stop", &facesStop);
    t->SetBranchAddress("zstart", &zStart); t->SetBranchAddress("zstop", &zStop); t->SetBranchAddress("dend_stop", &dEndStop);
    t->SetBranchAddress("ndau", &ndau); t->SetBranchAddress("ndau_trk", &ndauTrk); t->SetBranchAddress("ndau_shw", &ndauShw);
    t->SetBranchAddress("nmichel_own", &nMichOwn); t->SetBranchAddress("ar_nmichel", arNMich);
    t->SetBranchAddress("truepdg", &tpdg); t->SetBranchAddress("trueprocend", &tproc);
    t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("rr_stop", &rrStop);
    const bool isMC = TString(tag).BeginsWith("mc");
    for(Long64_t i = 0; i < t->GetEntries(); i++){
      t->GetEntry(i);
      const int c = isMC ? Category(tpdg, tproc) : 0;
      int nGood = 0; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] >= 0)nGood++;
      const double gap = std::min(std::fabs(zStop - 230.), std::fabs(zStop - 462.));
      const double tm = TruncMean(*dedx, *rrStop);
      double hseg = -1;
      auto rg = geo.equal_range({run, sub, evt, (int)std::lround(length*100)});
      for(auto it = rg.first; it != rg.second; ++it){
        const bool same = std::fabs(it->second.zs - zStart) < 0.1 && std::fabs(it->second.zp - zStop) < 0.1;
        const bool swp = std::fabs(it->second.zs - zStop) < 0.1 && std::fabs(it->second.zp - zStart) < 0.1;
        if(same || swp){ hseg = it->second.hseg; break; } }
      std::vector<float> vb; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] < 2)vb.push_back((*dedx)[k]);
      std::sort(vb.begin(), vb.end()); const double bragg = vb.size() >= 2 ? vb[vb.size()/2] : -1;
      const double val[kNCut] = {0, double(nGood), std::min(facesStart, facesStop), gap, double(ndau),
                                 double(arNMich[1] + nMichOwn), tm, dEndStop < 0 ? 49.9 : dEndStop, hseg, bragg};
      const bool pass[kNCut] = {true, nGood >= 5, facesStart > 10 && facesStop > 10, gap > 10, ndau == 0 && ndauTrk == 0 && ndauShw == 0,
                                arNMich[1] == 0 && nMichOwn == 0, tm > tmCut, dEndStop < 0 || dEndStop > 10, hseg >= 0 && hseg < hsegMax,
                                bragg > braggCut};
      for(int k = 0; k < kNCut; k++){
        if(k >= 1)s.h[k][c]->Fill(std::min(kVar[k].hi - 1e-6, std::max(kVar[k].lo + 1e-6, val[k])));
        if(!pass[k])break;
        s.n[k]++; s.cat[k][c]++;
      }
    }
    printf("%s: %ld candidatos, %ld en la muestra final\n", tag, s.n[0], s.n[kNCut - 1]);
  }
}

void stopping_protons_selection(const char* dumpData, const char* xsData, const char* dumpMC, const char* xsMC,
                                const char* figs = "figs_stopping_protons/sel", double tmCut = 3.0, double hsegMax = 10., double braggCut = 6.,
                                const char* label = "6 GeV"){
  using namespace sps;
  gStyle->SetOptStat(0);
  kVar[6].cutLo = tmCut; kVar[8].cutHi = hsegMax; kVar[9].cutLo = braggCut;
  Sample d, m;
  Fill(dumpData, xsData, d, "data", tmCut, hsegMax, braggCut);
  Fill(dumpMC, xsMC, m, "mc", tmCut, hsegMax, braggCut);

  printf("\n%-34s %9s %9s %8s | composición MC (%%):", "corte", "datos", "MC", "datos/MC");
  for(int c = 0; c < kNCat; c++)printf(" %s |", kCatName[c]); printf("\n");
  for(int k = 0; k < kNCut; k++){
    const double r = (m.n[k] > 0) ? (double(d.n[k])/d.n[0])/(double(m.n[k])/m.n[0]) : -1;
    printf("%-34s %9ld %9ld %8.3f |", kCutName[k], d.n[k], m.n[k], r);
    for(int c = 0; c < kNCat; c++)printf(" %6.1f", m.n[k] > 0 ? 100.*m.cat[k][c]/m.n[k] : 0.); printf("\n");
  }
  printf("(datos/MC: fracción que sobrevive desde el primer paso, datos entre MC)\n");

  // figura: una por corte, 3 x 3
  TCanvas cv("cv", "", 1500, 1350); cv.Divide(3, 3);
  for(int k = 1; k < kNCut; k++){
    cv.cd(k); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
    const bool logy = (k == 1 || k == 2 || k == 3 || k == 4 || k == 5 || k == 7);
    if(logy)gPad->SetLogy();
    TH1D* hd = (TH1D*)d.h[k][0]->Clone(Form("hd%d", k)); for(int c = 1; c < kNCat; c++)hd->Add(d.h[k][c]);
    double nm = 0; for(int c = 0; c < kNCat; c++)nm += m.h[k][c]->Integral();
    const double sc = nm > 0 ? hd->Integral()/nm : 1;
    THStack* st = new THStack(Form("st%d", k), Form(";%s", kVar[k].title));
    TLegend* lg = new TLegend(0.55, 0.60, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    lg->AddEntry(hd, "data", "pe");
    for(int c = 0; c < kNCat; c++){ TH1D* h = (TH1D*)m.h[k][c]->Clone(Form("hm%d_%d", k, c)); h->Scale(sc);
      h->SetFillColor(kCatCol[c]); h->SetLineColor(kCatCol[c]); st->Add(h); }   // la señal (p que para) abajo
    for(int c = 0; c < kNCat; c++)lg->AddEntry(st->GetHists()->At(c), kCatName[c], "f");
    st->Draw("hist"); st->SetMaximum((logy ? 5 : 1.35)*std::max(st->GetMaximum(), hd->GetMaximum()));
    if(logy)st->SetMinimum(0.5);
    st->GetXaxis()->SetTitleSize(0.045); st->GetYaxis()->SetTitleSize(0.045);
    hd->SetMarkerStyle(20); hd->SetMarkerSize(0.6); hd->SetLineColor(kBlack); hd->Draw("E1 same");
    for(double xc : {kVar[k].cutLo, kVar[k].cutHi})if(xc > kVar[k].lo && xc < kVar[k].hi){
      TLine* l = new TLine(xc, logy ? 0.5 : 0, xc, st->GetMaximum()); l->SetLineColor(kRed); l->SetLineWidth(2); l->SetLineStyle(2); l->Draw(); }
    lg->Draw();
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.034);
    tt.DrawLatex(0.14, 0.92, Form("#bf{DUNE:ProtoDUNE-SP} %s, cut %d: %s", label, k, kCutName[k]));
  }
  cv.SaveAs(Form("%s.pdf", figs)); cv.SaveAs(Form("%s.png", figs));
}
