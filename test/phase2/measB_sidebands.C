// 10-dic-2026: bandas laterales de la medida B a ciegas (haz pi, 6 GeV): espectro del p de rango del candidato antes y después
// del BDT, datos frente al MC apilado por categoría true (señal abajo) y escalado al número de partículas del haz; cociente
// datos/MC antes y después; cociente de la eficiencia del BDT (después/antes, datos sobre MC); composición del MC tras el BDT.
// La ventana de señal (200-250 MeV/c) está vacía en los datos (measB_data.C con blind = 1 y outRoot).
//   root -l -b -q 'measB_sidebands.C("data/measB_spectra_6GeV_d01i_corr.root", "figs/measB_sidebands_6GeV")'
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TLatex.h"
#include <cstdio>

void measB_sidebands(const char* in, const char* out, int rebin = 2){
  gStyle->SetOptStat(0);
  TFile f(in);
  TH1D* nb = (TH1D*)f.Get("nbeam");
  const double sc = nb->GetBinContent(2)/nb->GetBinContent(1);
  const int kNCat = 6;
  const char* cn[kNCat] = {"signal #mu (K^{+}#rightarrow#mu^{+}#nu)", "other #mu", "#pi^{#pm}", "p", "e, #gamma", "other"};
  const int col[kNCat] = {kRed + 1, kOrange + 1, kAzure + 1, kGreen + 2, kGray + 1, kViolet - 4};
  TH1D *d[2], *m[2], *c[2][kNCat];
  const char* tag[2] = {"pre", "bdt"};
  for(int a = 0; a < 2; a++){
    d[a] = (TH1D*)f.Get(Form("data_%s", tag[a]))->Clone(Form("d%d", a)); d[a]->Rebin(rebin);
    m[a] = (TH1D*)f.Get(Form("mc_%s", tag[a]))->Clone(Form("m%d", a)); m[a]->Rebin(rebin); m[a]->Scale(sc);
    for(int k = 0; k < kNCat; k++){ c[a][k] = (TH1D*)f.Get(Form("mc_%s_cat%d", tag[a], k))->Clone(Form("c%d%d", a, k)); c[a][k]->Rebin(rebin); c[a][k]->Scale(sc);
      c[a][k]->SetFillColor(col[k]); c[a][k]->SetLineColor(col[k]); }
  }
  auto Blank = [](TH1D* h){ for(int b = 1; b <= h->GetNbinsX(); b++){ const double lo = h->GetBinLowEdge(b); if(lo + h->GetBinWidth(b) > 200 && lo < 250){ h->SetBinContent(b, 0); h->SetBinError(b, 0); } } };
  TCanvas cv("cv", "", 1500, 1500); cv.Divide(2, 3);
  TLatex tt; tt.SetNDC(); tt.SetTextSize(0.05);
  auto Window = [](double y0, double y1){ TBox* bx = new TBox(200, y0, 250, y1); bx->SetFillColorAlpha(kGray, 0.35); bx->SetLineWidth(0); bx->Draw(); };
  TH1D* r[2];
  for(int a = 0; a < 2; a++){
    cv.cd(1 + a); gPad->SetLeftMargin(0.13);
    THStack* hs = new THStack(Form("hs%d", a), Form(";p_{range}^{#mu} (MeV/c);candidates / %d MeV/c", 5*rebin));
    for(int k = 0; k < kNCat; k++)hs->Add(c[a][k]);
    const double ymax = 1.25*std::max(hs->GetMaximum(), d[a]->GetMaximum());
    hs->SetMaximum(ymax); hs->Draw("hist"); Window(0, ymax);
    d[a]->SetMarkerStyle(20); d[a]->SetMarkerSize(0.8); d[a]->SetLineColor(kBlack);
    TH1D* dd = (TH1D*)d[a]->Clone(Form("dd%d", a)); for(int b = 1; b <= dd->GetNbinsX(); b++)if(dd->GetBinContent(b) <= 0){ dd->SetBinContent(b, -1e9); }
    dd->Draw("E1 same");
    if(a == 0){ TLegend* lg = new TLegend(0.55, 0.50, 0.89, 0.88); lg->AddEntry(dd, "data (window blinded)", "pe");
      for(int k = 0; k < kNCat; k++)lg->AddEntry(c[a][k], cn[k], "f"); lg->SetBorderSize(0); lg->Draw(); }
    tt.DrawLatex(0.14, 0.93, a ? "#bf{after the BDT}, #pi beam, 6 GeV/c" : "#bf{before the BDT}, #pi beam, 6 GeV/c");
    cv.cd(3 + a); gPad->SetLeftMargin(0.13); gPad->SetGridy();
    r[a] = (TH1D*)d[a]->Clone(Form("r%d", a)); r[a]->Divide(m[a]); Blank(r[a]);
    r[a]->SetTitle(";p_{range}^{#mu} (MeV/c);data / MC (per beam particle)");
    r[a]->SetMinimum(a ? 0.6 : 0.85); r[a]->SetMaximum(a ? 1.5 : 1.2); r[a]->Draw("E1");
    Window(r[a]->GetMinimum(), r[a]->GetMaximum());
    TLine* l = new TLine(r[a]->GetXaxis()->GetXmin(), 1, r[a]->GetXaxis()->GetXmax(), 1); l->SetLineStyle(2); l->Draw();
    printf("%s del BDT, datos/MC por intervalo:", a ? "después" : "antes");
    for(int b = 1; b <= r[a]->GetNbinsX(); b++)if(r[a]->GetBinContent(b) > 0)printf(" %.0f:%.3f+-%.3f", r[a]->GetBinLowEdge(b), r[a]->GetBinContent(b), r[a]->GetBinError(b));
    printf("\n");
  }
  // eficiencia del BDT (después/antes), datos sobre MC
  cv.cd(5); gPad->SetLeftMargin(0.13); gPad->SetGridy();
  TH1D* e = (TH1D*)r[1]->Clone("e"); e->Divide(r[0]); Blank(e);
  e->SetTitle(";p_{range}^{#mu} (MeV/c);BDT efficiency, data / MC"); e->SetMinimum(0.6); e->SetMaximum(1.5); e->Draw("E1");
  Window(0.6, 1.5); TLine* l = new TLine(e->GetXaxis()->GetXmin(), 1, e->GetXaxis()->GetXmax(), 1); l->SetLineStyle(2); l->Draw();
  printf("eficiencia del BDT, datos/MC:");
  for(int b = 1; b <= e->GetNbinsX(); b++)if(e->GetBinContent(b) > 0)printf(" %.0f:%.3f+-%.3f", e->GetBinLowEdge(b), e->GetBinContent(b), e->GetBinError(b));
  printf("\n");
  // composición del MC tras el BDT (fracción por categoría)
  cv.cd(6); gPad->SetLeftMargin(0.13);
  THStack* hf = new THStack("hf", ";p_{range}^{#mu} (MeV/c);fraction of MC candidates after the BDT");
  TH1D* tot = (TH1D*)m[1]->Clone("tot");
  printf("composición del MC tras el BDT (%%):\n");
  for(int k = 0; k < kNCat; k++){ TH1D* h = (TH1D*)c[1][k]->Clone(Form("f%d", k)); h->Divide(tot); hf->Add(h); }
  for(int b = 1; b <= tot->GetNbinsX(); b++){ printf("   %3.0f:", tot->GetBinLowEdge(b)); for(int k = 0; k < kNCat; k++)printf(" %5.1f", 100*c[1][k]->GetBinContent(b)/std::max(1e-9, tot->GetBinContent(b))); printf("\n"); }
  hf->SetMaximum(1); hf->Draw("hist");
  cv.Print(Form("%s.pdf", out)); cv.Print(Form("%s.png", out));
}
