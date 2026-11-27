// Nota técnica, sección del BDT (27-nov-2026): distribución del score del BDT final (10 variables) por categoría true,
// para los candidatos dentro de la beam slice con la preselección del entrenamiento (chi2_mu < 20, caras > 10 cm), p de
// rango 150-400 MeV/c, eventos impares (no usados en el entrenamiento). Izquierda: apilada con la señal abajo (escala
// log); derecha: formas normalizadas de la señal B (A + B no A) y de los fondos principales. Línea: el umbral.
//
//   root -l -b -q 'test/phase2/opt_bdt_score.C+("opt_flat3_v100to105d01.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", "figs/sel_bdt_score")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TMVA/Reader.h"
#include <cstdio>

int opt_bdt_score(const char* flat, const char* weights, const char* out, double cut = 0.19){
  gStyle->SetOptStat(0);
  TFile f(flat); TTree* t = (TTree*)f.Get("flat");
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  TMVA::Reader rd("!Color:Silent"); float buf[10]; Float_t v[10], pop, pr, chi2, faces, pdg, ppdg, tproc; Long64_t entry; Int_t cat;
  t->SetBranchStatus("*", 0);
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); t->SetBranchStatus(vs[i], 1); t->SetBranchAddress(vs[i], &v[i]); }
  for(const char* b : {"pop", "prange", "chi2mu", "faces", "entry", "cat", "pdg", "ppdg", "tproc"})t->SetBranchStatus(b, 1);
  t->SetBranchAddress("pop", &pop); t->SetBranchAddress("prange", &pr); t->SetBranchAddress("chi2mu", &chi2); t->SetBranchAddress("faces", &faces);
  t->SetBranchAddress("entry", &entry); t->SetBranchAddress("cat", &cat); t->SetBranchAddress("pdg", &pdg); t->SetBranchAddress("ppdg", &ppdg);
  t->SetBranchAddress("tproc", &tproc);
  rd.BookMVA("BDT", weights);
  // 0 A, 1 B no A, 2 C no B, 3 pi de K->pipi, 4 pi, 5 p, 6 mu, 7 e/gamma, 8 otro
  const char* name[9] = {"signal A", "signal B (not A)", "signal C (not B)", "#pi^{+} of K^{+}#rightarrow#pi^{+}#pi^{0}", "#pi^{#pm}", "p", "#mu (not signal)", "e, #gamma", "other"};
  const int col[9] = {kRed, kRed - 7, kRed - 10, kOrange + 1, kBlue, kGreen + 1, kCyan, kYellow, kGray + 1};
  TH1D* h[9];
  for(int k = 0; k < 9; k++){ h[k] = new TH1D(Form("h%d", k), "", 50, -0.5, 0.5); h[k]->SetFillColor(col[k]); h[k]->SetLineColor(col[k]); }
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(entry % 2 != 1 || (int)pop != 0 || pr < 150 || pr >= 400 || chi2 >= 20 || faces <= 10)continue;
    for(int k = 0; k < 10; k++)buf[k] = v[k];
    const double sc = rd.EvaluateMVA("BDT");
    int k = cat <= 2 ? cat : ((int)pdg == 211 && (int)ppdg == 321 && (int)tproc == 2) ? 3 : cat + 1;
    h[k]->Fill(sc);
  }
  TCanvas cv("cv", "", 1300, 520); cv.Divide(2, 1);
  cv.cd(1); gPad->SetLogy(); gPad->SetLeftMargin(0.13);
  THStack* hs = new THStack("hs", "In the beam slice, 150-400 MeV/c, odd events;BDT score;Candidates");
  for(int k = 0; k < 9; k++)hs->Add(h[k]);
  hs->Draw("hist"); hs->SetMinimum(0.5);
  TLine* l1 = new TLine(cut, 0.5, cut, hs->GetMaximum()); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
  TLegend* lg = new TLegend(0.60, 0.55, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
  for(int k = 0; k < 9; k++)lg->AddEntry(h[k], name[k], "f");
  lg->Draw();
  cv.cd(2); gPad->SetLeftMargin(0.13);
  TH1D* sB = (TH1D*)h[0]->Clone("sB"); sB->Add(h[1]);
  struct S { TH1D* h; const char* n; int c; };
  S shapes[5] = {{sB, "signal B (A + B not A)", kRed}, {h[4], "#pi^{#pm}", kBlue}, {h[5], "p", kGreen + 2}, {h[7], "e, #gamma", kOrange + 2}, {h[3], "#pi^{+} of K#rightarrow#pi#pi", kMagenta}};
  TLegend* lg2 = new TLegend(0.14, 0.65, 0.5, 0.89); lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextSize(0.033);
  double ymax = 0;
  for(auto& x : shapes){ x.h = (TH1D*)x.h->Clone(Form("n_%s", x.h->GetName())); if(x.h->Integral() > 0)x.h->Scale(1./x.h->Integral()); ymax = std::max(ymax, x.h->GetMaximum()); }
  for(int i = 0; i < 5; i++){
    TH1D* x = shapes[i].h; x->SetFillStyle(0); x->SetLineColor(shapes[i].c); x->SetLineWidth(2);
    x->SetTitle("Normalised shapes;BDT score;Fraction of candidates"); x->SetMaximum(1.15*ymax);
    x->Draw(i ? "hist same" : "hist"); lg2->AddEntry(x, shapes[i].n, "l");
  }
  TLine* l2 = new TLine(cut, 0, cut, 1.15*ymax); l2->SetLineStyle(2); l2->SetLineWidth(2); l2->Draw(); lg2->Draw();
  cv.SaveAs(Form("%s.pdf", out)); cv.SaveAs(Form("%s.png", out));
  printf("Candidatos (impares, dentro, 150-400 MeV/c) y fracción por encima de %.2f:\n", cut);
  for(int k = 0; k < 9; k++){ const int b = h[k]->FindBin(cut + 1e-6); printf("  %-45s %7.0f  %5.1f %%\n", name[k], h[k]->Integral(), 100*h[k]->Integral(b, 51)/std::max(1., h[k]->Integral())); }
  return 0;
}
