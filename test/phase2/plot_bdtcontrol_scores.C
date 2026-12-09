// Salida del BDT en las muestras de control a cada energía (9-dic-2026): rejilla 2 x 3 (cósmicos y protones que paran;
// 3, 6 y 7 GeV), MC apilado por la partícula true (la categoría mayoritaria abajo) normalizado al número de candidatos de
// datos, datos en puntos, y debajo el cociente datos/MC. Lee los .root de dataMC_bdtcontrol.C.
//
//   root -l -b -q 'test/phase2/plot_bdtcontrol_scores.C+("figs_bdtcontrol/bdtctl", "plots/bdtcontrol/bdt_scores")'
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include <algorithm>

void plot_bdtcontrol_scores(const char* in = "figs_bdtcontrol/bdtctl", const char* out = "bdt_scores", double cut = 0.18){
  gStyle->SetOptStat(0);
  const int E[3] = {3, 6, 7};
  const char* sn[2] = {"cos", "prot"};
  const char* st[2] = {"stopping cosmic #mu", "stopping secondary p"};
  const char* cname[5] = {"p", "#mu", "#pi^{#pm}", "e, #gamma", "other"};
  const int order[2][5] = {{1, 0, 2, 3, 4}, {0, 1, 2, 3, 4}};
  TCanvas cv("cv", "", 2100, 1300);
  for(int s = 0; s < 2; s++)for(int ie = 0; ie < 3; ie++){
    TFile* f = TFile::Open(Form("%s_%dGeV.root", in, E[ie]));
    TH1D* hd = (TH1D*)f->Get(Form("d_%s_bdt", sn[s]));
    THStack* hs = new THStack(Form("hs%d%d", s, ie), "");
    TH1D* tot = nullptr; TH1D* hc[5];
    for(int ic = 0; ic < 5; ic++){ const int c = order[s][ic];
      hc[c] = (TH1D*)f->Get(Form("m_%s_bdt_%d_n", sn[s], c)); hs->Add(hc[c]);
      if(!tot){ tot = (TH1D*)hc[c]->Clone(Form("tot%d%d", s, ie)); tot->SetDirectory(0); } else tot->Add(hc[c]); }
    // paneles: arriba la distribución, abajo el cociente
    const double w = 1./3, h = 0.5, x0 = ie*w, y0 = (1 - s)*h;
    cv.cd();
    TPad* p1 = new TPad(Form("p1_%d%d", s, ie), "", x0, y0 + 0.30*h, x0 + w, y0 + h);
    TPad* p2 = new TPad(Form("p2_%d%d", s, ie), "", x0, y0, x0 + w, y0 + 0.30*h);
    p1->SetBottomMargin(0.02); p1->SetLeftMargin(0.14); p1->SetRightMargin(0.03); p1->SetLogy(); p1->SetTopMargin(0.10);
    p2->SetTopMargin(0.03); p2->SetBottomMargin(0.32); p2->SetLeftMargin(0.14); p2->SetRightMargin(0.03); p2->SetGridy();
    p1->Draw(); p2->Draw();
    p1->cd();
    hs->Draw("hist");
    hs->SetMinimum(0.5); hs->SetMaximum(8*std::max(hs->GetMaximum(), hd->GetMaximum()));
    hs->GetYaxis()->SetTitle("Candidates"); hs->GetYaxis()->SetTitleSize(0.055); hs->GetYaxis()->SetLabelSize(0.05);
    hs->GetYaxis()->SetTitleOffset(1.2); hs->GetXaxis()->SetLabelSize(0);
    hd->SetMarkerStyle(20); hd->SetMarkerSize(0.8); hd->SetLineColor(kBlack); hd->Draw("E1 same");
    TLine* lc = new TLine(cut, 0.5, cut, hs->GetMaximum()/8); lc->SetLineStyle(2); lc->SetLineWidth(2); lc->SetLineColor(kRed); lc->Draw();
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.06);
    tt.DrawLatex(0.15, 0.92, Form("#bf{%d GeV}, %s", E[ie], st[s]));
    // fracción sobre el corte (con el mismo umbral para las dos mitades: orientativa)
    const int bc = hd->FindBin(cut + 1e-6);
    const double fD = hd->Integral(bc, hd->GetNbinsX())/hd->Integral(), fM = tot->Integral(bc, tot->GetNbinsX())/tot->Integral();
    tt.SetTextSize(0.05); tt.DrawLatex(0.17, 0.82, Form("data %.0f, MC norm. to data", hd->Integral()));
    tt.DrawLatex(0.17, 0.75, Form("> %.2f: data/MC %.2f", cut, fD/fM));
    if(ie == 0){ TLegend* lg = new TLegend(0.83, 0.50, 0.97, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
      lg->AddEntry(hd, "Data", "lep"); for(int ic = 4; ic >= 0; ic--)lg->AddEntry(hc[order[s][ic]], cname[order[s][ic]], "f"); lg->Draw(); }
    gPad->RedrawAxis();
    p2->cd();
    TH1D* r = (TH1D*)hd->Clone(Form("r%d%d", s, ie)); r->SetDirectory(0); r->Divide(tot);
    r->SetMinimum(0.6); r->SetMaximum(1.6); r->SetTitle("");
    r->GetXaxis()->SetTitle("BDT score"); r->GetXaxis()->SetTitleSize(0.13); r->GetXaxis()->SetLabelSize(0.11); r->GetXaxis()->SetTitleOffset(1.0);
    r->GetYaxis()->SetTitle("data/MC"); r->GetYaxis()->SetTitleSize(0.12); r->GetYaxis()->SetLabelSize(0.10); r->GetYaxis()->SetTitleOffset(0.5);
    r->GetYaxis()->SetNdivisions(505);
    r->Draw("E1");
    TLine* l1 = new TLine(r->GetXaxis()->GetXmin(), 1, r->GetXaxis()->GetXmax(), 1); l1->SetLineStyle(2); l1->Draw();
    TLine* lc2 = new TLine(cut, 0.6, cut, 1.6); lc2->SetLineStyle(2); lc2->SetLineWidth(2); lc2->SetLineColor(kRed); lc2->Draw();
  }
  cv.SaveAs(Form("%s.png", out)); cv.SaveAs(Form("%s.pdf", out));
}
