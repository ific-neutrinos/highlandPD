// Figuras de la selección del haz para la nota técnica (2-dic-2026), capítulo 5:
//  (1) beam_class: las dos variables de la clase del primario de la beam slice (grupo e/mu/pi, beam slice, calidad SCE),
//      por partícula true del haz: puntuación EM de la CNN (corte 0,8) y z del final empalmado (beam_reach; corte 550 cm).
//  (2) beam_slice_mom: fracción de pi+ con beam slice frente al momento true, a 6 y 7 GeV, todos los eventos y con menos de
//      50 candidatos; y candidatos por evento de los pi+ de 6,25-6,75 GeV/c en las dos muestras.
//
//   root -l -b -q 'test/phase2/technote_beam_figs.C+("xs_v106to109d01f.root", "xs_7GeV_0_d01f.root", "figs/")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TGraphAsymmErrors.h"
#include <string>

void technote_beam_figs(const char* f6, const char* f7, const char* outDir = "figs/"){
  gStyle->SetOptStat(0);
  // ---- (1) variables de la clase del primario
  { TFile f(f6); TTree* t = (TTree*)f.Get("ana");
    const char* base = "beam_truespecies == 0 && hasslice && beam_quality_sce == 1";
    const char* sp[3] = {"beam_truepdg == 211", "beam_truepdg == -13", "beam_truepdg == -11"};
    const char* nm[3] = {"#pi^{+}", "#mu^{+}", "e^{+}"};
    const int col[3] = {kAzure + 2, kOrange + 7, kGreen + 2};
    TCanvas c("c1", "", 1300, 520); c.Divide(2, 1);
    TH1D* hc[3]; TH1D* hz[3];
    for(int i = 0; i < 3; i++){
      hc[i] = new TH1D(Form("hc%d", i), ";EM score of the CNN (primary of the beam slice);fraction", 50, 0, 1);
      hz[i] = new TH1D(Form("hz%d", i), ";z of the end of the beam track, extended (cm);fraction", 70, 0, 700);
      t->Draw(Form("seltrk_CNNscore[1]>>hc%d", i), Form("%s && %s", base, sp[i]), "goff");
      t->Draw(Form("(beam_reach[2] > -900 ? beam_reach[2] : seltrk_endpos[2])>>hz%d", i), Form("%s && %s", base, sp[i]), "goff");
      for(TH1D* h : {hc[i], hz[i]}){ if(h->Integral() > 0)h->Scale(1./h->Integral()); h->SetLineColor(col[i]); h->SetLineWidth(2); }
    }
    for(int p = 0; p < 2; p++){
      c.cd(p + 1); gPad->SetLogy(); TH1D** h = p ? hz : hc;
      h[0]->SetMinimum(1e-4); h[0]->SetMaximum(2); h[0]->Draw("hist"); h[1]->Draw("hist same"); h[2]->Draw("hist same");
      TLine* l = new TLine(p ? 550 : 0.8, 1e-4, p ? 550 : 0.8, 2); l->SetLineStyle(2); l->Draw();
      if(!p){ TLegend* lg = new TLegend(0.35, 0.72, 0.65, 0.88); lg->SetBorderSize(0); for(int i = 0; i < 3; i++)lg->AddEntry(h[i], nm[i], "l"); lg->Draw(); }
    }
    c.SaveAs((std::string(outDir) + "beam_class.pdf").c_str()); c.SaveAs((std::string(outDir) + "beam_class.png").c_str());
  }
  // ---- (2) beam slice frente al momento
  { TCanvas c("c2", "", 1300, 520); c.Divide(2, 1);
    const char* fs[2] = {f6, f7}; const char* lab[2] = {"6 GeV/c sample", "7 GeV/c sample"}; const int col[2] = {kAzure + 2, kRed + 1};
    TLegend* lg = new TLegend(0.14, 0.15, 0.62, 0.36); lg->SetBorderSize(0);
    TH1D* hn[2];
    for(int s = 0; s < 2; s++){
      TFile* f = TFile::Open(fs[s]); TTree* t = (TTree*)f->Get("ana");
      const char* base = "beam_truepdg == 211 && beam_trueendpos[2] > 30";
      for(int a = 0; a < 2; a++){
        TH1D num(Form("num%d%d", s, a), "", 14, 5, 8.5), den(Form("den%d%d", s, a), "", 14, 5, 8.5);
        const std::string cut = std::string(base) + (a ? " && ncand < 50" : "");
        t->Draw(Form("beam_truemom>>den%d%d", s, a), cut.c_str(), "goff");
        t->Draw(Form("beam_truemom>>num%d%d", s, a), (cut + " && hasslice").c_str(), "goff");
        TGraphAsymmErrors* g = new TGraphAsymmErrors(); g->Divide(&num, &den, "cl=0.683 b(1,1) mode");
        g->SetMarkerStyle(a ? 24 : 20); g->SetMarkerColor(col[s]); g->SetLineColor(col[s]);
        c.cd(1); if(s == 0 && a == 0){ TH1D* fr = new TH1D("fr", ";true momentum of the #pi^{+} (GeV/c);fraction with a beam slice", 10, 5, 8.5); fr->SetMinimum(0.3); fr->SetMaximum(0.8); fr->Draw(); }
        g->Draw("P same"); lg->AddEntry(g, Form("%s%s", lab[s], a ? ", fewer than 50 candidates" : ", all"), "p");
      }
      hn[s] = new TH1D(Form("hn%d", s), ";candidates per event;fraction", 40, 0, 120);
      t->Draw(Form("ncand>>hn%d", s), Form("%s && beam_truemom > 6.25 && beam_truemom < 6.75", base), "goff");
      hn[s]->SetDirectory(nullptr); hn[s]->Scale(1./hn[s]->Integral()); hn[s]->SetLineColor(col[s]); hn[s]->SetLineWidth(2);
    }
    c.cd(1); lg->Draw();
    c.cd(2); hn[0]->SetMaximum(1.3*std::max(hn[0]->GetMaximum(), hn[1]->GetMaximum())); hn[0]->Draw("hist"); hn[1]->Draw("hist same");
    { TLegend* l2 = new TLegend(0.45, 0.75, 0.88, 0.88); l2->SetBorderSize(0); l2->AddEntry(hn[0], "6 GeV/c sample", "l"); l2->AddEntry(hn[1], "7 GeV/c sample", "l");
      l2->SetHeader("#pi^{+} of 6.25-6.75 GeV/c"); l2->Draw(); }
    c.SaveAs((std::string(outDir) + "beam_slice_mom.pdf").c_str()); c.SaveAs((std::string(outDir) + "beam_slice_mom.png").c_str());
  }
}
