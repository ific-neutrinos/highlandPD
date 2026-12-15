// plot_measC_pairs.C (15-dic-2026): parejas K -> mu de la medida C, datos frente a MC, desde el árbol "pairs" que escribe
// measC_count.C (dumpFile; parejas con fmc traza a < 5 cm, chi2 K < chi2 p, L > 5 cm, ANTES del corte chi2KMax).
// MC normalizado al número de parejas de datos de cada figura, apilado con la señal (pareja correcta) abajo:
// pareja correcta / mu de K con otra madre / mu que no es de K; datos con puntos; cociente datos/MC debajo.
//   (1) p de rango del mu (sin y con chi2_K < chi2Cut), dentro + fuera de la beam slice;
//   (2) chi2/ndf de K de la madre forzada (ventana de C en p: [pMin, pMax]), y su número de hits.
//   root -l -b -q 'plot_measC_pairs.C("data/measC_pairs_%dGeV_d01l.root", "../../plots/measC_pairs")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cstdio>
#include <algorithm>

namespace {
  struct Set { TH1D *d, *c, *w, *n; };   // datos, MC correcta, MC mu de K con otra madre, MC no mu de K

  Set Make(TTree* t, const char* name, const char* var, int nb, double lo, double hi, const char* cut){
    Set s;
    auto H = [&](const char* tag, int color){ TH1D* h = new TH1D(Form("%s_%s", name, tag), "", nb, lo, hi); h->Sumw2();
      h->SetFillColor(color); h->SetLineColor(color); return h; };
    s.d = H("d", 1); s.c = H("c", 600 - 7); s.w = H("w", 800 - 3); s.n = H("n", 920);
    t->Draw(Form("%s>>%s", var, s.d->GetName()), Form("side == 1 && %s", cut), "goff");
    t->Draw(Form("%s>>%s", var, s.c->GetName()), Form("side == 0 && ok == 1 && %s", cut), "goff");
    t->Draw(Form("%s>>%s", var, s.w->GetName()), Form("side == 0 && ok == 0 && sig == 1 && %s", cut), "goff");
    t->Draw(Form("%s>>%s", var, s.n->GetName()), Form("side == 0 && sig == 0 && %s", cut), "goff");
    const double mc = s.c->Integral(0, nb + 1) + s.w->Integral(0, nb + 1) + s.n->Integral(0, nb + 1);
    const double f = mc > 0 ? s.d->Integral(0, nb + 1)/mc : 0;   // MC normalizado al número de parejas de datos
    s.c->Scale(f); s.w->Scale(f); s.n->Scale(f);
    return s;
  }

  void Draw(TVirtualPad* pad, Set s, const char* xt, const char* title, bool logy = false){
    pad->cd();
    TPad* up = new TPad(Form("up_%s", s.d->GetName()), "", 0, 0.30, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.14);
    TPad* dn = new TPad(Form("dn_%s", s.d->GetName()), "", 0, 0, 1, 0.30); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.32);
    dn->SetLeftMargin(0.14); up->Draw(); dn->Draw();
    up->cd(); if(logy)up->SetLogy();
    THStack* st = new THStack(Form("st_%s", s.d->GetName()), Form("%s;;parejas", title));
    st->Add(s.c); st->Add(s.w); st->Add(s.n);   // la señal (pareja correcta) abajo
    TH1D* tot = (TH1D*)s.c->Clone(Form("tot_%s", s.d->GetName())); tot->Add(s.w); tot->Add(s.n);
    const double ymax = 1.35*std::max(tot->GetMaximum(), s.d->GetMaximum() + s.d->GetBinError(s.d->GetMaximumBin()));
    st->SetMaximum(logy ? 5*ymax : ymax); if(logy)st->SetMinimum(0.5);
    st->Draw("hist"); st->GetXaxis()->SetLabelSize(0); st->GetYaxis()->SetTitleSize(0.055); st->GetYaxis()->SetLabelSize(0.05);
    s.d->SetMarkerStyle(20); s.d->SetMarkerSize(0.8); s.d->Draw("e1 same");
    TLegend* l = new TLegend(0.50, 0.62, 0.89, 0.89); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.045);
    l->AddEntry(s.d, Form("datos (%.0f)", s.d->Integral(0, s.d->GetNbinsX() + 1)), "pe");
    l->AddEntry(s.n, "mu que no es de K (MC)", "f"); l->AddEntry(s.w, "mu de K, otra madre (MC)", "f");
    l->AddEntry(s.c, Form("pareja correcta (MC, %.0f %%)", 100*s.c->Integral(0, s.c->GetNbinsX() + 1)/
                      std::max(1e-9, tot->Integral(0, tot->GetNbinsX() + 1))), "f");
    l->Draw();
    dn->cd();
    TH1D* r = (TH1D*)s.d->Clone(Form("r_%s", s.d->GetName())); r->Divide(tot);
    r->SetTitle(Form(";%s;datos/MC", xt)); r->SetMinimum(0.0); r->SetMaximum(2.0);
    r->GetXaxis()->SetTitleSize(0.13); r->GetXaxis()->SetLabelSize(0.11); r->GetYaxis()->SetTitleSize(0.11);
    r->GetYaxis()->SetLabelSize(0.10); r->GetYaxis()->SetTitleOffset(0.5); r->GetYaxis()->SetNdivisions(504); r->Draw("e1");
    TLine* one = new TLine(r->GetXaxis()->GetXmin(), 1, r->GetXaxis()->GetXmax(), 1); one->SetLineStyle(2); one->Draw();
  }
}

int plot_measC_pairs(const char* pattern = "data/measC_pairs_%dGeV_d01l.root", const char* outDir = "../../plots/measC_pairs",
                     double pMin = 205, double pMax = 240, double chi2Cut = 10){
  gStyle->SetOptStat(0); gSystem->mkdir(outDir, true);
  const int E[3] = {3, 6, 7};
  TFile* f[3]; TTree* t[3];
  for(int i = 0; i < 3; i++){ f[i] = TFile::Open(Form(pattern, E[i])); if(!f[i] || !(t[i] = (TTree*)f[i]->Get("pairs"))){ printf("falta %s\n", Form(pattern, E[i])); return 1; } }
  const TString win = Form("prange >= %g && prange <= %g", pMin, pMax);
  // (1) p del mu: sin corte chi2_K (arriba) y con chi2_K < chi2Cut (abajo)
  TCanvas* c1 = new TCanvas("c1", "", 1500, 1000); c1->Divide(3, 2);
  for(int i = 0; i < 3; i++){
    Draw(c1->GetPad(i + 1), Make(t[i], Form("p0_%d", E[i]), "prange", 35, 100, 450, "1"), "p de rango del #mu (MeV/c)",
         Form("%d GeV, parejas (dentro + fuera)", E[i]));
    Draw(c1->GetPad(i + 4), Make(t[i], Form("p1_%d", E[i]), "prange", 35, 100, 450, Form("chi2k < %g", chi2Cut)), "p de rango del #mu (MeV/c)",
         Form("%d GeV, parejas con #chi^{2}_{K} < %g", E[i], chi2Cut));
  }
  c1->SaveAs(Form("%s/measC_pairs_pmu.png", outDir)); c1->SaveAs(Form("%s/measC_pairs_pmu.pdf", outDir));
  // (2) chi2/ndf de K de la madre forzada (ventana de C), lineal y log, y número de hits
  TCanvas* c2 = new TCanvas("c2", "", 1500, 1500); c2->Divide(3, 3);
  for(int i = 0; i < 3; i++){
    Draw(c2->GetPad(i + 1), Make(t[i], Form("k0_%d", E[i]), "chi2k", 40, 0, 40, win.Data()), "#chi^{2}_{K}/ndf de la madre forzada",
         Form("%d GeV, p_{#mu} en [%g, %g]", E[i], pMin, pMax));
    Draw(c2->GetPad(i + 4), Make(t[i], Form("k1_%d", E[i]), "chi2k", 50, 0, 200, win.Data()), "#chi^{2}_{K}/ndf de la madre forzada",
         Form("%d GeV (log)", E[i]), true);
    Draw(c2->GetPad(i + 7), Make(t[i], Form("n0_%d", E[i]), "nhits", 50, 0, 500, win.Data()), "hits de la madre forzada",
         Form("%d GeV", E[i]), true);
  }
  c2->SaveAs(Form("%s/measC_pairs_chi2k.png", outDir)); c2->SaveAs(Form("%s/measC_pairs_chi2k.pdf", outDir));
  // Números: fracción con chi2_K < corte, en datos y MC (correctas e incorrectas), en la ventana; y chi2 degenerados
  for(int i = 0; i < 3; i++){
    auto N = [&](const char* c){ return (double)t[i]->GetEntries(Form("%s && %s", win.Data(), c)); };
    const double d = N("side == 1"), dp = N(Form("side == 1 && chi2k < %g", chi2Cut));
    const double m = N("side == 0"), mp = N(Form("side == 0 && chi2k < %g", chi2Cut));
    const double mc = N("side == 0 && ok == 1"), mcp = N(Form("side == 0 && ok == 1 && chi2k < %g", chi2Cut));
    const double mw = m - mc, mwp = mp - mcp;
    printf("%d GeV: pasa chi2_K < %g: datos %.0f/%.0f = %.3f | MC %.3f (correctas %.3f, incorrectas %.3f) | esperado en datos con la "
           "pureza del MC %.3f\n", E[i], chi2Cut, dp, d, dp/d, mp/m, mcp/mc, mwp/mw, (mc/m)*(mcp/mc) + (mw/m)*(mwp/mw));
    printf("        chi2_K = 0 exacto: datos %.0f, MC %.0f; nhits <= 5: datos %.3f, MC %.3f; chi2_K en [0.95, 1.05]: datos %.3f, MC %.3f\n",
           N("side == 1 && chi2k == 0"), N("side == 0 && chi2k == 0"), N("side == 1 && nhits <= 5")/d, N("side == 0 && nhits <= 5")/m,
           N("side == 1 && chi2k > 0.95 && chi2k < 1.05")/d, N("side == 0 && chi2k > 0.95 && chi2k < 1.05")/m);
  }
  return 0;
}
