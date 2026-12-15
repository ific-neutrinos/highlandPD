// plot_measB_unblind.C (15-dic-2026): espectro del p de rango de los candidatos de B tras el BDT, haz de pi, datos frente
// al MC apilado por categoría true (señal abajo), a 3, 6 y 7 GeV. Lee los espectros que guarda measB_data.C (outRoot) con
// blind = 0. Normalización: el MC escalado por partícula del haz con calidad (N_haz datos / N_haz MC), que es la propia
// medida (Y_reco = N_K / N_haz); con norm = 1, el MC normalizado al área de los datos (solo forma).
// Panel inferior: datos/MC. Colores: paleta categórica por defecto de la skill dataviz (orden fijo, sin ciclar).
//   cd files/minitrees; root -l -b -q '.../plot_measB_unblind.C+("data/measB_spectra_%sGeV_d01l_unblind.root","../../plots/measB_unblind/B",0)'
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TColor.h"
#include <cstdio>

int plot_measB_unblind(const char* pattern, const char* out, int norm = 0, int rebin = 2){
  gStyle->SetOptStat(0); gStyle->SetErrorX(0);
  const char* P[3] = {"3", "6", "7"};
  // orden de apilado (de abajo arriba) y nombres: categorías de measB_data.C (0 señal, 1 otros mu, 2 pi, 3 p, 4 e/gamma, 5 otros)
  const int order[6] = {0, 2, 4, 3, 1, 5};
  const char* name[6] = {"signal #mu (K^{+}#rightarrow#mu^{+}#nu at rest)", "other #mu", "#pi^{#pm}", "p", "e, #gamma", "other"};
  const char* hex[6] = {"#257de0", "#ee7fac", "#f47230", "#f2a600", "#00b894", "#008a17"};   // por categoría
  for(int ip = 0; ip < 3; ip++){
    TFile f(Form(pattern, P[ip])); if(f.IsZombie()){ printf("no está %s\n", Form(pattern, P[ip])); continue; }
    TH1D* nb = (TH1D*)f.Get("nbeam"); TH1D* d = (TH1D*)f.Get("data_bdt"); TH1D* m = (TH1D*)f.Get("mc_bdt");
    if(!nb || !d || !m){ printf("faltan histogramas en %s\n", Form(pattern, P[ip])); continue; }
    double sc = nb->GetBinContent(2)/nb->GetBinContent(1);
    if(norm == 1)sc = d->Integral()/m->Integral();
    d = (TH1D*)d->Clone("d"); d->SetDirectory(nullptr); d->Rebin(rebin);
    TH1D* mt = (TH1D*)m->Clone("mt"); mt->SetDirectory(nullptr); mt->Rebin(rebin); mt->Scale(sc);
    THStack hs("hs", "");
    TLegend lg(0.56, 0.44, 0.94, 0.92); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.036);
    lg.AddEntry(d, "data", "pe");
    TH1D* hc[6];
    for(int k = 0; k < 6; k++){ const int c = order[k];
      hc[c] = (TH1D*)((TH1D*)f.Get(Form("mc_bdt_cat%d", c)))->Clone(Form("c%d", c)); hc[c]->SetDirectory(nullptr);
      hc[c]->Rebin(rebin); hc[c]->Scale(sc);
      const int col = TColor::GetColor(hex[c]); hc[c]->SetFillColor(col); hc[c]->SetLineColor(kWhite); hc[c]->SetLineWidth(1);
      hs.Add(hc[c], "hist"); }
    for(int k = 5; k >= 0; k--)lg.AddEntry(hc[order[k]], name[order[k]], "f");   // leyenda en el orden visual (arriba primero)
    TCanvas cv("cv", "", 800, 800);
    TPad p1("p1", "", 0, 0.30, 1, 1); p1.SetBottomMargin(0.02); p1.SetLeftMargin(0.13); p1.SetRightMargin(0.04); p1.Draw();
    TPad p2("p2", "", 0, 0, 1, 0.30); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.32); p2.SetLeftMargin(0.13); p2.SetRightMargin(0.04); p2.Draw();
    p1.cd(); p1.SetTicks(1, 1);
    d->SetMarkerStyle(20); d->SetMarkerSize(1.0); d->SetLineColor(kBlack); d->SetMarkerColor(kBlack);
    const double ymax = 1.55*std::max(d->GetMaximum() + d->GetBinError(d->GetMaximumBin()), mt->GetMaximum());
    hs.Draw(); hs.SetMaximum(ymax); hs.SetMinimum(0);
    hs.GetXaxis()->SetLabelSize(0); hs.GetYaxis()->SetTitle(Form("candidates / %d MeV/c", 5*rebin));
    hs.GetYaxis()->SetTitleSize(0.050); hs.GetYaxis()->SetLabelSize(0.045); hs.GetYaxis()->SetTitleOffset(1.2);
    d->Draw("E1 same"); lg.Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.042);
    tx.SetTextSize(0.040); tx.DrawLatex(0.17, 0.86, "ProtoDUNE-SP");
    tx.SetTextSize(0.036); tx.DrawLatex(0.17, 0.80, Form("%s GeV/c #pi^{+} beam", P[ip]));
    tx.DrawLatex(0.17, 0.75, norm ? "MC: data area" : "MC: per beam particle");
    tx.DrawLatex(0.17, 0.70, Form("data/MC (150-400) = %.3f", d->Integral()/mt->Integral()));
    p2.cd(); p2.SetTicks(1, 1); p2.SetGridy();
    TH1D* r = (TH1D*)d->Clone("r"); r->SetDirectory(nullptr);
    for(int b = 1; b <= r->GetNbinsX(); b++){ const double v = mt->GetBinContent(b);
      r->SetBinContent(b, v > 0 ? d->GetBinContent(b)/v : 0); r->SetBinError(b, v > 0 ? d->GetBinError(b)/v : 0); }
    r->SetMinimum(0.4); r->SetMaximum(1.6); r->GetYaxis()->SetNdivisions(505);
    r->GetYaxis()->SetTitle("data / MC"); r->GetXaxis()->SetTitle("p_{range} of the #mu candidate (MeV/c)");
    for(auto a : {r->GetXaxis(), r->GetYaxis()}){ a->SetTitleSize(0.11); a->SetLabelSize(0.10); }
    r->GetYaxis()->SetTitleOffset(0.55); r->GetXaxis()->SetTitleOffset(1.2);
    r->Draw("E1"); TLine l1(150, 1, 400, 1); l1.SetLineStyle(2); l1.Draw();
    cv.SaveAs(Form("%s_%sGeV%s.png", out, P[ip], norm ? "_shape" : "")); cv.SaveAs(Form("%s_%sGeV%s.pdf", out, P[ip], norm ? "_shape" : ""));
    printf("%s GeV: datos %.0f, MC escalado %.1f (x %.4f)\n", P[ip], d->Integral(), mt->Integral(), sc);
  }
  return 0;
}
