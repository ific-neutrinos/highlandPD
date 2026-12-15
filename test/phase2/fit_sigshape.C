// fit_sigshape.C (15-dic-2026): forma suave de la señal de B (mu de K+ -> mu+ nu en reposo tras el BDT) para el ajuste.
// La forma no depende del momento del haz (comprobado en el MC: KS 0,92-1,0 entre 3, 6 y 7 GeV), así que se ajusta UNA
// Crystal Ball doble (núcleo gaussiano, colas de potencia a los dos lados) a la señal del MC de todos los periodos juntos
// (histograma mc_bdt_cat0 de los espectros de measB_data.C) y se escriben sus seis parámetros en un fichero de texto que
// leen measB_mock.C y measB_data.C (MEASB_SIGSHAPE=<fichero>).
//   root -l -b -q 'fit_sigshape.C+("data/measB_spectra_3GeV_d01l_unblind.root,...", "mc/sigshape_d01l.txt", "figs/sigshape")'
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TColor.h"
#include <cmath>
#include <cstdio>

namespace fss {
// Crystal Ball doble sin normalizar: p = {N, mu, sigma, aL, nL, aR, nR}
double DSCB(double x, double mu, double s, double aL, double nL, double aR, double nR){
  const double t = (x - mu)/s;
  if(t < -aL){ const double A = std::pow(nL/aL, nL)*std::exp(-0.5*aL*aL), B = nL/aL - aL; return A*std::pow(B - t, -nL); }
  if(t > aR){ const double A = std::pow(nR/aR, nR)*std::exp(-0.5*aR*aR), B = nR/aR - aR; return A*std::pow(B + t, -nR); }
  return std::exp(-0.5*t*t);
}
double Fn(double* x, double* p){ return p[0]*DSCB(x[0], p[1], p[2], p[3], p[4], p[5], p[6]); }
}

int fit_sigshape(const char* files, const char* outTxt, const char* fig = ""){
  using namespace fss;
  gStyle->SetOptStat(0);
  TH1D* h = nullptr;
  TObjArray* fl = TString(files).Tokenize(",");
  for(int i = 0; i < fl->GetEntries(); i++){
    TFile f(((TObjString*)fl->At(i))->GetString()); TH1D* x = (TH1D*)f.Get("mc_bdt_cat0");
    if(!x){ printf("sin mc_bdt_cat0 en %s\n", f.GetName()); return 1; }
    printf("%s: %.0f mu de K\n", f.GetName(), x->Integral());
    if(!h){ h = (TH1D*)x->Clone("sig"); h->SetDirectory(nullptr); } else h->Add(x);
  }
  TF1 f("dscb", Fn, 150, 400, 7);
  f.SetParNames("N", "mu", "sigma", "aL", "nL", "aR", "nR");
  f.SetParameters(h->GetMaximum(), 234, 6, 1.0, 3, 1.5, 5);
  f.SetParLimits(2, 2, 20); f.SetParLimits(3, 0.2, 5); f.SetParLimits(4, 1.01, 50); f.SetParLimits(5, 0.2, 5); f.SetParLimits(6, 1.01, 50);
  h->Fit(&f, "LQR0"); h->Fit(&f, "LR0");
  double c2 = 0; int nd = 0;
  for(int b = 1; b <= h->GetNbinsX(); b++){ const double m = f.Eval(h->GetBinCenter(b)); if(m <= 0.5)continue; c2 += std::pow(h->GetBinContent(b) - m, 2)/m; nd++; }
  printf("Crystal Ball doble a %.0f mu de K: mu %.2f sigma %.2f aL %.3f nL %.3f aR %.3f nR %.3f; chi2/ndf %.1f/%d\n", h->Integral(),
         f.GetParameter(1), f.GetParameter(2), f.GetParameter(3), f.GetParameter(4), f.GetParameter(5), f.GetParameter(6), c2, nd - 7);
  FILE* o = fopen(outTxt, "w");
  fprintf(o, "%.4f %.4f %.4f %.4f %.4f %.4f\n", f.GetParameter(1), f.GetParameter(2), f.GetParameter(3), f.GetParameter(4), f.GetParameter(5), f.GetParameter(6));
  fprintf(o, "# mu sigma aL nL aR nR (Crystal Ball doble), ajustada a %.0f mu de K de: %s\n", h->Integral(), files);
  fclose(o);
  if(fig[0]){
    TCanvas c("c", "", 800, 700);
    TPad p1("p1", "", 0, 0.3, 1, 1); p1.SetBottomMargin(0.02); p1.SetLeftMargin(0.13); p1.Draw();
    TPad p2("p2", "", 0, 0, 1, 0.3); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.32); p2.SetLeftMargin(0.13); p2.Draw();
    p1.cd(); p1.SetLogy(); h->SetMarkerStyle(20); h->SetLineColor(kBlack); h->SetMinimum(0.5);
    h->GetYaxis()->SetTitle("signal #mu (MC) / 5 MeV/c"); h->GetXaxis()->SetLabelSize(0); h->Draw("E1");
    f.SetLineColor(TColor::GetColor("#257de0")); f.SetLineWidth(2); f.SetNpx(500); f.Draw("same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.045);
    t.DrawLatex(0.55, 0.82, "double-sided Crystal Ball"); t.DrawLatex(0.55, 0.75, Form("#mu = %.1f, #sigma = %.1f MeV/c", f.GetParameter(1), f.GetParameter(2)));
    t.DrawLatex(0.55, 0.68, Form("#chi^{2}/ndf = %.1f/%d", c2, nd - 7));
    p2.cd(); p2.SetGridy(); TH1D r(*h); r.SetDirectory(nullptr);
    for(int b = 1; b <= r.GetNbinsX(); b++){ const double m = f.Eval(r.GetBinCenter(b)); r.SetBinContent(b, m > 0 ? h->GetBinContent(b)/m : 0); r.SetBinError(b, m > 0 ? h->GetBinError(b)/m : 0); }
    r.SetMinimum(0); r.SetMaximum(2); r.GetYaxis()->SetTitle("MC / fit"); r.GetXaxis()->SetTitle("p_{range} (MeV/c)");
    for(auto a : {r.GetXaxis(), r.GetYaxis()}){ a->SetTitleSize(0.11); a->SetLabelSize(0.10); } r.GetYaxis()->SetTitleOffset(0.5); r.GetYaxis()->SetNdivisions(504);
    r.Draw("E1"); TLine l(150, 1, 400, 1); l.SetLineStyle(2); l.Draw();
    c.SaveAs(Form("%s.png", fig)); c.SaveAs(Form("%s.pdf", fig));
  }
  return 0;
}
