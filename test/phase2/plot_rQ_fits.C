// 11-dic-2026: ajustes de cada rodaja de rango residual, por intervalo de theta_XZ, de los que sale r_Q (dEdxMC_charge.dat), con
// el mismo ajuste que stopping_protons_angle.C (Landau⊗Gauss; dos componentes: señal + bulto de la izquierda) sobre los
// histogramas guardados (h_data/h_mc_<tipo de ángulo>_<intervalo>_<rodaja>). Por intervalo de theta_XZ, una rejilla de datos y
// otra de MC (una rodaja por panel): histograma, ajuste total (discontinuo), señal (continuo), bulto (punteado), MPV de la
// señal; texto con MPV, chi2/ndf, fracción del bulto, hits y r_Q = MPV datos/MC. Comprueba que el reajuste da la tabla.
//   cd files/minitrees; root -l -b -q '.../plot_rQ_fits.C+("figs_stopping_protons/all_q_b6_2c.root","../../plots/corr_d01ij/rQ_fits")'
#include "stopping_protons_angle.C"

namespace rqf {
// reajuste completo (para tener las curvas): devuelve el TF1 total (8 parámetros si dos componentes, 4 si no)
TF1* Refit(TH1D* h, bool twoComp, const char* name){
  using namespace spa;
  const double mode = h->GetBinCenter(h->GetMaximumBin());
  const double hi = std::min(h->GetXaxis()->GetXmax(), gHi*mode);
  TF1 f1("tmp1", langaufun, std::max(h->GetXaxis()->GetXmin(), gLo*mode), hi, 4);
  f1.SetParameters(0.06*mode, mode, h->Integral("width"), 0.08*mode);
  f1.SetParLimits(0, 0.005*mode, 0.5*mode); f1.SetParLimits(1, 0.5*mode, 1.5*mode); f1.SetParLimits(3, 0.005*mode, 0.6*mode);
  h->Fit(&f1, "QRN0");
  if(!twoComp){ TF1* f = new TF1(name, langaufun, 0.3*mode, hi, 4); for(int i = 0; i < 4; i++)f->SetParameter(i, f1.GetParameter(i)); return f; }
  TF1* ft = new TF1(name, langaufun2, std::max(h->GetXaxis()->GetXmin(), gLo2*mode), hi, 8);
  ft->SetParameters(f1.GetParameter(0), f1.GetParameter(1), f1.GetParameter(2), f1.GetParameter(3), 0.1*mode, 0.6*mode, 0.15*f1.GetParameter(2), 0.15*mode);
  ft->SetParLimits(0, 0.005*mode, 0.5*mode); ft->SetParLimits(1, 0.5*mode, 1.5*mode); ft->SetParLimits(3, 0.005*mode, 0.6*mode);
  ft->SetParLimits(4, 0.01*mode, 0.6*mode); ft->SetParLimits(5, 0.25*mode, 0.85*mode); ft->SetParLimits(6, 0, f1.GetParameter(2)); ft->SetParLimits(7, 0.02*mode, 0.6*mode);
  h->Fit(ft, "QRN0");
  return ft;
}
}

void plot_rQ_fits(const char* in, const char* out, bool twoComp = true){
  using namespace spa;
  gStyle->SetOptStat(0);
  gTwoComp = twoComp;
  TFile f(in);
  const std::vector<double> rr = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};   // kRR de stopping_protons_angle.C
  const double ang[6] = {0, 15, 30, 45, 60, 90};
  const int nr = rr.size() - 1;
  const char* sname[2] = {"data", "MC"};
  printf("Reajuste de las rodajas (theta_XZ, %s): Q en 10^4 e/cm\n", twoComp ? "dos componentes" : "una componente");
  for(int ib = 0; ib < 5; ib++){
    TGraphErrors* gt = (TGraphErrors*)f.Get(Form("rmpv_thetaXZ_%d", ib));
    TCanvas* c[2];
    for(int s = 0; s < 2; s++){ c[s] = new TCanvas(Form("c%d_%d", ib, s), "", 2400, 2000); c[s]->Divide(4, 4, 0.002, 0.002); }
    printf("\ntheta_XZ %2.0f-%2.0f:  rodaja  | n datos  n MC | MPV datos  MPV MC | r_Q reaj. | r_Q tabla (Q_MC) | chi2/ndf d, MC | bulto d, MC\n", ang[ib], ang[ib + 1]);
    for(int ir = 0; ir < nr; ir++){
      TH1D* h[2] = {(TH1D*)f.Get(Form("h_data_0_%d_%d", ib, ir)), (TH1D*)f.Get(Form("h_mc_0_%d_%d", ib, ir))};
      if(!h[0] || !h[1]){
        for(int s = 0; s < 2; s++){ c[s]->cd(ir + 1); TLatex t; t.SetNDC(); t.SetTextSize(0.06); t.DrawLatex(0.15, 0.5, Form("rr %.1f-%.1f cm: no histogram", rr[ir], rr[ir + 1])); }
        continue;
      }
      LG r[2] = {FitLG(h[0]), FitLG(h[1])};
      const bool ok = r[0].ok && r[1].ok;
      double rt = -1, qt = -1;
      if(gt && r[1].ok)for(int i = 0; i < gt->GetN(); i++)if(std::abs(gt->GetX()[i] - r[1].mpvL) < 1e-3*r[1].mpvL){ rt = gt->GetY()[i]; qt = gt->GetX()[i]; }
      printf("    %4.1f-%4.1f | %7.0f %7.0f | %8.3f %8.3f | %8.4f | %8.4f (%6.2f) | %5.2f %5.2f | %.3f %.3f%s\n", rr[ir], rr[ir + 1],
             h[0]->GetEntries(), h[1]->GetEntries(), r[0].mpvL, r[1].mpvL, ok ? r[0].mpvL/r[1].mpvL : -1., rt, qt,
             r[0].chi2ndf, r[1].chi2ndf, r[0].fbkg, r[1].fbkg, ok ? "" : "  (sin ajuste)");
      for(int s = 0; s < 2; s++){
        c[s]->cd(ir + 1); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.03);
        TH1D* hh = (TH1D*)h[s]->Clone(Form("hh%d_%d_%d", s, ib, ir)); hh->SetTitle("");
        hh->SetLineColor(s ? kRed + 1 : kBlack); hh->SetMarkerColor(s ? kRed + 1 : kBlack); hh->SetMarkerStyle(20); hh->SetMarkerSize(0.5);
        hh->GetXaxis()->SetRangeUser(0, 40); hh->SetMaximum(1.25*hh->GetMaximum()); hh->SetMinimum(0);
        hh->GetXaxis()->SetTitle("Q = dQ/dx / C_{cal} (10^{4} e/cm)"); hh->GetXaxis()->SetTitleSize(0.05); hh->GetXaxis()->SetLabelSize(0.045);
        hh->GetYaxis()->SetTitle("hits"); hh->GetYaxis()->SetLabelSize(0.04);
        hh->Draw("e1");
        if(r[s].ok){
          TF1* ft = rqf::Refit(h[s], twoComp, Form("ft%d_%d_%d", s, ib, ir));
          ft->SetLineColor(kBlue + 1); ft->SetLineStyle(2); ft->SetLineWidth(1); ft->SetNpx(500); ft->Draw("same");
          if(twoComp){
            TF1* fs = new TF1(Form("fs%d_%d_%d", s, ib, ir), langaufun, ft->GetXmin(), ft->GetXmax(), 4);
            TF1* fb = new TF1(Form("fb%d_%d_%d", s, ib, ir), langaufun, ft->GetXmin(), ft->GetXmax(), 4);
            for(int i = 0; i < 4; i++){ fs->SetParameter(i, ft->GetParameter(i)); fb->SetParameter(i, ft->GetParameter(i + 4)); }
            fs->SetLineColor(kGreen + 2); fs->SetLineWidth(1); fs->SetNpx(500); fs->Draw("same");
            fb->SetLineColor(kOrange + 7); fb->SetLineWidth(1); fb->SetLineStyle(3); fb->SetNpx(500); fb->Draw("same");
          }
          TLine* l = new TLine(r[s].mpvL, 0, r[s].mpvL, hh->GetMaximum()*0.9); l->SetLineColor(kGreen + 2); l->SetLineStyle(2); l->SetLineWidth(1); l->Draw();
        }
        TLatex t; t.SetNDC(); t.SetTextSize(0.055);
        t.DrawLatex(0.13, 0.92, Form("%s, #theta_{XZ} %.0f-%.0f#circ, rr %.1f-%.1f cm", sname[s], ang[ib], ang[ib + 1], rr[ir], rr[ir + 1]));
        t.SetTextSize(0.045);
        if(r[s].ok){
          t.DrawLatex(0.62, 0.82, Form("MPV %.2f", r[s].mpvL));
          t.DrawLatex(0.62, 0.76, Form("#chi^{2}/ndf %.1f", r[s].chi2ndf));
          t.DrawLatex(0.62, 0.70, Form("bump %.0f%%", 100*r[s].fbkg));
          t.DrawLatex(0.62, 0.64, Form("n %.0f", h[s]->GetEntries()));
          if(ok){ t.SetTextColor(kBlue + 1); t.DrawLatex(0.62, 0.58, Form("r_{Q} %.3f", r[0].mpvL/r[1].mpvL)); t.SetTextColor(kBlack); }
        } else { t.SetTextColor(kRed); t.DrawLatex(0.55, 0.78, "no fit (< 300 entries)"); }
        if(ir == 0){
          TLegend* lg = new TLegend(0.13, 0.62, 0.55, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
          lg->AddEntry(hh, sname[s], "pe");
          TF1* d1 = new TF1("d1", "0", 0, 1); d1->SetLineColor(kBlue + 1); d1->SetLineStyle(2); d1->SetLineWidth(1); lg->AddEntry(d1, "total fit", "l");
          TF1* d2 = new TF1("d2", "0", 0, 1); d2->SetLineColor(kGreen + 2); d2->SetLineWidth(1); lg->AddEntry(d2, "signal (MPV: dashed line)", "l");
          TF1* d3 = new TF1("d3", "0", 0, 1); d3->SetLineColor(kOrange + 7); d3->SetLineStyle(3); d3->SetLineWidth(1); lg->AddEntry(d3, "bump", "l");
          lg->Draw();
        }
      }
    }
    for(int s = 0; s < 2; s++){ c[s]->Print(Form("%s_thetaXZ%d_%s.png", out, ib, sname[s])); c[s]->Print(Form("%s_thetaXZ%d_%s.pdf", out, ib, sname[s])); }
  }
}
