// 11-dic-2026: ajustes de cada rodaja de rango residual, por intervalo de theta_XZ, de los que sale r_Q (dEdxMC_charge.dat):
// datos frente a MC (normalizados al área) con el mismo ajuste que stopping_protons_angle.C (Landau⊗Gauss, dos componentes:
// señal + bulto de la izquierda) sobre los histogramas guardados (h_data/h_mc_<tipo de ángulo>_<intervalo>_<rodaja>).
// Una rejilla por intervalo de theta_XZ; en cada panel: MPV de datos y MC, r_Q = MPV datos/MC, chi2/ndf y fracción del bulto.
// Comprueba que el reajuste da lo mismo que la tabla (rmpv_thetaXZ_<ib> del mismo fichero).
//   cd files/minitrees; root -l -b -q '.../plot_rQ_fits.C+("figs_stopping_protons/all_q_b6_2c.root","../../plots/corr_d01ij/rQ_fits")'
#include "stopping_protons_angle.C"

void plot_rQ_fits(const char* in, const char* out, bool twoComp = true){
  using namespace spa;
  gStyle->SetOptStat(0);
  gTwoComp = twoComp;
  TFile f(in);
  const std::vector<double> rr = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};   // kRR de stopping_protons_angle.C
  const double ang[6] = {0, 15, 30, 45, 60, 90};
  const int nr = rr.size() - 1;
  printf("Reajuste de las rodajas (theta_XZ, %s): Q en 10^4 e/cm\n", twoComp ? "dos componentes" : "una componente");
  for(int ib = 0; ib < 5; ib++){
    TGraphErrors* gt = (TGraphErrors*)f.Get(Form("rmpv_thetaXZ_%d", ib));
    TCanvas c(Form("c%d", ib), "", 2400, 2000); c.Divide(4, 4, 0.002, 0.002);
    printf("\ntheta_XZ %2.0f-%2.0f:  rodaja  | n datos  n MC | MPV datos  MPV MC | r_Q reaj. | r_Q tabla (Q_MC) | chi2/ndf d, MC | bulto d, MC\n", ang[ib], ang[ib + 1]);
    for(int ir = 0; ir < nr; ir++){
      c.cd(ir + 1); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.12);
      TH1D* hd = (TH1D*)f.Get(Form("h_data_0_%d_%d", ib, ir)); TH1D* hm = (TH1D*)f.Get(Form("h_mc_0_%d_%d", ib, ir));
      if(!hd || !hm){ TLatex t; t.SetNDC(); t.DrawLatex(0.2, 0.5, Form("rr %.1f-%.1f: no histogram", rr[ir], rr[ir + 1])); continue; }
      const LG fd = FitLG(hd), fm = FitLG(hm);
      // r_Q de la tabla para esta rodaja: el punto con Q_MC = MPV del MC
      double rt = -1, qt = -1;
      if(gt && fm.ok)for(int i = 0; i < gt->GetN(); i++)if(std::abs(gt->GetX()[i] - fm.mpvL) < 1e-3*fm.mpvL){ rt = gt->GetY()[i]; qt = gt->GetX()[i]; }
      printf("    %4.1f-%4.1f | %7.0f %7.0f | %8.3f %8.3f | %8.4f | %8.4f (%6.2f) | %5.2f %5.2f | %.3f %.3f%s\n", rr[ir], rr[ir + 1],
             hd->GetEntries(), hm->GetEntries(), fd.mpvL, fm.mpvL, (fd.ok && fm.ok) ? fd.mpvL/fm.mpvL : -1., rt, qt,
             fd.chi2ndf, fm.chi2ndf, fd.fbkg, fm.fbkg, (fd.ok && fm.ok) ? "" : "  (sin ajuste)");
      // dibujo: normalizados al área
      TH1D* d = (TH1D*)hd->Clone(Form("d%d_%d", ib, ir)); TH1D* m = (TH1D*)hm->Clone(Form("m%d_%d", ib, ir));
      const double sd = d->Integral("width"), sm = m->Integral("width");
      if(sd > 0)d->Scale(1./sd); if(sm > 0)m->Scale(1./sm);
      m->SetLineColor(kRed + 1); m->SetLineWidth(2); d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack);
      m->SetMaximum(1.3*std::max(d->GetMaximum(), m->GetMaximum())); m->SetTitle("");
      m->GetXaxis()->SetTitle("Q = dQ/dx / C_{cal} (10^{4} e/cm)"); m->GetXaxis()->SetTitleSize(0.05); m->GetXaxis()->SetLabelSize(0.045);
      m->GetYaxis()->SetLabelSize(0.045);
      m->Draw("hist"); d->Draw("e1 same");
      // curvas del ajuste (rehechas con los parámetros, escaladas como los histogramas)
      for(int s = 0; s < 2; s++){
        TH1D* h = s ? hm : hd; const double sc = s ? sm : sd; const LG& r = s ? fm : fd; if(!r.ok || sc <= 0)continue;
        const double mode = h->GetBinCenter(h->GetMaximumBin());
        TF1* fs = new TF1(Form("fs%d_%d_%d", s, ib, ir), langaufun, 0.3*mode, std::min(h->GetXaxis()->GetXmax(), gHi*mode), 4);
        // la amplitud no la guarda LG: se rehace el ajuste para tener la curva completa
        TF1* ft = nullptr;
        if(twoComp){
          TF1 f1("tmp1", langaufun, std::max(h->GetXaxis()->GetXmin(), gLo*mode), std::min(h->GetXaxis()->GetXmax(), gHi*mode), 4);
          f1.SetParameters(0.06*mode, mode, h->Integral("width"), 0.08*mode);
          f1.SetParLimits(0, 0.005*mode, 0.5*mode); f1.SetParLimits(1, 0.5*mode, 1.5*mode); f1.SetParLimits(3, 0.005*mode, 0.6*mode);
          h->Fit(&f1, "QRN0");
          ft = new TF1(Form("ft%d_%d_%d", s, ib, ir), langaufun2, std::max(h->GetXaxis()->GetXmin(), gLo2*mode), std::min(h->GetXaxis()->GetXmax(), gHi*mode), 8);
          ft->SetParameters(f1.GetParameter(0), f1.GetParameter(1), f1.GetParameter(2), f1.GetParameter(3), 0.1*mode, 0.6*mode, 0.15*f1.GetParameter(2), 0.15*mode);
          ft->SetParLimits(0, 0.005*mode, 0.5*mode); ft->SetParLimits(1, 0.5*mode, 1.5*mode); ft->SetParLimits(3, 0.005*mode, 0.6*mode);
          ft->SetParLimits(4, 0.01*mode, 0.6*mode); ft->SetParLimits(5, 0.25*mode, 0.85*mode); ft->SetParLimits(6, 0, f1.GetParameter(2)); ft->SetParLimits(7, 0.02*mode, 0.6*mode);
          ft->SetNpx(500); h->Fit(ft, "QRN0");
          for(int i = 0; i < 4; i++)fs->SetParameter(i, ft->GetParameter(i));
          ft->SetParameter(2, ft->GetParameter(2)/sc); ft->SetParameter(6, ft->GetParameter(6)/sc);
        } else {
          TF1 f1("tmp1", langaufun, std::max(h->GetXaxis()->GetXmin(), gLo*mode), std::min(h->GetXaxis()->GetXmax(), gHi*mode), 4);
          f1.SetParameters(0.06*mode, mode, h->Integral("width"), 0.08*mode);
          f1.SetParLimits(0, 0.005*mode, 0.5*mode); f1.SetParLimits(1, 0.5*mode, 1.5*mode); f1.SetParLimits(3, 0.005*mode, 0.6*mode);
          h->Fit(&f1, "QRN0"); for(int i = 0; i < 4; i++)fs->SetParameter(i, f1.GetParameter(i));
        }
        fs->SetParameter(2, fs->GetParameter(2)/sc); fs->SetNpx(500);
        const int col = s ? kRed + 1 : kBlack;
        fs->SetLineColor(col); fs->SetLineWidth(2); fs->Draw("same");
        if(ft){ ft->SetLineColor(s ? kOrange + 1 : kGray + 2); ft->SetLineStyle(2); ft->SetLineWidth(2); ft->Draw("same"); }
        TLine* l = new TLine(r.mpvL, 0, r.mpvL, m->GetMaximum()*0.95); l->SetLineColor(col); l->SetLineStyle(3); l->Draw();
      }
      TLatex t; t.SetNDC(); t.SetTextSize(0.05);
      t.DrawLatex(0.14, 0.92, Form("#theta_{XZ} %.0f-%.0f#circ, rr %.1f-%.1f cm", ang[ib], ang[ib + 1], rr[ir], rr[ir + 1]));
      t.SetTextSize(0.042);
      if(fd.ok && fm.ok){
        t.DrawLatex(0.50, 0.80, Form("MPV data %.2f", fd.mpvL)); t.SetTextColor(kRed + 1);
        t.DrawLatex(0.50, 0.74, Form("MPV MC %.2f", fm.mpvL)); t.SetTextColor(kBlue + 1);
        t.DrawLatex(0.50, 0.68, Form("r_{Q} = %.3f", fd.mpvL/fm.mpvL)); t.SetTextColor(kBlack);
        t.DrawLatex(0.50, 0.62, Form("#chi^{2}/ndf %.1f / %.1f", fd.chi2ndf, fm.chi2ndf));
        t.DrawLatex(0.50, 0.56, Form("bump %.0f%% / %.0f%%", 100*fd.fbkg, 100*fm.fbkg));
        t.DrawLatex(0.50, 0.50, Form("n %.0f / %.0f", hd->GetEntries(), hm->GetEntries()));
      } else { t.SetTextColor(kRed); t.DrawLatex(0.50, 0.75, "no fit (< 300 entries)"); }
      if(ir == 0){ TLegend* lg = new TLegend(0.13, 0.62, 0.48, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
        lg->AddEntry(d, "data", "pe"); lg->AddEntry(m, "MC (uncorrected)", "l");
        lg->AddEntry((TObject*)nullptr, "solid: signal LG; dashed: + bump", ""); lg->Draw(); }
    }
    c.Print(Form("%s_thetaXZ%d.png", out, ib)); c.Print(Form("%s_thetaXZ%d.pdf", out, ib));
  }
}
