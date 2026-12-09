// Rodajas datos/MC con el ajuste de dos componentes (señal + bulto) de stopping_protons_angle.C (9-dic).
// root -l -b -q test/phase2/stopping_protons_slices2.C+  (desde files/minitrees)
#include "stopping_protons_angle.C"
void stopping_protons_slices2(const char* file = "figs_stopping_protons/lg_b6_2c.root", const char* out = "figs_stopping_protons/lg_b6_2c_slices.png",
                              const char* xlab = "dE/dx (MeV/cm)", const char* tag = ""){
  using namespace spa; gTwoComp = true; gStyle->SetOptStat(0);
  TFile f(file);
  TCanvas c("c","",1800,1000); c.Divide(3,2);
  int ibs[3] = {0, 2, 3}; const char* tib[5] = {"0-15","15-30","30-45","45-60","60-90"};
  int irs[2] = {10, 2}; const char* tir[16] = {"1-1.5","1.5-2","2-2.5","2.5-3","3-3.5","3.5-4","4-5","5-6","6-7","7-8","8-10","10-12","12-15","15-20","20-25","25-30"};
  int p = 1;
  for(int jr = 0; jr < 2; jr++) for(int j = 0; j < 3; j++){
    c.cd(p++);
    TH1D* d = (TH1D*)f.Get(Form("h_data_0_%d_%d", ibs[j], irs[jr])); TH1D* m = (TH1D*)f.Get(Form("h_mc_0_%d_%d", ibs[j], irs[jr]));
    if(!d || !m) continue;
    for(TH1D* h : {d, m}) h->Rebin(2);
    const double mode = d->GetBinCenter(d->GetMaximumBin());
    for(int s = 0; s < 2; s++){
      TH1D* h = s ? m : d; const double lo2 = gLo2*h->GetBinCenter(h->GetMaximumBin()), hi = gHi*h->GetBinCenter(h->GetMaximumBin());
      LG r = FitLG(h);
      // re-ajuste para dibujar (FitLG no devuelve la función): mismo procedimiento
      TF1* f2 = new TF1(Form("fd%d%d",p,s), langaufun2, lo2, hi, 8);
      const double md = h->GetBinCenter(h->GetMaximumBin());
      f2->SetParameters(r.sL, r.mpvL, h->Integral("width")*0.85, r.sG, 0.1*md, 0.6*md, 0.15*h->Integral("width"), 0.15*md);
      f2->SetParLimits(0, 0.005*md, 0.5*md); f2->SetParLimits(1, 0.5*md, 1.5*md); f2->SetParLimits(3, 0.005*md, 0.6*md);
      f2->SetParLimits(4, 0.01*md, 0.6*md); f2->SetParLimits(5, 0.25*md, 0.85*md); f2->SetParLimits(6, 0, h->Integral("width")); f2->SetParLimits(7, 0.02*md, 0.6*md);
      f2->SetNpx(500); h->Fit(f2, "QRN0");
      const double n = h->Integral("width"); h->Scale(1./n); f2->SetParameter(2, f2->GetParameter(2)/n); f2->SetParameter(6, f2->GetParameter(6)/n);
      TF1* fb = new TF1(Form("fb%d%d",p,s), langaufun, lo2, hi, 4); fb->SetParameters(f2->GetParameters() + 4); fb->SetNpx(500);
      f2->SetLineColor(s ? kRed+1 : kBlack); f2->SetLineWidth(2); fb->SetLineColor(s ? kRed+1 : kBlack); fb->SetLineStyle(2); fb->SetLineWidth(1);
      h->SetLineColor(s ? kRed+1 : kBlack); h->SetMarkerColor(s ? kRed+1 : kBlack); h->SetMarkerStyle(s ? 24 : 20); h->SetMarkerSize(0.6);
      if(s == 0){ h->GetXaxis()->SetRangeUser(0.25*mode, 2.3*mode); h->SetMaximum(1.3*h->GetMaximum());
        h->SetTitle(Form("#theta_{XZ} %s#circ, rr %s cm%s;%s;hits (norm.)", tib[ibs[j]], tir[irs[jr]], tag, xlab)); h->Draw("E1"); }
      else h->Draw("E1 same");
      f2->Draw("same"); fb->Draw("same");
    }
    if(p == 2){ TLegend* l = new TLegend(0.55,0.62,0.89,0.88); l->SetBorderSize(0); l->SetFillStyle(0); l->AddEntry(d,"data","lep"); l->AddEntry(m,"MC","lep");
      l->AddEntry((TObject*)0,"solid: signal + bump fit",""); l->AddEntry((TObject*)0,"dashed: bump",""); l->Draw(); }
  }
  c.SaveAs(out);
}
