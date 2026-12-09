// Rodajas de dE/dx datos frente a MC (y MC con la corrección de escala) de dos pasadas de stopping_protons_angle.C (9-dic).
// root -l -b -q test/phase2/stopping_protons_slices.C   (desde files/minitrees, con figs_stopping_protons/lg.root y lg_corr1.root)
void stopping_protons_slices(){
  gStyle->SetOptStat(0);
  TFile f0("figs_stopping_protons/lg.root"), f1("figs_stopping_protons/lg_corr1.root");
  TCanvas c("c","",1800,1000); c.Divide(3,2);
  int ibs[3] = {0, 2, 3}; const char* tib[5] = {"0-15","15-30","30-45","45-60","60-90"};
  int irs[2] = {10, 2}; const char* tir[17] = {"1-1.5","1.5-2","2-2.5","2.5-3","3-3.5","3.5-4","4-5","5-6","6-7","7-8","8-10","10-12","12-15","15-20","20-25","25-30"};
  int p = 1;
  for(int jr = 0; jr < 2; jr++) for(int j = 0; j < 3; j++){
    c.cd(p++);
    TH1D* d = (TH1D*)f0.Get(Form("h_data_0_%d_%d", ibs[j], irs[jr]));
    TH1D* m = (TH1D*)f0.Get(Form("h_mc_0_%d_%d", ibs[j], irs[jr]));
    TH1D* mc = (TH1D*)f1.Get(Form("h_mc_0_%d_%d", ibs[j], irs[jr]));
    if(!d || !m || !mc) continue;
    for(TH1D* h : {d, m, mc}){ h->Rebin(2); h->Scale(1./h->Integral()); }
    double mode = d->GetBinCenter(d->GetMaximumBin());
    d->GetXaxis()->SetRangeUser(0.4*mode, 2.2*mode);
    d->SetMarkerStyle(20); d->SetMarkerSize(0.7);
    m->SetLineColor(kRed+1); m->SetLineWidth(2); mc->SetLineColor(kBlue+1); mc->SetLineWidth(2); mc->SetLineStyle(2);
    d->SetMaximum(1.25*std::max(d->GetMaximum(), m->GetMaximum()));
    d->SetTitle(Form("#theta_{XZ} %s#circ, rr %s cm;dE/dx (MeV/cm);hits (norm.)", tib[ibs[j]], tir[irs[jr]]));
    d->Draw("E1"); m->Draw("hist same"); mc->Draw("hist same");
    if(p == 2){ TLegend* l = new TLegend(0.55,0.65,0.89,0.88); l->SetBorderSize(0); l->AddEntry(d,"data","lep"); l->AddEntry(m,"MC","l"); l->AddEntry(mc,"MC, scale corrected","l"); l->Draw(); }
  }
  c.SaveAs("figs_stopping_protons/lg_slices.png");
}
