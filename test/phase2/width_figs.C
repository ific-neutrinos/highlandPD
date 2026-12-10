// Figuras de la anchura del dQ/dx de los protones que paran para la nota técnica (10-dic-2026), a partir de los histogramas de
// stopping_protons_angle.C (WriteWidthHists): para cada grupo de theta_XZ, (fila 1) la media de u por traza (parte coherente),
// (fila 2) u - media de su traza (parte por hit) y (fila 3) la correlación entre las dos mitades de la traza (perfil de la
// segunda frente a la primera), datos frente a MC; fBefore sin smearing del MC, fAfter con el smearing por hit (opcional).
//   root -l -b -q 'test/phase2/width_figs.C("figs_stopping_protons/width_s.root", "figs_stopping_protons/width_ss.root", "figs_stopping_protons/width")'
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"

void width_figs(const char* fBefore, const char* fAfter, const char* out){
  gStyle->SetOptStat(0);
  const char* gname[4] = {"#theta_{XZ} 0-15#circ", "#theta_{XZ} 15-30#circ", "#theta_{XZ} 30-45#circ", "#theta_{XZ} 45-90#circ"};
  TFile fb(fBefore); TFile* fa = fAfter[0] ? new TFile(fAfter) : nullptr;
  TCanvas c("c", "", 1600, 1200); c.Divide(4, 3);
  auto Style = [](TH1* h, int col, int mk){ h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(mk); h->SetMarkerSize(0.6); h->SetLineWidth(2); };
  for(int g = 0; g < 4; g++){
    for(int row = 0; row < 2; row++){
      c.cd(row*4 + g + 1); gPad->SetLeftMargin(0.14); if(row == 1)gPad->SetLogy();
      const char* nm = row == 0 ? "wu_trk" : "wu_hit";
      TH1D* hd = (TH1D*)fb.Get(Form("%s_data_%d", nm, g)); TH1D* hm = (TH1D*)fb.Get(Form("%s_mc_%d", nm, g));
      TH1D* hs = fa ? (TH1D*)fa->Get(Form("%s_mc_%d", nm, g)) : nullptr;
      if(!hd || !hm)continue;
      hd->Scale(1/hd->Integral()); hm->Scale(1/hm->Integral()); if(hs)hs->Scale(1/hs->Integral());
      Style(hd, kBlack, 20); Style(hm, kRed + 1, 1); if(hs){ Style(hs, kAzure + 2, 1); hs->SetLineStyle(2); }
      hm->GetYaxis()->SetTitle("normalized"); hm->SetMaximum((row == 1 ? 5 : 1.3)*std::max(hd->GetMaximum(), hm->GetMaximum()));
      if(row == 1)hm->SetMinimum(1e-4);
      hm->Draw("hist"); if(hs)hs->Draw("hist same"); hd->Draw("E1 same");
      TLegend* lg = new TLegend(0.16, 0.70, 0.60, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
      lg->AddEntry(hd, Form("data (RMS %.3f)", hd->GetRMS()), "pe"); lg->AddEntry(hm, Form("MC (RMS %.3f)", hm->GetRMS()), "l");
      if(hs)lg->AddEntry(hs, Form("MC + per-hit smearing (RMS %.3f)", hs->GetRMS()), "l");
      lg->Draw();
      TLatex t; t.SetNDC(); t.SetTextSize(0.045); t.DrawLatex(0.15, 0.92, Form("%s, %s", gname[g], row == 0 ? "per track" : "per hit"));
    }
    c.cd(8 + g + 1); gPad->SetLeftMargin(0.14);
    TH2D* d2 = (TH2D*)fb.Get(Form("wu_half_data_%d", g)); TH2D* m2 = (TH2D*)fb.Get(Form("wu_half_mc_%d", g));
    if(!d2 || !m2)continue;
    TProfile* pd = d2->ProfileX(Form("pd%d", g)); TProfile* pm = m2->ProfileX(Form("pm%d", g));
    Style(pd, kBlack, 20); Style(pm, kRed + 1, 24);
    pm->GetYaxis()->SetTitle("mean of u, second half"); pm->GetXaxis()->SetRangeUser(-0.25, 0.25); pm->SetMinimum(-0.2); pm->SetMaximum(0.2);
    pm->Draw("E1"); pd->Draw("E1 same");
    TLegend* lg = new TLegend(0.16, 0.72, 0.65, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    lg->AddEntry(pd, Form("data, corr. %.2f", d2->GetCorrelationFactor()), "pe"); lg->AddEntry(pm, Form("MC, corr. %.2f", m2->GetCorrelationFactor()), "pe"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.045); t.DrawLatex(0.15, 0.92, Form("%s, halves of the track", gname[g]));
  }
  c.SaveAs(Form("%s.pdf", out)); c.SaveAs(Form("%s.png", out));
}
