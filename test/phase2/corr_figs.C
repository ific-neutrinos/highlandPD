// Figuras de la nota técnica para la corrección del MC en carga (9-dic-2026): cociente datos/MC de la MPV de la Landau
// (par[1]) y de la FWHM de la convolución frente a la MPV del MC, por theta_XZ, antes y después de corregir el MC.
// Lee los .root de stopping_protons_angle.C (graphs rmpv_thetaXZ_<ib>, rfwhm_thetaXZ_<ib>).
//   root -l -b -q 'test/phase2/corr_figs.C("figs_stopping_protons/all_q_b6_2c.root", "figs_stopping_protons/all_q_ss.root",
//       "10^{4} e/cm", "dQ/dx", "corr_charge")'
#include "TFile.h"
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"

void corr_figs(const char* fBefore, const char* fAfter, const char* unit, const char* var, const char* out, int nb = 4,
               const char* ang = "thetaXZ", const char* angTitle = "#theta_{XZ}", double ymin = 0.85){
  // ang: intervalos de ángulo de los gráficos (thetaXZ o thetaYZ; 10-dic)
  gStyle->SetOptStat(0);
  const int col[5] = {kBlue + 1, kAzure + 7, kGreen + 2, kOrange + 7, kRed + 1}, mk[5] = {20, 21, 22, 23, 33};
  const char* rng[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"}; TString lab[5];
  for(int i = 0; i < 5; i++)lab[i] = Form("%s %s#circ", angTitle, rng[i]);
  const char* files[2] = {fBefore, fAfter}; const char* q[2] = {"rmpv", "rfwhm"};
  const char* qt[2] = {"Landau MPV, data / MC", "FWHM, data / MC"};
  const char* st[2] = {"MC not corrected", "MC corrected"};
  TCanvas c("c", "", 1400, 1100); c.Divide(2, 2);
  for(int a = 0; a < 2; a++){
    TFile f(files[a]);
    for(int iq = 0; iq < 2; iq++){
      c.cd(2*a + iq + 1); gPad->SetGrid(0, 1); gPad->SetLeftMargin(0.13);
      TMultiGraph* mg = new TMultiGraph();
      TLegend* lg = new TLegend(0.15, 0.13, 0.45, 0.40); lg->SetBorderSize(0); lg->SetFillStyle(0);
      for(int ib = 0; ib < nb; ib++){
        TGraphErrors* g = (TGraphErrors*)f.Get(Form("%s_%s_%d", q[iq], ang, ib)); if(!g)continue;
        g = (TGraphErrors*)g->Clone(Form("%s_%d_%d", q[iq], a, ib));
        g->SetMarkerStyle(mk[ib]); g->SetMarkerColor(col[ib]); g->SetLineColor(col[ib]); mg->Add(g, "PL"); lg->AddEntry(g, lab[ib].Data(), "lp");
      }
      mg->SetTitle(Form(";Landau MPV of %s in MC (%s);%s", var, unit, qt[iq]));
      mg->Draw("A"); mg->SetMinimum(iq ? 0.6 : ymin); mg->SetMaximum(iq ? 1.8 : 1.08);
      TLine* l = new TLine(mg->GetXaxis()->GetXmin(), 1, mg->GetXaxis()->GetXmax(), 1); l->SetLineStyle(2); l->Draw();
      if(iq == 0)lg->Draw();
      TLatex t; t.SetNDC(); t.SetTextSize(0.04);
      t.DrawLatex(0.13, 0.93, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, stopping p, %s", st[a]));
    }
  }
  c.SaveAs(Form("%s.pdf", out)); c.SaveAs(Form("%s.png", out));
}
