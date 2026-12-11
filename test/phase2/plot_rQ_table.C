// 11-dic-2026: dibuja la corrección del MC en carga tal como la aplica dEdxMCCorrection (src/pdCorrections/data/dEdxMC_charge.dat):
// un panel por intervalo de theta_XZ con r_Q frente a Q (puntos medidos de protones, ancla de la MIP, interpolación lineal y
// zonas donde se extrapola constante, sombreadas), y un panel con la Q de los hits de candidatos tipo protón del MC por rango
// residual (volcado de dump_stopping_hits.C; opcional) para ver cuántos hits caen fuera del intervalo medido.
//   root -l -b -q 'test/phase2/plot_rQ_table.C("src/pdCorrections/data/dEdxMC_charge.dat","dump_mc.root","rQ_table")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TGaxis.h"
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdio>

void plot_rQ_table(const char* table, const char* dump = "", const char* out = "rQ_table", double qMax = 60){
  gStyle->SetOptStat(0);
  std::vector<double> ang; std::vector<std::vector<double> > mq, mr, rq, rr, re; double hitQMax = 0;
  std::vector<double> trk, hit;
  std::ifstream in(table); std::string line;
  while(std::getline(in, line)){
    const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
    std::istringstream ss(line); std::string key; if(!(ss >> key))continue; double v;
    if(key == "ANGLES"){ while(ss >> v)ang.push_back(v); const size_t n = ang.size() - 1; mq.resize(n); mr.resize(n); rq.resize(n); rr.resize(n); re.resize(n); }
    else if(key == "TRKSMEAR"){ while(ss >> v)trk.push_back(v); }
    else if(key == "HITSMEAR"){ while(ss >> v)hit.push_back(v); }
    else if(key == "HITQMAX")ss >> hitQMax;
    else if(key == "MIP"){ int ib; double q, r; ss >> ib >> q >> r; mq[ib].push_back(q); mr[ib].push_back(r); }
    else if(key == "RQ"){ int ib; double q, r, e = 0; ss >> ib >> q >> r >> e; rq[ib].push_back(q); rr[ib].push_back(r); re[ib].push_back(e); }
  }
  const int nb = ang.size() - 1;
  // Q de los hits del MC (Q = dQdx/C_cal(MC) en 10^4 e/cm) por rango residual, candidatos tipo protón (trmean > 3, sin hijas)
  TH1D* hq[3] = {nullptr, nullptr, nullptr};
  const char* rl[3] = {"rr < 1 cm (not used in the fit)", "1 #leq rr < 5 cm", "5 #leq rr < 30 cm"};
  const char* rc[3] = {"rr < 1", "rr >= 1 && rr < 5", "rr >= 5 && rr < 30"};
  if(dump && dump[0]){
    TFile f(dump); TTree* t = (TTree*)f.Get(f.GetListOfKeys()->At(0)->GetName());
    for(int k = 0; k < 3; k++){
      new TH1D(Form("hq%d", k), "", 60, 0, qMax);
      t->Draw(Form("dqdx/1.0156e-3/1e4>>hq%d", k), Form("trmean > 3 && ndau == 0 && %s", rc[k]), "goff");
      hq[k] = (TH1D*)gDirectory->Get(Form("hq%d", k)); if(hq[k]){ hq[k]->SetDirectory(0); hq[k]->SetTitle(""); }
    }
    // fracción de hits por encima del último punto medido (mínimo de los intervalos de ángulo)
    double qEdge = 1e9; for(int ib = 0; ib < nb; ib++)if(!rq[ib].empty())qEdge = std::min(qEdge, rq[ib].back());
    printf("Hits de candidatos tipo protón del MC (%s): fracción con Q > %.1f (último punto medido, el menor de los ángulos)\n", dump, qEdge);
    for(int k = 0; k < 3; k++)if(hq[k] && hq[k]->Integral(0, hq[k]->GetNbinsX() + 1) > 0){
      const double tot = hq[k]->Integral(0, hq[k]->GetNbinsX() + 1), above = hq[k]->Integral(hq[k]->FindBin(qEdge), hq[k]->GetNbinsX() + 1);
      printf("  %-34s %8.0f hits, Q > %.1f: %.1f %%\n", rl[k], tot, qEdge, 100.*above/tot);
    }
  }
  TCanvas c("c", "", 1800, 1100); c.Divide(3, 2);
  for(int ib = 0; ib < nb; ib++){
    c.cd(ib + 1); gPad->SetLeftMargin(0.13); gPad->SetGridy();
    // función aplicada: puntos MIP + RQ ordenados, interpolación lineal, constante fuera
    std::vector<std::pair<double,double> > p;
    for(size_t i = 0; i < mq[ib].size(); i++)p.push_back({mq[ib][i], mr[ib][i]});
    for(size_t i = 0; i < rq[ib].size(); i++)p.push_back({rq[ib][i], rr[ib][i]});
    std::sort(p.begin(), p.end());
    TGraph& fn = *new TGraph(); fn.SetPoint(0, 0, p.front().second);
    for(auto& x : p)fn.SetPoint(fn.GetN(), x.first, x.second);
    fn.SetPoint(fn.GetN(), qMax, p.back().second);
    TH1D& fr = *new TH1D(Form("fr%d", ib), Form(";Q = dQ/dx / C_{cal} (10^{4} e/cm);r_{Q} (MC charge multiplied by)"), 10, 0, qMax);
    fr.SetMinimum(0.80); fr.SetMaximum(1.12); fr.GetYaxis()->SetTitleOffset(1.3); fr.Draw();
    // zonas extrapoladas
    TBox& lo = *new TBox(0, 0.80, p.front().first, 1.12); TBox& hi = *new TBox(p.back().first, 0.80, qMax, 1.12);
    lo.SetFillColorAlpha(kGray, 0.4); hi.SetFillColorAlpha(kOrange - 9, 0.5); lo.Draw(); hi.Draw();
    // distribución de Q de los hits (unidades arbitrarias, escalada al panel)
    if(hq[0]){
      double m = 0; for(int k = 0; k < 3; k++)m = std::max(m, hq[k]->GetMaximum());
      const int hc[3] = {kRed, kMagenta + 1, kGray + 2};
      for(int k = 0; k < 3; k++){ TH1D* h = (TH1D*)hq[k]->Clone(Form("hs%d_%d", ib, k)); h->Scale(0.25/m); for(int i = 1; i <= h->GetNbinsX(); i++)h->SetBinContent(i, h->GetBinContent(i) + 0.80);
        h->SetLineColor(hc[k]); h->SetLineStyle(k == 2 ? 3 : 1); h->SetLineWidth(1); h->Draw("hist same"); }
    }
    fn.SetLineColor(kBlue + 1); fn.SetLineWidth(2); fn.Draw("l same");
    TGraph& gm = *new TGraph(mq[ib].size(), mq[ib].data(), mr[ib].data()); gm.SetMarkerStyle(21); gm.SetMarkerColor(kGreen + 2); gm.Draw("p same");
    std::vector<double> ex(rq[ib].size(), 0);
    TGraphErrors& gr = *new TGraphErrors(rq[ib].size(), rq[ib].data(), rr[ib].data(), ex.data(), re[ib].data()); gr.SetMarkerStyle(20); gr.Draw("p same");
    TGraph& ge = *new TGraph(1); ge.SetPoint(0, p.back().first, p.back().second); ge.SetMarkerStyle(29); ge.SetMarkerSize(2.5); ge.SetMarkerColor(kRed + 1); ge.Draw("p same");
    TLine& l1 = *new TLine(0, 1, qMax, 1); l1.SetLineStyle(2); l1.Draw();
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.045);
    tt.DrawLatex(0.15, 0.92, Form("#theta_{XZ} %.0f-%.0f#circ   (track smear %.1f %%, hit smear %.1f %%)", ang[ib], ang[ib + 1], 100*trk[ib], 100*hit[ib]));
    tt.SetTextSize(0.038); tt.SetTextColor(kRed + 1);
    tt.DrawLatex(0.50, 0.16, Form("extrapolated: r_{Q} = %.3f for Q > %.1f", p.back().second, p.back().first));
    if(ib == 0){
      TLegend lg(0.15, 0.62, 0.62, 0.88); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.035);
      lg.AddEntry(&gr, "r_{Q} measured, stopping protons (rr 1-30 cm)", "pe");
      lg.AddEntry(&gm, "MIP anchor (provisional)", "p");
      lg.AddEntry(&fn, "applied (linear, constant outside)", "l");
      lg.AddEntry(&ge, "last measured point (extrapolated)", "p");
      lg.AddEntry(&hi, "extrapolation above", "f");
      lg.DrawClone();
    }
    gPad->Modified(); gPad->Update();
    c.cd(ib + 1)->RedrawAxis();
    // los objetos locales se pierden al salir del bucle: se dibujan copias
  }
  // panel 6: la Q de los hits por rango residual, normalizada
  c.cd(6); gPad->SetLeftMargin(0.13); gPad->SetLogy();
  if(hq[0]){
    const int hc[3] = {kRed, kMagenta + 1, kGray + 2};
    TLegend& lg = *new TLegend(0.40, 0.70, 0.89, 0.89); lg.SetBorderSize(0);
    double ymax = 0; for(int k = 0; k < 3; k++){ if(hq[k]->Integral() > 0)hq[k]->Scale(1./hq[k]->Integral()); ymax = std::max(ymax, hq[k]->GetMaximum()); }
    for(int k = 0; k < 3; k++){ hq[k]->SetLineColor(hc[k]); hq[k]->SetLineWidth(2); hq[k]->SetMaximum(3*ymax); hq[k]->SetMinimum(1e-4);
      hq[k]->GetXaxis()->SetTitle("Q = dQ/dx / C_{cal} (10^{4} e/cm)"); hq[k]->GetYaxis()->SetTitle("fraction of hits");
      hq[k]->Draw(k ? "hist same" : "hist"); lg.AddEntry(hq[k], rl[k], "l"); }
    double qEdge = 1e9; for(int ib = 0; ib < nb; ib++)if(!rq[ib].empty())qEdge = std::min(qEdge, rq[ib].back());
    TLine le(qEdge, 1e-4, qEdge, 3*ymax); le.SetLineColor(kOrange + 7); le.SetLineWidth(2); le.SetLineStyle(2); le.DrawClone();
    lg.DrawClone();
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04); tt.DrawLatex(0.15, 0.92, "MC proton-like hits (trmean > 3, no daughters), uncorrected, all angles");
  }
  c.Print(Form("%s.png", out)); c.Print(Form("%s.pdf", out));
}
