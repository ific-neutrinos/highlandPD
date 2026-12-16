// Figura de la nota técnica (16-dic-2026): datos/MC de Y_reco de B frente al umbral del BDT con tres BDT (nominal, entrenado
// con el MC de 3 GeV, sin las variables del Michel) a 3, 6 y 7 GeV, y el control de 1 GeV (mu/pi del haz que paran, fracción
// de candidatos sobre el umbral, datos/MC). Solo lee logs:
//   <dir>/data/thrscan/measB_thr_<p>GeV_d01l.log           (nominal, measB_thr.C)
//   <dir>/mc/bdt1216/measB_thr_{3gev,nomich}_<p>GeV.log    (BDT alternativos)
//   <dir>/1GeV_xs/bdtctl_cs/{nom,3gev,nomich}.log          (dataMC_bdtcontrol.C con beamMode = 1, datos con la escala de carga)
//   cd claude/files/minitrees
//   root -l -b -q '<highlandPD>/test/phase2/measB_techplots_1216b.C+(".", "../../plots/measB_1216")'
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace tp16b {
  // puntos de measB_thr.C: d, datos/MC, error del bootstrap (sin los que no tienen error)
  TGraphErrors* ReadThr(const std::string& f, double dx){
    std::ifstream in(f); std::string l; auto* g = new TGraphErrors(); bool on = false;
    if(!in){ printf("falta %s\n", f.c_str()); return g; }
    while(std::getline(in, l)){
      if(l.find("desplaz.") != std::string::npos){ on = true; continue; }
      if(!on)continue; if(l.find("recta") != std::string::npos)break;
      double d, t1, t2, nk, rel, nd, end, r; char eb[32];
      if(sscanf(l.c_str(), " %lf %lf / %lf %lf (%lf) %lf +- %lf %lf %31s", &d, &t1, &t2, &nk, &rel, &nd, &end, &r, eb) != 9)continue;
      const double e = atof(eb); if(!std::isfinite(e) || e <= 0)continue;
      const int n = g->GetN(); g->SetPoint(n, d + dx, r); g->SetPointError(n, 0, e); }
    return g;
  }
  // barrido de dataMC_bdtcontrol.C, primera muestra (mu/pi del haz): umbral, datos/MC, error
  TGraphErrors* ReadCtl(const std::string& f, double dx){
    std::ifstream in(f); std::string l; auto* g = new TGraphErrors(); int block = 0; bool on = false;
    if(!in){ printf("falta %s\n", f.c_str()); return g; }
    while(std::getline(in, l)){
      if(l.find("barrido del umbral") != std::string::npos){ block++; on = block == 1; continue; }
      if(!on)continue;
      double t, fm, fd, r, e; if(sscanf(l.c_str(), " %lf %lf %lf %lf +- %lf", &t, &fm, &fd, &r, &e) != 5){ if(g->GetN() > 0)on = false; continue; }
      if(fm <= 0 || e <= 0 || e > 0.5)continue;
      const int n = g->GetN(); g->SetPoint(n, t + dx, r); g->SetPointError(n, 0, e); }
    return g;
  }
}

void measB_techplots_1216b(const char* dir = ".", const char* outDir = "../../plots/measB_1216"){
  using namespace tp16b;
  gStyle->SetOptStat(0); gSystem->mkdir(outDir, true);
  const std::string D = dir;
  const char* lab[3] = {"nominal BDT (6 GeV)", "BDT trained at 3 GeV", "BDT without Michel inputs"};
  const int col[3] = {kBlack, kAzure + 1, kOrange + 7}, mk[3] = {20, 21, 24};
  const double dx[3] = {0, 0.008, -0.008};
  TCanvas c("c", "", 1600, 420); c.Divide(4, 1);
  const int P[3] = {3, 6, 7};
  TLegend* leg = nullptr;
  for(int ip = 0; ip < 4; ip++){
    c.cd(ip + 1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.14); gPad->SetGridy();
    const bool one = ip == 3;
    TH1D* fr = one ? new TH1D(Form("fr%d", ip), ";BDT threshold (both halves);data/MC (fraction above threshold)", 10, -0.25, 0.15)
                   : new TH1D(Form("fr%d", ip), ";shift of the threshold d;data/MC of Y_{reco}", 10, -0.22, 0.26);
    fr->SetMinimum(one ? 0.3 : 0.4); fr->SetMaximum(one ? 1.5 : 1.5);
    for(TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetTitleSize(0.055); a->SetLabelSize(0.05); } fr->GetXaxis()->SetNdivisions(505);
    fr->GetYaxis()->SetTitleOffset(1.2); fr->Draw();
    if(!one){ TLine* l0 = new TLine(0, 0.4, 0, 1.5); l0->SetLineStyle(3); l0->Draw(); }
    if(ip == 1){ leg = new TLegend(0.17, 0.62, 0.85, 0.82); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.045); }
    for(int b = 0; b < 3; b++){
      TGraphErrors* g;
      if(!one){
        const std::string f = b == 0 ? D + Form("/data/thrscan/measB_thr_%dGeV_d01l.log", P[ip])
                                     : D + Form("/mc/bdt1216/measB_thr_%s_%dGeV.log", b == 1 ? "3gev" : "nomich", P[ip]);
        g = ReadThr(f, dx[b]);
      } else g = ReadCtl(D + Form("/1GeV_xs/bdtctl_cs/%s.log", b == 0 ? "nom" : b == 1 ? "3gev" : "nomich"), dx[b]);
      g->SetMarkerStyle(mk[b]); g->SetMarkerColor(col[b]); g->SetLineColor(col[b]); g->SetMarkerSize(1.1); g->Draw("P same");
      if(ip == 1)leg->AddEntry(g, lab[b], "p");
    }
    TLatex t; t.SetNDC(); t.SetTextSize(0.055);
    t.DrawLatex(0.17, 0.84, one ? "1 GeV/c, stopping beam #mu/#pi" : Form("%d GeV/c, pion beam", P[ip]));
    if(ip == 1)leg->Draw();
  }
  c.SaveAs(Form("%s/B_thr_bdtalt.pdf", outDir)); c.SaveAs(Form("%s/B_thr_bdtalt.png", outDir));
}
