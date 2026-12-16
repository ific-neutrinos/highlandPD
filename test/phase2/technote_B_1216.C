// technote_B_1216.C (16-dic-2026): figuras de la selección del haz de B para la nota técnica, datos frente a MC, por momento.
// Grupo e/mu/pi (datos: beam_species de la BI; MC: beam_truespecies), con beam slice. MC (pasada con toys, árbol all_syst)
// apilado por la partícula true del haz (pi abajo, mu, e/otra), normalizado al número de datos de cada figura.
//  (1) B_bq_<p>GeV: variables de la calidad del haz con SCE, N-1 (cada una con los otros tres cortes): inicio del primario
//      (x, y, z) normalizado con la media y la sigma de cada muestra y momento (pdUtils.parameters.dat), y el ángulo entre la
//      dirección del primario y la de la BI. Imprime la fracción que pasa la calidad en datos y en MC.
//  (2) B_class_<p>GeV: clasificación del primario (con calidad): puntuación EM de la CNN y final en z con beam_reach (sin la
//      clase e).
//  (3) B_beammom_<p>GeV: p_BI/p_nom de la clase pi (calidad, un solo momento), MC sin pesos y con la corrección de los pesos
//      del haz (momento solo y los tres: beamw_corr[0][k], k = 0 identificación, 1 composición, 2 momento); debajo datos/MC
//      antes y después.
//   cd claude/files/minitrees
//   root -l -b -q '<highlandPD>/test/phase2/technote_B_1216.C+("mc/xs_3GeV_v100to102_d01lw.root", "data/xs_data_3GeV_d01k.root", 3, "<technote>/5_measB/figs")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TLatex.h"
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <string>

namespace tb16 {
  // {mx, my, mz, sx, sy, sz} de pdUtils.parameters.dat, [0] MC, [1] datos
  void Params(int p, int side, double* v){
    static const double mc3[6] = {-30.7, 422.4, 0.0, 3.76, 3.49, 0.20}, d3[6] = {-28.7, 425.2, 2.81, 4.50, 4.99, 1.33};
    static const double mc6[6] = {-30.1, 423.0, 0.0, 4.06, 3.92, 0.20}, d6[6] = {-28.6, 424.6, 0.96, 4.83, 4.88, 1.19};
    static const double mc7[6] = {-30.9, 422.6, 0.0, 3.23, 3.54, 0.20}, d7[6] = {-26.7, 424.6, 1.68, 4.29, 4.35, 1.57};
    const double* s = p == 3 ? (side ? d3 : mc3) : p == 6 ? (side ? d6 : mc6) : (side ? d7 : mc7);
    for(int i = 0; i < 6; i++)v[i] = s[i];
  }
  // histograma de datos y tres del MC (pi, mu, e/otra)
  struct Set { TH1D* d; TH1D* m[3]; };
  Set Make(const char* n, int nb, double lo, double hi){ Set s; s.d = new TH1D(Form("%s_d", n), "", nb, lo, hi); s.d->Sumw2();
    for(int k = 0; k < 3; k++){ s.m[k] = new TH1D(Form("%s_m%d", n, k), "", nb, lo, hi); s.m[k]->Sumw2(); } return s; }
  // dibuja en el pad dado: arriba apilado + datos, abajo datos/MC; cortes en xc (vacío si < -900)
  void Draw(TVirtualPad* pad, Set& s, const char* xt, bool logy, double xc1, double xc2, const char* title, double rlo = 0.4, double rhi = 1.6){
    pad->cd();
    TPad* up = new TPad(Form("up_%s", s.d->GetName()), "", 0, 0.3, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.14); if(logy)up->SetLogy();
    TPad* dn = new TPad(Form("dn_%s", s.d->GetName()), "", 0, 0, 1, 0.3); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.32); dn->SetLeftMargin(0.14);
    up->Draw(); dn->Draw(); up->cd();
    double nm = 0; for(int k = 0; k < 3; k++)nm += s.m[k]->Integral(0, s.m[k]->GetNbinsX() + 1);
    const double sc = nm > 0 ? s.d->Integral(0, s.d->GetNbinsX() + 1)/nm : 1;
    const int col[3] = {600 - 7, 800 - 3, 920};
    THStack* st = new THStack(Form("st_%s", s.d->GetName()), Form("%s;;beam particles", title));
    for(int k = 0; k < 3; k++){ s.m[k]->Scale(sc); s.m[k]->SetFillColor(col[k]); s.m[k]->SetLineColor(col[k]); st->Add(s.m[k], "hist"); }
    st->SetMinimum(logy ? 1 : 0); st->SetMaximum((logy ? 5 : 1.35)*std::max(st->GetMaximum(), s.d->GetMaximum()));
    st->Draw(); st->GetXaxis()->SetLabelSize(0); st->GetYaxis()->SetTitleSize(0.05); st->GetYaxis()->SetLabelSize(0.045);
    s.d->SetMarkerStyle(20); s.d->SetMarkerSize(0.6); s.d->SetLineColor(1); s.d->Draw("e1 same");
    for(double xc : {xc1, xc2})if(xc > -900){ TLine* l = new TLine(xc, logy ? 1 : 0, xc, st->GetMaximum()/(logy ? 3 : 1.1)); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw(); }
    TLegend* lg = new TLegend(0.62, 0.64, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
    lg->AddEntry(s.d, "data", "pe"); lg->AddEntry(s.m[2], "e^{+} / other (MC)", "f"); lg->AddEntry(s.m[1], "#mu^{+} (MC)", "f"); lg->AddEntry(s.m[0], "#pi^{+} (MC)", "f"); lg->Draw();
    dn->cd(); TH1D* r = (TH1D*)s.d->Clone(Form("r_%s", s.d->GetName())); TH1D* mt = (TH1D*)s.m[0]->Clone(Form("mt_%s", s.d->GetName()));
    mt->Add(s.m[1]); mt->Add(s.m[2]); r->Divide(mt); r->SetTitle(Form(";%s;data/MC", xt));
    r->SetMinimum(rlo); r->SetMaximum(rhi); r->GetXaxis()->SetTitleSize(0.12); r->GetXaxis()->SetLabelSize(0.10);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.55); r->GetYaxis()->SetNdivisions(505); r->Draw("e1");
    TLine* one = new TLine(r->GetXaxis()->GetXmin(), 1, r->GetXaxis()->GetXmax(), 1); one->SetLineStyle(2); one->Draw();
  }
}

int technote_B_1216(const char* mc, const char* data, int p, const char* outDir, double emCut = 0.8, double zMu = 550){
  using namespace tb16;
  gStyle->SetOptStat(0); gStyle->SetTitleFontSize(0.06); gStyle->SetTitleX(0.55); gStyle->SetTitleAlign(23);
  Set nx = Make("nx", 60, -6, 6), ny = Make("ny", 60, -6, 6), nz = Make("nz", 60, -6, 6), an = Make("an", 45, 0, 45);
  Set em = Make("em", 50, 0, 1), ez = Make("ez", 80, -50, 750);
  TH1D* pd = new TH1D("pd", "", 40, 0.8, 1.2); pd->Sumw2();
  TH1D* pm[3]; for(int k = 0; k < 3; k++){ pm[k] = new TH1D(Form("pm%d", k), "", 40, 0.8, 1.2); pm[k]->Sumw2(); }   // sin pesos, momento, los tres
  double nSl[2] = {0, 0}, nQ[2] = {0, 0}, nQs[2] = {0, 0};
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get(side ? "ana" : "all_syst"); if(!t){ printf("ERROR: sin árbol en %s\n", f.GetName()); return 1; }
    Int_t sp, hs, q, nmo, tpdg = 0, ntoys = 1; Float_t st[3], cbi, cnn[3], end[4], reach[3] = {-999, -999, -999}, mom, pnom;
    static Float_t bwc[200][3];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("hasslice", &hs); I("beam_quality_sce", &q); I(side ? "beam_species" : "beam_truespecies", &sp); I("beam_start_sce", st);
    I("beam_cos_bi", &cbi); I("seltrk_CNNscore", cnn); I("seltrk_endpos", end); if(t->GetBranch("beam_reach"))I("beam_reach", reach);
    I("beam_mom", &mom); I("beam_nominal_mom", &pnom); I("beam_nmomenta", &nmo);
    if(side == 0){ I("beam_truepdg", &tpdg); I("NTOYS", &ntoys); I("beamw_corr", bwc); }
    double par[6]; Params(p, side, par);
    const double cosCut = 0.95, angCut = std::acos(cosCut)*180/M_PI;
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(sp != 0 || !hs)continue;
      const int a = std::abs(tpdg), k = a == 211 ? 0 : a == 13 ? 1 : 2;
      double w = 1, wm = 1; if(side == 0){ w = bwc[0][0]*bwc[0][1]*bwc[0][2]; wm = bwc[0][2]; }
      const double v[3] = {(st[0] - par[0])/par[3], (st[1] - par[1])/par[4], (st[2] - par[2])/par[5]};
      const double ang = cbi >= -1 && cbi <= 1 ? std::acos(cbi)*180/M_PI : -1;
      const bool okc[4] = {std::fabs(v[0]) < 3, std::fabs(v[1]) < 3, std::fabs(v[2]) < 3, cbi > cosCut};
      nSl[side] += w; const bool qq = okc[0] && okc[1] && okc[2] && okc[3]; if(qq)nQs[side] += w; if(q == 1)nQ[side] += w;
      auto Fill = [&](Set& s, double x){ if(side)s.d->Fill(x); else s.m[k]->Fill(x, w); };
      auto Nm1 = [&](int skip){ for(int i = 0; i < 4; i++)if(i != skip && !okc[i])return false; return true; };
      if(Nm1(0))Fill(nx, v[0]); if(Nm1(1))Fill(ny, v[1]); if(Nm1(2))Fill(nz, v[2]); if(Nm1(3) && ang >= 0)Fill(an, ang);
      if(q != 1)continue;
      Fill(em, cnn[1]);
      if(cnn[1] > emCut)continue;
      const float z1 = reach[2] > -900 ? reach[2] : end[2];
      Fill(ez, z1);
      if(z1 > zMu || nmo != 1)continue;
      // MC de 3 y 7 GeV: beam_mom en fracción del nominal (como beam_bi.C)
      const bool frac = side == 0 && pnom > 1.5 && mom > 0 && mom < 0.5*pnom; const double x = frac ? mom : mom/pnom;
      if(side)pd->Fill(x); else{ pm[0]->Fill(x); pm[1]->Fill(x, wm); pm[2]->Fill(x, w); }
    }
  }
  printf("==== %d GeV/c, e/mu/pi con beam slice: calidad con SCE (beam_quality_sce) datos %.4f MC %.4f (MC con pesos); con los cortes recalculados aquí datos %.4f MC %.4f\n",
         p, nQ[1]/nSl[1], nQ[0]/nSl[0], nQs[1]/nSl[1], nQs[0]/nSl[0]);
  gSystem->mkdir(outDir, true);
  const char* tt = Form("%d GeV/#it{c}", p);
  { TCanvas* c = new TCanvas("cbq", "", 1600, 450); c->Divide(4, 1);
    Draw(c->cd(1), nx, "(x_{start} - #mu_{x})/#sigma_{x}", true, -3, 3, Form("%s: x", tt));
    Draw(c->cd(2), ny, "(y_{start} - #mu_{y})/#sigma_{y}", true, -3, 3, Form("%s: y", tt));
    Draw(c->cd(3), nz, "(z_{start} - #mu_{z})/#sigma_{z}", true, -3, 3, Form("%s: z", tt));
    Draw(c->cd(4), an, "angle primary - BI (deg)", true, std::acos(0.95)*180/M_PI, -999, Form("%s: direction", tt), 0, 5);
    c->SaveAs(Form("%s/B_bq_%dGeV.pdf", outDir, p)); c->SaveAs(Form("%s/B_bq_%dGeV.png", outDir, p)); }
  { TCanvas* c = new TCanvas("ccl", "", 1100, 450); c->Divide(2, 1);
    Draw(c->cd(1), em, "EM score of the CNN (primary)", true, emCut, -999, Form("%s: e^{+} class", tt));
    Draw(c->cd(2), ez, "z of the end of the beam track, extended (cm)", true, zMu, -999, Form("%s: #mu^{+} class", tt));
    c->SaveAs(Form("%s/B_class_%dGeV.pdf", outDir, p)); c->SaveAs(Form("%s/B_class_%dGeV.png", outDir, p)); }
  { TCanvas* c = new TCanvas("cmo", "", 600, 550);
    TPad* up = new TPad("upm", "", 0, 0.35, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.14);
    TPad* dn = new TPad("dnm", "", 0, 0, 1, 0.35); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.28); dn->SetLeftMargin(0.14); up->Draw(); dn->Draw();
    const double nd = pd->Integral(); const int col[3] = {920 + 2, 600, 632};
    for(int k = 0; k < 3; k++){ pm[k]->Scale(nd/pm[k]->Integral()); pm[k]->SetLineColor(col[k]); pm[k]->SetLineWidth(2); }
    up->cd(); pm[0]->SetTitle(Form("%s, pion class;;events", tt)); pm[0]->SetMaximum(1.3*std::max(pm[0]->GetMaximum(), pd->GetMaximum()));
    pm[0]->GetXaxis()->SetLabelSize(0); pm[0]->Draw("hist"); pm[1]->Draw("hist same"); pm[2]->Draw("hist same");
    pd->SetMarkerStyle(20); pd->SetMarkerSize(0.7); pd->Draw("e1 same");
    TLegend* lg = new TLegend(0.16, 0.6, 0.5, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
    lg->AddEntry(pd, "data (BI)", "pe"); lg->AddEntry(pm[0], "MC, no weights", "l"); lg->AddEntry(pm[1], "MC, momentum weight", "l"); lg->AddEntry(pm[2], "MC, all beam weights", "l"); lg->Draw();
    dn->cd(); TH1D* r0 = (TH1D*)pd->Clone("r0"); r0->Divide(pm[0]); TH1D* r2 = (TH1D*)pd->Clone("r2"); r2->Divide(pm[2]);
    r0->SetTitle(";#it{p}_{BI}/#it{p}_{nominal};data/MC"); r0->SetMarkerStyle(24); r0->SetMarkerColor(col[0]); r0->SetLineColor(col[0]);
    r2->SetMarkerStyle(20); r2->SetMarkerColor(col[2]); r2->SetLineColor(col[2]);
    r0->SetMinimum(0.); r0->SetMaximum(2.); r0->GetXaxis()->SetTitleSize(0.10); r0->GetXaxis()->SetLabelSize(0.09);
    r0->GetYaxis()->SetTitleSize(0.09); r0->GetYaxis()->SetLabelSize(0.08); r0->GetYaxis()->SetTitleOffset(0.6); r0->GetYaxis()->SetNdivisions(505);
    r0->Draw("e1"); r2->Draw("e1 same"); TLine* one = new TLine(0.8, 1, 1.2, 1); one->SetLineStyle(2); one->Draw();
    TLegend* l2 = new TLegend(0.16, 0.75, 0.6, 0.97); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.07); l2->SetNColumns(2);
    l2->AddEntry(r0, "before", "pe"); l2->AddEntry(r2, "after", "pe"); l2->Draw();
    c->SaveAs(Form("%s/B_beammom_%dGeV.pdf", outDir, p)); c->SaveAs(Form("%s/B_beammom_%dGeV.png", outDir, p));
    // compatibilidad después del peso (chi2 en los intervalos con datos)
    for(int k = 0; k < 3; k++){ double c2 = 0; int n = 0; for(int b = 1; b <= 40; b++){ const double d = pd->GetBinContent(b), m = pm[k]->GetBinContent(b);
        const double e2 = std::pow(pd->GetBinError(b), 2) + std::pow(pm[k]->GetBinError(b), 2); if(d < 20 || e2 <= 0)continue; c2 += (d - m)*(d - m)/e2; n++; }
      double c2i = 0; int ni = 0; for(int b = 1; b <= 40; b++){ const double xc = pd->GetBinCenter(b); if(xc < 0.84 || xc > 1.16)continue; const double d = pd->GetBinContent(b), m = pm[k]->GetBinContent(b);
        const double e2 = std::pow(pd->GetBinError(b), 2) + std::pow(pm[k]->GetBinError(b), 2); if(d < 20 || e2 <= 0)continue; c2i += (d - m)*(d - m)/e2; ni++; }
      printf("   p_BI/p_nom, clase pi: MC %s: media datos %.4f MC %.4f, rms datos/MC %.3f, chi2/n %.1f/%d (en 0,84-1,16: %.1f/%d)\n", k == 0 ? "sin pesos" : k == 1 ? "peso del momento" : "los tres pesos",
             pd->GetMean(), pm[k]->GetMean(), pd->GetRMS()/pm[k]->GetRMS(), c2, n, c2i, ni); }
  }
  return 0;
}
