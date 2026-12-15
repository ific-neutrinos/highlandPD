// beam_bi.C (15-dic-2026): haz de B, datos frente a MC, con beam slice + calidad con SCE.
// (1) Momento del haz p_BI / p_nominal (beam_mom / beam_nominal_mom; el MC emula la resolución de las fibras): datos (especie
//     de la BI) frente a MC (especie true), para e/mu/pi y para la clase pi reconstruida (como measB_data.C), K y p; MC
//     normalizado al número de datos de cada figura; cociente = peso por intervalo de p_BI/p_nom (tabla impresa).
//     nMomOne: en datos (y MC) solo eventos con exactamente un momento (beam_nmomenta == 1), como la nota de 1 GeV.
// datOut (15-dic): tabla de BeamMomentumWeight (pdSystematics/data/BeamMomentum_d01.dat; se AÑADE al fichero):
//     p_nom - 0,5, p_nom + 0,5, x_min, x_max, peso = datos/MC (MC normalizado a los datos), error estadístico; intervalos de
//     binW en 0,8-1,2 de la clase pi reco; sin fila (peso 1) si datos o MC < minN.
// (2) TOF de los datos por especie de la BI (ampliado en tofLo-tofHi ns), con el momento: contaminación de p y K en la
//     etiqueta e/mu/pi (eficiencia y pureza del PID de la BI; el MC no emula ni Cherenkov ni TOF).
//   root -l -b -q 'beam_bi.C+("mc/xs_v100to109d01l.root", "data/xs_data_6GeV_d01k.root", "6 GeV", "../../plots/beam_bi/bi_6GeV")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cstdio>
#include <cmath>
#include <algorithm>

int beam_bi(const char* mc, const char* data, const char* tag, const char* outBase, int nMomOne = 1, double emCut = 0.8,
            double zMu = 550, double tofLo = 90, double tofHi = 110, const char* datOut = "", double binW = 0.02, double minN = 50){
  gStyle->SetOptStat(0);
  // [side][grupo]: 0 e/mu/pi, 1 clase pi reco, 2 K, 3 p
  const int nb = 50; const double lo = 0.80, hi = 1.20;
  TH1D* hp[2][4]; const char* gn[4] = {"e/mu/pi", "clase pi reco", "K", "p"};
  for(int s = 0; s < 2; s++)for(int g = 0; g < 4; g++){ hp[s][g] = new TH1D(Form("hp_%d_%d", s, g), "", nb, lo, hi); hp[s][g]->Sumw2(); }
  TH1D* ht[4]; const char* sn[4] = {"e/mu/pi", "K", "p", "ambigua K/p"};
  for(int k = 0; k < 4; k++){ ht[k] = new TH1D(Form("ht_%d", k), "", 200, tofLo, tofHi); }
  TH2D* htp = new TH2D("htp", "", 60, lo, hi, 100, tofLo, tofHi);
  double nAll[2] = {0, 0}, nOne[2] = {0, 0}, nFrac = 0;
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get("ana"); if(!t)return 1;
    Int_t sp, hs, q, nm; Float_t pm, pnom, tof, end[4], cnn[3], reach[3] = {-999, -999, -999};
    const bool hasReach = t->GetBranch("beam_reach");
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("hasslice", &hs); I("beam_quality_sce", &q); I(side ? "beam_species" : "beam_truespecies", &sp); I("beam_nmomenta", &nm);
    I("beam_mom", &pm); I("beam_nominal_mom", &pnom); I("beam_tof", &tof);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(!hs || q != 1 || sp < 0)continue;
      nAll[side]++; if(nm == 1)nOne[side]++;
      if(side == 1 && sp <= 3){ ht[sp]->Fill(tof); if(sp == 0)htp->Fill(pm/pnom, tof); }
      if(nMomOne && nm != 1)continue;
      // MC de 3 y 7 GeV (15-dic): beam_mom viene en fracción del nominal (~1), no en GeV/c como a 6 GeV
      const bool frac = side == 0 && pnom > 1.5 && pm > 0 && pm < 0.5*pnom; if(frac)nFrac++;
      const double x = frac ? pm : pm/pnom;
      if(sp == 0){ hp[side][0]->Fill(x);
        const float z1 = reach[2] > -900 ? reach[2] : end[2];
        if(!(cnn[1] > emCut) && !(z1 > zMu))hp[side][1]->Fill(x); }
      else if(sp == 1)hp[side][2]->Fill(x); else if(sp == 2)hp[side][3]->Fill(x);
    }
  }
  printf("==== Haz %s (slice + calidad SCE): eventos con un solo momento: datos %.4f, MC %.4f%s\n", tag, nOne[1]/nAll[1], nOne[0]/nAll[0],
         nMomOne ? " (se usan solo esos)" : "");
  if(nFrac > 0)printf("  AVISO: %.0f eventos del MC con beam_mom en fracción del nominal (se usa tal cual)\n", nFrac);
  // (1) momento
  TCanvas* c1 = new TCanvas("c1", "", 1600, 800); c1->Divide(4, 1);
  for(int g = 0; g < 4; g++){
    TH1D *d = hp[1][g], *m = hp[0][g];
    if(d->Integral() < 10 || m->Integral() < 10){ printf("  %-14s sin estadística (datos %.0f, MC %.0f)\n", gn[g], d->Integral(), m->Integral()); continue; }
    m->Scale(d->Integral(0, nb + 1)/m->Integral(0, nb + 1));
    printf("  %-14s datos %7.0f: media %.4f rms %.4f | MC: media %.4f rms %.4f | datos - MC media %+.4f, rms datos/MC %.3f\n", gn[g],
           d->Integral(), d->GetMean(), d->GetRMS(), m->GetMean(), m->GetRMS(), d->GetMean() - m->GetMean(), d->GetRMS()/m->GetRMS());
    if(g == 1){
      printf("     peso (datos/MC) por intervalo de p_BI/p_nom, clase pi reco:\n");
      for(int i = 1; i <= nb; i++){ if(m->GetBinContent(i) < 20 && d->GetBinContent(i) < 20)continue;
        const double w = m->GetBinContent(i) > 0 ? d->GetBinContent(i)/m->GetBinContent(i) : 0;
        const double ew = m->GetBinContent(i) > 0 && d->GetBinContent(i) > 0 ? w*std::sqrt(1/d->GetBinContent(i) + std::pow(m->GetBinError(i)/m->GetBinContent(i), 2)) : 0;
        printf("       [%.3f, %.3f]  datos %7.0f  MC %8.1f  peso %.3f +- %.3f\n", m->GetBinLowEdge(i), m->GetBinLowEdge(i + 1), d->GetBinContent(i), m->GetBinContent(i), w, ew); }
    }
    TVirtualPad* p = c1->cd(g + 1);
    TPad* up = new TPad(Form("u%d", g), "", 0, 0.3, 1, 1); up->SetBottomMargin(0.02);
    TPad* dn = new TPad(Form("d%d", g), "", 0, 0, 1, 0.3); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.3);
    p->cd(); up->Draw(); dn->Draw(); up->cd();
    m->SetLineColor(kAzure + 1); m->SetFillColor(kAzure - 9); m->SetTitle(Form("%s, %s;;eventos", tag, gn[g]));
    m->SetMaximum(1.3*std::max(m->GetMaximum(), d->GetMaximum())); m->GetXaxis()->SetLabelSize(0); m->Draw("hist");
    d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->Draw("e1 same");
    TLegend* l = new TLegend(0.6, 0.75, 0.89, 0.89); l->SetBorderSize(0); l->SetFillStyle(0); l->AddEntry(d, "datos (BI)", "pe"); l->AddEntry(m, "MC (true)", "f"); l->Draw();
    dn->cd(); TH1D* r = (TH1D*)d->Clone(Form("r%d", g)); r->Divide(m); r->SetTitle(";p_{BI}/p_{nominal};datos/MC");
    r->SetMinimum(0); r->SetMaximum(2); r->GetXaxis()->SetTitleSize(0.12); r->GetXaxis()->SetLabelSize(0.10);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.5); r->Draw("e1");
    TLine* one = new TLine(lo, 1, hi, 1); one->SetLineStyle(2); one->Draw();
  }
  gSystem->mkdir(gSystem->DirName(outBase), true); c1->SaveAs(Form("%s_mom.png", outBase));
  // figura de la nota técnica (BEAM_PLOT_EN=1): clase pi reco, en inglés, png y pdf (<outBase>_mom_pi)
  if(getenv("BEAM_PLOT_EN")){
    TCanvas* c3 = new TCanvas("c3", "", 700, 650);
    TPad* up = new TPad("u3", "", 0, 0.3, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.14);
    TPad* dn = new TPad("d3", "", 0, 0, 1, 0.3); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.32); dn->SetLeftMargin(0.14);
    up->Draw(); dn->Draw(); up->cd();
    TH1D* m = (TH1D*)hp[0][1]->Clone("m3"); TH1D* d = (TH1D*)hp[1][1]->Clone("d3h");
    m->SetLineColor(kAzure + 1); m->SetFillColor(kAzure - 9); m->SetTitle(Form("%s/#it{c}, pion class;;events", tag));
    m->SetMaximum(1.3*std::max(m->GetMaximum(), d->GetMaximum())); m->GetXaxis()->SetLabelSize(0); m->GetYaxis()->SetTitleOffset(1.4); m->Draw("hist");
    d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->Draw("e1 same");
    TLegend* l = new TLegend(0.62, 0.75, 0.89, 0.88); l->SetBorderSize(0); l->SetFillStyle(0);
    l->AddEntry(d, "data (BI)", "pe"); l->AddEntry(m, "MC, normalised", "f"); l->Draw();
    dn->cd(); TH1D* r = (TH1D*)d->Clone("r3"); r->Divide(m); r->SetTitle(";#it{p}_{BI}/#it{p}_{nominal};data/MC");
    r->SetMinimum(0); r->SetMaximum(2.5); r->GetXaxis()->SetTitleSize(0.12); r->GetXaxis()->SetLabelSize(0.10);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.6); r->Draw("e1");
    TLine* one = new TLine(lo, 1, hi, 1); one->SetLineStyle(2); one->Draw();
    c3->SaveAs(Form("%s_mom_pi.png", outBase)); c3->SaveAs(Form("%s_mom_pi.pdf", outBase));
  }
  if(datOut[0]){
    const int nw = (int)std::lround((hi - lo)/binW);
    TH1D* wd = (TH1D*)hp[1][1]->Rebin(nb/nw, "wd"); TH1D* wm = (TH1D*)hp[0][1]->Rebin(nb/nw, "wm");   // hp[0][1] ya normalizado
    FILE* fo = fopen(datOut, "a"); double pn = 0;
    { TFile f(data); TTree* t = (TTree*)f.Get("ana"); Float_t v; t->SetBranchAddress("beam_nominal_mom", &v); t->GetEntry(0); pn = v; }
    int nl = 0;
    for(int i = 1; i <= wd->GetNbinsX(); i++){
      const double d = wd->GetBinContent(i), m = wm->GetBinContent(i);
      const double mRaw = wm->GetBinError(i) > 0 ? std::pow(m/wm->GetBinError(i), 2) : 0;   // entradas efectivas del MC
      if(d < minN || mRaw < minN)continue;
      const double w = d/m, ew = w*std::sqrt(1/d + 1/mRaw);
      fprintf(fo, "%.1f\t%.1f\t%.3f\t%.3f\t%.4f\t%.4f\n", pn - 0.5, pn + 0.5, wd->GetBinLowEdge(i), wd->GetBinLowEdge(i + 1), w, ew); nl++;
    }
    fclose(fo); printf("  tabla de BeamMomentumWeight: %d filas añadidas a %s (p_nom %.0f)\n", nl, datOut, pn);
  }
  // (2) TOF de los datos por especie
  TCanvas* c2 = new TCanvas("c2", "", 1400, 600); c2->Divide(2, 1); c2->cd(1)->SetLogy();
  const int col[4] = {kBlack, kRed + 1, kAzure + 1, kGreen + 2};
  TLegend* l2 = new TLegend(0.6, 0.7, 0.89, 0.89); l2->SetBorderSize(0); l2->SetFillStyle(0); bool first = true;
  for(int k = 0; k < 4; k++){ if(ht[k]->GetEntries() == 0)continue;
    ht[k]->SetLineColor(col[k]); ht[k]->SetLineWidth(2); ht[k]->SetTitle(Form("%s, datos: TOF por especie de la BI;TOF (ns);eventos", tag));
    ht[k]->Draw(first ? "hist" : "hist same"); first = false; l2->AddEntry(ht[k], Form("%s (%.0f)", sn[k], ht[k]->GetEntries()), "l");
    printf("  TOF %-12s en [%g, %g]: %.0f de %.0f; media %.2f, rms %.2f, pico %.2f ns\n", sn[k], tofLo, tofHi, ht[k]->Integral(),
           ht[k]->GetEntries(), ht[k]->GetMean(), ht[k]->GetRMS(), ht[k]->GetBinCenter(ht[k]->GetMaximumBin())); }
  l2->Draw();
  c2->cd(2)->SetLogz(); htp->SetTitle(Form("%s, datos e/mu/pi (BI);p_{BI}/p_{nominal};TOF (ns)", tag)); htp->Draw("colz");
  c2->SaveAs(Form("%s_tof.png", outBase));
  return 0;
}
