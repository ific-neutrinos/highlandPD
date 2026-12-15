// beam_endz.C (15-dic-2026): final en z del primario del haz e/mu/pi (slice + calidad con SCE), datos frente a MC, para
// separar mu de verdad de pi mal etiquetados en la subclase "mu" (final > zMu) de measB_data.C / beam_composition.C.
// Final = beam_reach z (empalmado) o, si no hay, seltrk_endpos z; sin los e (CNN EM del primario > emCut).
// MC apilado por la verdad (|beam_truepdg|: mu, pi, e/otra), normalizado al número de datos; cociente debajo.
// Los mu atraviesan (pico a la salida del TPC, z ~ 695); los pi que interaccionan se reparten por todo z.
//   root -l -b -q 'beam_endz.C+("mc/xs_v100to109d01l.root", "data/xs_data_6GeV_d01k.root", "6 GeV", "../../plots/beam_endz/endz_6GeV")'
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
#include <cstdio>
#include <cmath>
#include <algorithm>

int beam_endz(const char* mc, const char* data, const char* tag, const char* outBase, double emCut = 0.8, double zMu = 550){
  gStyle->SetOptStat(0);
  const int nb = 80; const double lo = -50, hi = 750;
  TH1D* hd = new TH1D("hd", "", nb, lo, hi); TH1D* hmu = new TH1D("hmu", "", nb, lo, hi); TH1D* hpi = new TH1D("hpi", "", nb, lo, hi);
  TH1D* he = new TH1D("he", "", nb, lo, hi);
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get("ana"); if(!t)return 1;
    Int_t sp, hs, q, tpdg = 0; Float_t end[4], cnn[3], reach[3] = {-999, -999, -999};
    const bool hasReach = t->GetBranch("beam_reach");
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("hasslice", &hs); I("beam_quality_sce", &q); I(side ? "beam_species" : "beam_truespecies", &sp);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach); if(side == 0)I("beam_truepdg", &tpdg);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(sp != 0 || !hs || q != 1 || cnn[1] > emCut)continue;
      const float z1 = reach[2] > -900 ? reach[2] : end[2];
      if(side){ hd->Fill(z1); continue; }
      const int a = std::abs(tpdg); (a == 13 ? hmu : a == 211 ? hpi : he)->Fill(z1);
    }
  }
  const double sc = hd->Integral(0, nb + 1)/(hmu->Integral(0, nb + 1) + hpi->Integral(0, nb + 1) + he->Integral(0, nb + 1));
  hmu->Scale(sc); hpi->Scale(sc); he->Scale(sc);
  // Números: fracción con final > zMu; y en la ventana de salida (z > 650) frente a 300-550 (zona de interacción de pi)
  auto F = [&](TH1D* h, double a, double b){ return h->Integral(h->FindBin(a + 1e-3), h->FindBin(b - 1e-3)); };
  TH1D* hm = (TH1D*)hmu->Clone("hm"); hm->Add(hpi); hm->Add(he);
  printf("== %s: datos %.0f; final > %.0f: datos %.4f, MC %.4f (mu %.4f, pi %.4f)\n", tag, hd->Integral(0, nb + 1), zMu,
         F(hd, zMu, hi)/hd->Integral(0, nb + 1), F(hm, zMu, hi)/hm->Integral(0, nb + 1), F(hmu, zMu, hi)/hm->Integral(0, nb + 1),
         F(hpi, zMu, hi)/hm->Integral(0, nb + 1));
  const double zz[6] = {-50, 300, 550, 650, 690, 750};
  for(int k = 0; k + 1 < 6; k++)
    printf("   z en [%4.0f, %4.0f]: datos %8.0f | MC %8.1f (mu %7.1f, pi %7.1f, e/otra %6.1f) | datos/MC %.3f\n", zz[k], zz[k + 1],
           F(hd, zz[k], zz[k + 1]), F(hm, zz[k], zz[k + 1]), F(hmu, zz[k], zz[k + 1]), F(hpi, zz[k], zz[k + 1]), F(he, zz[k], zz[k + 1]),
           F(hd, zz[k], zz[k + 1])/F(hm, zz[k], zz[k + 1]));
  TCanvas* c = new TCanvas("c", "", 900, 750);
  TPad* up = new TPad("up", "", 0, 0.3, 1, 1); up->SetBottomMargin(0.02); up->SetLogy();
  TPad* dn = new TPad("dn", "", 0, 0, 1, 0.3); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.3); up->Draw(); dn->Draw(); up->cd();
  hpi->SetFillColor(600 - 7); hpi->SetLineColor(600 - 7); hmu->SetFillColor(800 - 3); hmu->SetLineColor(800 - 3);
  he->SetFillColor(920); he->SetLineColor(920);
  const bool en = getenv("BEAM_PLOT_EN");   // figura de la nota técnica: en inglés, png y pdf
  THStack* st = new THStack("st", en ? Form("%s/#it{c}: e/#mu/#pi beam without EM-like, beam slice + quality;;events", tag) : Form("%s: haz e/mu/pi sin e (CNN EM), slice + calidad;;eventos", tag));
  st->Add(hpi); st->Add(hmu); st->Add(he); st->SetMinimum(10); st->Draw("hist"); st->GetXaxis()->SetLabelSize(0);
  hd->SetMarkerStyle(20); hd->SetMarkerSize(0.7); hd->Draw("e1 same");
  TLine* l = new TLine(zMu, 10, zMu, st->GetMaximum()); l->SetLineStyle(2); l->Draw();
  TLegend* lg = en ? new TLegend(0.42, 0.62, 0.68, 0.88) : new TLegend(0.15, 0.70, 0.45, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
  lg->AddEntry(hd, en ? "data" : "datos", "pe"); lg->AddEntry(he, en ? "e / other (MC)" : "e / otra (MC)", "f"); lg->AddEntry(hmu, "#mu (MC)", "f"); lg->AddEntry(hpi, "#pi (MC)", "f"); lg->Draw();
  dn->cd(); TH1D* r = (TH1D*)hd->Clone("r"); r->Divide(hm); r->SetTitle(en ? ";#it{z} of the end of the beam track (cm);data/MC" : ";final del primario en z (cm);datos/MC");
  r->SetMinimum(0); r->SetMaximum(3); r->GetXaxis()->SetTitleSize(0.12); r->GetXaxis()->SetLabelSize(0.10);
  r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.4); r->Draw("e1");
  TLine* one = new TLine(lo, 1, hi, 1); one->SetLineStyle(2); one->Draw();
  gSystem->mkdir(gSystem->DirName(outBase), true); c->SaveAs(Form("%s.png", outBase)); if(en)c->SaveAs(Form("%s.pdf", outBase));
  return 0;
}
