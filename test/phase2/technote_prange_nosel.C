// Nota técnica, capítulo de la selección (1-dic-2026, petición del usuario): momento de rango (hipótesis mu) de todos los
// candidatos a mu del árbol, antes de ninguna selección, dentro y fuera de la beam slice, apilado con la señal abajo:
// capa A (origen de la K 0-1), B-no-A (2-3), C-no-B (resto de signal muons) y fondo. Escala logarítmica: la señal es
// una fracción pequeña. Todas las entradas (sin BDT, no hace falta separar pares e impares).
//
//   root -l -b -q 'test/phase2/technote_prange_nosel.C+("xs_v100to105d01e.root", "figs/sel_prange_nosel")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TPad.h"
#include <cstdio>

int technote_prange_nosel(const char* file, const char* out, double pMin = 100, double pMax = 600){
  gStyle->SetOptStat(0);
  TFile f(file); TTree* t = (TTree*)f.Get("ana");
  const int N = 1000;
  if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
  Int_t nc, pop[N], sig[N], ko[N]; Float_t pr[N];
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_pop", pop); I("cand_truesignalmuon", sig); I("cand_truekorigin", ko); I("cand_prange", pr);
  const int kNC = 4;
  const char* cn[kNC] = {"signal A (K origin 0-1)", "signal B not A (2-3)", "signal C not B (other origins)", "background"};
  const int col[kNC] = {kRed + 1, kRed - 7, kOrange + 1, kAzure - 9};
  TH1D* h[2][kNC]; long n[2][kNC] = {{0}}, nw[2][kNC] = {{0}};
  for(int p = 0; p < 2; p++)for(int c = 0; c < kNC; c++){
    h[p][c] = new TH1D(Form("h%d%d", p, c), "", int((pMax - pMin)/10), pMin, pMax); h[p][c]->SetFillColor(col[c]); h[p][c]->SetLineColor(col[c]); }
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e);
    for(int j = 0; j < nc; j++){
      if(pop[j] < 0 || pop[j] > 1 || pr[j] < pMin || pr[j] >= pMax)continue;
      const int c = sig[j] != 1 ? 3 : (ko[j] == 0 || ko[j] == 1) ? 0 : (ko[j] == 2 || ko[j] == 3) ? 1 : 2;
      h[pop[j]][c]->Fill(pr[j]); n[pop[j]][c]++;
      if(pr[j] >= 205 && pr[j] <= 240)nw[pop[j]][c]++;
    }
  }
  const char* pn[2] = {"in the beam slice", "out of the beam slice"};
  for(int p = 0; p < 2; p++){
    long tot = 0, tw = 0; for(int c = 0; c < kNC; c++){ tot += n[p][c]; tw += nw[p][c]; }
    printf("%s, %.0f-%.0f MeV/c: %ld candidatos; A %ld, B-no-A %ld, C-no-B %ld, fondo %ld; señal B %.2f %%\n", pn[p], pMin, pMax, tot,
           n[p][0], n[p][1], n[p][2], n[p][3], 100.*(n[p][0] + n[p][1])/tot);
    printf("   ventana 205-240: %ld candidatos; A %ld, B-no-A %ld, C-no-B %ld, fondo %ld; señal B %.2f %%\n", tw, nw[p][0], nw[p][1], nw[p][2], nw[p][3],
           100.*(nw[p][0] + nw[p][1])/tw);
  }
  TCanvas cv("cv", "", 1300, 500); cv.Divide(2, 1);
  for(int p = 0; p < 2; p++){
    cv.cd(p + 1); gPad->SetLogy(); gPad->SetLeftMargin(0.12);
    THStack* st = new THStack(Form("st%d", p), Form("All muon candidates, %s, no selection;Momentum from range, #mu hypothesis (MeV/c);Candidates / 10 MeV/c", pn[p]));
    for(int c = 0; c < kNC; c++)st->Add(h[p][c]);   // el primero abajo: la señal
    st->SetMinimum(1); st->Draw("hist");
    TLegend* lg = new TLegend(0.50, 0.70, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
    for(int c = 0; c < kNC; c++)lg->AddEntry(h[p][c], cn[c], "f");
    lg->Draw();
  }
  cv.SaveAs(Form("%s.pdf", out)); cv.SaveAs(Form("%s.png", out));
  return 0;
}
