// Figura de entrada del capítulo de la medida C (1-dic-2026): los pares K -> mu antes de la medida, dentro y fuera de la
// beam slice, con la selección de mu de hoy: dentro, el BDT (dos mitades, k-fold por clave como en measC_mock.C, sobre la
// preselección: nivel >= 1, chi2_mu < 20, extremos a más de 10 cm de las caras); fuera, la cadena de cortes sin la ventana
// (nivel >= 9: fuera aún no hay un BDT final). Madre forzada (la más cercana): traza, a < 5 cm del inicio del mu,
// chi2_K < chi2_p y más larga que 5 cm. Momento de rango del mu (hipótesis mu) y longitud de la madre forzada, apilados
// con la señal abajo: par correcto (signal muon y su K madre), signal muon con otra madre, pi+ de una K+, resto del fondo.
// Todos los orígenes de la K cuentan (la señal de C es la capa C entera).
//
//   root -l -b -q 'test/phase2/technote_measC_pairs.C+("xs_v100to105d01e.root", "figs/measC_pairs_overview", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", "opt_bdt_final_h1/dataset/weights/bdt0_BDT.weights.xml", "xs_v100to105d01c.root")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLatex.h"
#include <algorithm>
#include <vector>
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <cstdio>

int technote_measC_pairs(const char* file, const char* out, const char* w1, const char* w2, const char* kfoldRef, double cut = 0.19, double cut2 = 0.20){
  gStyle->SetOptStat(0);
  TFile f(file); TTree* t = (TTree*)f.Get("ana");
  const int N = 1000;
  if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
  Int_t nc, pop[N], lev[N], sig[N], fTrk[N], fTK[N], tPdg[N], tPar[N], asn5[N], kn[N], nm10[N], run, sub, evt;
  Float_t pr[N], chi2mu[N], fs[N], fa[N], fD[N], fL[N], fC2K[N], fC2P[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
  const std::map<kfold::Key, int> kHalf = kfold::Load(kfoldRef);
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", w1); rd2.BookMVA("BDT", w2);
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
  I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_fmc_dist", fD); I("cand_fmc_length", fL); I("cand_fmc_chi2k", fC2K);
  I("cand_fmc_chi2p", fC2P); I("cand_fmc_istrack", fTrk); I("cand_fmc_truek", fTK); I("cand_truepdg", tPdg); I("cand_trueparentpdg", tPar);
  I("run", &run); I("subrun", &sub); I("evt", &evt);
  I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn); I("cand_cnn_michel", cnnm); I("cand_michel_own", mown);
  I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop); I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
  const int kNC = 4;
  const char* cn[kNC] = {"correct pair (signal #mu and its K)", "signal #mu, other mother", "#pi^{+} of a K^{+} decay", "other background"};
  const int col[kNC] = {kRed - 4, kOrange + 1, kMagenta - 7, kAzure - 9};
  TH1D* hp[2][kNC]; TH1D* hl[2][kNC];
  for(int p = 0; p < 2; p++)for(int c = 0; c < kNC; c++){
    hp[p][c] = new TH1D(Form("hp%d%d", p, c), "", 25, 150, 400); hl[p][c] = new TH1D(Form("hl%d%d", p, c), "", 40, 0, 200);
    for(TH1D* h : {hp[p][c], hl[p][c]}){ h->SetFillColor(col[c]); h->SetLineColor(col[c]); }
  }
  long n[2][kNC] = {{0}}, nWin[2][kNC] = {{0}};
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e);
    const int h = kfold::Half(kHalf, run, sub, evt); const bool useTwin = h >= 0 ? h == 0 : e % 2 == 0;
    for(int j = 0; j < nc; j++){
      if(pop[j] < 0 || pop[j] > 1 || pr[j] < 150 || pr[j] > 400)continue;
      if(fD[j] < 0 || fD[j] > 5 || fTrk[j] != 1 || fL[j] < 5 || fC2K[j] < 0 || fC2K[j] >= fC2P[j])continue;
      if(pop[j] == 1 && lev[j] < 9)continue;   // fuera: cadena de cortes sin la ventana
      if(pop[j] == 0){
        if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10)continue;
        buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
        if(useTwin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
      }
      const int c = (sig[j] == 1 && fTK[j] == 1) ? 0 : sig[j] == 1 ? 1 : (tPdg[j] == 211 && tPar[j] == 321) ? 2 : 3;
      hp[pop[j]][c]->Fill(pr[j]); n[pop[j]][c]++;
      if(pr[j] >= 205 && pr[j] <= 240){ hl[pop[j]][c]->Fill(fL[j]); nWin[pop[j]][c]++; }
    }
  }
  const char* pn[2] = {"in the beam slice (BDT)", "out of the beam slice (cut chain)"};
  for(int p = 0; p < 2; p++){
    long tot = 0, totW = 0; for(int c = 0; c < kNC; c++){ tot += n[p][c]; totW += nWin[p][c]; }
    printf("%s: %ld pares (correctos %ld, signal mu con otra madre %ld, pi+ de K %ld, resto %ld); en la ventana 205-240: %ld (correctos %ld, %.1f %%)\n",
           pn[p], tot, n[p][0], n[p][1], n[p][2], n[p][3], totW, nWin[p][0], 100.*nWin[p][0]/std::max(1L, totW));
  }
  // ventanas de momento: pares correctos y pureza (1-dic)
  for(int p = 0; p < 2; p++)for(auto w : std::vector<std::pair<double, double>>{{205, 240}, {200, 250}, {190, 260}}){
    double nOK = 0, nAll = 0; const int b0 = hp[p][0]->FindBin(w.first + 0.1), b1 = hp[p][0]->FindBin(w.second - 0.1);
    for(int c = 0; c < kNC; c++){ const double x = hp[p][c]->Integral(b0, b1); nAll += x; if(c == 0)nOK += x; }
    printf("  %s, ventana %.0f-%.0f MeV/c (bins de 10): %.0f pares, %.0f correctos (%.1f %%)\n", pn[p], hp[p][0]->GetBinLowEdge(b0), hp[p][0]->GetBinLowEdge(b1 + 1), nAll, nOK, 100*nOK/std::max(1., nAll));
  }
  TCanvas cv("cv", "", 1300, 1000); cv.Divide(2, 2);
  for(int p = 0; p < 2; p++){
    for(int v = 0; v < 2; v++){
      cv.cd(2*p + v + 1); gPad->SetLeftMargin(0.13);
      THStack* st = new THStack(Form("st%d%d", p, v), v == 0 ? Form("Kaon-muon pairs, %s;Momentum from range of the muon, #mu hypothesis (MeV/c);Pairs / 10 MeV/c", pn[p])
                                                          : Form("Pairs in the window 205-240 MeV/c, %s;Length of the kaon (forced mother) (cm);Pairs / 5 cm", pn[p]));
      for(int c = 0; c < kNC; c++)st->Add(v == 0 ? hp[p][c] : hl[p][c]);   // el primero abajo: la señal
      st->Draw("hist");
      if(v == 0){ TLegend* lg = new TLegend(0.48, 0.62, 0.89, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0);
        for(int c = 0; c < kNC; c++)lg->AddEntry(hp[p][c], cn[c], "f"); lg->Draw(); }
    }
  }
  cv.SaveAs(Form("%s.pdf", out)); cv.SaveAs(Form("%s.png", out));
  return 0;
}
