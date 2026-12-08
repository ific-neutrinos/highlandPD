// Datos/MC (4-dic-2026): la figura 19 izquierda de la nota técnica (salida del BDT nominal de los candidatos de la beam
// slice con la preselección del entrenamiento, chi2_mu < 20 y caras > 10 cm, p de rango 150-400 MeV/c, apilada por la
// categoría true con la señal abajo), con datos encima y el MC normalizado a los datos. A CIEGAS, en dos versiones:
//   (a) blind = "a": p de rango 150-400 MeV/c, pero la salida del BDT de los datos solo por debajo de bdtBlind (0,10): la cola
//       alta, casi toda señal de B, no se ve. El MC se normaliza a los datos en la región visible.
//   (b) blind = "b": la salida del BDT entera, pero solo en las bandas laterales del momento (150-190 y 260-400 MeV/c).
// Eventos: beam slice; por defecto SIN cortes del haz (4-dic, decisión del usuario: sección de la selección). Con
// beamCuts = true (figuras con sufijo _bq): calidad del haz, 5 < p_BI < 7 GeV/c, grupo e/mu/pi (datos: instrumentación; MC: verdad).
// BDT: en el MC, el gemelo en la mitad de entrenamiento del nominal (kfoldRef, por clave de evento); en los datos, por
// paridad del número de entrada (como dataMC_controls.C y measB_data.C). Categorías: candmu (señal A, B no A, C no B, pi, p,
// mu cósmico, e/gamma, otro).
//
//   root -l -b -q 'test/phase2/dataMC_bdtscore.C+("mc/xs_v100d01_d01g.root,...", "data/xs_data_6GeV_d01g.root",
//       "mc/opt_bdt_all/dataset/weights/bdt0_BDT.weights.xml", "mc/opt_bdt_all_h1/dataset/weights/bdt0_BDT.weights.xml",
//       "mc/xs_v100to105d01c.root", "a", "figs/dataMC_bdtscore")'
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <algorithm>
#include <cstdio>
#include <string>

int dataMC_bdtscore(const char* mcFiles, const char* dataFiles, const char* weights, const char* weights2, const char* kfoldRef,
                    const char* blind = "a", const char* out = "figs/dataMC_bdtscore", double cut = 0.20, double bdtBlind = 0.10,
                    bool beamCuts = false, bool cal = false){
  // cal = true (8-dic, d01h): BDT con la carga calibrada (as_mean5_cal, ar_charge10_cal = carga x cand_qcal_{start,stop}, -1 sin factor)
  gStyle->SetOptStat(0);
  const bool vA = std::string(blind) == "a";
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  const char* vs[10] = {cal ? "as_mean5_cal" : "as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop",
                        cal ? "ar_charge10_cal" : "ar_charge10", "intpeak"};
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  // categorías (candmu): 0 A, 1 B no A, 2 C no B, 3 pi, 4 p, 5 mu cósmico, 6 e/gamma, 7 otro
  const char* name[8] = {"signal A", "signal B (not A)", "signal C (not B)", "#pi^{#pm}", "p", "cosmic #mu", "e, #gamma", "other"};
  const int col[8] = {2, 46, 28, 4, 8, 7, 5, kGray + 1};
  const int nb = 50; const double x0 = -0.5, x1 = 0.5;
  TH1D* h[8]; for(int k = 0; k < 8; k++){ h[k] = new TH1D(Form("h%d", k), "", nb, x0, x1); h[k]->SetFillColor(col[k]); h[k]->SetLineColor(col[k]); }
  TH1D* hd = new TH1D("hd", "", nb, x0, x1);
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TChain t("ana");
    TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    Int_t run, sub, evt, sp, hs, q, nc, pop[N], lev[N], sv[N], asn5[N], kn[N], nm10[N], cm[N];
    Float_t bmom, pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_mom", &bmom);
    I(side ? "beam_species" : "beam_truespecies", &sp);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
    if(cal){ I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); }
    if(!side)I("candmu", cm);
    for(Long64_t e = 0; e < t.GetEntries(); e++){
      t.GetEntry(e);
      if(!hs)continue;
      if(beamCuts && (q != 1 || bmom <= 5 || bmom >= 7 || sp != 0))continue;
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int hh = kfold::Half(kHalf, run, sub, evt); if(hh >= 0)twin = hh == 0; }
      for(int j = 0; j < std::min(nc, N); j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || sv[j] != 2)continue;
        if(pr[j] < 150 || pr[j] >= 400)continue;
        if(!vA && pr[j] >= 190 && pr[j] < 260)continue;   // (b): solo bandas laterales
        buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
        if(cal){ buf[0] = (asn5[j] > 0 && qst[j] > 0) ? qst[j]*asc5[j]/asn5[j] : -1; buf[8] = qsp[j] > 0 ? qsp[j]*arc10[j] : -1; }
        const double sc = std::min(x1 - 1e-6, std::max(x0, (double)(twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT"))));
        if(side){ if(vA && sc >= bdtBlind)continue; hd->Fill(sc); continue; }   // (a): ni se cuentan
        const int c = cm[j];
        const int k = c == 1 ? 0 : c == 2 ? 1 : c == 3 ? 2 : c == 211 ? 3 : c == 2212 ? 4 : c == 13 ? 5 : c == 11 ? 6 : 7;
        h[k]->Fill(sc);
      }
    }
  }
  // MC normalizado a los datos en la región visible
  const int bVis = vA ? hd->FindBin(bdtBlind - 1e-6) : nb;
  double nMCvis = 0; for(int k = 0; k < 8; k++)nMCvis += h[k]->Integral(1, bVis);
  const double sc = hd->Integral(1, bVis)/std::max(1., nMCvis);
  for(int k = 0; k < 8; k++)h[k]->Scale(sc);
  TCanvas cv("cv", "", 900, 650); gPad->SetLogy(); gPad->SetLeftMargin(0.13);
  THStack* hs = new THStack("hs", Form(";BDT score;Candidates/%.2g", (x1 - x0)/nb));
  for(int k = 0; k < 8; k++)hs->Add(h[k]);   // la señal (A) abajo
  hs->SetMinimum(0.5); hs->Draw("hist");
  hd->SetMarkerStyle(20); hd->SetMarkerSize(0.9); hd->SetLineColor(kBlack); hd->Draw("E1 same");
  const double ymax = std::max(hs->GetMaximum(), hd->GetMaximum());
  TLine* l1 = new TLine(cut, 0.5, cut, ymax); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->SetLineColor(kRed); l1->Draw();
  if(vA){ TLine* lb = new TLine(bdtBlind, 0.5, bdtBlind, ymax); lb->SetLineStyle(3); lb->SetLineWidth(2); lb->Draw();
    TLatex tb; tb.SetTextSize(0.035); tb.DrawLatex(bdtBlind + 0.01, 0.6*ymax, "data blinded"); }
  TLegend* lg = new TLegend(0.70, 0.55, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.03);
  lg->AddEntry(hd, "Data", "lep"); for(int k = 7; k >= 0; k--)lg->AddEntry(h[k], name[k], "f");
  lg->Draw();
  TLatex tt; tt.SetNDC(); tt.SetTextSize(0.035);
  tt.SetTextSize(0.03);
  tt.DrawLatex(0.13, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, beam slice, %s, %s", beamCuts ? "BI e/#mu/#pi" : "no beam cuts", vA ? "150-400 MeV/c, BDT > 0.10 blind" : "sidebands 150-190, 260-400 MeV/c"));
  gPad->RedrawAxis();
  const char* suf = beamCuts ? "_bq" : "";
  cv.SaveAs(Form("%s_%s%s.pdf", out, blind, suf)); cv.SaveAs(Form("%s_%s%s.png", out, blind, suf));
  // números
  printf("Versión (%s): datos visibles %.0f; MC normalizado x %.4g\n", blind, hd->Integral(1, bVis), sc);
  if(!vA){
    const int bc = hd->FindBin(cut + 1e-6); double mAbove = 0, mTot = 0; for(int k = 0; k < 8; k++){ mAbove += h[k]->Integral(bc, nb); mTot += h[k]->Integral(); }
    printf("  fracción con BDT > %.2f: datos %.4f +- %.4f, MC %.4f\n", cut, hd->Integral(bc, nb)/hd->Integral(), std::sqrt(hd->Integral(bc, nb))/hd->Integral(), mAbove/mTot);
    // 8-dic: composición del MC por encima del corte y exceso de los datos (MC normalizado a los datos en toda la salida)
    printf("  BDT > %.2f: datos %.0f, MC %.1f (exceso %.1f); MC por categoría:\n", cut, hd->Integral(bc, nb), mAbove, hd->Integral(bc, nb) - mAbove);
    for(int k = 0; k < 8; k++)printf("    %-18s %8.1f (%.3f)   entero %9.1f\n", name[k], h[k]->Integral(bc, nb), h[k]->Integral(bc, nb)/mAbove, h[k]->Integral());
    TFile fo(Form("%s_%s%s.root", out, blind, beamCuts ? "_bq" : ""), "RECREATE"); hd->Write("data"); for(int k = 0; k < 8; k++)h[k]->Write(Form("mc%d", k)); fo.Close();
  }
  for(int b : {1, 10, 20, 30, 40, 45}){ double m = 0; for(int k = 0; k < 8; k++)m += h[k]->GetBinContent(b);
    if(!vA || hd->GetBinCenter(b) < bdtBlind)printf("  BDT %.2f: datos %.0f, MC %.1f\n", hd->GetBinCenter(b), hd->GetBinContent(b), m); }
  return 0;
}
