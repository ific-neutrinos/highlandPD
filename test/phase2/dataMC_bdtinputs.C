// Datos/MC (4-dic-2026): las 10 entradas del BDT nominal (opt_bdt_all) en datos y MC, para el apéndice de validación del BDT.
// Dos muestras, las dos SIN cortes del haz (solo beam slice para la primera) y con la preselección del entrenamiento
// (cand_level >= 1, 0 <= chi2_mu < 20, caras > 10 cm, candidato guardado completo):
//   sb : candidatos de la beam slice en las bandas laterales de p de rango (150-190 y 260-400 MeV/c): el fondo de la medida,
//        a ciegas (sin la ventana del pico de B).
//   cos: mu cósmicos que paran (fuera de la beam slice, cósmico claro de Pandora): mu que paran como la señal, sin K.
// Figuras como las de la nota: MC apilado por la categoría true (candmu, señal abajo), normalizado al área de los datos;
// datos en puntos. Desbordamientos en el primer y último bin. Log: media datos/MC y cociente para cada variable.
//
//   root -l -b -q 'test/phase2/dataMC_bdtinputs.C+("mc/xs_v100d01_d01g.root,...", "data/xs_data_6GeV_d01g.root", "figs_dataMC/bdtin")'
#include "TChain.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TPad.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <map>
#include <algorithm>
#include <cstdio>
#include <string>

// 8-dic (SCE, d01h): + as_mean5_cal y ar_charge10_cal (carga x cand_qcal_{start,stop}, -1 sin factor); cosXneg = true: cósmicos
// con la parada en x < 0 (en x > 0 el MC tiene pileup del haz en tiempo, 4-dic).
// 8-dic, tarde: bdtLo < bdtHi: solo los candidatos con la salida del BDT (cal, gemelo por k-fold como en dataMC_bdtscore.C) en
// [bdtLo, bdtHi), para ver qué entrada empuja la cola alta de las bandas laterales.
int dataMC_bdtinputs(const char* mcFiles, const char* dataFiles, const char* out = "figs_dataMC/bdtin", double pNom = 6, bool cosXneg = false,
                     const char* weights = "", const char* weights2 = "", const char* kfoldRef = "", double bdtLo = 0, double bdtHi = 0){
  gStyle->SetOptStat(0);
  const bool useBDT = bdtLo < bdtHi;
  const std::map<kfold::Key, int> kHalf = (useBDT && kfoldRef[0]) ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  if(useBDT){
    const char* vs[10] = {"as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10_cal", "intpeak"};
    for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
    rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  }
  const int NV = 12, NS = 3, NC = 8;
  const char* vn[NV] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak", "as_mean5_cal", "ar_charge10_cal"};
  // títulos según las descripciones de secondaryKaonProductionXSAnalysis.cxx
  const char* vt[NV] = {"Mean charge of the hits within 5 cm of the start (ADC#timestick)",
                        "dE/dx of the PFParticle end at the start (MeV/cm)", "PFParticles with an end within 10 cm of the start",
                        "Mean CNN Michel score of the candidate", "Mean CNN Michel score of own hits within 5 cm of the stop",
                        "Hits with CNN Michel > 0.5 within 10 cm of the stop", "cos#theta(start #rightarrow stop, beam axis)",
                        "dE/dx in the last 5 cm (MeV/cm)", "Charge within 10 cm of the stop (ADC#timestick)",
                        "Interior dE/dx peak (5-hit mean, MeV/cm)",
                        "Calibrated mean charge of the hits within 5 cm of the start (ADC#timestick)",
                        "Calibrated charge within 10 cm of the stop (ADC#timestick)"};
  const int nb[NV] = {40, 30, 10, 40, 30, 20, 40, 30, 40, 30, 40, 40};
  const double lo[NV] = {0, 0, 0, 0, -1.5, 0, -1, 0, 0, 0, 0, 0}, hi[NV] = {400, 15, 10, 1, 1.5, 20, 1, 15, 20000, 30, 400, 20000};
  const char* sn[NS] = {"sb", "cos", "slice"};
  const char* st[NS] = {"beam slice, p_{range} sidebands", "stopping cosmic #mu", "beam slice, p_{range} #notin [210, 245]"};
  // categorías (candmu): 0 A, 1 B no A, 2 C no B, 3 pi, 4 p, 5 mu cósmico, 6 e/gamma, 7 otro
  const char* cname[NC] = {"signal A", "signal B (not A)", "signal C (not B)", "#pi^{#pm}", "p", "cosmic #mu", "e, #gamma", "other"};
  const int col[NC] = {2, 46, 28, 4, 8, 7, 5, kGray + 1};
  TH1D *hm[NS][NV][NC], *hd[NS][NV];
  for(int s = 0; s < NS; s++)for(int v = 0; v < NV; v++){
    hd[s][v] = new TH1D(Form("d_%s_%s", sn[s], vn[v]), "", nb[v], lo[v], hi[v]);
    for(int c = 0; c < NC; c++){ hm[s][v][c] = new TH1D(Form("m_%s_%s_%d", sn[s], vn[v], c), "", nb[v], lo[v], hi[v]);
      hm[s][v][c]->SetFillColor(col[c]); hm[s][v][c]->SetLineColor(col[c]); } }
  double nEv[2] = {0, 0}, nCand[2][NS] = {{0}};
  const int N = 1000;
  // 11-dic: filtro opcional de la muestra de bandas laterales por variables de entorno: SB_PLO/SB_PHI (p de rango, MeV/c) y
  // SB_SHW (0 solo trazas, 1 solo cascadas; sin definir, todos). Para localizar el déficit de 300-400 tras el BDT (d01j).
  const double sbLo = getenv("SB_PLO") ? atof(getenv("SB_PLO")) : -1, sbHi = getenv("SB_PHI") ? atof(getenv("SB_PHI")) : -1;
  const int sbShw = getenv("SB_SHW") ? atoi(getenv("SB_SHW")) : -1;
  const bool sbPeak = getenv("SB_PEAK") && atoi(getenv("SB_PEAK")) == 1 && sbLo >= 0;
  for(int side = 0; side < 2; side++){
    TChain t("ana");
    TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    Int_t run, sub, evt, hs, nc, pop[N], lev[N], sv[N], cc[N], shw[N], asn5[N], kn[N], nm10[N], cm[N];
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N], stp[N][3];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc);
    I("cand_prange", pr); I("cand_chi2mu", chi2mu); I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5);
    I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn); I("cand_cnn_michel", cnnm); I("cand_michel_own", mown);
    I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop); I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
    I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); I("cand_stop", stp); I("cand_isshower", shw);
    if(!side)I("candmu", cm);
    const Long64_t ne = t.GetEntries();
    for(Long64_t e = 0; e < ne; e++){
      t.GetEntry(e); nEv[side]++;
      bool twin = e % 2 == 0;
      if(useBDT && side == 0 && !kHalf.empty()){ const int hh = kfold::Half(kHalf, run, sub, evt); if(hh >= 0)twin = hh == 0; }
      for(int j = 0; j < std::min(nc, N); j++){
        if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || sv[j] != 2)continue;
        // 15-dic: SB_PEAK=1 (B desblindada): la muestra sb es solo [SB_PLO, SB_PHI), ventana del pico incluida
        const bool isSb = pop[j] == 0 && hs && (sbPeak ? (pr[j] >= sbLo && pr[j] < sbHi) : ((pr[j] >= 150 && pr[j] < 190) || (pr[j] >= 260 && pr[j] < 400))
                          && (sbLo < 0 || (pr[j] >= sbLo && pr[j] < sbHi))) && (sbShw < 0 || shw[j] == sbShw);
        const bool isCos = pop[j] == 1 && cc[j] == 1 && (!cosXneg || stp[j][0] < 0);
        // 8-dic: todos los candidatos de la slice con la preselección fuera de la ventana a ciegas de B ([210, 245] con SCE)
        const bool isSlice = pop[j] == 0 && hs && pr[j] >= 150 && pr[j] < 400 && !(pr[j] >= 210 && pr[j] <= 245);
        if(!isSb && !isCos && !isSlice)continue;
        for(int s = 0; s < NS; s++){
        if(!(s == 0 ? isSb : s == 1 ? isCos : isSlice))continue;
        const double val[NV] = {asn5[j] > 0 ? asc5[j]/asn5[j] : -1., kd[j], (double)kn[j], cnnm[j], mown[j], (double)nm10[j], cosb[j], dstop[j], arc10[j], ipk[j],
                                (asn5[j] > 0 && qst[j] > 0) ? qst[j]*asc5[j]/asn5[j] : -1., qsp[j] > 0 ? qsp[j]*arc10[j] : -1.};
        if(useBDT){
          for(int i = 0; i < 10; i++)buf[i] = val[i];
          buf[0] = val[10]; buf[8] = val[11];   // carga calibrada
          const double sc = twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT");
          if(sc < bdtLo || sc >= bdtHi)continue;
        }
        int k = 0;
        if(!side){ const int c = cm[j]; k = c == 1 ? 0 : c == 2 ? 1 : c == 3 ? 2 : c == 211 ? 3 : c == 2212 ? 4 : c == 13 ? 5 : c == 11 ? 6 : 7; }
        for(int v = 0; v < NV; v++){
          const double x = std::min(hi[v] - 1e-6*(hi[v] - lo[v]), std::max(lo[v], val[v]));
          if(side)hd[s][v]->Fill(x); else hm[s][v][k]->Fill(x);
        }
        nCand[side][s]++;
        }
      }
    }
  }
  printf("Entradas del BDT datos/MC (%.0f GeV, sin cortes del haz). Eventos: MC %.0f, datos %.0f\n", pNom, nEv[0], nEv[1]);
  for(int s = 0; s < NS; s++){
    printf("\n%s: candidatos por evento MC %.4f, datos %.4f (datos/MC %.3f)\n", st[s], nCand[0][s]/nEv[0], nCand[1][s]/nEv[1],
           (nCand[1][s]/nEv[1])/(nCand[0][s]/nEv[0]));
    printf("   %-12s %12s %12s %9s\n", "variable", "media MC", "media datos", "datos/MC");
    for(int v = 0; v < NV; v++){
      TH1D* m = (TH1D*)hm[s][v][0]->Clone("tmp"); for(int c = 1; c < NC; c++)m->Add(hm[s][v][c]);
      printf("   %-12s %12.4g %12.4g %9.3f\n", vn[v], m->GetMean(), hd[s][v]->GetMean(), m->GetMean() != 0 ? hd[s][v]->GetMean()/m->GetMean() : 0.);
      delete m;
    }
  }
  // figuras: una por variable y muestra, y una rejilla por muestra
  TCanvas cv("cv", "", 900, 650);
  TCanvas cg("cg", "", 2400, 1300);
  for(int s = 0; s < NS; s++){
    cg.Clear(); cg.Divide(4, 3);   // 12 paneles
    for(int v = 0; v < NV; v++){
      double nm = 0; for(int c = 0; c < NC; c++)nm += hm[s][v][c]->Integral();
      const double sc = nm > 0 ? hd[s][v]->Integral()/nm : 1;
      THStack* hs = new THStack(Form("hs_%s_%s", sn[s], vn[v]), Form(";%s;Candidates", vt[v]));
      for(int c = 0; c < NC; c++){ TH1D* h = (TH1D*)hm[s][v][c]->Clone(Form("%s_n", hm[s][v][c]->GetName())); h->Scale(sc); hs->Add(h); }
      hd[s][v]->SetMarkerStyle(20); hd[s][v]->SetMarkerSize(0.7); hd[s][v]->SetLineColor(kBlack);
      for(int pass = 0; pass < 2; pass++){
        if(pass == 0)cv.cd(); else cg.cd(v + 1);
        gPad->SetLogy(); gPad->SetLeftMargin(0.13);
        hs->SetMinimum(0.5); hs->SetMaximum(5*std::max(hs->GetMaximum(), hd[s][v]->GetMaximum()));
        hs->Draw("hist"); hd[s][v]->Draw("E1 same");
        TLegend* lg = new TLegend(0.70, 0.50, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.03);
        lg->AddEntry(hd[s][v], "Data", "lep"); for(int c = NC - 1; c >= 0; c--)lg->AddEntry(hm[s][v][c], cname[c], "f");
        lg->Draw();
        TLatex tt; tt.SetNDC(); tt.SetTextSize(0.035);
        tt.DrawLatex(0.13, 0.94, useBDT ? Form("#bf{DUNE:ProtoDUNE-SP} %.0f GeV, %s, BDT #in [%.2f, %.2f)", pNom, st[s], bdtLo, bdtHi) : Form("#bf{DUNE:ProtoDUNE-SP} %.0f GeV, %s, no beam cuts", pNom, st[s]));
        gPad->RedrawAxis();
        if(pass == 0){ cv.SaveAs(Form("%s_%s_%s.png", out, sn[s], vn[v])); cv.SaveAs(Form("%s_%s_%s.pdf", out, sn[s], vn[v])); }
      }
    }
    cg.SaveAs(Form("%s_%s_grid.png", out, sn[s]));
  }
  return 0;
}
