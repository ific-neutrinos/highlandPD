// Controles datos/MC para la medida B (2-dic-2026): lo primero que se mira en datos, antes de abrir el pico.
//   1. Haz: grupos (datos por la instrumentación, MC por la verdad), beam slice y calidad por grupo, espectro de momento de la
//      instrumentación (en el MC de 7 GeV beam_mom va en fracción del nominal: se multiplica), beam slice frente al momento y
//      candidatos por evento.
//   2. Mu cósmicos que paran: candidatos fuera de la beam slice marcados como cósmico claro por Pandora (cand_pop = 1,
//      cand_clearcosmic = 1; 94 % mu cósmicos en el MC), con la preselección y guardados completos (cand_savemode = 2): tasa por
//      evento y las 10 entradas del BDT, el momento de rango, el chi2 de mu y la salida del BDT. Muestra de control de las
//      variables del Michel y de la parada (eficiencia en datos frente al MC, decisión del 2-dic).
//   3. Candidatos de la beam slice en las bandas laterales del momento (150-190 y 260-400 MeV/c, casi sin mu de K): las
//      mismas variables, sobre el fondo de la medida.
// Para cada variable: media en datos y MC y figura normalizada (datos puntos, MC línea). En el MC el BDT se evalúa con el
// gemelo en la mitad de entrenamiento (kfoldRef); en los datos, por paridad.
//
//   root -l -b -q 'test/phase2/dataMC_controls.C+("xs_v100to105d01f.root", "xs_data_6GeV.root", 6, "opt_bdt_all/dataset/weights/bdt0_BDT.weights.xml", "opt_bdt_all_h1/dataset/weights/bdt0_BDT.weights.xml", "xs_v100to105d01c.root", 0, "figs/dataMC_controls_6GeV.pdf")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace dmc {
  const int kNV = 14;   // 10 entradas del BDT + p de rango, chi2 de mu, salida del BDT, (libre)
  const char* kVar[kNV] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10",
                           "intpeak", "p de rango (MeV/c)", "chi2 mu", "salida del BDT", ""};
  const double kLo[kNV] = {0, 0, 0, 0, -1.5, -0.5, -1, 0, 0, 0, 100, 0, -1, 0}, kHi[kNV] = {400, 15, 10, 1, 1.5, 5.5, 1, 15, 20000, 30, 500, 20, 1, 1};
  const int kNVuse = 13;
}

int dataMC_controls(const char* mc, const char* data, double pNom, const char* weights, const char* weights2, const char* kfoldRef = "",
                    int speciesTrue = 0, const char* fig = ""){
  using namespace dmc;
  gStyle->SetOptStat(0);
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  for(int i = 0; i < 10; i++){ rd.AddVariable(kVar[i], &buf[i]); rd2.AddVariable(kVar[i], &buf[i]); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  // histogramas [lado][...]
  TH1D *hMom[2], *hNc[2], *hSlNum[2], *hSlDen[2], *hCos[2][kNV], *hSb[2][kNV];
  double nEv[2] = {0}, nG[2][4] = {{0}}, nGsl[2][4] = {{0}}, nGq[2][4] = {{0}}, nCos[2] = {0}, nSb[2] = {0};
  for(int s = 0; s < 2; s++){
    hMom[s] = new TH1D(Form("mom%d", s), ";momento de la instrumentación (GeV/c);", 60, 0.6*pNom, 1.4*pNom);
    hNc[s] = new TH1D(Form("nc%d", s), ";candidatos por evento;", 60, 0, 120);
    hSlNum[s] = new TH1D(Form("sln%d", s), ";momento de la instrumentación (GeV/c);fracción con beam slice", 16, 0.8*pNom, 1.2*pNom);
    hSlDen[s] = new TH1D(Form("sld%d", s), "", 16, 0.8*pNom, 1.2*pNom);
    for(int v = 0; v < kNVuse; v++){
      hCos[s][v] = new TH1D(Form("cos%d_%d", s, v), Form("mu cósmicos que paran;%s;", kVar[v]), 40, kLo[v], kHi[v]);
      hSb[s][v] = new TH1D(Form("sb%d_%d", s, v), Form("beam slice, bandas laterales;%s;", kVar[v]), 40, kLo[v], kHi[v]); }
  }
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get("ana");
    if(!t){ printf("ERROR: sin árbol ana en %s\n", f.GetName()); return 1; }
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    const bool useTrue = side == 0 || speciesTrue;
    // el MC de 7 GeV guarda beam_mom en fracción del nominal (mediana ~1): se detecta y se multiplica
    t->Draw("beam_mom>>hm(200,0,20)", "beam_mom > 0", "goff"); const double mMean = ((TH1*)gDirectory->Get("hm"))->GetMean();
    const double momScale = mMean < 2 ? pNom : 1;
    if(momScale != 1)printf("%s: beam_mom en fracción del nominal (media %.3f): x %.0f\n", side ? "datos" : "MC", mMean, pNom);
    Int_t run, sub, evt, sp = -1, bsp, hs, q, nc, pop[N], lev[N], sv[N], cc[N], asn5[N], kn[N], nm10[N];
    Float_t bmom, pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_species", &bsp); I("beam_mom", &bmom);
    if(useTrue)I("beam_truespecies", &sp);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      nEv[side]++;
      const int g = useTrue ? sp : bsp; const int gi = (g >= 0 && g <= 2) ? g : 3;
      nG[side][gi]++; if(hs){ nGsl[side][gi]++; if(q == 1)nGq[side][gi]++; }
      const double p = bmom*momScale;
      if(g == 0 && bmom > 0){ hMom[side]->Fill(p); hSlDen[side]->Fill(p); if(hs)hSlNum[side]->Fill(p); }
      hNc[side]->Fill(nc);
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int h = kfold::Half(kHalf, run, sub, evt); if(h >= 0)twin = h == 0; }
      for(int j = 0; j < nc; j++){
        if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || sv[j] != 2)continue;
        const bool isCos = pop[j] == 1 && cc[j] == 1;
        const bool isSb = pop[j] == 0 && hs && ((pr[j] >= 150 && pr[j] < 190) || (pr[j] >= 260 && pr[j] < 400));
        if(!isCos && !isSb)continue;
        buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
        const double val[kNVuse] = {buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7], buf[8], buf[9], pr[j], chi2mu[j],
                                    twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT")};
        TH1D** hh = isCos ? hCos[side] : hSb[side];
        for(int v = 0; v < kNVuse; v++)hh[v]->Fill(std::min(kHi[v] - 1e-6, std::max(kLo[v], val[v])));
        (isCos ? nCos : nSb)[side]++;
      }
    }
  }
  // ---- resumen
  printf("Controles datos/MC (%.0f GeV/c): MC %s (%.0f eventos), datos %s (%.0f eventos)%s\n", pNom, mc, nEv[0], data, nEv[1],
         speciesTrue ? "  [datos con especie TRUE: prueba]" : "");
  const char* gn[4] = {"e/mu/pi", "K", "p", "otra/sin"};
  printf("\n1. Haz (datos: instrumentación; MC: verdad). Fracción del grupo; beam slice; calidad (de todas las del grupo)\n");
  printf("   %-9s %15s %15s %15s\n", "grupo", "fracción", "beam slice", "calidad");
  for(int g = 0; g < 4; g++)printf("   %-9s %6.1f%% / %5.1f%% %6.1f%% / %5.1f%% %6.1f%% / %5.1f%%   (MC / datos)\n", gn[g],
    100*nG[0][g]/nEv[0], 100*nG[1][g]/nEv[1], nG[0][g] ? 100*nGsl[0][g]/nG[0][g] : 0., nG[1][g] ? 100*nGsl[1][g]/nG[1][g] : 0.,
    nG[0][g] ? 100*nGq[0][g]/nG[0][g] : 0., nG[1][g] ? 100*nGq[1][g]/nG[1][g] : 0.);
  printf("   momento de la instrumentación (e/mu/pi): media %.3f / %.3f, rms %.3f / %.3f GeV/c\n", hMom[0]->GetMean(), hMom[1]->GetMean(), hMom[0]->GetRMS(), hMom[1]->GetRMS());
  printf("   candidatos por evento: media %.1f / %.1f\n", hNc[0]->GetMean(), hNc[1]->GetMean());
  printf("   beam slice frente al momento (e/mu/pi):");
  for(int b = 1; b <= 16; b += 3){ const double m = hSlDen[0]->GetBinContent(b) ? hSlNum[0]->GetBinContent(b)/hSlDen[0]->GetBinContent(b) : 0, d = hSlDen[1]->GetBinContent(b) ? hSlNum[1]->GetBinContent(b)/hSlDen[1]->GetBinContent(b) : 0;
    printf(" %.2f: %.2f/%.2f", hSlDen[0]->GetBinCenter(b), m, d); }
  printf("\n\n2. Mu cósmicos que paran (fuera de la beam slice, cósmico claro, preselección, completos): por evento %.3f / %.3f (MC / datos)\n", nCos[0]/nEv[0], nCos[1]/nEv[1]);
  for(int v = 0; v < kNVuse; v++)printf("   %-22s media %10.3f / %10.3f (%+.1f %%)\n", kVar[v], hCos[0][v]->GetMean(), hCos[1][v]->GetMean(), hCos[0][v]->GetMean() != 0 ? 100*(hCos[1][v]->GetMean()/hCos[0][v]->GetMean() - 1) : 0.);
  printf("\n3. Candidatos de la beam slice en las bandas laterales (150-190, 260-400 MeV/c): por evento %.3f / %.3f\n", nSb[0]/nEv[0], nSb[1]/nEv[1]);
  for(int v = 0; v < kNVuse; v++)printf("   %-22s media %10.3f / %10.3f (%+.1f %%)\n", kVar[v], hSb[0][v]->GetMean(), hSb[1][v]->GetMean(), hSb[0][v]->GetMean() != 0 ? 100*(hSb[1][v]->GetMean()/hSb[0][v]->GetMean() - 1) : 0.);
  if(!fig[0])return 0;
  // ---- figuras: tres páginas
  auto draw = [](TH1D* m, TH1D* d, bool leg){
    if(m->Integral() > 0)m->Scale(1./m->Integral()); if(d->Integral() > 0)d->Scale(1./d->Integral());
    m->SetLineColor(kAzure + 2); m->SetLineWidth(2); d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack);
    m->SetMaximum(1.3*std::max(m->GetMaximum(), d->GetMaximum())); m->Draw("hist"); d->Draw("E same");
    if(leg){ TLegend* l = new TLegend(0.6, 0.75, 0.88, 0.88); l->SetBorderSize(0); l->AddEntry(d, "datos", "lep"); l->AddEntry(m, "MC", "l"); l->Draw(); } };
  TCanvas c("c", "", 1600, 1000);
  const std::string f0 = std::string(fig) + "[", f1 = std::string(fig) + "]";
  c.Print(f0.c_str());
  c.Clear(); c.Divide(2, 2);
  c.cd(1); draw(hMom[0], hMom[1], true);
  c.cd(2); draw(hNc[0], hNc[1], false);
  c.cd(3); { TH1D* r0 = (TH1D*)hSlNum[0]->Clone("r0"); r0->Divide(hSlDen[0]); TH1D* r1 = (TH1D*)hSlNum[1]->Clone("r1"); r1->Divide(hSlDen[1]);
    r0->SetLineColor(kAzure + 2); r0->SetLineWidth(2); r0->SetMinimum(0); r0->SetMaximum(1); r0->Draw("hist"); r1->SetMarkerStyle(20); r1->Draw("P same"); }
  c.Print(fig);
  for(TH1D* (*hh)[kNV] : {hCos, hSb}){
    c.Clear(); c.Divide(4, 4);
    for(int v = 0; v < kNVuse; v++){ c.cd(v + 1); draw(hh[0][v], hh[1][v], v == 0); }
    c.Print(fig);
  }
  c.Print(f1.c_str());
  return 0;
}
