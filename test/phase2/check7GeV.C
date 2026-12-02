// Verificaciones básicas de una muestra nueva frente a una de referencia (2-dic-2026: 7 GeV, workflow 23620, d01f,
// frente a 6 GeV). Para cada fichero: eventos, beam_nominal_mom, momento true y reconstruido del haz, composición true
// del haz, beam slice y calidad SCE por especie, haz que llega al TPC, mu de B true por pi+/K+ que llega, y, por
// partícula del haz con calidad, la preselección y el BDT de measB_mock (señal = mu de K de origen 0-3 con el haz en el
// TPC) con su eficiencia y las medias de las 10 variables. Figura: variables del BDT y su salida, señal y fondo,
// normalizadas, de los dos ficheros superpuestas.
//
// El BDT se evalúa en todas las entradas: la referencia tiene que ser una muestra que no entrenó el BDT (v1_06-v1_09).
//
//   root -l -b -q 'test/phase2/check7GeV.C+("xs_v106to109d01e.root", "xs_7GeV_0_d01f.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 0.19, "figs/check7GeV.pdf")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TMVA/Reader.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <tuple>

namespace c7 {
  const int kNV = 11;   // 10 variables + salida del BDT
  const char* kVar[kNV] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak", "BDT"};
  const double kLo[kNV] = {0, 0, 0, 0, -1.5, -0.5, -1, 0, 0, 0, -1}, kHi[kNV] = {2000, 15, 60, 1, 1.5, 5.5, 1, 15, 20000, 3000, 1};
  struct Out { TH1D* h[kNV][2]; };   // [variable][0 señal, 1 fondo]

  Out Check(const char* file, const char* tag, const char* weights, double cut){
    Out o;
    for(int v = 0; v < kNV; v++)for(int s = 0; s < 2; s++){
      o.h[v][s] = new TH1D(Form("h_%s_%d_%d", tag, v, s), Form(";%s", kVar[v]), 50, kLo[v], kHi[v]); o.h[v][s]->SetDirectory(nullptr); }
    TFile f(file); TTree* t = (TTree*)f.Get("ana"); TTree* tru = (TTree*)f.Get("truth");
    printf("\n================ %s (%s)\n", tag, file);
    printf("eventos: ana %lld, truth %lld\n", t->GetEntries(), tru->GetEntries());
    const double nomMax = t->GetMaximum("beam_nominal_mom");
    printf("beam_nominal_mom: min %.3f max %.3f\n", t->GetMinimum("beam_nominal_mom"), nomMax);
    // ---- truth: mu de B (origen 0-3) con la K parada en el volumen activo, por evento
    using Key = std::tuple<int, int, int>;
    std::map<Key, int> nBact; std::set<Key> dup; long nDupKey = 0;
    { Int_t run, sub, evt, kor; Float_t st[3]; const double act[6] = {-360., 360., 0., 607.5, 0., 695.};
      tru->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt", "truemu_korigin", "truemu_start"})tru->SetBranchStatus(b, 1);
      tru->SetBranchAddress("run", &run); tru->SetBranchAddress("subrun", &sub); tru->SetBranchAddress("evt", &evt);
      tru->SetBranchAddress("truemu_korigin", &kor); tru->SetBranchAddress("truemu_start", st);
      for(Long64_t e = 0; e < tru->GetEntries(); e++){ tru->GetEntry(e); if(kor < 0 || kor > 3)continue;
        if(st[0] > act[0] && st[0] < act[1] && st[1] > act[2] && st[1] < act[3] && st[2] > act[4] && st[2] < act[5])nBact[Key{run, sub, evt}]++; } }
    // ---- microtree
    const int N = 1000;
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return o; }
    Int_t run, sub, evt, sp, hs, q, tpdg, nc, pop[N], lev[N], sig[N], ko[N], asn5[N], kn[N], nm10[N];
    Float_t nom, bmom, btmom, tend[4], pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("beam_nominal_mom", &nom); I("beam_mom", &bmom); I("beam_truemom", &btmom);
    I("beam_truespecies", &sp); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_truepdg", &tpdg); I("beam_trueendpos", tend);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_truekorigin", ko); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
    TMVA::Reader rd("!Color:Silent"); float buf[10];
    for(int i = 0; i < 10; i++)rd.AddVariable(kVar[i], &buf[i]);
    rd.BookMVA("BDT", weights);
    // especies true: 0 pi+, 1 mu, 2 e, 3 K+, 4 p, 5 otra
    const char* sn[6] = {"pi+", "mu", "e", "K+", "p", "otra"};
    double n[6] = {0}, nSl[6] = {0}, nQ[6] = {0}, nReach[6] = {0}, nBreach[6] = {0}, sumP[6] = {0}, sumP2[6] = {0}, sumR[6] = {0}, nR[6] = {0};
    // por grupo reconstruido de measB (sp 0 e/mu/pi, 1 K) con slice y calidad: partículas, señal true, preselección, BDT
    double gBeam[2] = {0}, gSig[2] = {0}, gPre[2][2] = {{0}}, gSel[2][2] = {{0}};
    long nWrongNom = 0;
    Key last{-1, -1, -1};
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(std::fabs(nom - nomMax) > 1e-3)nWrongNom++;
      const int a = std::abs(tpdg);
      const int s = tpdg == 211 ? 0 : a == 13 ? 1 : a == 11 ? 2 : tpdg == 321 ? 3 : tpdg == 2212 ? 4 : 5;
      n[s]++; sumP[s] += btmom; sumP2[s] += btmom*btmom; if(bmom > 0){ sumR[s] += bmom; nR[s]++; }
      if(hs){ nSl[s]++; if(q == 1)nQ[s]++; }
      const int nb = nBact.count(Key{run, sub, evt}) ? nBact[Key{run, sub, evt}] : 0;
      if(tend[2] > 0){ nReach[s]++; nBreach[s] += nb; }
      if(sp < 0 || sp > 1 || !hs || q != 1)continue;
      gBeam[sp]++; if(tend[2] > 0)gSig[sp] += nb;
      for(int j = 0; j < nc; j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < 150 || pr[j] >= 400)continue;
        const int cl = (sig[j] == 1 && ko[j] >= 0 && ko[j] <= 3 && tend[2] > 0) ? 0 : 1;
        buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
        const double b = rd.EvaluateMVA("BDT");
        gPre[sp][cl]++; if(b > cut)gSel[sp][cl]++;
        if(sp == 0){ for(int v = 0; v < 10; v++)o.h[v][cl]->Fill(buf[v]); o.h[10][cl]->Fill(b); }
      }
    }
    printf("eventos con beam_nominal_mom distinto del máximo: %ld\n", nWrongNom);
    double tot = 0; for(int s = 0; s < 6; s++)tot += n[s];
    printf("\nhaz por especie true (beam_truepdg):\n%-5s %8s %7s %10s %10s %8s %8s %9s %10s\n", "", "N", "frac", "p true", "rms", "p reco", "slice", "calidad", "llega TPC");
    for(int s = 0; s < 6; s++){ if(!n[s])continue; const double m = sumP[s]/n[s];
      printf("%-5s %8.0f %6.2f%% %10.3f %10.3f %8.3f %7.1f%% %8.1f%% %9.1f%%\n", sn[s], n[s], 100*n[s]/tot, m, std::sqrt(std::max(0., sumP2[s]/n[s] - m*m)),
             nR[s] ? sumR[s]/nR[s] : -1, 100*nSl[s]/n[s], 100*nQ[s]/n[s], 100*nReach[s]/n[s]); }
    printf("(slice y calidad: fracción de todas las partículas de la especie; calidad incluye slice)\n");
    printf("\nmu de B true (origen 0-3, K parada en el volumen activo) por partícula que llega al TPC: pi+ %.5f (%.0f mu), K+ %.5f (%.0f mu)\n",
           nReach[0] ? nBreach[0]/nReach[0] : 0, nBreach[0], nReach[3] ? nBreach[3]/nReach[3] : 0, nBreach[3]);
    const char* gn[2] = {"e/mu/pi", "K"};
    printf("\npor grupo del haz (beam_truespecies) con slice y calidad; candidatos en 150-400 MeV/c:\n");
    for(int g = 0; g < 2; g++){
      printf("  %-8s partículas %8.0f | señal true %6.0f (%.5f/part.) | preselección: señal %6.0f fondo %7.0f | BDT > %.2f: señal %6.0f fondo %6.0f | eff BDT/presel %.3f, eff total %.3f, pureza %.3f\n",
             gn[g], gBeam[g], gSig[g], gBeam[g] ? gSig[g]/gBeam[g] : 0, gPre[g][0], gPre[g][1], cut, gSel[g][0], gSel[g][1],
             gPre[g][0] ? gSel[g][0]/gPre[g][0] : 0, gSig[g] ? gSel[g][0]/gSig[g] : 0, (gSel[g][0] + gSel[g][1]) ? gSel[g][0]/(gSel[g][0] + gSel[g][1]) : 0);
    }
    printf("\nmedias de las variables del BDT (haz e/mu/pi, preselección): señal | fondo\n");
    for(int v = 0; v < kNV; v++)printf("  %-12s %10.3f | %10.3f\n", kVar[v], o.h[v][0]->GetMean(), o.h[v][1]->GetMean());
    return o;
  }
}

void check7GeV(const char* ref, const char* fnew, const char* weights, double cut = 0.19, const char* fig = ""){
  gStyle->SetOptStat(0);
  c7::Out a = c7::Check(ref, "ref", weights, cut), b = c7::Check(fnew, "new", weights, cut);
  if(!fig[0])return;
  TCanvas c("c", "", 1800, 1200); c.Divide(4, 3);
  for(int v = 0; v < c7::kNV; v++){
    c.cd(v + 1);
    const int col[2][2] = {{kBlue, kRed}, {kAzure + 7, kOrange + 7}};
    double mx = 0;
    TH1D* h[2][2] = {{a.h[v][0], a.h[v][1]}, {b.h[v][0], b.h[v][1]}};
    for(int f = 0; f < 2; f++)for(int s = 0; s < 2; s++){ if(h[f][s]->Integral() > 0)h[f][s]->Scale(1./h[f][s]->Integral());
      h[f][s]->SetLineColor(col[s][f]); h[f][s]->SetLineWidth(2); h[f][s]->SetLineStyle(f ? 2 : 1); mx = std::max(mx, h[f][s]->GetMaximum()); }
    for(int f = 0; f < 2; f++)for(int s = 0; s < 2; s++){ h[f][s]->SetMaximum(1.2*mx); h[f][s]->Draw(f || s ? "hist same" : "hist"); }
    if(v == 0){ TLegend* l = new TLegend(0.35, 0.6, 0.88, 0.88);
      l->AddEntry(h[0][0], "señal, ref", "l"); l->AddEntry(h[1][0], "señal, nuevo", "l"); l->AddEntry(h[0][1], "fondo, ref", "l"); l->AddEntry(h[1][1], "fondo, nuevo", "l"); l->Draw(); }
  }
  c.SaveAs(fig);
}
