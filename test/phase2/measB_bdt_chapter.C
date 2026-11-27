// Capítulo 5 de la nota técnica (medida B) con la selección BDT (27-nov-2026): todo lo que antes se hacía con la cadena
// de cortes, ahora con el BDT final (10 variables, > cut), en la beam slice y con los eventos impares (no usados en el
// entrenamiento), escalados por 2 en las tablas (los ajustes usan los recuentos sin escalar).
//   (1) espectro de p de rango por especie del haz, sin calidad del haz: figura y tabla;
//   (2) origen de los mu de K seleccionados en la ventana [205, 240] y final true del haz (en el TPC o antes);
//   (3) efecto de la calidad del haz (SCE) en esos mu, por clase;
//   (4) composición del grupo e/mu/pi con calidad por partícula true del haz;
//   (5) modelos del ajuste (a) gaussiana + exp(pol2), (b) forma del mu de K + exp(pol2), (c) formas del MC, (d) (b) + forma
//       del pi de K+ -> pi+ pi0, sobre el espectro con calidad (formas de los mismos eventos): figuras y números.
// La decisión del BDT se toma del árbol plano (opt_flat3, mismos eventos y orden que xs_*d01b).
//
//   root -l -b -q 'test/phase2/measB_bdt_chapter.C+("opt_flat3_v100to105d01.root", "xs_v100to105d01b.root", "<pesos>", "<dir figs>")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "TMVA/Reader.h"
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <vector>

namespace mbc {
  const double x0 = 150, x1 = 400, bw = 5; const int nb = 50;
  // categorías del espectro: 0 A, 1 B no A, 2 C no B, 3 pi de K->pipi, 4 pi, 5 p, 6 mu, 7 e/gamma, 8 otro
  const char* kName[9] = {"signal A", "signal B (not A)", "signal C (not B)", "#pi^{+} of K^{+}#rightarrow#pi^{+}#pi^{0}", "#pi^{#pm}", "p", "#mu (not signal)", "e, #gamma", "other"};
  const int kCol[9] = {kRed, kRed - 7, kRed - 10, kOrange + 1, kBlue, kGreen + 1, kCyan, kYellow, kGray + 1};
}

int measB_bdt_chapter(const char* flat, const char* xs, const char* weights, const char* figdir, double cut = 0.19){
  using namespace mbc;
  gStyle->SetOptStat(0);
  // ---- eventos
  TFile fx(xs); TTree* a = (TTree*)fx.Get("ana");
  Int_t sp, hs, q, tpdg; Float_t tend[4];
  a->SetBranchStatus("*", 0); for(const char* b : {"beam_truespecies", "hasslice", "beam_quality_sce", "beam_truepdg", "beam_trueendpos"})a->SetBranchStatus(b, 1);
  a->SetBranchAddress("beam_truespecies", &sp); a->SetBranchAddress("hasslice", &hs); a->SetBranchAddress("beam_quality_sce", &q);
  a->SetBranchAddress("beam_truepdg", &tpdg); a->SetBranchAddress("beam_trueendpos", tend);
  struct Ev { int sp, bq, pdg; float tz; };
  std::vector<Ev> ev(a->GetEntries());
  double nBeam[2][3] = {{0}};   // [calidad][especie], impares
  std::map<int, double> pdgBQ;    // e/mu/pi con calidad, impares
  for(Long64_t e = 0; e < a->GetEntries(); e++){
    a->GetEntry(e); ev[e] = {sp, hs && q == 1, tpdg, tend[2]};
    if(e % 2 != 1 || sp < 0 || sp > 2)continue;
    nBeam[0][sp]++; if(ev[e].bq)nBeam[1][sp]++;
    if(sp == 0 && ev[e].bq){ const int ap = std::abs(tpdg); pdgBQ[(ap == 211 || ap == 13 || ap == 11) ? tpdg : 0]++; }
  }
  // ---- candidatos (árbol plano) con el BDT
  TFile ff(flat); TTree* t = (TTree*)ff.Get("flat");
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  TMVA::Reader rd("!Color:Silent"); float buf[10]; Float_t v[10], pop, pr, chi2, faces, pdg, ppdg, tproc, kor; Long64_t entry; Int_t cat;
  t->SetBranchStatus("*", 0);
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); t->SetBranchStatus(vs[i], 1); t->SetBranchAddress(vs[i], &v[i]); }
  for(const char* b : {"pop", "prange", "chi2mu", "faces", "entry", "cat", "pdg", "ppdg", "tproc", "kor"})t->SetBranchStatus(b, 1);
  t->SetBranchAddress("pop", &pop); t->SetBranchAddress("prange", &pr); t->SetBranchAddress("chi2mu", &chi2); t->SetBranchAddress("faces", &faces);
  t->SetBranchAddress("entry", &entry); t->SetBranchAddress("cat", &cat); t->SetBranchAddress("pdg", &pdg); t->SetBranchAddress("ppdg", &ppdg);
  t->SetBranchAddress("tproc", &tproc); t->SetBranchAddress("kor", &kor);
  rd.BookMVA("BDT", weights);
  TH1D* h[2][3][9];   // [calidad][especie][categoría], impares sin escalar
  for(int b = 0; b < 2; b++)for(int s = 0; s < 3; s++)for(int k = 0; k < 9; k++){
    h[b][s][k] = new TH1D(Form("h%d%d%d", b, s, k), "", nb, x0, x1); h[b][s][k]->SetFillColor(kCol[k]); h[b][s][k]->SetLineColor(kCol[k]); }
  // origen de los mu de K en la ventana: [especie][clase][calidad]; clases: 0 primera int. haz en el TPC, 1 primera, antes;
  // 2 secundaria TPC, 3 secundaria antes, 4 K del haz, 5 pileup, 6 otra
  double orig[3][7][2] = {{{0}}};
  std::map<int, double> pdgCand, pdgSig, pdgCandW, pdgSigW;   // composición con calidad (e/mu/pi)
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(entry % 2 != 1 || (int)pop != 0 || pr < x0 || pr >= x1 || chi2 >= 20 || faces <= 10)continue;
    const Ev& E = ev[entry]; if(E.sp < 0 || E.sp > 2)continue;
    for(int k = 0; k < 10; k++)buf[k] = v[k];
    if(rd.EvaluateMVA("BDT") <= cut)continue;
    const int k = cat <= 2 ? cat : ((int)pdg == 211 && (int)ppdg == 321 && (int)tproc == 2) ? 3 : cat + 1;
    h[0][E.sp][k]->Fill(pr); if(E.bq)h[1][E.sp][k]->Fill(pr);
    const bool win = pr >= 205 && pr < 240;
    if(win && cat <= 2){
      const int ko = (int)kor; int c;
      if(ko == 0 || ko == 1)c = E.tz > 0 ? 0 : 1; else if(ko == 2)c = E.tz > 0 ? 2 : 3; else if(ko == 3)c = 4; else if(ko == 6)c = 5; else c = 6;
      orig[E.sp][c][0]++; if(E.bq)orig[E.sp][c][1]++;
    }
    if(E.sp == 0 && E.bq){ const int ap = std::abs(E.pdg), pg = (ap == 211 || ap == 13 || ap == 11) ? E.pdg : 0;
      pdgCand[pg]++; if(cat <= 1)pdgSig[pg]++; if(win){ pdgCandW[pg]++; if(cat <= 1)pdgSigW[pg]++; } }
  }
  const char* spName[3] = {"e/#mu/#pi beam", "K beam", "p beam"}, *spn[3] = {"e/mu/pi", "K", "p"};
  // ---- (1) espectro sin calidad
  { TCanvas cv("cv1", "", 1500, 520); cv.Divide(3, 1);
    printf("(1) BDT > %.2f, en la beam slice, sin calidad del haz; impares x2\n  %-8s %9s | %6s %6s %6s %6s %6s %7s | ventana: B, total, pureza\n", cut, "haz", "partículas", "A", "B-A", "C-B", "Kpipi", "otro fondo", "total");
    for(int s = 0; s < 3; s++){
      cv.cd(s + 1); gPad->SetLeftMargin(0.14);
      THStack* st = new THStack(Form("st%d", s), Form("%s, in the beam slice, BDT;Momentum from range, #mu hypothesis (MeV/c);Candidates / 5 MeV/c (odd events)", spName[s]));
      for(int k = 0; k < 9; k++)st->Add(h[0][s][k]);
      st->Draw("hist");
      for(double x : {205., 240.}){ TLine* l = new TLine(x, 0, x, st->GetMaximum()); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw(); }
      double n[9], nw[9], tot = 0, totw = 0;
      for(int k = 0; k < 9; k++){ n[k] = 2*h[0][s][k]->Integral(); nw[k] = 2*h[0][s][k]->Integral(12, 18); tot += n[k]; totw += nw[k]; }
      printf("  %-8s %9.0f | %6.0f %6.0f %6.0f %6.0f %6.0f %7.0f | %4.0f %5.0f %5.1f %%\n", spn[s], 2*nBeam[0][s], n[0], n[1], n[2], n[3], tot - n[0] - n[1] - n[2] - n[3], tot,
             nw[0] + nw[1], totw, totw > 0 ? 100*(nw[0] + nw[1])/totw : 0.);
      if(s == 2){ TLegend* lg = new TLegend(0.50, 0.32, 0.89, 0.72); lg->SetBorderSize(0); lg->SetFillStyle(0); for(int k = 0; k < 9; k++)lg->AddEntry(h[0][s][k], kName[k], "f"); lg->Draw(); }
    }
    cv.SaveAs(Form("%s/measB_prange_in_bdt.pdf", figdir)); cv.SaveAs(Form("%s/measB_prange_in_bdt.png", figdir)); }
  // ---- (2) y (3) origen y calidad del haz
  { const char* cn[7] = {"primera interacción, haz acaba en el TPC", "primera interacción, haz acaba antes", "secundaria, haz en el TPC", "secundaria, haz antes",
                         "K del haz", "pileup", "otra"};
    printf("\n(2)+(3) mu de K seleccionados en la ventana, por origen (impares x2): sin calidad -> con calidad (fracción que queda)\n");
    for(int c = 0; c < 7; c++){
      printf("  %-42s", cn[c]);
      for(int s = 0; s < 3; s++)printf("  %s %5.0f -> %5.0f (%3.0f %%)", spn[s], 2*orig[s][c][0], 2*orig[s][c][1], orig[s][c][0] > 0 ? 100*orig[s][c][1]/orig[s][c][0] : 0.);
      printf("\n");
    }
    for(int s = 0; s < 3; s++){ double all = 0, notArgon = 0; for(int c = 0; c < 7; c++){ all += orig[s][c][0]; if(c == 1 || c == 3 || c == 5)notArgon += orig[s][c][0]; }
      printf("  %s: sin interacción de la partícula medida en el argón (antes del TPC o pileup): %.1f %% de los mu de K\n", spn[s], all > 0 ? 100*notArgon/all : 0.); }
    printf("  partículas del haz (impares x2): sin calidad / con calidad: e/mu/pi %.0f / %.0f, K %.0f / %.0f, p %.0f / %.0f\n", 2*nBeam[0][0], 2*nBeam[1][0], 2*nBeam[0][1], 2*nBeam[1][1], 2*nBeam[0][2], 2*nBeam[1][2]);
    for(int s = 0; s < 2; s++){ double sb[2] = {0}, bk[2] = {0}, sbw[2] = {0}, tw[2] = {0};
      for(int b = 0; b < 2; b++){ sb[b] = h[b][s][0]->Integral() + h[b][s][1]->Integral(); for(int k = 3; k < 9; k++)bk[b] += h[b][s][k]->Integral();
        sbw[b] = h[b][s][0]->Integral(12, 18) + h[b][s][1]->Integral(12, 18); for(int k = 0; k < 9; k++)tw[b] += h[b][s][k]->Integral(12, 18); }
      printf("  %s: la calidad quita %.0f %% de la señal A+B y %.0f %% del fondo; pureza de B en la ventana %.1f %% -> %.1f %%; señal A+B por partícula %.4f %% -> %.4f %%\n", spn[s],
             100*(1 - sb[1]/sb[0]), 100*(1 - bk[1]/bk[0]), 100*sbw[0]/tw[0], 100*sbw[1]/tw[1], 100*sb[0]/nBeam[0][s], 100*sb[1]/nBeam[1][s]); } }
  // ---- (4) composición
  { printf("\n(4) Grupo e/mu/pi con calidad, por partícula true del haz (impares x2): partículas, candidatos, señal A+B, candidatos en la ventana, señal B en la ventana\n");
    double tp = 0, tc = 0; for(auto& kv : pdgBQ)tp += kv.second; for(auto& kv : pdgCand)tc += kv.second;
    for(auto& kv : pdgBQ){ const int pg = kv.first;
      printf("  %5d %8.0f (%4.1f %%) %6.0f (%4.1f %%) %5.0f %6.0f %5.0f\n", pg, 2*kv.second, 100*kv.second/tp, 2*pdgCand[pg], 100*pdgCand[pg]/std::max(1., tc), 2*pdgSig[pg], 2*pdgCandW[pg], 2*pdgSigW[pg]); } }
  // ---- (5) modelos del ajuste, con calidad, e/mu/pi y K (recuentos impares sin escalar)
  for(int s = 0; s < 2; s++){
    TH1D hD("hD", "", nb, x0, x1), hS("hS", "", nb, x0, x1), hP("hP", "", nb, x0, x1), hB("hB", "", nb, x0, x1), hR("hR", "", nb, x0, x1);
    for(int k = 0; k < 9; k++){ hD.Add(h[1][s][k]); if(k <= 2)hS.Add(h[1][s][k]); else hB.Add(h[1][s][k]); if(k == 3)hP.Add(h[1][s][k]); if(k > 3)hR.Add(h[1][s][k]); }
    const double nK = hS.Integral(), nP = hP.Integral(), tot = hD.Integral();
    TH1D ts(hS), tb(hB), tp(hP); ts.Scale(1./ts.Integral()); tb.Scale(1./tb.Integral()); if(tp.Integral() > 0)tp.Scale(1./tp.Integral());
    auto bin = [](double x){ return std::min(nb, std::max(1, int((x - x0)/bw) + 1)); };
    TF1 fa("fa", Form("[0]*%g*TMath::Gaus(x,[1],[2],true) + exp([3] + [4]*(x-%g)/100 + [5]*((x-%g)/100)^2)", bw, x0, x0), x0, x1);
    fa.SetParameters(0.2*tot, 228, 8, std::log(hD.GetBinContent(1) + 1), -1, 0); fa.SetParLimits(0, 0, tot); fa.SetParLimits(1, 215, 240); fa.SetParLimits(2, 3, 20);
    const int sa = hD.Fit(&fa, "LQNR0");
    std::function<double(double*, double*)> fbf = [&](double* x, double* p) -> double { const double u = (x[0] - x0)/100; return p[0]*ts.GetBinContent(bin(x[0])) + std::exp(p[1] + p[2]*u + p[3]*u*u); };
    TF1 fb("fb", fbf, x0, x1, 4); fb.SetParameters(0.2*tot, std::log(hD.GetBinContent(1) + 1), -1, 0); fb.SetParLimits(0, 0, tot);
    const int sb = hD.Fit(&fb, "LQNR0");
    std::function<double(double*, double*)> fcf = [&](double* x, double* p) -> double { return p[0]*ts.GetBinContent(bin(x[0])) + p[1]*tb.GetBinContent(bin(x[0])); };
    TF1 fc("fc", fcf, x0, x1, 2); fc.SetParameters(0.2*tot, 0.8*tot); fc.SetParLimits(0, 0, tot); fc.SetParLimits(1, 0, 2*tot);
    const int sc = hD.Fit(&fc, "LQNR0");
    std::function<double(double*, double*)> fdf = [&](double* x, double* p) -> double { const double u = (x[0] - x0)/100;
      return p[0]*ts.GetBinContent(bin(x[0])) + p[1]*tp.GetBinContent(bin(x[0])) + std::exp(p[2] + p[3]*u + p[4]*u*u); };
    TF1 fd("fd", fdf, x0, x1, 5); fd.SetParameters(0.2*tot, 0.02*tot, std::log(hD.GetBinContent(1) + 1), -1, 0); fd.SetParLimits(0, 0, tot); fd.SetParLimits(1, 0, tot);
    const int sd = hD.Fit(&fd, "LQNR0");
    TF1* fs[4] = {&fa, &fb, &fc, &fd}; const int st[4] = {sa, sb, sc, sd};
    const char* mn[4] = {"(a) gaussiana + exp(pol2)", "(b) forma del mu de K + exp(pol2)", "(c) formas del MC", "(d) (b) + forma del pi de K->pipi"};
    const char* mE[4] = {"(a) Gaussian + exp(pol2)", "(b) MC #mu shape + exp(pol2)", "(c) MC signal and background", "(d) (b) + MC #pi of K#rightarrow#pi#pi"};
    printf("\n(5) Haz %s, con calidad, impares (sin escalar): %.0f candidatos; mu de K true %.0f; pi de K->pipi true %.0f\n", spn[s], tot, nK, nP);
    for(int m = 0; m < 4; m++)printf("  %-36s N_K = %6.1f +- %5.1f (%4.1f %%), frente al true %+5.1f %% (%+5.2f sigma); chi2/ndf %.1f/%d%s%s\n", mn[m], fs[m]->GetParameter(0), fs[m]->GetParError(0),
                                     100*fs[m]->GetParError(0)/fs[m]->GetParameter(0), 100*(fs[m]->GetParameter(0)/nK - 1), (fs[m]->GetParameter(0) - nK)/fs[m]->GetParError(0),
                                     fs[m]->GetChisquare(), fs[m]->GetNDF(), m == 3 ? Form("; N_pi %.0f +- %.0f", fd.GetParameter(1), fd.GetParError(1)) : "", st[m] ? "  FALLO" : "");
    if(s == 0)printf("  (a) media %.1f, sigma %.1f MeV/c\n", fa.GetParameter(1), fa.GetParameter(2));
    // fondo bajo el pico frente a la interpolación suave (exp(pol3) fuera de 200-245)
    { TH1D hf(hB); for(int b = 11; b <= 19; b++){ hf.SetBinContent(b, 0); hf.SetBinError(b, 1e9); }
      for(int b = 1; b <= nb; b++)if(b < 11 || b > 19)hf.SetBinError(b, std::sqrt(std::max(1., hf.GetBinContent(b))));
      TF1 f3("f3", "exp([0]+[1]*(x-150)/100+[2]*((x-150)/100)^2+[3]*((x-150)/100)^3)", x0, x1); f3.SetParameters(std::log(hB.GetBinContent(1) + 1), -1, 0, 0); hf.Fit(&f3, "QN0R");
      double obs = 0, pred = 0; for(int b = 11; b <= 19; b++){ obs += hB.GetBinContent(b); pred += f3.Eval(hB.GetBinCenter(b)); }
      printf("  fondo en 200-245 MeV/c: observado %.0f, interpolado %.1f (%+.1f %%, %+.1f sigma)\n", obs, pred, 100*(obs/pred - 1), (obs - pred)/std::sqrt(pred)); }
    TCanvas cv(Form("cv5%d", s), "", 1600, 420); cv.Divide(4, 1);
    for(int m = 0; m < 4; m++){
      cv.cd(m + 1); gPad->SetLeftMargin(0.14);
      TH1D* sig = (TH1D*)hS.Clone(Form("sig%d%d", s, m)); sig->SetFillColor(kRed - 7); sig->SetLineColor(kRed - 7);
      TH1D* pi = (TH1D*)hP.Clone(Form("pi%d%d", s, m)); pi->SetFillColor(kOrange + 1); pi->SetLineColor(kOrange + 1);
      THStack* tr = new THStack(Form("tr%d%d", s, m), ""); tr->Add(sig); tr->Add(pi);
      TH1D* d = (TH1D*)hD.Clone(Form("d%d%d", s, m));
      d->SetTitle(Form("%s, %s;Momentum from range, #mu hypothesis (MeV/c);Candidates / 5 MeV/c", s == 0 ? "e/#mu/#pi" : "K", mE[m]));
      d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetMinimum(0); d->SetMaximum(1.3*hD.GetMaximum());
      d->Draw("E"); tr->Draw("hist same"); d->Draw("E same");
      fs[m]->SetLineColor(kBlue); fs[m]->SetNpx(500); fs[m]->Draw("same");
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.045);
      tx.DrawLatex(0.42, 0.82, Form("N_{K} fit %.0f #pm %.0f", fs[m]->GetParameter(0), fs[m]->GetParError(0)));
      tx.DrawLatex(0.42, 0.76, Form("N_{K} true %.0f", nK));
      tx.DrawLatex(0.42, 0.70, Form("#chi^{2}/ndf %.0f/%d", fs[m]->GetChisquare(), fs[m]->GetNDF()));
    }
    cv.SaveAs(Form("%s/measB_fit_bdt_sp%d.pdf", figdir, s)); cv.SaveAs(Form("%s/measB_fit_bdt_sp%d.png", figdir, s));
  }
  return 0;
}
