// Muestra de control de protones secundarios que paran (8-dic-2026), sobre los árboles de dump_stopping_hits.C.
// Selección SIN dE/dx ni chi2 (decisión del usuario: empezar sin chi2 y añadirlo si hace falta), cortes acumulados:
//   1 traza con hits de calorimetría (>= 5)         2 los dos extremos a > 10 cm de las caras
//   3 parada a > 10 cm de los huecos de las APA (z 230 y 462)
//   4 sin hijas (ndau == 0: ni trazas ni cascadas)   5 sin Michel (CNN: ningún hit Michel a < 10 cm de la parada ni propio)
//   6 etiqueta: media truncada (10-60 %, como TruncMean) del dE/dx de los hits con rango residual desde la parada en
//     [10, 30) cm > tmCut (3,0 MeV/cm por defecto; protón ~4, mu/pi ~2,3), con >= 5 hits en la ventana. No toca la sonda
//     (los últimos 10 cm). Sustituye al corte de inicio a < 10 cm del vértice (no daba pureza y quitaba el 90 %).
//   7 parada aislada: ningún inicio ni final de otra partícula a < kIso (10) cm (dend_stop; propuesta del usuario: que el
//     "sin hijas" no sea un fallo de reconstrucción)
// En MC, composición true de cada paso: protón que para (proceso final distinto de protonInelastic: acaba ionizando, con
// momento final de 5-50 MeV/c, no 0), protón que interacciona (protonInelastic), mu/pi, otros.
// Después compara datos y MC en la muestra final (normalizado al número de trazas): mediana de dE/dx por intervalo de
// rango residual desde la parada (rr_stop), dedx_stop y ar_charge10_cal (= qcal_stop x carga a < 10 cm de la parada).
//
//   root -l -b -q 'test/phase2/stopping_protons.C+("datos.root", "mc.root", "prefijo_figuras", 3.0)'
#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TPad.h"
#include "TLine.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace stp {
  const int kNCut = 8;
  const char* kCutName[kNCut] = {"candidatos de la beam slice", ">= 5 hits de calorimetria", "extremos a > 10 cm de las caras",
                                 "parada a > 10 cm de los huecos", "sin hijas", "sin Michel", "media truncada rr 10-30 > corte",
                                 "parada a > 10 cm de extremos ajenos"};
  const double kIso = 10.;   // cm
  const int kProtonInelastic = 8;   // AnaTrueParticleB::protonInelastic
  const int kNRR = 30;           // intervalos de 1 cm de rr_stop, de 0 a 30 cm
  enum { kPStop = 0, kPInt, kMuPi, kOther, kNoTrue, kNCat };
  const char* kCatName[kNCat] = {"p que para", "p que interacciona", "mu/pi", "otros", "sin verdad"};

  struct Sample {
    long n[kNCut] = {0}; long cat[kNCut][kNCat] = {{0}};
    std::vector<float> rrDedx[kNRR];   // dE/dx de los hits de la muestra final por intervalo de rr_stop
    TH1F *hStop, *hAr10, *hLen;
  };

  int Category(int pdg, int procEnd){
    if(pdg == 0)return kNoTrue;
    if(pdg == 2212)return procEnd == kProtonInelastic ? kPInt : kPStop;
    if(std::abs(pdg) == 13 || std::abs(pdg) == 211)return kMuPi;
    return kOther;
  }

  const double kTagMin = 10., kTagMax = 30.;   // cm: ventana de la etiqueta (rango residual desde la parada)
  double TagTruncMean(const std::vector<float>& de, const std::vector<float>& rr){
    std::vector<double> v;
    for(size_t k = 0; k < de.size(); k++)if(de[k] > 0 && de[k] <= 100 && rr[k] >= kTagMin && rr[k] < kTagMax)v.push_back(de[k]);
    if(v.size() < 5)return -1;
    std::sort(v.begin(), v.end());
    const size_t i0 = size_t(0.1*v.size()), i1 = size_t(0.6*v.size());
    double sum = 0; for(size_t i = i0; i < i1; i++)sum += v[i];
    return i1 > i0 ? sum/(i1 - i0) : -1;
  }

  double Median(std::vector<float> v){
    if(v.empty())return -1;
    std::sort(v.begin(), v.end()); return v[v.size()/2];
  }

  void Fill(const char* file, Sample& s, const char* tag, double tmCut){
    s.hStop = new TH1F(Form("hStop_%s", tag), ";dE/dx en los 5 cm de la parada (MeV/cm);trazas (normalizado)", 40, 0, 20);
    s.hAr10 = new TH1F(Form("hAr10_%s", tag), ";carga calibrada a < 10 cm de la parada;trazas (normalizado)", 40, 0, 10000);
    s.hLen  = new TH1F(Form("hLen_%s", tag),  ";longitud (cm);trazas (normalizado)", 40, 0, 200);
    TFile f(file); TTree* t = (TTree*)f.Get("trk");
    if(!t){ printf("sin árbol trk en %s\n", file); return; }
    Int_t ndau, ndauTrk, ndauShw, nMichOwn, arNMich[3], tpdg, tproc;
    Float_t dEndStop, length, facesStart, facesStop, zStop, vtxStart, dedxStop, arQ[3], qcalStop;
    std::vector<float> *dedx = nullptr, *rrStop = nullptr;
    t->SetBranchAddress("length", &length); t->SetBranchAddress("faces_start", &facesStart); t->SetBranchAddress("faces_stop", &facesStop);
    t->SetBranchAddress("zstop", &zStop); t->SetBranchAddress("dend_stop", &dEndStop); t->SetBranchAddress("vtx_start", &vtxStart);
    t->SetBranchAddress("ndau", &ndau); t->SetBranchAddress("ndau_trk", &ndauTrk); t->SetBranchAddress("ndau_shw", &ndauShw);
    t->SetBranchAddress("nmichel_own", &nMichOwn); t->SetBranchAddress("ar_nmichel", arNMich);
    t->SetBranchAddress("dedx_stop", &dedxStop); t->SetBranchAddress("ar_charge", arQ); t->SetBranchAddress("qcal_stop", &qcalStop);
    t->SetBranchAddress("truepdg", &tpdg); t->SetBranchAddress("trueprocend", &tproc);
    t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("rr_stop", &rrStop);
    for(Long64_t i = 0; i < t->GetEntries(); i++){
      t->GetEntry(i);
      int nGood = 0; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] >= 0)nGood++;
      const double gap = std::min(std::fabs(zStop - 230.), std::fabs(zStop - 462.));
      const bool pass[kNCut] = {true, nGood >= 5, facesStart > 10 && facesStop > 10, gap > 10,
                                ndau == 0 && ndauTrk == 0 && ndauShw == 0, arNMich[1] == 0 && nMichOwn == 0,
                                TagTruncMean(*dedx, *rrStop) > tmCut, dEndStop < 0 || dEndStop > kIso};
      const int c = Category(tpdg, tproc);
      int last = -1;
      for(int k = 0; k < kNCut; k++){ if(!pass[k])break; s.n[k]++; s.cat[k][c]++; last = k; }
      if(last != kNCut - 1)continue;
      s.hStop->Fill(dedxStop); s.hLen->Fill(length);
      if(qcalStop > 0)s.hAr10->Fill(qcalStop*arQ[1]);
      for(size_t k = 0; k < dedx->size(); k++){
        const float rr = (*rrStop)[k], de = (*dedx)[k];
        if(de <= 0 || de > 100 || rr < 0 || rr >= kNRR)continue;
        s.rrDedx[int(rr)].push_back(de);
      }
    }
    for(TH1F* h : {s.hStop, s.hAr10, s.hLen})h->SetDirectory(nullptr);
  }
}

void stopping_protons(const char* fData, const char* fMC, const char* figs = "stopping_protons", double tmCut = 3.0){
  using namespace stp;
  Sample d, m;
  Fill(fData, d, "data", tmCut); Fill(fMC, m, "mc", tmCut);
  printf("corte de la etiqueta: media truncada (rr %.0f-%.0f cm) > %.2f MeV/cm\n", kTagMin, kTagMax, tmCut);

  printf("\n%-34s %9s %9s %8s   composición MC (%%): ", "corte", "datos", "MC", "datos/MC");
  for(int c = 0; c < kNCat; c++)printf(" %s |", kCatName[c]); printf("\n");
  for(int k = 0; k < kNCut; k++){
    const double r = (d.n[0] > 0 && m.n[0] > 0 && m.n[k] > 0) ? (double(d.n[k])/d.n[0])/(double(m.n[k])/m.n[0]) : -1;
    printf("%-34s %9ld %9ld %8.3f  ", kCutName[k], d.n[k], m.n[k], r);
    for(int c = 0; c < kNCat; c++)printf(" %6.1f", m.n[k] > 0 ? 100.*m.cat[k][c]/m.n[k] : 0.); printf("\n");
  }
  printf("(datos/MC: fracción que sobrevive desde el primer paso, datos entre MC)\n");

  printf("\nMediana de dE/dx (MeV/cm) por intervalo de rango residual desde la parada, muestra final:\n");
  printf("%8s %8s %8s %8s %8s %8s\n", "rr (cm)", "n datos", "n MC", "datos", "MC", "datos/MC");
  std::vector<double> x, ratio, md, mm;
  for(int b = 0; b < kNRR; b++){
    const double a = Median(d.rrDedx[b]), c = Median(m.rrDedx[b]);
    printf("%4d-%-3d %8zu %8zu %8.3f %8.3f %8.3f\n", b, b + 1, d.rrDedx[b].size(), m.rrDedx[b].size(), a, c, (a > 0 && c > 0) ? a/c : -1.);
    if(a > 0 && c > 0){ x.push_back(b + 0.5); md.push_back(a); mm.push_back(c); ratio.push_back(a/c); }
  }
  for(TH1F* h : {d.hStop, m.hStop})printf("%s: media %.3f, %0.f entradas\n", h->GetName(), h->GetMean(), h->GetEntries());
  for(TH1F* h : {d.hAr10, m.hAr10})printf("%s: media %.1f, %0.f entradas\n", h->GetName(), h->GetMean(), h->GetEntries());
  if(m.hStop->GetMean() > 0)printf("dedx_stop datos/MC (medias) %.3f\n", d.hStop->GetMean()/m.hStop->GetMean());
  if(m.hAr10->GetMean() > 0)printf("ar_charge10_cal datos/MC (medias) %.3f\n", d.hAr10->GetMean()/m.hAr10->GetMean());

  // figuras: mediana de dE/dx frente a rr_stop con el cociente, y las distribuciones (MC normalizado a datos)
  if(x.empty())return;
  TCanvas cv("cv", "", 700, 700);
  TPad up("up", "", 0, 0.3, 1, 1), dn("dn", "", 0, 0, 1, 0.3);
  up.SetBottomMargin(0.02); dn.SetTopMargin(0.02); dn.SetBottomMargin(0.3); up.Draw(); dn.Draw();
  up.cd();
  TGraph gd(x.size(), x.data(), md.data()), gm(x.size(), x.data(), mm.data());
  gm.SetTitle(";rango residual desde la parada (cm);mediana de dE/dx (MeV/cm)"); gm.SetLineColor(kRed); gm.SetLineWidth(2);
  gd.SetMarkerStyle(20);
  gm.Draw("AL"); gd.Draw("P same");
  TLegend lg(0.6, 0.7, 0.88, 0.88); lg.AddEntry(&gd, "datos", "p"); lg.AddEntry(&gm, "MC", "l"); lg.Draw();
  dn.cd();
  TGraph gr(x.size(), x.data(), ratio.data());
  gr.SetTitle(";rango residual desde la parada (cm);datos/MC"); gr.SetMarkerStyle(20);
  gr.GetYaxis()->SetRangeUser(0.85, 1.15); gr.GetXaxis()->SetLabelSize(0.1); gr.GetXaxis()->SetTitleSize(0.1);
  gr.GetYaxis()->SetLabelSize(0.08); gr.GetYaxis()->SetTitleSize(0.09); gr.GetYaxis()->SetTitleOffset(0.5);
  gr.Draw("AP");
  TLine one(0, 1, kNRR, 1); one.SetLineStyle(2); one.Draw();
  cv.SaveAs(Form("%s_dedx_rr.png", figs));
  TCanvas c2("c2", "", 1200, 400); c2.Divide(3, 1);
  int ip = 1;
  for(auto pr : {std::make_pair(d.hStop, m.hStop), std::make_pair(d.hAr10, m.hAr10), std::make_pair(d.hLen, m.hLen)}){
    c2.cd(ip++);
    TH1F* hd = pr.first; TH1F* hm = pr.second;
    if(hm->Integral() > 0)hm->Scale(hd->Integral()/hm->Integral());
    hm->SetLineColor(kRed); hm->SetLineWidth(2); hd->SetMarkerStyle(20);
    hm->SetMaximum(1.3*std::max(hm->GetMaximum(), hd->GetMaximum()));
    hm->Draw("hist"); hd->Draw("E same");
  }
  c2.SaveAs(Form("%s_vars.png", figs));
}
