// cmp_corr_pass.C (14-dic-2026): validación de la corrección del dE/dx y de la carga a nivel de candidato entre dos pasadas
// cualesquiera ("antes" A y "después" B), por periodo, con medianas y su error estadístico (1,2533 x sigma/sqrt(n), sigma de
// la mitad 16-84 %) y anchura 16-84 %. Uso:
//   root -l -b -q 'cmp_corr_pass.C+("dataA","dataB","mcA","mcB","salida","d01i","d01k","6 GeV")'
// Copia generalizada de cmp_corr_d01ij.C (11-dic), que sigue abajo con su comentario original:
// 11-dic-2026: comprobación de las correcciones de la d01j a nivel de candidato, frente a la d01i (mismos eventos).
//  d01i: MC sin corregir; datos con recombinación solo en las trazas (no en las forzadas) y sin dataChargeUnits.
//  d01j: MC con dEdxMCCorrection (r_Q(Q, theta_XZ), smearing); datos con recombinación también en las trazas forzadas y dQdx en
//        unidades del MC (x 1,0156e-3/1,038e-3 = 0,9784).
// Lo esperado: datos, trazas: dE/dx igual, cargas calibradas x 0,978; datos, cascadas: dE/dx cambia (recombinación nueva);
// MC: dE/dx y cargas cambian según r_Q (protones: bajan hacia los datos; MIP: ~igual, ancla 1,00). Datos/MC debe acercarse a 1.
// Muestras (como dataMC_bdtcontrol.C): protones limpios (beam slice, sin hijas, trmean_body > 3, chi2p < 10, hueco >= 10 cm),
// cósmicos con T0 (x < 0, chi2mu [0, 20)), cascadas de la beam slice (isshower, chi2mu [0, 20)).
//   cd files/minitrees; root -l -b -q 'cmp_corr_d01ij.C+("data/xs_data_6GeV_d01i.root","data/xs_data_6GeV_d01j.root",
//        "mc/xs_v100to105d01i.root","mc/xs_v100to105d01j.root","../../plots/corr_d01ij/c6")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TLine.h"
#include <cmath>
#include <cstdio>
#include <algorithm>

namespace cpp {
const int NS = 3, NV = 8, NF = 4, N = 1000;
const char* sn[NS] = {"prot", "cos", "shw"};
const char* st[NS] = {"clean stopping protons", "stopping cosmic #mu with T0", "beam-slice showers"};
const char* vn[NV] = {"trmean_body", "dedx_stop", "k_dedx", "intpeak", "as_mean5", "ar_charge10", "as_mean5_cal", "ar_charge10_cal"};
const char* vt[NV] = {"truncated mean dE/dx, body (MeV/cm)", "dE/dx in the last 5 cm (MeV/cm)", "dE/dx at the start (MeV/cm)",
                      "interior dE/dx peak (MeV/cm)", "mean charge within 5 cm of the start (ADC#timestick)",
                      "charge within 10 cm of the stop (ADC#timestick)", "calibrated mean charge, start (ADC#timestick)",
                      "calibrated charge within 10 cm of the stop (ADC#timestick)"};
const int nb[NV] = {600, 600, 600, 600, 600, 600, 600, 600};   // finos para los cuantiles; se reagrupan x10 al dibujar
const double lo[NV] = {0, 0, 0, 0, 0, 0, 0, 0}, hi[NV] = {8, 15, 15, 30, 300, 12000, 300, 12000};
TString fl[NF];
double Median(TH1D* h){ double q = 0.5, x; if(h->Integral() <= 0)return 0; h->GetQuantiles(1, &x, &q); return x; }
double Q(TH1D* h, double q){ double x; if(h->Integral() <= 0)return 0; h->GetQuantiles(1, &x, &q); return x; }
// error de la mediana: 1,2533 x (p84 - p16)/2 / sqrt(n)
double MedErr(TH1D* h){ double n = h->GetEntries(); return n > 0 ? 1.2533*0.5*(Q(h, 0.84) - Q(h, 0.16))/std::sqrt(n) : 0; }
}

int cmp_corr_pass(const char* di, const char* dj, const char* mi, const char* mj, const char* out,
                  const char* la = "d01i", const char* lb = "d01k", const char* per = "6 GeV"){
  using namespace cpp;
  gStyle->SetOptStat(0);
  fl[0] = Form("data %s", la); fl[1] = Form("data %s", lb); fl[2] = Form("MC %s", la); fl[3] = Form("MC %s", lb);
  const char* files[NF] = {di, dj, mi, mj};
  TH1D* h[NF][NS][NV];
  double nEv[NF] = {0};
  for(int f = 0; f < NF; f++){
    for(int s = 0; s < NS; s++)for(int v = 0; v < NV; v++){
      h[f][s][v] = new TH1D(Form("h%d_%s_%s", f, sn[s], vn[v]), "", nb[v], lo[v], hi[v]); h[f][s][v]->Sumw2(); }
    TFile fi(files[f]); TTree* t = (TTree*)fi.Get("ana"); if(!t){ printf("sin árbol en %s\n", files[f]); return 1; }
    Int_t hs, nc, pop[N], lev[N], sv[N], cc[N], nd[N], dns[N], shw[N], asn5[N];
    Float_t fs[N], fa[N], chi2mu[N], c2p[N], tmb[N], ct0[N], stp[N][3], dstop[N], kd[N], ipk[N], asc5[N], arc10[N], qst[N], qsp[N];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("hasslice", &hs); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc);
    I("cand_ndau", nd); I("cand_dau_nearstop", dns); I("cand_isshower", shw); I("cand_as_n5", asn5); I("cand_faces_stop", fs);
    I("cand_faces_start", fa); I("cand_chi2mu", chi2mu); I("cand_chi2p", c2p); I("cand_trmean_body", tmb); I("cand_t0", ct0);
    I("cand_stop", stp); I("cand_dedx_stop", dstop); I("cand_k_dedx", kd); I("cand_intpeak", ipk); I("cand_as_charge5", asc5);
    I("cand_ar_charge10", arc10); I("cand_qcal_start", qst); I("cand_qcal_stop", qsp);
    const Long64_t ne = t->GetEntries();
    for(Long64_t e = 0; e < ne; e++){
      t->GetEntry(e); nEv[f]++;
      for(int j = 0; j < std::min(nc, N); j++){
        if(lev[j] < 1 || sv[j] != 2 || std::min(fs[j], fa[j]) <= 10)continue;
        const double gap = stp[j][2] < -900 ? 1e9 : std::min(std::abs(stp[j][2] - 230.), std::abs(stp[j][2] - 462.));
        bool in[NS];
        in[0] = pop[j] == 0 && hs && gap >= 10 && nd[j] == 0 && dns[j] == 0 && tmb[j] > 3.0 && c2p[j] >= 0 && c2p[j] < 10 && shw[j] == 0;
        in[1] = pop[j] == 1 && cc[j] == 1 && chi2mu[j] >= 0 && chi2mu[j] < 20 && stp[j][0] < 0 && ct0[j] > -900;
        in[2] = pop[j] == 0 && hs && shw[j] == 1 && chi2mu[j] >= 0 && chi2mu[j] < 20;
        const double as5 = asn5[j] > 0 ? asc5[j]/asn5[j] : -1;
        const double val[NV] = {tmb[j], dstop[j], kd[j], ipk[j], as5, arc10[j], (as5 > 0 && qst[j] > 0) ? qst[j]*as5 : -1.,
                                qsp[j] > 0 ? qsp[j]*arc10[j] : -1.};
        for(int s = 0; s < NS; s++){ if(!in[s])continue;
          for(int v = 0; v < NV; v++)if(val[v] > lo[v])h[f][s][v]->Fill(std::min(val[v], hi[v] - 1e-6*hi[v])); }
      }
    }
  }
  // tabla: medianas (con error) y cocientes datos/MC antes y después; anchura 16-84 % relativa a la mediana
  printf("Validación de la corrección a nivel de candidato, %s: %s (antes) -> %s (después)\n", per, la, lb);
  printf("Eventos: datos %s %.0f, %s %.0f; MC %s %.0f, %s %.0f\n", la, nEv[0], lb, nEv[1], la, nEv[2], lb, nEv[3]);
  for(int s = 0; s < NS; s++){
    printf("\n== %s: candidatos datos %.0f/%.0f, MC %.0f/%.0f\n", st[s], h[0][s][0]->GetEntries(), h[1][s][0]->GetEntries(),
           h[2][s][0]->GetEntries(), h[3][s][0]->GetEntries());
    printf("   %-16s %8s %8s %8s %8s | %15s %15s | %13s %13s\n", "variable", "dat A", "dat B", "MC A", "MC B",
           "dat/MC A", "dat/MC B", "anch d/MC A", "anch d/MC B");
    for(int v = 0; v < NV; v++){
      double m[NF], e[NF], w[NF];
      for(int f = 0; f < NF; f++){ m[f] = Median(h[f][s][v]); e[f] = MedErr(h[f][s][v]);
        w[f] = m[f] > 0 ? (Q(h[f][s][v], 0.84) - Q(h[f][s][v], 0.16))/m[f] : 0; }
      auto R = [&](int a, int b){ return m[b] > 0 ? m[a]/m[b] : 0.; };
      auto RE = [&](int a, int b){ return (m[a] > 0 && m[b] > 0) ? R(a, b)*std::hypot(e[a]/m[a], e[b]/m[b]) : 0.; };
      printf("   %-16s %8.4g %8.4g %8.4g %8.4g | %7.3f+-%-6.3f %7.3f+-%-6.3f | %13.3f %13.3f\n", vn[v], m[0], m[1], m[2], m[3],
             R(0, 2), RE(0, 2), R(1, 3), RE(1, 3), w[2] > 0 ? w[0]/w[2] : 0, w[3] > 0 ? w[1]/w[3] : 0);
    }
  }
  // figuras: arriba las cuatro distribuciones normalizadas, abajo datos/MC antes (d01i) y después (d01j)
  TCanvas c("c", "", 900, 800);
  const int col[NF] = {kGray + 2, kBlack, kRed - 7, kRed + 1}, sty[NF] = {2, 1, 2, 1};
  for(int s = 0; s < NS; s++)for(int v = 0; v < NV; v++){
    c.Clear();
    TPad p1("p1", "", 0, 0.32, 1, 1), p2("p2", "", 0, 0, 1, 0.32);
    p1.SetBottomMargin(0.02); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.3); p1.Draw(); p2.Draw();
    p1.cd();
    TH1D* n[NF]; double ymax = 0;
    for(int f = 0; f < NF; f++){ n[f] = (TH1D*)h[f][s][v]->Clone(Form("n%d", f)); n[f]->Rebin(10); if(n[f]->Integral() > 0)n[f]->Scale(1./n[f]->Integral());
      ymax = std::max(ymax, n[f]->GetMaximum()); }
    for(int f = 0; f < NF; f++){
      n[f]->SetLineColor(col[f]); n[f]->SetLineStyle(sty[f]); n[f]->SetLineWidth(2); n[f]->SetMarkerColor(col[f]);
      n[f]->SetMaximum(1.25*ymax); n[f]->SetMinimum(0); n[f]->GetXaxis()->SetLabelSize(0); n[f]->GetYaxis()->SetTitle("fraction");
      if(f == 1){ n[f]->SetMarkerStyle(20); n[f]->SetMarkerSize(0.7); }
      n[f]->Draw(f == 0 ? "hist" : f == 1 ? "e1 same" : "hist same");
    }
    TLegend lg(0.55, 0.62, 0.89, 0.88); lg.SetBorderSize(0);
    for(int f = 0; f < NF; f++)lg.AddEntry(n[f], Form("%s (med. %.3g)", fl[f].Data(), Median(h[f][s][v])), f == 1 ? "lep" : "l");
    lg.Draw();
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04); tt.DrawLatex(0.12, 0.93, Form("#bf{DUNE:ProtoDUNE-SP} %s, %s", per, st[s]));
    p2.cd();
    TH1D* rI = (TH1D*)n[0]->Clone("rI"); rI->Divide(n[2]); TH1D* rJ = (TH1D*)n[1]->Clone("rJ"); rJ->Divide(n[3]);
    rI->SetLineColor(kGray + 2); rI->SetMarkerColor(kGray + 2); rI->SetMarkerStyle(24); rI->SetLineStyle(1);
    rJ->SetLineColor(kBlack); rJ->SetMarkerStyle(20);
    rI->SetMinimum(0.); rI->SetMaximum(2.5); rI->GetYaxis()->SetTitle("data/MC"); rI->GetYaxis()->SetNdivisions(505);
    rI->GetYaxis()->SetTitleSize(0.1); rI->GetYaxis()->SetTitleOffset(0.4); rI->GetYaxis()->SetLabelSize(0.08);
    rI->GetXaxis()->SetLabelSize(0.09); rI->GetXaxis()->SetTitleSize(0.1); rI->GetXaxis()->SetTitle(vt[v]); rI->GetXaxis()->SetLabelSize(0.08);
    rI->Draw("e1"); rJ->Draw("e1 same");
    TLine l1(lo[v], 1, hi[v], 1); l1.SetLineStyle(2); l1.Draw();
    TLegend l2(0.13, 0.80, 0.55, 0.95); l2.SetNColumns(2); l2.SetTextSize(0.07); l2.SetBorderSize(0); l2.SetFillStyle(0);
    l2.AddEntry(rI, la, "lep"); l2.AddEntry(rJ, lb, "lep"); l2.Draw();
    c.Print(Form("%s_%s_%s.png", out, sn[s], vn[v])); c.Print(Form("%s_%s_%s.pdf", out, sn[s], vn[v]));
    for(int f = 0; f < NF; f++)delete n[f]; delete rI; delete rJ;
  }
  return 0;
}
