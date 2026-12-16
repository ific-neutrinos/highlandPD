// Figuras de la nota técnica del 16-dic-2026 en B (de salidas ya existentes):
//   (1) B_fit_data: ajuste nominal a los datos del haz pi a 3, 6 y 7 GeV/c, con sus componentes (mu de K abajo, pi de
//       K->pi pi0, resto del fondo) y los residuos normalizados (n - nu)/sqrt(nu). Entrada: MEASB_FITOUT de measB_data.C
//       (measB_run.C con "beamW=1,MEASB_FITOUT=data/fitout_1216/fit_<p>GeV.root": el ajuste central del nominal).
//   (2) B_kbeam_kn_diff: fracción de mu de K del haz de K sin K reconstruida, datos menos simulación (mismo ajuste), por
//       variante (logs de measB_kbeam_kn.C, como B_kbeam_kn de measB_techplots_1215.C).
//   cd claude/files/minitrees; root -l -b -q '$HL/test/phase2/measB_techplots_1216.C+("<technote>/5_measB/figs")'
#include <TFile.h>
#include <TH1D.h>
#include <THStack.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cstdio>
#include <cmath>
#include <cstring>

namespace tp16 {
const int P[3] = {3, 6, 7};
std::string Line(const char* file, const char* key){ std::ifstream in(file); std::string l; while(std::getline(in, l))if(l.find(key) != std::string::npos)return l; return ""; }
double After(const std::string& l, const char* key){ size_t i = l.find(key); if(i == std::string::npos)return NAN;
  std::stringstream ss(l.substr(i + strlen(key))); double x = NAN; ss >> x; return x; }
void Save(TCanvas& c, const char* dir, const char* name){ c.SaveAs(Form("%s/%s.pdf", dir, name)); c.SaveAs(Form("%s/%s.png", dir, name)); }
}

int measB_techplots_1216(const char* dir){
  using namespace tp16;
  gStyle->SetOptStat(0); gSystem->mkdir(dir, true);
  // ---------------- (1) ajustes a los datos
  {
    TCanvas c("cF", "", 1500, 560); c.Divide(3, 1); std::vector<TObject*> keep;
    for(int i = 0; i < 3; i++){
      TFile* f = TFile::Open(Form("data/fitout_1216/fit_%dGeV.root", P[i])); if(!f){ printf("falta fit_%dGeV.root\n", P[i]); continue; }
      TH1D* d = (TH1D*)f->Get("data_s0"); TH1D* k = (TH1D*)f->Get("fitK_s0"); TH1D* kp = (TH1D*)f->Get("fitKpi2_s0"); TH1D* b = (TH1D*)f->Get("fitBkg_s0");
      TH1D* in = (TH1D*)f->Get("info_s0"); if(!d || !k || !kp || !b || !in)continue;
      TVirtualPad* pd = c.cd(i + 1);
      TPad* up = new TPad(Form("up%d", i), "", 0, 0.3, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.14);
      TPad* dn = new TPad(Form("dn%d", i), "", 0, 0, 1, 0.3); dn->SetTopMargin(0.02); dn->SetBottomMargin(0.32); dn->SetLeftMargin(0.14);
      pd->cd(); up->Draw(); dn->Draw(); up->cd();
      k->SetFillColor(kRed - 7); k->SetLineColor(kRed - 7); kp->SetFillColor(kOrange - 3); kp->SetLineColor(kOrange - 3);
      b->SetFillColor(kAzure - 9); b->SetLineColor(kAzure - 9);
      THStack* st = new THStack(Form("st%d", i), Form("%d GeV/#it{c}, pion beam;;candidates / 5 MeV/#it{c}", P[i])); keep.push_back(st);
      st->Add(k, "hist"); st->Add(kp, "hist"); st->Add(b, "hist");
      st->SetMaximum(1.35*std::max(st->GetMaximum(), d->GetMaximum() + std::sqrt(d->GetMaximum()))); st->Draw();
      st->GetXaxis()->SetLabelSize(0); st->GetYaxis()->SetTitleSize(0.05); st->GetYaxis()->SetLabelSize(0.045); st->GetYaxis()->SetTitleOffset(1.3);
      TH1D* tot = (TH1D*)k->Clone(Form("tot%d", i)); tot->Add(kp); tot->Add(b); tot->SetFillStyle(0); tot->SetLineColor(1); tot->SetLineWidth(2); tot->Draw("hist same");
      d->SetMarkerStyle(20); d->SetMarkerSize(0.7); d->SetLineColor(1); d->Draw("e1 same");
      TLegend* lg = new TLegend(0.55, 0.56, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
      lg->AddEntry(d, "data", "pe"); lg->AddEntry(tot, "fit", "l"); lg->AddEntry(b, "other background", "f");
      lg->AddEntry(kp, "#pi^{+} of K^{+}#rightarrow#pi^{+}#pi^{0}", "f"); lg->AddEntry(k, "kaon muons", "f"); lg->Draw();
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.042);
      tx.DrawLatex(0.17, 0.84, Form("N_{K} = %.0f #pm %.0f", in->GetBinContent(1), in->GetBinContent(2)));
      tx.DrawLatex(0.17, 0.78, Form("#chi^{2}/ndf = %.1f/%.0f", in->GetBinContent(3), in->GetBinContent(4)));
      tx.DrawLatex(0.17, 0.72, Form("#lambda = %.4f", in->GetBinContent(5)));
      dn->cd(); TH1D* r = (TH1D*)d->Clone(Form("r%d", i)); r->Reset();
      for(int j = 1; j <= d->GetNbinsX(); j++){ const double m = tot->GetBinContent(j); if(m > 0){ r->SetBinContent(j, (d->GetBinContent(j) - m)/std::sqrt(m)); r->SetBinError(j, 1); } }
      r->SetTitle(";momentum from range, #mu hypothesis (MeV/#it{c});(n - #nu)/#sqrt{#nu}"); r->SetMinimum(-3.5); r->SetMaximum(3.5);
      r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.10); r->GetYaxis()->SetTitleSize(0.09); r->GetYaxis()->SetLabelSize(0.09);
      r->GetYaxis()->SetTitleOffset(0.65); r->GetYaxis()->SetNdivisions(505); r->SetMarkerStyle(20); r->SetMarkerSize(0.6); r->Draw("p");
      TLine* z = new TLine(150, 0, 400, 0); z->SetLineStyle(2); z->Draw();
      printf("ajuste %d GeV: N_K %.1f +- %.1f, chi2 %.1f/%.0f, escala %.4f, N_pi datos %.0f\n", P[i], in->GetBinContent(1), in->GetBinContent(2),
             in->GetBinContent(3), in->GetBinContent(4), in->GetBinContent(5), in->GetBinContent(6));
    }
    Save(c, dir, "B_fit_data");
  }
  // ---------------- (2) fracción sin K, datos - simulación
  {
    const char* var[3] = {"b0_c1", "b1_c1", "b0_c0"}; const char* vn[3] = {"proton-beam bkg, #mu cuts (nominal)", "free bkg, #mu cuts", "proton-beam bkg, no #mu cuts"};
    TCanvas c("cN", "", 700, 500); c.SetLeftMargin(0.13);
    TH1D fr("frN", ";#it{p}_{beam} (GeV/#it{c});fraction without reconstructed K: data #minus simulation", 10, 2, 8); fr.SetMinimum(-0.5); fr.SetMaximum(0.5); fr.Draw();
    TLine z(2, 0, 8, 0); z.SetLineStyle(2); z.Draw();
    TLegend lg(0.15, 0.72, 0.7, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0); std::vector<TGraphErrors*> keep;
    const int col[3] = {kBlack, kAzure + 2, kRed + 1};
    for(int v = 0; v < 3; v++){ TGraphErrors* g = new TGraphErrors(); keep.push_back(g);
      for(int i = 0; i < 3; i++){ const TString f = Form("data/kbeamkn/kn_%dGeV_%s.log", P[i], var[v]);
        std::string ld = Line(f, "DATOS:"), lm = Line(f, "CIERRE"); if(ld.empty() || lm.empty())continue;
        const std::string sd = ld.substr(ld.find("-> f =")), sm = lm.substr(lm.find("-> f ="));
        const double fd = After(sd, "-> f ="), efd = After(sd, "+-"), fm = After(sm, "-> f ="), efm = After(sm, "+-");
        g->SetPoint(g->GetN(), P[i] + 0.12*(v - 1), fd - fm); g->SetPointError(g->GetN() - 1, 0, std::hypot(efd, efm));
        printf("sin K, %d GeV, %s: datos %.3f +- %.3f, MC %.3f +- %.3f, diferencia %+.3f +- %.3f\n", P[i], var[v], fd, efd, fm, efm, fd - fm, std::hypot(efd, efm)); }
      g->SetMarkerStyle(20 + v); g->SetMarkerColor(col[v]); g->SetLineColor(col[v]); g->Draw("P"); lg.AddEntry(g, vn[v], "pe"); }
    lg.Draw(); Save(c, dir, "B_kbeam_kn_diff");
  }
  return 0;
}
