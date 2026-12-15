// Figuras de la nota técnica para el trabajo del 15-dic-2026 en B (todas de logs y volcados ya existentes):
//   (1) B_Y_w, B_Y_double_w: Y_reco y cocientes dobles con la corrección de los pesos del haz (nominal), logs _nominal_w2.
//   (2) B_beamtoys: dispersión de datos/MC y de los cocientes dobles en los 100 toys de los pesos del haz.
//   (3) B_thr: datos/MC frente al umbral del BDT (ajuste, measB_thr) y cuenta sin ajuste en 220-245 (volcado MEASB_CANDOUT).
//   (4) B_kbeam_tof: TOF de la especie ambigua K/p a 3 GeV, con las ventanas de K y de p.
//   (5) B_kbeam_knfit: ajuste del haz de K en datos, sin K reconstruida (k_n = 0) y con ella, a 3, 6 y 7 GeV.
//   (6) B_kbeam_kn: fracción sin K reconstruida, datos frente al mismo ajuste en el MC, por variante.
//   (7) B_kbeam_eff: eficiencia del BDT datos/MC con el haz de K frente al umbral.
//   cd claude/files/minitrees; root -l -b -q '$HL/test/phase2/measB_techplots_1215.C+("../../plots/measB_1215")'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <THStack.h>
#include <TGraphErrors.h>
#include <TGraphAsymmErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <cstdio>
#include <cmath>

namespace tp15 {
const int P[3] = {3, 6, 7};
// primera línea del log que contiene key
std::string Line(const char* file, const char* key){ std::ifstream in(file); std::string l; while(std::getline(in, l))if(l.find(key) != std::string::npos)return l; return ""; }
double After(const std::string& l, const char* key, int skip = 0){ size_t i = l.find(key); if(i == std::string::npos)return NAN;
  std::stringstream ss(l.substr(i + strlen(key))); double x = NAN; std::string tmp; for(int k = 0; k < skip; k++)ss >> tmp; ss >> x; return x; }
void Save(TCanvas& c, const char* dir, const char* name){ c.SaveAs(Form("%s/%s.pdf", dir, name)); c.SaveAs(Form("%s/%s.png", dir, name)); }
}

int measB_techplots_1215(const char* dir = "../../plots/measB_1215"){
  using namespace tp15;
  gSystem->mkdir(dir, true); gStyle->SetOptStat(0); gStyle->SetEndErrorSize(3);
  // ---------------- (1) Y_reco y cocientes dobles con la corrección del haz
  double yd[3], eyd[3], ym[3], eym[3], yb[3], yf[3], rr[3];
  for(int i = 0; i < 3; i++){ const TString f = Form("data/measB_data_%dGeV_nominal_w2.log", P[i]);
    std::string l = Line(f, "MC nominal: Y_reco ="); ym[i] = After(l, "Y_reco =") * 1e3; eym[i] = After(l, "+-") * 1e3;
    l = Line(f, "datos: N_K"); yd[i] = After(l, "Y_reco =") * 1e3; eyd[i] = After(l, "Y_reco =", 2) * 1e3; rr[i] = After(l, "datos/MC nominal =");   // cociente sin redondeo de los Y
    l = Line(f, "modelos ("); yb[i] = After(l, "BERT 10.6") * 1e3; yf[i] = After(l, "FTFP_BERT 11.2") * 1e3;
    printf("%d GeV: datos %.3f +- %.3f, MC %.3f +- %.3f, Bertini 10.6 %.3f, FTFP_BERT 11.2 %.3f (x 1e-3)\n", P[i], yd[i], eyd[i], ym[i], eym[i], yb[i], yf[i]); }
  {
    TCanvas c("cY", "", 700, 700); TPad p1("p1", "", 0, 0.32, 1, 1), p2("p2", "", 0, 0, 1, 0.32);
    p1.SetBottomMargin(0.02); p2.SetTopMargin(0.02); p2.SetBottomMargin(0.3); p1.Draw(); p2.Draw(); p1.cd();
    TGraphErrors gd, gm, gb, gf; for(int i = 0; i < 3; i++){ gd.SetPoint(i, P[i], yd[i]); gd.SetPointError(i, 0, eyd[i]);
      gm.SetPoint(i, P[i], ym[i]); gm.SetPointError(i, 0.25, eym[i]); gb.SetPoint(i, P[i] + 0.12, yb[i]); gf.SetPoint(i, P[i] - 0.12, yf[i]); }
    TH1D fr("frY", ";p_{beam} (GeV/c);Y_{reco} (#times10^{-3})", 10, 2, 8); fr.SetMaximum(7.5); fr.SetMinimum(2); fr.GetXaxis()->SetLabelSize(0); fr.Draw();
    gm.SetFillColor(kAzure - 9); gm.Draw("2"); gb.SetMarkerStyle(25); gb.SetMarkerColor(kRed + 1); gb.SetLineColor(kRed + 1); gb.SetMarkerSize(1.3); gb.Draw("P");
    gf.SetMarkerStyle(26); gf.SetMarkerColor(kGreen + 2); gf.SetLineColor(kGreen + 2); gf.SetMarkerSize(1.3); gf.Draw("P"); gd.SetMarkerStyle(20); gd.Draw("P");
    TLegend lg(0.13, 0.62, 0.6, 0.88); lg.SetBorderSize(0); lg.AddEntry(&gd, "data (stat.)", "pe"); lg.AddEntry(&gm, "QGSP_BERT 10.6 (nominal), beam-weighted", "f");
    lg.AddEntry(&gb, "Bertini 10.6", "p"); lg.AddEntry(&gf, "FTFP_BERT 11.2", "p"); lg.Draw();
    p2.cd(); TH1D fr2("frR", ";p_{beam} (GeV/c);data / nominal", 10, 2, 8); fr2.SetMinimum(0.6); fr2.SetMaximum(1.4);
    for(auto a : {fr2.GetXaxis(), fr2.GetYaxis()}){ a->SetLabelSize(0.1); a->SetTitleSize(0.1); } fr2.GetYaxis()->SetTitleOffset(0.45); fr2.GetYaxis()->SetNdivisions(505); fr2.Draw();
    TGraphErrors r, rb, rf; for(int i = 0; i < 3; i++){ r.SetPoint(i, P[i], rr[i]); r.SetPointError(i, 0, rr[i] * eyd[i] / yd[i]);
      rb.SetPoint(i, P[i] + 0.12, yb[i] / ym[i]); rf.SetPoint(i, P[i] - 0.12, yf[i] / ym[i]); }
    TLine one(2, 1, 8, 1); one.SetLineStyle(2); one.Draw(); rb.SetMarkerStyle(25); rb.SetMarkerColor(kRed + 1); rb.SetLineColor(kRed + 1); rb.SetMarkerSize(1.3); rb.Draw("P");
    rf.SetMarkerStyle(26); rf.SetMarkerColor(kGreen + 2); rf.SetMarkerSize(1.3); rf.Draw("P"); r.SetMarkerStyle(20); r.Draw("P");
    Save(c, dir, "B_Y_w");
  }
  {
    TCanvas c("cD", "", 700, 500); TH1D fr("frD", ";p_{beam} (GeV/c);(data/MC)_{p} / (data/MC)_{3 GeV}", 10, 5, 8); fr.SetMinimum(0.5); fr.SetMaximum(1.5); fr.Draw();
    TGraphErrors g, gb, gf;
    const double r3 = rr[0];
    for(int i = 1; i < 3; i++){ const double r = rr[i] / r3; g.SetPoint(i - 1, P[i], r);
      g.SetPointError(i - 1, 0, r * sqrt(pow(eyd[i] / yd[i], 2) + pow(eyd[0] / yd[0], 2)));
      gb.SetPoint(i - 1, P[i], (yb[i] / ym[i]) / (yb[0] / ym[0])); gf.SetPoint(i - 1, P[i], (yf[i] / ym[i]) / (yf[0] / ym[0]));
      printf("cociente %d/3 = %.3f +- %.3f; Bertini %.3f, FTFP_BERT 11.2 %.3f\n", P[i], r, g.GetErrorY(i - 1), gb.GetY()[i - 1], gf.GetY()[i - 1]); }
    TLine one(5, 1, 8, 1); one.SetLineStyle(2); one.Draw();
    gb.SetMarkerStyle(25); gb.SetMarkerColor(kRed + 1); gb.SetLineColor(kRed + 1); gb.Draw("P"); gf.SetMarkerStyle(26); gf.SetMarkerColor(kGreen + 2); gf.Draw("P");
    g.SetMarkerStyle(20); g.Draw("P");
    TLegend lg(0.13, 0.7, 0.6, 0.88); lg.SetBorderSize(0); lg.AddEntry(&g, "data (stat.), beam-weighted nominal", "pe"); lg.AddEntry(&gb, "Bertini 10.6 / nominal", "p");
    lg.AddEntry(&gf, "FTFP_BERT 11.2 / nominal", "p"); lg.Draw(); Save(c, dir, "B_Y_double_w");
  }
  // ---------------- (2) toys de los pesos del haz
  {
    std::map<int, std::map<int, double>> r; std::ifstream in("data/measB_beamtoys_d01lw.txt"); double p, sp, t, x, a, b;
    while(in >> p >> sp >> t >> x >> a >> b)if(sp == 0)r[(int)std::lround(p)][(int)t] = x;
    TCanvas c("cT", "", 1000, 450); c.Divide(2, 1);
    TH1D* h[3]; TH1D* d[2]; const int col[3] = {kBlack, kAzure + 2, kRed + 1};
    for(int i = 0; i < 3; i++){ h[i] = new TH1D(Form("ht%d", i), ";data/MC in the toy / mean;toys", 40, 0.97, 1.03); h[i]->SetLineColor(col[i]); h[i]->SetLineWidth(2); }
    for(int i = 0; i < 2; i++){ d[i] = new TH1D(Form("hd%d", i), ";double ratio in the toy / mean;toys", 40, 0.97, 1.03); d[i]->SetLineColor(col[i + 1]); d[i]->SetLineWidth(2); }
    double mean[3] = {0, 0, 0}, md[2] = {0, 0}; int n = 0;
    for(auto& [toy, x3] : r[3]){ if(!r[6].count(toy) || !r[7].count(toy))continue; mean[0] += x3; mean[1] += r[6][toy]; mean[2] += r[7][toy];
      md[0] += r[6][toy] / x3; md[1] += r[7][toy] / x3; n++; }
    for(int i = 0; i < 3; i++)mean[i] /= n; for(int i = 0; i < 2; i++)md[i] /= n;
    for(auto& [toy, x3] : r[3]){ if(!r[6].count(toy) || !r[7].count(toy))continue; h[0]->Fill(x3 / mean[0]); h[1]->Fill(r[6][toy] / mean[1]); h[2]->Fill(r[7][toy] / mean[2]);
      d[0]->Fill(r[6][toy] / x3 / md[0]); d[1]->Fill(r[7][toy] / x3 / md[1]); }
    c.cd(1); double mx = 0; for(auto x : h)mx = std::max(mx, x->GetMaximum()); h[0]->SetMaximum(1.3 * mx); h[0]->Draw("hist"); h[1]->Draw("hist same"); h[2]->Draw("hist same");
    TLegend l1(0.12, 0.7, 0.5, 0.88); l1.SetBorderSize(0); for(int i = 0; i < 3; i++)l1.AddEntry(h[i], Form("%d GeV/c, RMS %.2f%%", P[i], 100 * h[i]->GetRMS()), "l"); l1.Draw();
    c.cd(2); mx = std::max(d[0]->GetMaximum(), d[1]->GetMaximum()); d[0]->SetMaximum(1.3 * mx); d[0]->Draw("hist"); d[1]->Draw("hist same");
    TLegend l2(0.12, 0.75, 0.5, 0.88); l2.SetBorderSize(0); l2.AddEntry(d[0], Form("6/3, RMS %.2f%%", 100 * d[0]->GetRMS()), "l"); l2.AddEntry(d[1], Form("7/3, RMS %.2f%%", 100 * d[1]->GetRMS()), "l"); l2.Draw();
    Save(c, dir, "B_beamtoys"); printf("toys: %d\n", n);
  }
  // ---------------- (3) datos/MC frente al umbral: ajuste (measB_thr) y cuenta sin ajuste en 220-245
  {
    TCanvas c("cH", "", 1200, 420); c.Divide(3, 1);
    std::vector<TGraphErrors*> keep;
    for(int i = 0; i < 3; i++){ c.cd(i + 1); gPad->SetLeftMargin(0.13);
      TGraphErrors* gfit = new TGraphErrors(); keep.push_back(gfit);
      { std::ifstream in(Form("data/thrscan/measB_thr_%dGeV_d01l.log", P[i])); std::string l;
        while(std::getline(in, l)){ std::stringstream ss(l); double d, t1, t2, nmc, nk, enk, rat, eb; std::string sl, rel, pm;
          if(l.size() < 3 || (l[1] != '-' && l[1] != '+'))continue;
          if(!(ss >> d >> t1 >> sl >> t2 >> nmc >> rel >> nk >> pm >> enk >> rat >> eb))continue;
          if(!std::isfinite(eb))continue; const int k = gfit->GetN(); gfit->SetPoint(k, t1, rat); gfit->SetPointError(k, 0, eb); } }
      TGraphErrors* gw = new TGraphErrors(); keep.push_back(gw);
      { TFile f(Form("mc/toys/measB_cand_%dGeV_d01l.root", P[i])); TTree* t = (TTree*)f.Get("pre");
        const double nbm = ((TTree*)f.Get("beam"))->GetEntries(), nbd = ((TTree*)f.Get("beamd"))->GetEntries();
        for(double d = -0.13; d < 0.18; d += 0.05){ const double nd = t->GetEntries(Form("side==1&&p>220&&p<245&&m>%f", d)), nm = t->GetEntries(Form("side==0&&p>220&&p<245&&m>%f", d));
          const double r = (nd / nbd) / (nm / nbm); const int k = gw->GetN(); gw->SetPoint(k, 0.23 + d + 0.004, r); gw->SetPointError(k, 0, r * sqrt(1 / nd + 1 / nm)); } }
      TH1D fr(Form("frH%d", i), Form("%d GeV/c;threshold of the nominal BDT;data / simulation", P[i]), 10, 0.07, 0.43); fr.SetMinimum(0.4); fr.SetMaximum(1.4); fr.DrawCopy();
      TLine one(0.07, 1, 0.43, 1); one.SetLineStyle(2); one.DrawClone(); TLine nom(0.23, 0.4, 0.23, 1.4); nom.SetLineStyle(3); nom.DrawClone();
      gfit->SetMarkerStyle(20); gfit->Draw("P"); gw->SetMarkerStyle(24); gw->SetMarkerColor(kRed + 1); gw->SetLineColor(kRed + 1); gw->Draw("P");
      if(i == 0){ TLegend* lg = new TLegend(0.15, 0.15, 0.85, 0.3); lg->SetBorderSize(0); lg->AddEntry(gfit, "fit (Y_{reco}), bootstrap errors", "pe");
        lg->AddEntry(gw, "count in 220-245 MeV/c per beam particle, no fit", "pe"); lg->Draw(); } }
    Save(c, dir, "B_thr");
  }
  // ---------------- (4) TOF a 3 GeV
  {
    TFile f("data/xs_data_3GeV_d01k.root"); TTree* t = (TTree*)f.Get("ana");
    TH1D hk("hk", ";time of flight (ns);beam particles / 0.25 ns", 80, 90, 110), hp("hp", "", 80, 90, 110);
    t->Draw("beam_tof>>hk", "hasslice&&beam_quality_sce==1&&beam_species==3", "goff"); t->Draw("beam_tof>>hp", "hasslice&&beam_quality_sce==1&&beam_species==0", "goff");
    hp.Scale(hk.GetMaximum() / hp.GetMaximum() * 0.25);
    TCanvas c("cF", "", 700, 500); c.SetLogy(); hk.SetLineWidth(2); hk.SetMinimum(5); hk.Draw("hist"); hp.SetLineColor(kGray + 1); hp.SetLineStyle(2); hp.Draw("hist same");
    TBox bk(95, 5, 97.5, hk.GetMaximum() * 2), bp(98.5, 5, 101.5, hk.GetMaximum() * 2); bk.SetFillColorAlpha(kRed, 0.15); bp.SetFillColorAlpha(kAzure, 0.15); bk.Draw(); bp.Draw();
    hk.Draw("hist same");
    TLegend lg(0.55, 0.7, 0.88, 0.88); lg.SetBorderSize(0); lg.AddEntry(&hk, "Cherenkov: K or p (3 GeV/c)", "l"); lg.AddEntry(&hp, "Cherenkov: e/#mu/#pi (scaled)", "l");
    lg.AddEntry(&bk, "K window", "f"); lg.AddEntry(&bp, "p window (background)", "f"); lg.Draw(); Save(c, dir, "B_kbeam_tof");
  }
  // ---------------- (5) ajuste del haz de K en datos
  {
    TCanvas c("cK", "", 1200, 700); c.Divide(3, 2);
    for(int i = 0; i < 3; i++){ TFile* f = TFile::Open(Form("data/kbeamkn/knfit_%dGeV_b0_c1.root", P[i])); if(!f)continue;
      for(int j = 0; j < 2; j++){ c.cd(1 + i + 3 * j); TH1D* hd = (TH1D*)f->Get(Form("data_kn%d", j)); TH1D* hs = (TH1D*)f->Get(Form("sig_kn%d", j)); TH1D* hb = (TH1D*)f->Get(Form("bkg_kn%d", j));
        hb->SetFillColor(kGray); hb->SetLineColor(kGray + 1); hs->SetFillColor(kRed - 7); hs->SetLineColor(kRed + 1);
        THStack* st = new THStack(Form("st%d%d", i, j), Form("%d GeV/c, %s;p_{range} (MeV/c);candidates / 5 MeV/c", P[i], j ? "kaon reconstructed (k_{n} > 0)" : "no kaon reconstructed (k_{n} = 0)"));
        st->Add(hs); st->Add(hb);   // la señal abajo
        st->SetMaximum(1.3 * std::max(hd->GetMaximum() + sqrt(hd->GetMaximum()), st->GetMaximum())); st->Draw("hist"); hd->SetMarkerStyle(20); hd->SetMarkerSize(0.7); hd->Draw("E same");
        if(i == 0 && j == 0){ TLegend* lg = new TLegend(0.5, 0.65, 0.88, 0.88); lg->SetBorderSize(0); lg->AddEntry(hd, "data, kaon beam", "pe");
          lg->AddEntry(hs, "fitted #mu from K", "f"); lg->AddEntry(hb, "fitted background (proton beam)", "f"); lg->Draw(); } } }
    Save(c, dir, "B_kbeam_knfit");
  }
  // ---------------- (6) fracción sin K: datos frente al mismo ajuste en el MC
  {
    const char* var[3] = {"b0_c1", "b1_c1", "b0_c0"}; const char* vn[3] = {"proton-beam bkg, #mu cuts", "free bkg, #mu cuts", "proton-beam bkg, no #mu cuts"};
    TCanvas c("cN", "", 700, 500); TH1D fr("frN", ";p_{beam} (GeV/c);fraction of #mu from K without reconstructed K", 10, 2, 8); fr.SetMinimum(-0.1); fr.SetMaximum(0.9); fr.Draw();
    TLegend lg(0.12, 0.62, 0.6, 0.88); lg.SetBorderSize(0); std::vector<TGraphErrors*> keep;
    for(int v = 0; v < 3; v++){ TGraphErrors* gd = new TGraphErrors(); TGraphErrors* gm = new TGraphErrors(); keep.push_back(gd); keep.push_back(gm);
      for(int i = 0; i < 3; i++){ const TString f = Form("data/kbeamkn/kn_%dGeV_%s.log", P[i], var[v]);
        std::string ld = Line(f, "DATOS:"), lm = Line(f, "CIERRE"); const double fd = After(ld, "-> f ="), efd = After(ld, "+-", 0);
        // el primer "+-" de la línea es el de S0: se toma el que sigue a "f ="
        const double efd2 = After(ld.substr(ld.find("-> f =")), "+-"), fm = After(lm, "-> f ="), efm = After(lm.substr(lm.find("-> f =")), "+-");
        (void)efd; const double x = P[i] + 0.12 * (v - 1);
        gd->SetPoint(i, x - 0.03, fd); gd->SetPointError(i, 0, efd2); gm->SetPoint(i, x + 0.03, fm); gm->SetPointError(i, 0, efm); }
      gd->SetMarkerStyle(20 + v); gm->SetMarkerStyle(24 + v); gm->SetMarkerColor(kAzure + 2); gm->SetLineColor(kAzure + 2);
      gd->Draw("P"); gm->Draw("P"); lg.AddEntry(gd, Form("data, %s", vn[v]), "pe"); lg.AddEntry(gm, "simulation, same fit", "pe"); }
    lg.Draw(); Save(c, dir, "B_kbeam_kn");
  }
  // ---------------- (7) eficiencia del BDT con el haz de K
  {
    TCanvas c("cE", "", 1200, 420); c.Divide(3, 1); std::vector<TGraphErrors*> keep;
    for(int i = 0; i < 3; i++){ c.cd(i + 1); gPad->SetLeftMargin(0.13);
      TH1D fr(Form("frE%d", i), Form("%d GeV/c;threshold of the nominal BDT;#varepsilon_{BDT} data / simulation (kaon beam)", P[i]), 10, 0.07, 0.43); fr.SetMinimum(0); fr.SetMaximum(2.6); fr.DrawCopy();
      TLine one(0.07, 1, 0.43, 1); one.SetLineStyle(2); one.DrawClone();
      for(int cu = 0; cu < 2; cu++){ TGraphErrors* g = new TGraphErrors(); keep.push_back(g);
        std::ifstream in(Form("data/kbeamkn/eff_%dGeV_b0_c%d.log", P[i], cu)); std::string l;
        while(std::getline(in, l)){ if(l.size() < 5 || l.substr(0, 3) != "  +" && l.substr(0, 3) != "  -")continue;
          std::stringstream ss(l); double d, em, epsm; std::string pm0; ss >> d >> epsm >> pm0 >> em; if(em < 0.005)continue;   // ajuste del MC en el límite (no convergió)
          const size_t k = l.rfind("+-"); const size_t k0 = l.rfind("   ", k - 2);
          std::stringstream s2(l.substr(k0)); double r, e; std::string pm; s2 >> r >> pm >> e; const int n = g->GetN(); g->SetPoint(n, 0.23 + d + 0.006 * (cu ? 1 : -1), r); g->SetPointError(n, 0, e); }
        g->SetMarkerStyle(cu ? 24 : 20); if(cu){ g->SetMarkerColor(kAzure + 2); g->SetLineColor(kAzure + 2); } g->Draw("P");
        if(i == 0){ static TLegend* lg = new TLegend(0.15, 0.72, 0.85, 0.88); lg->SetBorderSize(0); lg->AddEntry(g, cu ? "after the #mu-side cuts" : "no extra cuts", "pe"); if(cu)lg->Draw(); } } }
    Save(c, dir, "B_kbeam_eff");
  }
  return 0;
}
