// plot_measB_Y.C (15-dic-2026): resultado de B desblindada. Lee los logs de measB_data.C (blind = 0) de 3, 6 y 7 GeV y dibuja
// (1) Y_reco = N_K / N_haz frente al momento del haz: datos (error estadístico), MC nominal (QGSP_BERT 10.6, banda = estadística
// del MC) y los modelos decididos por pesos (Bertini 10.6, FTFP_BERT 11.2); (2) los mismos divididos por el MC nominal;
// (3) cocientes dobles respecto a 3 GeV (punto de control): (datos/MC)_p / (datos/MC)_3, con los modelos igual.
// Errores: solo estadísticos (datos, y MC en la banda); en el cociente doble se suman en cuadratura los de los dos periodos.
//   cd files/minitrees; root -l -b -q '.../plot_measB_Y.C+("data/measB_data_%sGeV_d01l_unblind.log","../../plots/measB_unblind/Y")'
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TGraph.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TColor.h"
#include <fstream>
#include <string>
#include <cstdio>
#include <cstring>
#include <cmath>

namespace pmy {
struct R { double p, yd, ed, ym, em, bert, ftfp112; };
bool Read(const char* fn, double p, R& r){
  std::ifstream f(fn); if(!f){ printf("no está %s\n", fn); return false; }
  std::string l; bool inPi = false, got[3] = {false, false, false}; r.p = p;
  while(std::getline(f, l)){
    if(l.find("== haz pi") != std::string::npos)inPi = true; else if(l.find("== haz K") != std::string::npos)inPi = false;
    if(!inPi)continue;
    const char* s = l.c_str(); const char* q;
    if((q = strstr(s, "MC nominal: Y_reco =")))got[0] = sscanf(q, "MC nominal: Y_reco = %lf +- %lf", &r.ym, &r.em) == 2;
    if((q = strstr(s, "datos: N_K")) && (q = strstr(q, "Y_reco =")))got[1] = sscanf(q, "Y_reco = %lf +- %lf", &r.yd, &r.ed) == 2;
    if(strstr(s, "modelos (Y_reco")){
      const char* a = strstr(s, "BERT 10.6 "); const char* b = strstr(s, "FTFP_BERT 11.2 ");
      got[2] = a && b && sscanf(a, "BERT 10.6 %lf", &r.bert) == 1 && sscanf(b, "FTFP_BERT 11.2 %lf", &r.ftfp112) == 1; }
  }
  if(!(got[0] && got[1] && got[2])){ printf("faltan líneas en %s\n", fn); return false; }
  return true;
}
}

int plot_measB_Y(const char* pattern, const char* out){
  using namespace pmy;
  gStyle->SetOptStat(0); gStyle->SetEndErrorSize(4);
  const double P[3] = {3, 6, 7}; R r[3];
  for(int i = 0; i < 3; i++)if(!Read(Form(pattern, Form("%g", P[i])), P[i], r[i]))return 1;
  const int cNom = TColor::GetColor("#257de0"), cBert = TColor::GetColor("#f47230"), cFtf = TColor::GetColor("#00b894");
  for(int i = 0; i < 3; i++)printf("%g GeV: datos %.5f +- %.5f, MC %.5f +- %.5f, BERT 10.6 %.5f, FTFP_BERT 11.2 %.5f\n",
                                   P[i], r[i].yd, r[i].ed, r[i].ym, r[i].em, r[i].bert, r[i].ftfp112);
  // (a) Y_reco y (b) cociente al nominal, en un lienzo con dos paneles
  TCanvas cv("cv", "", 800, 850);
  TPad p1("p1", "", 0, 0.38, 1, 1); p1.SetBottomMargin(0.02); p1.SetLeftMargin(0.15); p1.SetRightMargin(0.04); p1.Draw();
  TPad p2("p2", "", 0, 0, 1, 0.38); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.25); p2.SetLeftMargin(0.15); p2.SetRightMargin(0.04); p2.Draw();
  TGraphErrors gD(3), gM(3), gDr(3), gMr(3); TGraph gB(3), gF(3), gBr(3), gFr(3);
  for(int i = 0; i < 3; i++){
    gD.SetPoint(i, P[i], 1e3*r[i].yd); gD.SetPointError(i, 0, 1e3*r[i].ed);
    gM.SetPoint(i, P[i], 1e3*r[i].ym); gM.SetPointError(i, 0.15, 1e3*r[i].em);
    gB.SetPoint(i, P[i], 1e3*r[i].bert); gF.SetPoint(i, P[i], 1e3*r[i].ftfp112);
    gDr.SetPoint(i, P[i], r[i].yd/r[i].ym); gDr.SetPointError(i, 0, r[i].ed/r[i].ym);
    gMr.SetPoint(i, P[i], 1); gMr.SetPointError(i, 0.15, r[i].em/r[i].ym);
    gBr.SetPoint(i, P[i], r[i].bert/r[i].ym); gFr.SetPoint(i, P[i], r[i].ftfp112/r[i].ym);
  }
  auto styleM = [](TGraph& g, int c, int m){ g.SetLineColor(c); g.SetMarkerColor(c); g.SetLineWidth(2); g.SetMarkerStyle(m); g.SetMarkerSize(1.3); };
  for(TGraphErrors* g : {&gM, &gMr}){ g->SetFillColorAlpha(cNom, 0.30); g->SetLineColor(cNom); g->SetLineWidth(2); }
  styleM(gB, cBert, 22); styleM(gF, cFtf, 23); styleM(gBr, cBert, 22); styleM(gFr, cFtf, 23);
  for(TGraphErrors* g : {&gD, &gDr}){ g->SetMarkerStyle(20); g->SetMarkerSize(1.4); g->SetLineWidth(2); }
  p1.cd(); p1.SetTicks(1, 1);
  double ymax = 0; for(int i = 0; i < 3; i++)ymax = std::max({ymax, r[i].yd + r[i].ed, r[i].bert, r[i].ftfp112}); ymax *= 1e3*1.35;
  TH1F* f1 = p1.DrawFrame(2, 0, 8, ymax);
  f1->GetYaxis()->SetTitle("Y_{reco} = N_{K} / N_{beam}  (#times10^{-3})"); f1->GetXaxis()->SetLabelSize(0);
  f1->GetYaxis()->SetTitleSize(0.055); f1->GetYaxis()->SetLabelSize(0.050); f1->GetYaxis()->SetTitleOffset(1.15);
  gM.Draw("2 same"); gM.Draw("LX same"); gB.Draw("LP same"); gF.Draw("LP same"); gD.Draw("P same");
  TLegend lg(0.18, 0.05, 0.62, 0.33); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.045);
  lg.AddEntry(&gD, "data (stat.)", "pe"); lg.AddEntry(&gM, "QGSP_BERT 10.6 (nominal, MC stat.)", "lf");
  lg.AddEntry(&gB, "Bertini 10.6", "lp"); lg.AddEntry(&gF, "FTFP_BERT 11.2", "lp"); lg.Draw();
  TLatex tx; tx.SetNDC(); tx.SetTextSize(0.050); tx.DrawLatex(0.18, 0.88, "ProtoDUNE-SP");
  tx.SetTextSize(0.042); tx.DrawLatex(0.18, 0.82, "#pi^{+} beam, K^{+}#rightarrow#mu^{+}#nu at rest");
  p2.cd(); p2.SetTicks(1, 1); p2.SetGridy();
  TH1F* f2 = p2.DrawFrame(2, 0.55, 8, 1.45);
  f2->GetYaxis()->SetTitle("ratio to nominal"); f2->GetXaxis()->SetTitle("beam momentum (GeV/c)");
  for(auto a : {f2->GetXaxis(), f2->GetYaxis()}){ a->SetTitleSize(0.085); a->SetLabelSize(0.080); }
  f2->GetYaxis()->SetTitleOffset(0.75); f2->GetXaxis()->SetTitleOffset(1.1); f2->GetYaxis()->SetNdivisions(505);
  gMr.Draw("2 same"); gMr.Draw("LX same"); gBr.Draw("LP same"); gFr.Draw("LP same"); gDr.Draw("P same");
  cv.SaveAs(Form("%s.png", out)); cv.SaveAs(Form("%s.pdf", out));
  // (c) cocientes dobles respecto a 3 GeV
  TCanvas c2("c2", "", 800, 600); c2.SetLeftMargin(0.14); c2.SetRightMargin(0.04); c2.SetTicks(1, 1); c2.SetGridy();
  const double R3 = r[0].yd/r[0].ym, eR3 = r[0].ed/r[0].ym;
  TGraphErrors gDD(2); TGraph gBD(3), gFD(3), gND(3);
  for(int i = 1; i < 3; i++){ const double Ri = r[i].yd/r[i].ym, eRi = r[i].ed/r[i].ym, dd = Ri/R3;
    gDD.SetPoint(i - 1, P[i], dd); gDD.SetPointError(i - 1, 0, dd*std::sqrt(std::pow(eRi/Ri, 2) + std::pow(eR3/R3, 2)));
    printf("cociente doble %g/3: %.3f +- %.3f; BERT 10.6 %.3f, FTFP_BERT 11.2 %.3f\n", P[i], dd, gDD.GetErrorY(i - 1),
           (r[i].bert/r[i].ym)/(r[0].bert/r[0].ym), (r[i].ftfp112/r[i].ym)/(r[0].ftfp112/r[0].ym)); }
  for(int i = 0; i < 3; i++){ gND.SetPoint(i, P[i], 1);
    gBD.SetPoint(i, P[i], (r[i].bert/r[i].ym)/(r[0].bert/r[0].ym)); gFD.SetPoint(i, P[i], (r[i].ftfp112/r[i].ym)/(r[0].ftfp112/r[0].ym)); }
  styleM(gBD, cBert, 22); styleM(gFD, cFtf, 23); gND.SetLineColor(cNom); gND.SetLineWidth(2);
  gDD.SetMarkerStyle(20); gDD.SetMarkerSize(1.4); gDD.SetLineWidth(2);
  TH1F* f3 = c2.DrawFrame(2, 0.5, 8, 1.5);
  f3->GetYaxis()->SetTitle("(Y / Y_{nominal})_{p} / (Y / Y_{nominal})_{3 GeV}"); f3->GetXaxis()->SetTitle("beam momentum (GeV/c)");
  f3->GetYaxis()->SetTitleSize(0.048); f3->GetXaxis()->SetTitleSize(0.048); f3->GetYaxis()->SetTitleOffset(1.3);
  gND.Draw("L same"); gBD.Draw("LP same"); gFD.Draw("LP same"); gDD.Draw("P same");
  TLegend l3(0.17, 0.14, 0.60, 0.36); l3.SetBorderSize(0); l3.SetFillStyle(0); l3.SetTextSize(0.040);
  l3.AddEntry(&gDD, "data (stat.)", "pe"); l3.AddEntry(&gND, "QGSP_BERT 10.6 (nominal)", "l");
  l3.AddEntry(&gBD, "Bertini 10.6", "lp"); l3.AddEntry(&gFD, "FTFP_BERT 11.2", "lp"); l3.Draw();
  TLatex t3; t3.SetNDC(); t3.SetTextSize(0.042); t3.DrawLatex(0.17, 0.85, "ProtoDUNE-SP, #pi^{+} beam: double ratio to 3 GeV/c");
  c2.SaveAs(Form("%s_double.png", out)); c2.SaveAs(Form("%s_double.pdf", out));
  return 0;
}
