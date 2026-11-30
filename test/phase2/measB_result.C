// Figura del resultado de la medida B (27-nov-2026): K+ que paran en el volumen activo por partícula del haz que entra
// en el TPC, en función del momento del haz, para pi+ y K+: medida (pseudo-datos o datos) con su error y predicción del
// MC nominal; más adelante, las predicciones de otros modelos (pesos) y los momentos de 3 y 7 GeV/c. Lee el fichero de
// resultados de measB_mock.C (una línea por momento y especie: p especie medida error verdad_PD MC [nModelos pred_0 ...]).
// Con pesos de modelos (d01d, 30-nov) cada línea trae además la predicción de cada modelo de producción (orden de
// KaonProductionModels: BERT, FTFP_BERT = nominal, FTFP, INCL de 10.6 y los mismos de 11.2): se dibujan como trazos.
//
//   root -l -b -q 'test/phase2/measB_result.C+("measB_results.txt", "figs/measB_result")'
// models (30-nov): índices de los modelos que se dibujan, separados por comas (p. ej. "0,5"); vacío: todos.
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <fstream>
#include <sstream>
#include "TStyle.h"
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

int measB_result(const char* resFile, const char* out, const char* models = ""){
  gStyle->SetOptStat(0);
  struct P { double p, m, e, t, mc; std::vector<double> mod; };
  std::map<std::string, std::vector<P>> d;
  std::ifstream f(resFile); if(!f){ printf("No se puede abrir %s\n", resFile); return 1; }
  std::string line;
  while(std::getline(f, line)){
    std::istringstream is(line); P x; std::string sp; int nm = 0;
    if(!(is >> x.p >> sp >> x.m >> x.e >> x.t >> x.mc))continue;
    if(is >> nm)for(int i = 0; i < nm; i++){ double w; if(is >> w)x.mod.push_back(w); }
    d[sp].push_back(x);
  }
  const char* mName[8] = {"Bertini 10.6", "FTFP_BERT 10.6 (nominal)", "FTF 10.6", "INCL 10.6", "Bertini 11.2", "FTFP_BERT 11.2", "FTF 11.2", "INCL 11.2"};
  const int mCol[8] = {kGreen + 2, kBlue, kMagenta + 1, kOrange + 7, kGreen + 2, kBlue, kMagenta + 1, kOrange + 7};
  const int mSty[8] = {1, 1, 1, 1, 2, 2, 2, 2};
  TCanvas cv("cv", "", 1100, 480); cv.Divide(2, 1);
  const char* spn[2] = {"pi+", "K+"}; const char* lab[2] = {"#pi^{+} beam", "K^{+} beam"};
  for(int i = 0; i < 2; i++){
    cv.cd(i + 1); gPad->SetLeftMargin(0.15); gPad->SetGridy();
    const auto& v = d[spn[i]];
    double ymax = 0; for(auto& q : v){ ymax = std::max(ymax, std::max(q.m + q.e, q.mc)); for(double w : q.mod)ymax = std::max(ymax, w); }
    TH1F* fr = gPad->DrawFrame(0.5, 0, 8, 1.5*ymax > 0 ? 1.5*ymax : 1);
    fr->SetTitle(Form("%s;Beam momentum (GeV/c);Stopped K^{+} per beam particle entering the TPC", lab[i]));
    TGraphErrors* gm = new TGraphErrors(), *gt = new TGraphErrors(), *gmc = new TGraphErrors();
    for(auto& q : v){ int n = gm->GetN(); gm->SetPoint(n, q.p, q.m); gm->SetPointError(n, 0, q.e); gt->SetPoint(n, q.p + 0.12, q.t); gmc->SetPoint(n, q.p - 0.12, q.mc); }
    gm->SetMarkerStyle(20); gm->Draw("P"); gt->SetMarkerStyle(24); gt->SetMarkerColor(kRed); gt->Draw("P");
    gmc->SetMarkerStyle(21); gmc->SetMarkerColor(kBlue); gmc->Draw("P");
    TLegend* lg = new TLegend(0.18, 0.72, 0.75, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(gm, "measurement (pseudo-data, stat.)", "lep"); lg->AddEntry(gt, "truth of the pseudo-data", "p"); lg->AddEntry(gmc, "simulation (QGSP_BERT, nominal)", "p");
    // modelos: trazo horizontal en cada momento (el nominal, FTFP_BERT 10.6, ya es el punto azul: no se repite)
    bool any = false; for(auto& q : v)if(!q.mod.empty())any = true;
    if(any){ lg->SetY1(0.58); lg->SetX2(0.88); lg->SetTextSize(0.03);
      std::vector<bool> draw(8, models[0] == 0);
      if(models[0]){ TString ms(models); TObjArray* tk = ms.Tokenize(","); for(int k = 0; k < tk->GetEntries(); k++){ const int m = ((TObjString*)tk->At(k))->GetString().Atoi(); if(m >= 0 && m < 8)draw[m] = true; } }
      for(int m = 0; m < 8; m++){ if(m == 1 || !draw[m])continue; TLine* l0 = nullptr;
        for(auto& q : v){ if((int)q.mod.size() <= m)continue;
          TLine* l = new TLine(q.p - 0.3, q.mod[m], q.p + 0.3, q.mod[m]); l->SetLineColor(mCol[m]); l->SetLineStyle(mSty[m]); l->SetLineWidth(2); l->Draw(); if(!l0)l0 = l; }
        if(l0)lg->AddEntry(l0, mName[m], "l"); } }
    lg->Draw();
  }
  cv.SaveAs(Form("%s.pdf", out)); cv.SaveAs(Form("%s.png", out));
  return 0;
}
