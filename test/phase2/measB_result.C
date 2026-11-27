// Figura del resultado de la medida B (27-nov-2026): K+ que paran en el volumen activo por partícula del haz que entra
// en el TPC, en función del momento del haz, para pi+ y K+: medida (pseudo-datos o datos) con su error y predicción del
// MC nominal; más adelante, las predicciones de otros modelos (pesos) y los momentos de 3 y 7 GeV/c. Lee el fichero de
// resultados de measB_mock.C (una línea por momento y especie: p especie medida error verdad_PD MC).
//
//   root -l -b -q 'test/phase2/measB_result.C+("measB_results.txt", "figs/measB_result")'
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TStyle.h"
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

int measB_result(const char* resFile, const char* out){
  gStyle->SetOptStat(0);
  struct P { double p, m, e, t, mc; };
  std::map<std::string, std::vector<P>> d;
  FILE* f = fopen(resFile, "r"); if(!f){ printf("No se puede abrir %s\n", resFile); return 1; }
  char sp[16]; P x;
  while(fscanf(f, "%lf %15s %lf %lf %lf %lf", &x.p, sp, &x.m, &x.e, &x.t, &x.mc) == 6)d[sp].push_back(x);
  fclose(f);
  TCanvas cv("cv", "", 1100, 480); cv.Divide(2, 1);
  const char* spn[2] = {"pi+", "K+"}; const char* lab[2] = {"#pi^{+} beam", "K^{+} beam"};
  for(int i = 0; i < 2; i++){
    cv.cd(i + 1); gPad->SetLeftMargin(0.15); gPad->SetGridy();
    const auto& v = d[spn[i]];
    double ymax = 0; for(auto& q : v)ymax = std::max(ymax, std::max(q.m + q.e, q.mc));
    TH1F* fr = gPad->DrawFrame(0.5, 0, 8, 1.5*ymax > 0 ? 1.5*ymax : 1);
    fr->SetTitle(Form("%s;Beam momentum (GeV/c);Stopped K^{+} per beam particle entering the TPC", lab[i]));
    TGraphErrors* gm = new TGraphErrors(), *gt = new TGraphErrors(), *gmc = new TGraphErrors();
    for(auto& q : v){ int n = gm->GetN(); gm->SetPoint(n, q.p, q.m); gm->SetPointError(n, 0, q.e); gt->SetPoint(n, q.p + 0.12, q.t); gmc->SetPoint(n, q.p - 0.12, q.mc); }
    gm->SetMarkerStyle(20); gm->Draw("P"); gt->SetMarkerStyle(24); gt->SetMarkerColor(kRed); gt->Draw("P");
    gmc->SetMarkerStyle(21); gmc->SetMarkerColor(kBlue); gmc->Draw("P");
    TLegend* lg = new TLegend(0.18, 0.72, 0.75, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(gm, "measurement (pseudo-data, stat.)", "lep"); lg->AddEntry(gt, "truth of the pseudo-data", "p"); lg->AddEntry(gmc, "simulation (FTFP_BERT, nominal)", "p");
    lg->Draw();
  }
  cv.SaveAs(Form("%s.pdf", out)); cv.SaveAs(Form("%s.png", out));
  return 0;
}
