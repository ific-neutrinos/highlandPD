// r_Q por periodo y frente a la deriva (10-dic-2026). Lee las salidas de stopping_protons_angle.C (var = 1, carga) de cada
// periodo (3, 6, 7 GeV) y bin de |x| de la parada, y resume el cociente de la MPV de la Landau datos/MC por intervalo de
// theta_XZ: media sobre las rodajas de rr (pesada con 1/err^2) en dos zonas de carga (MIP-ish < 7 y Bragg >= 7 x 10^4 e/cm),
// y el cociente doble frente a 6 GeV en la misma rodaja (el MC es el mismo: = datos del periodo / datos de 6 GeV).
//
//   cd files/minitrees; root -l -b -q 'test/phase2/rq_periods.C+("figs_stopping_protons")'
#include "TFile.h"
#include "TGraphErrors.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <vector>

namespace rqp {
  struct M { double w = 0, s = 0; void add(double y, double e){ if(e <= 0)return; w += 1/(e*e); s += y/(e*e); }
             double mean() const { return w > 0 ? s/w : -1; } double err() const { return w > 0 ? 1/std::sqrt(w) : -1; } };
  TGraphErrors* Get(const char* file, int ib){
    TFile f(file); if(f.IsZombie())return nullptr;
    TGraphErrors* g = (TGraphErrors*)f.Get(Form("rmpv_thetaXZ_%d", ib));
    return g ? (TGraphErrors*)g->Clone() : nullptr;
  }
}

void rq_periods(const char* dir = "figs_stopping_protons"){
  using namespace rqp;
  const char* tn[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"};
  const double qsplit = 16.0;   // 10^4 e/cm: ~8 MeV/cm (las rodajas de protones van de ~11 a ~25)
  std::vector<TString> xb = {"", "_x0_50", "_x50_150", "_x150_360"};
  std::vector<TString> xn = {"todo", "|x| 0-50", "|x| 50-150", "|x| 150-360"};
  for(size_t k = 0; k < xb.size(); k++){
    printf("\n===== %s =====\n", xn[k].Data());
    printf("  theta_XZ | r_Q datos/MC (Q < %.0f | Q >= %.0f)                          | doble frente a 6 GeV (Q < | Q >=)\n", qsplit, qsplit);
    printf("           | %-24s %-24s %-24s | %-17s %-17s\n", "3 GeV", "6 GeV", "7 GeV", "3/6", "7/6");
    for(int ib = 0; ib < 5; ib++){
      TString f6 = k == 0 ? Form("%s/all_q_b6_2c.root", dir) : Form("%s/per6_q_b6_2c%s.root", dir, xb[k].Data());
      TGraphErrors* g[3] = {Get(Form("%s/per3_q_b6_2c%s.root", dir, xb[k].Data()), ib), Get(f6, ib),
                            Get(Form("%s/per7_q_b6_2c%s.root", dir, xb[k].Data()), ib)};
      M m[3][2], d[2][2];
      for(int p = 0; p < 3; p++)if(g[p])for(int i = 0; i < g[p]->GetN(); i++)
        m[p][g[p]->GetX()[i] >= qsplit].add(g[p]->GetY()[i], g[p]->GetEY()[i]);
      // cociente doble rodaja a rodaja: emparejar por x (MPV del MC, igual en las dos salidas si el corte en x es el mismo)
      for(int p = 0; p < 2; p++){ TGraphErrors* a = g[p == 0 ? 0 : 2]; if(!a || !g[1])continue;
        for(int i = 0; i < a->GetN(); i++)for(int j = 0; j < g[1]->GetN(); j++){
          if(std::fabs(a->GetX()[i] - g[1]->GetX()[j]) > 0.02*g[1]->GetX()[j])continue;
          const double r = a->GetY()[i]/g[1]->GetY()[j];
          const double e = r*std::sqrt(std::pow(a->GetEY()[i]/a->GetY()[i], 2) + std::pow(g[1]->GetEY()[j]/g[1]->GetY()[j], 2));
          d[p][a->GetX()[i] >= qsplit].add(r, e); break; } }
      printf("  %-8s |", tn[ib]);
      for(int p = 0; p < 3; p++)printf(" %.3f+-%.3f %.3f+-%.3f ", m[p][0].mean(), m[p][0].err(), m[p][1].mean(), m[p][1].err());
      printf("| %.3f %.3f  %.3f %.3f\n", d[0][0].mean(), d[0][1].mean(), d[1][0].mean(), d[1][1].mean());
    }
  }
}
