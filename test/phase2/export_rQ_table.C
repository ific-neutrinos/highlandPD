// 10-dic-2026: exporta la corrección del MC en carga (dEdxMCCorrection) a src/pdCorrections/data/dEdxMC_charge.dat:
// r_Q(Q, theta_XZ) = MPV datos/MC de la Landau de los protones secundarios que paran (rmpv_thetaXZ_<ib> de
// stopping_protons_angle.C, var 2: dQdx/C_cal de cada muestra), el ancla de la MIP y los smearings por traza y por hit.
// Ancla PROVISIONAL (hasta medirla en carga con cósmicos con T0): la de dataMC_bdtcontrol.C con mipAnchor = 1,00, es decir el
// Q de datos que da con la cadena de datos (E fijo 0,525 kV/cm) el mismo dE/dx que el MC a la MPV de la MIP de cada intervalo.
//   root -l -b -q 'test/phase2/export_rQ_table.C("figs_stopping_protons/all_q_b6_2c.root", "dEdxMC_charge.dat")'
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include <cmath>
#include <cstdio>

void export_rQ_table(const char* in, const char* out, double mipAnchor = 1.00){
  const double kRho = 1.38877, kW = 23.6e-6, kE = 0.525;
  auto fMC = [&](double q){ const double b = 0.212/(kRho*kE); return (std::exp(b*kW*q*1e4) - 0.93)/b; };
  auto fMCinv = [&](double de){ const double b = 0.212/(kRho*kE); const double a = 0.93 + b*de; return a > 0 ? std::log(a)/(b*kW)/1e4 : 0; };
  auto fData = [&](double q){ const double d0 = fMC(q), u = 0.93 + 0.212*d0/(kRho*kE); if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195; };
  const double muX[5] = {2.743, 2.750, 2.609, 2.338, 1.969};   // MPV del dE/dx de la MIP en el MC por intervalo (cósmicos)
  const double trkW[5] = {0.047, 0.043, 0.036, 0.028, 0.028}, aQ[5] = {0.0317, 0.0349, 0.0381, 0.0468, 0.0468};
  TFile f(in);
  FILE* o = fopen(out, "w");
  fprintf(o, "# Corrección del MC en carga (dEdxMCCorrection), plano de colección. Generado por test/phase2/export_rQ_table.C\n");
  fprintf(o, "# desde %s (protones secundarios que paran, 6 GeV, datos d01i / MC v100-v105)\n", in);
  fprintf(o, "# Q = dQdx/C_cal en 10^4 e/cm (C_cal: 1.0156e-3 MC, 1.038e-3 datos). Por hit: Q' = r_Q(Q)*Q*f_traza + N(0, a*min(Q',QMAX)),\n");
  fprintf(o, "# f_traza = 1 + N(0, sigma_traza), uno por partícula. r_Q interpolado en Q y constante fuera del intervalo medido.\n");
  fprintf(o, "ANGLES 0 15 30 45 60 90\n");
  fprintf(o, "TRKSMEAR"); for(double v : trkW)fprintf(o, " %.4f", v); fprintf(o, "   # width_figs.C, covarianza de las dos mitades\n");
  fprintf(o, "HITSMEAR"); for(double v : aQ)fprintf(o, " %.4f", v); fprintf(o, "   # stopping_protons_all_q_ss.log (60-90 = 45-60)\n");
  fprintf(o, "HITQMAX 16\n");
  fprintf(o, "# ancla de la MIP: ib Q_MC r_Q (PROVISIONAL: dE/dx datos/MC = %.3f convertido a carga con E fijo)\n", mipAnchor);
  for(int ib = 0; ib < 5; ib++){
    const double qm = fMCinv(muX[ib]);
    double qd = qm; for(int it = 0; it < 60; it++){ const double d = fData(qd) - mipAnchor*muX[ib]; qd -= d/((fData(qd*1.001) - fData(qd))/(qd*0.001)); }
    fprintf(o, "MIP %d %.4f %.5f\n", ib, qm, qd/qm);
  }
  fprintf(o, "# r_Q: ib Q_MC r_Q error\n");
  for(int ib = 0; ib < 5; ib++){
    TGraphErrors* g = (TGraphErrors*)f.Get(Form("rmpv_thetaXZ_%d", ib));
    if(!g){ printf("falta rmpv_thetaXZ_%d\n", ib); continue; }
    g->Sort();
    for(int i = 0; i < g->GetN(); i++)fprintf(o, "RQ %d %.4f %.5f %.5f\n", ib, g->GetX()[i], g->GetY()[i], g->GetEY() ? g->GetEY()[i] : 0.);
  }
  fclose(o);
  printf("escrito %s\n", out);
}
