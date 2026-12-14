// Escala de la carga de los datos por run y deriva (14-dic-2026). La calibración de los datos de 7 GeV deriva run a run y con
// la distancia de deriva (tipo vida media mal corregida: hasta +12 % junto al cátodo en unos runs, plana en otros); 3 y 6 GeV
// son estables al 0,5 %. Referencia: los datos de 6 GeV juntos (con los que se ajustó la corrección del MC, calib_fit.C).
// Por run y por intervalo de |x| de la parada: cociente de la mediana de Q del cuerpo (rr 3-30 cm, theta_XZ < 45, trazas con
// etiqueta de Bragg) frente a la referencia en el mismo |x|; ajuste por mínimos cuadrados de ln(cociente) = a + b D, con
// D = (kXAnode - |x|)/kXAnode (0 en el ánodo, 1 en el cátodo), pesos de la estadística de la mediana. Sale una tabla
// RUN run a b Dmin que usa RecombinationDataCorrection (Q -> Q/exp(a + b max(D, Dmin))): fuera del intervalo de
// deriva medido (protones solo a |x| < ~200 cm), la escala se congela en la del extremo medido, sin extrapolar hacia el ánodo.
//   root -l -b -q 'test/phase2/calib_runscale.C+("calib/flat.root,calib/flat_3GeV.root,calib/flat_7GeV.root", "dataChargeScale.dat")'
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace crs {
  const double kXAnode = 358.;
  const int NX = 9; const double kX[NX + 1] = {0, 20, 40, 60, 80, 100, 130, 160, 200, 300};
  double Med(std::vector<float>& v){ std::nth_element(v.begin(), v.begin() + v.size()/2, v.end()); return v[v.size()/2]; }
  // error de la mediana ~ 1.2533 sigma/sqrt(n), sigma robusta de la mitad del intervalo 16-84 %
  double MedErr(std::vector<float> v){ std::sort(v.begin(), v.end()); const size_t n = v.size(); const double s = 0.5*(v[size_t(0.84*n)] - v[size_t(0.16*n)]); return 1.2533*s/std::sqrt((double)n); }
}

// lnBias (14-dic): por fichero, separados por comas, el sesgo de muestra en ln (calib_mcbias.C) que se resta del cociente de
// sus runs: 0 para los protones secundarios (3, 6, 7 GeV); el de los protones del haz para flat_1GeV.root
void calib_runscale(const char* flats, const char* outTable, int minHitsBin = 400, const char* lnBias = ""){
  using namespace crs;
  std::map<int, std::vector<float>> D[NX];   // por run
  std::vector<float> Ref[NX];                // datos de 6 GeV (primer fichero)
  TObjArray* fl = TString(flats).Tokenize(",");
  std::vector<double> bias(fl->GetEntries(), 0.);
  { TObjArray* bl = TString(lnBias).Tokenize(","); for(int i = 0; i < bl->GetEntries() && i < (int)bias.size(); i++)bias[i] = TString(((TObjString*)bl->At(i))->GetString()).Atof(); }
  std::map<int, double> runBias;   // ln, por run
  for(int fi = 0; fi < fl->GetEntries(); fi++){
    TFile f(((TObjString*)fl->At(fi))->GetString()); TTree* t = (TTree*)f.Get("hits");
    Int_t s, ib, bragg, run; Float_t rr, q, xs;
    t->SetBranchStatus("*", 0); for(const char* b : {"s", "ib", "bragg", "rr", "q", "xstop", "run"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("s", &s); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg); t->SetBranchAddress("rr", &rr);
    t->SetBranchAddress("q", &q); t->SetBranchAddress("xstop", &xs); t->SetBranchAddress("run", &run);
    for(Long64_t i = 0; i < t->GetEntries(); i++){
      t->GetEntry(i);
      if(s != 0 || !bragg || ib > 2 || q <= 0 || rr < 3 || rr >= 30)continue;
      int k = -1; for(int j = 0; j < NX; j++)if(std::fabs(xs) >= kX[j] && std::fabs(xs) < kX[j + 1])k = j; if(k < 0)continue;
      D[k][run].push_back(q); if(fi == 0)Ref[k].push_back(q); runBias[run] = bias[fi];
    }
  }
  double ref[NX], refE[NX];
  for(int k = 0; k < NX; k++){ refE[k] = MedErr(Ref[k])/Med(Ref[k]); ref[k] = Med(Ref[k]); }
  std::map<int, int> runs; for(int k = 0; k < NX; k++)for(auto& kv : D[k])runs[kv.first] += kv.second.size();
  FILE* out = fopen(outTable, "w");
  fprintf(out, "# Escala de la carga de los datos (plano de colección) por run, relativa a los datos de 6 GeV juntos (calib_runscale.C,\n");
  fprintf(out, "# 14-dic-2026; protones secundarios que paran, cuerpo rr 3-30 cm, theta_XZ < 45). s = exp(a + b max(D, Dmin)), D = (XANODE - |x|)/XANODE.\n");
  fprintf(out, "# RecombinationDataCorrection divide la carga por s y rehace el dE/dx. Runs fuera de la tabla: s = 1.\nXANODE %.1f\n", kXAnode);
  printf("  run     hits     a        b      chi2/ndf   s(Dmin) s(cátodo) | cocientes por |x| (datos/ref)\n");
  for(auto& r : runs){
    // ajuste lineal de ln(cociente) en D
    double S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0; std::vector<double> xx, yy, ww; double dmin = 1;
    for(int k = 0; k < NX; k++){
      auto it = D[k].find(r.first); if(it == D[k].end() || (int)it->second.size() < minHitsBin)continue;
      const double m = Med(it->second), e = std::hypot(MedErr(it->second)/m, refE[k]);
      const double y = std::log(m/ref[k]) - runBias[r.first], xc = 0.5*(kX[k] + kX[k + 1]), d = (kXAnode - xc)/kXAnode, w = 1/(e*e);
      dmin = std::min(dmin, d); S += w; Sx += w*d; Sy += w*y; Sxx += w*d*d; Sxy += w*d*y; xx.push_back(d); yy.push_back(y); ww.push_back(w);
    }
    if(xx.size() < 1)continue;
    double a, b;
    if(xx.size() < 3){ a = Sy/S; b = 0; }   // pocos intervalos: solo escala
    else { const double det = S*Sxx - Sx*Sx; a = (Sxx*Sy - Sx*Sxy)/det; b = (S*Sxy - Sx*Sy)/det; }
    double chi2 = 0; for(size_t i = 0; i < xx.size(); i++)chi2 += ww[i]*std::pow(yy[i] - a - b*xx[i], 2);
    const int ndf = std::max(1, (int)xx.size() - (xx.size() < 3 ? 1 : 2));
    printf("  %5d %7d  %+.4f  %+.4f  %6.2f     %.3f    %.3f   |", r.first, r.second, a, b, chi2/ndf, std::exp(a + b*dmin), std::exp(a + b));
    for(size_t i = 0; i < xx.size(); i++)printf(" %.3f", std::exp(yy[i])); printf("\n");
    fprintf(out, "RUN %d %.5f %.5f %.4f   # %d hits, chi2/ndf %.2f\n", r.first, a, b, dmin, r.second, chi2/ndf);
  }
  fclose(out);
  printf("tabla: %s\n", outTable);
}
