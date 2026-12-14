// Sesgo de muestra para la escala de la carga de datos de otra muestra de protones (14-dic-2026): calib_runscale.C mide la
// escala de cada run con la mediana de Q del cuerpo (rr 3-30 cm, theta_XZ < 45, etiqueta de Bragg) frente a los protones
// secundarios de los datos de 6 GeV. Con los protones del HAZ de 1 GeV (otra muestra: otro ángulo, otra pureza) esa mediana
// puede diferir sin que la calibración cambie. El MC lo mide: mismo cociente, MC de la otra muestra / MC de 6 GeV (s == 1
// en los dos árboles planos), por |x| de la parada. Lo que sale (ln) es el lnBias de calib_runscale.C para esa muestra.
//   root -l -b -q 'test/phase2/calib_mcbias.C+("calib/flat.root", "calib/flat_1GeV.root")'
#include "TFile.h"
#include "TTree.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace cmb {
  const int NX = 9; const double kX[NX + 1] = {0, 20, 40, 60, 80, 100, 130, 160, 200, 300};
  double Med(std::vector<float> v){ std::nth_element(v.begin(), v.begin() + v.size()/2, v.end()); return v[v.size()/2]; }
  double MedErr(std::vector<float> v){ std::sort(v.begin(), v.end()); const size_t n = v.size(); const double s = 0.5*(v[size_t(0.84*n)] - v[size_t(0.16*n)]); return 1.2533*s/std::sqrt((double)n); }
  void Read(const char* file, int sSel, std::vector<float>* v){
    TFile f(file); TTree* t = (TTree*)f.Get("hits");
    Int_t s, ib, bragg; Float_t rr, q, xs;
    t->SetBranchStatus("*", 0); for(const char* b : {"s", "ib", "bragg", "rr", "q", "xstop"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("s", &s); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg); t->SetBranchAddress("rr", &rr);
    t->SetBranchAddress("q", &q); t->SetBranchAddress("xstop", &xs);
    for(Long64_t i = 0; i < t->GetEntries(); i++){
      t->GetEntry(i);
      if(s != sSel || !bragg || ib > 2 || q <= 0 || rr < 3 || rr >= 30)continue;   // como calib_runscale.C
      for(int k = 0; k < NX; k++)if(std::fabs(xs) >= kX[k] && std::fabs(xs) < kX[k + 1])v[k].push_back(q);
    }
  }
}

void calib_mcbias(const char* flatRef, const char* flatOther, int sSel = 1, int minHits = 200){
  using namespace cmb;
  std::vector<float> R[NX], O[NX];
  Read(flatRef, sSel, R); Read(flatOther, sSel, O);
  double S = 0, Sy = 0;
  printf("  |x| (cm)    hits ref  hits otra   cociente\n");
  for(int k = 0; k < NX; k++){
    if((int)R[k].size() < minHits || (int)O[k].size() < minHits)continue;
    const double r = Med(O[k])/Med(R[k]), e = r*std::hypot(MedErr(O[k])/Med(O[k]), MedErr(R[k])/Med(R[k]));
    printf("  %3.0f-%3.0f   %8zu  %8zu    %.4f +- %.4f\n", kX[k], kX[k + 1], R[k].size(), O[k].size(), r, e);
    const double w = std::pow(r/e, 2); S += w; Sy += w*std::log(r);
  }
  if(S > 0)printf("media ponderada: cociente %.4f, lnBias %+.4f +- %.4f\n", std::exp(Sy/S), Sy/S, 1/std::sqrt(S));
}
