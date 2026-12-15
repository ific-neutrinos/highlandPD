// measC_elastic_count.C (15-dic-2026): cuántas elásticas hadrónicas de K+ (hadElastic de Geant4) hay en las parejas K -> mu de
// la medida C, desde el árbol "pairs" de measC_count.C (dumpFile). Parejas en la ventana de p [pMin, pMax] y chi2_K < chi2Cut.
// En el MC, de las parejas correctas: K con alguna elástica > 5/10/20/30 grados (heangmax, la mayor elástica de la cadena) y con
// algún quasi-elástico > 20 grados (nqe20); y de las uniones reconstruidas > 20 grados (join), qué hay en la verdad.
// Esperado en datos = parejas de datos x fracción del MC (sobre todas las parejas del MC con los mismos cortes).
//   root -l -b -q 'measC_elastic_count.C("data/measC_pairs_%dGeV_d01l.root")'
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include <cstdio>

int measC_elastic_count(const char* pattern = "data/measC_pairs_%dGeV_d01l.root", double pMin = 205, double pMax = 240, double chi2Cut = 10){
  const int E[3] = {3, 6, 7};
  double sumD[8] = {0};
  printf("Parejas en p [%g, %g], chi2_K < %g. Columnas: MC (fracción de todas las parejas del MC) -> esperado en datos\n", pMin, pMax, chi2Cut);
  for(int i = 0; i < 3; i++){
    TFile* f = TFile::Open(Form(pattern, E[i])); if(!f)return 1; TTree* t = (TTree*)f->Get("pairs"); if(!t)return 1;
    const TString base = Form("prange >= %g && prange <= %g && chi2k < %g", pMin, pMax, chi2Cut);
    auto N = [&](const char* c){ return (double)t->GetEntries(Form("%s && %s", base.Data(), c)); };
    const double m = N("side == 0"), d = N("side == 1");
    const char* cut[8] = {"ok == 1", "ok == 1 && heangmax > 5", "ok == 1 && heangmax > 10", "ok == 1 && heangmax > 20",
                          "ok == 1 && heangmax > 30", "ok == 1 && nqe20 > 0", "ok == 1 && join == 1 && heangmax > 20",
                          "ok == 1 && join == 1 && nqe20 > 0"};
    const char* lab[8] = {"parejas correctas", "  K con elástica > 5 grados", "  K con elástica > 10 grados", "  K con elástica > 20 grados",
                          "  K con elástica > 30 grados", "  K con quasi-elástico > 20 grados", "  unión reco > 20 y elástica > 20 (verdad)",
                          "  unión reco > 20 y quasi-elástico > 20 (verdad)"};
    printf("== %d GeV: parejas MC %.0f, datos %.0f; uniones reco > 20 grados: MC %.0f (correctas %.0f), datos %.0f\n", E[i], m, d,
           N("side == 0 && join == 1"), N("side == 0 && join == 1 && ok == 1"), N("side == 1 && join == 1"));
    for(int k = 0; k < 8; k++){
      const double n = N(Form("side == 0 && %s", cut[k]));
      printf("   %-48s MC %5.0f (%.4f) -> datos %6.1f\n", lab[k], n, n/m, d*n/m); sumD[k] += d*n/m;
    }
  }
  printf("== Suma 3 + 6 + 7 GeV, esperado en datos:\n");
  const char* lab[8] = {"parejas correctas", "elástica > 5", "elástica > 10", "elástica > 20", "elástica > 30", "quasi-elástico > 20",
                        "unión > 20 con elástica > 20", "unión > 20 con quasi-elástico > 20"};
  for(int k = 0; k < 8; k++)printf("   %-36s %7.1f\n", lab[k], sumD[k]);
  return 0;
}
