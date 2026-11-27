// Nota técnica, capítulo de truth (27-nov-2026): composición de los signal muons por origen de la K (KOrigin) y por
// especie true del haz, desde el árbol truth de secondaryKaonProductionXS (un registro por signal muon), para comprobar
// en los seis bloques v1_00-v1_05 la tabla hecha con el truth skim de v1_00.
//
//   root -l -b -q 'test/phase2/technote_truth_composition.C("xs_v100to105d01b.root")'
#include "TFile.h"
#include "TTree.h"
#include <cstdio>

int technote_truth_composition(const char* xs){
  TFile f(xs); TTree* t = (TTree*)f.Get("truth");
  const double n = t->GetEntries();
  printf("Signal muons: %.0f\n", n);
  for(int k : {0, 1, 2, 3, 4, 6}){ const double m = t->GetEntries(Form("truemu_korigin==%d", k)); printf("  KOrigin %d: %6.0f (%4.1f %%)\n", k, m, 100*m/n); }
  struct S { const char* name; const char* sel; };
  for(S s : {S{"pi+", "abs(beam_truepdg)==211"}, S{"K+", "abs(beam_truepdg)==321"}, S{"p", "beam_truepdg==2212"}}){
    const double a = t->GetEntries(Form("%s && truemu_korigin>=0 && truemu_korigin<=1", s.sel)), b = t->GetEntries(Form("%s && truemu_korigin==2", s.sel)),
                 c = t->GetEntries(Form("%s && truemu_korigin==3", s.sel)), all = a + b + c;
    printf("  haz %-3s, cadena del haz que dispara (0-3): %6.0f; primera interacción (0-1) %6.0f (%4.1f %%), secundaria (2) %6.0f (%4.1f %%), K del haz (3) %6.0f (%4.1f %%)\n",
           s.name, all, a, 100*a/all, b, 100*b/all, c, 100*c/all);
  }
  return 0;
}
