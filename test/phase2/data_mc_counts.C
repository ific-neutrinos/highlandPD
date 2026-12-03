// Datos/MC, paso 1 (3-dic-2026): recuentos de eventos en datos y MC con el microtree del análisis
// (secondaryKaonProductionXS). Como fracciones: el número absoluto del MC es arbitrario y su composición del haz la fija el
// generador, así que se compara, para cada especie, qué fracción tiene momento de la instrumentación, beam slice, slice y
// calidad, slice sin calidad, sin slice. Especie: datos = instrumentación (beam_species), MC = verdad (beam_truespecies).
// Datos: los runs sin especie (Cherenkov inválidos) se dan aparte, solo en la fila "todas".
//
//   root -l -b -q 'test/phase2/data_mc_counts.C+("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...")'
#include <cstdio>
#include <cmath>
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"

namespace dmc {
  struct N { double n = 0, bi = 0, sl = 0, slq = 0, slnq = 0, nosl = 0, vtx = 0, mu = 0; };
  void Add(TChain& t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString()); }
  // índice: 0 todas, 1 e/mu/pi, 2 K, 3 p, 4 sin especie
  void Fill(const char* files, bool mc, N* out){
    TChain t("ana"); Add(t, files);
    Int_t run, hs, q, sp, tsp, hv, nmu; Float_t mom;
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_species", &sp); I("beam_truespecies", &tsp);
    I("beam_mom", &mom); I("hasvertex", &hv); I("nmucand", &nmu);
    for(Long64_t e = 0; e < t.GetEntries(); e++){
      t.GetEntry(e);
      const int s = mc ? tsp : sp;
      const int k = s == 0 ? 1 : s == 1 ? 2 : s == 2 ? 3 : 4;
      for(int j : {0, k}){
        N& x = out[j]; x.n++;
        if(mom > 0)x.bi++;
        if(hs == 1){ x.sl++; if(q == 1){ x.slq++; x.mu += nmu; } else x.slnq++; } else x.nosl++;
        if(hv == 1)x.vtx++;
      }
    }
  }
}

int data_mc_counts(const char* dataFiles, const char* mcFiles){
  using namespace dmc;
  N d[5], m[5];
  Fill(dataFiles, false, d); Fill(mcFiles, true, m);
  const char* name[5] = {"todas", "e/mu/pi", "K", "p", "sin especie"};
  printf("datos: %s\nMC: %s\n\n", dataFiles, mcFiles);
  printf("Eventos: datos %.0f, MC %.0f\n\n", d[0].n, m[0].n);
  printf("%-12s | %-9s | %9s | %8s | %8s | %8s | %8s | %8s | %8s | %10s\n", "especie", "muestra", "eventos", "fracción",
         "p_BI>0", "slice", "sl+cal", "sl, !cal", "sin sl", "mu/ev(s+c)");
  auto P = [](const char* nm, const char* smp, const N& x, double tot){
    if(x.n == 0){ printf("%-12s | %-9s | %9s |\n", nm, smp, "0"); return; }
    printf("%-12s | %-9s | %9.0f | %7.1f%% | %7.1f%% | %7.1f%% | %7.1f%% | %7.1f%% | %7.1f%% | %10.2f\n", nm, smp, x.n, 100*x.n/tot,
           100*x.bi/x.n, 100*x.sl/x.n, 100*x.slq/x.n, 100*x.slnq/x.n, 100*x.nosl/x.n, x.slq ? x.mu/x.slq : 0);
  };
  for(int k = 0; k < 5; k++){
    P(name[k], "datos", d[k], d[0].n); P("", "MC", m[k], m[0].n);
    if(d[k].n > 0 && m[k].n > 0){
      auto r = [](double a, double na, double b, double nb){ return (a/na)/(b/nb); };
      auto er = [](double a, double na, double b, double nb){ // binomial
        const double pa = a/na, pb = b/nb; return (pa/pb)*std::sqrt((1 - pa)/std::max(1., a) + (1 - pb)/std::max(1., b)); };
      printf("%-12s | %-9s | %9s | %8s | %8.3f | %8.3f | %8.3f | %8.3f | %8.3f |\n", "", "dat/MC", "", "",
             r(d[k].bi, d[k].n, m[k].bi, m[k].n), r(d[k].sl, d[k].n, m[k].sl, m[k].n), r(d[k].slq, d[k].n, m[k].slq, m[k].n),
             r(d[k].slnq, d[k].n, m[k].slnq, m[k].n), r(d[k].nosl, d[k].n, m[k].nosl, m[k].n));
      printf("%-12s | %-9s | %9s | %8s | %8s | %8.3f | %8.3f | %8.3f | %8.3f |\n", "", "  +-", "", "", "",
             er(d[k].sl, d[k].n, m[k].sl, m[k].n), er(d[k].slq, d[k].n, m[k].slq, m[k].n),
             er(d[k].slnq, d[k].n, m[k].slnq, m[k].n), er(d[k].nosl, d[k].n, m[k].nosl, m[k].n));
    }
    printf("\n");
  }
  // calidad dentro de la slice
  printf("Calidad dentro de la slice (sl+cal / slice):\n");
  for(int k = 0; k < 4; k++)if(d[k].sl > 0 && m[k].sl > 0)
    printf("  %-10s datos %.3f  MC %.3f  dat/MC %.3f\n", name[k], d[k].slq/d[k].sl, m[k].slq/m[k].sl, (d[k].slq/d[k].sl)/(m[k].slq/m[k].sl));
  return 0;
}
