// Datos/MC, paso 1 (3-dic-2026): recuento por run del microtree del análisis (secondaryKaonProductionXS).
// Por run: eventos, con momento de la instrumentación (beam_mom > 0), con beam slice, con slice y calidad, especie del
// haz (0 e/mu/pi, 1 K, 2 p, 3 ambigua, -1 sin información: Cherenkov inválidos), momento medio y candidatos a mu.
//
//   root -l -b -q 'test/phase2/data_runs.C("xs_data_6GeV_part0_d01g.root,xs_data_6GeV_part1_d01g.root")'
#include <cstdio>
#include <map>
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"

int data_runs(const char* files){
  TChain t("ana");
  TObjArray* fl = TString(files).Tokenize(",");
  for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
  Int_t run, hs, q, sp, nmu; Float_t mom;
  t.SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
  I("run", &run); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_species", &sp); I("beam_mom", &mom); I("nmucand", &nmu);
  struct R { long n = 0, bi = 0, sl = 0, slq = 0, sp[5] = {0}, spSlq[5] = {0}, mu = 0; double sm = 0; };
  std::map<int, R> rs; R tot;
  for(Long64_t e = 0; e < t.GetEntries(); e++){
    t.GetEntry(e);
    for(R* r : {&rs[run], &tot}){
      r->n++;
      if(mom > 0){ r->bi++; r->sm += mom; }
      if(hs == 1){ r->sl++; if(q == 1){ r->slq++; r->spSlq[sp + 1]++; r->mu += nmu; } }
      r->sp[sp + 1]++;
    }
  }
  printf("%s\n", files);
  printf("%6s %8s %7s %7s %7s | especie (todos): %7s %7s %6s %6s %5s | slice+calidad: %7s %6s %6s %5s %5s | <p> GeV | mu cand/ev\n",
         "run", "eventos", "p_BI>0", "slice", "sl+cal", "-1", "e/mu/pi", "K", "p", "amb", "e/mu/pi", "K", "p", "amb", "-1");
  auto P = [](int r, const R& x){
    printf("%6s %8ld %6.1f%% %6.1f%% %6.1f%% | %16s %6.1f%% %6.1f%% %5.1f%% %5.1f%% %4.1f%% | %14s %6ld %6ld %5ld %5ld %5ld | %7.3f | %.3f\n",
           r < 0 ? "total" : Form("%d", r), x.n, 100.*x.bi/x.n, 100.*x.sl/x.n, 100.*x.slq/x.n, "", 100.*x.sp[0]/x.n, 100.*x.sp[1]/x.n,
           100.*x.sp[2]/x.n, 100.*x.sp[3]/x.n, 100.*x.sp[4]/x.n, "", x.spSlq[1], x.spSlq[2], x.spSlq[3], x.spSlq[4], x.spSlq[0],
           x.bi ? x.sm/x.bi : 0, x.slq ? double(x.mu)/x.slq : 0);
  };
  for(auto& r : rs)P(r.first, r.second);
  P(-1, tot);
  return 0;
}
