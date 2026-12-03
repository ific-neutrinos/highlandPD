// Medida C (3-dic-2026): tabla de eficiencia y pureza del quasi-elástico (QE) con cortes sencillos sobre la unión del
// extremo lejano de la K, dentro y fuera de la beam slice. Lee el árbol de uniones que escribe measC_join.C (outTree):
// uniones a > angJoin grados de las parejas correctas; qe = 1 si el extremo lejano es un vértice QE (verdad por la cadena).
//
// Cortes de la d01f (farn5, farn10, farnshw10, jnhits5, farvtx) y, con la d01g, los mismos contando solo objetos completos
// (farn5c, farn10c, farnshw10c: fuera de la beam slice los objetos de resumen inflaban la cuenta) y la traza entrante
// (inlength > 0: traza completa con un extremo a < 5 cm de la unión; la producción por K0L no la tiene).
//
//   root -l -b -q 'test/phase2/measC_join.C+("xs_a.root,xs_b.root", 205, 240, 5, 5, 20, 3, "measC_join_tree.root")'
//   root -l -b -q 'test/phase2/measC_joincuts.C+("measC_join_tree.root")'

#include <cstdio>
#include <functional>
#include <vector>
#include "TFile.h"
#include "TTree.h"

struct JC { int qe, pop, n5, n10, nshw, jh5, n5c, n10c, shc, tk5c; float v, inL, inT, inA, inF; };

int measC_joincuts(const char* treeFile){
  TFile f(treeFile); TTree* t = (TTree*)f.Get("join");
  if(!t){ printf("ERROR: no hay árbol join en %s\n", treeFile); return 1; }
  const bool d01g = t->GetBranch("farn5c");
  JC x{}; std::vector<JC> all;
  t->SetBranchAddress("qe", &x.qe); t->SetBranchAddress("pop", &x.pop); t->SetBranchAddress("farn5", &x.n5);
  t->SetBranchAddress("farn10", &x.n10); t->SetBranchAddress("farnshw10", &x.nshw); t->SetBranchAddress("jnhits5", &x.jh5);
  t->SetBranchAddress("farvtx", &x.v);
  if(d01g){ t->SetBranchAddress("farn5c", &x.n5c); t->SetBranchAddress("farn10c", &x.n10c); t->SetBranchAddress("farnshw10c", &x.shc);
    t->SetBranchAddress("farntrk5c", &x.tk5c); t->SetBranchAddress("inlength", &x.inL); t->SetBranchAddress("intrmean", &x.inT);
    t->SetBranchAddress("inangle", &x.inA); t->SetBranchAddress("infaces", &x.inF); }
  for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e); all.push_back(x); }
  printf("%s: %zu uniones%s\n", treeFile, all.size(), d01g ? " (d01g: variables de objetos completos y traza entrante)" : "");

  using C = std::function<bool(const JC&)>;
  auto noVtx = [](const JC& y){ return y.v < 0 || y.v > 10; };
  auto in = [](const JC& y){ return y.inL > 0; };
  std::vector<std::pair<const char*, C>> cuts = {
    {"ninguno", [](const JC&){ return true; }},
    {"farn5 <= 1", [](const JC& y){ return y.n5 <= 1; }},
    {"farn10 <= 1", [](const JC& y){ return y.n10 <= 1; }},
    {"farnshw10 == 0", [](const JC& y){ return y.nshw == 0; }},
    {"farn5 <= 2, farnshw10 == 0", [](const JC& y){ return y.n5 <= 2 && y.nshw == 0; }},
    {"no vértice del haz (farvtx > 10 o sin)", noVtx},
    {"farn5 <= 2, farnshw10 == 0, no vértice", [=](const JC& y){ return y.n5 <= 2 && y.nshw == 0 && noVtx(y); }},
    {"farn10 <= 1, farnshw10 == 0, no vértice", [=](const JC& y){ return y.n10 <= 1 && y.nshw == 0 && noVtx(y); }},
  };
  if(d01g){
    std::vector<std::pair<const char*, C>> c2 = {
      {"-- d01g: objetos completos --", nullptr},
      {"farn5c <= 1", [](const JC& y){ return y.n5c <= 1; }},
      {"farn5c <= 2", [](const JC& y){ return y.n5c <= 2; }},
      {"farn10c <= 1", [](const JC& y){ return y.n10c <= 1; }},
      {"farn10c <= 2", [](const JC& y){ return y.n10c <= 2; }},
      {"farnshw10c == 0", [](const JC& y){ return y.shc == 0; }},
      {"farntrk5c <= 1", [](const JC& y){ return y.tk5c <= 1; }},
      {"farn5c <= 2, farnshw10c == 0", [](const JC& y){ return y.n5c <= 2 && y.shc == 0; }},
      {"farn5c <= 2, farnshw10c == 0, no vértice", [=](const JC& y){ return y.n5c <= 2 && y.shc == 0 && noVtx(y); }},
      {"farn10c <= 1, farnshw10c == 0, no vértice", [=](const JC& y){ return y.n10c <= 1 && y.shc == 0 && noVtx(y); }},
      {"-- d01g: traza entrante --", nullptr},
      {"con traza entrante", in},
      {"sin traza entrante", [=](const JC& y){ return !in(y); }},
      {"entrante, no vértice del haz", [=](const JC& y){ return in(y) && noVtx(y); }},
      {"entrante, farn5c <= 2, farnshw10c == 0", [=](const JC& y){ return in(y) && y.n5c <= 2 && y.shc == 0; }},
      {"entrante, farn5c <= 2, shw0, no vértice", [=](const JC& y){ return in(y) && y.n5c <= 2 && y.shc == 0 && noVtx(y); }},
      {"entrante, farn10c <= 1, shw0, no vértice", [=](const JC& y){ return in(y) && y.n10c <= 1 && y.shc == 0 && noVtx(y); }},
    };
    cuts.insert(cuts.end(), c2.begin(), c2.end());
  }
  const char* pn[3] = {"todas", "dentro de la beam slice", "fuera (pileup, cósmicos, sin slice)"};
  for(int p = -1; p < 2; p++){
    int q0 = 0, v0 = 0; for(auto& y : all){ if(p >= 0 && y.pop != p)continue; (y.qe ? q0 : v0)++; }
    printf("\n== %s: QE %d, vértice %d (pureza de partida %.1f %%)\n", pn[p + 1], q0, v0, 100.*q0/std::max(1, q0 + v0));
    printf("  %-44s | eff QE  | pureza QE | QE / vértices que pasan\n", "corte reco");
    for(auto& c : cuts){
      if(!c.second){ printf("  %s\n", c.first); continue; }
      int q = 0, v = 0; for(auto& y : all){ if(p >= 0 && y.pop != p)continue; if(!c.second(y))continue; (y.qe ? q : v)++; }
      printf("  %-44s | %5.1f %% |  %5.1f %%  | %4d / %4d\n", c.first, 100.*q/std::max(1, q0), 100.*q/std::max(1, q + v), q, v);
    }
  }
  return 0;
}
