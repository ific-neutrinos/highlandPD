// BDT en dos mitades cruzadas por clave de evento (30-nov-2026).
//
// El BDT final se entrenó con las entradas pares de opt_flat3_v100to105d01.root, que tiene el mismo orden de eventos que
// xs_v100to105d01c.root, y el gemelo con las impares. En las pasadas siguientes (d01d, d01e) faltan ficheros (pool de
// dCache caído el 30-nov) o el orden puede cambiar, así que la paridad de la entrada ya no dice qué BDT vio cada evento.
// KFoldHalf lee la referencia (run, subrun, evt de xs_v100to105d01c.root) y devuelve, por clave, la mitad de entrenamiento:
// 0 = par (entrenó el BDT final: hay que evaluarlo con el gemelo), 1 = impar (entrenó el gemelo: evaluar con el final).
// Los eventos que no están en la referencia (pseudo-datos v1_06-v1_09, que no entrenaron nada) dan -1.
#ifndef KFOLD_KEYS_H
#define KFOLD_KEYS_H

#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <map>
#include <tuple>

namespace kfold {
  using Key = std::tuple<int, int, int>;
  inline std::map<Key, int> Load(const char* ref){
    std::map<Key, int> m;
    TFile f(ref); TTree* t = f.IsZombie() ? nullptr : (TTree*)f.Get("ana");
    if(!t){ printf("kfold: no se puede leer %s\n", ref); return m; }
    Int_t run, sub, evt;
    t->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
    for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e); m[Key{run, sub, evt}] = int(e % 2); }
    printf("kfold: %zu eventos de referencia en %s\n", m.size(), ref);
    return m;
  }
  inline int Half(const std::map<Key, int>& m, int run, int sub, int evt){
    auto it = m.find(Key{run, sub, evt}); return it == m.end() ? -1 : it->second;
  }
}

#endif
