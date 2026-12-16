// Entradas de un BDT de TMVA leídas de su fichero de pesos (16-dic-2026), para evaluar con la misma macro BDT con otras
// entradas (p. ej. sin las del Michel, o el entrenado a 3 GeV). buf tiene siempre las 10 entradas nominales (vs, en su orden);
// cada Reader declara solo las del fichero, en el orden del fichero, apuntando a su sitio de buf. Fichero sin Expression=:
// las 10 nominales. Devuelve el número de entradas declaradas, o -1 si el fichero pide una que no está en vs.
#ifndef BDT_READER_VARS_H
#define BDT_READER_VARS_H
#include "TMVA/Reader.h"
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace bdtvars {
  inline std::vector<std::string> Read(const char* wf){
    std::vector<std::string> v; std::ifstream in(wf); std::string l; const std::string key = "Expression=\"";
    while(std::getline(in, l)){ const size_t i = l.find(key); if(i == std::string::npos)continue; const size_t j = l.find('"', i + key.size());
      v.push_back(l.substr(i + key.size(), j - i - key.size())); }
    return v;
  }
  inline int Declare(TMVA::Reader& R, const char* wf, const char* const* vs, float* buf, int n = 10){
    const std::vector<std::string> v = Read(wf);
    if(v.empty()){ for(int i = 0; i < n; i++)R.AddVariable(vs[i], &buf[i]); return n; }
    for(auto& x : v){ int k = -1; for(int i = 0; i < n; i++)if(x == vs[i])k = i;
      if(k < 0){ printf("ERROR: entrada %s del BDT (%s) no conocida\n", x.c_str(), wf); return -1; }
      R.AddVariable(x.c_str(), &buf[k]); }
    return v.size();
  }
}
#endif
