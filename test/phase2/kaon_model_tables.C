// Tablas de los pesos de producción de K+ por modelo (28-nov-2026; notes/pesos_modelos.md, KaonProductionModels).
// Lee la salida de kaonprod (líneas "K modelo proyectil T_GeV T_K_MeV cos" y "N modelo proyectil T_GeV colisiones") y
// escribe, por modelo y proyectil, un TH3D n_<modelo>_<proy> (x: punto de la rejilla de T del proyectil, y: T_K en MeV,
// z: cos theta_K; contenido: número de K+), TVectorD T_<modelo>_<proy> (GeV) y N_<modelo>_<proy> (colisiones), más
// TObjString "models" y "nominal".
//   inputs: "fichero[:sufijo],fichero[:sufijo]..." (el sufijo se añade al nombre del modelo, p. ej. kaonprod.txt:_g4112)
//
//   root -l -b -q 'test/phase2/kaon_model_tables.C+("kaonprod106.txt,kaonprod.txt:_g4112", "QGSP_BERT", "src/pdSystematics/data/kaonProductionModels.root")'
#include "TFile.h"
#include "TH3D.h"
#include "TObjString.h"
#include "TVectorD.h"
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

int kaon_model_tables(const char* inputs, const char* nominal, const char* out){
  const double tkEdges[] = {0, 100, 200, 300, 500, 800, 1500, 10000};
  const double cosEdges[] = {-1, 0, 0.5, 0.8, 1.0000001};
  const int nTK = sizeof(tkEdges)/sizeof(double) - 1, nCos = sizeof(cosEdges)/sizeof(double) - 1;
  // modelo -> proyectil -> T -> (colisiones, K (T_K, cos))
  struct Point { double N = 0; std::vector<std::pair<float, float>> K; };
  std::map<std::string, std::map<std::string, std::map<double, Point>>> data;
  std::vector<std::string> order;
  std::stringstream ss(inputs); std::string item;
  while(std::getline(ss, item, ',')){
    const size_t c = item.find(':');
    const std::string file = item.substr(0, c), suf = c == std::string::npos ? "" : item.substr(c + 1);
    std::ifstream in(file);
    if(!in){ printf("No puedo abrir %s\n", file.c_str()); return 1; }
    std::string tag, m, p; double T; long nl = 0;
    while(in >> tag >> m >> p >> T){
      m += suf;
      if(!data.count(m))order.push_back(m);
      Point& pt = data[m][p][T];
      if(tag == "K"){ float tk, cs; in >> tk >> cs; pt.K.push_back({tk, cs}); }
      else{ double n; in >> n; pt.N += n; }
      nl++;
    }
    printf("%s: %ld líneas\n", file.c_str(), nl);
  }
  if(!data.count(nominal)){ printf("No está el nominal %s\n", nominal); return 1; }
  TFile f(out, "RECREATE");
  std::string models;
  for(const std::string& m : order){
    models += (models.empty() ? "" : ",") + m;
    for(auto& pp : data[m]){
      const std::string& p = pp.first;
      std::vector<double> Ts, Ns;
      for(auto& tp : pp.second)if(tp.second.N > 0){ Ts.push_back(tp.first); Ns.push_back(tp.second.N); }
      if(Ts.empty())continue;
      std::vector<double> xEdges; for(size_t i = 0; i <= Ts.size(); i++)xEdges.push_back(i);
      TH3D h(Form("n_%s_%s", m.c_str(), p.c_str()), Form("%s %s;punto de T;T_{K} (MeV);cos#theta_{K}", m.c_str(), p.c_str()),
             Ts.size(), xEdges.data(), nTK, tkEdges, nCos, cosEdges);
      printf("  %-16s %-8s", m.c_str(), p.c_str());
      for(size_t i = 0; i < Ts.size(); i++){
        const Point& pt = pp.second[Ts[i]];
        for(auto& k : pt.K)h.Fill(i + 0.5, k.first, k.second);
        printf(" %g:%.4f", Ts[i], pt.K.size()/pt.N);
      }
      printf("\n");
      TVectorD T(Ts.size(), Ts.data()), N(Ns.size(), Ns.data());
      h.Write(); T.Write(Form("T_%s_%s", m.c_str(), p.c_str())); N.Write(Form("N_%s_%s", m.c_str(), p.c_str()));
    }
  }
  TObjString(models.c_str()).Write("models"); TObjString(nominal).Write("nominal");
  printf("Escrito %s: modelos %s, nominal %s (K+ por colisión en cada T del proyectil, GeV)\n", out, models.c_str(), nominal);
  return 0;
}
