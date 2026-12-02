// Medida C (2-dic-2026): forma del vértice donde empieza la K que para (truth skim). Para cada signal muon, su K madre y el
// vértice donde nace esa K: si su madre es una K+ es un quasi-elástico (K+ Ar -> K+ X, señal de C); si no, el vértice de
// producción (fondo de C: el principio de la traza de la K toca las otras partículas de la interacción que la creó).
// Hermanas = partículas true con la misma madre que empiezan a < 0,5 cm del inicio de la K. Visibles (umbrales de energía
// cinética aproximados para dejar una traza o un shower): p > 20 MeV, pi+- > 10 MeV, mu > 10 MeV, K > 10 MeV, gamma y e > 10 MeV,
// deuterón y más pesados > 30 MeV; invisibles: neutrones, neutrinos, el resto por debajo del umbral.
// Por clase: proyectil (PDG y momento), topología visible (lista ordenada de partículas visibles sin la K), multiplicidad de
// visibles, protones y neutrones, ángulo entre la dirección final del proyectil y la de la K, energía cinética de la K al
// nacer, y si el vértice está en el volumen activo.
//
//   root -l -b -q 'test/phase2/skim_kvertex.C+("truth_skim_v100d01.root")'
#include "skim_common.h"
#include <algorithm>
#include <map>
#include <string>
#include <functional>

namespace skv {
  const double kM[7] = {0.938272, 0.139570, 0.105658, 0.493677, 0., 0.000511, 1.875613};
  double Mass(int pdg){ const int a = std::abs(pdg);
    if(a == 2212)return kM[0]; if(a == 211)return kM[1]; if(a == 13)return kM[2]; if(a == 321)return kM[3]; if(a == 22)return 0;
    if(a == 11)return kM[5]; if(a == 2112)return 0.939565; if(a == 1000010020)return kM[6]; if(a == 310 || a == 130 || a == 311)return 0.497611;
    if(a == 3122)return 1.115683; if(a == 3222 || a == 3112 || a == 3212)return 1.19; if(a > 1000000000)return 0.9315*((a/10)%1000); return 0; }
  std::string Name(int pdg){ switch(pdg){
    case 2212: return "p"; case 2112: return "n"; case 211: return "pi+"; case -211: return "pi-"; case 111: return "pi0"; case 22: return "g";
    case 11: return "e-"; case -11: return "e+"; case 13: return "mu-"; case -13: return "mu+"; case 321: return "K+"; case -321: return "K-";
    case 130: return "K0L"; case 310: return "K0S"; case 311: return "K0"; case 3122: return "Lam"; case 3222: return "Sig+"; case 3112: return "Sig-";
    case 3212: return "Sig0"; case 1000010020: return "d"; case 1000010030: return "t"; case 1000020030: return "He3"; case 1000020040: return "a";
    default: return pdg > 1000000000 ? "nuc" : std::to_string(pdg); } }
  // umbral de visibilidad (energía cinética, GeV)
  bool Visible(int pdg, double ke){ const int a = std::abs(pdg);
    if(a == 2112 || a == 12 || a == 14 || a == 16)return false;
    if(a == 2212)return ke > 0.020; if(a == 211 || a == 13 || a == 321 || a == 11 || a == 22)return ke > 0.010;
    if(a > 1000000000)return ke > 0.030; return ke > 0.010; }
}

int skim_kvertex(const char* input, int maxTop = 15){
  using namespace skv;
  skim::SkimReader r(input);
  struct V { int qe, inAV, projPdg, nVis, nP, nN, nNuc, beamVtx; float projP, ang, keK; std::string top; };
  std::vector<V> vs;
  const double act[6] = {-360., 360., 0., 607.5, 0., 695.};
  long nSig = 0, noParent = 0;
  for(Long64_t e = 0; r.Next(e); e++){
    auto& ev = r.ev;
    for(size_t i = 0; i < ev.t_id->size(); i++){
      if((*ev.t_sigMu)[i] != 1)continue;
      nSig++;
      const int k = r.Parent(i); if(k < 0 || (*ev.t_pdg)[k] != 321){ noParent++; continue; }
      const int m = r.Parent(k); if(m < 0){ noParent++; continue; }   // la K del haz (sin madre guardada) se salta
      V v{}; v.qe = (*ev.t_pdg)[m] == 321; v.beamVtx = (m == ev.beamIdx); v.projPdg = (*ev.t_pdg)[m]; v.projP = (*ev.t_pEnd)[m];
      const float kx = (*ev.t_x)[k], ky = (*ev.t_y)[k], kz = (*ev.t_z)[k];
      v.inAV = kx > act[0] && kx < act[1] && ky > act[2] && ky < act[3] && kz > act[4] && kz < act[5];
      { const double c = (*ev.t_dxe)[m]*(*ev.t_dx)[k] + (*ev.t_dye)[m]*(*ev.t_dy)[k] + (*ev.t_dze)[m]*(*ev.t_dz)[k];
        v.ang = std::acos(std::max(-1., std::min(1., c)))*180/M_PI; }
      { const double p = (*ev.t_p)[k]; v.keK = 1000*(std::sqrt(p*p + kM[3]*kM[3]) - kM[3]); }
      std::vector<std::string> names;
      for(size_t j = 0; j < ev.t_id->size(); j++){
        if((int)j == k || (*ev.t_parent)[j] != (*ev.t_id)[m])continue;
        const double d = std::hypot(std::hypot((*ev.t_x)[j] - kx, (*ev.t_y)[j] - ky), (*ev.t_z)[j] - kz);
        if(d > 0.5)continue;
        const int pdg = (*ev.t_pdg)[j]; const double p = (*ev.t_p)[j], mass = Mass(pdg), ke = std::sqrt(p*p + mass*mass) - mass;
        if(pdg == 2112)v.nN++;
        if(pdg > 1000000000)v.nNuc++;
        if(!Visible(pdg, ke))continue;
        v.nVis++; if(pdg == 2212)v.nP++;
        names.push_back(Name(pdg));
      }
      std::sort(names.begin(), names.end());
      std::string top; for(auto& s : names)top += (top.empty() ? "" : " ") + s;
      v.top = top.empty() ? "(nada visible)" : top;
      vs.push_back(v);
    }
  }
  printf("Signal muons: %ld; con K madre y vértice de origen guardado: %zu (sin madre de la K o K del haz: %ld)\n", nSig, vs.size(), noParent);
  // techo en truth (2-dic): pureza de QE con cortes ingenuos sobre lo que se vería con una reconstrucción perfecta
  { printf("\nTecho en truth (pureza de QE con cortes ingenuos; de partida %.1f %%):\n", 100.*std::count_if(vs.begin(), vs.end(), [](const V& v){ return v.qe; })/vs.size());
    printf("  %-52s | eff QE | pureza QE\n", "corte");
    auto row = [&](const char* name, std::function<bool(const V&)> f){ long a = 0, b = 0, nq = 0; for(auto& v : vs){ nq += v.qe; if(f(v))(v.qe ? a : b)++; }
      printf("  %-52s | %5.1f %% | %5.1f %%\n", name, 100.*a/nq, 100.*a/std::max(1L, a + b)); };
    row("ninguno", [](const V&){ return true; });
    row("ángulo > 20 grados", [](const V& v){ return v.ang > 20; });
    row("ángulo > 20 y no es el vértice del haz", [](const V& v){ return v.ang > 20 && !v.beamVtx; });
    row("ángulo > 20 y <= 1 visible", [](const V& v){ return v.ang > 20 && v.nVis <= 1; });
    row("ángulo > 20 y <= 2 visibles", [](const V& v){ return v.ang > 20 && v.nVis <= 2; });
    row("ángulo > 20, <= 1 visible y no vértice del haz", [](const V& v){ return v.ang > 20 && v.nVis <= 1 && !v.beamVtx; });
    row("ángulo > 20, <= 2 visibles y no vértice del haz", [](const V& v){ return v.ang > 20 && v.nVis <= 2 && !v.beamVtx; });
    row("ángulo > 20, entrante cargado (no K0L/n) y no haz", [](const V& v){ return v.ang > 20 && !v.beamVtx && v.projPdg != 130 && v.projPdg != 310 && v.projPdg != 2112; });
    row("ángulo > 20, <= 1 visible, entrante cargado, no haz", [](const V& v){ return v.ang > 20 && v.nVis <= 1 && !v.beamVtx && v.projPdg != 130 && v.projPdg != 310 && v.projPdg != 2112; });
    long nb = 0, np = 0; for(auto& v : vs)if(!v.qe){ np++; nb += v.beamVtx; }
    printf("  (producción en el vértice del haz: %.1f %%)\n", 100.*nb/np); }
  for(int qe = 1; qe >= 0; qe--){
    std::vector<V> c; for(auto& v : vs)if(v.qe == qe)c.push_back(v);
    printf("\n==================== %s: %zu (%.1f %%)\n", qe ? "QUASI-ELÁSTICO (madre de la K = K+)" : "VÉRTICE DE PRODUCCIÓN", c.size(), 100.*c.size()/vs.size());
    { std::map<int, int> pm; for(auto& v : c)pm[v.projPdg]++; std::vector<std::pair<int, int>> pv(pm.begin(), pm.end());
      std::sort(pv.begin(), pv.end(), [](auto& a, auto& b){ return a.second > b.second; });
      printf("  proyectil:"); for(size_t i = 0; i < std::min<size_t>(8, pv.size()); i++)printf(" %s %.1f %%", Name(pv[i].first).c_str(), 100.*pv[i].second/c.size()); printf("\n"); }
    auto q = [&](std::function<float(const V&)> f, double x){ std::vector<float> a; for(auto& v : c)a.push_back(f(v)); std::sort(a.begin(), a.end()); return a.empty() ? -1.f : a[std::min(a.size() - 1, size_t(x*a.size()))]; };
    printf("  momento del proyectil (GeV/c): mediana %.2f (16 %% %.2f, 84 %% %.2f)\n", q([](const V& v){ return v.projP; }, .5), q([](const V& v){ return v.projP; }, .16), q([](const V& v){ return v.projP; }, .84));
    printf("  energía cinética de la K al nacer (MeV): mediana %.0f (16 %% %.0f, 84 %% %.0f)\n", q([](const V& v){ return v.keK; }, .5), q([](const V& v){ return v.keK; }, .16), q([](const V& v){ return v.keK; }, .84));
    printf("  ángulo proyectil-K (grados): mediana %.0f (16 %% %.0f, 84 %% %.0f); > 20 grados %.1f %%\n", q([](const V& v){ return v.ang; }, .5), q([](const V& v){ return v.ang; }, .16), q([](const V& v){ return v.ang; }, .84),
           100.*std::count_if(c.begin(), c.end(), [](const V& v){ return v.ang > 20; })/c.size());
    printf("  vértice en el volumen activo: %.1f %%\n", 100.*std::count_if(c.begin(), c.end(), [](const V& v){ return v.inAV; })/c.size());
    printf("  visibles además de la K:"); for(int n = 0; n <= 5; n++){ const long a = std::count_if(c.begin(), c.end(), [n](const V& v){ return n < 5 ? v.nVis == n : v.nVis >= 5; }); printf(" %s%d: %.1f %%", n < 5 ? "" : ">=", n, 100.*a/c.size()); } printf("\n");
    printf("  protones visibles:"); for(int n = 0; n <= 3; n++){ const long a = std::count_if(c.begin(), c.end(), [n](const V& v){ return n < 3 ? v.nP == n : v.nP >= 3; }); printf(" %s%d: %.1f %%", n < 3 ? "" : ">=", n, 100.*a/c.size()); } printf("\n");
    printf("  con algún neutrón: %.1f %%; con algún fragmento nuclear: %.1f %%\n", 100.*std::count_if(c.begin(), c.end(), [](const V& v){ return v.nN > 0; })/c.size(),
           100.*std::count_if(c.begin(), c.end(), [](const V& v){ return v.nNuc > 0; })/c.size());
    std::map<std::string, int> tm; for(auto& v : c)tm[v.top]++;
    std::vector<std::pair<std::string, int>> tv(tm.begin(), tm.end()); std::sort(tv.begin(), tv.end(), [](auto& a, auto& b){ return a.second > b.second; });
    printf("  topologías visibles más frecuentes (además de la K):\n");
    double cum = 0;
    for(int i = 0; i < std::min<int>(maxTop, tv.size()); i++){ cum += tv[i].second; printf("    %-30s %6d (%5.1f %%, acumulado %5.1f %%)\n", tv[i].first.c_str(), tv[i].second, 100.*tv[i].second/c.size(), 100.*cum/c.size()); }
  }
  return 0;
}
