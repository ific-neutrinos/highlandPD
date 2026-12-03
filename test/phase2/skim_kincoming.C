// Medida C (3-dic-2026): la partícula que llega al vértice donde nace la K que para (el proyectil), en truth, para ver si
// "identificar la traza entrante" puede separar el quasi-elástico (proyectil K+) del vértice de producción, ANTES de
// buscarlo en reco. Truth skim, signal muons con K madre y vértice de origen guardado (como skim_kvertex.C); se exige el
// vértice en el volumen activo y ángulo proyectil-K > 20 grados (la definición de C).
//
// Para el proyectil: cargado o neutro; longitud dentro del volumen activo (recta entre su inicio y el vértice, recortada al
// volumen activo); si empieza dentro o entra por una cara; de dónde viene (es el haz, hija directa del haz, otra cadena del
// haz, otra raíz: pileup o cósmico); momento al llegar al vértice y beta*gamma (dE/dx: por debajo de ~1,2 se separa de un MIP);
// y si está reconstruido (t_recoN > 0, longitud reco) y en la beam slice. Al final, techos de eficiencia y pureza del QE con
// cortes sobre esas propiedades (con información perfecta del proyectil) y con la condición de que esté reconstruido.
//
//   root -l -b -q 'test/phase2/skim_kincoming.C+("truth_skim_v100d01.root")'
#include "skim_common.h"
#include <algorithm>
#include <functional>
#include <map>

namespace ski {
  const double act[6] = {-360., 360., 0., 607.5, 0., 695.};
  bool InAV(double x, double y, double z){ return x > act[0] && x < act[1] && y > act[2] && y < act[3] && z > act[4] && z < act[5]; }
  // longitud del segmento a -> b dentro del volumen activo (muestreo cada 0,5 cm; el proyectil no es una recta, aproximación)
  double LenInAV(double x0, double y0, double z0, double x1, double y1, double z1){
    const double L = skim::Dist(x0, y0, z0, x1, y1, z1); if(L <= 0)return 0;
    const int n = std::max(1, int(L/0.5)); double in = 0;
    for(int i = 0; i < n; i++){ const double f = (i + 0.5)/n; if(InAV(x0 + f*(x1 - x0), y0 + f*(y1 - y0), z0 + f*(z1 - z0)))in += L/n; }
    return in; }
  double Mass(int pdg){ const int a = std::abs(pdg);
    if(a == 2212)return 0.938272; if(a == 211)return 0.139570; if(a == 13)return 0.105658; if(a == 321)return 0.493677; if(a == 11)return 0.000511;
    if(a == 2112)return 0.939565; if(a == 130 || a == 310)return 0.497611; return 0; }
  bool Charged(int pdg){ const int a = std::abs(pdg); return a == 2212 || a == 211 || a == 13 || a == 321 || a == 11 || a == 3222 || a == 3112 || (a > 1000000000); }
}

int skim_kincoming(const char* input){
  using namespace ski;
  skim::SkimReader r(input);
  // cls: 0 QE, 1 producción en el vértice del haz, 2 producción en otro vértice
  // from: 0 es el haz, 1 hija directa del haz, 2 descendiente más lejano del haz, 3 otra raíz (pileup, cósmico)
  struct P { int cls, pdg, charged, startIn, from, reco, recoSlice, nSibVis; float lenAV, pEnd, bg, recoLen, ang; };
  std::vector<P> ps;
  long nSig = 0, skipped = 0;
  for(Long64_t e = 0; r.Next(e); e++){
    auto& ev = r.ev;
    for(size_t i = 0; i < ev.t_id->size(); i++){
      if((*ev.t_sigMu)[i] != 1)continue;
      nSig++;
      const int k = r.Parent(i); if(k < 0 || (*ev.t_pdg)[k] != 321){ skipped++; continue; }
      const int m = r.Parent(k); if(m < 0){ skipped++; continue; }
      const float kx = (*ev.t_x)[k], ky = (*ev.t_y)[k], kz = (*ev.t_z)[k];
      if(!InAV(kx, ky, kz))continue;
      P p{};
      const double c = (*ev.t_dxe)[m]*(*ev.t_dx)[k] + (*ev.t_dye)[m]*(*ev.t_dy)[k] + (*ev.t_dze)[m]*(*ev.t_dz)[k];
      p.ang = std::acos(std::max(-1., std::min(1., c)))*180/M_PI;
      if(p.ang <= 20)continue;
      p.pdg = (*ev.t_pdg)[m];
      p.cls = p.pdg == 321 ? 0 : (m == ev.beamIdx ? 1 : 2);
      p.charged = Charged(p.pdg);
      p.startIn = InAV((*ev.t_x)[m], (*ev.t_y)[m], (*ev.t_z)[m]);
      p.lenAV = LenInAV((*ev.t_x)[m], (*ev.t_y)[m], (*ev.t_z)[m], kx, ky, kz);
      p.pEnd = (*ev.t_pEnd)[m]; const double ms = Mass(p.pdg); p.bg = ms > 0 ? p.pEnd/ms : 99;
      if(m == ev.beamIdx)p.from = 0;
      else { const int g = r.Parent(m); if(g >= 0 && g == ev.beamIdx)p.from = 1;
        else { bool cut; const int root = r.Root(m, cut); p.from = (ev.beamIdx >= 0 && root == ev.beamIdx) ? 2 : 3; } }
      p.reco = (*ev.t_recoN)[m] > 0; p.recoLen = (*ev.t_recoLength)[m]; p.recoSlice = (*ev.t_recoInSlice)[m];
      // hermanas visibles de la K (misma madre, empiezan a < 0,5 cm del inicio de la K)
      for(size_t j = 0; j < ev.t_id->size(); j++){
        if((int)j == k || (*ev.t_parent)[j] != (*ev.t_id)[m])continue;
        if(skim::Dist((*ev.t_x)[j], (*ev.t_y)[j], (*ev.t_z)[j], kx, ky, kz) > 0.5)continue;
        const int pdg = (*ev.t_pdg)[j]; const double pp = (*ev.t_p)[j], mm = Mass(pdg), ke = std::sqrt(pp*pp + mm*mm) - mm;
        const int a = std::abs(pdg); if(a == 2112 || a == 12 || a == 14)continue;
        if((a == 2212 && ke > 0.020) || ((a == 211 || a == 13 || a == 321 || a == 11 || a == 22) && ke > 0.010) || (a > 1000000000 && ke > 0.030))p.nSibVis++;
      }
      ps.push_back(p);
    }
  }
  const char* cn[3] = {"QE (proyectil K+)", "producción, vértice del haz", "producción, otro vértice"};
  int nc[3] = {0, 0, 0}; for(auto& p : ps)nc[p.cls]++;
  printf("Signal muons %ld (sin K madre o K del haz: %ld). Vértice en el volumen activo y ángulo > 20: %zu = QE %d, producción haz %d, producción otra %d (QE %.1f %%)\n",
         nSig, skipped, ps.size(), nc[0], nc[1], nc[2], 100.*nc[0]/ps.size());
  auto frac = [&](int cl, std::function<bool(const P&)> f){ long a = 0; for(auto& p : ps)if(p.cls == cl && f(p))a++; return 100.*a/std::max(1, nc[cl]); };
  auto quant = [&](int cl, std::function<float(const P&)> f, double q, std::function<bool(const P&)> sel){ std::vector<float> v; for(auto& p : ps)if(p.cls == cl && sel(p))v.push_back(f(p));
    if(v.empty())return -1.f; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(q*v.size()))]; };
  auto all = [](const P&){ return true; };
  for(int cl = 0; cl < 3; cl++){
    printf("\n== %s: %d\n", cn[cl], nc[cl]);
    std::map<int, int> pm; for(auto& p : ps)if(p.cls == cl)pm[p.pdg]++;
    std::vector<std::pair<int, int>> pv(pm.begin(), pm.end()); std::sort(pv.begin(), pv.end(), [](auto& a, auto& b){ return a.second > b.second; });
    printf("  proyectil:"); for(size_t i = 0; i < std::min<size_t>(6, pv.size()); i++)printf(" %d %.1f %%", pv[i].first, 100.*pv[i].second/nc[cl]); printf("\n");
    printf("  cargado %.1f %%; empieza dentro del volumen activo %.1f %% (entra por una cara %.1f %%)\n", frac(cl, [](const P& p){ return p.charged; }),
           frac(cl, [](const P& p){ return p.startIn; }), frac(cl, [](const P& p){ return !p.startIn; }));
    printf("  de dónde viene: es el haz %.1f %%, hija directa del haz %.1f %%, más abajo en la cadena del haz %.1f %%, otra raíz %.1f %%\n",
           frac(cl, [](const P& p){ return p.from == 0; }), frac(cl, [](const P& p){ return p.from == 1; }), frac(cl, [](const P& p){ return p.from == 2; }), frac(cl, [](const P& p){ return p.from == 3; }));
    auto ch = [](const P& p){ return p.charged; };
    printf("  cargados: longitud en el volumen activo (cm) 16/50/84 %%: %.0f / %.0f / %.0f; > 5 cm %.1f %%\n", quant(cl, [](const P& p){ return p.lenAV; }, .16, ch),
           quant(cl, [](const P& p){ return p.lenAV; }, .5, ch), quant(cl, [](const P& p){ return p.lenAV; }, .84, ch), frac(cl, [](const P& p){ return p.charged && p.lenAV > 5; }));
    printf("  cargados: momento al llegar (GeV/c) 16/50/84 %%: %.2f / %.2f / %.2f; beta*gamma < 1,2 (dE/dx por encima del MIP) %.1f %%\n", quant(cl, [](const P& p){ return p.pEnd; }, .16, ch),
           quant(cl, [](const P& p){ return p.pEnd; }, .5, ch), quant(cl, [](const P& p){ return p.pEnd; }, .84, ch), frac(cl, [](const P& p){ return p.charged && p.bg < 1.2; }));
    printf("  reconstruido (algún objeto reco) %.1f %%; de los cargados con > 5 cm en el volumen activo: %.1f %%; en la beam slice %.1f %%\n",
           frac(cl, [](const P& p){ return p.reco; }), 100.*[&]{ long a = 0, b = 0; for(auto& p : ps)if(p.cls == cl && p.charged && p.lenAV > 5){ b++; a += p.reco; } return double(a)/std::max(1L, b); }(),
           frac(cl, [](const P& p){ return p.recoSlice > 0; }));
    printf("  hermanas visibles de la K: 0 %.1f %%, 1 %.1f %%, >= 2 %.1f %%\n", frac(cl, [](const P& p){ return p.nSibVis == 0; }), frac(cl, [](const P& p){ return p.nSibVis == 1; }), frac(cl, [](const P& p){ return p.nSibVis >= 2; }));
  }
  // techos de eficiencia y pureza del QE (la producción del vértice del haz se quita con farvtx en reco: se muestran con y sin ella)
  printf("\nTechos (información perfecta del proyectil). Eficiencia y pureza del QE sobre todas las uniones > 20 grados en el volumen activo:\n");
  printf("  %-62s | eff QE  | pureza QE\n", "corte");
  auto row = [&](const char* n, std::function<bool(const P&)> f){ long a = 0, b = 0; for(auto& p : ps)if(f(p))(p.cls == 0 ? a : b)++;
    printf("  %-62s | %5.1f %% | %5.1f %%\n", n, 100.*a/nc[0], 100.*a/std::max(1L, a + b)); };
  auto noBeam = [](const P& p){ return p.cls != 1 && p.from != 0; };
  auto vis = [](const P& p){ return p.charged && p.lenAV > 5; };
  row("ninguno", all);
  row("no vértice del haz", noBeam);
  row("no vértice del haz, proyectil cargado", [=](const P& p){ return noBeam(p) && p.charged; });
  row("no vértice del haz, proyectil cargado > 5 cm en el AV", [=](const P& p){ return noBeam(p) && vis(p); });
  row("... y empieza dentro del AV", [=](const P& p){ return noBeam(p) && vis(p) && p.startIn; });
  row("... y no es hija directa del haz", [=](const P& p){ return noBeam(p) && vis(p) && p.from != 1; });
  row("... y beta*gamma < 1,2", [=](const P& p){ return noBeam(p) && vis(p) && p.bg < 1.2; });
  row("... y <= 1 hermana visible", [=](const P& p){ return noBeam(p) && vis(p) && p.nSibVis <= 1; });
  row("... y proyectil reconstruido", [=](const P& p){ return noBeam(p) && vis(p) && p.reco; });
  row("... reconstruido y <= 1 hermana visible", [=](const P& p){ return noBeam(p) && vis(p) && p.reco && p.nSibVis <= 1; });
  row("no vértice del haz, <= 1 hermana visible (sin mirar el proyectil)", [=](const P& p){ return noBeam(p) && p.nSibVis <= 1; });
  return 0;
}
