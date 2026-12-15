// Sistemático de los pesos del haz en la medida B (15-dic-2026): combina los toys de measB_data.C (beamW = 2, toyOut) de
// las tres energías. Cada línea del fichero: p_nom, especie (0 pi, 1 K), toy, datos/MC, Y datos, Y MC. El toy t es el mismo
// conjunto de variaciones en las tres pasadas (misma semilla de highland), así que los cocientes dobles se forman toy a toy y
// llevan las correlaciones por construcción.
//   root -l -b -q 'test/phase2/measB_beamsyst.C("measB_beamtoys_d01l.txt")'
#include <cstdio>
#include <cmath>
#include <map>
#include <vector>
#include <utility>

void measB_beamsyst(const char* file, int species = 0){
  FILE* f = fopen(file, "r"); if(!f){ printf("ERROR: no se puede abrir %s\n", file); return; }
  std::map<int, std::map<int, double>> r;   // [p_nom][toy] = datos/MC
  double pn, x, yd, ym; int s, t;
  while(fscanf(f, "%lf %d %d %lf %lf %lf", &pn, &s, &t, &x, &yd, &ym) == 6)if(s == species)r[(int)std::lround(pn)][t] = x;
  fclose(f);
  auto MS = [](const std::vector<double>& v, double& m, double& e){ m = 0; for(double a : v)m += a; m /= std::max<size_t>(1, v.size());
    e = 0; for(double a : v)e += (a - m)*(a - m); e = std::sqrt(e/std::max<size_t>(1, v.size() - 1)); };
  printf("Pesos del haz, especie %d, %s\n", species, file);
  for(auto& kv : r){ std::vector<double> v; for(auto& q : kv.second)v.push_back(q.second); double m, e; MS(v, m, e);
    printf("  %d GeV: %zu toys, datos/MC media %.4f, dispersión %.4f (%.2f %%)\n", kv.first, v.size(), m, e, 100*e/m); }
  for(int p : {6, 7}){
    if(!r.count(p) || !r.count(3))continue;
    std::vector<double> v; for(auto& q : r[p])if(r[3].count(q.first))v.push_back(q.second/r[3][q.first]);
    double m, e; MS(v, m, e);
    printf("  cociente doble %d/3: %zu toys, media %.4f, dispersión %.4f (%.2f %%)\n", p, v.size(), m, e, 100*e/m);
  }
}
