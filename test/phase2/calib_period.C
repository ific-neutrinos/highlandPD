// Diferencia de la calibración de la carga entre periodos (14-dic-2026). Para cada árbol de calib_flat.C (datos de un periodo
// frente al MC de 6 GeV, el mismo en todos), datos / MC corregido con el modelo 2 de 6 GeV (calib_fit.C, calib/fitm2_ib*_par.txt),
// cociente de medianas de Q en tres zonas de rr: cuerpo (3-30 cm), subida de Bragg (1,5-3 cm) y zona topada (0,25-1,25 cm).
// Por theta_XZ, por |x| de la parada (deriva) y por run. Trazas con etiqueta de Bragg.
//   root -l -b -q 'test/phase2/calib_period.C+("calib/flat_3GeV.root", "calib")'
#include "calib_fit.C"
#include <fstream>
#include <sstream>
#include <map>

namespace cpe {
  bool ReadPar(const char* fn, std::vector<double>& p){ std::ifstream in(fn); std::string line;
    while(std::getline(in, line)){ if(line.empty() || line[0] == '#')continue; std::istringstream ss(line); int ib; ss >> ib; double v; p.clear(); while(ss >> v)p.push_back(v); return true; }
    return false; }
  double Med(std::vector<float> v){ if(v.size() < 30)return -1; std::nth_element(v.begin(), v.begin() + v.size()/2, v.end()); return v[v.size()/2]; }
  const int NZ = 3; const double kZ[NZ][2] = {{3, 30}, {1.5, 3}, {0.25, 1.25}};
  int Zone(double rr){ for(int z = 0; z < NZ; z++)if(rr >= kZ[z][0] && rr < kZ[z][1])return z; return -1; }
  const int NX = 6; const double kX[NX + 1] = {0, 30, 60, 100, 150, 220, 360};
  int XBin(double x){ const double a = std::fabs(x); for(int k = 0; k < NX; k++)if(a >= kX[k] && a < kX[k + 1])return k; return -1; }
}

void calib_period(const char* flat, const char* parDir, const char* dataScale = "", int nw = 2, int seed = 4357){
  using namespace cf; using namespace cpe;
  gModel = 2;
  std::vector<double> par[5];
  for(int b = 0; b < 5; b++)if(!ReadPar(Form("%s/fitm2_ib%d_par.txt", parDir, b), par[b])){ printf("falta par %d\n", b); return; }
  // escala de la carga de datos por run y deriva (calib_runscale.C), opcional
  std::map<int, std::vector<double>> rs; double xAn = 358;
  if(dataScale && dataScale[0]){ std::ifstream in(dataScale); std::string line;
    while(std::getline(in, line)){ const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
      std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
      if(key == "XANODE")ss >> xAn; else if(key == "RUN"){ int r; double a, b, dm; ss >> r >> a >> b >> dm; rs[r] = {a, b, dm}; } }
    printf("escala de datos de %s: %zu runs\n", dataScale, rs.size()); }
  auto DataScale = [&](int r, double x){ auto it = rs.find(r); if(it == rs.end())return 1.0; const double d = std::max((xAn - std::fabs(x))/xAn, it->second[2]);
    return std::exp(it->second[0] + it->second[1]*d); };
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg, run; Float_t rr, q, xstop;
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q); t->SetBranchAddress("xstop", &xstop); t->SetBranchAddress("run", &run);
  struct T0 { int s, ib, run; bool bragg; float ft, x; std::vector<Hit> h; };
  std::vector<T0> T; int cur = -1; TRandom3 rnd(seed);
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(trk != cur){ cur = trk; T0 a; a.s = s; a.ib = ib; a.run = run; a.bragg = bragg; a.x = xstop; a.ft = rnd.Gaus(0, 1); T.push_back(a); }
    if(q <= 0)continue;
    Hit h; h.rr = rr; h.q = q; h.g = rnd.Gaus(0, 1); h.x = q; h.r = -1; h.l = std::fabs(rnd.Gaus(0, 1)) - kHalfMed;
    T.back().h.push_back(h);
  }
  // Q de cada hit (datos: tal cual; MC: corregido), por zona, ángulo, |x| y run
  std::vector<float> V[2][5][NZ], VX[2][NX][NZ], VA[2][NZ];
  std::map<int, std::vector<float>> VR[NZ];
  long ntr[2] = {0, 0};
  for(auto& tr : T){
    if(!tr.bragg || tr.ib < 0 || tr.ib > 4)continue;
    std::vector<size_t> o(tr.h.size()); for(size_t i = 0; i < o.size(); i++)o[i] = i;
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b){ return tr.h[a].rr < tr.h[b].rr; });
    std::vector<Hit> h2; for(size_t i : o)h2.push_back(tr.h[i]); tr.h = h2;
    const int n = tr.h.size();
    for(int k = 0; k < n; k++){ std::vector<float> w; for(int j = std::max(0, k - nw); j <= std::min(n - 1, k + nw); j++)w.push_back(tr.h[j].q);
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); tr.h[k].x = w[w.size()/2]; }
    const int v = tr.s == 0 ? 0 : 1; ntr[v]++;
    gIb = tr.ib; const int xb = XBin(tr.x);
    for(const Hit& h : tr.h){
      const int z = Zone(h.rr); if(z < 0)continue;
      const float qv = v == 0 ? h.q/DataScale(tr.run, tr.x) : Corr(par[tr.ib].data(), h, tr.ft);
      V[v][tr.ib][z].push_back(qv); VA[v][z].push_back(qv);
      if(xb >= 0)VX[v][xb][z].push_back(qv);
      if(v == 0)VR[z][tr.run].push_back(qv);
    }
  }
  printf("%s: trazas con etiqueta de Bragg: datos %ld, MC %ld\n", flat, ntr[0], ntr[1]);
  const char* kZn[NZ] = {"cuerpo 3-30", "subida 1,5-3", "topada 0,25-1,25"};
  printf("  datos/MC(modelo 2 de 6 GeV), mediana de Q     %-16s %-16s %-16s\n", kZn[0], kZn[1], kZn[2]);
  printf("  todos los ángulos                          "); for(int z = 0; z < NZ; z++)printf(" %6.3f          ", Med(VA[0][z])/Med(VA[1][z])); printf("\n");
  const char* kAng[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"};
  for(int b = 0; b < 5; b++){ printf("  theta_XZ %-6s                            ", kAng[b]); for(int z = 0; z < NZ; z++)printf(" %6.3f (%6zu) ", Med(V[0][b][z])/Med(V[1][b][z]), V[0][b][z].size()); printf("\n"); }
  for(int k = 0; k < NX; k++){ printf("  |x| %3.0f-%3.0f cm                              ", kX[k], kX[k + 1]);
    for(int z = 0; z < NZ; z++){ const double a = Med(VX[0][k][z]), m = Med(VX[1][k][z]); printf(" %6.3f (%6zu) ", a > 0 && m > 0 ? a/m : -1, VX[0][k][z].size()); } printf("\n"); }
  printf("  por run (MC: todos)\n");
  for(auto& kv : VR[0]){ if(kv.second.size() < 2000)continue; printf("    run %5d                                 ", kv.first);
    for(int z = 0; z < NZ; z++){ const double a = Med(VR[z][kv.first]); printf(" %6.3f (%6zu) ", a > 0 ? a/Med(VA[1][z]) : -1, VR[z][kv.first].size()); } printf("\n"); }
}
