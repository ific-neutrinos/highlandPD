// ¿Por qué dedx_stop (media del dE/dx a rr < 5 cm) es más estrecho en datos que en el MC? (14-dic-2026). Árbol de calib_flat.C,
// trazas con etiqueta de Bragg (la parada es de un protón), por intervalo de theta_XZ. Versiones: datos, MC sin corregir, MC con el
// modelo 2 completo y el modelo 2 sin smearing por traza / sin fluctuaciones por hit (para ver qué aporta cada término).
// Por traza: S5 = dedx_stop; S_lo = media a rr < 1,5 cm (zona topada en datos); S_hi = media a rr 1,5-5; n5 = hits a rr < 5;
// rr0 = rr del primer hit (dónde empieza la calorimetría); B = mediana de Q a rr 5-30 (escala de la traza, cuerpo).
// Se dan mediana y anchura robusta (p84 - p16)/2 de cada una, y la correlación de S_hi con B (coherencia de la escala por traza).
//   root -l -b -q 'test/phase2/calib_dedxstop.C+("calib/flat.root", "calib")'
#include "calib_fit.C"
#include <fstream>
#include <sstream>

namespace cds {
  bool ReadPar(const char* fn, std::vector<double>& p){ std::ifstream in(fn); std::string line;
    while(std::getline(in, line)){ if(line.empty() || line[0] == '#')continue; std::istringstream ss(line); int ib; ss >> ib; double v; p.clear(); while(ss >> v)p.push_back(v); return true; }
    return false; }
  double Q(std::vector<double> v, double p){ if(v.empty())return -1; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(p*v.size()))]; }
  double Corrl(const std::vector<double>& a, const std::vector<double>& b){ double sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0; const size_t n = a.size();
    for(size_t i = 0; i < n; i++){ sa += a[i]; sb += b[i]; saa += a[i]*a[i]; sbb += b[i]*b[i]; sab += a[i]*b[i]; }
    const double va = saa/n - sa*sa/n/n, vb = sbb/n - sb*sb/n/n; return (sab/n - sa*sb/n/n)/std::sqrt(va*vb); }
}

void calib_dedxstop(const char* flat, const char* parDir, int braggOnly = 1, int nw = 2, int seed = 4357){
  using namespace cf; using namespace cds;
  gModel = 2;
  std::vector<double> par[5];
  for(int b = 0; b < 5; b++)if(!ReadPar(Form("%s/fitm2_ib%d_par.txt", parDir, b), par[b])){ printf("falta par %d\n", b); return; }
  TFile f(flat); TTree* t = (TTree*)f.Get("hits");
  Int_t s, trk, ib, bragg; Float_t rr, q, dedx;
  t->SetBranchAddress("s", &s); t->SetBranchAddress("trk", &trk); t->SetBranchAddress("ib", &ib); t->SetBranchAddress("bragg", &bragg);
  t->SetBranchAddress("rr", &rr); t->SetBranchAddress("q", &q); t->SetBranchAddress("dedx", &dedx);
  struct T0 { int s, ib; bool bragg; float ft; std::vector<Hit> h; std::vector<bool> good; };
  std::vector<T0> T; int cur = -1; TRandom3 rnd(seed);
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    if(trk != cur){ cur = trk; T0 x; x.s = s; x.ib = ib; x.bragg = bragg; x.ft = rnd.Gaus(0, 1); T.push_back(x); }
    if(q <= 0)continue;
    Hit h; h.rr = rr; h.q = q; h.g = rnd.Gaus(0, 1); h.x = q; h.r = -1; h.l = std::fabs(rnd.Gaus(0, 1)) - kHalfMed;
    T.back().h.push_back(h); T.back().good.push_back(dedx > 0 && dedx <= 100 && rr >= 0);
  }
  for(auto& tr : T){
    std::vector<size_t> o(tr.h.size()); for(size_t i = 0; i < o.size(); i++)o[i] = i;
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b){ return tr.h[a].rr < tr.h[b].rr; });
    std::vector<Hit> h2; std::vector<bool> g2; for(size_t i : o){ h2.push_back(tr.h[i]); g2.push_back(tr.good[i]); } tr.h = h2; tr.good = g2;
    const int n = tr.h.size();
    for(int k = 0; k < n; k++){ std::vector<float> w; for(int j = std::max(0, k - nw); j <= std::min(n - 1, k + nw); j++)w.push_back(tr.h[j].q);
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); tr.h[k].x = w[w.size()/2]; }
  }
  const int NV = 7; const char* kV[NV] = {"datos", "MC sin corregir", "MC modelo 2", "MC m2 sin traza", "MC m2 sin hit", "MC m2 sin satur.", "MC m2 sat. Q hit"};
  const char* kAng[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"};
  for(int b = 0; b < 5; b++){
    printf("\n=== theta_XZ %s (%s)\n", kAng[b], braggOnly ? "trazas con etiqueta de Bragg" : "todas las trazas");
    printf("  %-16s %6s | %-13s | %-13s | %-13s | %-11s | %-11s | %-13s | corr(S_hi,B) corr(S_lo,S_hi)\n", "", "trazas", "S5 med/anch", "S_lo med/anch", "S_hi med/anch", "n5 med/anch", "rr0 med/anch", "B med/anch");
    for(int v = 0; v < NV; v++){
      std::vector<double> S5, Slo, Shi, N5, R0, B, Shi2, B2, Lo3, Hi3;
      gIb = b; std::vector<double> p = par[b];
      if(v == 4){ p[3] = 0; p[4] = 0; }
      if(v == 5)p[1] = 1e9;
      for(auto& tr : T){
        if(tr.ib != b || (braggOnly && !tr.bragg) || (v == 0) != (tr.s == 0))continue;
        const float ft = v == 3 ? 0.f : tr.ft;
        double s5 = 0, slo = 0, shi = 0; int n5 = 0, nlo = 0, nhi = 0; double r0 = 1e9; std::vector<double> body;
        for(size_t k = 0; k < tr.h.size(); k++){
          if(!tr.good[k])continue; const Hit& h = tr.h[k];
          Hit hh = h; if(v == 6)hh.x = h.q;   // saturación con la carga del propio hit en vez de la densidad local
          const double qv = v <= 1 ? h.q : Corr(p.data(), hh, ft);
          const double e = FData(qv);
          r0 = std::min(r0, (double)h.rr);
          if(h.rr < 5){ s5 += e; n5++; if(h.rr < 1.5){ slo += e; nlo++; } else { shi += e; nhi++; } }
          else if(h.rr < 30)body.push_back(qv);
        }
        if(n5 == 0)continue;
        S5.push_back(s5/n5); N5.push_back(n5); R0.push_back(r0);
        if(nlo)Slo.push_back(slo/nlo);
        if(nlo && nhi){ Lo3.push_back(slo/nlo); Hi3.push_back(shi/nhi); }
        if(nhi){ Shi.push_back(shi/nhi); if(body.size() >= 5){ Shi2.push_back(shi/nhi); B2.push_back(Q(body, 0.5)); } }
        if(body.size() >= 5)B.push_back(Q(body, 0.5));
      }
      auto MW = [](const std::vector<double>& x){ return std::make_pair(Q(x, 0.5), 0.5*(Q(x, 0.84) - Q(x, 0.16))); };
      auto a = MW(S5), c = MW(Slo), d = MW(Shi), e = MW(N5), g = MW(R0), h = MW(B);
      printf("  %-16s %6zu | %5.2f / %5.2f | %5.2f / %5.2f | %5.2f / %5.2f | %4.1f / %4.1f | %4.2f / %4.2f | %5.2f / %5.2f | %.3f %.3f\n",
             kV[v], S5.size(), a.first, a.second, c.first, c.second, d.first, d.second, e.first, e.second, g.first, g.second, h.first, h.second, Corrl(Shi2, B2), Corrl(Lo3, Hi3));
    }
  }
}
