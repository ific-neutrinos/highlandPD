// Smearing coherente por traza (TRKSMEAR) con el modelo 2 (14-dic-2026). Por traza (etiqueta de Bragg, cuerpo rr 5-30 cm),
// cociente de cada hit a la mediana de su rodaja de rr en su muestra e intervalo (Q/Q_ref(rr)); dos mitades de la traza
// (rr 5-15 y 15-30); la covarianza de las medias de las dos mitades entre trazas mide la escala común a toda la traza (lo que
// fluctúa hit a hit, o localmente con la densidad de los vecinos, no entra). TRKSMEAR^2 = cov(datos) - cov(MC modelo 2 sin
// smearing por traza). Datos con la escala por run y deriva (dataChargeScale.dat).
//   root -l -b -q 'test/phase2/calib_trksmear.C+("calib/flat.root", "calib", "calib/dataChargeScale.dat")'
#include "calib_fit.C"
#include <fstream>
#include <sstream>
#include <map>

namespace cts {
  bool ReadPar(const char* fn, std::vector<double>& p){ std::ifstream in(fn); std::string line;
    while(std::getline(in, line)){ if(line.empty() || line[0] == '#')continue; std::istringstream ss(line); int ib; ss >> ib; double v; p.clear(); while(ss >> v)p.push_back(v); return true; }
    return false; }
  const std::vector<double> kB = {5, 6, 7, 8, 10, 12, 15, 20, 25, 30};
}

void calib_trksmear(const char* flat, const char* parDir, const char* dataScale = "", const char* trkSmear = "", int nw = 2, int seed = 4357, int nBoot = 20){
  using namespace cf; using namespace cts;
  if(trkSmear && trkSmear[0]){ TObjArray* a = TString(trkSmear).Tokenize(","); for(int i = 0; i < 5 && i < a->GetEntries(); i++)kTrk[i] = ((TObjString*)a->At(i))->GetString().Atof(); delete a; }
  printf("smearing por traza del modelo: %.4f %.4f %.4f %.4f %.4f\n", kTrk[0], kTrk[1], kTrk[2], kTrk[3], kTrk[4]);
  gModel = 2;
  std::vector<double> par[5];
  for(int b = 0; b < 5; b++)if(!ReadPar(Form("%s/fitm2_ib%d_par.txt", parDir, b), par[b])){ printf("falta par %d\n", b); return; }
  std::map<int, std::vector<double>> rs; double xAn = 358;
  if(dataScale && dataScale[0]){ std::ifstream in(dataScale); std::string line;
    while(std::getline(in, line)){ const size_t c = line.find('#'); if(c != std::string::npos)line = line.substr(0, c);
      std::istringstream ss(line); std::string key; if(!(ss >> key))continue;
      if(key == "XANODE")ss >> xAn; else if(key == "RUN"){ int r; double a, b, dm; ss >> r >> a >> b >> dm; rs[r] = {a, b, dm}; } } }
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
  for(auto& tr : T){
    std::vector<size_t> o(tr.h.size()); for(size_t i = 0; i < o.size(); i++)o[i] = i;
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b){ return tr.h[a].rr < tr.h[b].rr; });
    std::vector<Hit> h2; for(size_t i : o)h2.push_back(tr.h[i]); tr.h = h2;
    const int n = tr.h.size();
    for(int k = 0; k < n; k++){ std::vector<float> w; for(int j = std::max(0, k - nw); j <= std::min(n - 1, k + nw); j++)w.push_back(tr.h[j].q);
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); tr.h[k].x = w[w.size()/2]; }
  }
  const int NV = 6; const char* kV[NV] = {"datos", "MC sin corregir", "MC modelo 2", "MC m2 sin traza", "MC m2 solo determinista", "MC escala 1,03"};
  const char* kAng[5] = {"0-15", "15-30", "30-45", "45-60", "60-90"};
  printf("ib     sqrt(cov) de las dos mitades (relativa)                         TRKSMEAR medido  (tabla)\n");
  const double kTab[5] = {kTrk[0], kTrk[1], kTrk[2], kTrk[3], kTrk[4]};
  for(int b = 0; b < 5; b++){
    gIb = b; double cv[NV], ce[NV];
    for(int v = 0; v < NV; v++){
      // Q por hit de la versión, y la referencia por rodaja (mediana de la muestra)
      std::vector<const T0*> tr; std::vector<std::vector<std::pair<int,double>>> hq;
      std::vector<std::vector<float>> slice(kB.size() - 1);
      for(auto& x : T){
        if(x.ib != b || !x.bragg || (v == 0) != (x.s == 0))continue;
        std::vector<std::pair<int,double>> hh;
        for(const Hit& h : x.h){ const int r = Bin(kB, h.rr); if(r < 0)continue;
          std::vector<double> pp = par[b]; if(v == 4){ pp[3] = 0; pp[4] = 0; }
          const double qv = v == 0 ? h.q/DataScale(x.run, x.x) : v == 1 ? h.q : v == 5 ? 1.03*h.q : Corr(pp.data(), h, v >= 3 ? 0.f : x.ft);
          hh.push_back(std::make_pair(r, qv)); slice[r].push_back(qv); }
        tr.push_back(&x); hq.push_back(hh);
      }
      std::vector<double> ref(slice.size()); for(size_t r = 0; r < slice.size(); r++)ref[r] = slice[r].size() > 50 ? Quant(slice[r], 0.5) : -1;
      // mediana de cada mitad (robusta frente a la cola de Landau)
      std::vector<double> m1, m2;
      for(auto& hh : hq){ std::vector<float> a1, a2;
        for(auto& p : hh){ if(ref[p.first] <= 0)continue; const double y = p.second/ref[p.first]; (kB[p.first] < 15 ? a1 : a2).push_back(y); }
        if(a1.size() >= 5 && a2.size() >= 5){ m1.push_back(Quant(a1, 0.5)); m2.push_back(Quant(a2, 0.5)); } }
      // parte coherente robusta: var(suma/2) - var(diferencia/2) = cov, con anchuras robustas (semi 16-84 %); sin las trazas atípicas
      auto Cov = [&](const std::vector<size_t>& idx){ std::vector<float> S, D; for(size_t i : idx){ S.push_back(0.5*(m1[i] + m2[i])); D.push_back(0.5*(m1[i] - m2[i])); }
        std::vector<float> S2 = S, D2 = D; const double ws = 0.5*(Quant(S, 0.84) - Quant(S2, 0.16)), wd = 0.5*(Quant(D, 0.84) - Quant(D2, 0.16)); return ws*ws - wd*wd; };
      std::vector<size_t> all(m1.size()); for(size_t i = 0; i < all.size(); i++)all[i] = i;
      cv[v] = Cov(all);
      TRandom3 rb(99); double sb = 0, sb2 = 0;
      for(int k = 0; k < nBoot; k++){ std::vector<size_t> idx(m1.size()); for(auto& i : idx)i = rb.Integer(m1.size()); const double c = Cov(idx); sb += c; sb2 += c*c; }
      ce[v] = std::sqrt(std::max(0., sb2/nBoot - sb*sb/nBoot/nBoot));
    }
    const double d = cv[0] - cv[3], de = std::hypot(ce[0], ce[3]);
    printf("%-6s", kAng[b]); for(int v = 0; v < NV; v++)printf(" %s %.4f", v == 0 ? "d" : v == 1 ? "mc" : v == 2 ? "m2" : v == 3 ? "m2-0" : v == 4 ? "det" : "x1.03", std::sqrt(std::max(0., cv[v])));
    printf("   %.4f +- %.4f  (%.3f)\n", d > 0 ? std::sqrt(d) : -std::sqrt(-d), d > 0 ? de/(2*std::sqrt(d)) : 0, kTab[b]);
  }
}
