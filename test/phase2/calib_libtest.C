// Prueba de dEdxMCCorrection (MODEL 2) frente a calib_fit.C (14-dic-2026). Tres volcados de dump_stopping_hits.C con los mismos
// minitrees de MC: sin corregir (raw), con la tabla nominal (nom) y con una tabla sin fluctuaciones (det: TRKSMEAR 0,
// HITSCALE 0, SKEW 0; mismos parámetros deterministas).
//  (1) det: factor por hit de la librería dQdx_det/dQdx_raw frente a A(X) Sat(A X) de la macro, con X = mediana de los +-2 vecinos
//      calculada aquí con las cargas de raw; el intervalo de ángulo de la traza es el que mejor casa (debe casar exactamente).
//      También el dE/dx: librería (E local) frente a FData(Q') de la macro (E fijo).
//  (2) nom: cuantiles por rodaja de rr de la Q corregida por la librería frente a los de la macro aplicada a raw con números
//      aleatorios propios (comparación estadística).
//   root -l -b -q 'test/phase2/calib_libtest.C+("raw.root", "det.root", "nom.root", "calib")'
#include "calib_fit.C"
#include <map>
#include <tuple>
#include <fstream>
#include <sstream>

namespace clt {
  struct Trk { int run, sub, evt; float len; std::vector<float>* dqdx; std::vector<float>* dedx; std::vector<float>* rrs; };
  typedef std::tuple<int,int,int,int> Key;
  Key MakeKey(int r, int s, int e, float l){ return Key(r, s, e, (int)std::lround(l*100)); }
  bool ReadPar(const char* fn, std::vector<double>& p){ std::ifstream in(fn); std::string line;
    while(std::getline(in, line)){ if(line.empty() || line[0] == '#')continue; std::istringstream ss(line); int ib; ss >> ib; double v; p.clear(); while(ss >> v)p.push_back(v); return true; }
    return false; }
  struct Dump {
    TFile* f; TTree* t; Int_t run, sub, evt; Float_t len; std::vector<float> *dqdx = 0, *dedx = 0, *rrs = 0;
    std::map<Key, Long64_t> idx;
    Dump(const char* fn){ f = TFile::Open(fn); t = (TTree*)f->Get("trk");
      t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt); t->SetBranchAddress("length", &len);
      t->SetBranchAddress("dqdx", &dqdx); t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("rr_stop", &rrs);
      for(Long64_t i = 0; i < t->GetEntries(); i++){ t->GetEntry(i); Key k = MakeKey(run, sub, evt, len); if(idx.count(k))idx[k] = -1; else idx[k] = i; } }
  };
}

void calib_libtest(const char* fraw, const char* fdet, const char* fnom, const char* parDir, int seed = 777, const char* prefix = "fitm2"){
  using namespace cf; using namespace clt;
  gModel = 2;
  std::vector<double> par[5];
  for(int b = 0; b < 5; b++)if(!ReadPar(Form("%s/%s_ib%d_par.txt", parDir, prefix, b), par[b])){ printf("falta par %d\n", b); return; }
  Dump R(fraw), D(fdet), N(fnom);
  printf("trazas: raw %lld, det %lld, nom %lld\n", R.t->GetEntries(), D.t->GetEntries(), N.t->GetEntries());
  const double kC = 1.0156e-3;
  long nTrk = 0, nTrkOK = 0, nHit = 0, nBad = 0, nAmb = 0; double maxDev = 0; int ibCount[5] = {0};
  std::vector<double> eRat;   // dE/dx librería / FData(Q') macro
  // para (2)
  const int NR = kRR.size() - 1;
  std::vector<std::vector<float>> QL(NR), QM(NR);
  TRandom3 rnd(seed);
  for(auto& kv : R.idx){
    if(kv.second < 0)continue;
    auto itD = D.idx.find(kv.first), itN = N.idx.find(kv.first);
    if(itD == D.idx.end() || itD->second < 0)continue;
    R.t->GetEntry(kv.second); D.t->GetEntry(itD->second);
    const size_t nh = R.dqdx->size(); if(D.dqdx->size() != nh)continue;
    // vecinos con las cargas sin corregir, ordenados por rr (como la librería)
    std::vector<size_t> o; for(size_t i = 0; i < nh; i++)if((*R.dqdx)[i] > 0)o.push_back(i);
    std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b){ return (*R.rrs)[a] < (*R.rrs)[b]; });
    std::vector<double> X(nh, -1), Q(nh, -1);
    for(size_t i = 0; i < nh; i++)Q[i] = (*R.dqdx)[i]/kC*1e-4;
    const int n = o.size();
    for(int k = 0; k < n; k++){ std::vector<double> w; for(int j = std::max(0, k - 2); j <= std::min(n - 1, k + 2); j++)w.push_back(Q[o[j]]);
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); X[o[k]] = w[w.size()/2]; }
    // intervalo que mejor casa
    int best = -1; double bestDev = 1e9; int nMatch = 0;
    for(int b = 0; b < 5; b++){
      gIb = b; double dev = 0;
      for(size_t i : o){ const double fl = (*D.dqdx)[i]/(*R.dqdx)[i];
        const double fm = A(par[b].data(), X[i])*Sat(A(par[b].data(), X[i])*X[i], par[b][1], par[b][2]);
        dev = std::max(dev, std::fabs(fl/fm - 1)); }
      if(dev < 1e-4)nMatch++;
      if(dev < bestDev){ bestDev = dev; best = b; }
    }
    nTrk++; if(n == 0)continue;
    if(bestDev < 1e-4)nTrkOK++; if(nMatch > 1)nAmb++;
    maxDev = std::max(maxDev, bestDev); ibCount[best]++;
    for(size_t i : o){ nHit++; const double fl = (*D.dqdx)[i]/(*R.dqdx)[i];
      if((*D.dedx)[i] > 0 && (*D.dedx)[i] < 1000 && (*R.dedx)[i] > 0 && (*R.dedx)[i] < 1000)eRat.push_back((*D.dedx)[i]/FData(Q[i]*fl)); }
    if(bestDev >= 1e-4 && nBad++ < 5)printf("  traza sin casar: run %d evt %d, n %d, mejor ib %d, desviación %.2e\n", R.run, R.evt, n, best, bestDev);
    // (2) estadística: librería (nom) frente a la macro con números propios, en el intervalo hallado
    if(itN == N.idx.end() || itN->second < 0)continue;
    N.t->GetEntry(itN->second); if(N.dqdx->size() != nh)continue;
    gIb = best; const float ft = rnd.Gaus(0, 1);
    for(size_t i : o){
      const int r = Bin(kRR, (*R.rrs)[i]); if(r < 0)continue;
      QL[r].push_back((*N.dqdx)[i]/kC*1e-4);
      Hit h; h.rr = (*R.rrs)[i]; h.q = Q[i]; h.x = X[i]; h.g = rnd.Gaus(0, 1); h.l = std::fabs(rnd.Gaus(0, 1)) - kHalfMed; h.r = -1;
      QM[r].push_back(Corr(par[best].data(), h, ft));
    }
  }
  printf("(1) determinista: %ld trazas emparejadas; con hits, casan al 1e-4 con un intervalo: %ld; ambiguas: %ld; desviación máxima %.2e; hits %ld\n",
         nTrk, nTrkOK, nAmb, maxDev, nHit);
  printf("    intervalos:"); for(int b = 0; b < 5; b++)printf(" %d", ibCount[b]); printf("\n");
  std::sort(eRat.begin(), eRat.end());
  if(!eRat.empty())printf("    dE/dx librería (E local) / FData(Q') (E = 0,525): p1 %.4f p16 %.4f mediana %.4f p84 %.4f p99 %.4f (%zu hits)\n",
                          eRat[eRat.size()/100], eRat[eRat.size()*16/100], eRat[eRat.size()/2], eRat[eRat.size()*84/100], eRat[eRat.size()*99/100], eRat.size());
  printf("(2) estadística, Q por rodaja de rr: librería (nom) / macro\n  rr        n     p10    p25    p50    p75    p90    p95   media\n");
  for(int r = 0; r < NR; r++){
    if(QL[r].size() < 100)continue;
    printf("  %5.2f-%5.2f %6zu", kRR[r], kRR[r + 1], QL[r].size());
    for(double p : {0.10, 0.25, 0.50, 0.75, 0.90, 0.95})printf(" %.3f", Quant(QL[r], p)/Quant(QM[r], p));
    double a = 0, b = 0; for(float x : QL[r])a += x; for(float x : QM[r])b += x; printf("  %.3f\n", a/b);
  }
}
