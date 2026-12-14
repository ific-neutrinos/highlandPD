// 14-dic-2026: efecto de la corrección del MC (d01i sin corregir -> d01k) candidato a candidato (mismos eventos del MC,
// emparejados por run, subrun, evt e índice del candidato), en función del valor sin corregir: mediana de k_dedx_k/k_dedx_i
// y de as_mean5_cal (k/i) por intervalos. Protones limpios (selección en la d01i, como cmp_corr_pass.C).
//   root -l -b -q 'kd_matched.C+("mc/xs_v100to105d01i.root","mc/xs_v100to105d01k.root")'
#include "TFile.h"
#include "TTree.h"
#include <map>
#include <vector>
#include <tuple>
#include <algorithm>
#include <cstdio>
#include <cmath>
namespace kdm { const int N = 1000;
struct Row { Int_t run, sub, evt, nc, hs, pop[N], lev[N], sv[N], nd[N], dns[N], shw[N], kit[N], asn5[N];
  Float_t fs[N], fa[N], c2p[N], tmb[N], stp[N][3], kd[N], kl[N], asc5[N], qst[N], ds[N]; };
void Bind(TTree* t, Row& r){
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("run", &r.run); I("subrun", &r.sub); I("evt", &r.evt); I("ncand", &r.nc); I("hasslice", &r.hs); I("cand_pop", r.pop);
  I("cand_level", r.lev); I("cand_savemode", r.sv); I("cand_ndau", r.nd); I("cand_dau_nearstop", r.dns); I("cand_isshower", r.shw);
  I("cand_k_istrack", r.kit); I("cand_as_n5", r.asn5); I("cand_faces_stop", r.fs); I("cand_faces_start", r.fa); I("cand_chi2p", r.c2p);
  I("cand_trmean_body", r.tmb); I("cand_stop", r.stp); I("cand_k_dedx", r.kd); I("cand_k_length", r.kl); I("cand_as_charge5", r.asc5);
  I("cand_qcal_start", r.qst); I("cand_dedx_stop", r.ds); }
double Med(std::vector<double> v){ if(v.empty())return 0; std::nth_element(v.begin(), v.begin() + v.size()/2, v.end()); return v[v.size()/2]; }
}
int kd_matched(const char* fi, const char* fk){
  using namespace kdm;
  TFile a(fi), b(fk); TTree* ti = (TTree*)a.Get("ana"); TTree* tk = (TTree*)b.Get("ana");
  static Row ri, rk; Bind(ti, ri); Bind(tk, rk);
  std::map<std::tuple<int,int,int>, Long64_t> idx;
  for(Long64_t e = 0; e < tk->GetEntries(); e++){ tk->GetEntry(e); idx[std::make_tuple(rk.run, rk.sub, rk.evt)] = e; }
  const int NB = 9; const double ed[NB+1] = {0, 2, 4, 6, 8, 10, 12, 15, 20, 1e9};
  std::vector<double> rk_[NB], rkL[NB], ra[6], rds[NB]; double nIn = 0, nM = 0;
  const double ea[7] = {0, 40, 60, 80, 100, 150, 1e9};
  for(Long64_t e = 0; e < ti->GetEntries(); e++){
    ti->GetEntry(e);
    auto it = idx.find(std::make_tuple(ri.run, ri.sub, ri.evt)); if(it == idx.end())continue;
    tk->GetEntry(it->second); if(rk.nc != ri.nc)continue;
    for(int j = 0; j < std::min(ri.nc, N); j++){
      if(ri.lev[j] < 1 || ri.sv[j] != 2 || std::min(ri.fs[j], ri.fa[j]) <= 10)continue;
      const double gap = ri.stp[j][2] < -900 ? 1e9 : std::min(std::abs(ri.stp[j][2] - 230.), std::abs(ri.stp[j][2] - 462.));
      if(!(ri.pop[j] == 0 && ri.hs && gap >= 10 && ri.nd[j] == 0 && ri.dns[j] == 0 && ri.tmb[j] > 3.0 && ri.c2p[j] >= 0 && ri.c2p[j] < 10 && ri.shw[j] == 0))continue;
      nIn++;
      if(std::abs(rk.stp[j][2] - ri.stp[j][2]) > 0.01)continue;   // mismo candidato
      nM++;
      if(ri.kd[j] > 0 && rk.kd[j] > 0){ for(int k = 0; k < NB; k++)if(ri.kd[j] >= ed[k] && ri.kd[j] < ed[k+1]){ rk_[k].push_back(rk.kd[j]/ri.kd[j]); if(ri.kl[j] > 20)rkL[k].push_back(rk.kd[j]/ri.kd[j]); } }
      if(ri.ds[j] > 0 && rk.ds[j] > 0){ for(int k = 0; k < NB; k++)if(ri.ds[j] >= ed[k] && ri.ds[j] < ed[k+1])rds[k].push_back(rk.ds[j]/ri.ds[j]); }
      if(ri.asn5[j] > 0 && rk.asn5[j] > 0 && ri.qst[j] > 0 && rk.qst[j] > 0){
        const double ai = ri.qst[j]*ri.asc5[j]/ri.asn5[j], ak = rk.qst[j]*rk.asc5[j]/rk.asn5[j];
        for(int k = 0; k < 6; k++)if(ai >= ea[k] && ai < ea[k+1])ra[k].push_back(ak/ai); }
    }
  }
  printf("protones limpios (selección d01i): %.0f, emparejados %.0f\n", nIn, nM);
  printf("k_dedx sin corregir   n    mediana k/i   (solo L>20: n, mediana)\n");
  for(int k = 0; k < NB; k++)printf("  [%4.0f,%4.0f)  %7zu   %.3f        %6zu  %.3f\n", ed[k], std::min(ed[k+1], 99.), rk_[k].size(), Med(rk_[k]), rkL[k].size(), Med(rkL[k]));
  printf("dedx_stop (primero)   n    mediana segundo/primero\n");
  for(int k = 0; k < NB; k++)printf("  [%4.0f,%4.0f)  %7zu   %.3f\n", ed[k], std::min(ed[k+1], 99.), rds[k].size(), Med(rds[k]));
  printf("as_mean5_cal sin corregir   n    mediana k/i\n");
  for(int k = 0; k < 6; k++)printf("  [%4.0f,%4.0f)  %7zu   %.3f\n", ea[k], std::min(ea[k+1], 999.), ra[k].size(), Med(ra[k]));
  return 0;
}
