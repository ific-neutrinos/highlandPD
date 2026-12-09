// Escala de MIP datos/MC por periodo (3, 6, 7 GeV) y por run, con muones cósmicos que paran con T0 (9-dic-2026).
// Pregunta: ¿las diferencias datos/MC del BDT entre momentos son variaciones de la calibración por run/periodo (como la
// vida media)? Estimador: dedx_stop (dE/dx medio de los últimos 5 cm) normalizado a la mediana del MC del mismo intervalo de
// theta_XZ (y de |x| de la parada, para la dependencia con la deriva). MC de referencia: 6 GeV d01i (los cósmicos no
// dependen del momento del haz). Selección de cosmic_anchor_t0.C (pop 1, clearcosmic, chi2_mu < 20, level >= 1, guardado
// completo, caras > 10 cm, T0), en las dos mitades del TPC.
//   root -l -b -q 'test/phase2/cosmic_mip_runs.C+("mc/xs_v101d01_d01i.root,...", "data/xs_data_3GeV_d01i.root", "data/xs_data_6GeV_d01i.root", "data/xs_data_7GeV_d01i.root")'
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

namespace cmr {
  const double kAB[6] = {0, 15, 30, 45, 60, 90};
  const double kXB[6] = {0, 50, 100, 150, 200, 360};
  struct Hit { int run; double v, ax, x; int ib, ix; };
  double Median(std::vector<double> v){ if(v.empty())return -1; std::sort(v.begin(), v.end()); return v[v.size()/2]; }
  double MedErr(std::vector<double> v){ if(v.size() < 10)return 0; std::sort(v.begin(), v.end());
    const double s = 0.5*(v[(size_t)(0.84*v.size())] - v[(size_t)(0.16*v.size())]); return 1.2533*s/std::sqrt(double(v.size())); }
  std::vector<Hit> Read(const char* files){
    std::vector<Hit> out;
    TChain t("ana"); TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    const int N = 1000; Int_t run, nc, pop[N], lev[N], sv[N], cc[N]; Float_t chi2[N], fs[N], fa[N], stt[N][3], stp[N][3], ds[N], t0[N];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc);
    I("cand_chi2mu", chi2); I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_start", stt); I("cand_stop", stp);
    I("cand_dedx_stop", ds); I("cand_t0", t0);
    for(Long64_t e = 0; e < t.GetEntries(); e++){
      t.GetEntry(e);
      for(int j = 0; j < std::min(nc, N); j++){
        if(pop[j] != 1 || cc[j] != 1 || lev[j] < 1 || sv[j] != 2 || chi2[j] < 0 || chi2[j] >= 20 || std::min(fs[j], fa[j]) <= 10)continue;
        if(t0[j] <= -900 || ds[j] <= 0)continue;
        const double th = std::atan2(std::abs(stp[j][0] - stt[j][0]), std::abs(stp[j][2] - stt[j][2]))*180/M_PI;
        int ib = 4; for(int i = 0; i < 5; i++)if(th >= kAB[i] && th < kAB[i+1]){ ib = i; break; }
        const double ax = std::abs(stp[j][0]); int ix = 4; for(int i = 0; i < 5; i++)if(ax >= kXB[i] && ax < kXB[i+1]){ ix = i; break; }
        out.push_back({run, ds[j], ax, stp[j][0], ib, ix});
      }
    }
    printf("%s: %zu cósmicos con T0\n", files, out.size());
    return out;
  }
}

void cosmic_mip_runs(const char* mcFiles, const char* d3, const char* d6, const char* d7, int minPerRun = 300){
  using namespace cmr;
  std::vector<Hit> mc = Read(mcFiles);
  // medianas del MC por theta y por (theta, |x|)
  double mT[5], mTX[5][5];
  for(int ib = 0; ib < 5; ib++){ std::vector<double> v; for(auto& h : mc)if(h.ib == ib)v.push_back(h.v); mT[ib] = Median(v);
    for(int ix = 0; ix < 5; ix++){ std::vector<double> w; for(auto& h : mc)if(h.ib == ib && h.ix == ix)w.push_back(h.v); mTX[ib][ix] = w.size() >= 30 ? Median(w) : mT[ib]; } }
  // MC frente a |x| (normalizado a theta): para ver la dependencia con la deriva que ya tiene la simulación
  printf("\nMC 6 GeV: mediana de dedx_stop/MC(theta) frente a |x| de la parada:");
  for(int ix = 0; ix < 5; ix++){ std::vector<double> v; for(auto& h : mc)if(h.ix == ix)v.push_back(h.v/mT[h.ib]); printf("  %.0f-%.0f: %.3f (%zu)", kXB[ix], kXB[ix+1], Median(v), v.size()); }
  printf("\n");
  const char* dn[3] = {d3, d6, d7}; const int pm[3] = {3, 6, 7};
  for(int k = 0; k < 3; k++){
    std::vector<Hit> d = Read(dn[k]);
    std::vector<double> all; for(auto& h : d)all.push_back(h.v/mT[h.ib]);
    printf("\n===== %d GeV: datos/MC de MIP (mediana de dedx_stop / mediana MC del mismo theta_XZ) =====\n", pm[k]);
    printf("  global: %.3f +- %.3f (%zu)\n", Median(all), MedErr(all), all.size());
    printf("  por theta_XZ:"); for(int ib = 0; ib < 5; ib++){ std::vector<double> v; for(auto& h : d)if(h.ib == ib)v.push_back(h.v/mT[ib]);
      printf("  %.0f-%.0f %.3f+-%.3f", kAB[ib], kAB[ib+1], Median(v), MedErr(v)); } printf("\n");
    printf("  frente a |x| (normalizado al MC del mismo theta y |x|):\n");
    for(int side = 0; side < 2; side++){ printf("    %s:", side ? "x > 0" : "x < 0");
      for(int ix = 0; ix < 5; ix++){ std::vector<double> v; for(auto& h : d)if(h.ix == ix && (h.x > 0) == (side == 1))v.push_back(h.v/mTX[h.ib][ix]);
        printf("  %.0f-%.0f %.3f+-%.3f", kXB[ix], kXB[ix+1], Median(v), MedErr(v)); } printf("\n"); }
    std::map<int, std::vector<double>> byRun; for(auto& h : d)byRun[h.run].push_back(h.v/mT[h.ib]);
    printf("  por run (>= %d cósmicos): run  n  datos/MC  | |x|<100  |x|>=100\n", minPerRun);
    std::vector<double> rr;
    for(auto& [r, v] : byRun){ if((int)v.size() < minPerRun)continue;
      std::vector<double> lo, hi; for(auto& h : d)if(h.run == r)(h.ax < 100 ? lo : hi).push_back(h.v/mTX[h.ib][h.ix]);
      const double m = Median(v); rr.push_back(m);
      printf("    %5d %6zu  %.3f +- %.3f | %.3f  %.3f\n", r, v.size(), m, MedErr(v), Median(lo), Median(hi)); }
    if(rr.size() > 1){ double mu = 0, s2 = 0; for(double x : rr)mu += x; mu /= rr.size(); for(double x : rr)s2 += (x - mu)*(x - mu);
      printf("  runs: %zu, media %.3f, RMS %.3f, min %.3f, max %.3f\n", rr.size(), mu, std::sqrt(s2/(rr.size() - 1)),
             *std::min_element(rr.begin(), rr.end()), *std::max_element(rr.begin(), rr.end())); }
  }
}
