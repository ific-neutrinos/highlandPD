// Medida B (3-dic-2026): ¿cuántos K -> K -> mu limpios da el haz de K? Muestra de control para (1) la escala y la resolución
// del momento de rango del mu (pico de 236 MeV/c casi sin fondo) y (2) las variables del lado de la K de la eficiencia
// (k_dedx, k_n, as_mean5, ...), comparando datos y MC. Para no sesgar (2), sin el BDT y sin variables del lado de la K:
// solo haz de K (verdad en el MC: la instrumentación no se emula), slice y calidad del haz, preselección del mu de
// measB_mock.C, ventana de momento y cortes del lado del mu (Michel, parada, actividad alrededor de la parada).
//
// Señal de esta muestra: signal muon con KOrigin 3 (todas las madres hasta la K del haz son K+: K del haz tras K+ -> K+).
// Se da también cualquier mu de K (KOrigin 0-3) y el resto (fondo). Cortes: para cada variable del lado del mu, umbral que
// guarda el 90 % (o el 80 %) de la señal en el sentido que la separa del fondo; se aplican juntos.
// La K: fracción de la señal con la madre forzada (cand_fmc) que es la K true, y traza.
//
//   root -l -b -q 'test/phase2/measB_kbeam_clean.C+("xs_3GeV_v100_0_d01g.root,xs_3GeV_v100_1_d01g.root", 15600)'
// nKData: triggers de K en datos (para proyectar; 0 = no proyectar).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"

namespace kbc {
  struct C { int cls; float pr; float v[5]; int fmcK, fmcTrk; float fmcLen; };   // cls: 0 K->K->mu, 1 otro mu de K (B), 2 fondo
  const char* vn[5] = {"cnn_michel", "michel_own", "ar_nmichel10", "dedx_stop", "ar_charge10"};
  double Q(std::vector<double> v, double q){ if(v.empty())return -999; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(q*v.size()))]; }
}

int measB_kbeam_clean(const char* files, double nKData = 0, double x0 = 205, double x1 = 240){
  using namespace kbc;
  TChain t("ana");
  TObjArray* fl = TString(files).Tokenize(",");
  for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
  const int M = 200;
  Int_t sp, hs, q, nc, pop[M], lev[M], sig[M], ko[M], fmcK[M], fmcT[M];
  Float_t pr[M], chi2mu[M], fs[M], fa[M], cnnm[M], mown[M], nm10[M], dstop[M], arc10[M], fmcL[M];
  t.SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
  I("beam_truespecies", &sp); I("hasslice", &hs); I("beam_quality_sce", &q); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev);
  I("cand_truesignalmuon", sig); I("cand_truekorigin", ko); I("cand_prange", pr); I("cand_chi2mu", chi2mu); I("cand_faces_stop", fs);
  I("cand_faces_start", fa); I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10);
  I("cand_dedx_stop", dstop); I("cand_ar_charge10", arc10); I("cand_fmc_truek", fmcK); I("cand_fmc_istrack", fmcT); I("cand_fmc_length", fmcL);
  long nK = 0, nKBQ = 0; std::vector<C> cs;
  for(Long64_t e = 0; e < t.GetEntries(); e++){
    t.GetEntry(e);
    if(sp != 1)continue;
    nK++;
    if(!hs || q != 1)continue;
    nKBQ++;
    for(int j = 0; j < std::min(nc, M); j++){
      if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < x0 || pr[j] >= x1)continue;
      C c; c.cls = sig[j] == 1 && ko[j] == 3 ? 0 : sig[j] == 1 && ko[j] >= 0 && ko[j] <= 3 ? 1 : 2; c.pr = pr[j];
      c.v[0] = cnnm[j]; c.v[1] = mown[j]; c.v[2] = nm10[j]; c.v[3] = dstop[j]; c.v[4] = arc10[j];
      c.fmcK = fmcK[j]; c.fmcTrk = fmcT[j]; c.fmcLen = fmcL[j]; cs.push_back(c);
    }
  }
  printf("%s\nhaz de K (verdad): %ld partículas, con slice y calidad %ld (%.1f %%)\n", files, nK, nKBQ, 100.*nKBQ/std::max(1L, nK));
  // umbrales del lado del mu
  double thr[2][5]; int dir[5];
  for(int k = 0; k < 5; k++){
    std::vector<double> s, b; for(auto& c : cs){ if(c.v[k] < -900)continue; (c.cls == 0 ? s : b).push_back(c.v[k]); }
    dir[k] = Q(s, .5) >= Q(b, .5) ? 1 : -1;   // 1: la señal está arriba (corte v > umbral)
    thr[0][k] = dir[k] > 0 ? Q(s, .10) : Q(s, .90); thr[1][k] = dir[k] > 0 ? Q(s, .20) : Q(s, .80);
    printf("  %-13s señal K->K->mu: 16/50/84 %% %7.2f %7.2f %7.2f | fondo %7.2f %7.2f %7.2f | corte %s %.2f (90 %%) / %.2f (80 %%)\n", vn[k],
           Q(s, .16), Q(s, .5), Q(s, .84), Q(b, .16), Q(b, .5), Q(b, .84), dir[k] > 0 ? ">" : "<", thr[0][k], thr[1][k]);
  }
  auto pass = [&](const C& c, int lvl, int k){ if(lvl < 0)return true; const double x = c.v[k]; if(x < -900)return false;
    return dir[k] > 0 ? x >= thr[lvl][k] : x <= thr[lvl][k]; };
  struct S { std::string n; std::function<bool(const C&)> f; };
  std::vector<S> sets = {{"preselección + ventana", [](const C&){ return true; }}};
  for(int k = 0; k < 5; k++)sets.push_back({std::string("+ ") + vn[k] + " (90 %)", [=](const C& c){ return pass(c, 0, k); }});
  sets.push_back({"+ los cinco (90 % cada uno)", [=](const C& c){ for(int k = 0; k < 5; k++)if(!pass(c, 0, k))return false; return true; }});
  sets.push_back({"+ los cinco (80 % cada uno)", [=](const C& c){ for(int k = 0; k < 5; k++)if(!pass(c, 1, k))return false; return true; }});
  sets.push_back({"+ Michel (cnn, own, n10; 80 %)", [=](const C& c){ for(int k = 0; k < 3; k++)if(!pass(c, 1, k))return false; return true; }});
  const double sc = nKData > 0 ? nKData/std::max(1L, nK) : 0;
  printf("\n  %-34s | K->K->mu | otro mu de K | fondo | pureza K->K->mu | pureza mu de K | con la K forzada true (traza) %s\n", "corte",
         sc > 0 ? Form("| K->K->mu en datos (%.0f triggers de K)", nKData) : "");
  for(auto& s : sets){
    long n[3] = {0}, kk = 0, kt = 0;
    for(auto& c : cs){ if(!s.f(c))continue; n[c.cls]++; if(c.cls == 0){ kk += c.fmcK == 1; kt += c.fmcK == 1 && c.fmcTrk == 1; } }
    const double tot = std::max(1L, n[0] + n[1] + n[2]);
    printf("  %-34s | %8ld | %12ld | %5ld | %14.3f | %14.3f | %5.1f %% (%5.1f %%)", s.n.c_str(), n[0], n[1], n[2], n[0]/tot, (n[0] + n[1])/tot,
           100.*kk/std::max(1L, n[0]), 100.*kt/std::max(1L, n[0]));
    if(sc > 0)printf(" | %6.0f (con la K: %5.0f)", n[0]*sc, kt*sc);
    printf("\n");
  }
  return 0;
}
