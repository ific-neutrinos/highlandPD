// Nota técnica (1-dic-2026, pregunta del usuario: ¿cómo afecta el BDT a los mu reconstruidos como shower?). Signal
// muons de B (capas A y B-no-A) y todos los signal muons, en la beam slice, p de rango 150-400 MeV/c, separados en
// trazas y showers de Pandora: cuántos hay, cuántos pasan la preselección del BDT (nivel >= 1, chi2_mu < 20, extremos a
// más de 10 cm de las caras) y cuántos el BDT (dos mitades por clave de evento, como measB_mock.C), y lo mismo para el
// fondo. Todas las entradas (cada una evaluada con la mitad que no la entrenó).
//
//   root -l -b -q 'test/phase2/technote_bdt_showers.C+("xs_v100to105d01e.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", "opt_bdt_final_h1/dataset/weights/bdt0_BDT.weights.xml", "xs_v100to105d01c.root")'
#include "TFile.h"
#include "TTree.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <algorithm>
#include <cstdio>

int technote_bdt_showers(const char* file, const char* w1, const char* w2, const char* kfoldRef, double cut = 0.19, double cut2 = 0.20){
  TFile f(file); TTree* t = (TTree*)f.Get("ana");
  const int N = 1000;
  if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
  Int_t nc, pop[N], lev[N], sig[N], ko[N], shw[N], asn5[N], kn[N], nm10[N], run, sub, evt;
  Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
  const std::map<kfold::Key, int> kHalf = kfold::Load(kfoldRef);
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", w1); rd2.BookMVA("BDT", w2);
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_truekorigin", ko); I("cand_isshower", shw);
  I("cand_prange", pr); I("cand_chi2mu", chi2mu); I("cand_faces_stop", fs); I("cand_faces_start", fa); I("run", &run); I("subrun", &sub); I("evt", &evt);
  I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn); I("cand_cnn_michel", cnnm); I("cand_michel_own", mown);
  I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop); I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
  // [clase: 0 señal B, 1 C-no-B, 2 fondo][0 traza, 1 shower][0 todos, 1 preselección, 2 BDT; 3-5 lo mismo en la ventana]
  long n[3][2][6] = {{{0}}};
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e);
    const int h = kfold::Half(kHalf, run, sub, evt); const bool useTwin = h >= 0 ? h == 0 : e % 2 == 0;
    for(int j = 0; j < nc; j++){
      if(pop[j] != 0 || pr[j] < 150 || pr[j] > 400)continue;
      const int c = sig[j] != 1 ? 2 : (ko[j] >= 0 && ko[j] <= 3) ? 0 : 1, s = shw[j] == 1 ? 1 : 0, w = (pr[j] >= 205 && pr[j] <= 240) ? 3 : -1;
      n[c][s][0]++; if(w > 0)n[c][s][3]++;
      if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10)continue;
      n[c][s][1]++; if(w > 0)n[c][s][4]++;
      buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
      buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
      if(useTwin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
      n[c][s][2]++; if(w > 0)n[c][s][5]++;
    }
  }
  const char* cn[3] = {"señal B (A + B-no-A)", "C-no-B", "fondo"}; const char* sn[2] = {"trazas", "showers"};
  printf("Beam slice, p de rango 150-400 MeV/c (%s): todos / preselección / BDT  [ventana 205-240]\n", file);
  for(int c = 0; c < 3; c++)for(int s = 0; s < 2; s++)
    printf("  %-22s %-8s %8ld / %7ld (%5.1f %%) / %6ld (%5.1f %%; %5.1f %% de la presel.)   [%7ld / %6ld / %5ld]\n", cn[c], sn[s], n[c][s][0], n[c][s][1],
           100.*n[c][s][1]/std::max(1L, n[c][s][0]), n[c][s][2], 100.*n[c][s][2]/std::max(1L, n[c][s][0]), 100.*n[c][s][2]/std::max(1L, n[c][s][1]),
           n[c][s][3], n[c][s][4], n[c][s][5]);
  return 0;
}
