// measC_count.C (15-dic-2026): parejas K -> mu de la medida C en datos y MC con el BDT de la d01l, y su pureza (MC).
// Pareja (como measC_mock.C, "Reco"): candidato a mu dentro de la beam slice (cand_pop 0), preselección (cand_level >= 1,
// 0 <= chi2_mu < 20, caras > 10 cm), p de rango en [pMin, pMax], BDT con carga calibrada > cut (gemelo > cut2: k-fold por
// clave en el MC con kfoldRef, paridad de la entrada si no hay clave y en datos), y madre forzada más cercana (fmc) que es
// traza, a < dMax cm, con chi2 de K < chi2 de p y longitud > lMin cm. Pareja correcta (MC): el mu es signal muon y la fmc
// es su K madre true (cand_fmc_truek). Uniones > angJoin grados (fmc con un trozo anterior a < 3 cm y prevangle >
// angJoin), que es donde se mide C, aparte. MC escalado a datos por evento (N_eventos datos / N_eventos MC).
// Solo dentro de la beam slice: el BDT de fuera no está reentrenado con la d01l.
//   root -l -b -q 'measC_count.C+("mc/xs_v100to109d01l.root", "data/xs_data_6GeV_d01k.root", "mc/opt_bdt_l_cal/...xml",
//        0.23, "mc/opt_bdt_l_cal_h1/...xml", 0.20, "mc/xs_v100to105d01l.root", "6 GeV")'
#include "TFile.h"
#include "TTree.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <algorithm>

int measC_count(const char* mc, const char* data, const char* w1, double cut, const char* w2, double cut2, const char* kfoldRef,
                const char* tag = "", double pMin = 205, double pMax = 240, double dMax = 5, double lMin = 5, double angJoin = 20){
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  const char* vs[10] = {"as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10_cal", "intpeak"};
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", w1); rd2.BookMVA("BDT", w2);
  const int N = 1000;
  // [lado][0 parejas, 1 correctas, 2 uniones > angJoin, 3 uniones correctas, 4 mu del BDT en la ventana, 5 signal muons del BDT]
  double nEv[2] = {0, 0}, c[2][6] = {{0}};
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get("ana"); if(!t){ printf("sin árbol en %s\n", f.GetName()); return 1; }
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    Int_t run, sub, evt, nc, pop[N], lev[N], sig[N], asn5[N], kn[N], nm10[N], fTrk[N], fTK[N];
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N];
    Float_t fD[N], fL[N], fC2K[N], fC2P[N], fPD[N], fPA[N];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); I("cand_qcal_start", qst); I("cand_qcal_stop", qsp);
    I("cand_fmc_dist", fD); I("cand_fmc_length", fL); I("cand_fmc_chi2k", fC2K); I("cand_fmc_chi2p", fC2P); I("cand_fmc_istrack", fTrk);
    I("cand_fmc_prevdist", fPD); I("cand_fmc_prevangle", fPA);
    if(side == 0){ I("cand_truesignalmuon", sig); I("cand_fmc_truek", fTK); }
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e); nEv[side]++;
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int h = kfold::Half(kHalf, run, sub, evt); if(h >= 0)twin = h == 0; }
      for(int j = 0; j < nc; j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < pMin || pr[j] > pMax)continue;
        buf[0] = asn5[j] > 0 ? (qst[j] > 0 ? qst[j]*asc5[j]/asn5[j] : -1) : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j];
        buf[4] = mown[j]; buf[5] = nm10[j]; buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = qsp[j] > 0 ? qsp[j]*arc10[j] : -1; buf[9] = ipk[j];
        if(twin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
        const bool isSig = side == 0 && sig[j] == 1;
        c[side][4]++; if(isSig)c[side][5]++;
        if(fD[j] < 0 || fD[j] > dMax || fTrk[j] != 1 || fL[j] < lMin || fC2K[j] < 0 || fC2K[j] >= fC2P[j])continue;
        const bool ok = isSig && fTK[j] == 1, join = fPD[j] >= 0 && fPD[j] < 3 && fPA[j] > angJoin;
        c[side][0]++; if(ok)c[side][1]++; if(join){ c[side][2]++; if(ok)c[side][3]++; }
      }
    }
  }
  const double sc = nEv[1]/nEv[0];
  printf("== C, parejas K -> mu %s (beam slice, BDT > %.2f / %.2f, p en [%.0f, %.0f], fmc traza a < %.0f cm, chi2 K < chi2 p, L > %.0f cm)\n",
         tag, cut, cut2, pMin, pMax, dMax, lMin);
  printf("   eventos: MC %.0f, datos %.0f (MC x %.4f)\n", nEv[0], nEv[1], sc);
  printf("   mu del BDT en la ventana: MC %.0f (signal muons %.0f, pureza %.3f) -> escalado %.1f | datos %.0f (datos/MC %.3f +- %.3f)\n",
         c[0][4], c[0][5], c[0][5]/std::max(1., c[0][4]), sc*c[0][4], c[1][4], c[1][4]/(sc*c[0][4]), std::sqrt(c[1][4])/(sc*c[0][4]));
  printf("   PAREJAS: MC %.0f (correctas %.0f, pureza %.3f +- %.3f) -> escalado %.1f | DATOS %.0f (datos/MC %.3f +- %.3f); correctas esperadas en datos %.0f\n",
         c[0][0], c[0][1], c[0][1]/std::max(1., c[0][0]), std::sqrt(c[0][1]*(c[0][0] - c[0][1])/std::max(1., c[0][0]))/std::max(1., c[0][0]),
         sc*c[0][0], c[1][0], c[1][0]/(sc*c[0][0]), std::sqrt(c[1][0])/(sc*c[0][0]), c[1][0]*c[0][1]/std::max(1., c[0][0]));
  printf("   uniones > %.0f grados: MC %.0f (correctas %.0f, pureza de pareja %.3f) -> escalado %.1f | datos %.0f (datos/MC %.3f +- %.3f)\n",
         angJoin, c[0][2], c[0][3], c[0][3]/std::max(1., c[0][2]), sc*c[0][2], c[1][2], c[1][2]/std::max(1e-9, sc*c[0][2]), std::sqrt(c[1][2])/std::max(1e-9, sc*c[0][2]));
  return 0;
}
