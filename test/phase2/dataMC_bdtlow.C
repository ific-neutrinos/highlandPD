// 8-dic: qué hay en el primer bin de la salida del BDT (< -0.48) en las bandas laterales: entradas con valor por defecto,
// datos/MC por evento, frente al resto. BDT cal (gemelo por k-fold en el MC, paridad en datos), como dataMC_bdtscore.C.
//   root -l -b -q 'test/phase2/dataMC_bdtlow.C+("mc1,mc2", "data", "w.xml", "w_h1.xml", "kfoldRef")'
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <algorithm>
#include <cstdio>
#include <map>
#include <string>

int dataMC_bdtlow(const char* mcFiles, const char* dataFiles, const char* weights, const char* weights2, const char* kfoldRef, double lowCut = -0.48){
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  const char* vs[10] = {"as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10_cal", "intpeak"};
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  // marcas: 0 as_mean5_cal < 0, 1 k_dedx <= 0, 2 cnn_michel < 0, 3 michel_own < 0, 4 nmich10 < 0, 5 ar_charge10_cal < 0,
  // 6 intpeak <= 0, 7 dedx_stop <= 0, 8 alguna, 9 ninguna
  const int NF = 10; const char* fn[NF] = {"as_mean5_cal<0", "k_dedx<=0", "cnn_michel<0", "michel_own<0", "nmich10<0", "ar_charge10_cal<0",
                                           "intpeak<=0", "dedx_stop<=0", "alguna", "ninguna"};
  double nEv[2] = {0, 0}, nLow[2][NF] = {{0}}, nHigh[2][NF] = {{0}}, nL[2] = {0, 0}, nH[2] = {0, 0};
  std::map<int, double> catL[2], catH[2];
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TChain t("ana"); TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    Int_t run, sub, evt, hs, nc, pop[N], lev[N], sv[N], asn5[N], kn[N], nm10[N], cm[N];
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev);
    I("cand_savemode", sv); I("cand_prange", pr); I("cand_chi2mu", chi2mu); I("cand_faces_stop", fs); I("cand_faces_start", fa);
    I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn); I("cand_cnn_michel", cnnm);
    I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); I("cand_qcal_start", qst); I("cand_qcal_stop", qsp);
    if(!side)I("candmu", cm);
    for(Long64_t e = 0; e < t.GetEntries(); e++){
      t.GetEntry(e); nEv[side]++;
      if(!hs)continue;
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int hh = kfold::Half(kHalf, run, sub, evt); if(hh >= 0)twin = hh == 0; }
      for(int j = 0; j < std::min(nc, N); j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || sv[j] != 2)continue;
        if(!((pr[j] >= 150 && pr[j] < 190) || (pr[j] >= 260 && pr[j] < 400)))continue;
        buf[0] = (asn5[j] > 0 && qst[j] > 0) ? qst[j]*asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j];
        buf[4] = mown[j]; buf[5] = nm10[j]; buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = qsp[j] > 0 ? qsp[j]*arc10[j] : -1; buf[9] = ipk[j];
        const double sc = twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT");
        bool f[NF] = {buf[0] < 0, buf[1] <= 0, buf[3] < 0, buf[4] < 0, buf[5] < 0, buf[8] < 0, buf[9] <= 0, buf[7] <= 0, false, false};
        for(int k = 0; k < 8; k++)f[8] = f[8] || f[k]; f[9] = !f[8];
        const bool low = sc < lowCut;
        (low ? nL : nH)[side]++;
        for(int k = 0; k < NF; k++)if(f[k])(low ? nLow : nHigh)[side][k]++;
        if(!side)(low ? catL : catH)[0][cm[j]]++;
      }
    }
  }
  printf("Bandas laterales, BDT cal. Eventos MC %.0f, datos %.0f\n", nEv[0], nEv[1]);
  printf("BDT < %.2f: por evento MC %.4f datos %.4f (datos/MC %.3f); resto: MC %.4f datos %.4f (%.3f)\n", lowCut,
         nL[0]/nEv[0], nL[1]/nEv[1], (nL[1]/nEv[1])/(nL[0]/nEv[0]), nH[0]/nEv[0], nH[1]/nEv[1], (nH[1]/nEv[1])/(nH[0]/nEv[0]));
  printf("%-20s | %9s %9s %7s | %9s %9s %7s\n", "marca", "bajo MC", "bajo dat", "d/MC", "resto MC", "resto dat", "d/MC");
  for(int k = 0; k < NF; k++){
    const double a = nLow[0][k]/nEv[0], b = nLow[1][k]/nEv[1], c = nHigh[0][k]/nEv[0], d = nHigh[1][k]/nEv[1];
    printf("%-20s | %9.4f %9.4f %7.3f | %9.4f %9.4f %7.3f\n", fn[k], a, b, a > 0 ? b/a : 0., c, d, c > 0 ? d/c : 0.);
  }
  printf("composición MC del bin bajo:"); for(auto& [c, n] : catL[0])printf(" %d: %.3f", c, n/nL[0]); printf("\n");
  return 0;
}
