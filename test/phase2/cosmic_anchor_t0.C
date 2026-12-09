// Ancla de MIP de la corrección del dE/dx / carga con muones cósmicos que paran (9-dic-2026): mediana de dedx_stop y de la
// carga calibrada de la parada (qcal_stop) datos/MC por intervalo de theta_XZ (cuerda inicio-parada), con todos los cósmicos de
// control y solo con los que tienen T0 (cand_t0 > -900: la x está bien puesta y la corrección de vida media es buena).
// Selección de dataMC_bdtcontrol.C: pop 1, clearcosmic, chi2_mu en [0, 20), level >= 1, guardado completo, caras > 10 cm,
// parada en x < 0. Necesita la pasada d01i (cand_t0) en datos y en MC.
//   root -l -b -q 'test/phase2/cosmic_anchor_t0.C+("mc/xs_v101d01_d01i.root,mc/xs_v105d01_d01i.root", "data/xs_data_6GeV_d01i.root")'
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace cat0 {
  double Median(std::vector<double> v){ if(v.empty())return -1; std::sort(v.begin(), v.end()); return v[v.size()/2]; }
  // error de la mediana: 1,2533 sigma/sqrt(n), con sigma de la anchura entre cuantiles 16-84
  double MedErr(std::vector<double> v){ if(v.size() < 10)return 0; std::sort(v.begin(), v.end());
    const double s = 0.5*(v[(size_t)(0.84*v.size())] - v[(size_t)(0.16*v.size())]); return 1.2533*s/std::sqrt(double(v.size())); }
}

void cosmic_anchor_t0(const char* mcFiles, const char* dataFiles, bool xNeg = true){
  using namespace cat0;
  const double kAB[6] = {0, 15, 30, 45, 60, 90};
  // [lado][t0][intervalo] -> valores
  std::vector<double> de[2][2][5], qc[2][2][5];
  for(int side = 0; side < 2; side++){
    TChain t("ana"); TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    const int N = 1000; Int_t nc, pop[N], lev[N], sv[N], cc[N]; Float_t chi2[N], fs[N], fa[N], stt[N][3], stp[N][3], ds[N], qs[N], t0[N];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_savemode", sv); I("cand_clearcosmic", cc); I("cand_chi2mu", chi2);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_start", stt); I("cand_stop", stp); I("cand_dedx_stop", ds);
    I("cand_qcal_stop", qs); I("cand_t0", t0);
    for(Long64_t e = 0; e < t.GetEntries(); e++){
      t.GetEntry(e);
      for(int j = 0; j < std::min(nc, N); j++){
        if(pop[j] != 1 || cc[j] != 1 || lev[j] < 1 || sv[j] != 2 || chi2[j] < 0 || chi2[j] >= 20 || std::min(fs[j], fa[j]) <= 10)continue;
        if(xNeg && stp[j][0] >= 0)continue;
        if(ds[j] <= 0)continue;
        const double th = std::atan2(std::abs(stp[j][0] - stt[j][0]), std::abs(stp[j][2] - stt[j][2]))*180/M_PI;
        int ib = 4; for(int i = 0; i < 5; i++)if(th >= kAB[i] && th < kAB[i+1]){ ib = i; break; }
        const int ht0 = t0[j] > -900 ? 1 : 0;
        // ojo: qcal_stop en ADC calibrados sin C_cal; en datos se pasa a las unidades del MC (x 1,0156e-3/1,038e-3)
        const double q = qs[j] > 0 ? qs[j]*(side ? 1.0156e-3/1.038e-3 : 1.) : -1;
        for(int k = 0; k <= ht0; k++){ de[side][k][ib].push_back(ds[j]); if(q > 0)qc[side][k][ib].push_back(q); }
      }
    }
  }
  printf("Cósmicos que paran%s: mediana de dedx_stop (MeV/cm) y de qcal_stop (unidades del MC) por theta_XZ\n", xNeg ? " (parada en x < 0)" : "");
  printf("  muestra   theta_XZ |   n MC   n datos | dedx MC  dedx datos  datos/MC       | qcal datos/MC\n");
  for(int k = 0; k < 2; k++)for(int ib = 0; ib < 5; ib++){
    const double mM = Median(de[0][k][ib]), mD = Median(de[1][k][ib]), eM = MedErr(de[0][k][ib]), eD = MedErr(de[1][k][ib]);
    const double qM = Median(qc[0][k][ib]), qD = Median(qc[1][k][ib]);
    const double r = mM > 0 ? mD/mM : 0, er = (mM > 0 && mD > 0) ? r*std::sqrt(std::pow(eM/mM, 2) + std::pow(eD/mD, 2)) : 0;
    printf("  %-8s  %2.0f-%2.0f    | %7zu %8zu | %7.3f %9.3f   %6.3f +- %.3f | %6.3f\n", k ? "con T0" : "todos", kAB[ib], kAB[ib+1],
           de[0][k][ib].size(), de[1][k][ib].size(), mM, mD, r, er, qM > 0 ? qD/qM : 0.);
  }
}
