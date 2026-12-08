// Inclinación datos/MC del espectro de p de rango antes del BDT (8-dic-2026): los datos tienen más candidatos cortos y
// menos largos que el MC (1,11 a 150-170 MeV/c, 0,97 a 300-400, por partícula del haz; measB_data). Hipótesis del usuario:
// partículas generadas en los primeros cm del TPC, donde el SCE es muy grande y el MC no lo reproduce bien. Aquí: datos/MC
// por partícula del haz en función de la posición (z, x, y del inicio y de la parada) a bajo (150-190) y alto (300-400)
// momento, con la preselección de measB_data (haz e/mu/pi en la clase pi reconstruida, calidad del haz, beam slice,
// candidatos de la población 0 con nivel >= 1, chi2 de mu < 20, caras > 10). Sin BDT y sin la ventana de señal.
//
//   root -l -b -q 'test/phase2/dataMC_tilt.C+("mc/xs_v100to105d01h.root", "data/xs_data_6GeV_d01h.root")'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dmt {
  const int kNV = 8;
  const char* kVar[kNV] = {"z inicio", "z parada", "x inicio", "x parada", "y inicio", "y parada", "dist. min. de inicio/parada a un hueco en z (230, 462)", "dist. min. de inicio/parada al catodo (x = 0)"};
  const int kNB[kNV] = {14, 14, 12, 12, 12, 12, 8, 8};
  const double kLo[kNV] = {0, 0, -360, -360, 0, 0, 0, 0}, kHi[kNV] = {700, 700, 360, 360, 600, 600, 0, 0};
  const double kDEdges[9] = {0, 2, 5, 10, 15, 20, 30, 50, 400};
  const double kZEdges[15] = {0, 10, 20, 30, 50, 75, 100, 150, 200, 250, 300, 400, 500, 600, 700};
}

void dataMC_tilt(const char* xs, const char* data, double emCut = 0.8, double zMu = 550){
  using namespace dmt;
  TH1D* h[2][2][kNV];   // [lado][banda 0 baja, 1 alta][variable]
  for(int s = 0; s < 2; s++)for(int b = 0; b < 2; b++)for(int v = 0; v < kNV; v++){
    if(v < 2)h[s][b][v] = new TH1D(Form("h%d%d%d", s, b, v), "", kNB[v], kZEdges);
    else if(v >= 6)h[s][b][v] = new TH1D(Form("h%d%d%d", s, b, v), "", kNB[v], kDEdges);
    else h[s][b][v] = new TH1D(Form("h%d%d%d", s, b, v), "", kNB[v], kLo[v], kHi[v]);
  }
  double nBeam[2] = {0, 0};
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : xs); TTree* t = (TTree*)f.Get("ana");
    const bool hasReach = t->GetBranch("beam_reach");
    Int_t sp, hs, q, nc, pop[N], lev[N];
    Float_t end[4], cnn[3], reach[3] = {-999, -999, -999}, pr[N], chi2mu[N], fs[N], fa[N], st[N][3], sto[N][3];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I(side ? "beam_species" : "beam_truespecies", &sp); I("hasslice", &hs); I("beam_quality_sce", &q);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_start", st); I("cand_stop", sto);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(sp != 0 || !hs || q != 1)continue;   // haz e/mu/pi con calidad y beam slice
      const float z1 = reach[2] > -900 ? reach[2] : end[2];
      if((cnn[1] > emCut ? 2 : z1 > zMu ? 1 : 0) != 0)continue;   // clase pi reconstruida (como measB_data, piCut)
      nBeam[side]++;
      for(int j = 0; j < nc; j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10)continue;
        const int b = (pr[j] >= 150 && pr[j] < 190) ? 0 : (pr[j] >= 300 && pr[j] < 400) ? 1 : -1;
        if(b < 0)continue;
        auto gz = [](float z){ return std::min(std::fabs(z - 230.f), std::fabs(z - 462.f)); };
        const float dGap = std::min(gz(st[j][2]), gz(sto[j][2])), dCat = std::min(std::fabs(st[j][0]), std::fabs(sto[j][0]));
        const float v[kNV] = {st[j][2], sto[j][2], st[j][0], sto[j][0], st[j][1], sto[j][1], dGap, dCat};
        for(int k = 0; k < kNV; k++)h[side][b][k]->Fill(v[k]);
      }
    }
  }
  const double sc = nBeam[1]/nBeam[0];
  printf("partículas del haz (clase pi, calidad): MC %.0f, datos %.0f; MC escalado x %.4f\n", nBeam[0], nBeam[1], sc);
  for(int k = 0; k < kNV; k++){
    printf("\n== %s\n%14s | %22s | %22s | %s\n", kVar[k], "intervalo (cm)", "150-190 MeV/c datos/MC", "300-400 MeV/c datos/MC", "bajo/alto");
    for(int i = 1; i <= h[0][0][k]->GetNbinsX(); i++){
      double r[2], er[2], nd[2];
      for(int b = 0; b < 2; b++){
        const double d = h[1][b][k]->GetBinContent(i), m = sc*h[0][b][k]->GetBinContent(i);
        nd[b] = d; r[b] = m > 0 ? d/m : -1; er[b] = m > 0 ? std::sqrt(d)/m : 0;
      }
      printf("%6.0f-%-6.0f | %6.0f  %5.3f +- %5.3f | %6.0f  %5.3f +- %5.3f | %5.3f\n", h[0][0][k]->GetBinLowEdge(i),
             h[0][0][k]->GetBinLowEdge(i) + h[0][0][k]->GetBinWidth(i), nd[0], r[0], er[0], nd[1], r[1], er[1], r[1] > 0 ? r[0]/r[1] : -1);
    }
  }
}
