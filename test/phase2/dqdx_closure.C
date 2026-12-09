// Cierre dQ/dx -> dE/dx hit a hit en los volcados de protones que paran (9-dic-2026).
// Reconstrucción (CalibrationdEdXPDSP de duneprototypes v09_56): dE/dx = (exp(B Wion dQdx/C) - A)/B, B = ModBoxB/(rho E),
// E = |E_nom (1 + ox, oy, oz)| con E_nom = detProp.Efield() = 0,4867 kV/cm (protodune_detproperties) y los offsets del mapa
// de calibración del SCE en la posición del hit; C = CalAreaConstants del plano 2 (MC 1,0156e-3; datos 1,038e-3 en el fcl de
// v09_56). En datos el volcado lleva además RecombinationDataCorrection (alpha 0,92, beta 0,195, C_ratio 0,995, E fijo
// 0,553 kV/cm): se deshace antes de invertir. Para cada hit se resuelve la C implícita; si la cadena se reproduce, C sale
// constante. Con E fijo (sin SCE) para comparar.
//   root -l -b -q 'test/phase2/run_dqdx_closure.C("mc/prot_mc_v100.root", false)'
#include "pdServiceManager.hxx"
#include "Parameters.hxx"
#include "SpaceCharge.hxx"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TVector3.h"
#include <cmath>
#include <cstdio>
#include <vector>

void dqdx_closure(const char* file, bool isData, Long64_t maxTrk = 20000, bool undoLocalE = false){
  // undoLocalE: el volcado lleva RecombinationDataCorrection con el campo local (desde el 9-dic); si no, con 0,553 fijo
  ND::params().SetReadParamOverrideFilePointPassed();   // leer parámetros fuera del bucle de highland
  const SpaceCharge& sce = pd::services().SCE();
  const double rho = 1.38877, Wion = 23.6e-6, A = 0.930, Bp = 0.212, Enom = 0.4867;
  const double An = 0.92, Bn = 0.195, Cr = 0.995, Erc = 0.553;   // RecombinationDataCorrection
  TFile f(file); TTree* t = (TTree*)f.Get("trk");
  std::vector<float> *dedx = nullptr, *dqdx = nullptr, *hx = nullptr, *hy = nullptr, *hz = nullptr;
  t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("dqdx", &dqdx);
  t->SetBranchAddress("hx", &hx); t->SetBranchAddress("hy", &hy); t->SetBranchAddress("hz", &hz);
  const double kDE[6] = {1, 2.5, 4, 7, 12, 30};
  TH1D* hR[5]; for(int ib = 0; ib < 5; ib++)hR[ib] = new TH1D(Form("hR%d", ib), "", 2000, 0.8, 1.2);
  TH1D hC("hC", "", 4000, 0.5e-3, 1.5e-3), hC0("hC0", "", 4000, 0.5e-3, 1.5e-3), hE("hE", "", 200, 0.3, 0.7);
  long nOut = 0;
  for(Long64_t i = 0; i < std::min(maxTrk, t->GetEntries()); i++){
    t->GetEntry(i);
    for(size_t k = 0; k < dedx->size(); k++){
      double de = (*dedx)[k]; const double dq = (*dqdx)[k];
      if(de <= 0 || dq <= 0 || (*hx)[k] < -900)continue;
      const TVector3 p((*hx)[k], (*hy)[k], (*hz)[k]);
      const int tpc = p.X() > 0 ? 2 : 1;
      // como Calorimetry::ApplyRecombination: offset = -GetCalEfieldOffsets
      const TVector3 o = -1*sce.GetCalEfieldOffsets(p, tpc);
      const double E = std::sqrt(std::pow(Enom*(1 + o.X()), 2) + std::pow(Enom*o.Y(), 2) + std::pow(Enom*o.Z(), 2));
      if(isData){   // deshacer RecombinationDataCorrection: de = (Cr (A + Bp de0/(rho Ec))^(Bn/Bp) - An) rho Ec/Bn
        const double Ec = undoLocalE ? E : Erc;
        const double u = (An + Bn*de/(rho*Ec))/Cr; if(u <= 0)continue;
        de = (std::pow(u, Bp/Bn) - A)*rho*Ec/Bp;
        // corrección con el campo local frente a la de 0,553 fijo, para el mismo hit (de = dE/dx de la reconstrucción)
        auto corr = [&](double Ex){ return (Cr*std::exp(Bn/Bp*std::log(A + Bp*de/(rho*Ex))) - An)*rho*Ex/Bn; };
        const double rl = corr(E)/corr(Erc);
        for(int ib = 0; ib < 5; ib++)if(de >= kDE[ib] && de < kDE[ib + 1]){ hR[ib]->Fill(rl); break; } }
      hE.Fill(E);
      // dE/dx = (exp(B Wion dq/C) - A)/B -> C = B Wion dq / log(A + B de)
      const double B = Bp/(rho*E), B0 = Bp/(rho*Enom);
      const double l = std::log(A + B*de), l0 = std::log(A + B0*de);
      if(l <= 0 || l0 <= 0){ nOut++; continue; }
      hC.Fill(B*Wion*dq/l); hC0.Fill(B0*Wion*dq/l0);
    }
  }
  auto pr = [](TH1D& h, const char* n){
    double q[3], pq[3] = {0.16, 0.5, 0.84}; h.GetQuantiles(3, q, pq);
    printf("  %-28s mediana %.5e, (q84 - q16)/2/mediana %.2e, RMS/media %.2e (%.0f hits)\n", n, q[1], (q[2] - q[0])/2/q[1], h.GetRMS()/h.GetMean(), h.GetEntries()); };
  printf("%s (%s):\n", file, isData ? "datos, deshecha la corrección de recombinación" : "MC");
  pr(hC, "C implícita, E local (SCE)"); pr(hC0, "C implícita, E fijo 0,4867");
  if(isData)for(int ib = 0; ib < 5; ib++){ double q[3], pq[3] = {0.16, 0.5, 0.84}; if(hR[ib]->GetEntries() < 10)continue; hR[ib]->GetQuantiles(3, q, pq);
    printf("  dE/dx corregido con E local / con E 0,553, dE/dx reco %4.1f-%4.1f: mediana %.4f (q16 %.4f, q84 %.4f)\n", kDE[ib], kDE[ib+1], q[1], q[0], q[2]); }
  printf("  E local: media %.4f kV/cm, RMS %.4f; hits sin solución %ld\n", hE.GetMean(), hE.GetRMS(), nOut);
}
