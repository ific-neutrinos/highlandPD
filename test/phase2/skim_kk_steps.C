// Definición de la medida C (27-nov-2026): pasos quasi-elásticos K+ -> K+ (kaon+Inelastic con un K+ en el estado
// final: Geant4 crea una K nueva) en las cadenas de las K que paran y dan un signal muon (todas las capas). Para cada
// paso: energía cinética de la K madre al final (MeV) y ángulo entre su dirección final y la inicial de la K hija.
// Recorrido total de las K de esas cadenas (suma de las distancias inicio-final de cada trozo). Con eso, la sección
// eficaz quasi-elástica por encima de theta "vista" por las K que paran: N / (n_Ar suma L). La elástica (hadElastic)
// no crea partícula y no se ve en el skim (necesita la trayectoria: TrueScatter en el análisis, d01c).
//
//   root -l -b -q 'test/phase2/skim_kk_steps.C+("truth_skim_v100d01.root")'
#include "skim_common.h"
#include "TFile.h"
#include <cmath>
#include <cstdio>
#include <vector>

int skim_kk_steps(const char* input){
  using namespace skim;
  SkimReader r(input);
  const double mK = 0.493677, nAr = 1.396*6.02214e23/39.95;
  auto T = [mK](double p){ return 1000.*(std::sqrt(p*p + mK*mK) - mK); };   // MeV
  const double tEdge[5] = {0, 100, 200, 400, 1e9}; const char* tName[4] = {"0-100", "100-200", "200-400", ">400"};
  const double th[3] = {10, 20, 30};
  long nMu = 0, nChainSteps = 0, nWithStep = 0; double sumL = 0, sumLfinal = 0;
  double nStep[4] = {0}, nStepTh[4][3] = {{0}};
  std::vector<double> angAll;
  for(Long64_t e = 0; r.Next(e); e++){
    const Event& v = r.ev;
    for(size_t i = 0; i < v.t_id->size(); i++){
      if((*v.t_sigMu)[i] != 1)continue;
      int k = r.Parent(i); if(k < 0 || (*v.t_pdg)[k] != 321)continue;
      nMu++;
      sumLfinal += Dist((*v.t_x)[k], (*v.t_y)[k], (*v.t_z)[k], (*v.t_xe)[k], (*v.t_ye)[k], (*v.t_ze)[k]);
      bool any = false;
      for(int depth = 0; depth < 50 && k >= 0; depth++){
        sumL += Dist((*v.t_x)[k], (*v.t_y)[k], (*v.t_z)[k], (*v.t_xe)[k], (*v.t_ye)[k], (*v.t_ze)[k]);
        const int m = r.Parent(k);
        if(m < 0 || (*v.t_pdg)[m] != 321)break;
        // paso K+ -> K+: la madre acaba en kaon+Inelastic y la hija empieza en él
        const double tm = T((*v.t_pEnd)[m]);
        const double c = (*v.t_dxe)[m]*(*v.t_dx)[k] + (*v.t_dye)[m]*(*v.t_dy)[k] + (*v.t_dze)[m]*(*v.t_dz)[k];
        const double ang = std::acos(std::max(-1., std::min(1., c)))*180./M_PI;
        int b = 0; while(b < 3 && tm >= tEdge[b + 1])b++;
        nStep[b]++; nChainSteps++; any = true; angAll.push_back(ang);
        for(int j = 0; j < 3; j++)if(ang > th[j])nStepTh[b][j]++;
        k = m;
      }
      if(any)nWithStep++;
    }
  }
  printf("Signal muons con K madre: %ld; con al menos un paso K+ -> K+ en su cadena: %ld (%.1f %%); pasos: %ld\n", nMu, nWithStep, 100.*nWithStep/nMu, nChainSteps);
  printf("Recorrido de las K: todos los trozos %.0f cm (%.1f cm por K que para); solo el trozo final %.0f cm\n", sumL, sumL/nMu, sumLfinal);
  printf("Pasos K+ -> K+ por energía cinética de la madre (MeV) y ángulo:\n  %-8s %6s %8s %8s %8s\n", "T", "pasos", "> 10", "> 20", "> 30");
  double tot[3] = {0};
  for(int b = 0; b < 4; b++){ printf("  %-8s %6.0f %8.0f %8.0f %8.0f\n", tName[b], nStep[b], nStepTh[b][0], nStepTh[b][1], nStepTh[b][2]); for(int j = 0; j < 3; j++)tot[j] += nStepTh[b][j]; }
  std::sort(angAll.begin(), angAll.end());
  if(!angAll.empty())printf("Ángulo de los pasos: mediana %.1f, cuartiles %.1f / %.1f grados\n", angAll[angAll.size()/2], angAll[angAll.size()/4], angAll[3*angAll.size()/4]);
  for(int j = 0; j < 3; j++)printf("Sección eficaz quasi-elástica K+ -> K+ por encima de %.0f grados vista por las K que paran (todas las T): %.1f mb\n",
                                    th[j], tot[j]/(nAr*sumL)*1e27);
  return 0;
}
