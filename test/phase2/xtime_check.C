// Relación entre el tiempo del pulso (PeakTime, ticks) y la x de los hits con calorimetría (Position, con SCE, y Position_NoSCE)
// en el plano de colección, por lado de deriva (14-dic-2026): para dar x a los hits sin calorimetría (HitsNoCalo, no asociados)
// en la escala de la carga de los datos por run y deriva (RecombinationDataCorrection). Ajuste lineal |x| = c0 + c1 PeakTime.
//   root -l -b -q 'test/phase2/run_xtime_check.C("lista.txt")'
#include "pdDataClasses.hxx"
#include "TFile.h"
#include "TTree.h"
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <cmath>
#include <cstdio>

int xtime_check(const char* list, Long64_t maxEv = 2000){
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  // sumas para el ajuste lineal por lado (0: x < 0, 1: x > 0) y por x (0: Position, 1: Position_NoSCE)
  double S[2][2] = {{0}}, Sx[2][2] = {{0}}, Sy[2][2] = {{0}}, Sxx[2][2] = {{0}}, Sxy[2][2] = {{0}}, Syy[2][2] = {{0}};
  Long64_t nEv = 0;
  std::vector<double> tt[2], xx[2];
  for(auto& fn : files){
    if(nEv >= maxEv)break;
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie())continue;
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree"); if(!mt){ f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries() && nEv < maxEv; i++){
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks(); nEv++;
      if(spill->Bunches.empty())continue;
      AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill->Bunches[0]);
      for(auto* pc : bunch->Particles){
        AnaParticlePD* p = static_cast<AnaParticlePD*>(pc);
        for(const AnaHitPD& h : p->Hits[2]){
          if(h.PeakTime <= 0)continue;
          for(int v = 0; v < 2; v++){
            const double x = v == 0 ? h.Position.X() : h.Position_NoSCE.X();
            if(std::fabs(x) > 400 || x == 0)continue;
            const int side = x < 0 ? 0 : 1; const double t = h.PeakTime, y = std::fabs(x);
            S[side][v]++; Sx[side][v] += t; Sy[side][v] += y; Sxx[side][v] += t*t; Sxy[side][v] += t*y; Syy[side][v] += y*y;
            if(v == 1 && tt[side].size() < 200000){ tt[side].push_back(t); xx[side].push_back(y); }
          }
        }
      }
    }
    f->Close();
  }
  printf("eventos %lld\n", nEv);
  for(int side = 0; side < 2; side++)for(int v = 0; v < 2; v++){
    const double n = S[side][v]; if(n < 100)continue;
    const double det = n*Sxx[side][v] - Sx[side][v]*Sx[side][v];
    const double c1 = (n*Sxy[side][v] - Sx[side][v]*Sy[side][v])/det, c0 = (Sy[side][v] - c1*Sx[side][v])/n;
    const double rms = std::sqrt(std::max(0., (Syy[side][v] - 2*c0*Sy[side][v] - 2*c1*Sxy[side][v] + n*c0*c0 + 2*c0*c1*Sx[side][v] + c1*c1*Sxx[side][v])/n));
    printf("lado %s, %s: %.0f hits, |x| = %.3f + %.6f PeakTime, rms %.2f cm (anodo en t = %.1f ticks si |x|=358.6)\n", side ? "x>0" : "x<0", v ? "NoSCE" : "SCE", n, c0, c1, rms, (358.6 - c0)/c1);
  }
  // residuos por intervalo de tiempo con el ajuste NoSCE
  return 0;
}
