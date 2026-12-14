// 14-dic-2026: puerta de la saturación con la verdad de la partícula RECO (TrueObject, siempre guardada si está emparejada):
// sat si su partícula true para (MomentumEnd < pStop GeV) y el hit está a < dSat cm de su final true. Fracción de hits con
// Q > 20 (10^4 e/cm) que pasan la puerta: (a) pico de Bragg = rango residual reco < 2 cm de partículas de L > 5 cm (debe ser ~1);
// (b) inicio de partículas largas = rango residual > L - 5 con L > 20 cm (no es Bragg: debe ser ~0). Beam slice y fuera.
#include "pdDataClasses.hxx"
#include "Parameters.hxx"
#include "ParticlePositionSCECorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "TFile.h"
#include "TTree.h"
#include <fstream>
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
int truth_gate(const char* list, double pStop = 0.2, double dSat = 5){
  ND::params().SetReadParamOverrideFilePointPassed();
  ParticlePositionSCECorrection sce;
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  double n[2][2] = {{0}}, g[2][2] = {{0}}, noT[2][2] = {{0}};   // [beam slice][a/b]
  for(auto& fn : files){
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie())continue;
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree"); if(!mt){ f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries(); i++){
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks();
      if(spill->Bunches.empty() || !spill->GetIsMC())continue;
      AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill->Bunches[0]);
      for(auto* pc : bunch->Particles)pc->Original = pc;
      sce.Apply(*spill);
      for(auto* pc : bunch->Particles)pc->Original = nullptr;
      for(auto* pc : bunch->Particles){
        const AnaParticlePD* p = static_cast<AnaParticlePD*>(pc);
        const int b = p->BeamOrigin ? 1 : 0;
        const AnaTrueParticleB* t = static_cast<const AnaTrueParticleB*>(p->TrueObject);
        double L = 0; for(const AnaHitPD& h : p->Hits[2])if(h.ResidualRange > L && h.ResidualRange < 1000)L = h.ResidualRange;
        for(const AnaHitPD& h : p->Hits[2]){
          if(h.dQdx <= 0 || h.dQdx/RecombinationDataCorrection::kCcalMC*1e-4 < 20)continue;
          int s = -1;
          if(h.ResidualRange < 2 && L > 5)s = 0; else if(h.ResidualRange > L - 5 && L > 20)s = 1;
          if(s < 0)continue;
          n[b][s]++;
          if(!t){ noT[b][s]++; continue; }
          const double d = std::sqrt(std::pow(h.Position.X() - t->PositionEnd[0], 2) + std::pow(h.Position.Y() - t->PositionEnd[1], 2) + std::pow(h.Position.Z() - t->PositionEnd[2], 2));
          if(t->MomentumEnd < pStop && d < dSat)g[b][s]++;
        }
      }
    }
    f->Close();
  }
  const char* bn[2] = {"fuera de la beam slice", "beam slice"}; const char* sn[2] = {"(a) pico de Bragg (rr < 2)", "(b) inicio de trazas largas"};
  for(int b = 1; b >= 0; b--)for(int s = 0; s < 2; s++)printf("%-24s %-30s hits Q>20: %6.0f  sin verdad %5.1f %%  pasan la puerta %5.1f %%\n", bn[b], sn[s], n[b][s],
    100*noT[b][s]/std::max(1., n[b][s]), 100*g[b][s]/std::max(1., n[b][s]));
  return 0;
}
