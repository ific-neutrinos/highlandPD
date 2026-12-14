// 14-dic-2026: ¿hay verdad suficiente en los minitrees de MC para aplicar la saturación de la carga solo en el pico de Bragg
// verdadero? Para los hits del plano 2 de las partículas (y trazas forzadas), por intervalos de Q (10^4 e/cm, carga del MC sin
// corregir): fracción con TrueID en TrueParticles, y de esos, cuántos son de una partícula que para (MomentumEnd < pStop) con
// el hit a < 3 cm de su final true. Con el SCE aplicado (posiciones corregidas) como en la producción.
//   root -l -b -q 'test/phase2/run_truth_coverage.C("around_mc.txt")'
#include "pdDataClasses.hxx"
#include "Parameters.hxx"
#include "ParticlePositionSCECorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "TFile.h"
#include "TTree.h"
#include <map>
#include <algorithm>
#include <vector>
#include <fstream>
#include <cstdio>
#include <cmath>
int truth_coverage(const char* list, double pStop = 0.05, int onlyBeam = 0, double rrMax = 1e9, double dNear = 3){
  // onlyBeam: solo partículas de la beam slice (BeamOrigin); rrMax: solo hits con rango residual reco < rrMax (pico de Bragg)
  ND::params().SetReadParamOverrideFilePointPassed();
  ParticlePositionSCECorrection sce;
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  const int NQ = 5; const double qe[NQ+1] = {0, 10, 15, 20, 25, 1e9};
  double n[NQ] = {0}, nT[NQ] = {0}, nS[NQ] = {0}, nSnear[NQ] = {0}, nStopAny[NQ] = {0};
  std::vector<double> dHi, dSelfHi; std::map<int,int> procHi; int nSelf = 0, nOther = 0; double momEnd[5] = {0};   // MomentumEnd de las partículas true de hits Q > 25: <0.001,<0.01,<0.05,<0.2,>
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
      std::map<int, const AnaTrueParticleB*> tp;
      for(auto* t : spill->TrueParticles)tp[t->ID] = t;
      auto Do = [&](const std::vector<AnaHitPD>& hits, const AnaParticlePD* P){
        const int selfID = (P && P->TrueObject) ? static_cast<const AnaTrueParticleB*>(P->TrueObject)->ID : -999999;
        for(const AnaHitPD& h : hits){
          if(h.dQdx <= 0 || h.ResidualRange >= rrMax)continue;
          const double q = h.dQdx/RecombinationDataCorrection::kCcalMC*1e-4;
          int k = 0; while(k < NQ - 1 && q >= qe[k+1])k++;
          n[k]++;
          auto it = tp.find(h.TrueID); if(it == tp.end())continue;
          nT[k]++;
          const AnaTrueParticleB* t = it->second;
          const bool stops = t->MomentumEnd < pStop;
          if(stops)nStopAny[k]++;
          const double d = std::sqrt(std::pow(h.Position.X() - t->PositionEnd[0], 2) + std::pow(h.Position.Y() - t->PositionEnd[1], 2) + std::pow(h.Position.Z() - t->PositionEnd[2], 2));
          if(stops && d < dNear)nSnear[k]++;
          if(k == NQ - 1 && t->MomentumEnd < 0.2)dHi.push_back(d);
          if(k == NQ - 1){ if(h.TrueID == selfID)nSelf++; else nOther++; }
          if(k == NQ - 1){ procHi[t->ProcessEnd]++; const double m = t->MomentumEnd; momEnd[m < 0.001 ? 0 : m < 0.01 ? 1 : m < 0.05 ? 2 : m < 0.2 ? 3 : 4]++; }
        }
      };
      for(auto* pc : bunch->Particles){ AnaParticlePD* p = static_cast<AnaParticlePD*>(pc); if(onlyBeam && !p->BeamOrigin)continue; Do(p->Hits[2], p); for(auto& ft : p->ForcedTrack)Do(ft.Hits[2], p); }
    }
    f->Close();
  }
  printf("Q (1e4 e/cm)      hits   con verdad   partícula que para   y hit a < 3 cm del final\n");
  for(int k = 0; k < NQ; k++)printf("[%4.0f,%4.0f)  %9.0f   %6.1f %%      %6.1f %%            %6.1f %%\n", qe[k], std::min(qe[k+1], 999.), n[k],
    100*nT[k]/std::max(1., n[k]), 100*nStopAny[k]/std::max(1., n[k]), 100*nSnear[k]/std::max(1., n[k]));
  printf("Q > 25: MomentumEnd <0.001 %.0f, <0.01 %.0f, <0.05 %.0f, <0.2 %.0f, mayor %.0f\nProcessEnd de Q > 25:", momEnd[0], momEnd[1], momEnd[2], momEnd[3], momEnd[4]);
  for(auto& kv : procHi)printf(" %d:%d", kv.first, kv.second); printf("\n");
  std::sort(dHi.begin(), dHi.end());
  if(!dHi.empty())printf("Q > 25, p_end < 0,2: distancia hit - final true: p10 %.1f p25 %.1f p50 %.1f p75 %.1f p90 %.1f cm (n %zu)\n",
    dHi[dHi.size()/10], dHi[dHi.size()/4], dHi[dHi.size()/2], dHi[3*dHi.size()/4], dHi[9*dHi.size()/10], dHi.size());
  printf("TrueID del hit = verdad de su partícula reco: %d, otra: %d\n", nSelf, nOther);
  return 0;
}
