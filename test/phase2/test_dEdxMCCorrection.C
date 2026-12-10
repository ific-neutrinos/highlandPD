// 10-dic-2026: comprobación de dEdxMCCorrection en minitrees de MC (local).
//  (1) cierre de la cadena del MC: dE/dx guardado frente a ModBox(dQdx/C_cal, E local) en los hits sin corregir
//  (2) con una tabla sin smearing (noSmearFile): dE/dx corregido de la clase frente a la fórmula de las macros
//      (fData(r_Q(Q)*Q), E fijo 0,525) y r_Q aplicado (dQdx'/dQdx frente a RQ)
//  (3) con la tabla nominal: anchura relativa de dQdx'/dQdx/r_Q por intervalo de ángulo (debe ser ~ sqrt(traza^2 + hit^2))
//   root -l -b -q 'test/phase2/run_test_dEdxMCCorrection.C("lista_mc.txt", "tabla_sin_smearing.dat")'
#include "pdDataClasses.hxx"
#include "Parameters.hxx"
#include "ParticlePositionSCECorrection.hxx"
#include "dEdxMCCorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "pdServiceManager.hxx"
#include "Calorimetry.hxx"
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int test_dEdxMCCorrection(const char* list, const char* noSmearFile, Long64_t maxEv = 300){
  ND::params().SetReadParamOverrideFilePointPassed();
  ParticlePositionSCECorrection sce;
  dEdxMCCorrection corr0(noSmearFile), corrN;
  const Calorimetry& cal = pd::services().Calo();
  const CaloContext ctx = cal.NominalContext();
  const double kRho = 1.38877, kW = 23.6e-6, kE = 0.525;
  auto fMC = [&](double q){ const double b = 0.212/(kRho*kE); return (std::exp(b*kW*q*1e4) - 0.93)/b; };
  auto fData = [&](double q){ const double d0 = fMC(q), u = 0.93 + 0.212*d0/(kRho*kE); if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195; };
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  double s1 = 0, s1q = 0; long n1 = 0;            // (1) dE/dx guardado / ModBox(Q, E local)
  double s2 = 0, s2q = 0, s2m = 0; long n2 = 0;   // (2) dE/dx clase / macro; r aplicado / RQ
  double s3[5] = {0}, s3q[5] = {0}; long n3[5] = {0};
  Long64_t nEv = 0;
  for(auto& fn : files){
    if(nEv >= maxEv)break;
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie())continue;
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree"); if(!mt){ f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries() && nEv < maxEv; i++){
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks(); nEv++;
      if(spill->Bunches.empty() || !spill->GetIsMC())continue;
      AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill->Bunches[0]);
      for(auto* pc : bunch->Particles)pc->Original = pc;
      sce.Apply(*spill);
      // copias de los hits sin corregir
      std::vector<std::vector<AnaHitPD> > h0;
      for(auto* pc : bunch->Particles)h0.push_back(static_cast<AnaParticlePD*>(pc)->Hits[2]);
      for(auto& v : h0)for(auto& h : v){
        if(h.dQdx <= 0 || h.dEdx <= 0 || h.dEdx > 50)continue;
        const double E = cal.GetLocalEfield(h, ctx), beta = 0.212/(kRho*E);
        const double d = (std::exp(beta*(1000./4.237e7)*h.dQdx/1.0156e-3) - 0.93)/beta;
        const double r = h.dEdx/d; s1 += r; s1q += r*r; n1++;
      }
      // (2) sin smearing
      corr0.Apply(*spill);
      for(size_t ip = 0; ip < bunch->Particles.size(); ip++){
        AnaParticlePD* p = static_cast<AnaParticlePD*>(bunch->Particles[ip]);
        const int ib = corr0.AngleBin(std::atan2(std::fabs(p->PositionEnd[0] - p->PositionStart[0]), std::fabs(p->PositionEnd[2] - p->PositionStart[2]))*180/M_PI);
        for(size_t k = 0; k < p->Hits[2].size() && k < h0[ip].size(); k++){
          const AnaHitPD &a = h0[ip][k], &b = p->Hits[2][k];
          if(a.dQdx <= 0 || a.dEdx <= 0 || a.dEdx > 50)continue;
          const double q = a.dQdx/1.0156e-3*1e-4, rq = corr0.RQ(ib, q);
          const double rr = b.dQdx/a.dQdx/rq; s2m += rr; 
          const double x = b.dEdx/fData(rq*q); s2 += x; s2q += x*x; n2++;
        }
        p->Hits[2] = h0[ip];
      }
      // (3) nominal
      corrN.Apply(*spill);
      for(size_t ip = 0; ip < bunch->Particles.size(); ip++){
        AnaParticlePD* p = static_cast<AnaParticlePD*>(bunch->Particles[ip]);
        const int ib = corrN.AngleBin(std::atan2(std::fabs(p->PositionEnd[0] - p->PositionStart[0]), std::fabs(p->PositionEnd[2] - p->PositionStart[2]))*180/M_PI);
        for(size_t k = 0; k < p->Hits[2].size() && k < h0[ip].size(); k++){
          const AnaHitPD &a = h0[ip][k], &b = p->Hits[2][k];
          if(a.dQdx <= 0)continue;
          const double q = a.dQdx/1.0156e-3*1e-4; if(q > 16)continue;
          const double u = b.dQdx/a.dQdx/corrN.RQ(ib, q) - 1; s3[ib] += u; s3q[ib] += u*u; n3[ib]++;
        }
      }
      for(auto* pc : bunch->Particles)pc->Original = nullptr;
    }
    delete spill; f->Close();
  }
  auto M = [](double s, long n){ return n ? s/n : 0; };
  auto R = [](double s, double sq, long n){ return n ? std::sqrt(std::max(0., sq/n - s*s/n/n)) : 0; };
  printf("eventos %lld\n", nEv);
  printf("(1) dE/dx MC guardado / ModBox(dQdx/Ccal, E local): media %.5f, RMS %.5f (%ld hits)\n", M(s1, n1), R(s1, s1q, n1), n1);
  printf("(2) sin smearing: dQdx'/dQdx/RQ media %.6f; dE/dx clase / macro (E 0,525): media %.4f, RMS %.4f (%ld hits)\n", M(s2m, n2), M(s2, n2), R(s2, s2q, n2), n2);
  printf("(3) nominal: dQdx'/dQdx/RQ - 1 por intervalo (Q < 16): media / RMS\n");
  for(int ib = 0; ib < 5; ib++)printf("    ib %d: %.4f / %.4f (%ld)\n", ib, M(s3[ib], n3[ib]), R(s3[ib], s3q[ib], n3[ib]), n3[ib]);
  return 0;
}
