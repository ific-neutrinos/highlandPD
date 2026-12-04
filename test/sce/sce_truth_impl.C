// Prueba con la verdad del MC (4-dic-2026): ¿la corrección geométrica del SCE acerca los extremos y la cuerda reconstruidos a los true? Trazas que paran, pureza > 0,8, dentro y fuera de la beam slice. Cargar libhighlandPD y compilar con ACLiC como test/sce/sce_check.C.
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include "SpaceCharge.hxx"
#include "Parameters.hxx"
#include "minitree_loop.h"
#include <fstream>
void sce_truth_impl(const char* list){
  ND::params().SetReadParamOverrideFilePointPassed();
  const SpaceCharge& sce = pd::services().SCE();
  std::vector<std::string> files; std::ifstream s(list); std::string l; while(std::getline(s,l))if(!l.empty())files.push_back(l);
  TChain ch("highlandana/MiniTree"); for(auto& f : files)ch.Add(f.c_str());
  AnaSpillPD* spill = nullptr; ch.SetBranchAddress("Spill", &spill);
  // [0] sin corregir, [1] corregido; para trazas en la beam slice y fuera, con verdad de pureza > 0,8
  double n[2] = {0,0}, dS[2][2] = {{0}}, dE[2][2] = {{0}}, rL[2][2] = {{0}}, rL2[2][2] = {{0}};
  std::vector<double> lr[2][2];
  LoopMiniTree(ch, spill, -1, files.size(), [&](AnaSpillPD* sp){ if(sp->Bunches.empty())return;
    for(AnaParticleB* pb : static_cast<AnaBunch*>(sp->Bunches[0])->Particles){ AnaParticlePD* p = static_cast<AnaParticlePD*>(pb);
      if(p->Type != AnaParticlePD::kTrack || p->TrjPoints.empty() || p->Length < 20)continue;
      const AnaTrueParticlePD* t = static_cast<const AnaTrueParticlePD*>(p->TrueObject);
      if(!t || p->TruePur < 0.8)continue;
      // solo partículas que paran dentro (el extremo true dentro del TPC) para comparar la longitud
      const TVector3 ts(t->Position[0], t->Position[1], t->Position[2]), te(t->PositionEnd[0], t->PositionEnd[1], t->PositionEnd[2]);
      if(std::abs(te.X()) > 340 || te.Y() < 20 || te.Y() > 590 || te.Z() < 20 || te.Z() > 670)continue;
      if(std::abs(ts.X()) > 340 || ts.Y() < 20 || ts.Y() > 590 || ts.Z() < 20 || ts.Z() > 670)continue;
      const int k = p->BeamOrigin ? 0 : 1;
      AnaParticlePD* c = p->Clone(); sce.ApplyTrjPointPositionCorrection(c); sce.ApplyTrjPointDirectionCorrection(c); pdAnaUtils::ComputeParticlePositionAndDirection(c);
      const double Lc = pdAnaUtils::ComputeTrackLengthFromTrajectoryPoints(c);
      const TVector3 rs[2] = {TVector3(p->PositionStart[0],p->PositionStart[1],p->PositionStart[2]), TVector3(c->PositionStart[0],c->PositionStart[1],c->PositionStart[2])};
      const TVector3 re[2] = {TVector3(p->PositionEnd[0],p->PositionEnd[1],p->PositionEnd[2]), TVector3(c->PositionEnd[0],c->PositionEnd[1],c->PositionEnd[2])};
      const double Lt = (te - ts).Mag();   // cuerda true
      n[k]++;
      for(int i = 0; i < 2; i++){
        // emparejar extremos por cercanía (la orientación de Pandora puede ir al revés)
        const double a = (rs[i]-ts).Mag() + (re[i]-te).Mag(), b = (rs[i]-te).Mag() + (re[i]-ts).Mag();
        dS[k][i] += std::min((rs[i]-ts).Mag(), (rs[i]-te).Mag()); dE[k][i] += std::min(a, b)/2;
        const double Lr = (re[i] - rs[i]).Mag(); rL[k][i] += Lr/Lt; rL2[k][i] += (Lr/Lt)*(Lr/Lt); lr[k][i].push_back(Lr/Lt);
      }
      delete c;
    } });
  for(int k = 0; k < 2; k++){ if(!n[k])continue;
    printf("%s (%.0f trazas que paran, pureza > 0,8):\n", k ? "fuera de la beam slice" : "beam slice", n[k]);
    for(int i = 0; i < 2; i++){ std::vector<double> v = lr[k][i]; std::sort(v.begin(), v.end());
      const double m = rL[k][i]/n[k], r = std::sqrt(rL2[k][i]/n[k] - m*m);
      printf("   %-12s distancia media extremos-true %.2f cm | cuerda reco / true: media %.4f rms %.4f mediana %.4f\n", i ? "corregido" : "sin corregir", dE[k][i]/n[k], m, r, v[v.size()/2]); } }
}
