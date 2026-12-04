// Revisión del uso del SCE en los minitrees (4-dic-2026), datos y MC:
//  1. Hits de calorimetría: corrección de LArSoft (Position - Position_NoSCE) y si nuestro SpaceCharge (mapa de
//     pdUtils.SCE.MapFile, GetCalPosOffsets con el TPCid del hit, convención x - ox, y + oy, z + oz) la reproduce.
//  2. Puntos de trayectoria y extremos de las partículas: ¿vienen corregidos del módulo o no?
//  3. Longitud de las trazas tras corregir los puntos de trayectoria (como ParticlePositionSCECorrection), frente a la
//     reconstruida y al RR máximo de la calorimetría (corregida en LArSoft); trazas de 40-70 cm (mu de B, ~54 cm).
//  4. Cambio de la dirección inicial al corregir.
//  5. ApplyParticlePositionCorrection (partículas sin puntos de trayectoria) usa TPCid = 1 para los dos extremos.
#include "pdDataClasses.hxx"
#include "pdAnalysisUtils.hxx"
#include "pdServiceManager.hxx"
#include "SpaceCharge.hxx"
#include "Parameters.hxx"
#include "minitree_loop.h"
#include "TChain.h"
#include "TVector3.h"
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>

namespace scechk {
  struct Acc { double n = 0, s = 0, s2 = 0; void add(double x){ n++; s += x; s2 += x*x; }
    double mean() const { return n ? s/n : 0; } double rms() const { return n ? std::sqrt(std::max(0., s2/n - mean()*mean())) : 0; } };
  double Q(std::vector<double> v, double f){ if(v.empty())return -999; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(f*v.size()))]; }
  std::vector<std::string> Files(const char* in){ std::vector<std::string> f; std::ifstream s(in); std::string l; while(std::getline(s, l))if(!l.empty() && l[0] != '#')f.push_back(l); return f; }
  struct Res {
    Acc dLAr[3], dOurs[3], resid[3], tpDiff, startVsTP, endVsTP, dirAngle, lenRatio, rrRatio, rrRatioCorr, chordRatio, lenRatioClean, lenRatioRaw, fBadTPC, hitPathRatio, hitChordRatio, tpcSignOK;
    std::vector<double> lenR, rrR, residAbs;
    long nTrk = 0, nNoTP = 0, nNoTPpos = 0;
  };
  void Run(const char* list, Res& r, Long64_t maxEntries){
    const SpaceCharge& sce = pd::services().SCE();
    std::vector<std::string> files = Files(list);
    TChain ch("highlandana/MiniTree"); for(auto& f : files)ch.Add(f.c_str());
    AnaSpillPD* spill = nullptr; ch.SetBranchAddress("Spill", &spill);
    LoopMiniTree(ch, spill, maxEntries, files.size(), [&](AnaSpillPD* s){
      if(s->Bunches.empty())return;
      AnaBunch* b = static_cast<AnaBunch*>(s->Bunches[0]);
      for(AnaParticleB* pb : b->Particles){
        AnaParticlePD* p = static_cast<AnaParticlePD*>(pb);
        if(p->Type != AnaParticlePD::kTrack)continue;
        // 1. hits
        for(const AnaHitPD& h : p->Hits[2]){
          if(h.Position_NoSCE.X() < -900 || h.Position.X() < -900)continue;
          if(std::abs(h.Position_NoSCE.X()) > 5)r.tpcSignOK.add(pdAnaUtils::GetPosTPCid(h.Position_NoSCE) == h.TPCid);
          const TVector3 o = sce.GetCalPosOffsets(h.Position_NoSCE, h.TPCid);
          const TVector3 ours(h.Position_NoSCE.X() - o.X(), h.Position_NoSCE.Y() + o.Y(), h.Position_NoSCE.Z() + o.Z());
          for(int k = 0; k < 3; k++){ r.dLAr[k].add(h.Position[k] - h.Position_NoSCE[k]); r.dOurs[k].add(ours[k] - h.Position_NoSCE[k]); r.resid[k].add(ours[k] - h.Position[k]); }
          r.residAbs.push_back((ours - h.Position).Mag());
        }
        // 2. puntos de trayectoria y extremos
        int first = -1, last = -1;
        for(int i = 0; i < (int)p->TrjPoints.size(); i++)if(p->TrjPoints[i].IsValid()){ if(first < 0)first = i; last = i; }
        if(first < 0){ r.nNoTP++; if(p->PositionStart[0] > 20 || p->PositionEnd[0] > 20)r.nNoTPpos++; continue; }
        r.nTrk++;
        for(auto& tp : p->TrjPoints)if(tp.IsValid())r.tpDiff.add((tp.Position - tp.Position_NoSCE).Mag());
        const TVector3 ps(p->PositionStart[0], p->PositionStart[1], p->PositionStart[2]), pe(p->PositionEnd[0], p->PositionEnd[1], p->PositionEnd[2]);
        r.startVsTP.add((ps - p->TrjPoints[first].Position_NoSCE).Mag()); r.endVsTP.add((pe - p->TrjPoints[last].Position_NoSCE).Mag());
        // 3 y 4. corrección como ParticlePositionSCECorrection, en una copia
        if(p->Length < 40 || p->Length > 70)continue;
        AnaParticlePD* c = p->Clone();
        sce.ApplyTrjPointPositionCorrection(c); sce.ApplyTrjPointDirectionCorrection(c);
        const double Lc = pdAnaUtils::ComputeTrackLengthFromTrajectoryPoints(c);
        pdAnaUtils::ComputeParticlePositionAndDirection(c);
        const TVector3 d0(p->DirectionStart[0], p->DirectionStart[1], p->DirectionStart[2]), d1(c->DirectionStart[0], c->DirectionStart[1], c->DirectionStart[2]);
        if(d0.Mag() > 0.5 && d1.Mag() > 0.5)r.dirAngle.add(d0.Angle(d1)*180/M_PI);
        double rrMax = -1; for(const AnaHitPD& h : p->Hits[2])if(h.ResidualRange > rrMax)rrMax = h.ResidualRange;
        r.lenRatio.add(Lc/p->Length); r.lenR.push_back(Lc/p->Length);
        { // diagnóstico: cuerda corregida / sin corregir, puntos sin TPC (sin corrección), longitud sin corregir recalculada
          int nv = 0, nbad = 0; double Lraw = 0; TVector3 prev; bool hp = false;
          for(auto& tp : p->TrjPoints){ if(!tp.IsValid())continue; nv++; if(pdAnaUtils::GetPosTPCid(tp.Position_NoSCE) < 0)nbad++;
            if(hp)Lraw += (tp.Position_NoSCE - prev).Mag(); prev = tp.Position_NoSCE; hp = true; }
          r.fBadTPC.add(nv ? double(nbad)/nv : 0);
          r.lenRatioRaw.add(Lraw/p->Length);
          const TVector3 c0 = c->TrjPoints[first].Position, c1 = c->TrjPoints[last].Position;
          const TVector3 u0 = p->TrjPoints[first].Position_NoSCE, u1 = p->TrjPoints[last].Position_NoSCE;
          r.chordRatio.add((c1 - c0).Mag()/(u1 - u0).Mag());
          if(nbad == 0)r.lenRatioClean.add(Lc/Lraw);
          // los mismos con los hits (corrección de LArSoft): camino y cuerda corregidos / sin corregir, por RR
          std::vector<const AnaHitPD*> hs; for(const AnaHitPD& h : p->Hits[2])if(h.ResidualRange >= 0 && h.Position.X() > -900 && h.Position_NoSCE.X() > -900)hs.push_back(&h);
          std::sort(hs.begin(), hs.end(), [](const AnaHitPD* a, const AnaHitPD* b){ return a->ResidualRange < b->ResidualRange; });
          if(hs.size() > 10){ double pc = 0, pu = 0; for(size_t i = 1; i < hs.size(); i++){ pc += (hs[i]->Position - hs[i-1]->Position).Mag(); pu += (hs[i]->Position_NoSCE - hs[i-1]->Position_NoSCE).Mag(); }
            r.hitPathRatio.add(pc/pu); r.hitChordRatio.add((hs.back()->Position - hs.front()->Position).Mag()/(hs.back()->Position_NoSCE - hs.front()->Position_NoSCE).Mag()); }
        }
        if(rrMax > 0){ r.rrRatio.add(rrMax/p->Length); r.rrRatioCorr.add(rrMax/Lc); r.rrR.push_back(rrMax/p->Length); }
        delete c;
      }
    });
  }
  void Print(const char* name, const Res& r){
    printf("\n===== %s =====\n", name);
    const char* ax = "xyz";
    printf("1. Hits del plano 2 (%.0f): corrección de LArSoft (Position - Position_NoSCE), la nuestra y la diferencia (cm)\n", r.dLAr[0].n);
    for(int k = 0; k < 3; k++)printf("   %c: LArSoft media %+7.3f rms %6.3f | nuestra media %+7.3f rms %6.3f | nuestra - LArSoft media %+7.4f rms %6.4f\n",
                                       ax[k], r.dLAr[k].mean(), r.dLAr[k].rms(), r.dOurs[k].mean(), r.dOurs[k].rms(), r.resid[k].mean(), r.resid[k].rms());
    printf("   |nuestra - LArSoft|: mediana %.4f, 95 %% %.4f, 99 %% %.4f cm\n", Q(r.residAbs, 0.5), Q(r.residAbs, 0.95), Q(r.residAbs, 0.99));
    printf("2. Trazas con puntos de trayectoria: %ld (sin puntos: %ld, de ellas con un extremo en x > 20: %ld)\n", r.nTrk, r.nNoTP, r.nNoTPpos);
    printf("   |tp.Position - tp.Position_NoSCE| media %.4f cm (0 = el módulo no los corrige)\n", r.tpDiff.mean());
    printf("   |PositionStart - primer tp (NoSCE)| media %.4f; |PositionEnd - último tp (NoSCE)| media %.4f cm\n", r.startVsTP.mean(), r.endVsTP.mean());
    printf("3. Trazas de 40-70 cm (%.0f): L corregida / L reconstruida media %.4f rms %.4f (cuantiles 5/50/95 %%: %.4f %.4f %.4f)\n",
           r.lenRatio.n, r.lenRatio.mean(), r.lenRatio.rms(), Q(r.lenR, 0.05), Q(r.lenR, 0.5), Q(r.lenR, 0.95));
    printf("   RR máximo (calorimetría) / L reconstruida media %.4f rms %.4f (mediana %.4f); / L corregida media %.4f rms %.4f\n",
           r.rrRatio.mean(), r.rrRatio.rms(), Q(r.rrR, 0.5), r.rrRatioCorr.mean(), r.rrRatioCorr.rms());
    printf("   diagnóstico: L sin corregir recalculada con los puntos / Length %.4f; cuerda corregida / sin corregir %.4f rms %.4f; fracción de puntos sin TPC %.4f; L corregida / sin corregir en trazas con todos los puntos en un TPC %.4f (N %.0f)\n",
           r.lenRatioRaw.mean(), r.chordRatio.mean(), r.chordRatio.rms(), r.fBadTPC.mean(), r.lenRatioClean.mean(), r.lenRatioClean.n);
    printf("   hits de las mismas trazas (LArSoft): camino corregido / sin corregir %.4f rms %.4f; cuerda %.4f rms %.4f\n", r.hitPathRatio.mean(), r.hitPathRatio.rms(), r.hitChordRatio.mean(), r.hitChordRatio.rms());
    printf("   GetPosTPCid(Position_NoSCE) == hit.TPCid en el %.4f de los hits (|x| > 5 cm)\n", r.tpcSignOK.mean());
    printf("4. Cambio de la dirección inicial al corregir: media %.2f grados, rms %.2f\n", r.dirAngle.mean(), r.dirAngle.rms());
  }
}

int sce_check_impl(const char* dataList, const char* mcList, Long64_t maxEntries){
  using namespace scechk;
  ND::params().SetReadParamOverrideFilePointPassed();
  Res rd, rm;
  Run(dataList, rd, maxEntries); Run(mcList, rm, maxEntries);
  Print("DATOS", rd); Print("MC", rm);
  // 5. ApplyParticlePositionCorrection con TPCid = 1: puntos en x > 0
  const SpaceCharge& sce = pd::services().SCE();
  printf("\n5. GetCalPosOffsets en puntos de x > 0 con TPCid = 1 (lo que hace ApplyParticlePositionCorrection) y con el TPCid correcto:\n");
  for(double x : {10., 50., 150., 300.}){ const TVector3 p(x, 300, 300);
    const TVector3 o1 = sce.GetCalPosOffsets(p, 1), o2 = sce.GetCalPosOffsets(p, pdAnaUtils::GetPosTPCid(p));
    printf("   x = %5.0f: TPCid 1 -> (%+.2f, %+.2f, %+.2f); TPCid %d -> (%+.2f, %+.2f, %+.2f)\n", x, o1.X(), o1.Y(), o1.Z(), pdAnaUtils::GetPosTPCid(p), o2.X(), o2.Y(), o2.Z()); }
  return 0;
}
