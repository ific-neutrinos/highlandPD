// 10-dic-2026: hits alrededor de la parada de los candidatos de la beam slice (los que entran en ar_charge10 y ar_nmichel10,
// muCandUtils::HitsAround: plano 2, misma TPC, distancia 2D en (wire, tick) < 10 cm), para decidir cómo corregir en el MC la
// carga de los hits que no son de la traza (ChargeMCCorrection): (i) con el r_Q de la parada del candidato o (ii) con un r_Q
// promediado en ángulo. Un hit por entrada, con su categoría:
//   0 no asociado, 1 hit de calorimetría de otra partícula, 2 hit sin calorimetría de otra partícula, 3 hit propio sin
//   calorimetría, 4 hit propio de calorimetría a < 10 cm de la parada (referencia: es lo que mide r_Q)
// La carga de cada hit va en ADC (Integral) y calibrada con el factor del candidato en su parada (qcal_stop = dQdx*pitch/Integral
// de sus hits a < 5 cm): dq = Integral*qcal_stop (ADC calibrados; / C_cal -> electrones). Como en la producción: SCE geométrico
// y, en datos, recombinación (no toca la carga).
//   root -l -b -q 'test/phase2/run_dump_around_hits.C("lista.txt", "salida.root")'
#include "pdDataClasses.hxx"
#include "Parameters.hxx"
#include "ParticlePositionSCECorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "../../src/secondaryKaonAnalysis/src/muCandidateUtils.hxx"
#include "../../src/secondaryKaonAnalysis/src/secondaryKaonProductionXSSelection.hxx"
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

int dump_around_hits(const char* list, const char* out, Long64_t maxEv = -1){
  ND::params().SetReadParamOverrideFilePointPassed();
  ParticlePositionSCECorrection sceCorr;
  RecombinationDataCorrection recCorr;
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  TFile fo(out, "RECREATE");
  TTree* t = new TTree("hits", "hits a < 10 cm de la parada de los candidatos de la beam slice");
  Int_t isMC, cat, icand, ndau, dauNear, tpdg, run, evt;
  Float_t integral, qcal, dist, cnnMich, thXZ, trMean, chi2p, dedxStop, prange, xStop, hdedx;
  t->Branch("isMC", &isMC); t->Branch("run", &run); t->Branch("evt", &evt); t->Branch("icand", &icand); t->Branch("cat", &cat);
  t->Branch("integral", &integral); t->Branch("qcal", &qcal); t->Branch("dist", &dist); t->Branch("cnn_michel", &cnnMich);
  t->Branch("hdedx", &hdedx);
  t->Branch("thxz", &thXZ); t->Branch("trmean_body", &trMean); t->Branch("chi2p", &chi2p); t->Branch("dedx_stop", &dedxStop);
  t->Branch("prange", &prange); t->Branch("xstop", &xStop); t->Branch("ndau", &ndau); t->Branch("dau_nearstop", &dauNear);
  t->Branch("truepdg", &tpdg);
  Long64_t nEv = 0; int nc = 0;
  for(auto& fn : files){
    if(maxEv >= 0 && nEv >= maxEv)break;
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie()){ std::cerr << "no abre " << fn << std::endl; continue; }
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree");
    if(!mt){ f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries(); i++){
      if(maxEv >= 0 && nEv >= maxEv)break;
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks(); nEv++;
      if(spill->Bunches.empty() || !spill->EventInfo)continue;
      AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill->Bunches[0]);
      isMC = spill->GetIsMC(); run = spill->EventInfo->Run; evt = spill->EventInfo->Event;
      for(auto* pc : bunch->Particles)pc->Original = pc;
      sceCorr.Apply(*spill);
      if(!isMC)recCorr.Apply(*spill);
      for(auto* pc : bunch->Particles)pc->Original = nullptr;
      std::vector<AnaParticlePD*> parts;
      for(auto* pc : bunch->Particles)parts.push_back(static_cast<AnaParticlePD*>(pc));
      const AnaBeamPD* beam = static_cast<AnaBeamPD*>(spill->Beam);
      const AnaTrueParticleB* beamTrue = (beam && beam->BeamParticle) ? static_cast<AnaTrueParticleB*>(beam->BeamParticle->TrueObject) : nullptr;
      const AnaEventInfoPD* info = static_cast<AnaEventInfoPD*>(spill->EventInfo);
      std::vector<AnaParticlePD*> normal; std::vector<std::shared_ptr<AnaParticlePD>> copies;
      muCandUtils::MakeNormalView(parts, info->FullDump, normal, copies);
      muCandUtils::EventContext ctx;
      muCandUtils::MakeContext(ctx, normal, bunch->UnassociatedHits, spill->TrueParticles, beamTrue, isMC);
      for(const AnaParticlePD* p : normal){
        if(!p->BeamOrigin || p->isPandora)continue;
        muCandUtils::Candidate c;
        if(!muCandUtils::Compute(p, ctx, c))continue;
        if(std::max(c.facesA, c.facesB) < 10 || muCandCuts::AxisMin(c) > 150)continue;
        const AnaHitPD* h0 = muCandUtils::EndHit(p, c.stopAtB);
        if(!h0 || c.qcalStop <= 0)continue;
        icand = nc++; qcal = c.qcalStop;
        thXZ = std::atan2(std::abs(c.stopX - c.startX), std::abs(c.stopZ - c.startZ))*180/M_PI;
        trMean = c.trMeanBody; chi2p = c.chi2p; dedxStop = muCandCuts::dEdxStop(c); prange = c.pRange; xStop = c.stopX;
        ndau = c.nDaughters; dauNear = c.dauNearStop; tpdg = c.tPDG;
        auto add = [&](const AnaHitPD& h, int k){
          if(h.WireID.Plane != 2 || h.WireID.TPC != h0->WireID.TPC || h.Integral <= 0)return;
          const double dw = (h.WireID.Wire - h0->WireID.Wire)*muCandUtils::kWirePitch, dt = (h.PeakTime - h0->PeakTime)*muCandUtils::kTickCm;
          const double d = std::hypot(dw, dt); if(d >= 10)return;
          cat = k; integral = h.Integral; dist = d; cnnMich = h.CNN[2]; hdedx = h.dEdx; t->Fill(); };
        std::set<Int_t> own;
        if(p->Hits[2].empty())for(const AnaHitPD& h : muCandUtils::CaloHits(p))own.insert(h.UniqueID);
        for(const AnaParticlePD* q : normal){
          if(q != p){ for(const AnaHitPD& h : q->Hits[2])add(h, 1); for(const AnaHitPD& h : q->HitsNoCalo[2])add(h, 2); }
          else for(const AnaHitPD& h : q->HitsNoCalo[2])if(!own.count(h.UniqueID))add(h, 3);
        }
        for(const AnaHitPD& h : bunch->UnassociatedHits)add(h, 0);
        for(const AnaHitPD& h : muCandUtils::CaloHits(p))add(h, 4);
      }
    }
    delete spill; f->Close();
  }
  std::cout << "eventos " << nEv << ", candidatos " << nc << ", hits " << t->GetEntries() << std::endl;
  fo.cd(); t->Write(); fo.Close();
  return 0;
}
