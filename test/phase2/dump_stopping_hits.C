// Muestra de control de protones secundarios que paran (8-dic-2026): vuelca, de minitrees del módulo (datos o MC), las
// trazas de la beam slice (sin la partícula del haz) que son candidatos de secondaryKaonProductionXS (muCandUtils::Compute,
// misma preselección geométrica), con las variables de candidato calculadas con el MISMO código que la producción y los hits
// del plano de colección (dE/dx, dQ/dx, rango residual, carga, pitch). Como en la producción: SCE geométrico
// (ParticlePositionSCECorrection) y, en datos, corrección de recombinación (RecombinationDataCorrection; decisión del usuario,
// 8-dic); en MC con volcado completo, la vista normal (MakeNormalView). La selección de los protones se hace después, sobre
// este árbol, SIN dE/dx (stopping_protons.C).
//
//   root -l -b -q 'test/phase2/run_dump_stopping_hits.C("lista.txt", "salida.root")'
#include "pdDataClasses.hxx"
#include "Parameters.hxx"
#include "ParticlePositionSCECorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "dEdxMCCorrection.hxx"
#include "../../src/secondaryKaonAnalysis/src/muCandidateUtils.hxx"
#include "../../src/secondaryKaonAnalysis/src/secondaryKaonProductionXSSelection.hxx"
#include "TFile.h"
#include "TTree.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// 10-dic: sample = 1: cósmicos que paran CON T0 (fuera de la beam slice, IsClearCosmic, T0, chi2 de mu en [0, 20), como isCos
// de dataMC_bdtcontrol.C) en vez de los secundarios de la beam slice: ancla de la MIP medida en carga (dQdx)
// 14-dic: sample = 3: la partícula del haz (BeamOrigin e isPandora) en vez de los secundarios: protones del haz de 1 GeV, para
// la escala de la carga de los runs de 1 GeV (calib_runscale.C)
// 14-dic: dataScale = tabla de la escala de la carga de datos por run y deriva (dataChargeScale.dat, como ApplyDataChargeScale
// de la producción); "" sin ella
int dump_stopping_hits(const char* list, const char* out, Long64_t maxEv = -1, bool applySCE = true, bool applyRecomb = true, int sample = 0, bool applyMCCorr = true, const char* dataScale = ""){
  // 11-dic: como la producción d01j: en MC dEdxMCCorrection (r_Q en carga, smearing) tras el SCE; en datos recombinación
  // con dataChargeUnits (dQdx en unidades del MC). applyMCCorr = false reproduce la d01i (MC sin corregir, datos sin unidades).
  ND::params().SetReadParamOverrideFilePointPassed();   // permite leer parámetros (mapa del SCE) fuera del bucle de highland
  ParticlePositionSCECorrection* sceCorr = applySCE ? new ParticlePositionSCECorrection() : nullptr;
  RecombinationDataCorrection recCorr(applyMCCorr, dataScale ? dataScale : "");
  dEdxMCCorrection* mcCorr = applyMCCorr ? new dEdxMCCorrection() : nullptr;
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  TFile fo(out, "RECREATE");
  TTree* t = new TTree("trk", "candidatos de la beam slice con sus hits del plano de colección");
  Int_t actPartsStop, run, subrun, evt, isMC, nhits, ndauTrk, ndauShw, dauNear, nDauPandora, stopAtB, nMichOwn, arN[3], arNMich[3], tpdg, tproc, tpdgParent;
  Float_t dEndStop, length, prangeMu, prangeP, facesStart, facesStop, vtxStart, vtxStop, sliceStart, zStart, zStop, cnnTrk, cnnEM, cnnMich,
          chi2p, chi2mu, dedxStop, michelOwn, dauMaxMich, arMich[3], arQ[3], qcalStop, ecalStop, trMean, intPeak, tmomEnd, tpur, tend[3];
  std::vector<float> dedx, dqdx, rr, rrStop, integral, pitch, hx, hy, hz;
  t->Branch("run", &run); t->Branch("subrun", &subrun); t->Branch("evt", &evt); t->Branch("isMC", &isMC);
  t->Branch("length", &length); t->Branch("prange_mu", &prangeMu); t->Branch("prange_p", &prangeP); t->Branch("nhits", &nhits);
  t->Branch("faces_start", &facesStart); t->Branch("faces_stop", &facesStop); t->Branch("zstart", &zStart); t->Branch("zstop", &zStop);
  t->Branch("dend_stop", &dEndStop); t->Branch("act_parts_stop", &actPartsStop); t->Branch("vtx_start", &vtxStart); t->Branch("vtx_stop", &vtxStop); t->Branch("slice_start", &sliceStart); t->Branch("stopatb", &stopAtB);
  t->Branch("ndau", &nDauPandora); t->Branch("ndau_trk", &ndauTrk); t->Branch("ndau_shw", &ndauShw); t->Branch("dau_nearstop", &dauNear);
  t->Branch("dau_maxmichel", &dauMaxMich); t->Branch("michel_own", &michelOwn); t->Branch("nmichel_own", &nMichOwn);
  t->Branch("ar_n", arN, "ar_n[3]/I"); t->Branch("ar_nmichel", arNMich, "ar_nmichel[3]/I"); t->Branch("ar_michel", arMich, "ar_michel[3]/F");
  t->Branch("ar_charge", arQ, "ar_charge[3]/F"); t->Branch("qcal_stop", &qcalStop); t->Branch("ecal_stop", &ecalStop);
  t->Branch("cnn_trk", &cnnTrk); t->Branch("cnn_em", &cnnEM); t->Branch("cnn_michel", &cnnMich);
  t->Branch("chi2p", &chi2p); t->Branch("chi2mu", &chi2mu); t->Branch("dedx_stop", &dedxStop); t->Branch("trmean", &trMean); t->Branch("intpeak", &intPeak);
  t->Branch("truepdg", &tpdg); t->Branch("trueparentpdg", &tpdgParent); t->Branch("trueprocend", &tproc); t->Branch("truemomend", &tmomEnd);
  t->Branch("truepur", &tpur); t->Branch("trueend", tend, "trueend[3]/F");
  t->Branch("dedx", &dedx); t->Branch("dqdx", &dqdx); t->Branch("rr", &rr); t->Branch("rr_stop", &rrStop); t->Branch("integral", &integral); t->Branch("pitch", &pitch);
  // 8-dic: posición del hit (Position), para estudiar el dE/dx datos/MC frente a los ángulos (theta_XZ, theta_YZ, ángulo
  // con el campo de deriva; dirección local con los hits vecinos: Direction no se guarda en los minitrees) y la x de deriva
  t->Branch("hx", &hx); t->Branch("hy", &hy); t->Branch("hz", &hz);
  Float_t t0 = -999, xStop = -999; t->Branch("t0", &t0); t->Branch("xstop", &xStop);
  Long64_t nEv = 0;
  for(auto& fn : files){
    if(maxEv >= 0 && nEv >= maxEv)break;
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie()){ std::cerr << "no abre " << fn << std::endl; continue; }
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree");
    if(!mt){ std::cerr << "sin MiniTree " << fn << std::endl; f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries(); i++){
      if(maxEv >= 0 && nEv >= maxEv)break;
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks(); nEv++;
      if(spill->Bunches.empty() || !spill->EventInfo)continue;
      AnaBunchPD* bunch = static_cast<AnaBunchPD*>(spill->Bunches[0]);
      isMC = spill->GetIsMC();
      // correcciones como en la producción: las clases solo actúan sobre partículas con Original (en highland, la copia sin
      // corregir); aquí se corrige en el sitio, con Original = la propia partícula (la recombinación lee el dE/dx antes de escribirlo)
      for(auto* pc : bunch->Particles)pc->Original = pc;
      if(sceCorr)sceCorr->Apply(*spill);
      if(mcCorr && isMC)mcCorr->Apply(*spill);
      if(applyRecomb && !isMC)recCorr.Apply(*spill);
      for(auto* pc : bunch->Particles)pc->Original = nullptr;
      run = spill->EventInfo->Run; subrun = spill->EventInfo->SubRun; evt = spill->EventInfo->Event;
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
        if(sample == 0 && (!p->BeamOrigin || p->isPandora))continue;   // secundarios de la beam slice (sin la partícula del haz)
        if((sample == 1 || sample == 2) && p->BeamOrigin)continue;       // cósmicos: fuera de la beam slice (2: sin exigir T0)
        if(sample == 3 && !(p->BeamOrigin && p->isPandora))continue;     // la partícula del haz (protones del haz de 1 GeV)
        muCandUtils::Candidate c;
        if(!muCandUtils::Compute(p, ctx, c))continue;
        if((sample == 1 || sample == 2) && !(c.clearCosmic == 1 && (sample == 2 || c.hasT0) && c.chi2mu >= 0 && c.chi2mu < 20))continue;
        t0 = c.t0; xStop = c.stopX;
        if(std::max(c.facesA, c.facesB) < 10 || muCandCuts::AxisMin(c) > 150)continue;   // preselección del módulo, como en xs
        const bool b = c.stopAtB;
        length = c.length; prangeMu = c.pRange; prangeP = p->RangeMomentum[0]; nhits = c.nHits2;
        facesStart = b ? c.facesA : c.facesB; facesStop = b ? c.facesB : c.facesA;
        vtxStart = b ? c.vtxA : c.vtxB; vtxStop = b ? c.vtxB : c.vtxA; sliceStart = b ? c.sliceA : c.sliceB;
        zStart = c.startZ; zStop = c.stopZ; stopAtB = b;
        // 8-dic: aislamiento de la parada: distancia mínima al inicio o al final de otra partícula del evento (vista normal,
        // posiciones con SCE; -1 si no hay ninguna) y cuántas tienen un extremo a < kNear (10) cm (ActivityAt, como en xs)
        { const TVector3 stop(c.stopX, c.stopY, c.stopZ); dEndStop = -1;
          for(const AnaParticlePD* q : normal){
            if(q == p)continue;
            for(const Float_t* e : {q->PositionStart, q->PositionEnd}){
              if(!muCandUtils::Valid(e))continue;
              const double d = (muCandUtils::V(e) - stop).Mag();
              if(dEndStop < 0 || d < dEndStop)dEndStop = d;
            }
          }
          actPartsStop = b ? c.actPartsB : c.actPartsA; }
        nDauPandora = c.nDaughters; ndauTrk = c.nDauTrk; ndauShw = c.nDauShw; dauNear = c.dauNearStop; dauMaxMich = c.dauMaxMichel;
        michelOwn = c.michelOwnStop; nMichOwn = c.nMichelOwnStop;
        for(int r = 0; r < 3; r++){ arN[r] = c.arN[r]; arNMich[r] = c.arNMichel[r]; arMich[r] = c.arMichel[r]; arQ[r] = c.arCharge[r]; }
        qcalStop = c.qcalStop; ecalStop = c.ecalStop;
        cnnTrk = c.cnnTrk; cnnEM = c.cnnEM; cnnMich = c.cnnMichel; chi2p = c.chi2p; chi2mu = c.chi2mu;
        dedxStop = muCandCuts::dEdxStop(c); trMean = c.trMean; intPeak = c.intPeak;
        tpdg = c.tPDG; tpdgParent = c.tParentPDG; tpur = c.tPur;
        auto* tp = static_cast<const AnaTrueParticlePD*>(p->TrueObject);
        tproc = tp ? (int)tp->ProcessEnd : -1; tmomEnd = tp ? tp->MomentumEnd : -1;
        for(int k = 0; k < 3; k++)tend[k] = c.tEnd[k];
        dedx.clear(); dqdx.clear(); rr.clear(); rrStop.clear(); integral.clear(); pitch.clear();
        hx.clear(); hy.clear(); hz.clear();
        // rr: el de la calorimetría (desde el final de Pandora, B); rr_stop: desde la parada elegida (mayor dE/dx), RRMax - rr si es A
        const double rrMax = muCandUtils::RRMax(p);
        for(auto& h : muCandUtils::CaloHits(p)){
          dedx.push_back(h.dEdx); dqdx.push_back(h.dQdx); rr.push_back(h.ResidualRange);
          rrStop.push_back((b || h.ResidualRange < 0) ? h.ResidualRange : rrMax - h.ResidualRange); integral.push_back(h.Integral); pitch.push_back(h.Pitch);
          hx.push_back(h.Position.X()); hy.push_back(h.Position.Y()); hz.push_back(h.Position.Z());
        }
        t->Fill();
      }
    }
    delete spill; f->Close();
  }
  std::cout << "eventos " << nEv << ", trazas " << t->GetEntries() << std::endl;
  fo.cd(); t->Write(); fo.Close();
  return 0;
}
