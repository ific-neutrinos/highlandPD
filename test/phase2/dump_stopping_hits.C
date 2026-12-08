// dE/dx frente a rango residual (8-dic-2026): vuelca, de minitrees del módulo (datos o MC), las trazas de la beam slice que
// no son la partícula del haz, con los dos extremos dentro del volumen activo, y para cada una los hits del plano de colección
// (dE/dx, dQ/dx, rango residual) con la topología (longitud, hijas, CNN) y la verdad (PDG, proceso y momento final). La
// selección de los protones que paran se hace después, sobre este árbol, SIN usar el dE/dx (comparar_dedx_rr.C).
// Sin correcciones: el dE/dx tal como viene del minitree (pandoracali).
//
//   root -l -b -q 'test/phase2/run_dump_stopping_hits.C("lista.txt", "salida.root")'
#include "pdDataClasses.hxx"
#include "TFile.h"
#include "TTree.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace dsh {
  const double kActive[6] = {-360., 360., 0., 607.5, 0., 695.};
  double Faces(const Float_t* p){
    if(p[0] < -900)return -999;
    return std::min({p[0]-kActive[0], kActive[1]-p[0], p[1]-kActive[2], kActive[3]-p[1], p[2]-kActive[4], kActive[5]-p[2]});
  }
}

int dump_stopping_hits(const char* list, const char* out, Long64_t maxEv = -1){
  using namespace dsh;
  std::vector<std::string> files; { std::ifstream in(list); std::string l; while(std::getline(in, l))if(!l.empty() && l[0] != '#')files.push_back(l); }
  TFile fo(out, "RECREATE");
  TTree* t = new TTree("trk", "trazas de la beam slice con sus hits del plano de colección");
  Int_t run, subrun, evt, isMC, ndau, nhits, tpdg, tproc, tbeam; Float_t length, fstart, fend, cnnTrk, cnnEM, cnnMich, chi2p, chi2mu, prangeP, tmomEnd, tend[3];
  std::vector<float> dedx, dqdx, rr;
  t->Branch("run", &run); t->Branch("subrun", &subrun); t->Branch("evt", &evt); t->Branch("isMC", &isMC);
  t->Branch("length", &length); t->Branch("faces_start", &fstart); t->Branch("faces_end", &fend); t->Branch("ndau", &ndau);
  t->Branch("cnn_trk", &cnnTrk); t->Branch("cnn_em", &cnnEM); t->Branch("cnn_michel", &cnnMich);
  t->Branch("chi2p", &chi2p); t->Branch("chi2mu", &chi2mu); t->Branch("prange_p", &prangeP); t->Branch("nhits", &nhits);
  t->Branch("truepdg", &tpdg); t->Branch("trueprocend", &tproc); t->Branch("truemomend", &tmomEnd); t->Branch("trueend", tend, "trueend[3]/F");
  t->Branch("dedx", &dedx); t->Branch("dqdx", &dqdx); t->Branch("rr", &rr);
  Long64_t nEv = 0;
  for(auto& fn : files){
    TFile* f = TFile::Open(fn.c_str()); if(!f || f->IsZombie()){ std::cerr << "no abre " << fn << std::endl; continue; }
    TTree* mt = (TTree*)f->Get("highlandana/MiniTree"); if(!mt)mt = (TTree*)f->Get("MiniTree");
    if(!mt){ std::cerr << "sin MiniTree " << fn << std::endl; f->Close(); continue; }
    AnaSpill* spill = new AnaSpill(); mt->SetBranchAddress("Spill", &spill);
    for(Long64_t i = 0; i < mt->GetEntries(); i++){
      if(maxEv >= 0 && nEv >= maxEv)break;
      mt->GetEntry(i); spill->CopyVectorsIntoArrays(); spill->RedoLinks(); nEv++;
      if(spill->Bunches.empty() || !spill->EventInfo)continue;
      AnaBunch* bunch = static_cast<AnaBunch*>(spill->Bunches[0]);
      run = spill->EventInfo->Run; subrun = spill->EventInfo->SubRun; evt = spill->EventInfo->Event; isMC = spill->GetIsMC();
      // beam slice: la de la partícula del haz
      // beam slice = BeamOrigin (la partícula del haz de Pandora, isPandora, y sus descendientes); se salta la del haz
      for(auto* pc : bunch->Particles){
        auto* p = static_cast<AnaParticlePD*>(pc);
        if(!p->BeamOrigin || p->isPandora || p->Type != AnaParticlePD::kTrack)continue;
        if(p->Hits[2].size() < 5)continue;
        fstart = Faces(p->PositionStart); fend = Faces(p->PositionEnd);
        if(fstart < 10 || fend < 10)continue;
        length = p->Length; ndau = p->DaughtersIDs.size(); nhits = p->Hits[2].size();
        cnnTrk = p->CNNscore[0]; cnnEM = p->CNNscore[1]; cnnMich = p->CNNscore[2];
        chi2p = p->Chi2Proton; chi2mu = p->Chi2Muon; prangeP = p->RangeMomentum[0];
        auto* tp = static_cast<AnaTrueParticlePD*>(p->TrueObject);
        tpdg = tp ? tp->PDG : 0; tproc = tp ? (int)tp->ProcessEnd : -1; tmomEnd = tp ? tp->MomentumEnd : -1;
        for(int k = 0; k < 3; k++)tend[k] = tp ? tp->PositionEnd[k] : -999;
        dedx.clear(); dqdx.clear(); rr.clear();
        for(auto& h : p->Hits[2]){ dedx.push_back(h.dEdx); dqdx.push_back(h.dQdx); rr.push_back(h.ResidualRange); }
        t->Fill();
      }
    }
    delete spill; f->Close();
  }
  std::cout << "eventos " << nEv << ", trazas " << t->GetEntries() << std::endl;
  fo.cd(); t->Write(); fo.Close();
  return 0;
}
