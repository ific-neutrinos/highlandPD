// Implementación de segment_angles_minitrees.C (se compila con ACLiC).
//
// Pregunta: ¿se ven en los hits crudos las desviaciones de una K+ que se para (dispersión múltiple + elástica hadrónica),
// que los puntos de trayectoria de Pandora borran (measC_angle, 30-nov)? Solo MC, por truth (sin selección):
//   - K+ true que se desintegra en reposo con un mu+ (signal muon); partícula reco: la de más hits del plano 2 cuyo
//     TrueObject es esa K. Control: el mu+ (sin interacción hadrónica; sin trayectoria true: solo reco).
//   - Hits del plano de colección (calorimetría, Hits[2]) de esa partícula, con su rango residual (RR). Posición 2D cruda:
//     u = hilo x 0,4794 cm, v = PeakTime x kTick cm (deriva; el signo no importa para los ángulos). Se descartan los hits
//     de otra partícula true (TrueID distinto) solo en la versión "limpia" (para separar resolución de contaminación).
//   - Segmentos de dRR cm en RR, dentro de un mismo TPC; en cada uno, recta por PCA 2D (>= 3 hits); ángulo entre
//     segmentos consecutivos (orientados del inicio a la parada), con signo (desviación lateral en el plano u-v).
//   - Truth de la K: trayectoria true (TrjPoints) con su RR true (distancia a lo largo hasta el último punto). Para cada
//     segmento, cuerda true entre los puntos a RR de sus bordes, proyectada a (z, x) (u = z, v = x): ángulo true
//     proyectado entre segmentos; y el mayor ángulo 3D entre pasos true dentro de los dos segmentos (tmax3d): separa
//     la dispersión múltiple (tmax3d pequeño) de un golpe (elástica, tmax3d grande).
// Salida: árbol "seg" (un segmento-par por entrada) en outFile, y resumen por pantalla.
#include "kaon_fate_minitrees_impl.C"
#include "minitree_loop.h"
#include "pdAnalysisUtils.hxx"
#include "Parameters.hxx"
#include "pdServiceManager.hxx"
#include "PIDTables.hxx"
#include "TTree.h"
#include "TVector2.h"
#include "TVector3.h"
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

namespace segang {
  const double kPitch = 0.4794;   // cm, plano de colección
  const double kTick = 0.0800;    // cm por tick (0,5 us x ~1,6 mm/us)
  const double kSeg[4] = {2., 3., 4., 6.};

  struct H { double u, v, rr; int tpc, tid; };
  struct Out {
    Int_t pdg, iseg, nh1, nh2, clean, tpc;
    Float_t dseg, rr, ke, len, reco, recoClean, truth, tmax3d, lenTrue;
  };

  // PCA 2D: dirección del segmento, orientada como (último - primero) en el orden de los hits (inicio -> parada)
  bool Fit(const std::vector<H>& h, TVector2& d){
    if(h.size() < 3)return false;
    double mu = 0, mv = 0; for(auto& x : h){ mu += x.u; mv += x.v; } mu /= h.size(); mv /= h.size();
    double suu = 0, svv = 0, suv = 0;
    for(auto& x : h){ suu += (x.u - mu)*(x.u - mu); svv += (x.v - mv)*(x.v - mv); suv += (x.u - mu)*(x.v - mv); }
    const double th = 0.5*std::atan2(2*suv, suu - svv);
    d = TVector2(std::cos(th), std::sin(th));
    const TVector2 span(h.back().u - h.front().u, h.back().v - h.front().v);
    if(span*d < 0)d = TVector2(-d.X(), -d.Y());
    return true;
  }
  double SignedAngle(const TVector2& a, const TVector2& b){   // grados, de a a b
    return std::atan2(a.X()*b.Y() - a.Y()*b.X(), a*b)*180./M_PI;
  }

  // Trayectoria true con RR true; punto interpolado a un RR dado
  struct TT { std::vector<TVector3> x, p; std::vector<double> rr; };
  TT TrueTraj(const AnaTrueParticlePD* t){
    TT r;
    for(auto& q : t->TrjPoints){ r.x.push_back(TVector3(q.Position[0], q.Position[1], q.Position[2])); r.p.push_back(TVector3(q.Momentum[0], q.Momentum[1], q.Momentum[2])); }
    const size_t n = r.x.size(); r.rr.assign(n, 0);
    for(int i = int(n) - 2; i >= 0; i--)r.rr[i] = r.rr[i + 1] + (r.x[i + 1] - r.x[i]).Mag();
    return r;
  }
  bool AtRR(const TT& t, double rr, TVector3& x){
    if(t.x.size() < 2 || rr > t.rr[0] || rr < 0)return false;
    for(size_t i = 0; i + 1 < t.x.size(); i++)if(t.rr[i] >= rr && t.rr[i + 1] <= rr){
      const double f = t.rr[i] > t.rr[i + 1] ? (t.rr[i] - rr)/(t.rr[i] - t.rr[i + 1]) : 0;
      x = t.x[i] + f*(t.x[i + 1] - t.x[i]); return true; }
    return false;
  }
  double MaxStep3D(const TT& t, double rrLo, double rrHi){
    double m = 0;
    for(size_t i = 0; i + 1 < t.p.size(); i++){
      if(t.rr[i] > rrHi || t.rr[i] < rrLo)continue;
      if(t.p[i].Mag() <= 0 || t.p[i + 1].Mag() <= 0)continue;
      m = std::max(m, t.p[i].Angle(t.p[i + 1])*180./M_PI);
    }
    return m;
  }

  struct Study {
    TTree* tree = nullptr; Out o;
    long nK = 0, nKreco = 0, nMu = 0, nMureco = 0, nKtraj = 0;
    void Book(){
      tree = new TTree("seg", "pares de segmentos consecutivos");
      tree->Branch("pdg", &o.pdg); tree->Branch("iseg", &o.iseg); tree->Branch("nh1", &o.nh1); tree->Branch("nh2", &o.nh2);
      tree->Branch("clean", &o.clean); tree->Branch("tpc", &o.tpc); tree->Branch("dseg", &o.dseg); tree->Branch("rr", &o.rr);
      tree->Branch("ke", &o.ke); tree->Branch("len", &o.len); tree->Branch("reco", &o.reco); tree->Branch("recoClean", &o.recoClean);
      tree->Branch("truth", &o.truth); tree->Branch("tmax3d", &o.tmax3d); tree->Branch("lenTrue", &o.lenTrue);
    }
    const AnaParticlePD* Reco(const AnaTrueParticleB* t, const std::vector<AnaParticlePD*>& parts){
      const AnaParticlePD* best = nullptr; size_t nb = 0;
      for(auto p : parts){ auto to = static_cast<const AnaTrueParticleB*>(p->TrueObject); if(!to || to->ID != t->ID)continue;
        if(p->Hits[2].size() > nb){ nb = p->Hits[2].size(); best = p; } }
      return best;
    }
    void Segments(const AnaParticlePD* p, const AnaTrueParticlePD* t, int pdg, const TT* tt){
      std::vector<H> hits;
      for(auto& h : p->Hits[2]){ if(h.ResidualRange < 0)continue;
        hits.push_back({h.WireID.Wire*kPitch, h.PeakTime*kTick, h.ResidualRange, h.WireID.TPC, h.TrueID}); }
      if(hits.size() < 6)return;
      std::sort(hits.begin(), hits.end(), [](const H& a, const H& b){ return a.rr > b.rr; });
      const double rrMax = hits.front().rr;
      for(double ds : kSeg){
        const int ns = int(rrMax/ds);
        std::vector<std::vector<H>> seg(ns), segC(ns);
        for(auto& h : hits){ int k = int(h.rr/ds); if(k >= ns)continue; seg[k].push_back(h); if(h.tid == t->ID)segC[k].push_back(h); }
        // orden inicio -> parada: k decreciente
        for(int k = ns - 1; k >= 1; k--){
          auto& a = seg[k]; auto& b = seg[k - 1];
          if(a.size() < 3 || b.size() < 3)continue;
          auto tpcOf = [](const std::vector<H>& v){ std::map<int, int> c; for(auto& x : v)c[x.tpc]++; int best = -1, n = 0; for(auto& kv : c)if(kv.second > n){ n = kv.second; best = kv.first; } return std::make_pair(best, n == int(v.size())); };
          auto ta = tpcOf(a), tb = tpcOf(b);
          if(!ta.second || !tb.second || ta.first != tb.first)continue;   // dentro de un mismo TPC
          TVector2 da, db; if(!Fit(a, da) || !Fit(b, db))continue;
          o.pdg = pdg; o.iseg = k; o.nh1 = a.size(); o.nh2 = b.size(); o.tpc = ta.first; o.dseg = ds; o.rr = k*ds; o.len = rrMax;
          o.ke = pd::services().PID().GetKEvsRange(pdg == 321 ? "kaon" : "muon").Eval(k*ds);   // MeV
          o.reco = SignedAngle(da, db);
          TVector2 ca, cb; o.clean = (segC[k].size() >= 3 && segC[k - 1].size() >= 3 && Fit(segC[k], ca) && Fit(segC[k - 1], cb)) ? 1 : 0;
          o.recoClean = o.clean ? SignedAngle(ca, cb) : -999;
          o.truth = -999; o.tmax3d = -1; o.lenTrue = tt && !tt->rr.empty() ? tt->rr[0] : -1;
          if(tt){
            TVector3 x0, x1, x2;
            if(AtRR(*tt, (k + 1)*ds, x0) && AtRR(*tt, k*ds, x1) && AtRR(*tt, (k - 1)*ds, x2)){
              const TVector2 ta2((x1 - x0).Z(), (x1 - x0).X()), tb2((x2 - x1).Z(), (x2 - x1).X());
              if(ta2.Mod() > 0 && tb2.Mod() > 0)o.truth = SignedAngle(ta2, tb2);
              o.tmax3d = MaxStep3D(*tt, (k - 1)*ds, (k + 1)*ds);
            }
          }
          tree->Fill();
        }
      }
    }
    void Process(AnaSpillPD* spill){
      const AnaEventInfoPD* info = static_cast<AnaEventInfoPD*>(spill->EventInfo);
      if(!info || !info->IsMC || spill->Bunches.empty())return;
      std::vector<AnaParticlePD*> parts;
      for(AnaParticleB* p : static_cast<AnaBunchPD*>(spill->Bunches[0])->Particles)parts.push_back(static_cast<AnaParticlePD*>(p));
      std::map<int, AnaTrueParticleB*> byID; for(auto t : spill->TrueParticles)byID[t->ID] = t;
      for(AnaTrueParticleB* tb : spill->TrueParticles){
        if(tb->PDG != 321 || tb->ProcessEnd != AnaTrueParticleB::Decay)continue;
        const AnaTrueParticlePD* mu = nullptr;
        for(int d : static_cast<const AnaTrueParticlePD*>(tb)->Daughters){ auto it = byID.find(d); if(it != byID.end() && it->second->PDG == -13){ mu = static_cast<AnaTrueParticlePD*>(it->second); break; } }
        if(!mu)continue;
        nK++; nMu++;
        const AnaTrueParticlePD* k = static_cast<const AnaTrueParticlePD*>(tb);
        TT tt = TrueTraj(k); const bool hasT = tt.x.size() >= 3; if(hasT)nKtraj++;
        if(auto pk = Reco(k, parts)){ nKreco++; Segments(pk, k, 321, hasT ? &tt : nullptr); }
        if(auto pm = Reco(mu, parts)){ nMureco++; Segments(pm, mu, -13, nullptr); }
      }
    }
  };
}

int segment_angles_minitrees_impl(const char* input, Long64_t maxEntries, const char* outFile){
  using namespace kfate; using namespace segang;
  const std::vector<std::string> files = InputFiles(input);
  if(files.empty()){ std::cerr << "No hay ficheros en " << input << std::endl; return -1; }
  const std::string treeName = TreeName(TString(files[0]).Contains("*") ? std::string("") : files[0]);
  TChain chain(treeName.empty() ? "highlandana/MiniTree" : treeName.c_str());
  for(const std::string& f : files)chain.Add(f.c_str());
  if(chain.LoadTree(0) < 0){ std::cerr << "No hay entradas" << std::endl; return -1; }
  AnaSpillPD* spill = nullptr;
  chain.SetBranchAddress("Spill", &spill);
  TFile fo(outFile, "RECREATE");
  ND::params().SetReadParamOverrideFilePointPassed();
  Study s; s.Book();
  LoopMiniTree(chain, spill, maxEntries, files.size(), [&s](AnaSpillPD* sp){ s.Process(sp); });
  std::cout << "K+ -> mu+ en reposo: " << s.nK << " (reco " << s.nKreco << ", con trayectoria true " << s.nKtraj << "); mu reco " << s.nMureco << std::endl;
  std::cout << "Pares de segmentos: " << s.tree->GetEntries() << std::endl;
  fo.cd(); s.tree->Write(); WriteCodeVersion(&fo, Form("segment_angles_minitrees(%s)", input));
  fo.Close();
  return 0;
}
