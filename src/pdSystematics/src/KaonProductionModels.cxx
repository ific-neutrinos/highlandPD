#include "KaonProductionModels.hxx"
#include "pdDataFiles.hxx"
#include "BaseDataClasses.hxx"

#include "TFile.h"
#include "TH3D.h"
#include "TObjString.h"
#include "TString.h"
#include "TSystem.h"
#include "TVectorD.h"
#include <cmath>
#include <iostream>
#include <sstream>

namespace{
  // nombres de los proyectiles en la salida de kaonprod (Geant4) y su PDG
  const std::map<int, std::string> kProj = {{211, "pi+"}, {-211, "pi-"}, {2212, "proton"}, {2112, "neutron"}, {130, "kaon0L"}};
  double Mass(int pdg){
    switch(pdg){
      case 211: case -211: return 139.57039;
      case 2212: return 938.27208816;
      case 2112: return 939.56542052;
      case 130:  return 497.611;
      case 321:  return 493.677;
    }
    return -1;
  }
  double KE(double pGeV, double m){ const double p = 1000.*pGeV; return std::sqrt(p*p + m*m) - m; }
}

//********************************************************************
KaonProductionModels& KaonProductionModels::Instance(){
//********************************************************************
  static KaonProductionModels inst;
  return inst;
}

//********************************************************************
KaonProductionModels::KaonProductionModels(){
//********************************************************************
  const std::string path = pd::DataDir("pdSystematics") + "/kaonProductionModels.root";
  if(gSystem->AccessPathName(path.c_str())){
    std::cout << "KaonProductionModels: no está " << path << ": pesos de modelo = 1" << std::endl;
    return;
  }
  TFile f(path.c_str());
  TObjString* ms = (TObjString*)f.Get("models");
  TObjString* nom = (TObjString*)f.Get("nominal");
  if(!ms || !nom){ std::cout << "KaonProductionModels: " << path << " sin 'models' o 'nominal': pesos = 1" << std::endl; return; }
  _nominal = nom->GetString().Data();
  std::stringstream ss(ms->GetString().Data()); std::string m;
  std::vector<std::string> all;
  while(std::getline(ss, m, ','))if(!m.empty())all.push_back(m);
  for(const std::string& mod : all){
    for(const auto& p : kProj){
      TH3D* h = (TH3D*)f.Get(Form("n_%s_%s", mod.c_str(), p.second.c_str()));
      TVectorD* T = (TVectorD*)f.Get(Form("T_%s_%s", mod.c_str(), p.second.c_str()));
      TVectorD* N = (TVectorD*)f.Get(Form("N_%s_%s", mod.c_str(), p.second.c_str()));
      if(!h || !T || !N)continue;
      Table t; h->SetDirectory(nullptr); t.h = h;
      for(int i = 0; i < T->GetNrows(); i++){ t.T.push_back(1000.*(*T)[i]); t.N.push_back((*N)[i]); }
      _tab[mod][p.first] = t;
    }
  }
  if(!_tab.count(_nominal)){ std::cout << "KaonProductionModels: sin tablas del nominal " << _nominal << ": pesos = 1" << std::endl; return; }
  for(const std::string& mod : all)if(mod != _nominal && (int)_models.size() < kMaxModels)_models.push_back(mod);
  // modelos FTF puros (FTFP de cualquier versión, sin BERT): se usan solo por encima de kFTFLow (decisión del 30-nov)
  for(const std::string& mod : _models)_pureFTF.push_back(mod.find("FTFP") == 0 && mod.find("BERT") == std::string::npos);
  _loaded = true;
  std::cout << "KaonProductionModels: " << path << ", nominal " << _nominal << ", modelos " << ModelList() << std::endl;
}

//********************************************************************
std::string KaonProductionModels::ModelList() const {
//********************************************************************
  std::string s;
  for(size_t i = 0; i < _models.size(); i++)s += (i ? "," : "") + _models[i];
  return s.empty() ? "ninguno" : s;
}

//********************************************************************
const KaonProductionModels::Table* KaonProductionModels::Get(int model, int projPDG) const {
//********************************************************************
  const std::string& name = model < 0 ? _nominal : _models[model];
  auto im = _tab.find(name); if(im == _tab.end())return nullptr;
  auto ip = im->second.find(projPDG); if(ip == im->second.end())return nullptr;
  return &ip->second;
}

//********************************************************************
double KaonProductionModels::Count(const Table& t, int i, int lev, int iy, int iz){
//********************************************************************
  const int x = i + 1, ny = t.h->GetNbinsY(), nz = t.h->GetNbinsZ();
  if(lev == 0)return t.h->GetBinContent(x, iy, iz);
  if(lev == 1)return t.h->Integral(x, x, iy, iy, 1, nz);
  return t.h->Integral(x, x, 1, ny, 1, nz);
}

//********************************************************************
float KaonProductionModels::Weight(int model, int projPDG, double tProj, double tK, double cosK) const {
//********************************************************************
  if(!_loaded || model < 0 || model >= NModels())return 1;
  const Table* tn = Get(-1, projPDG); const Table* tm = Get(model, projPDG);
  if(!tn || !tm || tn->T.empty() || tm->T.empty())return 1;
  // bin de la K (mismos bines en todas las tablas)
  int iy = tn->h->GetYaxis()->FindFixBin(tK), iz = tn->h->GetZaxis()->FindFixBin(cosK);
  iy = std::max(1, std::min(iy, tn->h->GetNbinsY())); iz = std::max(1, std::min(iz, tn->h->GetNbinsZ()));
  // puntos de la rejilla que encierran tProj (fuera de la rejilla: el extremo)
  auto bracket = [tProj](const std::vector<double>& T, int& a, int& b, double& f){
    const int n = T.size();
    if(tProj <= T[0]){ a = b = 0; f = 0; return; }
    if(tProj >= T[n - 1]){ a = b = n - 1; f = 0; return; }
    b = 1; while(b < n - 1 && T[b] < tProj)b++;
    a = b - 1; f = (tProj - T[a])/(T[b] - T[a]);
  };
  int na, nb, ma, mb; double fn, fm;
  bracket(tn->T, na, nb, fn); bracket(tm->T, ma, mb, fm);
  // 30-nov (decisión del usuario, notes/pesos_modelos.md): (c) el bin fino y la fila de T_K solo se usan si el nominal
  // y el modelo tienen los dos al menos kMinCount K en los dos puntos de la rejilla; el total, si el nominal los tiene
  double w = 1; bool found = false;
  for(int lev = 0; lev < 3 && !found; lev++){
    if(Count(*tn, na, lev, iy, iz) < kMinCount || Count(*tn, nb, lev, iy, iz) < kMinCount)continue;
    if(lev < 2 && (Count(*tm, ma, lev, iy, iz) < kMinCount || Count(*tm, mb, lev, iy, iz) < kMinCount))continue;
    auto dens = [lev, iy, iz](const Table& t, int a, int b, double f){
      return (1 - f)*Count(t, a, lev, iy, iz)/t.N[a] + f*Count(t, b, lev, iy, iz)/t.N[b];
    };
    const double dn = dens(*tn, na, nb, fn);
    if(dn <= 0)return 1;
    w = dens(*tm, ma, mb, fm)/dn; found = true;
  }
  // (b) FTF puro como lo usaría una physics list: no por debajo de kFTFLow (el nominal, Bertini, ahí) y transición lineal
  // hasta kFTFHigh, la de la 10.6 (BERT -> FTF entre 3 y 6 GeV)
  if(_pureFTF[model]){
    if(tProj < kFTFLow)return 1;
    if(tProj < kFTFHigh){ const double f = (tProj - kFTFLow)/(kFTFHigh - kFTFLow); return (1 - f) + f*w; }
  }
  return w;
}

//********************************************************************
const AnaTrueParticleB* KaonProductionModels::ProducedKaon(const AnaTrueParticleB* k, const std::map<int, AnaTrueParticleB*>& byID){
//********************************************************************
  if(!k || k->PDG != 321)return nullptr;
  for(int depth = 0; depth < 50; depth++){
    auto im = byID.find(k->ParentID);
    if(im == byID.end())return nullptr;            // K del haz (sin madre) o cadena cortada
    if(im->second->PDG != 321)return k;            // cabeza de la cadena: producida por la madre
    k = im->second;                                // paso K+ -> K+: transporte
  }
  return nullptr;
}

//********************************************************************
void KaonProductionModels::MultiplyKaonWeights(const AnaTrueParticleB* k, const std::map<int, AnaTrueParticleB*>& byID, float* w) const {
//********************************************************************
  if(!_loaded)return;
  const AnaTrueParticleB* kp = ProducedKaon(k, byID);
  if(!kp)return;
  const AnaTrueParticleB* mo = byID.at(kp->ParentID);
  const double mp = Mass(mo->PDG);
  if(mp < 0 || !kProj.count(mo->PDG))return;
  const double tProj = KE(mo->MomentumEnd, mp), tK = KE(kp->Momentum, Mass(321));
  double d[3] = {mo->DirectionEnd[0], mo->DirectionEnd[1], mo->DirectionEnd[2]};
  if(d[0]*d[0] + d[1]*d[1] + d[2]*d[2] < 0.5){ d[0] = mo->Direction[0]; d[1] = mo->Direction[1]; d[2] = mo->Direction[2]; }
  const double nd = std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
  const double nk = std::sqrt(kp->Direction[0]*kp->Direction[0] + kp->Direction[1]*kp->Direction[1] + kp->Direction[2]*kp->Direction[2]);
  const double cosK = (nd > 0 && nk > 0) ? (d[0]*kp->Direction[0] + d[1]*kp->Direction[1] + d[2]*kp->Direction[2])/(nd*nk) : 1;
  for(int i = 0; i < NModels(); i++)w[i] *= Weight(i, mo->PDG, tProj, tK, cosK);
}

//********************************************************************
void KaonProductionModels::EventWeights(const std::vector<AnaTrueParticleB*>& trueParts, float* w) const {
//********************************************************************
  if(!_loaded)return;
  std::map<int, AnaTrueParticleB*> byID;
  for(AnaTrueParticleB* t : trueParts)byID[t->ID] = t;
  for(AnaTrueParticleB* t : trueParts){
    if(t->PDG != 321)continue;
    if(ProducedKaon(t, byID) != t)continue;        // solo las cabezas de cadena, una vez cada una
    MultiplyKaonWeights(t, byID, w);
  }
}
