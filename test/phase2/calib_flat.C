// Árbol plano de hits de los protones secundarios que paran (14-dic-2026), para estudiar la corrección del MC en carga sin
// ajustes (cuantiles). Misma selección que stopping_protons_angle.C (Fill): media truncada > tmCut, sin hijas ni Michel, parada
// aislada, emparejada con el candidato del árbol xs y recta (cand_hseg_max < hsegMax). Se guardan TODOS los hits de la traza
// (también rr < 1 cm) y, por traza, theta_XZ, theta_YZ, ángulo con el campo, x de la parada, la etiqueta de Bragg (mediana del
// dE/dx a rr < 2 cm > 6) y la verdad del MC.
//
// Por hit: q = dQdx/C_cal en 10^4 e/cm (C_cal de la reconstrucción de cada muestra; en los volcados del 9-dic la carga de datos
// no lleva dataChargeUnits), dedx guardado (datos: con RecombinationDataCorrection de entonces), rr desde la parada, pitch, x.
//
//   root -l -b -q 'test/phase2/calib_flat.C+("data/prot_data_6GeV.root,...", "data/xs_data_6GeV_p00_d01i.root,...",
//       "mc/prot_mc_v100.root,...", "mc/xs_v100to105d01h.root", "calib/flat.root")'
#include "stopping_protons_angle.C"

void FillFlat(const char* dump, const char* xs, int isMC, TTree* out, double tmCut, double hsegMax, double facesStartMin, int& itrk,
              Int_t& oS, Int_t& oTrk, Int_t& oRun, Int_t& oIb, Float_t& oThXZ, Float_t& oThYZ, Float_t& oAlpha, Float_t& oXStop,
              Int_t& oBragg, Int_t& oTPdg, Int_t& oTProc, Float_t& oRR, Float_t& oQ, Float_t& oDedx, Float_t& oPitch, Float_t& oHX,
              Int_t& oNh){
  using namespace spa;
  const std::multimap<Key, Geo> geo = LoadXS(xs);
  TChain* t = MakeChain(dump, "trk");
  Int_t run, sub, evt, ndau, ndauTrk, ndauShw, nMichOwn, arNMich[3], tpdg = 0, tproc = 0;
  Float_t dEndStop, length, facesStart, facesStop, zStart, zStop;
  std::vector<float> *dedx = nullptr, *rrStop = nullptr, *dqdx = nullptr, *pitch = nullptr, *hx = nullptr;
  t->SetBranchStatus("*", 0);
  for(const char* b : {"run", "subrun", "evt", "length", "faces_start", "faces_stop", "zstart", "zstop", "dend_stop", "ndau", "ndau_trk",
                       "ndau_shw", "nmichel_own", "ar_nmichel", "truepdg", "trueprocend", "dedx", "rr_stop", "dqdx", "pitch", "hx"})t->SetBranchStatus(b, 1);
  t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
  t->SetBranchAddress("length", &length); t->SetBranchAddress("faces_start", &facesStart); t->SetBranchAddress("faces_stop", &facesStop);
  t->SetBranchAddress("zstart", &zStart); t->SetBranchAddress("zstop", &zStop); t->SetBranchAddress("dend_stop", &dEndStop);
  t->SetBranchAddress("ndau", &ndau); t->SetBranchAddress("ndau_trk", &ndauTrk); t->SetBranchAddress("ndau_shw", &ndauShw);
  t->SetBranchAddress("nmichel_own", &nMichOwn); t->SetBranchAddress("ar_nmichel", arNMich);
  t->SetBranchAddress("truepdg", &tpdg); t->SetBranchAddress("trueprocend", &tproc);
  t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("rr_stop", &rrStop); t->SetBranchAddress("dqdx", &dqdx);
  t->SetBranchAddress("pitch", &pitch);
  const bool hasHX = t->GetBranch("hx") != nullptr;
  if(hasHX)t->SetBranchAddress("hx", &hx);
  const double qScale = 1e-4/(isMC ? kCcalMC : kCcalData);
  long nSel = 0, nOK = 0;
  for(Long64_t i = 0; i < t->GetEntries(); i++){
    t->GetEntry(i);
    int nGood = 0; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] >= 0)nGood++;
    const double gap = std::min(std::fabs(zStop - 230.), std::fabs(zStop - 462.));
    if(nGood < 5 || facesStart <= facesStartMin || facesStop <= 10 || gap <= 10)continue;
    if(ndau != 0 || ndauTrk != 0 || ndauShw != 0 || arNMich[1] != 0 || nMichOwn != 0)continue;
    if(TagTruncMean(*dedx, *rrStop) <= tmCut || (dEndStop >= 0 && dEndStop <= 10))continue;
    nSel++;
    const Geo* g = nullptr;
    auto rg = geo.equal_range({run, sub, evt, (int)std::lround(length*100)});
    for(auto it = rg.first; it != rg.second; ++it){
      const bool same = std::fabs(it->second.zs - zStart) < 0.1 && std::fabs(it->second.zp - zStop) < 0.1;
      const bool swapped = std::fabs(it->second.zs - zStop) < 0.1 && std::fabs(it->second.zp - zStart) < 0.1;
      if(same || swapped){ g = &it->second; break; }
    }
    if(!g)continue;
    const bool swp = !(std::fabs(g->zs - zStart) < 0.1 && std::fabs(g->zp - zStop) < 0.1);
    if(g->hseg < 0 || g->hseg >= hsegMax)continue;
    nOK++;
    const double dx = std::fabs(g->dir[0]), dy = std::fabs(g->dir[1]), dz = std::fabs(g->dir[2]);
    oThXZ = std::atan2(dx, dz)*TMath::RadToDeg(); oThYZ = std::atan2(dy, dz)*TMath::RadToDeg(); oAlpha = std::acos(std::min(1., dx))*TMath::RadToDeg();
    oIb = Bin(kAB, oThXZ);
    oXStop = swp ? g->ps[0] : g->pp[0];
    { std::vector<float> v; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] < 2)v.push_back((*dedx)[k]);
      std::sort(v.begin(), v.end()); oBragg = v.size() >= 2 && v[v.size()/2] > 6.0; }
    oS = isMC; oTrk = itrk++; oRun = run; oTPdg = isMC ? tpdg : 0; oTProc = isMC ? tproc : 0;
    oNh = dedx->size();
    for(size_t k = 0; k < dedx->size(); k++){
      oRR = (*rrStop)[k]; oQ = (*dqdx)[k]*qScale; oDedx = (*dedx)[k]; oPitch = (*pitch)[k];
      oHX = hasHX && k < hx->size() ? (*hx)[k] : -999;
      out->Fill();
    }
  }
  printf("%s: seleccionadas %ld, emparejadas y rectas %ld\n", isMC ? "MC" : "datos", nSel, nOK);
}

void calib_flat(const char* dumpData, const char* xsData, const char* dumpMC, const char* xsMC, const char* outFile,
                double tmCut = 3.0, double hsegMax = 10., double facesStartMin = 10.){
  // facesStartMin (14-dic): -1e9 para la partícula del haz (protones del haz de 1 GeV, volcado con sample = 3), que empieza en la cara
  TFile fo(outFile, "RECREATE");
  TTree* out = new TTree("hits", "hits de protones secundarios que paran (seleccion de stopping_protons_angle.C)");
  Int_t s, trk, run, ib, bragg, tpdg, tproc, nh; Float_t thxz, thyz, alpha, xstop, rr, q, dedx, pitch, hx;
  out->Branch("s", &s); out->Branch("trk", &trk); out->Branch("run", &run); out->Branch("ib", &ib); out->Branch("thxz", &thxz);
  out->Branch("thyz", &thyz); out->Branch("alpha", &alpha); out->Branch("xstop", &xstop); out->Branch("bragg", &bragg);
  out->Branch("tpdg", &tpdg); out->Branch("tproc", &tproc); out->Branch("rr", &rr); out->Branch("q", &q); out->Branch("dedx", &dedx);
  out->Branch("pitch", &pitch); out->Branch("hx", &hx); out->Branch("nh", &nh);
  int itrk = 0;
  FillFlat(dumpData, xsData, 0, out, tmCut, hsegMax, facesStartMin, itrk, s, trk, run, ib, thxz, thyz, alpha, xstop, bragg, tpdg, tproc, rr, q, dedx, pitch, hx, nh);
  FillFlat(dumpMC, xsMC, 1, out, tmCut, hsegMax, facesStartMin, itrk, s, trk, run, ib, thxz, thyz, alpha, xstop, bragg, tpdg, tproc, rr, q, dedx, pitch, hx, nh);
  fo.cd(); out->Write(); fo.Close();
}
