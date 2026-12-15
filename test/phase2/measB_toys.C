// measB_toys.C (15-dic-2026, fase 1.1 del plan): sesgo y cobertura del ajuste de B con toys, en cada periodo.
// Entrada: el volcado de measB_data.C con MEASB_CANDOUT (sucesos del haz de pi del MC y sus candidatos tras el BDT, con la
// categoría true: 0 mu de K, 1 pi de K->pi pi0, 2 resto; histograma de los datos y N_haz de los datos).
//
// Estudio A (sesgo con remuestreo del MC por suceso; el que importa): en cada toy los sucesos del MC se parten al azar en dos
//   mitades. La mitad A da las plantillas (señal, K->pi pi0 y fondo, alisado o no según bkgMode); la mitad B, remuestreada con
//   Poisson (lambda = N_haz datos / N_haz B por candidato, sucesos enteros), son los pseudo-datos, con N_K verdadero conocido.
//   Sesgo = media de N_K/N_K verdadero - 1; anchura = su RMS; pull = (N_K - verdadero)/error del ajuste. Las plantillas tienen la
//   mitad de la estadística del nominal (su efecto sale ~raíz de 2 mayor que en la medida) y la forma de los pseudo-datos lleva
//   las fluctuaciones de la mitad B (más que los datos cuando lambda > 1): es una prueba conservadora.
// Estudio B (cobertura del error del ajuste): pseudo-datos de Poisson del modelo ajustado a los datos con las plantillas
//   nominales (todo el MC), reajustados con las mismas plantillas: pulls (N_K - N_K del modelo)/error del ajuste.
// fTpl (fracción del MC para las plantillas, 0,5 por defecto): el desajuste entre plantillas y pseudo-datos va como
//   m = 1/f + 1/(1 - f) (4 con f = 0,5) frente a 1 en la medida (plantillas de todo el MC, datos sin fluctuación de muestra
//   más allá de su Poisson): con varios f se extrapola el sesgo a m = 1 (sesgo de la medida) y a m = 0 (sesgo intrínseco).
//   cd claude/files/minitrees
//   root -l -b -q '<highlandPD>/test/phase2/measB_toys.C+("mc/toys/measB_cand_6GeV_d01l.root", 4, 300)'
#include "measB_mock.C"
#include "TRandom3.h"
#include <unordered_map>
#include <vector>

namespace mbt {
  // modelo del ajuste (como el TF1 de mbm::Fit con gSigMode 0): para generar los pseudo-datos del estudio B
  double Model(double x, const TH1D& tK, const TH1D& tP, const double* p, double sc){
    using namespace mbm;
    const int b = std::min(nb, std::max(1, int((x - x0)/5) + 1)); const double u = (x - x0)/100;
    const double vK = sc == 1 ? tK.GetBinContent(b) : std::max(0., const_cast<TH1D&>(tK).Interpolate(x/sc))/sc;
    const double vP = sc == 1 ? tP.GetBinContent(b) : std::max(0., const_cast<TH1D&>(tP).Interpolate(x/sc))/sc;
    const TH1D* tb = gBkgMode <= 2 ? gTB : gTBs;
    const double bk = p[2]*tb->GetBinContent(b)*((gBkgMode == 2 || gBkgMode == 4) ? 1 + p[3]*u : 1.);
    return p[0]*vK + p[1]*vP + bk; }
  struct Stat { std::vector<double> v; void Add(double x){ v.push_back(x); }
    double Mean() const { double s = 0; for(double x : v)s += x; return v.empty() ? 0 : s/v.size(); }
    double Rms() const { const double m = Mean(); double s = 0; for(double x : v)s += (x - m)*(x - m); return v.size() > 1 ? std::sqrt(s/(v.size() - 1)) : 0; } };
}

int measB_toys(const char* candFile, int bkgMode = 4, int nToys = 300, int seed = 4357, int freeScale = 1, double fTpl = 0.5){
  using namespace mbm; using namespace mbt;
  gBkgMode = bkgMode; gFreeScale = freeScale; InitSigShape();
  TFile f(candFile); TTree* tb = (TTree*)f.Get("beam"); TTree* tc = (TTree*)f.Get("cand");
  TH1D* hData = (TH1D*)f.Get("data_bdt"); TH1D* nbd = (TH1D*)f.Get("nbeam_data");
  if(!tb || !tc || !hData || !nbd){ printf("ERROR: faltan objetos en %s\n", candFile); return 1; }
  hData->SetDirectory(nullptr); const double nBeamData = nbd->GetBinContent(1);
  Long64_t be, ce; float cp; int cc;
  tb->SetBranchAddress("e", &be); tc->SetBranchAddress("e", &ce); tc->SetBranchAddress("p", &cp); tc->SetBranchAddress("c", &cc);
  std::vector<Long64_t> beamE(tb->GetEntries()); for(Long64_t i = 0; i < tb->GetEntries(); i++){ tb->GetEntry(i); beamE[i] = be; }
  struct C { Long64_t e; float p; int c; }; std::vector<C> cand(tc->GetEntries());
  for(Long64_t i = 0; i < tc->GetEntries(); i++){ tc->GetEntry(i); cand[i] = {ce, cp, cc}; }
  printf("measB_toys: %s, fondo %s, escala %s, %d toys, semilla %d\n", candFile, kBkgName[gBkgMode], gFreeScale ? "libre" : "fija", nToys, seed);
  printf("MC: %zu sucesos del haz de pi, %zu candidatos tras el BDT; datos: N_haz %.0f, %.0f candidatos\n", beamE.size(), cand.size(), nBeamData, hData->Integral());

  // ---------- estudio A: remuestreo del MC por suceso ----------
  TRandom3 rnd(seed);
  Stat rel, pull, relErr, chi2; int nFail = 0;
  for(int t = 0; t < nToys; t++){
    std::unordered_map<Long64_t, int> half; half.reserve(beamE.size()*2); double nA = 0, nB = 0;
    for(auto e : beamE){ const int h = rnd.Rndm() < fTpl ? 0 : 1; half[e] = h; (h ? nB : nA) += 1; }
    const double lam = nBeamData/nB;
    TH1D aK("aK", "", nb, x0, x1), aP("aP", "", nb, x0, x1), aAll("aAll", "", nb, x0, x1), pd("pd", "", nb, x0, x1);
    for(TH1D* h : {&aK, &aP, &aAll, &pd})h->SetDirectory(nullptr);
    double trueK = 0;
    for(const C& k : cand){ auto it = half.find(k.e); if(it == half.end())continue;
      if(it->second == 0){ aAll.Fill(k.p); if(k.c == 0)aK.Fill(k.p); else if(k.c == 1)aP.Fill(k.p); }
      else { const int n = rnd.Poisson(lam); if(n == 0)continue; pd.Fill(k.p, n); if(k.c == 0)trueK += n; } }
    for(int b = 1; b <= nb; b++)pd.SetBinError(b, std::sqrt(pd.GetBinContent(b)));
    if(aK.Integral() <= 0 || trueK <= 0){ nFail++; continue; }
    TH1D tK(aK), tP(aP); tK.Scale(1./aK.Integral()); if(tP.Integral() > 0)tP.Scale(1./tP.Integral());
    TH1D bMC(aAll); bMC.Add(&aK, -1); bMC.Add(&aP, -1); MakeTemplates(bMC);
    double nK, eK; if(!Fit(pd, tK, tP, nK, eK) || eK <= 0){ nFail++; continue; }
    rel.Add(nK/trueK - 1); pull.Add((nK - trueK)/eK); relErr.Add(eK/nK); chi2.Add(gLastChi2/std::max(1, gLastNdf));
  }
  const int nA = rel.v.size();
  printf("\n== A: sesgo con remuestreo del MC por suceso (fracción del MC para las plantillas %.2f, desajuste m = 1/f + 1/(1-f) = %.2f; %d toys buenos, %d fallidos)\n", fTpl, 1/fTpl + 1/(1 - fTpl), nA, nFail);
  printf("   N_K/verdadero - 1: media %+.2f %% +- %.2f %%, RMS %.2f %%\n", 100*rel.Mean(), 100*rel.Rms()/std::sqrt(std::max(1, nA)), 100*rel.Rms());
  printf("   pull (error del ajuste): media %+.3f +- %.3f, anchura %.3f; error relativo medio del ajuste %.2f %%; chi2/ndf medio %.2f\n",
         pull.Mean(), pull.Rms()/std::sqrt(std::max(1, nA)), pull.Rms(), 100*relErr.Mean(), chi2.Mean());

  // ---------- estudio B: Poisson del modelo ajustado a los datos ----------
  TH1D hK("hK", "", nb, x0, x1), hP("hP", "", nb, x0, x1), hAll("hAll", "", nb, x0, x1);
  for(TH1D* h : {&hK, &hP, &hAll})h->SetDirectory(nullptr);
  for(const C& k : cand){ hAll.Fill(k.p); if(k.c == 0)hK.Fill(k.p); else if(k.c == 1)hP.Fill(k.p); }
  TH1D tK(hK), tP(hP); tK.Scale(1./hK.Integral()); if(tP.Integral() > 0)tP.Scale(1./tP.Integral());
  TH1D bMC(hAll); bMC.Add(&hK, -1); bMC.Add(&hP, -1); MakeTemplates(bMC);
  double par[5], nK0, eK0; Fit(*hData, tK, tP, nK0, eK0, par); const double sc0 = gLastScale;
  printf("\n== B: cobertura del ajuste (Poisson del modelo ajustado a los datos: N_K %.1f +- %.1f, escala %.4f, chi2/ndf %.1f/%d)\n",
         nK0, eK0, sc0, gLastChi2, gLastNdf);
  TH1D mu("mu", "", nb, x0, x1); mu.SetDirectory(nullptr);
  for(int b = 1; b <= nb; b++)mu.SetBinContent(b, Model(mu.GetBinCenter(b), tK, tP, par, sc0));
  Stat relB, pullB; int nFailB = 0;
  for(int t = 0; t < nToys; t++){
    TH1D pd("pdB", "", nb, x0, x1); pd.SetDirectory(nullptr);
    for(int b = 1; b <= nb; b++){ const int n = rnd.Poisson(mu.GetBinContent(b)); pd.SetBinContent(b, n); pd.SetBinError(b, std::sqrt(double(n))); }
    double nK, eK; if(!Fit(pd, tK, tP, nK, eK) || eK <= 0){ nFailB++; continue; }
    relB.Add(nK/nK0 - 1); pullB.Add((nK - nK0)/eK); }
  const int nBt = relB.v.size();
  printf("   N_K/modelo - 1: media %+.2f %% +- %.2f %%, RMS %.2f %% (error del ajuste en los datos %.2f %%); %d toys, %d fallidos\n",
         100*relB.Mean(), 100*relB.Rms()/std::sqrt(std::max(1, nBt)), 100*relB.Rms(), 100*eK0/nK0, nBt, nFailB);
  printf("   pull: media %+.3f +- %.3f, anchura %.3f\n", pullB.Mean(), pullB.Rms()/std::sqrt(std::max(1, nBt)), pullB.Rms());
  return 0;
}
