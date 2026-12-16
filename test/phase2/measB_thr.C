// measB_thr.C (15-dic-2026, fase 1.3 del plan): Y_reco datos/MC de B frente al umbral del BDT, con bootstrap por suceso.
// Prueba directa de (A1), eficiencia igual en datos y MC, sobre los propios mu de K: si datos/MC no depende del umbral, la
// eficiencia del BDT sobre la señal es la misma; una pendiente es un sistemático (o una corrección).
// Entrada: volcado de measB_data.C con MEASB_CANDOUT (árboles beam, beamd y pre: candidatos del haz de pi antes del BDT, con el
// margen m = score - corte de su BDT, nominal o gemelo según la mitad). Un desplazamiento d del umbral = m > d en los dos BDT
// (nominal 0,23 + d, gemelo 0,20 + d). Mismo ajuste que measB_data.C (plantillas del MC con el mismo umbral).
// Bootstrap: pesos de Poisson(1) por suceso (sucesos enteros), independientes en datos y MC y los mismos en todos los umbrales:
// da la covarianza entre umbrales (las muestras están anidadas). Pendiente: recta datos/MC frente a d con la covarianza completa.
// excl = 1 (intervalos exclusivos): el punto k usa D[k] < m <= D[k+1] (el último, m > D[k]); la lista tiene que incluir 0 y el
//   "nominal" de la tabla es entonces el intervalo que empieza en 0 (las diferencias, frente a él).
// wKn0, wKn1 (15-dic): peso de los mu de K del MC sin K reconstruida en su inicio (k_n == 0) y con ella, para probar si la
//   diferencia de esa fracción entre datos y MC explica la dependencia con el umbral (prueba, no corrección).
//   cd claude/files/minitrees
//   root -l -b -q '<highlandPD>/test/phase2/measB_thr.C+("mc/toys/measB_cand_6GeV_d01l.root", 4, 200)'
// cand2, shifts2 (16-dic): volcado de un segundo BDT sobre los mismos sucesos (mismas listas beam/beamd: mismo MC y datos)
//   y sus desplazamientos; sus puntos entran en el mismo bootstrap (mismos pesos por suceso), así que la diferencia con el
//   nominal del primero lleva la correlación entre los dos BDT. La recta se ajusta solo con los puntos del primero.
#include "measB_mock.C"
#include "TRandom3.h"
#include "TMatrixD.h"
#include "TMatrixDSym.h"
#include <sstream>
#include <unordered_map>
#include <vector>

int measB_thr(const char* candFile, int bkgMode = 4, int nBoot = 200, int seed = 4357, const char* shifts = "-0.13,-0.08,-0.03,0,0.05,0.10,0.17", int excl = 0, double wKn0 = 1, double wKn1 = 1,
              const char* cand2 = "", const char* shifts2 = "0"){
  using namespace mbm;
  gBkgMode = bkgMode; gFreeScale = true; InitSigShape();
  std::vector<double> D; { std::stringstream ss(shifts); std::string it; while(std::getline(ss, it, ','))D.push_back(atof(it.c_str())); }
  const int nD1 = D.size(); std::vector<int> PF(nD1, 0);
  if(cand2[0]){ std::stringstream ss(shifts2); std::string it; while(std::getline(ss, it, ',')){ D.push_back(atof(it.c_str())); PF.push_back(1); } }
  const int nD = D.size(); int i0 = -1; for(int k = 0; k < nD1; k++)if(std::fabs(D[k]) < 1e-9)i0 = k;
  if(i0 < 0){ printf("ERROR: falta el desplazamiento 0 en la lista\n"); return 1; }
  TFile f(candFile); TTree* tb = (TTree*)f.Get("beam"); TTree* tbd = (TTree*)f.Get("beamd"); TTree* tp = (TTree*)f.Get("pre");
  if(!tb || !tbd || !tp){ printf("ERROR: faltan árboles en %s (¿volcado anterior al 15-dic tarde?)\n", candFile); return 1; }
  Long64_t e; tb->SetBranchAddress("e", &e); tbd->SetBranchAddress("e", &e);
  std::vector<Long64_t> bm, bd; for(Long64_t i = 0; i < tb->GetEntries(); i++){ tb->GetEntry(i); bm.push_back(e); }
  for(Long64_t i = 0; i < tbd->GetEntries(); i++){ tbd->GetEntry(i); bd.push_back(e); }
  int side, c; float p, m; tp->SetBranchAddress("side", &side); tp->SetBranchAddress("e", &e); tp->SetBranchAddress("p", &p);
  tp->SetBranchAddress("c", &c); tp->SetBranchAddress("m", &m);
  int kn = 1; if(tp->GetBranch("k_n"))tp->SetBranchAddress("k_n", &kn); else if(wKn0 != 1 || wKn1 != 1){ printf("ERROR: volcado sin k_n\n"); return 1; }
  struct Cd { int side; Long64_t e; float p; int c; float m; int kn; int f; }; std::vector<Cd> cand(tp->GetEntries());
  for(Long64_t i = 0; i < tp->GetEntries(); i++){ tp->GetEntry(i); cand[i] = {side, e, p, c, m, kn, 0}; }
  if(cand2[0]){
    TFile f2(cand2); TTree* tb2 = (TTree*)f2.Get("beam"); TTree* tbd2 = (TTree*)f2.Get("beamd"); TTree* tp2 = (TTree*)f2.Get("pre");
    if(!tb2 || !tbd2 || !tp2){ printf("ERROR: faltan árboles en %s\n", cand2); return 1; }
    if(tb2->GetEntries() != (Long64_t)bm.size() || tbd2->GetEntries() != (Long64_t)bd.size()){ printf("ERROR: %s no tiene los mismos sucesos del haz\n", cand2); return 1; }
    tp2->SetBranchAddress("side", &side); tp2->SetBranchAddress("e", &e); tp2->SetBranchAddress("p", &p); tp2->SetBranchAddress("c", &c); tp2->SetBranchAddress("m", &m);
    kn = 1; if(tp2->GetBranch("k_n"))tp2->SetBranchAddress("k_n", &kn);
    for(Long64_t i = 0; i < tp2->GetEntries(); i++){ tp2->GetEntry(i); cand.push_back({side, e, p, c, m, kn, 1}); }
    printf("segundo BDT: %s, %lld candidatos antes del BDT\n", cand2, tp2->GetEntries()); }
  printf("measB_thr: %s, fondo %s, %d bootstraps; haz de pi: MC %zu, datos %zu sucesos; %zu candidatos antes del BDT\n",
         candFile, kBkgName[gBkgMode], nBoot, bm.size(), bd.size(), cand.size());
  // una medida completa con pesos por suceso (vacío = 1)
  auto Measure = [&](const std::unordered_map<Long64_t, double>* wm, const std::unordered_map<Long64_t, double>* wd,
                     std::vector<double>& r, std::vector<double>* eff = nullptr, std::vector<double>* nk = nullptr, std::vector<double>* ek = nullptr){
    auto W = [](const std::unordered_map<Long64_t, double>* w, Long64_t ev){ if(!w)return 1.; auto it = w->find(ev); return it == w->end() ? 0. : it->second; };
    double nbm = 0, nbd = 0; for(auto x : bm)nbm += W(wm, x); for(auto x : bd)nbd += W(wd, x);
    r.assign(nD, 0); if(eff)eff->assign(nD, 0); if(nk)nk->assign(nD, 0); if(ek)ek->assign(nD, 0);
    for(int k = 0; k < nD; k++){
      TH1D hK("hK", "", nb, x0, x1), hP("hP", "", nb, x0, x1), hA("hA", "", nb, x0, x1), hD("hD", "", nb, x0, x1);
      for(TH1D* h : {&hK, &hP, &hA, &hD})h->SetDirectory(nullptr);
      for(const Cd& q : cand){ if(q.f != PF[k] || q.m <= D[k])continue; if(excl && k + 1 < nD && PF[k + 1] == PF[k] && q.m > D[k + 1])continue;
        if(q.side == 0){ const double w = W(wm, q.e)*(q.c == 0 ? (q.kn == 0 ? wKn0 : wKn1) : 1.); if(w == 0)continue; hA.Fill(q.p, w); if(q.c == 0)hK.Fill(q.p, w); else if(q.c == 1)hP.Fill(q.p, w); }
        else { const double w = W(wd, q.e); if(w != 0)hD.Fill(q.p, w); } }
      if(wd)for(int b = 1; b <= nb; b++)hD.SetBinError(b, std::sqrt(std::max(0., hD.GetBinContent(b))));
      const double nKmc = hK.Integral(); if(nKmc <= 0)continue;
      TH1D tK(hK), tP(hP); tK.Scale(1./nKmc); if(tP.Integral() > 0)tP.Scale(1./tP.Integral());
      TH1D bMC(hA); bMC.Add(&hK, -1); bMC.Add(&hP, -1); MakeTemplates(bMC);
      double nK, eK; Fit(hD, tK, tP, nK, eK);
      r[k] = (nK/nbd)/(nKmc/nbm); if(eff)(*eff)[k] = nKmc; if(nk)(*nk)[k] = nK; if(ek)(*ek)[k] = eK; }
  };
  std::vector<double> r0, nK0, nKd, eKd; Measure(nullptr, nullptr, r0, &nK0, &nKd, &eKd);
  // bootstrap
  TRandom3 rnd(seed); std::vector<std::vector<double>> rb;
  for(int b = 0; b < nBoot; b++){
    std::unordered_map<Long64_t, double> wm, wd; wm.reserve(bm.size()*2); wd.reserve(bd.size()*2);
    for(auto x : bm)wm[x] = rnd.Poisson(1); for(auto x : bd)wd[x] = rnd.Poisson(1);
    std::vector<double> r; Measure(&wm, &wd, r); rb.push_back(r); }
  TMatrixDSym cov(nD);
  std::vector<double> mean(nD, 0); for(auto& r : rb)for(int k = 0; k < nD; k++)mean[k] += r[k]/nBoot;
  for(auto& r : rb)for(int a = 0; a < nD; a++)for(int b = 0; b < nD; b++)cov(a, b) += (r[a] - mean[a])*(r[b] - mean[b])/(nBoot - 1);
  printf("\n desplaz.  umbral (nom/gem)  mu de K MC (rel.)  N_K datos       datos/MC   +- boot   dif. con el nominal +- boot (sigmas)\n");
  for(int k = 0; k < nD; k++){
    const double dv = r0[k] - r0[i0], de = std::sqrt(std::max(0., cov(k, k) + cov(i0, i0) - 2*cov(k, i0)));
    if(cand2[0] && k == nD1)printf(" -- segundo BDT (%s); diferencias frente al nominal del primero:\n", cand2);
    printf(" %+.2f      %.2f / %.2f       %6.0f (%.2f)     %6.1f +- %4.1f   %.3f    %.3f     %+.3f +- %.3f (%+.1f)\n", D[k], 0.23 + D[k], 0.20 + D[k],
           nK0[k], nK0[k]/nK0[i0], nKd[k], eKd[k], r0[k], std::sqrt(cov(k, k)), dv, de, k == i0 ? 0. : dv/std::max(1e-9, de)); }
  // recta r = a + b d con la covarianza completa (mínimos cuadrados generalizados)
  TMatrixD X(nD1, 2), Y(nD1, 1); for(int k = 0; k < nD1; k++){ X(k, 0) = 1; X(k, 1) = D[k]; Y(k, 0) = r0[k]; }
  TMatrixDSym Ci(nD1); for(int a = 0; a < nD1; a++)for(int b = 0; b < nD1; b++)Ci(a, b) = cov(a, b); double det; Ci.Invert(&det);
  TMatrixD Xt(TMatrixD::kTransposed, X); TMatrixD A = Xt*Ci*X; A.Invert(); TMatrixD beta = A*(Xt*Ci*Y);
  TMatrixD res = Y - X*beta; TMatrixD resT(TMatrixD::kTransposed, res); const double chi2 = (resT*Ci*res)(0, 0);
  printf("\n recta datos/MC = a + b d (covarianza del bootstrap): a = %.3f +- %.3f, b = %.3f +- %.3f por unidad de umbral (%.1f sigmas);"
         " de d = -0,13 a +0,17: %+.3f; chi2/ndf = %.1f/%d\n", beta(0, 0), std::sqrt(A(0, 0)), beta(1, 0), std::sqrt(A(1, 1)),
         beta(1, 0)/std::sqrt(A(1, 1)), beta(1, 0)*(D[nD1 - 1] - D.front()), chi2, nD1 - 2);
  return 0;
}
