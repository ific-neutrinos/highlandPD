// Medida C simulada (27-nov-2026): sección eficaz de dispersión de K+ (por encima de un ángulo theta) en K+ que se paran
// y se etiquetan por su mu (K+ -> mu+ nu en reposo). Necesita las variables de highlandPD d6a3539 (forced mother,
// dispersión reconstruida, dispersiones true): xs_*d01c.
//
// Método (blanco fino, una dispersión por K como mucho): sigma(> theta) = N_disp / (n_Ar * suma de L), con N_disp el número
// de K con una dispersión > theta y L la longitud de cada K. n_Ar = 1,396 g/cm3 * N_A / 39,95 g/mol = 2,104e22 cm^-3.
//   Reco (pseudo-datos): parejas = mu del BDT (dentro de la beam slice, p de rango en [pMin, pMax]) con forced mother
//     más cercana (fmc) que es traza, a < dMax cm, con chi2 de K < chi2 de p y longitud > lMin; dispersión si el mayor
//     cambio de dirección a lo largo de la K (angmax, a más de rrMin cm de la parada) o el ángulo con el trozo anterior
//     (prevangle, si hay trozo a < 3 cm) supera theta.
//   Corrección (MC): c(theta) = sigma_true / sigma_reco en el MC, con sigma_true de las K madre true de los signal muons de
//     las mismas parejas correctas... (aquí: de todos los signal muons con K madre y trayectoria, árbol truth, con su
//     longitud true y si tienen algún paso > theta: n10, n20, n30).
//   sigma_medida = sigma_reco(PD) * c(theta); verdad = sigma_true(PD).
// Papeles: con oddOnly, MC = entrada%4 == 1 y PD = entrada%4 == 3; sin él (bloques independientes del entrenamiento del
// BDT), MC = entrada par y PD = impar. También se imprime la estadística esperada a la de los datos de 6 GeV.
//
// pdFile (30-nov, como measB_mock): pseudo-datos de otro fichero (v1_06-v1_09): MC = todas las entradas de xs, PD = todas
// las de pdFile (oddOnly no se usa). weights2/cut2: BDT en dos mitades cruzadas (gemelo entrenado con la mitad impar,
// opt_bdt_final_h1, umbral 0,20): entradas pares con el gemelo, impares con el final; la misma regla en MC y PD.
//
// joinCut (1-dic, d01e; measC_join.C): la unión con el trozo anterior solo cuenta como dispersión si no parece el vértice de
// producción: 1 = farn5 <= 1 (nada más que el trozo anterior a < 5 cm) y farvtx > 10 cm (o sin vértice); 2 = además
// prevangle < 90. fmDedxMin (1-dic): dE/dx mínimo de la madre forzada en su parada (cand_fmc_dedx). Con la d01e se imprime también el desglose de las K dispersadas reconstruidas del MC (parejas
// incorrectas; correctas por la unión: quasi-elástico o vértice; correctas por el codo dentro de la traza: con o sin
// dispersión true en la cadena) y la verdad a 10 grados (truekc_nhe10 + truekc_nqe10). El error de la medida incluye la
// estadística del MC en c.
//   root -l -b -q 'test/phase2/measC_mock.C+("xs_v100to105d01c.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 1)'
//   root -l -b -q 'test/phase2/measC_mock.C+("xs_v100to105d01c.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 0,
//       0.19, 205, 240, 5, 5, 2, 438420, "xs_v106to109d01c.root", "opt_bdt_final_h1/dataset/weights/bdt0_BDT.weights.xml", 0.20)'
#include "kfold_keys.h"
#include "TFile.h"
#include "TString.h"
#include "TTree.h"
#include "TMVA/Reader.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

int measC_mock(const char* xs, const char* weights, int oddOnly = 1, double cut = 0.19, double pMin = 205, double pMax = 240,
               double dMax = 5, double lMin = 5, double rrMin = 2, double nEvData = 438420,
               const char* pdFile = "", const char* weights2 = "", double cut2 = 0.20, const char* kfoldRef = "", int joinCut = 0, double fmDedxMin = -1, const char* pairOut = "", int popMode = 0, const char* wOut = "", const char* wOut2 = "", double cutOut = 0.2, double cutOut2 = 0.2, double chi2KMax = -1){
  const double nAr = 1.396*6.02214e23/39.95;   // cm^-3
  const double kTh[3] = {10, 20, 30};
  const bool ext = pdFile[0], kfold = weights2[0];
  if(kfold && !ext){ printf("ERROR: el BDT en dos mitades necesita pdFile\n"); return 1; }
  // kfoldRef (30-nov): mitad de entrenamiento por clave de evento (kfold_keys.h), para la d01d y siguientes
  const bool useKeys = kfold && kfoldRef[0];
  const std::map<kfold::Key, int> kHalf = useKeys ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  long nNoKey = 0;
  TFile fx(xs); TFile* fpd = ext ? new TFile(pdFile) : nullptr;
  // pairOut (1-dic): árbol con todas las parejas (papel, verdad y variables de la unión) para el ajuste de las uniones
  // (measC_junctionfit.C)
  TFile* fpo = pairOut[0] ? new TFile(pairOut, "RECREATE") : nullptr;
  TTree* tpo = nullptr;
  Int_t po_role, po_ok, po_np, po_n5, po_fps; Float_t po_pa, po_pd, po_ain, po_len, po_vtx, po_beam;
  if(fpo){ tpo = new TTree("pairs", "parejas de measC_mock");
    tpo->Branch("role", &po_role); tpo->Branch("ok", &po_ok); tpo->Branch("np", &po_np); tpo->Branch("farn5", &po_n5); tpo->Branch("prevtruesame", &po_fps);
    tpo->Branch("prevangle", &po_pa); tpo->Branch("prevdist", &po_pd); tpo->Branch("angin", &po_ain); tpo->Branch("len", &po_len);
    tpo->Branch("farvtx", &po_vtx); tpo->Branch("farbeam", &po_beam); }
  struct Src { TTree* t; TTree* tru; int fixedRole; };   // fixedRole -1: papel por entrada (roleOf)
  std::vector<Src> srcs;
  if(ext){ srcs.push_back({(TTree*)fx.Get("ana"), (TTree*)fx.Get("truth"), 0}); srcs.push_back({(TTree*)fpd->Get("ana"), (TTree*)fpd->Get("truth"), 1}); }
  else srcs.push_back({(TTree*)fx.Get("ana"), (TTree*)fx.Get("truth"), -1});
  for(auto& s : srcs)if(!s.t->GetBranch("cand_fmc_angmax") || !s.tru->GetBranch("truek_n20")){ printf("ERROR: faltan las variables de d6a3539 (forced mother, dispersiones)\n"); return 1; }
  auto roleOf = [&](Long64_t e){ return oddOnly ? (e % 4 == 1 ? 0 : e % 4 == 3 ? 1 : -1) : int(e % 2); };
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++)rd.AddVariable(vs[i], &buf[i]);
  rd.BookMVA("BDT", weights);
  if(kfold){ for(int i = 0; i < 10; i++)rd2.AddVariable(vs[i], &buf[i]); rd2.BookMVA("BDT", weights2); }
  // popMode (1-dic, la medida C usa todos los pares K -> mu): 0 solo dentro de la beam slice, 1 solo fuera, 2 las dos. Fuera:
  // BDT con las 10 variables de dentro más axis, clear y slice_min (opt_bdt2 con sigAll: señal todos los signal muons),
  // en dos mitades como el de dentro (wOut con la mitad par, wOut2 el gemelo), sobre su preselección (axis < 150, chi2_mu < 20)
  TMVA::Reader rdO("!Color:Silent"), rdO2("!Color:Silent"); float bufO[13];
  const char* vsO[13] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak", "axis", "clear", "slice_min"};
  if(popMode > 0){
    if(!wOut[0] || !wOut2[0]){ printf("ERROR: popMode > 0 necesita los BDT de fuera (wOut, wOut2)\n"); return 1; }
    for(int i = 0; i < 13; i++){ rdO.AddVariable(vsO[i], &bufO[i]); rdO2.AddVariable(vsO[i], &bufO[i]); }
    rdO.BookMVA("BDT", wOut); rdO2.BookMVA("BDT", wOut2);
  }
  long popN[2][2] = {{0}}, popOK[2][2] = {{0}};   // [papel][población]
  double tL[2] = {0}, tN[2][3] = {{0}}, tK[2] = {0};   // [papel]: suma de longitudes, K con paso > theta, K
  double rN[2] = {0}, rOK[2] = {0}, rL[2] = {0}, rS[2][3] = {{0}}, rSok[2][3] = {{0}}, nEv[2] = {0};
  long brk[6] = {0}, wrong[5] = {0}, wrongS[5] = {0};
  std::map<int, long> wkeyN[5], wkeyS[5];
  using Key = std::tuple<int, int, int>;
  const int N = 1000;
  for(auto& s : srcs){
    TTree* t = s.t; TTree* tru = s.tru;
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    auto roleE = [&](Long64_t e){ return s.fixedRole >= 0 ? s.fixedRole : roleOf(e); };
    // ---- truth: K madre de los signal muons (todas las capas): longitud y dispersiones; papel por evento
    std::map<Key, int> role;
    { Int_t run, sub, evt; t->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt"})t->SetBranchStatus(b, 1);
      t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
      for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e); role[Key{run, sub, evt}] = roleE(e); }
      t->ResetBranchAddresses(); }
    // truth: con la cadena completa (TrueKChain, d01d: elásticas + quasi-elásticas a lo largo de toda la K, la
    // definición de C; solo 20 y 30 grados) si está; si no, la trayectoria de la K madre (sin quasi-elásticos)
    const bool chain = tru->GetBranch("truekc_length");
    if(chain && &s == &srcs[0])printf("Truth de C: cadena completa de la K (TrueKChain: elásticas + quasi-elásticas; 10 grados sin definir)\n");
    const bool proc = tru->GetBranch("truekc_nhe10");
    { Int_t run, sub, evt, kor, n10, n20, n30, ntrj, e20, e30, q20, q30, np, he10 = 0, qe10 = 0; Float_t len;
      tru->SetBranchStatus("*", 0);
      auto B = [&](const char* b, void* a){ tru->SetBranchStatus(b, 1); tru->SetBranchAddress(b, a); };
      B("run", &run); B("subrun", &sub); B("evt", &evt); B("truemu_korigin", &kor);
      if(chain){ B("truekc_length", &len); B("truekc_nel20", &e20); B("truekc_nel30", &e30); B("truekc_nqe20", &q20); B("truekc_nqe30", &q30); B("truekc_npieces", &np); if(proc){ B("truekc_nhe10", &he10); B("truekc_nqe10", &qe10); } }
      else { B("truek_length", &len); B("truek_n10", &n10); B("truek_n20", &n20); B("truek_n30", &n30); B("truek_ntrj", &ntrj); }
      for(Long64_t e = 0; e < tru->GetEntries(); e++){
        tru->GetEntry(e); auto it = role.find(Key{run, sub, evt}); if(it == role.end() || it->second < 0)continue;
        if(chain){ if(kor < 0 || len <= 0 || np < 1)continue; n10 = proc ? he10 + qe10 : -1; n20 = e20 + q20; n30 = e30 + q30; }
        else if(kor < 0 || len <= 0 || ntrj < 2)continue;
        const int r = it->second; tK[r]++; tL[r] += len; const int n[3] = {n10, n20, n30};
        for(int i = 0; i < 3; i++)if(n[i] > 0)tN[r][i]++;
      }
      tru->ResetBranchAddresses(); }
    // ---- reco: parejas
    Int_t nc, pop[N], lev[N], sig[N], asn5[N], kn[N], nm10[N], fTrk[N], fTK[N], krun, ksub, kevt, clr[N]; Float_t axm[N], slm[N];
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
    Float_t fD[N], fL[N], fC2K[N], fC2P[N], fAng[N], fAngRR[N], fPD[N], fPA[N], fV[N], fDedx[N], fB[N];
    Int_t fN5[N], kcNp[N], kcQ20[N], kcE20[N], fPS[N], tPdg[N], tPar[N], fPdg[N];
    const bool d01e = t->GetBranch("cand_fmc_farn5");
    if(joinCut && !d01e){ printf("ERROR: joinCut necesita la d01e (cand_fmc_farn5)\n"); return 1; }
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &krun); I("subrun", &ksub); I("evt", &kevt);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk);
    if(popMode > 0){ I("cand_axis_min", axm); I("cand_clearcosmic", clr); I("cand_slice_min", slm); }
    I("cand_fmc_dist", fD); I("cand_fmc_length", fL); I("cand_fmc_chi2k", fC2K); I("cand_fmc_chi2p", fC2P); I("cand_fmc_istrack", fTrk);
    I("cand_fmc_truek", fTK); I("cand_fmc_angmax", fAng); I("cand_fmc_angmax_rr", fAngRR); I("cand_fmc_prevdist", fPD); I("cand_fmc_prevangle", fPA); I("cand_fmc_dedx", fDedx);
    if(d01e){ I("cand_fmc_farn5", fN5); I("cand_fmc_farvtx", fV); I("cand_fmc_farbeam", fB); I("cand_truekc_npieces", kcNp); I("cand_truekc_nqe20", kcQ20); I("cand_truekc_nel20", kcE20); I("cand_fmc_prevtruesame", fPS); I("cand_truepdg", tPdg); I("cand_trueparentpdg", tPar); I("cand_fmc_truepdg", fPdg); }
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      const int r = roleE(e); if(r < 0)continue;
      t->GetEntry(e); nEv[r]++;
      bool useTwin = kfold && e % 2 == 0;
      if(useKeys){ const int h = kfold::Half(kHalf, krun, ksub, kevt); if(h >= 0)useTwin = h == 0; else if(s.fixedRole == 0)nNoKey++; }
      for(int j = 0; j < nc; j++){
        const int pp = pop[j];
        if(pp < 0 || pp > 1 || (popMode == 0 && pp != 0) || (popMode == 1 && pp != 1))continue;
        if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || pr[j] < pMin || pr[j] > pMax)continue;
        if(pp == 0){
          if(std::min(fs[j], fa[j]) <= 10)continue;
          buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
          buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
          if(useTwin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
        }
        else {
          if(axm[j] >= 150)continue;
          bufO[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; bufO[1] = kd[j]; bufO[2] = kn[j]; bufO[3] = cnnm[j]; bufO[4] = mown[j]; bufO[5] = nm10[j];
          bufO[6] = cosb[j]; bufO[7] = dstop[j]; bufO[8] = arc10[j]; bufO[9] = ipk[j]; bufO[10] = axm[j]; bufO[11] = clr[j]; bufO[12] = slm[j];
          if(useTwin ? rdO2.EvaluateMVA("BDT") <= cutOut2 : rdO.EvaluateMVA("BDT") <= cutOut)continue;
        }
        if(fD[j] < 0 || fD[j] > dMax || fTrk[j] != 1 || fL[j] < lMin || fC2K[j] < 0 || fC2K[j] >= fC2P[j])continue;
        if(fmDedxMin > 0 && fDedx[j] <= fmDedxMin)continue;   // 1-dic: dE/dx de la madre forzada en su parada
        if(chi2KMax > 0 && fC2K[j] >= chi2KMax)continue;        // 1-dic: chi2 de K de la madre forzada
        const bool ok = sig[j] == 1 && fTK[j] == 1;
        // parejas incorrectas (MC): 0 mu de señal, madre forzada que no es su K (por PDG de la madre forzada); 1 pi+ de una
        // K+ (K -> pi pi0 en reposo u otra desintegración) con su K como madre forzada; 2 pi+ de una K+, madre forzada que no
        // es la K; 3 mu+ de una K+ que no es mu de señal; 4 otro candidato (por PDG del candidato)
        int wcat = -1, wkey = 0;
        if(d01e && r == 0 && !ok){
          if(sig[j] == 1){ wcat = 0; wkey = fPdg[j]; }
          else if(tPdg[j] == 211 && tPar[j] == 321)wcat = fTK[j] == 1 ? 1 : 2;
          else if(tPdg[j] == -13 && tPar[j] == 321)wcat = 3;
          else { wcat = 4; wkey = tPdg[j]; }
        }
        rN[r]++; if(ok)rOK[r]++; rL[r] += fL[j]; popN[r][pp]++; if(ok)popOK[r][pp]++;
        const bool hasJoin = fPD[j] >= 0 && fPD[j] < 3;
        const bool joinOK = !joinCut || (fN5[j] <= 1 && (fV[j] < 0 || fV[j] > 10) && (joinCut < 2 || fPA[j] < 90));
        const float aIn = fAngRR[j] > rrMin ? fAng[j] : -1.f, aJ = (hasJoin && joinOK) ? fPA[j] : -1.f;
        const double ang = std::max(aIn, aJ);
        if(tpo && d01e){ po_role = r; po_ok = ok; po_np = kcNp[j]; po_n5 = fN5[j]; po_fps = fPS[j]; po_pa = hasJoin ? fPA[j] : -1.f; po_pd = fPD[j];
          po_ain = aIn; po_len = fL[j]; po_vtx = fV[j]; po_beam = fB[j]; tpo->Fill(); }
        if(wcat >= 0){ wrong[wcat]++; if(ang > 20)wrongS[wcat]++; if(wcat == 0 || wcat == 4){ wkeyN[wcat][wkey]++; if(ang > 20)wkeyS[wcat][wkey]++; } }
        for(int i = 0; i < 3; i++)if(ang > kTh[i]){ rS[r][i]++; if(ok)rSok[r][i]++; }
        // desglose (MC, 20 grados): 0 pareja incorrecta; 1 unión, quasi-elástico; 2 unión, vértice; 3 unión, misma K
        // (Pandora partió la K sin dispersión); 4 codo dentro, con dispersión > 20 en la cadena; 5 codo dentro, sin ella
        if(d01e && r == 0 && ang > 20){
          int cat;
          if(!ok)cat = 0;
          else if(aJ > 20 && aJ >= aIn)cat = fPS[j] == 1 ? 3 : (kcNp[j] > 1 ? 1 : 2);
          else cat = (kcQ20[j] + kcE20[j] > 0) ? 4 : 5;
          brk[cat]++;
        }
      }
    }
    t->ResetBranchAddresses();
  }
  const char* rn[2] = {"MC", "PD"};
  if(ext)printf("Medida C simulada: MC = todo %s, PD = todo %s%s\n", xs, pdFile, kfold ? " (BDT en dos mitades: pares con el gemelo)" : "");
  if(useKeys)printf("  mitad de entrenamiento por clave de evento (%s); eventos del MC sin clave: %ld\n", kfoldRef, nNoKey);
  else printf("Medida C simulada (%s)\n", oddOnly ? "MC = entrada%4 == 1, PD = entrada%4 == 3" : "MC = par, PD = impar");
  printf("  parejas = BDT > %.2f%s, p en [%.0f, %.0f], fmc traza a < %.0f cm, chi2 K < chi2 p, L > %.0f cm\n",
         cut, kfold ? Form(" (gemelo > %.2f)", cut2) : "", pMin, pMax, dMax, lMin);
  for(int r = 0; r < 2; r++)printf("  %s: %.0f eventos; truth: %.0f K madre, suma L %.0f cm | reco: %.0f parejas (%.0f correctas, %.0f %%), suma L %.0f cm\n",
                                   rn[r], nEv[r], tK[r], tL[r], rN[r], rOK[r], 100*rOK[r]/std::max(1., rN[r]), rL[r]);
  printf("  theta | sigma true MC, PD (mb)        | reco MC, PD: K dispersadas (correctas) y sigma_reco (mb) | c = true/reco (MC) | sigma medida PD (mb) | cierre | parejas dispersadas en datos\n");
  for(int i = 0; i < 3; i++){
    double sT[2], sR[2];
    for(int r = 0; r < 2; r++){ sT[r] = tL[r] > 0 ? tN[r][i]/(nAr*tL[r])*1e27 : 0; sR[r] = rL[r] > 0 ? rS[r][i]/(nAr*rL[r])*1e27 : 0; }
    const double c = sR[0] > 0 ? sT[0]/sR[0] : 0, sM = sR[1]*c;
    const double eM = (rS[1][i] > 0 && rS[0][i] > 0 && tN[0][i] > 0) ? sM*std::sqrt(1/rS[1][i] + 1/rS[0][i] + 1/tN[0][i]) : 0;   // PD + MC (reco y truth) en c
    printf("  %4.0f  | %7.1f %7.1f | %4.0f (%3.0f) %7.1f ; %4.0f (%3.0f) %7.1f | %5.2f | %7.1f +- %5.1f | %+6.1f %% | %5.0f\n", kTh[i], sT[0], sT[1],
           rS[0][i], rSok[0][i], sR[0], rS[1][i], rSok[1][i], sR[1], c, sM, eM, sT[1] > 0 ? 100*(sM/sT[1] - 1) : 0., rS[1][i]*nEvData/std::max(1., nEv[1]));
    if(sT[1] > 0 && eM > 0)printf("          cierre en sigmas (PD + MC en c): %+.2f\n", (sM - sT[1])/eM);
  }
  if(popMode > 0)for(int r = 0; r < 2; r++)printf("  %s por población: dentro %ld parejas (%ld correctas), fuera %ld (%ld correctas); BDT de fuera > %.2f (gemelo %.2f)\n",
                                              rn[r], popN[r][0], popOK[r][0], popN[r][1], popOK[r][1], cutOut, cutOut2);
  if(chi2KMax > 0)printf("  madre forzada con chi2 de K < %.1f\n", chi2KMax);
  if(fmDedxMin > 0)printf("  madre forzada con dE/dx > %.1f MeV/cm en su parada\n", fmDedxMin);
  if(joinCut)printf("  uniones contadas solo si farn5 <= 1 y farvtx > 10%s\n", joinCut > 1 ? " y prevangle < 90" : "");
  { long tot = 0; for(long b : brk)tot += b;
    if(tot){ const char* bn[6] = {"pareja incorrecta", "correcta, unión en un quasi-elástico", "correcta, unión en el vértice de producción",
                                  "correcta, unión con la misma K (Pandora la partió)", "correcta, codo dentro, con dispersión > 20 en la cadena", "correcta, codo dentro, sin dispersión > 20 (falso)"};
      printf("  Desglose de las K dispersadas > 20 grados reconstruidas en el MC (%ld):\n", tot);
      for(int k = 0; k < 6; k++)printf("    %-58s %4ld (%4.1f %%)\n", bn[k], brk[k], 100.*brk[k]/tot);
      printf("    señal en lo contado (QE en la unión + codo con dispersión true): %.1f %%\n", 100.*(brk[1] + brk[4])/tot); } }
  { long tw = 0, tws = 0; for(int k = 0; k < 5; k++){ tw += wrong[k]; tws += wrongS[k]; }
    if(tw){ const char* wn[5] = {"mu de señal, madre forzada que no es su K", "pi+ de una K+, con su K como madre forzada",
                                 "pi+ de una K+, madre forzada que no es su K", "mu+ de una K+ que no es mu de señal", "otro candidato"};
      printf("  Parejas incorrectas del MC: %ld (dispersadas > 20 grados: %ld)\n", tw, tws);
      for(int k = 0; k < 5; k++){
        printf("    %-46s %4ld (%4.1f %%), dispersadas %4ld (%4.1f %% de ellas)\n", wn[k], wrong[k], 100.*wrong[k]/tw, wrongS[k], 100.*wrongS[k]/std::max(1L, wrong[k]));
        if(k == 0 || k == 4){
          std::vector<std::pair<int, long>> v(wkeyN[k].begin(), wkeyN[k].end());
          std::sort(v.begin(), v.end(), [](auto& a, auto& b){ return a.second > b.second; });
          printf("      PDG %s:", k == 0 ? "de la madre forzada" : "del candidato");
          for(size_t i = 0; i < std::min<size_t>(7, v.size()); i++)printf(" %d (%ld, disp. %ld)", v[i].first, v[i].second, wkeyS[k][v[i].first]);
          printf("\n");
        }
      } } }
  if(fpo){ fpo->cd(); tpo->Write(); fpo->Close(); printf("  parejas escritas en %s\n", pairOut); }
  return 0;
}
