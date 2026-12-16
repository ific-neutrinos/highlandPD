// Validación del BDT nominal con muestras de control (9-dic-2026): datos/MC de las 10 entradas y de la salida del BDT, y
// fracción por encima del corte (eficiencia del BDT) en datos y en MC, en dos muestras que se seleccionan en los árboles xs
// sin usar ninguna entrada del BDT (salvo la opción michelCut en los protones):
//   cos : mu cósmicos que paran (fuera de la beam slice, cand_clearcosmic, cand_level >= 1, 0 <= chi2_mu < 20, caras > 10 cm,
//         guardado completo; por defecto parada en x < 0, porque en x > 0 el MC tiene pileup del haz en tiempo, 4-dic).
//         Validan la parada y el Michel (dedx_stop, ar_charge10, michel_own, nmich10, cnn_michel).
//   prot: protones secundarios que paran (beam slice, cand_level >= 1, guardado completo, caras > 10 cm, parada a >= 10 cm de
//         los huecos de las APA, sin hijas, ninguna hija con un extremo a < 10 cm de la parada, media truncada sin 5 cm de
//         cada extremo cand_trmean_body > tmCut). Versión en el árbol xs de stopping_protons.C (allí la etiqueta es la media
//         truncada en rr 10-30 cm). Sin corte de chi2 ni de Michel por defecto: el Michel de los protones mide la tasa de
//         Michel falsos. Validan las variables de dE/dx alto (la K: k_dedx, as_mean5, dedx_stop, intpeak).
// BDT con carga calibrada (as_mean5_cal, ar_charge10_cal), gemelo por k-fold en el MC (kfoldRef) y por paridad de la
// entrada en los datos, como dataMC_bdtscore.C y measB_data.C; corte cut (nominal) / cut2 (gemelo).
// dedxScaleMC (prueba del 9-dic): multiplica k_dedx, dedx_stop e intpeak del MC (no la carga) antes de evaluar el BDT.
// Medias de las entradas en la cola (salida > tailCut, 0,10 por defecto) para ver qué empuja la diferencia.
// Figuras: MC apilado por la partícula true (la categoría mayoritaria abajo), normalizado al número de candidatos de datos.
//
//   root -l -b -q 'test/phase2/dataMC_bdtcontrol.C+("mc/xs_v100to105d01h.root", "data/xs_data_6GeV_d01i.root",
//       "mc/opt_bdt_h_cal/dataset/weights/bdt0_BDT.weights.xml", "mc/opt_bdt_h_cal_h1/dataset/weights/bdt0_BDT.weights.xml",
//       "mc/xs_v100to105d01h.root", "figs_bdtcontrol/bdtctl")'
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TPad.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include "bdt_reader_vars.h"
#include <map>
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdio>
#include <string>
#include "TRandom3.h"
#include "TGraph.h"
#include "TFile.h"
#include <cmath>
#include <vector>

int dataMC_bdtcontrol(const char* mcFiles, const char* dataFiles, const char* weights, const char* weights2, const char* kfoldRef,
                      const char* out = "figs_bdtcontrol/bdtctl", double cut = 0.18, double cut2 = 0.23, double tmCut = 3.0,
                      bool cosXneg = true, bool michelCut = false, double pNom = 6, double tailCut = 0.10, double dedxScaleMC = 1.0,
                      const char* corrFile = "", double smearScale = 0, unsigned seed = 4357, bool muAnchor = true, double trkSmear = 0,
                      int corrMode = 0, bool ccalUnits = false, bool cosT0 = false, double mipAnchor = 0,
                      const char* trkAng = "", const char* aHit = "", double rQscale = 1,
                      double protHsegMax = 1e9, double protChi2pMax = 1e9, int beamMode = 0){
  // beamMode = 1 (14-dic, muestras de control de 1 GeV, pasada con el modo de 1 GeV): las dos muestras son la partícula del haz
  // (candidato primario de la beam slice; el inicio está en la cara: no se exige caras > 10 en el inicio), por r = p de rango
  // de mu / momento del haz (BI), igual en datos y MC (la BI no separa mu de pi a 1 GeV; beam_species en MC es siempre 2):
  //   muestra 0: partícula del haz que para con r > 0,5 (mu y pi+: pi+ -> mu+ a 4 mm, misma parada y Michel; MC v1_01: 72 % mu,
  //              28 % pi, 0 p): la parada y el Michel. Sin cortes de Michel.
  //   muestra 1: protones del haz, r < 0,45 (MC: p 595, pi 477, mu 79 en r < 0,5; la media truncada y sin hijas limpian los pi):
  //              como los protones secundarios (sin hijas, nada en la parada, trmean_body > tmCut, fuera de los huecos).
  // 10-dic (variaciones justificadas por las medidas, corrMode 1): trkAng = anchura por traza por intervalo de theta_XZ
  // ("0.047,0.043,..."; si no está vacío sustituye a trkSmear), aHit = a del smearing por hit por intervalo (sustituye a los de
  // stopping_protons_all_q_ss.log; después x smearScale), rQscale = escala de los puntos de r_Q de los protones (no del ancla).
  auto ParseList = [](const char* l, double* v){ int n = 0; TObjArray* a = TString(l).Tokenize(",");
    for(int i = 0; i < a->GetEntries() && i < 5; i++)v[n++] = ((TObjString*)a->At(i))->GetString().Atof(); delete a; for(int i = n; i < 5 && n > 0; i++)v[i] = v[n - 1]; return n; };
  double trkW[5]; for(int i = 0; i < 5; i++)trkW[i] = trkSmear;
  if(trkAng[0])ParseList(trkAng, trkW);
  // cosT0 (9-dic): cósmicos de control solo con T0 (cand_t0 > -900, pasada d01i en datos y MC): la x está bien puesta.
  // mipAnchor > 0: ancla de MIP plana con ese valor de dE/dx datos/MC (cósmicos con T0, cosmic_anchor_t0.C: 1,002 +- 0,007;
  // decisión del usuario, 9-dic: 1,00, variación +-0,7 %); 0: la de todos los cósmicos (sube con el ángulo por la x sin T0).
  // corrMode 0: corrección a nivel de dE/dx (g(dE/dx, theta_XZ) de stopping_protons_angle.C var = 0).
  // corrMode 1 (9-dic, tarde): corrección en CARGA (corrFile de stopping_protons_angle.C var = 1: r_Q frente a la carga del MC
  //   en 10^4 e/cm). Variables de dE/dx del MC: v -> Q = f_MC^-1(v) -> Q' = r_Q(Q, theta_XZ) Q (1 + traza) + Gaus(aQ min(Q, 16)/sqrt(n))
  //   -> v' = f_datos(Q'), con f_MC = Box ArgoNeuT y f_datos = Box ArgoNeuT + RecombinationDataCorrection (E = 0,525 kV/cm, la
  //   media del campo local). Variables de carga del MC (as_mean5_cal, ar_charge10_cal): x r_Q(theta_XZ) (en la carga de
  //   2,5 MeV/cm para as_mean5 y en la de dedx_stop para ar_charge10) x el mismo factor por traza; smearing por hit en as_mean5.
  //   Ancla de MIP: el cociente de los cósmicos que paran (muR) pasado a carga con la misma cadena.
  // ccalUnits: carga calibrada de datos x C_MC/C_datos (1,0156e-3/1,038e-3): cand_qcal_* no divide por C_cal, así que datos y
  //   MC están en ADC distintos; con esto se comparan en electrones (en las unidades del MC, con las que se entrenó el BDT).
  // Corrección del dE/dx del MC (9-dic, aproximación a nivel de variable, de stopping_protons_angle.C): a k_dedx, dedx_stop e
  // intpeak, v -> g(theta_XZ, v) v (g = cociente de MPV de la Landau, rmpv_thetaXZ_<ib> de corrFile, interpolado y constante
  // fuera) + Gaus(0, smearScale a_ib min(v, 8)/sqrt(n)), con a_ib del ajuste de sigma_extra por hit y n = hits promediados
  // (5 en k_dedx e intpeak, 7 en dedx_stop). theta_XZ de la cuerda inicio-parada del candidato. La forma buena es por hit
  // (dEdxMCCorrection con tablas nuevas): esta no recoge el sesgo del máximo de intpeak con el smearing.
  TGraph* gC[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  // a_ib del smearing por hit (stopping_protons_full_ss_cap8.log, 9-dic, toda la estadística: 0,051 0,053 0,059 0,073 0,118;
  // en 45-90 grados poca estadística y el MC ya queda más ancho por hit tras el smearing: se usa el valor de 30-45).
  // Antes (600 ficheros, v100): 0,0614 0,0664 0,0540 0,0592 0,0603.
  const double aS[5] = {0.0509, 0.0534, 0.0589, 0.0589, 0.0589}, kAB[6] = {0, 15, 30, 45, 60, 90};
  TRandom3 rnd(seed);
  if(corrFile[0] && corrMode == 0){ TFile fc(corrFile); for(int ib = 0; ib < 5; ib++){ TGraph* g = (TGraph*)fc.Get(Form("rmpv_thetaXZ_%d", ib)); if(g){ g->Sort(); gC[ib] = (TGraph*)g->Clone(Form("gC%d", ib)); } }
    // anclaje a dE/dx de MIP con los cósmicos que paran (mediana de dedx_stop datos/MC por theta_XZ de la cuerda, 6 GeV d01i/d01h,
    // 9-dic): ahí el cociente SUBE con el ángulo (al revés que en los protones); g se interpola entre este punto y los de protones
    const double muX[5] = {2.743, 2.750, 2.609, 2.338, 1.969}, muR[5] = {1.004, 1.025, 1.040, 1.059, 1.062};
    if(muAnchor)for(int ib = 0; ib < 5; ib++)if(gC[ib]){ gC[ib]->SetPoint(gC[ib]->GetN(), muX[ib], muR[ib]); gC[ib]->Sort(); }
    printf("Corrección del dE/dx del MC: escala de %s%s, smearing x %.2f\n", corrFile, muAnchor ? " + anclaje de muones" : "", smearScale); }
  auto Corr = [&](double v, double thXZ, int n){
    if(v <= 0)return v;
    int ib = 4; for(int i = 0; i < 5; i++)if(thXZ >= kAB[i] && thXZ < kAB[i+1]){ ib = i; break; }
    TGraph* g = gC[ib]; double gv = 1;
    if(g && g->GetN() > 0){ const double x0 = g->GetX()[0], x1 = g->GetX()[g->GetN() - 1]; gv = g->GetN() == 1 ? g->GetY()[0] : g->Eval(std::min(x1, std::max(x0, v))); }
    double w = gv*v;
    if(smearScale > 0)w += rnd.Gaus(0, smearScale*aS[ib]*std::min(w, 8.)/std::sqrt(double(n)));
    return w; };
  // cadena carga <-> dE/dx (10^4 e/cm, MeV/cm)
  const double kRho = 1.38877, kW = 23.6e-6, kE = 0.525;
  auto fMC = [&](double q){ const double b = 0.212/(kRho*kE); return (std::exp(b*kW*q*1e4) - 0.93)/b; };
  auto fMCinv = [&](double de){ const double b = 0.212/(kRho*kE); const double a = 0.93 + b*de; return a > 0 ? std::log(a)/(b*kW)/1e4 : 0; };
  auto fData = [&](double q){ const double d0 = fMC(q), u = 0.93 + 0.212*d0/(kRho*kE); if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195; };
  // a del smearing por hit en carga (stopping_protons_all_q_ss.log); se rellena abajo
  double aQ[5] = {0, 0, 0, 0, 0};
  TGraph* gQ[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  if(corrMode == 1){
    TFile fc(corrFile);
    for(int ib = 0; ib < 5; ib++){ TGraph* g = (TGraph*)fc.Get(Form("rmpv_thetaXZ_%d", ib)); if(g){ g->Sort(); gQ[ib] = (TGraph*)g->Clone(Form("gQ%d", ib));
      for(int i = 0; i < gQ[ib]->GetN(); i++)gQ[ib]->SetPoint(i, gQ[ib]->GetX()[i], rQscale*gQ[ib]->GetY()[i]); } }
    const double muX[5] = {2.743, 2.750, 2.609, 2.338, 1.969}, muRall[5] = {1.004, 1.025, 1.040, 1.059, 1.062};
    // con T0 (cosmic_anchor_t0_6GeV.log, 9-dic): 1,001 0,999 1,009 1,004 0,981
    const double muRt0[5] = {1.001, 0.999, 1.009, 1.004, 0.981};
    double muRflat[5]; for(int ib = 0; ib < 5; ib++)muRflat[ib] = mipAnchor;
    const double* muR = mipAnchor > 0 ? muRflat : muRall; (void)muRt0;
    for(int ib = 0; ib < 5; ib++){
      const double qm = fMCinv(muX[ib]);
      double qd = qm; for(int it = 0; it < 60; it++){ const double d = fData(qd) - muR[ib]*muX[ib]; qd -= d/((fData(qd*1.001) - fData(qd))/(qd*0.001)); }
      if(muAnchor && gQ[ib]){ gQ[ib]->SetPoint(gQ[ib]->GetN(), qm, qd/qm); gQ[ib]->Sort(); }
      printf("  ancla de MIP en carga, theta_XZ %d: Q_MC %.2f, r_Q %.4f (r_dE %.3f)\n", ib, qm, qd/qm, muR[ib]);
    }
    // stopping_protons_all_q_ss.log (9-dic): 0,0317 0,0349 0,0381 0,0468 0,0520; en 60-90 poca estadística: el de 45-60
    double aQin[5] = {0.0317, 0.0349, 0.0381, 0.0468, 0.0468};
    if(aHit[0])ParseList(aHit, aQin);
    for(int ib = 0; ib < 5; ib++)aQ[ib] = aQin[ib]*smearScale;
    printf("Corrección en carga del MC: r_Q de %s (x %.4f)%s, smearing por hit x %.2f, a =", corrFile, rQscale, muAnchor ? " + ancla de MIP" : "", smearScale);
    for(int ib = 0; ib < 5; ib++)printf(" %.4f", aQ[ib]); printf("; por traza"); for(int ib = 0; ib < 5; ib++)printf(" %.4f", trkW[ib]); printf("\n");
  }
  auto RQ = [&](int ib, double q){ TGraph* g = gQ[ib]; if(!g || g->GetN() == 0)return 1.;
    const double x0 = g->GetX()[0], x1 = g->GetX()[g->GetN() - 1]; return g->GetN() == 1 ? g->GetY()[0] : g->Eval(std::min(x1, std::max(x0, q))); };
  auto ThBin = [&](double th){ for(int i = 0; i < 5; i++)if(th >= kAB[i] && th < kAB[i+1])return i; return 4; };
  gStyle->SetOptStat(0);
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  const char* vs[10] = {"as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10_cal", "intpeak"};
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  // 16-dic: entradas leídas del fichero de pesos (BDT sin las del Michel, BDT de 3 GeV; bdt_reader_vars.h)
  if(bdtvars::Declare(rd, weights, vs, buf) < 0 || bdtvars::Declare(rd2, weights2, vs, buf) < 0)return 1;
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);

  // variables: las 10 entradas (carga calibrada), salida del BDT y p de rango
  const int NV = 12, NS = 2, NC = 5;
  const char* vn[NV] = {"as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10_cal", "intpeak", "bdt", "prange"};
  const char* vt[NV] = {"Calibrated mean charge of the hits within 5 cm of the start (ADC#timestick)",
                        "dE/dx of the PFParticle end at the start (MeV/cm)", "PFParticles with an end within 10 cm of the start",
                        "Mean CNN Michel score of the candidate", "Mean CNN Michel score of own hits within 5 cm of the stop",
                        "Hits with CNN Michel > 0.5 within 10 cm of the stop", "cos#theta(start #rightarrow stop, beam axis)",
                        "dE/dx in the last 5 cm (MeV/cm)", "Calibrated charge within 10 cm of the stop (ADC#timestick)",
                        "Interior dE/dx peak (5-hit mean, MeV/cm)", "BDT score", "p_{range} (#mu hypothesis, MeV/c)"};
  const int nb[NV] = {40, 30, 10, 40, 30, 20, 40, 30, 40, 30, 50, 45};
  const double lo[NV] = {0, 0, 0, 0, -1.5, 0, -1, 0, 0, 0, -0.5, 100}, hi[NV] = {400, 15, 10, 1, 1.5, 20, 1, 30, 30000, 30, 0.5, 550};
  const char* sn[NS] = {beamMode ? "bmu" : "cos", beamMode ? "bp" : "prot"};
  const char* st[NS] = {beamMode ? "stopping beam #mu/#pi" : "stopping cosmic #mu", beamMode ? "stopping beam p" : "stopping secondary p"};
  // categorías por la partícula true del candidato
  const char* cname[NC] = {"p", "#mu", "#pi^{#pm}", "e, #gamma", "other"};
  const int col[NC] = {8, 7, 4, 5, kGray + 1};
  auto Cat = [](int pdg){ const int a = std::abs(pdg); return a == 2212 ? 0 : a == 13 ? 1 : a == 211 ? 2 : (a == 11 || a == 22) ? 3 : 4; };
  TH1D *hm[NS][NV][NC], *hd[NS][NV];
  for(int s = 0; s < NS; s++)for(int v = 0; v < NV; v++){
    hd[s][v] = new TH1D(Form("d_%s_%s", sn[s], vn[v]), "", nb[v], lo[v], hi[v]);
    for(int c = 0; c < NC; c++){ hm[s][v][c] = new TH1D(Form("m_%s_%s_%d", sn[s], vn[v], c), "", nb[v], lo[v], hi[v]);
      hm[s][v][c]->SetFillColor(col[c]); hm[s][v][c]->SetLineColor(col[c]); } }
  // fracción por encima del corte: nominal (cut/cut2) y barrido con el mismo umbral para las dos mitades
  const int NT = 9; const double tScan[NT] = {-0.2, -0.1, 0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30};
  double tailSum[2][NS][NV] = {{{0}}}, tailN[2][NS] = {{0}};
  struct RwCand { int s; bool pass; int bin[10]; };
  std::vector<RwCand> rwMC;   // medias en la cola (salida > tailCut)
  double nEv[2] = {0, 0}, nCand[2][NS] = {{0}}, nPass[2][NS] = {{0}}, nScan[2][NS][NT] = {{{0}}}, nPassCat[NS][NC] = {{0}};
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TChain t("ana");
    TObjArray* fl = TString(side ? dataFiles : mcFiles).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
    Int_t run, sub, evt, hs, nc, pop[N], lev[N], sv[N], cc[N], asn5[N], kn[N], nm10[N], nd[N], dns[N], tpdg[N];
    Float_t stt[N][3], pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N], stp[N][3], tmb[N];
    t.SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev);
    I("cand_savemode", sv); I("cand_clearcosmic", cc); I("cand_prange", pr); I("cand_chi2mu", chi2mu); I("cand_faces_stop", fs);
    I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); I("cand_stop", stp); I("cand_start", stt);
    I("cand_ndau", nd); I("cand_dau_nearstop", dns); I("cand_trmean_body", tmb);
    Float_t hsm[N], c2p[N]; I("cand_hseg_max", hsm); I("cand_chi2p", c2p);   // 10-dic: limpieza de piones en los protones
    Float_t ct0[N]; if(cosT0)I("cand_t0", ct0);
    Int_t isPrim[N]; Float_t bmom = -1; if(beamMode){ I("cand_isprimary", isPrim); I("beam_mom", &bmom); }
    if(!side)I("cand_truepdg", tpdg);
    const Long64_t ne = t.GetEntries();
    for(Long64_t e = 0; e < ne; e++){
      t.GetEntry(e); nEv[side]++;
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int hh = kfold::Half(kHalf, run, sub, evt); if(hh >= 0)twin = hh == 0; }
      for(int j = 0; j < std::min(nc, N); j++){
        int s1 = -1;
        if(beamMode){
          if(lev[j] < 1 || sv[j] != 2 || fs[j] <= 10 || pop[j] != 0 || !isPrim[j] || bmom <= 0)continue;
          const double r = pr[j]/(1000.*bmom);
          const double gapB = stp[j][2] < -900 ? 1e9 : std::min(std::abs(stp[j][2] - 230.), std::abs(stp[j][2] - 462.));
          if(gapB < 10)continue;
          if(r > 0.5)s1 = 0;
          else if(r < 0.45 && nd[j] == 0 && dns[j] == 0 && tmb[j] > tmCut)s1 = 1;
          else continue;
        }
        else if(lev[j] < 1 || sv[j] != 2 || std::min(fs[j], fa[j]) <= 10)continue;
        const bool isCos = pop[j] == 1 && cc[j] == 1 && chi2mu[j] >= 0 && chi2mu[j] < 20 && (!cosXneg || stp[j][0] < 0) &&
                           (!cosT0 || ct0[j] > -900);
        const double gap = stp[j][2] < -900 ? 1e9 : std::min(std::abs(stp[j][2] - 230.), std::abs(stp[j][2] - 462.));
        const bool isProt = pop[j] == 0 && hs && gap >= 10 && nd[j] == 0 && dns[j] == 0 && tmb[j] > tmCut &&
                            (protHsegMax > 1e8 || (hsm[j] >= 0 && hsm[j] < protHsegMax)) && (protChi2pMax > 1e8 || (c2p[j] >= 0 && c2p[j] < protChi2pMax)) &&
                            (!michelCut || (nm10[j] == 0 && mown[j] < 0.5));
        if(!beamMode && !isCos && !isProt)continue;
        const int s = beamMode ? s1 : isCos ? 0 : 1;
        buf[0] = (asn5[j] > 0 && qst[j] > 0) ? qst[j]*asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j];
        buf[4] = mown[j]; buf[5] = nm10[j]; buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = qsp[j] > 0 ? qsp[j]*arc10[j] : -1; buf[9] = ipk[j];
        if(side && ccalUnits){ const double cu = 1.0156e-3/1.038e-3; if(buf[0] > 0)buf[0] *= cu; if(buf[8] > 0)buf[8] *= cu; }
        if(!side && corrMode == 1){
          const double dx = stp[j][0] - stt[j][0], dz = stp[j][2] - stt[j][2];
          const int ib = ThBin(std::atan2(std::abs(dx), std::abs(dz))*180/M_PI);
          const double f1 = trkW[ib] > 0 ? 1 + rnd.Gaus(0, trkW[ib]) : 1, f2 = trkW[ib] > 0 ? 1 + rnd.Gaus(0, trkW[ib]) : 1;
          auto CQ = [&](double v, int n, double f){ if(v <= 0)return v; const double q = fMCinv(v); if(q <= 0)return v;
            double q2 = RQ(ib, q)*q*f; if(aQ[ib] > 0)q2 += rnd.Gaus(0, aQ[ib]*std::min(q2, 16.)/std::sqrt(double(n))); return fData(q2); };
          buf[1] = CQ(buf[1], 5, f2); const double ds0 = buf[7]; buf[7] = CQ(buf[7], 7, f1); buf[9] = CQ(buf[9], 5, f1);
          if(buf[0] > 0){ buf[0] *= RQ(ib, fMCinv(2.5))*f1; if(aQ[ib] > 0 && asn5[j] > 0)buf[0] *= 1 + rnd.Gaus(0, aQ[ib]/std::sqrt(double(asn5[j]))); }
          if(buf[8] > 0)buf[8] *= RQ(ib, fMCinv(ds0 > 0 ? ds0 : 2.5))*f1;
        }
        else if(!side && corrFile[0]){
          const double dx = stp[j][0] - stt[j][0], dz = stp[j][2] - stt[j][2];
          const double th = std::atan2(std::abs(dx), std::abs(dz))*180/M_PI;
          buf[1] = Corr(buf[1], th, 5); buf[7] = Corr(buf[7], th, 7); buf[9] = Corr(buf[9], th, 5);
          // parte coherente por traza (9-dic: ~5 % en datos que no está en el MC): el mismo factor a las variables de la traza
          // (dedx_stop, intpeak); k_dedx es de otro PFParticle: su propio factor
          if(trkSmear > 0){ const double f1 = 1 + rnd.Gaus(0, trkSmear), f2 = 1 + rnd.Gaus(0, trkSmear); buf[7] *= f1; buf[9] *= f1; buf[1] *= f2; }
        }
        if(!side && dedxScaleMC != 1.0){ buf[1] *= dedxScaleMC; buf[7] *= dedxScaleMC; buf[9] *= dedxScaleMC; }   // prueba: escala del dE/dx del MC
        const double sc = twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT");
        const bool pass = sc > (twin ? cut2 : cut);
        const int k = side ? 0 : Cat(tpdg[j]);
        double val[NV]; for(int v = 0; v < 10; v++)val[v] = buf[v]; val[10] = sc; val[11] = pr[j];
        RwCand rc; rc.s = s; rc.pass = pass;
        for(int v = 0; v < NV; v++){
          const double x = std::min(hi[v] - 1e-6*(hi[v] - lo[v]), std::max(lo[v], val[v]));
          if(side)hd[s][v]->Fill(x); else hm[s][v][k]->Fill(x);
          if(v < 10)rc.bin[v] = hd[s][v]->FindBin(x);
        }
        if(!side)rwMC.push_back(rc);
        if(sc > tailCut){ tailN[side][s]++; for(int v = 0; v < NV; v++)tailSum[side][s][v] += std::min(hi[v], std::max(lo[v], val[v])); }
        nCand[side][s]++; if(pass){ nPass[side][s]++; if(!side)nPassCat[s][k]++; }
        for(int it = 0; it < NT; it++)if(sc > tScan[it])nScan[side][s][it]++;
      }
    }
  }
  printf("Validación del BDT con muestras de control (%.0f GeV, sin cortes del haz). BDT %s > %.2f / gemelo > %.2f\n", pNom, weights, cut, cut2);
  // 10-dic: repesado del MC entrada a entrada (1D): para cada entrada v, peso w = (datos/MC normalizados) en el bin de v del
  // candidato; fracción del MC sobre el corte repesada y cociente datos/MC. Dice qué entrada empuja el cociente (sin
  // correlaciones: es una prueba de diagnóstico, no una corrección).
  auto Reweight = [&](int s){
    const double eD = nPass[1][s]/nCand[1][s];
    printf("  repesado del MC entrada a entrada (1D) -> datos/MC de la fracción sobre el corte:\n");
    for(int v = 0; v < 10; v++){
      TH1D* m = (TH1D*)hm[s][v][0]->Clone("rwm"); for(int c = 1; c < NC; c++)m->Add(hm[s][v][c]);
      TH1D* r = (TH1D*)hd[s][v]->Clone("rwr"); r->Scale(1/std::max(1e-9, r->Integral())); m->Scale(1/std::max(1e-9, m->Integral())); r->Divide(m);
      double sw = 0, swp = 0;
      for(const auto& c : rwMC){ if(c.s != s)continue; const double w = r->GetBinContent(c.bin[v]); sw += w; if(c.pass)swp += w; }
      printf("     %-16s %.3f\n", vn[v], sw > 0 ? eD/(swp/sw) : 0.);
      delete m; delete r;
    }
  };
  printf("Eventos: MC %.0f, datos %.0f. Cósmicos: parada en x < 0 %s. Protones: trmean_body > %.1f, corte de Michel %s\n",
         nEv[0], nEv[1], cosXneg ? "sí" : "no", tmCut, michelCut ? "sí" : "no");
  for(int s = 0; s < NS; s++){
    printf("\n=== %s: candidatos por evento MC %.4f, datos %.4f (datos/MC %.3f); candidatos MC %.0f, datos %.0f\n", st[s],
           nCand[0][s]/nEv[0], nCand[1][s]/nEv[1], (nCand[1][s]/nEv[1])/(nCand[0][s]/nEv[0]), nCand[0][s], nCand[1][s]);
    printf("  composición MC (%%):"); for(int c = 0; c < NC; c++){ double n = hm[s][NV - 1][c]->Integral(); printf("  %s %.1f", cname[c], 100*n/nCand[0][s]); } printf("\n");
    printf("   %-16s %12s %12s %9s\n", "variable", "media MC", "media datos", "datos/MC");
    for(int v = 0; v < NV; v++){
      TH1D* m = (TH1D*)hm[s][v][0]->Clone("tmp"); for(int c = 1; c < NC; c++)m->Add(hm[s][v][c]);
      printf("   %-16s %12.4g %12.4g %9.3f\n", vn[v], m->GetMean(), hd[s][v]->GetMean(), m->GetMean() != 0 ? hd[s][v]->GetMean()/m->GetMean() : 0.);
      delete m;
    }
    printf("  en la cola (BDT > %.2f; MC %.0f, datos %.0f; medias con los valores recortados al rango de las figuras):\n", tailCut, tailN[0][s], tailN[1][s]);
    for(int v = 0; v < NV; v++){ const double mM = tailSum[0][s][v]/std::max(1., tailN[0][s]), mD = tailSum[1][s][v]/std::max(1., tailN[1][s]);
      printf("   %-16s %12.4g %12.4g %9.3f\n", vn[v], mM, mD, mM != 0 ? mD/mM : 0.); }
    const double eM = nPass[0][s]/nCand[0][s], eD = nPass[1][s]/nCand[1][s];
    const double sM = std::sqrt(eM*(1 - eM)/nCand[0][s]), sD = std::sqrt(eD*(1 - eD)/nCand[1][s]);
    printf("  fracción BDT > corte: MC %.5f +- %.5f, datos %.5f +- %.5f, datos/MC %.3f +- %.3f (%.0f y %.0f candidatos)\n", eM, sM, eD, sD,
           eD/eM, (eD/eM)*std::sqrt(std::pow(sM/eM, 2) + std::pow(sD/eD, 2)), nPass[0][s], nPass[1][s]);
    Reweight(s);
    printf("  MC sobre el corte por categoría:"); for(int c = 0; c < NC; c++)printf("  %s %.0f", cname[c], nPassCat[s][c]); printf("\n");
    printf("  barrido del umbral (mismo para las dos mitades):\n   %8s %10s %10s %9s\n", "umbral", "MC", "datos", "datos/MC");
    for(int it = 0; it < NT; it++){
      const double fM = nScan[0][s][it]/nCand[0][s], fD = nScan[1][s][it]/nCand[1][s];
      const double eR = (fM > 0 && fD > 0) ? (fD/fM)*std::sqrt((1 - fM)/nScan[0][s][it] + (1 - fD)/nScan[1][s][it]) : 0;
      printf("   %8.2f %10.5f %10.5f %9.3f +- %.3f\n", tScan[it], fM, fD, fM > 0 ? fD/fM : 0., eR);
    }
  }
  // figuras: una por variable y muestra, y una rejilla por muestra; MC normalizado al número de candidatos de datos
  TCanvas cv("cv", "", 900, 650);
  TCanvas cg("cg", "", 2400, 1300);
  TFile fo(Form("%s.root", out), "RECREATE");
  for(int s = 0; s < NS; s++){
    cg.Clear(); cg.Divide(4, 3);
    for(int v = 0; v < NV; v++){
      double nm = 0; for(int c = 0; c < NC; c++)nm += hm[s][v][c]->Integral();
      const double sc = nm > 0 ? hd[s][v]->Integral()/nm : 1;
      THStack* hs = new THStack(Form("hs_%s_%s", sn[s], vn[v]), Form(";%s;Candidates", vt[v]));
      // la categoría mayoritaria de la muestra abajo (p en los protones, mu en los cósmicos)
      const int order[2][NC] = {{1, 0, 2, 3, 4}, {0, 1, 2, 3, 4}};
      for(int ic = 0; ic < NC; ic++){ const int c = order[s][ic];
        TH1D* h = (TH1D*)hm[s][v][c]->Clone(Form("%s_n", hm[s][v][c]->GetName())); h->Scale(sc); hs->Add(h); h->Write(); }
      hd[s][v]->Write();
      hd[s][v]->SetMarkerStyle(20); hd[s][v]->SetMarkerSize(0.7); hd[s][v]->SetLineColor(kBlack);
      for(int pass = 0; pass < 2; pass++){
        if(pass == 0)cv.cd(); else cg.cd(v + 1);
        gPad->SetLogy(); gPad->SetLeftMargin(0.13);
        hs->SetMinimum(0.5); hs->SetMaximum(5*std::max(hs->GetMaximum(), hd[s][v]->GetMaximum()));
        hs->Draw("hist"); hd[s][v]->Draw("E1 same");
        if(v == 10){ const double ym = hs->GetMaximum();
          TLine* l1 = new TLine(cut, 0.5, cut, ym); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->SetLineColor(kRed); l1->Draw(); }
        TLegend* lg = new TLegend(0.72, 0.60, 0.89, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.03);
        lg->AddEntry(hd[s][v], "Data", "lep"); for(int ic = NC - 1; ic >= 0; ic--)lg->AddEntry(hm[s][v][order[s][ic]], cname[order[s][ic]], "f");
        lg->Draw();
        TLatex tt; tt.SetNDC(); tt.SetTextSize(0.035);
        tt.DrawLatex(0.13, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} %.0f GeV, %s, no beam cuts", pNom, st[s]));
        gPad->RedrawAxis();
        if(pass == 0){ cv.SaveAs(Form("%s_%s_%s.png", out, sn[s], vn[v])); cv.SaveAs(Form("%s_%s_%s.pdf", out, sn[s], vn[v])); }
      }
    }
    cg.SaveAs(Form("%s_%s_grid.png", out, sn[s]));
  }
  fo.Close();
  return 0;
}
