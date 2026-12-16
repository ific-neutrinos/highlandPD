// Medida B en datos (2-dic-2026): comparación con el mismo procedimiento en datos y en la simulación (decisión del 1-dic),
// Y_reco = N_K / N_haz, con la configuración nominal de measB_mock.C (incluido: mismo ajuste y mismas plantillas).
//
// Lado MC (fichero xs, con truth): BDT en dos mitades (kfoldRef, como en measB_mock), especie del haz TRUE (en el MC la
// instrumentación no emula los Cherenkov: beam_species vale 2 siempre), formas del ajuste, Y_reco del MC (mu de K
// seleccionados true) y de cada modelo (peso de producción del evento, kmodel_w).
// Lado datos (fichero data): sin truth; especie del haz por la instrumentación (beam_species: 0 e/mu/pi, 1 K, 2 p) o, con
// speciesTrue = 1, por la verdad (para probar la macro con pseudo-datos); los BDT de las dos mitades por la paridad de la
// entrada (ningún evento de datos entrenó nada). Calidad del haz con SCE, beam slice, clase pi reconstruida (piCut).
// A ciegas (blind = 1, por defecto): no se dan N_K, Y_reco de los datos ni el cociente; sí la escala ajustada, el chi2, los
// recuentos del haz y las bandas laterales (150-190 y 260-400 MeV/c, casi sin mu de K) frente al MC escalado.
//
//   root -l -b -q 'test/phase2/measB_data.C+("xs_v100to105d01f.root", "xs_data_6GeV.root", "opt_bdt_all/dataset/weights/bdt0_BDT.weights.xml", 0.20, "opt_bdt_all_h1/dataset/weights/bdt0_BDT.weights.xml", 0.21, "xs_v100to105d01c.root")'
//
// Pesos del haz de highland (15-dic-2026; BeamMomentumWeight, BeamCompositionWeight, BeamPartIdEffWeight; el MC tiene que
// venir de una pasada con toys: árbol all_syst con beamw_corr[NTOYS][3] y beamw_syst[NTOYS][3]):
//   beamW = 0: sin pesos (árbol ana del MC, como antes).
//   beamW = 1: corrección nominal: cada evento del MC con w = prod_k beamw_corr[0][k] (el valor central de cada peso).
//   beamW = 2: además, sistemático por toys: en el toy t el evento pesa w_t = prod_k beamw_syst[t][k]. OJO: en highland
//     Systematic = valor central + error x variación, así que w_t SUSTITUYE a w (no se multiplica por él: eso aplicaría la
//     corrección dos veces). Por toy se rehacen las plantillas, se reajustan los datos y se recalcula el MC; el sistemático
//     es la dispersión de datos/MC entre toys. toyOut: una línea por toy y especie (p_nom, especie, toy, datos/MC, Y datos,
//     Y MC) para los cocientes dobles con el mismo toy en las tres energías (measB_beamsyst.C).
//   beamComp (bitmask, por defecto 7): qué pesos entran (1 identificación, 2 composición, 4 momento), para separar su efecto.
#include "measB_mock.C"
#include "TGraph.h"
#include "bdt_reader_vars.h"
#include <array>
#include <vector>

int measB_data(const char* xs, const char* data, const char* weights, double cut = 0.20, const char* weights2 = "",
               double cut2 = 0.21, const char* kfoldRef = "", int blind = 1, int speciesTrue = 0, int piCut = 1,
               int freeScale = 1, int bkgMode = 2, double emCut = 0.8, double zMu = 550, double gapCut = 0,
               const char* corrFile = "", int ccalUnits = 0, int seed = 4357, const char* outRoot = "",
               int beamW = 0, const char* toyOut = "", int beamComp = 7){
  using namespace mbm;
  gBkgMode = bkgMode; gFreeScale = freeScale; InitSigShape();
  // 10-dic: corrección nominal de la calorimetría (como dataMC_bdtcontrol.C con corrMode 1, ancla de MIP 1,00, smearing por
  // traza por ángulo y por hit): corrFile = r_Q(Q, theta_XZ) de los protones (figs_stopping_protons/all_q_b6_2c.root);
  // ccalUnits: carga calibrada de datos en las unidades del MC (C_cal 1,0156e-3 / 1,038e-3)
  const bool doCorr = corrFile[0];
  TRandom3 rnd(seed);
  const double kRho = 1.38877, kW = 23.6e-6, kE = 0.525, kAB[6] = {0, 15, 30, 45, 60, 90};
  auto fMC = [&](double q){ const double b = 0.212/(kRho*kE); return (std::exp(b*kW*q*1e4) - 0.93)/b; };
  auto fMCinv = [&](double de){ const double b = 0.212/(kRho*kE); const double a = 0.93 + b*de; return a > 0 ? std::log(a)/(b*kW)/1e4 : 0; };
  auto fData = [&](double q){ const double d0 = fMC(q), u = 0.93 + 0.212*d0/(kRho*kE); if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195; };
  const double aQ[5] = {0.0317, 0.0349, 0.0381, 0.0468, 0.0468}, trkW[5] = {0.047, 0.043, 0.036, 0.028, 0.028};
  TGraph* gQ[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  if(doCorr){
    TFile fc(corrFile);
    const double muX[5] = {2.743, 2.750, 2.609, 2.338, 1.969};
    for(int ib = 0; ib < 5; ib++){ TGraph* g = (TGraph*)fc.Get(Form("rmpv_thetaXZ_%d", ib)); if(!g)continue; g->Sort(); gQ[ib] = (TGraph*)g->Clone(Form("gQd%d", ib));
      const double qm = fMCinv(muX[ib]); double qd = qm;
      for(int it = 0; it < 60; it++){ const double d = fData(qd) - muX[ib]; qd -= d/((fData(qd*1.001) - fData(qd))/(qd*0.001)); }
      gQ[ib]->SetPoint(gQ[ib]->GetN(), qm, qd/qm); gQ[ib]->Sort(); }
    printf("Corrección de la calorimetría del MC: r_Q de %s + ancla de MIP 1,00, smearing por traza y por hit (semilla %d)\n", corrFile, seed);
  }
  if(ccalUnits)printf("Carga calibrada de datos en las unidades del MC (x %.4f)\n", 1.0156e-3/1.038e-3);
  auto RQ = [&](int ib, double q){ TGraph* g = gQ[ib]; if(!g || g->GetN() == 0)return 1.;
    const double a = g->GetX()[0], b = g->GetX()[g->GetN() - 1]; return g->Eval(std::min(b, std::max(a, q))); };
  if(!weights2[0]){ printf("ERROR: hace falta el BDT gemelo (weights2)\n"); return 1; }
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  // 16-dic: entradas leídas del fichero de pesos (bdt_reader_vars.h), para BDT con otras entradas; carga calibrada si el BDT
  // usa as_mean5_cal o ar_charge10_cal (antes: "_cal" en la ruta; igual con los BDT nominales).
  gCal = 0; for(auto& x : bdtvars::Read(weights))if(x.find("_cal") != std::string::npos)gCal = 1;
  if(!gCal)gCal = std::string(weights).find("_cal") != std::string::npos;   // BDT con carga calibrada (8-dic; ver measB_mock.C)
  const char* vs[10] = {gCal ? "as_mean5_cal" : "as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", gCal ? "ar_charge10_cal" : "ar_charge10", "intpeak"};
  { const int n1 = bdtvars::Declare(rd, weights, vs, buf), n2 = bdtvars::Declare(rd2, weights2, vs, buf);
    if(n1 < 0 || n2 < 0)return 1; printf("BDT: %d entradas (nominal), %d (gemelo)\n", n1, n2); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  const int kNM = 8;
  const char* mn[kNM] = {"BERT 10.6", "FTFP_BERT 10.6 (nominal)", "FTF 10.6", "INCL 10.6", "BERT 11.2", "FTFP_BERT 11.2", "FTF 11.2", "INCL 11.2"};
  // [lado 0 MC, 1 datos][especie 0 e/mu/pi, 1 K]
  TH1D *hAll[2][2], *hK[2], *hP[2], *hPre[2][2];   // hPre (8-dic): antes del corte del BDT
  for(int r = 0; r < 2; r++)for(int s = 0; s < 2; s++){ hAll[r][s] = new TH1D(Form("da%d%d", r, s), "", nb, x0, x1); hPre[r][s] = new TH1D(Form("dpre%d%d", r, s), "", nb, x0, x1); }
  for(int s = 0; s < 2; s++){ hK[s] = new TH1D(Form("dk%d", s), "", nb, x0, x1); hP[s] = new TH1D(Form("dp%d", s), "", nb, x0, x1); }
  // 10-dic: MC por categoría true del candidato, antes [0] y después [1] del BDT (haz pi): 0 señal, 1 otros mu, 2 pi, 3 p,
  // 4 e/gamma, 5 otros
  const int kNCat = 6; TH1D* hCat[2][kNCat];
  for(int a = 0; a < 2; a++)for(int c = 0; c < kNCat; c++)hCat[a][c] = new TH1D(Form("cat%d_%d", a, c), "", nb, x0, x1);
  // 10-dic: traza (0) frente a cascada con traza forzada (1), antes [0] y después [1] del BDT, [lado], haz pi
  TH1D* hShw[2][2][2];
  for(int a = 0; a < 2; a++)for(int r = 0; r < 2; r++)for(int k = 0; k < 2; k++)hShw[a][r][k] = new TH1D(Form("shw%d%d%d", a, r, k), "", nb, x0, x1);
  auto Cat = [](int sg, int pdg){ const int a = std::abs(pdg); return sg == 1 ? 0 : a == 13 ? 1 : a == 211 ? 2 : a == 2212 ? 3 : (a == 11 || a == 22) ? 4 : 5; };
  double nBeam[2][2] = {{0}}, nKw[2][kNM] = {{0}}, nBeamP[2] = {0}, nBI[4] = {0};
  // pesos del haz: toys del MC (beamW = 2)
  const int kMaxToys = 500; int nToys = 0; double pNom = 0;
  std::vector<std::array<double, 2>> nBeamT; std::vector<std::array<TH1D*, 2>> hAllT, hKT, hPT;
  auto Toys = [&](int n){ nToys = n; nBeamT.assign(n, {0, 0}); hAllT.resize(n); hKT.resize(n); hPT.resize(n);
    for(int t = 0; t < n; t++)for(int s = 0; s < 2; s++){ hAllT[t][s] = new TH1D(Form("tA%d_%d", t, s), "", nb, x0, x1);
      hKT[t][s] = new TH1D(Form("tK%d_%d", t, s), "", nb, x0, x1); hPT[t][s] = new TH1D(Form("tP%d_%d", t, s), "", nb, x0, x1);
      for(TH1D* h : {hAllT[t][s], hKT[t][s], hPT[t][s]})h->SetDirectory(nullptr); } };   // se crean con el fichero del MC abierto
  bool hasKmw = false; long nNoKey = 0;
  // 15-dic: volcado opcional (MEASB_CANDOUT=<fichero.root>) de los sucesos del haz de pi del MC y de sus candidatos tras el BDT
  // (entrada, p de rango, categoría: 0 mu de K, 1 pi de K->pi pi0, 2 resto) para los toys de sesgo y cobertura (measB_toys.C).
  // Solo escribe: no cambia nada del resultado.
  const char* candOut = getenv("MEASB_CANDOUT");
  // 16-dic: volcado de los candidatos de los haces de K y de protones (solo salida), para la eficiencia del BDT con el haz de K.
  // Clase: 1 K, 2 p. MC: especie true. Datos: 6 y 7 GeV beam_species 1 / 2; 3 GeV especie ambigua (3) con el TOF en
  // [95, 97,5] (K, con pi que se cuelan) o [98,5, 101,5] ns (p). Misma preselección y variables que el haz de pi; sin la
  // corrección de la calorimetría en la macro (doCorr).
  const char* kOut = getenv("MEASB_KDUMP");
  std::vector<int> kdS, kdC, kdKn, kdSg; std::vector<Long64_t> kdE; std::vector<float> kdP, kdM, kdW, kdCnn, kdDst, kdArc; double nKB[2][3] = {{0}};
  std::vector<Long64_t> dBeamE, dCandE; std::vector<float> dCandP; std::vector<int> dCandC;
  // y todos los candidatos del haz de pi antes del BDT, de datos y MC, con el margen de su BDT sobre el corte (barrido del umbral)
  std::vector<int> dPreS, dPreC, dPreKn; std::vector<Long64_t> dPreE, dBeamDE; std::vector<float> dPreP, dPreM, dPreKd;
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    const char* tname = side == 0 && beamW ? "all_syst" : "ana";
    TFile f(side ? data : xs); TTree* t = (TTree*)f.Get(tname);
    if(!t){ printf("ERROR: sin árbol %s en %s\n", tname, f.GetName()); return 1; }
    Int_t ntoysEv = 0; static Float_t bwc[kMaxToys][3], bws[kMaxToys][3];
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    const bool hasReach = t->GetBranch("beam_reach");
    const bool useTrue = side == 0 || speciesTrue;
    Int_t run, sub, evt, sp, bsp, hs, q, nc, pop[N], lev[N], sig[N], asn5[N], kn[N], nm10[N], tp[N], tpp[N], tpr[N];
    Float_t end[4], cnn[3], reach[3] = {-999, -999, -999}, kmw[10] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N], cst[N][3], csp[N][3];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_species", &bsp);
    Float_t tof = -999; if(kOut && side == 1 && t->GetBranch("beam_tof"))I("beam_tof", &tof);
    if(useTrue)I("beam_truespecies", &sp);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach);
    if(side == 0 && t->GetBranch("kmodel_w")){ hasKmw = true; I("kmodel_w", kmw); }
    Int_t ishw[N]; I("cand_isshower", ishw);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); if(gCal){ I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); }
    if(gapCut > 0 || doCorr){ I("cand_start", cst); I("cand_stop", csp); }
    if(side == 0 && beamW){
      if(!t->GetBranch("beamw_corr")){ printf("ERROR: %s sin beamw_corr (¿pasada sin los pesos del haz?)\n", f.GetName()); return 1; }
      if(t->GetMaximum("NTOYS") > kMaxToys){ printf("ERROR: NTOYS > %d\n", kMaxToys); return 1; }
      I("NTOYS", &ntoysEv); I("beamw_corr", bwc); I("beamw_syst", bws);
      if(beamW == 2)Toys((int)t->GetMaximum("NTOYS"));
      Float_t pn; t->SetBranchStatus("beam_nominal_mom", 1); t->SetBranchAddress("beam_nominal_mom", &pn); t->GetEntry(0); pNom = pn;
    }
    if(side == 0){ I("cand_truesignalmuon", sig); I("cand_truepdg", tp); I("cand_trueparentpdg", tpp); I("cand_trueproc", tpr); }
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(side == 1 && !speciesTrue && bsp >= 0 && bsp < 4)nBI[bsp]++;
      const int g = useTrue ? sp : bsp;   // 0 e/mu/pi, 1 K, 2 p
      // peso del evento: corrección nominal (w) y por toy (wT[t], que sustituye a w: ver la cabecera)
      double w = 1; static double wT[kMaxToys];
      if(side == 0 && beamW){
        for(int k = 0; k < 3; k++)if(beamComp >> k & 1)w *= bwc[0][k];
        for(int it = 0; it < nToys; it++){ wT[it] = 1; for(int k = 0; k < 3; k++)if(beamComp >> k & 1)wT[it] *= bws[it][k]; }
      }
      if(kOut && !doCorr && hs && q == 1){
        const int kc = side == 0 ? (sp == 1 ? 1 : sp == 2 ? 2 : 0)
                     : (bsp == 1 ? 1 : bsp == 2 ? 2 : bsp == 3 ? (tof > 95 && tof < 97.5 ? 1 : tof > 98.5 && tof < 101.5 ? 2 : 0) : 0);
        if(kc){
          nKB[side][kc] += w;
          bool tw = e % 2 == 0;
          if(side == 0 && !kHalf.empty()){ const int h = kfold::Half(kHalf, run, sub, evt); if(h >= 0)tw = h == 0; }
          for(int j = 0; j < nc; j++){
            if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < x0 || pr[j] >= x1)continue;
            if(gapCut > 0){ auto gz = [](float z){ return std::min(std::fabs(z - 230.f), std::fabs(z - 462.f)); };
              if(std::min(gz(cst[j][2]), gz(csp[j][2])) <= gapCut)continue; }
            buf[0] = asn5[j] > 0 ? (gCal ? (qst[j] > 0 ? qst[j]*asc5[j]/asn5[j] : -1) : asc5[j]/asn5[j]) : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
            buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = gCal ? (qsp[j] > 0 ? qsp[j]*arc10[j] : -1) : arc10[j]; buf[9] = ipk[j];
            if(side == 1 && ccalUnits && gCal){ const double cu = 1.0156e-3/1.038e-3; if(buf[0] > 0)buf[0] *= cu; if(buf[8] > 0)buf[8] *= cu; }
            const double m = tw ? rd2.EvaluateMVA("BDT") - cut2 : rd.EvaluateMVA("BDT") - cut;
            kdS.push_back(side); kdC.push_back(kc); kdE.push_back(e); kdP.push_back(pr[j]); kdM.push_back(m); kdKn.push_back(kn[j]);
            kdSg.push_back(side == 0 ? sig[j] : -1); kdW.push_back(w); kdCnn.push_back(cnnm[j]); kdDst.push_back(dstop[j]); kdArc.push_back(arc10[j]);
          }
        }
      }
      if(g < 0 || g > 2 || !hs || q != 1)continue;
      if(g == 2){ nBeamP[side]++; continue; }
      if(piCut && g == 0){ const float z1 = reach[2] > -900 ? reach[2] : end[2]; if((cnn[1] > emCut ? 2 : z1 > zMu ? 1 : 0) != 0)continue; }
      nBeam[side][g] += w;
      if(candOut && g == 0)(side == 0 ? dBeamE : dBeamDE).push_back(e);
      if(side == 0)for(int it = 0; it < nToys; it++)nBeamT[it][g] += wT[it];
      bool twin = e % 2 == 0;
      if(side == 0 && !kHalf.empty()){ const int h = kfold::Half(kHalf, run, sub, evt); if(h >= 0)twin = h == 0; else nNoKey++; }
      for(int j = 0; j < nc; j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < x0 || pr[j] >= x1)continue;
        // 8-dic: los dos extremos a > gapCut cm de los huecos de las APA en z (230 y 462): las trazas partidas en los huecos
        // inclinan el espectro (más en datos que en MC; dataMC_tilt.C)
        if(gapCut > 0){ auto gz = [](float z){ return std::min(std::fabs(z - 230.f), std::fabs(z - 462.f)); };
          if(std::min(gz(cst[j][2]), gz(csp[j][2])) <= gapCut)continue; }
        buf[0] = asn5[j] > 0 ? (gCal ? (qst[j] > 0 ? qst[j]*asc5[j]/asn5[j] : -1) : asc5[j]/asn5[j]) : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = gCal ? (qsp[j] > 0 ? qsp[j]*arc10[j] : -1) : arc10[j]; buf[9] = ipk[j];
        if(side == 1 && ccalUnits && gCal){ const double cu = 1.0156e-3/1.038e-3; if(buf[0] > 0)buf[0] *= cu; if(buf[8] > 0)buf[8] *= cu; }
        if(side == 0 && doCorr){
          const double th = std::atan2(std::abs(csp[j][0] - cst[j][0]), std::abs(csp[j][2] - cst[j][2]))*180/M_PI;
          int ib = 4; for(int i = 0; i < 5; i++)if(th >= kAB[i] && th < kAB[i+1]){ ib = i; break; }
          const double f1 = 1 + rnd.Gaus(0, trkW[ib]), f2 = 1 + rnd.Gaus(0, trkW[ib]);
          auto CQ = [&](double v, int n, double f){ if(v <= 0)return v; const double q = fMCinv(v); if(q <= 0)return v;
            double q2 = RQ(ib, q)*q*f; q2 += rnd.Gaus(0, aQ[ib]*std::min(q2, 16.)/std::sqrt(double(n))); return fData(q2); };
          buf[1] = CQ(buf[1], 5, f2); const double ds0 = buf[7]; buf[7] = CQ(buf[7], 7, f1); buf[9] = CQ(buf[9], 5, f1);
          if(buf[0] > 0){ buf[0] *= RQ(ib, fMCinv(2.5))*f1; if(asn5[j] > 0)buf[0] *= 1 + rnd.Gaus(0, aQ[ib]/std::sqrt(double(asn5[j]))); }
          if(buf[8] > 0)buf[8] *= RQ(ib, fMCinv(ds0 > 0 ? ds0 : 2.5))*f1;
        }
        hPre[side][g]->Fill(pr[j], w);
        if(side == 0 && g == 0)hCat[0][Cat(sig[j], tp[j])]->Fill(pr[j], w);
        if(g == 0)hShw[0][side][ishw[j] ? 1 : 0]->Fill(pr[j], w);
        // margen sobre el corte (15-dic, para el volcado; mismo corte que antes: score <= cut <=> score - cut <= 0)
        const double margin = twin ? rd2.EvaluateMVA("BDT") - cut2 : rd.EvaluateMVA("BDT") - cut;
        if(candOut && g == 0){ dPreS.push_back(side); dPreE.push_back(e); dPreP.push_back(pr[j]); dPreM.push_back(margin); dPreKn.push_back(kn[j]); dPreKd.push_back(kd[j]);
          dPreC.push_back(side == 0 ? (sig[j] == 1 ? 0 : (tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2) ? 1 : 2) : -1); }
        if(margin <= 0)continue;
        hAll[side][g]->Fill(pr[j], w);
        if(side == 0 && g == 0)hCat[1][Cat(sig[j], tp[j])]->Fill(pr[j], w);
        if(g == 0)hShw[1][side][ishw[j] ? 1 : 0]->Fill(pr[j], w);
        if(side == 0){
          const bool isK = sig[j] == 1, isP = !isK && tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2;
          if(candOut && g == 0){ dCandE.push_back(e); dCandP.push_back(pr[j]); dCandC.push_back(isK ? 0 : isP ? 1 : 2); }
          if(isK){ hK[g]->Fill(pr[j], w); if(hasKmw)for(int m = 0; m < kNM; m++)nKw[g][m] += kmw[m]*w; }
          else if(isP)hP[g]->Fill(pr[j], w);
          for(int it = 0; it < nToys; it++){ hAllT[it][g]->Fill(pr[j], wT[it]); if(isK)hKT[it][g]->Fill(pr[j], wT[it]); else if(isP)hPT[it][g]->Fill(pr[j], wT[it]); }
        }
      }
    }
  }
  if(kOut && kOut[0]){
    if(doCorr)printf("AVISO: MEASB_KDUMP sin efecto con la corrección de la calorimetría en la macro\n");
    TFile fo(kOut, "RECREATE");
    int s_, c_, kn_, sg_; Long64_t e_; float p_, m_, w_, cn_, ds_, ar_;
    TTree tk("kpre", "candidatos de los haces de K (c 1) y p (c 2) antes del BDT; side 0 MC, 1 datos; m = margen del BDT");
    tk.Branch("side", &s_); tk.Branch("c", &c_); tk.Branch("e", &e_); tk.Branch("p", &p_); tk.Branch("m", &m_); tk.Branch("k_n", &kn_);
    tk.Branch("sig", &sg_); tk.Branch("w", &w_); tk.Branch("cnn_michel", &cn_); tk.Branch("dedx_stop", &ds_); tk.Branch("ar_charge10", &ar_);
    for(size_t i = 0; i < kdE.size(); i++){ s_ = kdS[i]; c_ = kdC[i]; e_ = kdE[i]; p_ = kdP[i]; m_ = kdM[i]; kn_ = kdKn[i]; sg_ = kdSg[i]; w_ = kdW[i];
      cn_ = kdCnn[i]; ds_ = kdDst[i]; ar_ = kdArc[i]; tk.Fill(); }
    TH1D nb("nbeam_kp", "haces de K y p (bin 1 MC K, 2 MC p, 3 datos K, 4 datos p)", 4, 0, 4);
    nb.SetBinContent(1, nKB[0][1]); nb.SetBinContent(2, nKB[0][2]); nb.SetBinContent(3, nKB[1][1]); nb.SetBinContent(4, nKB[1][2]);
    tk.Write(); nb.Write(); fo.Close();
  }
  if(candOut && candOut[0]){
    TFile fo(candOut, "RECREATE"); Long64_t be, ce; float cp; int cc;
    TTree tb("beam", "sucesos del haz de pi (clase pi) del MC"); tb.Branch("e", &be);
    for(auto x : dBeamE){ be = x; tb.Fill(); }
    TTree tc("cand", "candidatos del MC tras el BDT, haz de pi"); tc.Branch("e", &ce); tc.Branch("p", &cp); tc.Branch("c", &cc);
    for(size_t i = 0; i < dCandE.size(); i++){ ce = dCandE[i]; cp = dCandP[i]; cc = dCandC[i]; tc.Fill(); }
    TH1D hd(*hAll[1][0]); hd.SetName("data_bdt"); TH1D nbd("nbeam_data", "", 1, 0, 1); nbd.SetBinContent(1, nBeam[1][0]);
    TTree tbd("beamd", "sucesos del haz de pi (clase pi) de los datos"); tbd.Branch("e", &be);
    for(auto x : dBeamDE){ be = x; tbd.Fill(); }
    int ps, pc; float pm; TTree tp2("pre", "candidatos del haz de pi antes del BDT (side 0 MC, 1 datos; m = margen del BDT sobre su corte)");
    tp2.Branch("side", &ps); tp2.Branch("e", &ce); tp2.Branch("p", &cp); tp2.Branch("c", &pc); tp2.Branch("m", &pm);
    int pkn; float pkd; tp2.Branch("k_n", &pkn); tp2.Branch("k_dedx", &pkd);
    for(size_t i = 0; i < dPreE.size(); i++){ ps = dPreS[i]; ce = dPreE[i]; cp = dPreP[i]; pc = dPreC[i]; pm = dPreM[i]; pkn = dPreKn[i]; pkd = dPreKd[i]; tp2.Fill(); }
    fo.cd(); tb.Write(); tc.Write(); hd.Write(); nbd.Write(); tbd.Write(); tp2.Write(); fo.Close();
  }
  printf("Medida B en datos (Y_reco = N_K/N_haz, mismo procedimiento): MC %s, datos %s%s\n", xs, data, blind ? "  [A CIEGAS]" : "");
  if(gapCut > 0)printf("corte: extremos del candidato a > %.0f cm de los huecos en z (230, 462)\n", gapCut);
  printf("BDT %s > %.2f / gemelo %s > %.2f; fondo: %s; escala del momento %s; %s\n", weights, cut, weights2, cut2, kBkgName[gBkgMode],
         gFreeScale ? "libre" : "fija", piCut ? "haz e/mu/pi en la clase pi reconstruida" : "grupo e/mu/pi entero");
  if(!kHalf.empty())printf("MC: eventos sin clave en %s (paridad): %ld\n", kfoldRef, nNoKey);
  if(beamW)printf("Pesos del haz de highland (beamComp %d: %s%s%s): corrección nominal (beamw_corr)%s\n", beamComp, beamComp & 1 ? "identificación " : "",
                  beamComp & 2 ? "composición " : "", beamComp & 4 ? "momento" : "", nToys ? Form(" y %d toys (beamw_syst, sustituye a la corrección)", nToys) : "");
  printf("Especie del haz en los datos: %s", speciesTrue ? "TRUE (prueba con pseudo-datos)\n" : "instrumentación (beam_species)");
  if(!speciesTrue)printf(": e/mu/pi %.0f, K %.0f, p %.0f, otra %.0f (todas las entradas)\n", nBI[0], nBI[1], nBI[2], nBI[3]);
  printf("Protones con calidad (no se miden): MC %.0f, datos %.0f\n", nBeamP[0], nBeamP[1]);
  const char* sn[2] = {piCut ? "pi (clase reconstruida)" : "e/mu/pi", "K"};
  for(int s = 0; s < 2; s++){
    printf("\n== haz %s: partículas con calidad MC %.0f / datos %.0f\n", sn[s], nBeam[0][s], nBeam[1][s]);
    const double nKmc = hK[s]->Integral();
    if(nKmc <= 0 || nBeam[1][s] <= 0){ printf("   sin estadística\n"); continue; }
    TH1D tK(*hK[s]), tP(*hP[s]); tK.Scale(1./nKmc); if(tP.Integral() > 0)tP.Scale(1./tP.Integral());
    TH1D bMC(*hAll[0][s]); bMC.Add(hK[s], -1); bMC.Add(hP[s], -1); MakeTemplates(bMC);
    double nK, eK; const bool ok = Fit(*hAll[1][s], tK, tP, nK, eK);
    printf("   ajuste: chi2/ndf = %.1f/%d%s", gLastChi2, gLastNdf, ok ? "" : " (no convergió)");
    if(gFreeScale)printf("; escala del momento de rango s = %.4f +- %.4f", gLastScale, gLastScaleErr);
    if(gSigMode && gFreeWidth)printf("; anchura de la señal w = %.4f +- %.4f (sigma %.2f MeV/c)", gLastWidth, gLastWidthErr, gSig[1]*gLastWidth);
    printf("\n");
    // 16-dic, solo salida: MEASB_FITOUT=<fichero.root> guarda el espectro de datos y las componentes del ajuste nominal (mu de K,
    // pi de K->pi pi0, resto del fondo), por especie (sufijo _s0 pi, _s1 K), para dibujar el ajuste (measB_techplots_1216.C)
    if(getenv("MEASB_FITOUT") && getenv("MEASB_FITOUT")[0]){
      double par[5]; double n0, e0; Fit(*hAll[1][s], tK, tP, n0, e0, par); const double sc = gLastScale;
      TH1D cK(*hAll[1][s]), cP(*hAll[1][s]), cB(*hAll[1][s]); for(TH1D* x : {&cK, &cP, &cB}){ x->Reset(); x->SetDirectory(nullptr); }
      for(int b = 1; b <= nb; b++){ const double x = cK.GetBinCenter(b), u = (x - x0)/100;
        const double vK = gSigMode ? SigBin(x, sc, gLastWidth) : sc == 1 ? tK.GetBinContent(b) : std::max(0., tK.Interpolate(x/sc))/sc;
        const double vP = sc == 1 ? tP.GetBinContent(b) : std::max(0., tP.Interpolate(x/sc))/sc;
        const TH1D* tb = (gBkgMode == 3 || gBkgMode == 4) ? gTBs : gTB;
        const double bk = gBkgMode == 0 ? std::exp(par[2] + par[3]*u + par[4]*u*u) : par[2]*tb->GetBinContent(b)*((gBkgMode == 2 || gBkgMode == 4) ? 1 + par[3]*u : 1);
        cK.SetBinContent(b, par[0]*vK); cP.SetBinContent(b, par[1]*vP); cB.SetBinContent(b, bk); }
      TFile fo(getenv("MEASB_FITOUT"), s == 0 ? "RECREATE" : "UPDATE");
      TH1D d(*hAll[1][s]); d.Write(Form("data_s%d", s)); cK.Write(Form("fitK_s%d", s)); cP.Write(Form("fitKpi2_s%d", s)); cB.Write(Form("fitBkg_s%d", s));
      TH1D info("info", "", 6, 0, 6); info.SetBinContent(1, n0); info.SetBinContent(2, e0); info.SetBinContent(3, gLastChi2); info.SetBinContent(4, gLastNdf);
      info.SetBinContent(5, sc); info.SetBinContent(6, nBeam[1][s]); info.Write(Form("info_s%d", s));
      printf("   componentes del ajuste en %s (especie %d)\n", getenv("MEASB_FITOUT"), s);
    }
    // estadística de las plantillas (como en measB_mock)
    double eTpl = 0;
    { TRandom3 rnd(12345); std::vector<double> v;
      for(int it = 0; it < 300; it++){
        TH1D bb(bMC), kk(*hK[s]), pp(*hP[s]);
        for(TH1D* x : {&bb, &kk, &pp})for(int b = 1; b <= nb; b++)x->SetBinContent(b, rnd.Poisson(std::max(0., x->GetBinContent(b))));
        if(kk.Integral() <= 0)continue; kk.Scale(1./kk.Integral()); if(pp.Integral() > 0)pp.Scale(1./pp.Integral());
        MakeTemplates(bb); double n1, e1; if(Fit(*hAll[1][s], kk, pp, n1, e1))v.push_back(n1); }
      double m = 0, qq = 0; for(double x : v)m += x; m /= std::max<size_t>(1, v.size()); for(double x : v)qq += (x - m)*(x - m);
      eTpl = std::sqrt(qq/std::max<size_t>(1, v.size() - 1)); MakeTemplates(bMC); }
    eK = std::hypot(eK, eTpl);
    // bandas laterales: datos frente al MC escalado al número de partículas del haz
    const double sc = nBeam[1][s]/nBeam[0][s];
    auto integ = [](TH1D* h, double a, double b){ return h->Integral(h->FindBin(a + 0.1), h->FindBin(b - 0.1)); };
    for(auto r : {std::make_pair(150., 190.), std::make_pair(260., 400.)}){
      const double d = integ(hAll[1][s], r.first, r.second), m = sc*integ(hAll[0][s], r.first, r.second);
      printf("   banda lateral %3.0f-%3.0f MeV/c: datos %6.0f, MC escalado %8.1f, datos/MC %.3f +- %.3f\n", r.first, r.second, d, m, d/m, std::sqrt(d)/m); }
    // 8-dic: forma antes del BDT, datos/MC por partícula del haz por intervalo, sin la ventana de señal (200-250 MeV/c)
    printf("   antes del BDT, datos/MC por intervalo (sin 200-250):");
    for(int b = 1; b <= nb; b++){
      const double lo = hPre[1][s]->GetBinLowEdge(b), hi = lo + hPre[1][s]->GetBinWidth(b);
      if(hi > 200 && lo < 250)continue;
      const double d = hPre[1][s]->GetBinContent(b), m = sc*hPre[0][s]->GetBinContent(b);
      if(m > 0)printf(" %.0f:%.3f", lo, d/m); }
    printf("\n");
    // 8-dic: datos/MC por partícula del haz en las bandas, antes y después del BDT (fuera de la ventana de señal)
    printf("   por partícula del haz (MC x %.4f)        antes del BDT                 después del BDT\n", sc);
    for(auto r : {std::make_pair(150., 170.), std::make_pair(170., 190.), std::make_pair(150., 190.), std::make_pair(260., 300.), std::make_pair(300., 400.), std::make_pair(260., 400.)}){
      const double d0 = integ(hPre[1][s], r.first, r.second), m0 = sc*integ(hPre[0][s], r.first, r.second);
      const double d1 = integ(hAll[1][s], r.first, r.second), m1 = sc*integ(hAll[0][s], r.first, r.second);
      printf("     %3.0f-%3.0f MeV/c: datos %7.0f MC %9.1f  %.3f +- %.3f   |  datos %5.0f MC %7.1f  %.3f +- %.3f   (eff. BDT datos %.4f MC %.4f)\n",
             r.first, r.second, d0, m0, d0/m0, std::sqrt(d0)/m0, d1, m1, d1/m1, std::sqrt(d1)/m1, d1/std::max(1., d0), m1/std::max(1e-9, m0)); }
    const double yMC = nKmc/nBeam[0][s], eMC = yMC/std::sqrt(nKmc);
    printf("   MC nominal: Y_reco = %.5f +- %.5f (%.0f mu de K seleccionados)\n", yMC, eMC, nKmc);
    if(hasKmw){ printf("   modelos (Y_reco del MC con el peso del evento, cambio frente al nominal):");
      for(int m = 0; m < kNM; m++)printf(" %s %.5f (%+.1f %%)", mn[m], nKw[s][m]/nBeam[0][s], 100*(nKw[s][m]/nKmc - 1)); printf("\n"); }
    if(blind){ printf("   datos: A CIEGAS (error estadístico esperado de N_K: %.1f %%)\n", 100*eK/std::max(1., nK)); continue; }
    const double yD = nK/nBeam[1][s], eyD = eK/nBeam[1][s];
    printf("   datos: N_K = %.1f +- %.1f; Y_reco = %.5f +- %.5f (%.1f %%); datos/MC nominal = %.3f +- %.3f\n", nK, eK, yD, eyD, 100*eyD/yD,
           yD/yMC, yD/yMC*std::hypot(eyD/yD, eMC/yMC));
    // sistemático de los pesos del haz por toys (beamW = 2): plantillas, ajuste de los datos y Y del MC con el peso de cada toy
    if(nToys > 0){
      FILE* fo = toyOut[0] ? fopen(toyOut, "a") : nullptr;
      std::vector<double> vr, vd, vm;
      for(int it = 0; it < nToys; it++){
        const double nKt = hKT[it][s]->Integral(); if(nKt <= 0 || nBeamT[it][s] <= 0)continue;
        TH1D tKt(*hKT[it][s]), tPt(*hPT[it][s]); tKt.Scale(1./nKt); if(tPt.Integral() > 0)tPt.Scale(1./tPt.Integral());
        TH1D bt(*hAllT[it][s]); bt.Add(hKT[it][s], -1); bt.Add(hPT[it][s], -1); MakeTemplates(bt);
        double n1, e1; if(!Fit(*hAll[1][s], tKt, tPt, n1, e1))continue;
        const double yDt = n1/nBeam[1][s], yMt = nKt/nBeamT[it][s];
        vr.push_back(yDt/yMt); vd.push_back(yDt); vm.push_back(yMt);
        if(fo)fprintf(fo, "%.1f %d %d %.6f %.7f %.7f\n", pNom, s, it, yDt/yMt, yDt, yMt);
      }
      MakeTemplates(bMC); if(fo)fclose(fo);
      auto MS = [](const std::vector<double>& v, double& m, double& r){ m = 0; for(double x : v)m += x; m /= std::max<size_t>(1, v.size());
        r = 0; for(double x : v)r += (x - m)*(x - m); r = std::sqrt(r/std::max<size_t>(1, v.size() - 1)); };
      double mr, rr, md, rd_, mm, rm; MS(vr, mr, rr); MS(vd, md, rd_); MS(vm, mm, rm);
      printf("   PESOS DEL HAZ, %zu toys: datos/MC media %.4f, dispersión %.4f (%.2f %%); Y datos (plantillas) %.2f %%; Y MC %.2f %%\n",
             vr.size(), mr, rr, 100*rr/mr, 100*rd_/md, 100*rm/mm);
    }
    // señal suave (15-dic): el MC con el MISMO ajuste; datos/MC = ajuste/ajuste (el sesgo del método se cancela)
    if(gSigMode){ double nKm, eKm; Fit(*hAll[0][s], tK, tP, nKm, eKm); const double yMf = nKm/nBeam[0][s], eMf = eKm/nBeam[0][s];
      printf("   MISMO AJUSTE EN EL MC: N_K %.1f +- %.1f (true %.0f: %+.1f %%; s %.4f, w %.4f); Y_reco MC %.5f +- %.5f; datos/MC (ajuste/ajuste) = %.3f +- %.3f\n",
             nKm, eKm, nKmc, 100*(nKm/nKmc - 1), gLastScale, gLastWidth, yMf, eMf, yD/yMf, yD/yMf*std::hypot(eyD/yD, eMf/yMf));
      if(hasKmw){ printf("   datos frente a cada modelo con el ajuste del MC (datos/modelo):");
        for(int m = 0; m < kNM; m++){ const double ym = yMf*nKw[s][m]/nKmc; printf(" %s %.3f", mn[m], yD/ym); } printf("\n"); } }
    if(hasKmw){ printf("   datos frente a cada modelo (datos/modelo):");
      for(int m = 0; m < kNM; m++){ const double ym = nKw[s][m]/nBeam[0][s]; printf(" %s %.3f", mn[m], yD/ym); } printf("\n"); }
  }
  if(outRoot[0]){   // espectros del haz pi; los datos sin la ventana 200-250 MeV/c si está a ciegas
    TFile fo(outRoot, "RECREATE");
    for(int r = 0; r < 2; r++){ TH1D a(*hPre[r][0]), b(*hAll[r][0]);
      if(r == 1 && blind)for(TH1D* h : {&a, &b})for(int k = 1; k <= nb; k++){ const double lo = h->GetBinLowEdge(k); if(lo + h->GetBinWidth(k) > 200 && lo < 250){ h->SetBinContent(k, 0); h->SetBinError(k, 0); } }
      a.Write(r ? "data_pre" : "mc_pre"); b.Write(r ? "data_bdt" : "mc_bdt"); }
    for(int a = 0; a < 2; a++)for(int c = 0; c < kNCat; c++)hCat[a][c]->Write(Form("mc_%s_cat%d", a ? "bdt" : "pre", c));
    for(int a = 0; a < 2; a++)for(int r = 0; r < 2; r++)for(int k = 0; k < 2; k++){ TH1D h(*hShw[a][r][k]);
      if(r == 1 && blind)for(int b = 1; b <= nb; b++){ const double lo = h.GetBinLowEdge(b); if(lo + h.GetBinWidth(b) > 200 && lo < 250){ h.SetBinContent(b, 0); h.SetBinError(b, 0); } }
      h.Write(Form("%s_%s_%s", r ? "data" : "mc", a ? "bdt" : "pre", k ? "shower" : "track")); }
    TH1D nb_(Form("nbeam"), "", 2, 0, 2); nb_.SetBinContent(1, nBeam[0][0]); nb_.SetBinContent(2, nBeam[1][0]); nb_.Write("nbeam");
    printf("espectros en %s\n", outRoot);
  }
  return 0;
}
