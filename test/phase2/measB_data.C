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
#include "measB_mock.C"

int measB_data(const char* xs, const char* data, const char* weights, double cut = 0.20, const char* weights2 = "",
               double cut2 = 0.21, const char* kfoldRef = "", int blind = 1, int speciesTrue = 0, int piCut = 1,
               int freeScale = 1, int bkgMode = 2, double emCut = 0.8, double zMu = 550, double gapCut = 0){
  using namespace mbm;
  gBkgMode = bkgMode; gFreeScale = freeScale;
  if(!weights2[0]){ printf("ERROR: hace falta el BDT gemelo (weights2)\n"); return 1; }
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  gCal = std::string(weights).find("_cal") != std::string::npos;   // BDT con carga calibrada (8-dic; ver measB_mock.C)
  const char* vs[10] = {gCal ? "as_mean5_cal" : "as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", gCal ? "ar_charge10_cal" : "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  const int kNM = 8;
  const char* mn[kNM] = {"BERT 10.6", "FTFP_BERT 10.6 (nominal)", "FTF 10.6", "INCL 10.6", "BERT 11.2", "FTFP_BERT 11.2", "FTF 11.2", "INCL 11.2"};
  // [lado 0 MC, 1 datos][especie 0 e/mu/pi, 1 K]
  TH1D *hAll[2][2], *hK[2], *hP[2], *hPre[2][2];   // hPre (8-dic): antes del corte del BDT
  for(int r = 0; r < 2; r++)for(int s = 0; s < 2; s++){ hAll[r][s] = new TH1D(Form("da%d%d", r, s), "", nb, x0, x1); hPre[r][s] = new TH1D(Form("dpre%d%d", r, s), "", nb, x0, x1); }
  for(int s = 0; s < 2; s++){ hK[s] = new TH1D(Form("dk%d", s), "", nb, x0, x1); hP[s] = new TH1D(Form("dp%d", s), "", nb, x0, x1); }
  double nBeam[2][2] = {{0}}, nKw[2][kNM] = {{0}}, nBeamP[2] = {0}, nBI[4] = {0};
  bool hasKmw = false; long nNoKey = 0;
  const int N = 1000;
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : xs); TTree* t = (TTree*)f.Get("ana");
    if(!t){ printf("ERROR: sin árbol ana en %s\n", f.GetName()); return 1; }
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    const bool hasReach = t->GetBranch("beam_reach");
    const bool useTrue = side == 0 || speciesTrue;
    Int_t run, sub, evt, sp, bsp, hs, q, nc, pop[N], lev[N], sig[N], asn5[N], kn[N], nm10[N], tp[N], tpp[N], tpr[N];
    Float_t end[4], cnn[3], reach[3] = {-999, -999, -999}, kmw[10] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N], cst[N][3], csp[N][3];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_species", &bsp);
    if(useTrue)I("beam_truespecies", &sp);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach);
    if(side == 0 && t->GetBranch("kmodel_w")){ hasKmw = true; I("kmodel_w", kmw); }
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); if(gCal){ I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); }
    if(gapCut > 0){ I("cand_start", cst); I("cand_stop", csp); }
    if(side == 0){ I("cand_truesignalmuon", sig); I("cand_truepdg", tp); I("cand_trueparentpdg", tpp); I("cand_trueproc", tpr); }
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(side == 1 && !speciesTrue && bsp >= 0 && bsp < 4)nBI[bsp]++;
      const int g = useTrue ? sp : bsp;   // 0 e/mu/pi, 1 K, 2 p
      if(g < 0 || g > 2 || !hs || q != 1)continue;
      if(g == 2){ nBeamP[side]++; continue; }
      if(piCut && g == 0){ const float z1 = reach[2] > -900 ? reach[2] : end[2]; if((cnn[1] > emCut ? 2 : z1 > zMu ? 1 : 0) != 0)continue; }
      nBeam[side][g]++;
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
        hPre[side][g]->Fill(pr[j]);
        if(twin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
        hAll[side][g]->Fill(pr[j]);
        if(side == 0){
          if(sig[j] == 1){ hK[g]->Fill(pr[j]); if(hasKmw)for(int m = 0; m < kNM; m++)nKw[g][m] += kmw[m]; }
          else if(tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2)hP[g]->Fill(pr[j]);
        }
      }
    }
  }
  printf("Medida B en datos (Y_reco = N_K/N_haz, mismo procedimiento): MC %s, datos %s%s\n", xs, data, blind ? "  [A CIEGAS]" : "");
  if(gapCut > 0)printf("corte: extremos del candidato a > %.0f cm de los huecos en z (230, 462)\n", gapCut);
  printf("BDT %s > %.2f / gemelo %s > %.2f; fondo: %s; escala del momento %s; %s\n", weights, cut, weights2, cut2, kBkgName[gBkgMode],
         gFreeScale ? "libre" : "fija", piCut ? "haz e/mu/pi en la clase pi reconstruida" : "grupo e/mu/pi entero");
  if(!kHalf.empty())printf("MC: eventos sin clave en %s (paridad): %ld\n", kfoldRef, nNoKey);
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
    printf("\n");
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
    if(hasKmw){ printf("   datos frente a cada modelo (datos/modelo):");
      for(int m = 0; m < kNM; m++){ const double ym = nKw[s][m]/nBeam[0][s]; printf(" %s %.3f", mn[m], yD/ym); } printf("\n"); }
  }
  return 0;
}
