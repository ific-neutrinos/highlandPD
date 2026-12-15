// Medida B simulada (27-nov-2026), con lo decidido hasta hoy: beam slice, calidad del haz con SCE (beam_quality_sce),
// selección BDT final (10 variables, > cut), ajuste del p de rango con la forma del mu de K + la forma del pi de
// K+ -> pi+ pi0 en reposo + exp(pol2), y resultado por pi+ con la fracción de pi del grupo e/mu/pi medida en el TPC
// (opción b: e por la CNN EM del primario, mu por la traza que llega lejos; matriz de confusión del MC). Sustituye a
// mockB.C (26-nov: opt_flat2, BDT anterior, sin calidad del haz, por partícula del grupo).
//
// Papeles, por la entrada del evento en el microtree (v1_00-v1_05): la mitad par entrenó el BDT y no se usa;
// entrada%4 == 1 = "MC" (formas, correcciones, matriz), entrada%4 == 3 = pseudo-datos (solo su espectro, su número de
// partículas del haz y sus clases pi/mu/e reconstruidas; su truth solo para comprobar). Pulls: 10 trozos de los
// pseudo-datos ((entrada/4) % 10). Con v1_06-v1_09 los pseudo-datos serán esos bloques enteros.
//
// R = N_K (ajuste) x r / N_haz, con r = (mu de B true en los eventos con calidad) / (mu de K del espectro seleccionado),
// del MC. N_haz: partículas del grupo con calidad (por partícula del grupo) o por la fracción de pi medida (por pi+).
// Verdad: mu de B true (árbol truth, KOrigin 0-3) en los eventos con calidad del grupo, sobre las partículas del grupo
// o sobre los pi+ true. Error: el del ajuste (el de la fracción de pi, aparte).
//
// Cantidad publicada (decisión del 27-nov): K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC (final true a
// z > 0) = R x c / BR, con c = [mu de B con la K parada en el volumen activo por pi+ que llega al TPC] / [mu de B por pi+
// con calidad], del MC (corrige el sesgo de la calidad del haz y la extrapolación), y BR(K+ -> mu+ nu) = 0,6356.
//
// freeScale (2-dic): último argumento = 1 deja libre la escala del momento de rango en el ajuste (formas del mu de K y del
// pi de K->pi pi0 en p/s); s la fija el pico de 236 MeV/c de los propios datos y su error entra en el de N_K.
//
// piCut (1-dic, decisión del usuario: B como comparación datos/MC con el mismo procedimiento): último argumento = 1 reduce
// el haz e/mu/pi a la clase pi reconstruida; NIVEL RECONSTRUIDO = N_K / partículas, y cambio de cada modelo ahí y en la verdad.
//
//   root -l -b -q 'test/phase2/measB_mock.C+("xs_v100to105d01b.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml")'
//
// pdFile (28-nov): pseudo-datos de otro fichero (v1_06-v1_09, todas sus entradas; trozos de los pulls: entrada % 10) y
// MC = todas las entradas impares de xs. Si el microtree tiene beam_reach (d01c), el mu se reconoce por su z (zMu 550).
//   root -l -b -q 'test/phase2/measB_mock.C+("xs_v100to105d01c.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 0.19, 0.8, 550, "", "", 6, "xs_v106to109d01c.root")'
//
// weights2/cut2 (28-nov, BDT en dos mitades cruzadas): BDT gemelo entrenado con la mitad impar (opt_bdt_final_h1, umbral
// 0,20: misma eficiencia de señal que el final a 0,19). Cada evento se evalúa con el BDT que no lo vio (entrada par: el
// gemelo; impar: el final) y el MC son todas las entradas de xs. Los pseudo-datos siguen la misma regla. Requiere pdFile.
//   root -l -b -q 'test/phase2/measB_mock.C+("xs_v100to105d01c.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 0.19, 0.8, 550, "", "", 6, "xs_v106to109d01c.root", "opt_bdt_final_h1/dataset/weights/bdt0_BDT.weights.xml", 0.20)'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TMatrixDSym.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include "TCanvas.h"
#include "THStack.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TRandom3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <tuple>
#include <vector>

namespace mbm {
  const double x0 = 150, x1 = 400; const int nb = 50;
  const int kNSub = 10;
  // Fondo del ajuste (28-nov): 0 exp(pol2) libre (nominal); con la forma del MC del resto (ni mu de K ni pi de Kpi2),
  // normalizada a 1 (gTB): 1 N x plantilla, 2 N x plantilla x (1 + a u); con la plantilla alisada (exp(pol3) ajustado al
  // resto del MC, gTBs): 3 N, 4 N (1 + a u). u = (p - 150)/100.
  int gCal = 0;   // BDT con carga calibrada (8-dic)
  int gBkgMode = 0; const TH1D* gTB = nullptr; TH1D* gTBs = nullptr; double gLastChi2 = 0; int gLastNdf = 0;
  // escala del momento de rango libre (2-dic): las formas del mu de K y del pi de K->pi pi0 se evalúan en p/s (interpolación
  // lineal de la plantilla, jacobiano 1/s); s la fijan los datos con el pico de 236 MeV/c (autocalibración)
  bool gFreeScale = false; double gLastScale = 1, gLastScaleErr = 0;
  // señal suave (15-dic): MEASB_SIGSHAPE=<fichero de fit_sigshape.C> cambia la forma del mu de K (plantilla del MC) por una
  // Crystal Ball doble con las colas fijas (ajustadas a la señal del MC de todos los periodos); la media va con la escala
  // libre (mu x s) y, con MEASB_FREEWIDTH=1, la anchura es libre (sigma x w). N_K = integral de la función en [x0, x1].
  int gSigMode = 0; double gSig[6] = {0}; bool gFreeWidth = false; double gLastWidth = 1, gLastWidthErr = 0;
  double DSCB(double x, double mu, double s, double aL, double nL, double aR, double nR){
    const double t = (x - mu)/s;
    if(t < -aL){ const double A = std::pow(nL/aL, nL)*std::exp(-0.5*aL*aL), B = nL/aL - aL; return A*std::pow(B - t, -nL); }
    if(t > aR){ const double A = std::pow(nR/aR, nR)*std::exp(-0.5*aR*aR), B = nR/aR - aR; return A*std::pow(B + t, -nR); }
    return std::exp(-0.5*t*t); }
  // fracción por intervalo de 5 MeV/c (como las plantillas): 5 x densidad normalizada en [x0, x1]
  double SigBin(double x, double sc, double w){
    static double lsc = -1, lw = -1, norm = 1;
    if(sc != lsc || w != lw){ norm = 0; const int n = 2000; const double dx = (x1 - x0)/n;
      for(int i = 0; i < n; i++)norm += DSCB(x0 + (i + 0.5)*dx, gSig[0]*sc, gSig[1]*w, gSig[2], gSig[3], gSig[4], gSig[5])*dx; lsc = sc; lw = w; }
    return 5*DSCB(x, gSig[0]*sc, gSig[1]*w, gSig[2], gSig[3], gSig[4], gSig[5])/norm; }
  void InitSigShape(){
    const char* fn = getenv("MEASB_SIGSHAPE"); if(!fn || !fn[0])return;
    FILE* f = fopen(fn, "r"); if(!f || fscanf(f, "%lf %lf %lf %lf %lf %lf", gSig, gSig + 1, gSig + 2, gSig + 3, gSig + 4, gSig + 5) != 6){ printf("ERROR: forma de la señal en %s\n", fn); exit(1); }
    fclose(f); gSigMode = 1; gFreeWidth = getenv("MEASB_FREEWIDTH") && atoi(getenv("MEASB_FREEWIDTH")) == 1;
    printf("SEÑAL SUAVE: Crystal Ball doble de %s (mu %.2f sigma %.2f aL %.3f nL %.3f aR %.3f nR %.3f), anchura %s\n", fn,
           gSig[0], gSig[1], gSig[2], gSig[3], gSig[4], gSig[5], gFreeWidth ? "libre" : "fija"); }
  // variantes del ajuste para el sistemático (15-dic): MEASB_FITLO = borde inferior del ajuste (150 por defecto; N_K sigue siendo
  // la señal en [x0, x1]); MEASB_SMOOTHDEG = grado del polinomio del alisado exp(pol n) del fondo (3 por defecto)
  double FitLo(){ static double v = getenv("MEASB_FITLO") ? atof(getenv("MEASB_FITLO")) : x0; return v; }
  int SmoothDeg(){ static int v = getenv("MEASB_SMOOTHDEG") ? atoi(getenv("MEASB_SMOOTHDEG")) : 3; return v; }
  const char* kBkgName[5] = {"exp(pol2) libre", "plantilla del MC x N", "plantilla del MC x N (1 + a u)", "plantilla alisada x N", "plantilla alisada x N (1 + a u)"};
  void MakeTemplates(const TH1D& bMC){   // bMC: resto del MC (sin normalizar)
    static TH1D tb, tbs; tb = bMC; tb.SetDirectory(nullptr); if(tb.Integral() > 0)tb.Scale(1./tb.Integral()); gTB = &tb;
    TString fs = "exp([0]"; for(int d = 1; d <= SmoothDeg(); d++)fs += Form(" + [%d]*pow((x-150)/100,%d)", d, d); fs += ")";
    TF1 g("gsm", fs, x0, x1); g.SetParameter(0, std::log(tb.GetBinContent(1) + 1e-6)); g.SetParameter(1, -1);
    for(int d = 2; d <= SmoothDeg(); d++)g.SetParameter(d, 0);
    TH1D c(tb); c.Fit(&g, "QNR0");
    tbs = tb; tbs.SetDirectory(nullptr); for(int b = 1; b <= nb; b++)tbs.SetBinContent(b, g.Eval(tbs.GetBinCenter(b)));
    tbs.Scale(1./tbs.Integral()); gTBs = &tbs;
  }
  // ajuste: N_K y su error; tK, tP formas normalizadas (MC)
  bool Fit(const TH1D& hD, const TH1D& tK, const TH1D& tP, double& nK, double& eK, double* par = nullptr){
    std::function<double(double*, double*)> fn = [&tK, &tP](double* x, double* p) -> double {
      const int b = std::min(nb, std::max(1, int((x[0] - x0)/5) + 1)); const double u = (x[0] - x0)/100;
      const double sc = p[5];
      const double vK = gSigMode ? SigBin(x[0], sc, p[6]) : sc == 1 ? tK.GetBinContent(b) : std::max(0., const_cast<TH1D&>(tK).Interpolate(x[0]/sc))/sc;
      const double vP = sc == 1 ? tP.GetBinContent(b) : std::max(0., const_cast<TH1D&>(tP).Interpolate(x[0]/sc))/sc;
      double bk;
      switch(gBkgMode){
        case 1: bk = p[2]*gTB->GetBinContent(b); break;
        case 2: bk = p[2]*gTB->GetBinContent(b)*(1 + p[3]*u); break;
        case 3: bk = p[2]*gTBs->GetBinContent(b); break;
        case 4: bk = p[2]*gTBs->GetBinContent(b)*(1 + p[3]*u); break;
        default: bk = std::exp(p[2] + p[3]*u + p[4]*u*u);
      }
      return p[0]*vK + p[1]*vP + bk; };
    TF1 f("fmock", fn, FitLo(), x1, 7);
    const double tot = std::max(1., hD.Integral());
    if(gBkgMode == 0)f.SetParameters(0.2*tot, 0.02*tot, std::log(hD.GetBinContent(1) + 1), -1, 0);
    else{ f.SetParameters(0.2*tot, 0.02*tot, 0.78*tot, 0, 0); f.SetParLimits(2, 0, 3*tot); f.FixParameter(4, 0);
          if(gBkgMode == 1 || gBkgMode == 3)f.FixParameter(3, 0); else f.SetParLimits(3, -0.9, 2); }
    f.SetParLimits(0, 0, 2*tot); f.SetParLimits(1, 0, 2*tot);
    if(gFreeScale){ f.SetParameter(5, 1); f.SetParLimits(5, 0.95, 1.05); } else f.FixParameter(5, 1);
    if(gSigMode && gFreeWidth){ f.SetParameter(6, 1); f.SetParLimits(6, 0.6, 1.6); } else f.FixParameter(6, 1);
    TH1D h(hD); const int st = h.Fit(&f, "LQNR0");
    gLastScale = f.GetParameter(5); gLastScaleErr = gFreeScale ? f.GetParError(5) : 0;
    gLastWidth = f.GetParameter(6); gLastWidthErr = (gSigMode && gFreeWidth) ? f.GetParError(6) : 0;
    nK = f.GetParameter(0); eK = f.GetParError(0);
    if(par)for(int i = 0; i < 5; i++)par[i] = f.GetParameter(i);
    // chi2 de Pearson con la predicción (bins con predicción > 0) y grados de libertad
    double c2 = 0; int nd = 0; for(int b = 1; b <= nb; b++){ if(h.GetBinCenter(b) < FitLo())continue; const double m = f.Eval(h.GetBinCenter(b)); if(m <= 0)continue; c2 += std::pow(h.GetBinContent(b) - m, 2)/m; nd++; }
    gLastChi2 = c2; gLastNdf = nd - f.GetNumberFreeParameters();
    return st == 0;
  }
  // Comprobación sin plantilla de fondo (2-dic-2026): el fondo es una exp(pol3) ajustada SOLO en las bandas laterales
  // [x0, kSbW0) y [kSbW1, x1); N_K = (cuentas en la ventana - fondo extrapolado - K->pipi en la ventana) / fracción de mu de K
  // en la ventana. La cola de los mu de K y el pico de K->pipi en las bandas se descuentan con sus formas (tK, tP del MC,
  // normalizadas) y se itera. Del MC solo se usan las formas de los dos picos, no la del fondo.
  const double kSbW0 = 200, kSbW1 = 250;
  bool SidebandCount(const TH1D& hD, const TH1D& tK, const TH1D& tP, double nK0, double nP0, double& nK, double& eK, double& chi2, int& ndf){
    auto inWin = [](double x){ return x >= kSbW0 && x < kSbW1; };
    double fK = 0, fP = 0; for(int b = 1; b <= nb; b++)if(inWin(tK.GetBinCenter(b))){ fK += tK.GetBinContent(b); fP += tP.GetBinContent(b); }
    nK = nK0; const double nP = nP0; eK = 0;
    TF1 g("gsb", "exp([0] + [1]*(x-150)/100 + [2]*pow((x-150)/100,2) + [3]*pow((x-150)/100,3))", x0, x1);
    for(int it = 0; it < 6; it++){
      TH1D sb(hD); sb.Reset();   // bandas laterales menos la cola de los picos
      for(int b = 1; b <= nb; b++){ const double x = hD.GetBinCenter(b); if(inWin(x))continue;
        const double v = hD.GetBinContent(b) - nK*tK.GetBinContent(b) - nP*tP.GetBinContent(b);
        sb.SetBinContent(b, std::max(0., v)); sb.SetBinError(b, std::sqrt(std::max(1., hD.GetBinContent(b)))); }
      g.SetParameters(std::log(std::max(1., sb.GetBinContent(1))), -1, 0, 0);
      TFitResultPtr fr = sb.Fit(&g, "QNR0S");
      double nWin = 0, bWin = 0; for(int b = 1; b <= nb; b++){ const double x = hD.GetBinCenter(b); if(!inWin(x))continue; nWin += hD.GetBinContent(b); bWin += g.Eval(x); }
      const double nNew = (nWin - bWin - nP*fP)/fK;
      // error: Poisson de la ventana y extrapolación del fondo con la matriz de covarianza del ajuste (gradiente numérico de
      // la integral en la ventana respecto a los cuatro parámetros: los del polinomio están muy correlacionados)
      double eB2 = 0;
      if(fr.Get() && fr->Status() == 0){
        double grad[4];
        for(int k = 0; k < 4; k++){ TF1 h(g); const double d = 1e-4*std::max(1., std::fabs(g.GetParameter(k))); h.SetParameter(k, g.GetParameter(k) + d); double bb = 0;
          for(int b = 1; b <= nb; b++){ const double x = hD.GetBinCenter(b); if(inWin(x))bb += h.Eval(x); } grad[k] = (bb - bWin)/d; }
        const TMatrixDSym cov = fr->GetCovarianceMatrix();
        for(int k = 0; k < 4; k++)for(int l = 0; l < 4; l++)eB2 += grad[k]*cov(k, l)*grad[l]; }
      eK = std::sqrt(nWin + eB2)/fK;
      chi2 = 0; ndf = -4; for(int b = 1; b <= nb; b++){ const double x = hD.GetBinCenter(b); if(inWin(x))continue; const double m = g.Eval(x) + nNew*tK.GetBinContent(b) + nP*tP.GetBinContent(b);
        if(m > 0){ chi2 += std::pow(hD.GetBinContent(b) - m, 2)/m; ndf++; } }
      const bool conv = std::fabs(nNew - nK) < 0.01; nK = nNew; if(conv)break;
    }
    return std::isfinite(nK);
  }

}

int measB_mock(const char* xs, const char* weights, double cut = 0.19, double emCut = 0.8, double zMu = 480, const char* fig = "", const char* resFile = "", double pBeam = 6, const char* pdFile = "", const char* weights2 = "", double cut2 = 0.20, int bkgMode = 0, const char* kfoldRef = "", int piCut = 0, int freeScale = 0){
  mbm::gBkgMode = bkgMode; mbm::gFreeScale = freeScale; mbm::InitSigShape();
  // prueba (2-dic): MEASB_PDSHIFT = factor aplicado al momento de rango de los pseudo-datos (comprueba que la escala libre lo recupera)
  const double kPDShift = getenv("MEASB_PDSHIFT") ? atof(getenv("MEASB_PDSHIFT")) : 1.;
  if(kPDShift != 1)printf("PRUEBA: momento de rango de los pseudo-datos x %.4f\n", kPDShift);
  int kCatPdg = 0; double kCatW = 1, nCatIn = 0, nCatOut = 0;
  if(getenv("MEASB_PDCATW")){ sscanf(getenv("MEASB_PDCATW"), "%d:%lf", &kCatPdg, &kCatW); kCatPdg = std::abs(kCatPdg);
    printf("PRUEBA: candidatos de fondo con |pdg| true %d en los pseudo-datos x %.3f\n", kCatPdg, kCatW); }
  // resFile (27-nov): añade una línea por especie con el momento del haz, la medida y su error, la verdad de los
  // pseudo-datos y la del MC (para la figura del resultado, measB_result.C)
  FILE* res = resFile[0] ? fopen(resFile, "a") : nullptr;
  gStyle->SetOptStat(0);
  TCanvas* cfig = new TCanvas("cfig", "", 1300, 1000); cfig->Divide(2, 2);
  using namespace mbm;
  TFile fx(xs); TTree* t = (TTree*)fx.Get("ana"); TTree* tru = (TTree*)fx.Get("truth");
  const bool ext = pdFile[0]; TFile* fpd = ext ? new TFile(pdFile) : nullptr;
  TTree* tpd = ext ? (TTree*)fpd->Get("ana") : nullptr; TTree* trupd = ext ? (TTree*)fpd->Get("truth") : nullptr;
  // ---- truth: mu de B por evento
  using Key = std::tuple<int, int, int>;
  std::map<Key, int> nBtrue, nBact;   // mu de B; y con la K parada (inicio del mu) en el volumen activo
  // pesos de modelos (30-nov, d01d): mu de B en el volumen activo pesados con truemu_kmodel_w[m] (peso de producción de su
  // K madre), solo en el MC (fichero xs); predicción de cada modelo = suma pesada / partículas que llegan al TPC / BR
  const int kNM = 8;
  const bool hasW = tru->GetBranch("truemu_kmodel_w");
  std::map<Key, std::vector<double>> wBact;
  for(TTree* tru : {tru, trupd}){ if(!tru)continue; Int_t run, sub, evt, kor; Float_t st[3], kw[10];
    const bool useW = hasW && tru != trupd;
    const double act[6] = {-360., 360., 0., 607.5, 0., 695.};
    tru->SetBranchStatus("*", 0); for(const char* b : {"run", "subrun", "evt", "truemu_korigin", "truemu_start"})tru->SetBranchStatus(b, 1);
    tru->SetBranchAddress("run", &run); tru->SetBranchAddress("subrun", &sub); tru->SetBranchAddress("evt", &evt); tru->SetBranchAddress("truemu_korigin", &kor);
    tru->SetBranchAddress("truemu_start", st);
    if(useW){ tru->SetBranchStatus("truemu_kmodel_w", 1); tru->SetBranchAddress("truemu_kmodel_w", kw); }
    for(Long64_t e = 0; e < tru->GetEntries(); e++){ tru->GetEntry(e); if(kor < 0 || kor > 3)continue; nBtrue[Key{run, sub, evt}]++;
      if(st[0] > act[0] && st[0] < act[1] && st[1] > act[2] && st[1] < act[3] && st[2] > act[4] && st[2] < act[5]){
        nBact[Key{run, sub, evt}]++;
        if(useW){ auto& w = wBact[Key{run, sub, evt}]; if(w.empty())w.assign(kNM, 0.); for(int m = 0; m < kNM; m++)w[m] += kw[m]; } } }
    tru->ResetBranchAddresses(); }
  const double kBR = 0.6356;
  // ---- microtree
  const int N = 1000, ND = 200;
  for(TTree* x : {t, tpd})if(x && (x->GetMaximum("ncand") > N || x->GetMaximum("seltrk_ndau") > ND)){ printf("ERROR: tamaño de los arrays\n"); return 1; }
  Int_t run, sub, evt, sp, hs, q, tpdg, nd, nc, pop[N], lev[N], sig[N], ko[N], asn5[N], kn[N], nm10[N], tp[N], tpp[N], tpr[N];
  Float_t end[4], edir[3], cnn[3], dpos[ND][4], dend[ND][4], ddir[ND][3], tend[4], reach[3] = {-999, -999, -999};
  Float_t kmw[10] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1}; bool hasKmw = false;
  Float_t pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N], qst[N], qsp[N];
  bool hasReach = t->GetBranch("beam_reach") && (!tpd || tpd->GetBranch("beam_reach"));
  auto bind = [&](TTree* t){
  t->SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
  if(hasReach)I("beam_reach", reach);
  hasKmw = t->GetBranch("kmodel_w"); if(hasKmw)I("kmodel_w", kmw);
  I("run", &run); I("subrun", &sub); I("evt", &evt); I("beam_truespecies", &sp); I("hasslice", &hs); I("beam_quality_sce", &q); I("beam_truepdg", &tpdg); I("beam_trueendpos", tend);
  I("seltrk_ndau", &nd); I("seltrk_endpos", end); I("seltrk_enddir", edir); I("seltrk_CNNscore", cnn);
  I("seltrk_dau_pos", dpos); I("seltrk_dau_endpos", dend); I("seltrk_dau_dir", ddir);
  I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_truekorigin", ko); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
  I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
  I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
  I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); if(gCal){ I("cand_qcal_start", qst); I("cand_qcal_stop", qsp); } I("cand_truepdg", tp); I("cand_trueparentpdg", tpp); I("cand_trueproc", tpr);
  };
  TMVA::Reader rd("!Color:Silent"); float buf[10];
  // BDT con carga calibrada (8-dic, opt_bdt_h_cal): se reconoce por "_cal" en el fichero de pesos; as_mean5 y ar_charge10
  // se multiplican por cand_qcal_start / cand_qcal_stop (fórmulas de opt_flat.C; -1 sin factor)
  gCal = std::string(weights).find("_cal") != std::string::npos;
  const char* vs[10] = {gCal ? "as_mean5_cal" : "as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", gCal ? "ar_charge10_cal" : "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++)rd.AddVariable(vs[i], &buf[i]);
  rd.BookMVA("BDT", weights);
  const bool kfold = weights2[0];
  // kfoldRef (30-nov): mitad de entrenamiento por clave de evento (kfold_keys.h), para pasadas con otro orden o ficheros
  // que faltan (d01d, d01e): p. ej. "xs_v100to105d01c.root"
  const bool useKeys = kfold && kfoldRef[0];
  const std::map<kfold::Key, int> kHalf = useKeys ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  long nNoKey = 0;
  if(kfold && !pdFile[0]){ printf("ERROR: el BDT en dos mitades necesita pdFile\n"); return 1; }
  TMVA::Reader rd2("!Color:Silent");
  if(kfold){ for(int i = 0; i < 10; i++)rd2.AddVariable(vs[i], &buf[i]); rd2.BookMVA("BDT", weights2); }
  // histogramas: [papel 0 MC, 1 PD][especie 0 e/mu/pi, 1 K]; PD también por trozo
  TH1D *hAll[2][2], *hK[2][2], *hP[2][2], *hSub[kNSub][2];
  for(int r = 0; r < 2; r++)for(int s = 0; s < 2; s++){
    hAll[r][s] = new TH1D(Form("a%d%d", r, s), "", nb, x0, x1); hK[r][s] = new TH1D(Form("k%d%d", r, s), "", nb, x0, x1); hP[r][s] = new TH1D(Form("p%d%d", r, s), "", nb, x0, x1); }
  for(int k = 0; k < kNSub; k++)for(int s = 0; s < 2; s++)hSub[k][s] = new TH1D(Form("s%d%d", k, s), "", nb, x0, x1);
  // recuentos: partículas del haz, pi+ true, mu de B true; por papel, especie y trozo (trozo solo PD)
  double nBeam[2][2] = {{0}}, nPiTrue[2] = {0}, nB[2][2] = {{0}}, nBeamSub[kNSub][2] = {{0}}, nPiSub[kNSub] = {0}, nBSub[kNSub][2] = {{0}};
  // cantidad publicada (truth): partícula de la especie (pi+ o K+ true) que llega al TPC y mu de B con la K en el volumen
  // activo, en todos los eventos (con y sin calidad); y mu de B por partícula true de la especie con calidad (para c)
  double nBactReachW[2][kNM] = {{0}};   // [especie][modelo], MC
  double nReach[2][2] = {{0}}, nBactReach[2][2] = {{0}}, nReachSub[kNSub][2] = {{0}}, nBactReachSub[kNSub][2] = {{0}}, nSpBQ[2][2] = {{0}}, nBSpBQ[2][2] = {{0}};
  // clases pi/mu/e: matriz del MC [true][reco] y reco en PD (total y por trozo)
  double mat[3][3] = {{0}}, recoPD[3] = {0}, recoSub[kNSub][3] = {{0}};
  // factorización de r (1-dic, revisión de la nota): r = pureza / eficiencia. Señal de B (la de la cantidad publicada):
  // mu de K origen 0-3, K parada en el volumen activo, partícula del haz con final true a z > 0. nSig: señal true en los
  // eventos con calidad, por grupo (nSig) y por especie true (nSigSp, para c). nSel: mu de K seleccionados en el espectro
  // por clase [papel][especie 0 e/mu/pi, 1 K, 2 p][0 señal, 1 cascada antes del TPC, 2 pileup, 3 otro origen]; nSelW igual
  // en la ventana 205-240.
  double nKw[2][kNM] = {{0}};   // comparación a nivel reconstruido: mu de K seleccionados pesados por modelo (peso del evento), MC
  double nSig[2][2] = {{0}}, nSigSp[2][2] = {{0}}, nSel[2][3][4] = {{{0}}}, nSelW[2][3][4] = {{{0}}}, nSigSub[kNSub][2] = {{0}};
  for(int src = 0; src < (ext ? 2 : 1); src++){
  TTree* tt = src ? tpd : t; bind(tt);
  for(Long64_t e = (src || kfold) ? 0 : 1; e < tt->GetEntries(); e += (src || kfold) ? 1 : 2){
    bool useTwin = kfold && e % 2 == 0;   // sin kfoldRef: paridad de la entrada (válida solo con la d01c)
    const int role = ext ? src : ((e % 4 == 1) ? 0 : 1), k = ext ? e % kNSub : (e/4) % kNSub;
    tt->GetEntry(e);
    if(kfold && useKeys){ const int h = kfold::Half(kHalf, run, sub, evt); useTwin = h >= 0 ? h == 0 : e % 2 == 0; if(!src && h < 0)nNoKey++; }
    { const int ts = tpdg == 211 ? 0 : tpdg == 321 ? 1 : -1;
      if(ts >= 0 && tend[2] > 0){ const int na = nBact.count(Key{run, sub, evt}) ? nBact[Key{run, sub, evt}] : 0;
        nReach[role][ts]++; nBactReach[role][ts] += na; if(role){ nReachSub[k][ts]++; nBactReachSub[k][ts] += na; }
        if(role == 0 && hasW){ auto it = wBact.find(Key{run, sub, evt}); if(it != wBact.end())for(int m = 0; m < kNM; m++)nBactReachW[ts][m] += it->second[m]; } }
      if(ts >= 0 && hs && q == 1){ nSpBQ[role][ts]++; nBSpBQ[role][ts] += nBtrue.count(Key{run, sub, evt}) ? nBtrue[Key{run, sub, evt}] : 0;
        if(tend[2] > 0)nSigSp[role][ts] += nBact.count(Key{run, sub, evt}) ? nBact[Key{run, sub, evt}] : 0; } }
    if(sp < 0 || sp > 2 || !hs || q != 1)continue;
    // piCut (1-dic): con 1, el haz e/mu/pi se reduce a la clase pi reconstruida (sin e ni mu): denominador = partículas
    // de la clase pi, y todo (espectro, señal true, f_pi = 1) en esos eventos. La matriz usa siempre todo el grupo.
    int rc = -1;
    if(sp < 2){
    if(sp == 0){
      const int a = std::abs(tpdg), tr = a == 211 ? 0 : a == 13 ? 1 : a == 11 ? 2 : -1;
      // clase reconstruida (como measB_beampid.C, empalme con las hijas)
      float z1 = end[2];
      if(hasReach)z1 = reach[2] > -900 ? reach[2] : end[2];
      else for(int i = 0; i < nd; i++){
        double d0 = 0, d1 = 0; for(int c = 0; c < 3; c++){ d0 += std::pow(dpos[i][c] - end[c], 2); d1 += std::pow(dend[i][c] - end[c], 2); }
        d0 = std::sqrt(d0); d1 = std::sqrt(d1);
        if(std::min(d0, d1) > 30 || dpos[i][2] < -900 || dend[i][2] < -900)continue;
        double c = 0; for(int j = 0; j < 3; j++)c += ddir[i][j]*edir[j];
        if(std::abs(c) < 0.95)continue;
        z1 = std::max(z1, d0 < d1 ? dend[i][2] : dpos[i][2]);
      }
      rc = cnn[1] > emCut ? 2 : z1 > zMu ? 1 : 0;
      if(role == 0){ if(tr >= 0)mat[tr][rc]++; } else { recoPD[rc]++; recoSub[k][rc]++; }
    }
    if(piCut && sp == 0 && rc != 0)continue;
    if(sp == 0 && std::abs(tpdg) == 211){ nPiTrue[role]++; if(role)nPiSub[k]++; }
    if(tend[2] > 0){ const double ns = nBact.count(Key{run, sub, evt}) ? nBact[Key{run, sub, evt}] : 0; nSig[role][sp] += ns; if(role)nSigSub[k][sp] += ns; }
    nBeam[role][sp]++; if(role)nBeamSub[k][sp]++;
    const int nbt = nBtrue.count(Key{run, sub, evt}) ? nBtrue[Key{run, sub, evt}] : 0;
    nB[role][sp] += nbt; if(role)nBSub[k][sp] += nbt;
    }
    for(int j = 0; j < nc; j++){
      if(role == 1 && kPDShift != 1)pr[j] *= kPDShift;   // prueba de la escala libre (MEASB_PDSHIFT)
      if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < x0 || pr[j] >= x1)continue;
      buf[0] = asn5[j] > 0 ? (gCal ? (qst[j] > 0 ? qst[j]*asc5[j]/asn5[j] : -1) : asc5[j]/asn5[j]) : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
      buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = gCal ? (qsp[j] > 0 ? qsp[j]*arc10[j] : -1) : arc10[j]; buf[9] = ipk[j];
      if(useTwin ? rd2.EvaluateMVA("BDT") <= cut2 : rd.EvaluateMVA("BDT") <= cut)continue;
      if(sig[j] == 1){ const int cl = (ko[j] >= 0 && ko[j] <= 3) ? (tend[2] > 0 ? 0 : 1) : ko[j] == 6 ? 2 : 3;
        nSel[role][sp][cl]++; if(pr[j] >= 205 && pr[j] <= 240)nSelW[role][sp][cl]++; }
      if(sp == 2)continue;
      // prueba (15-dic): MEASB_PDCATW = "<pdg>:<w>" cambia en los pseudo-datos el número de candidatos de fondo con esa
      // partícula true (|pdg|; los pi de K -> pi pi0 no, tienen su propia forma) por w, con cuentas enteras: w < 1 quita cada
      // candidato con probabilidad 1 - w; w > 1 lo duplica con probabilidad w - 1 (semilla fija por candidato).
      int nfill = 1;
      if(role == 1 && kCatPdg && sig[j] != 1 && std::abs(tp[j]) == kCatPdg && !(tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2)){
        TRandom3 rnd(1 + (UInt_t)(run*1000003u + sub*10007u + evt*101u + j)); const double u = rnd.Rndm();
        nfill = kCatW < 1 ? (u < kCatW ? 1 : 0) : (u < kCatW - 1 ? 2 : 1); nCatIn += 1; nCatOut += nfill; }
      for(int f = 0; f < nfill; f++){
      hAll[role][sp]->Fill(pr[j]); if(role)hSub[k][sp]->Fill(pr[j]); }
      if(nfill == 0)continue;
      if(sig[j] == 1){ hK[role][sp]->Fill(pr[j]); if(role == 0 && hasKmw)for(int m = 0; m < kNM; m++)nKw[sp][m] += kmw[m]; }
      else if(tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2)hP[role][sp]->Fill(pr[j]);
    }
  }
  }
  if(kCatPdg)printf("PRUEBA: candidatos de fondo |pdg| %d en los pseudo-datos (todas las especies del haz): %.0f -> %.0f\n", kCatPdg, nCatIn, nCatOut);
  // fracción de pi: matriz del MC (P(reco|true)) e inversión con las clases reconstruidas
  TMatrixD M(3, 3); double nTr[3] = {0}; for(int a = 0; a < 3; a++)for(int b = 0; b < 3; b++)nTr[a] += mat[a][b];
  for(int a = 0; a < 3; a++)for(int b = 0; b < 3; b++)M(b, a) = mat[a][b]/nTr[a];
  TMatrixD Minv(TMatrixD::kInverted, M);
  auto fPi = [&](const double* reco){ TVectorD R(3); double tot = 0; for(int b = 0; b < 3; b++){ R(b) = reco[b]; tot += reco[b]; } const TVectorD T = Minv*R; return tot > 0 ? T(0)/tot : 0.; };
  printf("Medida B simulada: BDT > %.2f dentro de la beam slice, calidad del haz con SCE, ajuste mu de K + pi de K->pipi + fondo: %s\n", cut, kBkgName[gBkgMode]);
  if(kfold)printf("BDT en dos mitades cruzadas: entradas impares con %s (> %.2f), pares con %s (> %.2f); MC = todo %s\n", weights, cut, weights2, cut2, xs);
  if(useKeys)printf("  mitad de entrenamiento por clave de evento (%s); eventos del MC sin clave (paridad de la entrada): %ld\n", kfoldRef, nNoKey);
  if(ext)printf("MC = %s de %s, pseudo-datos (PD) = todo %s; mu por %s\n", kfold ? "todas las entradas" : "entradas impares", xs, pdFile, hasReach ? "beam_reach" : "hijas del primario");
  else printf("MC = entrada%%4 == 1, pseudo-datos (PD) = entrada%%4 == 3 (v1_00-v1_05; el BDT se entrenó con la mitad par); mu por %s\n", hasReach ? "beam_reach" : "hijas del primario");
  printf("Fracción de pi del grupo (e: CNN EM > %.2f; mu: final empalmado > %.0f cm): MC true %.4f; PD true %.4f, reconstruida sin corregir %.4f, corregida %.4f\n",
         emCut, zMu, nPiTrue[0]/nBeam[0][0], nPiTrue[1]/nBeam[1][0], recoPD[0]/(recoPD[0] + recoPD[1] + recoPD[2]), fPi(recoPD));
  if(piCut)printf("piCut = 1: haz e/mu/pi reducido a la clase pi. Vale el NIVEL RECONSTRUIDO; las líneas por pi+ y la CANTIDAD PUBLICADA del e/mu/pi no están adaptadas (usan f_pi del grupo y c sin la clase): para el número corregido, piCut = 0\n");
  const char* sn[2] = {"e/mu/pi", "K"};
  for(int s = 0; s < 2; s++){
    TH1D tK(*hK[0][s]), tP(*hP[0][s]);
    const double nKspecMC = tK.Integral(), r = nB[0][s]/nKspecMC;
    // error estadístico del MC en r (28-nov): eficiencia binomial 1/r = nKspec/nB -> dr/r = sqrt((1 - eps)/nKspec).
    // Es común a todos los trozos de los pseudo-datos (no entra en los pulls) y va en cuadratura con el del ajuste.
    const double eps = std::min(1., nKspecMC/nB[0][s]), erRel = std::sqrt((1 - eps)/nKspecMC);
    tK.Scale(1./nKspecMC); if(tP.Integral() > 0)tP.Scale(1./tP.Integral());
    printf("\n== haz %s: partículas con calidad MC %.0f / PD %.0f; mu de B true MC %.0f / PD %.0f; mu de K en el espectro MC %.0f / PD %.0f; r = %.3f\n",
           sn[s], nBeam[0][s], nBeam[1][s], nB[0][s], nB[1][s], nKspecMC, hK[1][s]->Integral(), r);
    { // cuentas en la ventana del pico 205-240 (bins de 5 MeV/c): total, mu de K, pi de K->pipi, pureza (3-dic)
      const int b0 = hAll[0][s]->FindBin(205.01), b1 = hAll[0][s]->FindBin(239.99);
      for(int r = 0; r < 2; r++){ const double a = hAll[r][s]->Integral(b0, b1), k = hK[r][s]->Integral(b0, b1), p = hP[r][s]->Integral(b0, b1);
        printf("   ventana 205-240 (%s): total %.0f, mu de K %.0f, pi de K->pipi %.0f, resto %.0f; pureza mu de K %.3f; en 150-400: total %.0f, mu de K %.0f (pureza %.3f)\n",
               r ? "PD" : "MC", a, k, p, a - k - p, k/std::max(1., a), hAll[r][s]->Integral(), hK[r][s]->Integral(), hK[r][s]->Integral()/std::max(1., hAll[r][s]->Integral())); } }
    { TH1D bMC(*hAll[0][s]); bMC.Add(hK[0][s], -1); bMC.Add(hP[0][s], -1); MakeTemplates(bMC); }
    double nK, eK, par[5]; const bool ok = Fit(*hAll[1][s], tK, tP, nK, eK, par);
    printf("   fondo del ajuste: %s; chi2/ndf = %.1f/%d\n", kBkgName[gBkgMode], gLastChi2, gLastNdf);
    if(gFreeScale)printf("   escala del momento de rango (libre): s = %.4f +- %.4f\n", gLastScale, gLastScaleErr);
    const double sPD = gLastScale, wPD = gLastWidth, ewPD = gLastWidthErr;
    if(gSigMode && gFreeWidth)printf("   anchura de la señal (libre): w = %.4f +- %.4f (sigma = %.2f MeV/c)\n", wPD, ewPD, gSig[1]*wPD);
    // error por la estadística de las plantillas del MC (28-nov): 300 réplicas Poisson de las formas del MC (resto, mu de
    // K, pi de Kpi2), reajuste de los PD; la dispersión de N_K va en cuadratura con el error del ajuste
    double eTpl = 0;
    { TRandom3 rnd(12345); std::vector<double> v;
      TH1D bMC0(*hAll[0][s]); bMC0.Add(hK[0][s], -1); bMC0.Add(hP[0][s], -1);
      for(int it = 0; it < 300; it++){
        TH1D bb(bMC0), kk(*hK[0][s]), pp(*hP[0][s]);
        for(TH1D* x : {&bb, &kk, &pp})for(int b = 1; b <= nb; b++)x->SetBinContent(b, rnd.Poisson(std::max(0., x->GetBinContent(b))));
        if(kk.Integral() <= 0)continue; kk.Scale(1./kk.Integral()); if(pp.Integral() > 0)pp.Scale(1./pp.Integral());
        MakeTemplates(bb);
        double n1, e1; if(Fit(*hAll[1][s], kk, pp, n1, e1))v.push_back(n1);
      }
      double m = 0, q = 0; for(double x : v)m += x; m /= std::max<size_t>(1, v.size()); for(double x : v)q += (x - m)*(x - m);
      eTpl = std::sqrt(q/std::max<size_t>(1, v.size() - 1));
      printf("   estadística de las plantillas del MC: dispersión de N_K %.1f (%.1f %%) en %zu réplicas (media %.1f)\n", eTpl, 100*eTpl/std::max(1., nK), v.size(), m);
      MakeTemplates(bMC0); }
    eK = std::hypot(eK, eTpl);
    // figura: (izquierda) pseudo-datos frente al MC escalado al mismo número de partículas del haz, por componente;
    // (derecha) ajuste sobre los pseudo-datos, con sus componentes y los mu de K true de los pseudo-datos
    { const double sc = nBeam[1][s]/nBeam[0][s];
      TH1D* mK = (TH1D*)hK[0][s]->Clone(Form("mK%d", s)); TH1D* mP = (TH1D*)hP[0][s]->Clone(Form("mP%d", s)); TH1D* mB = (TH1D*)hAll[0][s]->Clone(Form("mB%d", s));
      mB->Add(mK, -1); mB->Add(mP, -1); for(TH1D* x : {mK, mP, mB})x->Scale(sc);
      mK->SetFillColor(kRed - 7); mK->SetLineColor(kRed - 7); mP->SetFillColor(kOrange + 1); mP->SetLineColor(kOrange + 1); mB->SetFillColor(kAzure - 9); mB->SetLineColor(kAzure - 9);
      THStack* st = new THStack(Form("st%d", s), Form("%s beam: pseudo-data and simulation;Momentum from range, #mu hypothesis (MeV/c);Candidates / 5 MeV/c", s == 0 ? "e/#mu/#pi" : "K"));
      st->Add(mK); st->Add(mP); st->Add(mB);
      TH1D* d = (TH1D*)hAll[1][s]->Clone(Form("pd%d", s)); d->SetMarkerStyle(20); d->SetMarkerSize(0.7); d->SetLineColor(kBlack);
      cfig->cd(2*s + 1); gPad->SetLeftMargin(0.13);
      st->SetMaximum(1.3*std::max(st->GetMaximum(), d->GetMaximum())); st->Draw("hist"); d->Draw("E same");
      TLegend* lg = new TLegend(0.55, 0.62, 0.89, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0);
      lg->AddEntry(d, "pseudo-data", "lep"); lg->AddEntry(mK, "sim.: kaon muons", "f"); lg->AddEntry(mP, "sim.: #pi^{+} of K^{+}#rightarrow#pi^{+}#pi^{0}", "f"); lg->AddEntry(mB, "sim.: other background", "f"); lg->Draw();
      cfig->cd(2*s + 2); gPad->SetLeftMargin(0.13);
      TH1D* fK = (TH1D*)tK.Clone(Form("fK%d", s)); fK->Scale(par[0]); TH1D* fP = (TH1D*)tP.Clone(Form("fP%d", s)); fP->Scale(par[1]);
      TH1D* fB = (TH1D*)tK.Clone(Form("fB%d", s)); fB->Reset();
      for(int b = 1; b <= nb; b++){ const double u = (fB->GetBinCenter(b) - x0)/100; fB->SetBinContent(b, gBkgMode == 0 ? std::exp(par[2] + par[3]*u + par[4]*u*u) :
        par[2]*(gBkgMode <= 2 ? gTB : gTBs)->GetBinContent(b)*((gBkgMode == 2 || gBkgMode == 4) ? 1 + par[3]*u : 1.)); }
      fK->SetFillColor(kRed - 7); fK->SetLineColor(kRed - 7); fP->SetFillColor(kOrange + 1); fP->SetLineColor(kOrange + 1); fB->SetFillColor(kAzure - 9); fB->SetLineColor(kAzure - 9);
      THStack* sf = new THStack(Form("sf%d", s), Form("%s beam: fit of the pseudo-data;Momentum from range, #mu hypothesis (MeV/c);Candidates / 5 MeV/c", s == 0 ? "e/#mu/#pi" : "K"));
      sf->Add(fK); sf->Add(fP); sf->Add(fB);
      TH1D* tr = (TH1D*)hK[1][s]->Clone(Form("tr%d", s)); tr->SetFillStyle(0); tr->SetLineColor(kBlack); tr->SetLineStyle(2); tr->SetLineWidth(2);
      sf->SetMaximum(1.3*std::max(sf->GetMaximum(), d->GetMaximum())); sf->Draw("hist"); tr->Draw("hist same"); d->Draw("E same");
      TLegend* lf = new TLegend(0.50, 0.58, 0.89, 0.88); lf->SetBorderSize(0); lf->SetFillStyle(0);
      lf->AddEntry(d, "pseudo-data", "lep"); lf->AddEntry(fK, Form("fit: kaon muons (%.0f #pm %.0f)", nK, eK), "f"); lf->AddEntry(fP, "fit: #pi^{+} of K^{+}#rightarrow#pi^{+}#pi^{0}", "f");
      lf->AddEntry(fB, gBkgMode == 0 ? "fit: exp(pol2)" : gBkgMode <= 2 ? "fit: other bkg. (sim. shape)" : "fit: other bkg. (smoothed sim.)", "f"); lf->AddEntry(tr, Form("true kaon muons (%.0f)", hK[1][s]->Integral()), "l"); lf->Draw(); }
    printf("   ajuste PD: N_K = %.1f +- %.1f (true %.0f: %+.1f %%)%s\n", nK, eK, hK[1][s]->Integral(), 100*(nK/hK[1][s]->Integral() - 1), ok ? "" : " (ajuste no convergió)");
    // comprobación sin plantilla de fondo: PD y el MC contra sí mismo
    { double nS, eS, c2; int nd;
      if(SidebandCount(*hAll[1][s], tK, tP, nK, par[1], nS, eS, c2, nd))
        printf("   SIN PLANTILLA DE FONDO (exp(pol3) en las bandas %.0f-%.0f y %.0f-%.0f): PD N_K = %.1f +- %.1f (true %.0f: %+.1f %%, %+.2f sigma); plantilla/bandas = %.3f; chi2/ndf bandas %.1f/%d\n",
               x0, kSbW0, kSbW1, x1, nS, eS, hK[1][s]->Integral(), 100*(nS/hK[1][s]->Integral() - 1), (nS - hK[1][s]->Integral())/eS, nK/nS, c2, nd);
      double nKm = hK[0][s]->Integral();
      if(SidebandCount(*hAll[0][s], tK, tP, nKm, hP[0][s]->Integral(), nS, eS, c2, nd))
        printf("     MC contra sí mismo: N_K = %.1f +- %.1f (true %.0f: %+.1f %%, %+.2f sigma)\n", nS, eS, nKm, 100*(nS/nKm - 1), (nS - nKm)/eS); }
    // dispersión esperada de la diferencia plantilla - bandas (2-dic): 300 réplicas Poisson del espectro de los PD (bin a
    // bin), los dos métodos en cada una; la dispersión de la diferencia relativa es su fluctuación estadística con toda la
    // estadística, y la diferencia observada se compara con ella
    { TRandom3 rnd(4321); std::vector<double> dif, pt, ps; const double tru = hK[1][s]->Integral();
      double nT0 = nK, nS0 = 0, eS0, c2; int nd; SidebandCount(*hAll[1][s], tK, tP, nK, par[1], nS0, eS0, c2, nd);
      for(int it = 0; it < 300; it++){
        TH1D r(*hAll[1][s]); for(int b = 1; b <= nb; b++)r.SetBinContent(b, rnd.Poisson(hAll[1][s]->GetBinContent(b)));
        double nT, eT, pr2[5]; if(!Fit(r, tK, tP, nT, eT, pr2))continue;
        double nS, eS; if(!SidebandCount(r, tK, tP, nT, pr2[1], nS, eS, c2, nd) || nS <= 0)continue;
        dif.push_back(2*(nT - nS)/(nT + nS)); }
      double m = 0, q = 0; for(double x : dif)m += x; m /= std::max<size_t>(1, dif.size()); for(double x : dif)q += (x - m)*(x - m); q = std::sqrt(q/std::max<size_t>(1, dif.size() - 1));
      const double d0 = 2*(nT0 - nS0)/(nT0 + nS0);
      // las réplicas fluctúan alrededor del espectro observado: su media es la diferencia observada (no sirve de
      // referencia); su dispersión es la fluctuación estadística de la diferencia, que se compara con cero
      printf("     diferencia plantilla - bandas (relativa a la media): observada %+.1f %%; fluctuación estadística (dispersión en %zu réplicas Poisson de los PD) %.1f %% -> %.2f sigma de cero\n",
             100*d0, dif.size(), 100*q, q > 0 ? d0/q : 0.); (void)m;
      (void)tru; }
    // comparación a nivel reconstruido (1-dic, decisión del usuario: B como datos frente a MC con el mismo procedimiento):
    // Y_reco = N_K / N_haz con calidad (y clase pi con piCut). PD: N_K del ajuste; MC: mu de K seleccionados (true), y
    // por modelo con el peso de producción del evento. Se compara la separación de los modelos aquí y en la verdad.
    { const double yPD = nK/nBeam[1][s], eyPD = eK/nBeam[1][s], yMC = hK[0][s]->Integral()/nBeam[0][s], yPDt = hK[1][s]->Integral()/nBeam[1][s];
      const double eMC = yMC/std::sqrt(std::max(1., hK[0][s]->Integral()));
      printf("   NIVEL RECONSTRUIDO%s: Y_reco = N_K/N_haz: PD %.5f +- %.5f (%.1f %%), verdad del PD %.5f; MC nominal %.5f +- %.5f; PD/MC = %.3f +- %.3f\n",
             piCut && s == 0 ? " (clase pi)" : "", yPD, eyPD, 100*eyPD/yPD, yPDt, yMC, eMC, yPD/yMC, yPD/yMC*std::hypot(eyPD/yPD, eMC/yMC));
      // señal suave (15-dic): el MC con el MISMO ajuste (N_K del ajuste, no el recuento true), para que el sesgo del método se cancele
      if(gSigMode){ double nKm, eKm; MakeTemplates([&]{ TH1D b(*hAll[0][s]); b.Add(hK[0][s], -1); b.Add(hP[0][s], -1); return b; }());
        Fit(*hAll[0][s], tK, tP, nKm, eKm);
        printf("     MISMO AJUSTE EN EL MC: N_K %.1f +- %.1f (true %.0f: %+.1f %%; s %.4f, w %.4f); PD/MC (ajuste/ajuste) = %.3f, verdad PD/MC = %.3f\n",
               nKm, eKm, hK[0][s]->Integral(), 100*(nKm/hK[0][s]->Integral() - 1), gLastScale, gLastWidth,
               (nK/nBeam[1][s])/(nKm/nBeam[0][s]), yPDt/yMC);
        { TH1D b(*hAll[0][s]); b.Add(hK[0][s], -1); b.Add(hP[0][s], -1); MakeTemplates(b); } }
      if(hasKmw && hasW){
        const char* mn[kNM] = {"BERT", "FTFP_BERT", "FTFP", "INCL", "BERT_g4112", "FTFP_BERT_g4112", "FTFP_g4112", "INCL_g4112"};
        printf("     modelos, cambio respecto al nominal: reconstruido (pesos del evento) / verdad (cantidad publicada):");
        for(int m = 0; m < kNM; m++)printf(" %s %+.1f / %+.1f %%", mn[m], 100*(nKw[s][m]/hK[0][s]->Integral() - 1), 100*(nBactReachW[s][m]/nBactReach[0][s] - 1));
        printf("\n"); } }
    { const double sc = nBeam[1][s]/nBeam[0][s];
      auto oth = [&](int r){ return hAll[r][s]->Integral() - hK[r][s]->Integral() - hP[r][s]->Integral(); };
      printf("   espectro seleccionado, PD frente a MC escalado (x%.4f): total %.0f / %.0f (%+.1f %%), mu de K %.0f / %.0f (%+.1f %%), pi de K->pipi %.0f / %.0f (%+.1f %%), resto %.0f / %.0f (%+.1f %%)\n", sc,
             hAll[1][s]->Integral(), sc*hAll[0][s]->Integral(), 100*(hAll[1][s]->Integral()/(sc*hAll[0][s]->Integral()) - 1),
             hK[1][s]->Integral(), sc*hK[0][s]->Integral(), 100*(hK[1][s]->Integral()/(sc*hK[0][s]->Integral()) - 1),
             hP[1][s]->Integral(), sc*hP[0][s]->Integral(), 100*(hP[1][s]->Integral()/(sc*hP[0][s]->Integral()) - 1),
             oth(1), sc*oth(0), 100*(oth(1)/(sc*oth(0)) - 1));
      // por bins de 25 MeV/c: PD - MC escalado del "resto" (fondo que no es K ni Kpi2), en sigmas
      printf("   resto, PD - MC escalado por bins de 25 MeV/c (sigmas):");
      const int g = std::max(1, (int)std::round(25./hAll[0][s]->GetBinWidth(1)));
      for(int b = 1; b <= hAll[0][s]->GetNbinsX(); b += g){
        double d = 0, m = 0; for(int i = b; i < b + g && i <= hAll[0][s]->GetNbinsX(); i++){
          d += hAll[1][s]->GetBinContent(i) - hK[1][s]->GetBinContent(i) - hP[1][s]->GetBinContent(i);
          m += sc*(hAll[0][s]->GetBinContent(i) - hK[0][s]->GetBinContent(i) - hP[0][s]->GetBinContent(i)); }
        printf(" %+.1f", m > 0 ? (d - m)/std::sqrt(m) : 0.); }
      printf("\n"); }
    printf("   r = %.3f +- %.3f (%.1f %%, estadística del MC: %.0f mu de K seleccionados de %.0f mu de B)\n", r, r*erRel, 100*erRel, nKspecMC, nB[0][s]);
    // por partícula del grupo y por pi+ (solo e/mu/pi)
    for(int per = 0; per < (s == 0 ? 2 : 1); per++){
      const double fpi = per ? fPi(recoPD) : 1.;
      const double den = nBeam[1][s]*fpi, R = nK*r/den, eR = eK*r/den;
      const double Rt = per ? nB[1][s]/nPiTrue[1] : nB[1][s]/nBeam[1][s], eT = std::hypot(eR, R*erRel);
      printf("   %s: R = %.5f +- %.5f (ajuste) +- %.5f (MC en r) (%.1f %% en total); verdad %.5f; cierre %+.1f %% = %+.2f sigma (total; %+.2f solo ajuste)\n", per ? "por pi+ (fracción de pi medida)" : (s == 0 ? "por partícula del grupo" : "por K del haz"),
             R, eR, R*erRel, 100*eT/R, Rt, 100*(R/Rt - 1), (R - Rt)/eT, (R - Rt)/eR);
      // pulls
      std::vector<double> pull;
      for(int k = 0; k < kNSub; k++){
        double nk, ek; if(!Fit(*hSub[k][s], tK, tP, nk, ek) || ek <= 0)continue;
        const double fk = per ? fPi(recoSub[k]) : 1.;
        const double Rk = nk*r/(nBeamSub[k][s]*fk), eRk = ek*r/(nBeamSub[k][s]*fk);
        const double Rtk = per ? nBSub[k][s]/nPiSub[k] : nBSub[k][s]/nBeamSub[k][s];
        pull.push_back((Rk - Rtk)/eRk);
      }
      double m = 0, v = 0; for(double x : pull)m += x; m /= std::max<size_t>(1, pull.size()); for(double x : pull)v += (x - m)*(x - m); v = std::sqrt(v/std::max<size_t>(1, pull.size() - 1));
      printf("     pulls en %zu trozos: media %+.2f, anchura %.2f\n", pull.size(), m, v);
    }
    // cantidad publicada: K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC
    // factorización (1-dic): N_sig = N_K p, con p la pureza (fracción de los mu de K seleccionados que son señal de B) y
    // eps la eficiencia (señal seleccionada / señal true con calidad); r = p/eps = nSig/nKspec. c = rendimiento true por
    // partícula que llega al TPC / rendimiento true por partícula con calidad (misma señal). r c es igual al de antes
    // salvo por los mu de B de otra especie del haz (ninguno en el grupo e/mu/pi).
    { const double* cl = nSel[0][s]; const double nSelK = cl[0] + cl[1] + cl[2] + cl[3];
      const double pur = cl[0]/nSelK, eff = cl[0]/nSig[0][s], r = pur/eff;
      const double erRel = std::sqrt((1 - std::min(1., nSelK/nSig[0][s]))/nSelK);   // estadística del MC en r, como antes
      const double cMC = (nBactReach[0][s]/nReach[0][s])/(nSigSp[0][s]/nSpBQ[0][s]);
      printf("   FACTORIZACIÓN: mu de K seleccionados en el espectro (MC) %.0f = señal %.0f + cascada antes del TPC %.0f + pileup %.0f + otro origen %.0f\n",
             nSelK, cl[0], cl[1], cl[2], cl[3]);
      printf("     pureza p = %.4f (no señal f_ns = %.4f: antes del TPC %.4f, pileup %.4f, otro %.4f); eficiencia eps = %.0f/%.0f = %.4f; r = p/eps = %.3f +- %.1f %% (MC); c = %.4f\n",
             pur, 1 - pur, cl[1]/nSelK, cl[2]/nSelK, cl[3]/nSelK, cl[0], nSig[0][s], eff, r, 100*erRel, cMC);
      { const double* w = nSelW[0][s]; const double tw = w[0] + w[1] + w[2] + w[3];
        printf("     en la ventana 205-240: %.0f = señal %.0f + antes del TPC %.0f + pileup %.0f + otro %.0f (p = %.4f)\n", tw, w[0], w[1], w[2], w[3], w[0]/std::max(1., tw)); }
      { const double* w = nSel[1][s]; const double tw = w[0] + w[1] + w[2] + w[3];
        printf("     PD (verdad): %.0f = señal %.0f + antes del TPC %.0f + pileup %.0f + otro %.0f (p = %.4f); señal true con calidad %.0f\n", tw, w[0], w[1], w[2], w[3], w[0]/std::max(1., tw), nSig[1][s]); }
      const double fpi = s == 0 ? fPi(recoPD) : 1.;
      const double R = nK*r/(nBeam[1][s]*fpi), eR = eK*r/(nBeam[1][s]*fpi);
      const double P = R*cMC/kBR, eP = eR*cMC/kBR, Pt = nBactReach[1][s]/nReach[1][s]/kBR, ePT = std::hypot(eP, P*erRel);
      printf("   CANTIDAD PUBLICADA: K+ parados en el volumen activo por %s que entra en el TPC = %.5f +- %.5f (ajuste) +- %.5f (MC en r) (%.1f %% en total); verdad %.5f; cierre %+.1f %% = %+.2f sigma (total; %+.2f solo ajuste) (c del MC = %.4f)\n",
             s == 0 ? "pi+" : "K+", P, eP, P*erRel, 100*ePT/P, Pt, 100*(P/Pt - 1), (P - Pt)/ePT, (P - Pt)/eP, cMC);
      // resFile: error total (ajuste y estadística del MC en r)
      // con pesos de modelos: además el número de modelos y la predicción de cada uno (orden de KaonProductionModels)
      if(res){ fprintf(res, "%.1f %s %.6f %.6f %.6f %.6f", pBeam, s == 0 ? "pi+" : "K+", P, ePT, Pt, nBactReach[0][s]/nReach[0][s]/kBR);
        if(hasW){ fprintf(res, " %d", kNM); for(int m = 0; m < kNM; m++)fprintf(res, " %.6f", nBactReachW[s][m]/nReach[0][s]/kBR); }
        fprintf(res, "\n"); }
      if(hasW){ printf("   Predicción por modelo (pesos de producción, MC):");
        const char* mn[kNM] = {"BERT", "FTFP_BERT", "FTFP", "INCL", "BERT_g4112", "FTFP_BERT_g4112", "FTFP_g4112", "INCL_g4112"};
        for(int m = 0; m < kNM; m++)printf(" %s %.5f (%+.1f %%)", mn[m], nBactReachW[s][m]/nReach[0][s]/kBR, 100*(nBactReachW[s][m]/nBactReach[0][s] - 1));
        printf("\n"); }
      std::vector<double> pull;
      for(int k = 0; k < kNSub; k++){
        double nk, ek; if(!Fit(*hSub[k][s], tK, tP, nk, ek) || ek <= 0)continue;
        const double fk = s == 0 ? fPi(recoSub[k]) : 1.;
        const double Pk = nk*r/(nBeamSub[k][s]*fk)*cMC/kBR, ePk = ek*r/(nBeamSub[k][s]*fk)*cMC/kBR, Ptk = nBactReachSub[k][s]/nReachSub[k][s]/kBR;
        pull.push_back((Pk - Ptk)/ePk);
      }
      double m = 0, v = 0; for(double x : pull)m += x; m /= std::max<size_t>(1, pull.size()); for(double x : pull)v += (x - m)*(x - m); v = std::sqrt(v/std::max<size_t>(1, pull.size() - 1));
      printf("     pulls en %zu trozos: media %+.2f, anchura %.2f\n", pull.size(), m, v); }
  }
  for(int r = 0; r < 2; r++){ const double* w = nSel[r][2]; const double* v = nSelW[r][2];
    printf("\nHaz de p (%s, con calidad, BDT): mu de K seleccionados %.0f (señal %.0f, antes del TPC %.0f, pileup %.0f, otro %.0f); en la ventana %.0f\n",
           r ? "PD" : "MC", w[0] + w[1] + w[2] + w[3], w[0], w[1], w[2], w[3], v[0] + v[1] + v[2] + v[3]); }
  if(fig[0]){ cfig->SaveAs(Form("%s.pdf", fig)); cfig->SaveAs(Form("%s.png", fig)); }
  if(res)fclose(res);
  return 0;
}
