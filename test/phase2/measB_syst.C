// Medida B: incertidumbres sistemáticas del ajuste y de la selección (reescrita el 2-dic-2026 con la configuración nominal
// de measB_mock.C; la versión del 27-nov, con los papeles por entrada%4 y el fondo exp(pol2), está en el historial de git).
//
// Configuración nominal (la de measB_mock.C): MC = todas las entradas de xs, pseudo-datos (PD) = todo pdFile; BDT en dos
// mitades cruzadas (cada evento con el BDT que no lo vio; kfoldRef = referencia por clave de evento, vacío = paridad de la
// entrada); beam slice y calidad del haz con SCE; con piCut = 1 el haz e/mu/pi se reduce a la clase pi reconstruida; fondo
// del ajuste = plantilla del MC (lo que no es mu de K ni pi de K->pi pi0) x N (1 + a u).
//
// Cantidad (decisión del 1-dic: B como comparación datos/MC con el mismo procedimiento): Y_reco = N_K / N_haz, con N_K del
// ajuste en los PD y los mu de K seleccionados (true) en el MC; se da PD/MC y su cambio frente a la variante nominal.
// Variantes (una cada vez):
//   fondo: plantilla x N (1 + a u) (nominal), plantilla x N, plantilla alisada x N y x N (1 + a u), exp(pol2), exp(pol3)
//   rango del ajuste: 150-400 (nominal), 160-400, 150-350, 170-380 MeV/c; bins de 5 (nominal), 2,5 y 10 MeV/c
//   pico de K->pi pi0: libre (nominal), fijo a la fracción del MC respecto al mu de K, sin él
//   forma del mu de K en el MC (desacuerdo datos/MC): escala del p de rango +-1 %, resolución +2 MeV/c (provisional: se
//     fijarán con los mu que paran en datos)
//   umbral del BDT: 0,15 y 0,23 (el gemelo, con la misma diferencia que en el nominal: 0,16 y 0,24)
// Las variantes del umbral cambian los candidatos de los PD y del MC, así que su cambio lleva fluctuación estadística. Para
// separarla se da también el cambio de la VERDAD (Y_reco true de los PD / Y_reco del MC): un umbral que no sesga la medida
// cambia la medida y la verdad igual. Sistemático = cambio de la medida - cambio de la verdad.
//
//   root -l -b -q 'test/phase2/measB_syst.C+("xs_v100to105d01f.root", "opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml", 0.19, "xs_v106to109d01f.root", "opt_bdt_final_h1/dataset/weights/bdt0_BDT.weights.xml", 0.20, "xs_v100to105d01c.root", 1)'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TRandom3.h"
#include "TMVA/Reader.h"
#include "kfold_keys.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace mbs {
  struct Cand { int role, sp, cls; float p, score; bool twin; };   // cls: 0 mu de K (signal muon), 1 pi de K->pi pi0, 2 resto
  struct Var {
    std::string name; double lo = 150, hi = 400, bw = 5; int bkg = 2, kpi = 0; double scale = 1, smear = 0, cut = -99;
  };
  // fondo: 0 exp(pol2), 1 plantilla x N, 2 plantilla x N (1 + a u), 3 alisada x N, 4 alisada x N (1 + a u), 5 exp(pol3)
  const int kNPar[6] = {3, 1, 2, 1, 2, 4};
}

int measB_syst(const char* xs, const char* weights, double cut = 0.19, const char* pdFile = "", const char* weights2 = "",
               double cut2 = 0.20, const char* kfoldRef = "", int piCut = 1, double emCut = 0.8, double zMu = 550){
  using namespace mbs;
  if(!pdFile[0] || !weights2[0]){ printf("ERROR: hacen falta pdFile y weights2 (configuración nominal)\n"); return 1; }
  const std::map<kfold::Key, int> kHalf = kfoldRef[0] ? kfold::Load(kfoldRef) : std::map<kfold::Key, int>();
  TMVA::Reader rd("!Color:Silent"), rd2("!Color:Silent"); float buf[10];
  const char* vs[10] = {"as_mean5", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "cosbeam", "dedx_stop", "ar_charge10", "intpeak"};
  for(int i = 0; i < 10; i++){ rd.AddVariable(vs[i], &buf[i]); rd2.AddVariable(vs[i], &buf[i]); }
  rd.BookMVA("BDT", weights); rd2.BookMVA("BDT", weights2);
  const double dTwin = cut2 - cut;
  std::vector<Cand> cs; double nBeam[2][2] = {{0}};
  const int N = 1000;
  for(int role = 0; role < 2; role++){
    TFile f(role ? pdFile : xs); TTree* t = (TTree*)f.Get("ana");
    if(!t->GetBranch("beam_reach")){ printf("ERROR: %s sin beam_reach (hace falta d01c o posterior)\n", f.GetName()); return 1; }
    if(t->GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
    Int_t run, sub, evt, sp, hs, q, nc, pop[N], lev[N], sig[N], asn5[N], kn[N], nm10[N], tp[N], tpp[N], tpr[N];
    Float_t end[4], cnn[3], reach[3], pr[N], chi2mu[N], fs[N], fa[N], asc5[N], kd[N], cnnm[N], mown[N], cosb[N], dstop[N], arc10[N], ipk[N];
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("subrun", &sub); I("evt", &evt); I("beam_truespecies", &sp); I("hasslice", &hs); I("beam_quality_sce", &q);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); I("beam_reach", reach);
    I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
    I("cand_faces_stop", fs); I("cand_faces_start", fa); I("cand_as_n5", asn5); I("cand_as_charge5", asc5); I("cand_k_dedx", kd); I("cand_k_n", kn);
    I("cand_cnn_michel", cnnm); I("cand_michel_own", mown); I("cand_ar_nmichel10", nm10); I("cand_cosbeam", cosb); I("cand_dedx_stop", dstop);
    I("cand_ar_charge10", arc10); I("cand_intpeak", ipk); I("cand_truepdg", tp); I("cand_trueparentpdg", tpp); I("cand_trueproc", tpr);
    long nNoKey = 0;
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      if(sp < 0 || sp > 1 || !hs || q != 1)continue;
      if(piCut && sp == 0){ const float z1 = reach[2] > -900 ? reach[2] : end[2]; const int rc = cnn[1] > emCut ? 2 : z1 > zMu ? 1 : 0; if(rc != 0)continue; }
      nBeam[role][sp]++;
      bool twin = e % 2 == 0;
      if(!kHalf.empty()){ const int h = kfold::Half(kHalf, run, sub, evt); if(h >= 0)twin = h == 0; else if(role == 0)nNoKey++; }
      for(int j = 0; j < nc; j++){
        if(pop[j] != 0 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || std::min(fs[j], fa[j]) <= 10 || pr[j] < 140 || pr[j] >= 410)continue;
        buf[0] = asn5[j] > 0 ? asc5[j]/asn5[j] : -1; buf[1] = kd[j]; buf[2] = kn[j]; buf[3] = cnnm[j]; buf[4] = mown[j]; buf[5] = nm10[j];
        buf[6] = cosb[j]; buf[7] = dstop[j]; buf[8] = arc10[j]; buf[9] = ipk[j];
        const float sc = twin ? rd2.EvaluateMVA("BDT") : rd.EvaluateMVA("BDT");
        if(sc <= std::min(cut, cut2) - 0.1)continue;
        const int cls = sig[j] == 1 ? 0 : (tp[j] == 211 && tpp[j] == 321 && tpr[j] == 2) ? 1 : 2;
        cs.push_back({role, sp, cls, pr[j], sc, twin});
      }
    }
    if(role == 0 && !kHalf.empty())printf("eventos del MC sin clave en la referencia (paridad de la entrada): %ld\n", nNoKey);
  }
  // una variante para la especie s: N_K, Y_reco de los PD y del MC, y Y_reco true de los PD
  struct Res { double nK, eK, yPD, eyPD, yMC, yPDt, chi2; int ndf; bool ok; };
  auto measure = [&](const Var& v, int s) -> Res {
    Res res{}; const double c1 = v.cut > -90 ? v.cut : cut, c2 = c1 + dTwin;
    auto pass = [&](const Cand& c){ return c.score > (c.twin ? c2 : c1); };
    const int nbins = int((v.hi - v.lo)/v.bw + 0.5);
    TH1D hD("hD", "", nbins, v.lo, v.hi), tK("tK", "", nbins, v.lo, v.hi), tP("tP", "", nbins, v.lo, v.hi), tB("tB", "", nbins, v.lo, v.hi);
    TRandom3 rnd(12345);
    double nKspec = 0, nPspec = 0, nKpdT = 0;
    for(auto& c : cs){
      if(c.sp != s || !pass(c))continue;
      const bool in = c.p >= 150 && c.p < 400;
      if(c.role == 1){ hD.Fill(c.p); if(c.cls == 0 && in)nKpdT++; continue; }
      if(c.cls == 0){ tK.Fill(c.p*v.scale + (v.smear > 0 ? rnd.Gaus(0, v.smear) : 0.)); if(in)nKspec++; }
      else if(c.cls == 1){ tP.Fill(c.p); if(in)nPspec++; }
      else tB.Fill(c.p);
    }
    res.yMC = nKspec/nBeam[0][s]; res.yPDt = nKpdT/nBeam[1][s];
    if(tK.Integral() <= 0 || nKspec <= 0)return res;
    const double fIn = tK.Integral()/nKspec;   // mu de K de la forma dentro del rango de la variante / en 150-400
    const double kpiRatio = nPspec/nKspec;
    tK.Scale(1./tK.Integral()); if(tP.Integral() > 0)tP.Scale(1./tP.Integral()); if(tB.Integral() > 0)tB.Scale(1./tB.Integral());
    // plantilla alisada: exp(pol3) ajustado a la del MC
    TH1D tBs(tB);
    { TF1 g("gsm", Form("exp([0] + [1]*(x-%g)/100 + [2]*pow((x-%g)/100,2) + [3]*pow((x-%g)/100,3))", v.lo, v.lo, v.lo), v.lo, v.hi);
      g.SetParameters(std::log(tB.GetBinContent(1) + 1e-6), -1, 0, 0); TH1D c(tB); c.Fit(&g, "QNR0");
      for(int b = 1; b <= nbins; b++)tBs.SetBinContent(b, g.Eval(tBs.GetBinCenter(b))); if(tBs.Integral() > 0)tBs.Scale(1./tBs.Integral()); }
    const int nbk = kNPar[v.bkg];
    std::function<double(double*, double*)> fn = [&](double* x, double* p) -> double {
      const int b = std::min(nbins, std::max(1, int((x[0] - v.lo)/v.bw) + 1)); const double u = (x[0] - v.lo)/100;
      const double npi = v.kpi == 0 ? p[1] : v.kpi == 1 ? kpiRatio*p[0]/fIn : 0.;
      double bk = 0; const double* q = p + 2;
      switch(v.bkg){
        case 0: bk = std::exp(q[0] + q[1]*u + q[2]*u*u); break;
        case 1: bk = q[0]*tB.GetBinContent(b); break;
        case 2: bk = q[0]*tB.GetBinContent(b)*(1 + q[1]*u); break;
        case 3: bk = q[0]*tBs.GetBinContent(b); break;
        case 4: bk = q[0]*tBs.GetBinContent(b)*(1 + q[1]*u); break;
        default: bk = std::exp(q[0] + q[1]*u + q[2]*u*u + q[3]*u*u*u);
      }
      return p[0]*tK.GetBinContent(b) + npi*tP.GetBinContent(b) + bk; };
    TF1 f("fsyst", fn, v.lo, v.hi, 2 + nbk);
    const double tot = std::max(1., hD.Integral());
    f.SetParameter(0, 0.2*tot); f.SetParLimits(0, 0, 2*tot);
    f.SetParameter(1, 0.02*tot); if(v.kpi == 0)f.SetParLimits(1, 0, 2*tot); else f.FixParameter(1, 0);
    const double l = std::log(std::max(1., hD.GetBinContent(1)));
    if(v.bkg == 0 || v.bkg == 5){ f.SetParameter(2, l); f.SetParameter(3, -1); f.SetParameter(4, 0); if(v.bkg == 5)f.SetParameter(5, 0); }
    else { f.SetParameter(2, 0.78*tot); f.SetParLimits(2, 0, 3*tot); if(v.bkg == 2 || v.bkg == 4){ f.SetParameter(3, 0); f.SetParLimits(3, -0.9, 2); } }
    TH1D h(hD); const int st = h.Fit(&f, "LQNR0");
    res.ok = st == 0;
    res.nK = f.GetParameter(0)/fIn; res.eK = f.GetParError(0)/fIn;
    res.yPD = res.nK/nBeam[1][s]; res.eyPD = res.eK/nBeam[1][s];
    res.chi2 = 0; res.ndf = 0;
    for(int b = 1; b <= nbins; b++){ const double x = hD.GetBinCenter(b), m = f.Eval(x); if(m > 0){ res.chi2 += std::pow(hD.GetBinContent(b) - m, 2)/m; res.ndf++; } }
    res.ndf -= f.GetNumberFreeParameters();
    return res;
  };
  std::vector<Var> vars;
  auto add = [&](Var v){ vars.push_back(v); };
  { Var v; v.name = "nominal"; add(v); }
  { Var v; v.name = "fondo: plantilla x N"; v.bkg = 1; add(v); }
  { Var v; v.name = "fondo: alisada x N"; v.bkg = 3; add(v); }
  { Var v; v.name = "fondo: alisada x N (1 + a u)"; v.bkg = 4; add(v); }
  { Var v; v.name = "fondo: exp(pol2)"; v.bkg = 0; add(v); }
  { Var v; v.name = "fondo: exp(pol3)"; v.bkg = 5; add(v); }
  { Var v; v.name = "rango 160-400"; v.lo = 160; add(v); }
  { Var v; v.name = "rango 150-350"; v.hi = 350; add(v); }
  { Var v; v.name = "rango 170-380"; v.lo = 170; v.hi = 380; add(v); }
  { Var v; v.name = "bins de 2,5"; v.bw = 2.5; add(v); }
  { Var v; v.name = "bins de 10"; v.bw = 10; add(v); }
  { Var v; v.name = "K->pipi fijo a la fracción del MC"; v.kpi = 1; add(v); }
  { Var v; v.name = "sin K->pipi"; v.kpi = 2; add(v); }
  { Var v; v.name = "escala del mu +1 %"; v.scale = 1.01; add(v); }
  { Var v; v.name = "escala del mu -1 %"; v.scale = 0.99; add(v); }
  { Var v; v.name = "resolución del mu +2 MeV/c"; v.smear = 2; add(v); }
  { Var v; v.name = "BDT > 0,15 (gemelo 0,16)"; v.cut = cut - 0.04; add(v); }
  { Var v; v.name = "BDT > 0,23 (gemelo 0,24)"; v.cut = cut + 0.04; add(v); }
  const char* sn[2] = {piCut ? "pi (clase reconstruida)" : "e/mu/pi", "K"};
  printf("Sistemáticos de la medida B a nivel reconstruido (Y_reco = N_K/N_haz, PD/MC)\n");
  printf("MC = todo %s, PD = todo %s; BDT en dos mitades (%s > %.2f, gemelo %s > %.2f; %s)\n", xs, pdFile, weights, cut, weights2, cut2,
         kfoldRef[0] ? Form("mitad por clave de %s", kfoldRef) : "mitad por paridad de la entrada");
  for(int s = 0; s < 2; s++){
    printf("\n== haz %s: partículas con calidad MC %.0f / PD %.0f\n", sn[s], nBeam[0][s], nBeam[1][s]);
    printf("  %-34s %7s %7s %8s %8s %7s %9s %9s %9s %9s\n", "variante", "N_K", "error", "PD/MC", "verdad", "chi2/ndf", "cambio", "c. verdad", "sistem.", "cierre");
    Res r0{};
    for(size_t i = 0; i < vars.size(); i++){
      const Res r = measure(vars[i], s);
      if(i == 0)r0 = r;
      const double m = r.yPD/r.yMC, mt = r.yPDt/r.yMC, m0 = r0.yPD/r0.yMC, mt0 = r0.yPDt/r0.yMC;
      const double ch = 100*(m/m0 - 1), cht = 100*(mt/mt0 - 1);
      printf("  %-34s %7.1f %7.1f %8.3f %8.3f %4.0f/%-3d %+8.1f%% %+8.1f%% %+8.1f%% %+8.1f%%%s\n", vars[i].name.c_str(), r.nK, r.eK, m, mt, r.chi2, r.ndf,
             ch, cht, ch - cht, 100*(r.yPD/r.yPDt - 1), r.ok ? "" : "  (no convergió)");
    }
    printf("  (error estadístico del ajuste nominal: %.1f %%; 'cambio' = de PD/MC frente al nominal; 'c. verdad' = el mismo cambio en la verdad de los PD;\n"
           "   'sistem.' = cambio - c. verdad; 'cierre' = medida frente a la verdad de los PD en esa variante)\n", 100*r0.eK/r0.nK);
  }
  return 0;
}
