// Eficiencia del BDT de B con el haz de K como muestra de control INDEPENDIENTE (16-dic-2026): datos frente a MC.
// Entrada: volcado de measB_data.C con MEASB_KDUMP (árbol kpre: candidatos de los haces de K, c = 1, y de protones, c = 2,
// con la preselección de B y el margen m del BDT sobre su corte; side 0 MC, 1 datos).
// Método: ajuste de Poisson binado del p de rango (150-400, 5 MeV/c) antes del BDT y tras m > d: señal = mu de K del MC del
// haz de K (alisados, escala libre común a los dos ajustes de cada muestra), fondo = candidatos del haz de protones de la
// misma muestra (datos para datos, MC para MC) con el mismo corte (bkgMode 0) o exp(pol2) libre (bkgMode 1).
// eps = S(m > d) / S(antes). El mismo procedimiento en el MC da la referencia (y su cierre frente a la verdad).
// cuts = 1: además, los cortes del lado del mu al 80 % antes del BDT (cnn_michel > 0,03, dedx_stop > 3,35,
// ar_charge10 < 2990,6): eficiencia del BDT sobre esa muestra, más pura.
// Comprobación previa en el MC (verdad): eficiencia del BDT para los mu de K del haz de K y del haz de pi (si se usa candFile,
// el volcado MEASB_CANDOUT del haz de pi, árbol pre).
//   cd claude/files/minitrees; root -l -b -q '$HL/test/phase2/measB_kbeam_eff.C+("mc/toys/measB_kdump_3GeV_d01lw.root", 0, 0)'
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <vector>
#include <cstdio>
#include <cmath>
#include <sstream>

namespace kbe {
const double PLO = 150, BW = 5; const int NB = 50;
struct C { int side, c, kn, sig; float p, m, cn, ds, ar; };
void SigTpl(const std::vector<float>& ps, double s, std::vector<double>& h){
  h.assign(NB, 0); const double w = 2.0;
  for(float p0 : ps){ const double p = p0 * s;
    for(int b = 0; b < NB; b++){ const double lo = PLO + b * BW, hi = lo + BW; if(hi < p - 5 * w || lo > p + 5 * w)continue;
      h[b] += 0.5 * (TMath::Erf((hi - p) / (sqrt(2.) * w)) - TMath::Erf((lo - p) / (sqrt(2.) * w))); } }
  double s0 = 0; for(double x : h)s0 += x; if(s0 > 0)for(double& x : h)x /= s0;
}
struct R { double S[2], eS[2], eps, eeps, scale, chi2; int ndf; };
// ajuste conjunto de dos espectros (0: antes del BDT, 1: después) con escala común. El error de eps toma S(después) como
// subconjunto de S(antes): con S0 = Sp + Sf (pasan, fallan) se ajusta en la parametrización (Sp, Sf) para que eps = Sp/(Sp+Sf)
// tenga la covarianza correcta: espectro 0 = pasan + fallan, espectro 1 = pasan. El fondo de "antes" y "después" es libre.
R Fit(const std::vector<double> H[2], const std::vector<float>& sigP, const std::vector<double> Bt[2], int bkgMode){
  std::vector<double> Bn[2];
  for(int j = 0; j < 2; j++){ Bn[j] = Bt[j]; double s = 0; for(double x : Bn[j])s += x; if(s > 0)for(double& x : Bn[j])x /= s; }
  const int np = bkgMode == 1 ? 9 : 5;
  std::vector<double> st; double lastS = -1;
  auto model = [&](const double* x, int j, std::vector<double>& m){
    if(x[4] != lastS){ SigTpl(sigP, x[4], st); lastS = x[4]; }
    std::vector<double> bk(NB);
    if(bkgMode == 1){ double s = 0; for(int b = 0; b < NB; b++){ double u = -1 + 2 * (b + 0.5) / NB; bk[b] = exp(x[5 + 2 * j] * u + x[6 + 2 * j] * u * u); s += bk[b]; } for(double& y : bk)y /= s; }
    else bk = Bn[j];
    const double S = j == 0 ? x[0] + x[1] : x[0];
    m.resize(NB); for(int b = 0; b < NB; b++)m[b] = S * st[b] + x[2 + j] * bk[b];
  };
  auto nll = [&](const double* x){ double L = 0; std::vector<double> m;
    for(int j = 0; j < 2; j++){ model(x, j, m); for(int b = 0; b < NB; b++){ const double mu = std::max(m[b], 1e-9); L += mu - H[j][b] * log(mu); } }
    return L; };
  ROOT::Math::Minimizer* mn = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  ROOT::Math::Functor fn(nll, np); mn->SetFunction(fn); mn->SetPrintLevel(-1); mn->SetStrategy(1); mn->SetErrorDef(0.5);
  double n0 = 0, n1 = 0; for(int b = 0; b < NB; b++){ n0 += H[0][b]; n1 += H[1][b]; }
  mn->SetLowerLimitedVariable(0, "Spass", 0.3 * n1, 1, 0); mn->SetLowerLimitedVariable(1, "Sfail", 0.05 * n0, 1, 0);
  mn->SetLowerLimitedVariable(2, "B0", 0.9 * n0, 1, 0); mn->SetLowerLimitedVariable(3, "B1", 0.7 * n1, 1, 0);
  mn->SetLimitedVariable(4, "scale", 1.0, 0.002, 0.95, 1.05);
  if(bkgMode == 1)for(int k = 5; k < 9; k++)mn->SetVariable(k, Form("c%d", k), 0, 0.1);
  mn->Minimize(); mn->Hesse();
  const double* x = mn->X(); R r{};
  const double sp = x[0], sf = x[1], S = sp + sf;
  r.S[0] = S; r.S[1] = sp; r.eS[1] = mn->Errors()[0];
  const double c00 = mn->CovMatrix(0, 0), c11 = mn->CovMatrix(1, 1), c01 = mn->CovMatrix(0, 1);
  r.eS[0] = sqrt(std::max(0., c00 + c11 + 2 * c01));
  r.eps = sp / S; const double d0 = sf / (S * S), d1 = -sp / (S * S);
  r.eeps = sqrt(std::max(0., d0 * d0 * c00 + d1 * d1 * c11 + 2 * d0 * d1 * c01)); r.scale = x[4];
  std::vector<double> m; r.chi2 = 0; int nb = 0;
  for(int j = 0; j < 2; j++){ model(x, j, m); for(int b = 0; b < NB; b++)if(m[b] > 0.5){ r.chi2 += pow(H[j][b] - m[b], 2) / m[b]; nb++; } }
  r.ndf = nb - np; delete mn; return r;
}
}

int measB_kbeam_eff(const char* kdump, int bkgMode = 0, int cuts = 0, const char* shifts = "-0.13,0,0.10,0.17", const char* candFile = ""){
  using namespace kbe;
  TFile f(kdump); TTree* t = (TTree*)f.Get("kpre");
  if(!t){ printf("ERROR: sin kpre en %s\n", kdump); return 1; }
  C c{}; t->SetBranchAddress("side", &c.side); t->SetBranchAddress("c", &c.c); t->SetBranchAddress("k_n", &c.kn); t->SetBranchAddress("sig", &c.sig);
  t->SetBranchAddress("p", &c.p); t->SetBranchAddress("m", &c.m); t->SetBranchAddress("cnn_michel", &c.cn); t->SetBranchAddress("dedx_stop", &c.ds);
  t->SetBranchAddress("ar_charge10", &c.ar);
  std::vector<C> v; for(Long64_t i = 0; i < t->GetEntries(); i++){ t->GetEntry(i);
    if(cuts && !(c.cn > 0.03 && c.ds > 3.35 && c.ar < 2990.6))continue; v.push_back(c); }
  std::vector<double> ds; { std::stringstream ss(shifts); std::string x; while(std::getline(ss, x, ','))ds.push_back(atof(x.c_str())); }
  printf("==== Eficiencia del BDT con el haz de K: %s; fondo %s; cortes del mu antes del BDT: %s\n", kdump,
         bkgMode == 1 ? "exp(pol2) libre" : "haz de protones de la misma muestra", cuts ? "sí (80 %)" : "no");
  std::vector<float> sigP;
  for(auto& x : v)if(x.side == 0 && x.c == 1 && x.sig == 1)sigP.push_back(x.p);
  // verdad del MC: eficiencia del BDT de los mu de K del haz de K (y del haz de pi si hay candFile)
  printf("  MC, verdad (mu de K del haz de K en 150-400: %zu; en 220-245):", sigP.size());
  for(double d : ds){ double a = 0, b = 0; for(auto& x : v)if(x.side == 0 && x.c == 1 && x.sig == 1 && x.p > 220 && x.p < 245){ a++; if(x.m > d)b++; }
    printf("  d %+.2f: %.3f", d, b / a); }
  printf("\n");
  if(candFile[0]){ TFile fc(candFile); TTree* tp = (TTree*)fc.Get("pre");
    if(tp){ printf("  MC, verdad, haz de pi (%s, 220-245):", candFile);
      for(double d : ds){ const double a = tp->GetEntries("side==0&&c==0&&p>220&&p<245"), b = tp->GetEntries(Form("side==0&&c==0&&p>220&&p<245&&m>%f", d));
        printf("  d %+.2f: %.3f", d, b / a); } printf("\n"); } }
  auto H = [&](int side, int cls, double d, bool after, std::vector<double>& h){ h.assign(NB, 0);
    for(auto& x : v){ if(x.side != side || x.c != cls || (after && x.m <= d))continue; const int b = (int)((x.p - PLO) / BW); if(b >= 0 && b < NB)h[b]++; } };
  printf("  %-6s %-34s %-34s %s\n", "d", "MC: eps (ajuste) [verdad, todo 150-400]", "datos: eps (ajuste)", "datos/MC");
  for(double d : ds){
    R r[2];
    for(int side = 0; side < 2; side++){ std::vector<double> h[2], b[2];
      H(side, 1, d, false, h[0]); H(side, 1, d, true, h[1]); H(side, 2, d, false, b[0]); H(side, 2, d, true, b[1]);
      r[side] = Fit(h, sigP, b, bkgMode); }
    double a = 0, bb = 0; for(auto& x : v)if(x.side == 0 && x.c == 1 && x.sig == 1){ a++; if(x.m > d)bb++; }
    const double rat = r[1].eps / r[0].eps, erat = rat * sqrt(pow(r[1].eeps / r[1].eps, 2) + pow(r[0].eeps / r[0].eps, 2));
    printf("  %+.2f   %.3f +- %.3f [%.3f] (S %.0f, chi2 %.0f/%d)   %.3f +- %.3f (S %.0f, escala %.4f, chi2 %.0f/%d)   %.3f +- %.3f\n",
           d, r[0].eps, r[0].eeps, bb / a, r[0].S[0], r[0].chi2, r[0].ndf, r[1].eps, r[1].eeps, r[1].S[0], r[1].scale, r[1].chi2, r[1].ndf, rat, erat);
  }
  return 0;
}
