// Muestra de control INDEPENDIENTE para la fracción de mu de K sin la K reconstruida en su inicio (k_n == 0), 15-dic-2026.
// Motivo: a 3 GeV la pendiente de datos/MC con el umbral del BDT apunta a más K perdidas en datos, pero estimarlo en la propia
// muestra de la medida (haz de pi) no vale (usuario: no se corrige el MC con la muestra en la que se mide). Aquí: haz de K.
// En el MC la fracción sin K de los mu de K es la misma con haz de K y con haz de pi a cada momento (0,26/0,28 a 3 GeV,
// 0,39/0,40 a 6, 0,41/0,41 a 7), así que lo medido con el haz de K vale para la medida.
//
// Selección (sin el BDT ni variables de la K): slice y calidad del haz, preselección del mu (pop 0, nivel >= 1, chi2mu < 20),
// p de rango 150-400 MeV/c y, con cuts = 1, los cortes del lado del mu al 80 % de measB_kbeam_clean.C (cnn_michel > 0,03,
// dedx_stop > 3,35, ar_charge10 < 2990,6).
//   Haz de K. Datos: 3 GeV especie ambigua K/p de los Cherenkov (beam_species 3) + TOF en [95, 97,5] ns (protones a ~99,7;
//   pi a ~95,4, que se cuelan pero dan 13 veces menos mu de K por haz); 6 y 7 GeV beam_species 1. MC: especie true 1.
//   Plantilla del fondo (bkgMode 0): protones del haz, con los mismos cortes y el mismo subconjunto de k_n. Datos: 3 GeV
//   especie 3 con TOF en [98,5, 101,5]; 6 y 7 GeV especie 2. MC: especie true 2. Casi sin mu de K (MC: 2e-4 por haz).
//   bkgMode 1: fondo = exp(pol2) libre en cada subconjunto (sin plantilla).
// Ajuste: verosimilitud de Poisson binada (5 MeV/c), conjunta en los dos subconjuntos (k_n == 0 y k_n > 0):
//   mu_j(b) = S_j * señal(b; escala) + B_j * fondo_j(b). Señal: mu de K del MC del haz de K (los dos subconjuntos juntos),
//   alisada con un núcleo gaussiano de 2 MeV/c, con la escala del momento libre (común). f = S_0 / (S_0 + S_1).
// Cierre: el mismo ajuste sobre el MC del haz de K (fondo: protones del MC), frente a la verdad del MC.
//
//   cd claude/files/minitrees; root -l -b -q '$HL/test/phase2/measB_kbeam_kn.C+(3, 0, 1)'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TMath.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <vector>
#include <cstdio>
#include <cmath>

namespace kbkn {
const double PLO = 150, PHI = 400, BW = 5; const int NB = 50;
struct Cand { float p; int kn; bool sig; };

// lee los candidatos de un fichero con una condición del haz (cadena de TTree::Draw evaluada a mano con TTreeFormula sería
// lento de escribir: se usa Draw con el selector y se leen los arrays de salida).
std::vector<Cand> Read(TTree* t, const TString& beamSel, bool mc, int cuts){
  TString c = beamSel + "&&hasslice&&beam_quality_sce==1&&cand_pop==0&&cand_level>=1&&cand_chi2mu>=0&&cand_chi2mu<20"
              "&&cand_prange>=150&&cand_prange<400";
  if(cuts)c += "&&cand_cnn_michel>0.03&&cand_dedx_stop>3.35&&cand_ar_charge10<2990.6";
  t->SetEstimate(t->GetEntries() * 10);
  const Long64_t n = t->Draw(mc ? "cand_prange:cand_k_n:cand_truesignalmuon" : "cand_prange:cand_k_n:cand_k_n", c, "goff");
  std::vector<Cand> v(n);
  for(Long64_t i = 0; i < n; i++)v[i] = {(float)t->GetV1()[i], (int)t->GetV2()[i], mc && t->GetV3()[i] == 1};
  return v;
}
void Hist(const std::vector<Cand>& v, int kn, std::vector<double>& h){   // kn: 0 -> k_n == 0, 1 -> k_n > 0
  h.assign(NB, 0);
  for(auto& c : v)if((c.kn == 0) == (kn == 0)){ int b = (int)((c.p - PLO) / BW); if(b >= 0 && b < NB)h[b]++; }
}
// plantilla de la señal alisada con escala s: cada mu de K del MC es una gaussiana de anchura 2 MeV/c en p*s
void SigTpl(const std::vector<float>& ps, double s, std::vector<double>& h){
  h.assign(NB, 0); const double w = 2.0;
  for(float p0 : ps){ const double p = p0 * s;
    for(int b = 0; b < NB; b++){ const double lo = PLO + b * BW, hi = lo + BW;
      if(hi < p - 5 * w || lo > p + 5 * w)continue;
      h[b] += 0.5 * (TMath::Erf((hi - p) / (sqrt(2.) * w)) - TMath::Erf((lo - p) / (sqrt(2.) * w))); } }
  double s0 = 0; for(double x : h)s0 += x; if(s0 > 0)for(double& x : h)x /= s0;
}
struct Res { double f, ef, S0, S1, eS0, eS1, scale, chi2; int ndf; bool ok; std::vector<double> sig[2], bkg[2]; };

// ajuste conjunto de los dos subconjuntos
Res Fit(const std::vector<double> H[2], const std::vector<float>& sigP, const std::vector<double> Bt[2], int bkgMode){
  std::vector<double> Bn[2];
  for(int j = 0; j < 2; j++){ Bn[j] = Bt[j]; double s = 0; for(double x : Bn[j])s += x; if(s > 0)for(double& x : Bn[j])x /= s; }
  // parámetros: S0, S1, B0, B1, escala, (modo 1: a0, b0, a1, b1 de exp(a u + b u^2), u en [-1, 1])
  const int np = bkgMode == 1 ? 9 : 5;
  std::vector<double> st; double lastS = -1;
  auto model = [&](const double* x, int j, std::vector<double>& m){
    if(x[4] != lastS){ SigTpl(sigP, x[4], st); lastS = x[4]; }
    std::vector<double> bk(NB);
    if(bkgMode == 1){ double s = 0; for(int b = 0; b < NB; b++){ double u = -1 + 2 * (b + 0.5) / NB; bk[b] = exp(x[5 + 2 * j] * u + x[6 + 2 * j] * u * u); s += bk[b]; } for(double& y : bk)y /= s; }
    else bk = Bn[j];
    m.resize(NB); for(int b = 0; b < NB; b++)m[b] = x[j] * st[b] + x[2 + j] * bk[b];
  };
  auto nll = [&](const double* x){
    double L = 0; std::vector<double> m;
    for(int j = 0; j < 2; j++){ model(x, j, m);
      for(int b = 0; b < NB; b++){ const double mu = std::max(m[b], 1e-9); L += mu - H[j][b] * log(mu); } }
    return L;
  };
  ROOT::Math::Minimizer* mn = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  ROOT::Math::Functor fn(nll, np); mn->SetFunction(fn); mn->SetPrintLevel(-1); mn->SetStrategy(1); mn->SetErrorDef(0.5);
  double n0 = 0, n1 = 0; for(int b = 0; b < NB; b++){ n0 += H[0][b]; n1 += H[1][b]; }
  mn->SetLowerLimitedVariable(0, "S0", 0.1 * n0, 1, 0); mn->SetLowerLimitedVariable(1, "S1", 0.2 * n1, 1, 0);
  mn->SetLowerLimitedVariable(2, "B0", 0.9 * n0, 1, 0); mn->SetLowerLimitedVariable(3, "B1", 0.8 * n1, 1, 0);
  mn->SetLimitedVariable(4, "scale", 1.0, 0.002, 0.95, 1.05);
  if(bkgMode == 1)for(int k = 5; k < 9; k++)mn->SetVariable(k, Form("c%d", k), 0, 0.1);
  Res r{}; r.ok = mn->Minimize(); mn->Hesse();
  const double* x = mn->X();
  r.S0 = x[0]; r.S1 = x[1]; r.eS0 = mn->Errors()[0]; r.eS1 = mn->Errors()[1]; r.scale = x[4];
  const double S = r.S0 + r.S1; r.f = r.S0 / S;
  // error de f con la covarianza de S0 y S1
  const double c00 = mn->CovMatrix(0, 0), c11 = mn->CovMatrix(1, 1), c01 = mn->CovMatrix(0, 1);
  const double d0 = r.S1 / (S * S), d1 = -r.S0 / (S * S);
  r.ef = sqrt(std::max(0., d0 * d0 * c00 + d1 * d1 * c11 + 2 * d0 * d1 * c01));
  // chi2 de Pearson con los intervalos de > 0 entradas esperadas
  std::vector<double> m; r.chi2 = 0; int nb = 0;
  for(int j = 0; j < 2; j++){ model(x, j, m); for(int b = 0; b < NB; b++)if(m[b] > 0.5){ r.chi2 += pow(H[j][b] - m[b], 2) / m[b]; nb++; }
    r.sig[j].resize(NB); r.bkg[j].resize(NB); for(int b = 0; b < NB; b++){ r.sig[j][b] = x[j] * st[b]; r.bkg[j][b] = m[b] - r.sig[j][b]; } }
  r.ndf = nb - np;
  delete mn; return r;
}
}

int measB_kbeam_kn(int pBeam = 3, int bkgMode = 0, int cuts = 1, const char* outRoot = ""){
  using namespace kbkn;
  const char* mcF = pBeam == 3 ? "mc/xs_3GeV_v100to102_d01l.root" : pBeam == 6 ? "mc/xs_v100to109d01l.root" : "mc/xs_7GeV_d01l.root";
  const TString dF = Form("data/xs_data_%dGeV_d01k.root", pBeam);
  const TString dK = pBeam == 3 ? "beam_species==3&&beam_tof>95&&beam_tof<97.5" : "beam_species==1";
  const TString dP = pBeam == 3 ? "beam_species==3&&beam_tof>98.5&&beam_tof<101.5" : "beam_species==2";
  TFile fm(mcF), fd(dF); TTree* tm = (TTree*)fm.Get("ana"); TTree* td = (TTree*)fd.Get("ana");
  if(!tm || !td){ printf("ERROR: no se abren %s o %s\n", mcF, dF.Data()); return 1; }
  printf("==== Haz de K, %d GeV: fracción de mu de K sin K reconstruida (k_n == 0). MC %s, datos %s; fondo %s; cortes del mu %s\n",
         pBeam, mcF, dF.Data(), bkgMode == 1 ? "exp(pol2) libre" : "protones del haz", cuts ? "sí (80 %)" : "no");
  auto mK = Read(tm, "beam_truespecies==1", true, cuts), mP = Read(tm, "beam_truespecies==2", true, cuts);
  auto mPi = Read(tm, "beam_truespecies==0", true, cuts);
  auto dKc = Read(td, dK, false, cuts), dPc = Read(td, dP, false, cuts);
  std::vector<float> sigP; double t0 = 0, t1 = 0, w0 = 0, w1 = 0;
  for(auto& c : mK)if(c.sig){ sigP.push_back(c.p); if(c.p > 220 && c.p < 245){ (c.kn == 0 ? t0 : t1)++; } }
  for(auto& c : mPi)if(c.sig && c.p > 220 && c.p < 245)(c.kn == 0 ? w0 : w1)++;
  const double fTrue = t0 / (t0 + t1), fPi = w0 / (w0 + w1);
  printf("  MC (verdad, mu de K en 220-245): haz de K f = %.3f +- %.3f (%.0f); haz de pi f = %.3f +- %.3f (%.0f)\n",
         fTrue, sqrt(fTrue * (1 - fTrue) / (t0 + t1)), t0 + t1, fPi, sqrt(fPi * (1 - fPi) / (w0 + w1)), w0 + w1);
  // f de toda la señal del haz de K en 150-400 (lo que mide el ajuste)
  double a0 = 0, a1 = 0; for(auto& c : mK)if(c.sig)(c.kn == 0 ? a0 : a1)++;
  const double fTrueAll = a0 / (a0 + a1);
  printf("  MC (verdad, toda la señal del haz de K en 150-400): f = %.3f (%.0f mu de K)\n", fTrueAll, a0 + a1);
  printf("  candidatos: datos K %zu, datos p %zu | MC K %zu (señal %zu), MC p %zu\n", dKc.size(), dPc.size(), mK.size(), sigP.size(), mP.size());
  std::vector<double> H[2], B[2];
  // cierre en el MC
  for(int j = 0; j < 2; j++){ Hist(mK, j, H[j]); Hist(mP, j, B[j]); }
  Res rm = Fit(H, sigP, B, bkgMode);
  printf("  CIERRE (MC haz de K, fondo = protones del MC): S0 %.1f +- %.1f, S1 %.1f +- %.1f, escala %.4f, chi2/ndf %.1f/%d -> f = %.3f +- %.3f (verdad %.3f; pull %+.2f)\n",
         rm.S0, rm.eS0, rm.S1, rm.eS1, rm.scale, rm.chi2, rm.ndf, rm.f, rm.ef, fTrueAll, (rm.f - fTrueAll) / rm.ef);
  printf("     S0 + S1 = %.1f frente a %.0f mu de K true\n", rm.S0 + rm.S1, a0 + a1);
  for(int j = 0; j < 2; j++){ Hist(dKc, j, H[j]); Hist(dPc, j, B[j]); }
  Res rd = Fit(H, sigP, B, bkgMode);
  if(outRoot[0]){ TFile fo(outRoot, "RECREATE");   // histogramas del ajuste de los datos (para las figuras)
    for(int j = 0; j < 2; j++){ TH1D hd(Form("data_kn%d", j), "", NB, PLO, PHI), hs(Form("sig_kn%d", j), "", NB, PLO, PHI), hb(Form("bkg_kn%d", j), "", NB, PLO, PHI);
      for(int b = 0; b < NB; b++){ hd.SetBinContent(b + 1, H[j][b]); hd.SetBinError(b + 1, sqrt(H[j][b])); hs.SetBinContent(b + 1, rd.sig[j][b]); hb.SetBinContent(b + 1, rd.bkg[j][b]); }
      hd.Write(); hs.Write(); hb.Write(); }
    fo.Close(); }
  printf("  DATOS: S0 %.1f +- %.1f, S1 %.1f +- %.1f, escala %.4f, chi2/ndf %.1f/%d -> f = %.3f +- %.3f\n",
         rd.S0, rd.eS0, rd.S1, rd.eS1, rd.scale, rd.chi2, rd.ndf, rd.f, rd.ef);
  printf("  RESULTADO %d GeV: f datos %.3f +- %.3f, MC %.3f -> datos - MC = %+.3f +- %.3f (%+.1f sigmas)\n", pBeam, rd.f, rd.ef,
         fTrueAll, rd.f - fTrueAll, rd.ef, (rd.f - fTrueAll) / rd.ef);
  return 0;
}
