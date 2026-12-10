// Factor de conversión del dE/dx datos/MC en función del dE/dx del hit y del ángulo de la traza (9-dic-2026), con protones
// secundarios que paran (método de la charla del 15-nov-2023, págs. 16-19).
//
// Idea: en cada rodaja de rango residual desde la parada (rr), un protón que para tiene el mismo dE/dx verdadero en datos y en
// MC. La MPV del dE/dx de los hits de la rodaja (ajuste Landau⊗Gauss) da r = MPV_datos/MPV_MC, que se escribe en función de
// la MPV del MC: r(dE/dx, ángulo). El rr solo sirve para emparejar datos y MC en la calibración; el factor final no depende
// de él y vale para cualquier traza (decisión del usuario).
//
// Entradas: los volcados de dump_stopping_hits.C (hits del plano de colección, selección de stopping_protons.C) y, para la
// dirección y lo recta que es la traza, el árbol xs del mismo análisis (los volcados del 8-dic no llevan la posición de los
// hits): se empareja cada traza con su candidato por (run, subrun, evt, longitud, z de inicio y de parada). Dirección =
// parada - inicio (con SCE). Trazas rectas: cand_hseg_max (mayor ángulo entre segmentos de 3 cm) < hsegMax grados.
// Ángulos (0-90 grados): theta_XZ = atan(|dx|/|dz|) (respuesta de los hilos de colección), theta_YZ = atan(|dy|/|dz|),
// alpha = ángulo con el campo de deriva (eje x): acos(|dx|) (recombinación elipsoidal).
//
//   root -l -b -q 'test/phase2/stopping_protons_angle.C+("data/prot_data_6GeV.root", "data/xs_data_6GeV_p00_d01i.root",
//       "mc/prot_mc_v100.root", "mc/xs_v100d01_d01h.root", "figs_stopping_protons/angle", 3.0, 10.)'
#include "TFile.h"
#include "TChain.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "TRandom3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace spa {
  // Landau⊗Gauss (tutorial langaus de ROOT): par[0] anchura de la Landau, par[1] MPV de la Landau, par[2] área, par[3] sigma
  double langaufun(double* x, double* par){
    const double invsq2pi = 0.3989422804014, mpshift = -0.22278298;
    const double np = 100.0, sc = 5.0;
    const double mpc = par[1] - mpshift*par[0];
    const double xlow = x[0] - sc*par[3], xupp = x[0] + sc*par[3], step = (xupp - xlow)/np;
    double sum = 0;
    for(double i = 1.0; i <= np/2; i++){
      double xx = xlow + (i - .5)*step; double fland = TMath::Landau(xx, mpc, par[0])/par[0]; sum += fland*TMath::Gaus(x[0], xx, par[3]);
      xx = xupp - (i - .5)*step; fland = TMath::Landau(xx, mpc, par[0])/par[0]; sum += fland*TMath::Gaus(x[0], xx, par[3]);
    }
    return par[2]*step*sum*invsq2pi/par[3];
  }

  // Ajuste Landau⊗Gauss de un histograma de dE/dx (9-dic, tras la nota técnica de la tesis, cap. 3: el parámetro de
  // posición de la Landau de ROOT no es su MPV, y el máximo de la convolución tampoco: depende de sigma_G). Con la
  // parametrización del tutorial langaus, par[1] ES la MPV de la Landau (mpc = par[1] + 0,22278 par[0]); se guardan por
  // separado la MPV de la Landau (escala), sigma_L (anchura de la Landau), sigma_G (resolución), y el pico y la FWHM de la
  // convolución (la FWHM no sufre la degeneración entre las dos anchuras).
  struct LG { bool ok = false; double mpvL = -1, empvL = 0, sL = 0, esL = 0, sG = 0, esG = 0, peak = -1, fwhm = 0, chi2ndf = 0, fbkg = 0; };
  bool gTwoComp = false;   // ajuste de dos componentes (señal + bulto de la izquierda)
  // Variable de los histogramas (9-dic): 0 = dE/dx (MeV/cm); 1 = carga en electrones, dQ/dx / C_cal en unidades de 10 ke/cm,
  // con la C_cal de la reconstrucción de cada muestra (calorimetry_pdune.fcl, plano 2: datos 1,038e-3, MC 1,0156e-3; comprobado
  // hit a hit con dqdx_closure.C). La carga de datos no lleva RecombinationDataCorrection (solo toca el dE/dx). La selección
  // (etiqueta de media truncada y de Bragg) sigue con el dE/dx.
  int gVar = 0;
  // 10-dic: cortes en |x| de la parada (datos y MC) y por run (solo datos), para medir r_Q por periodo y frente a la deriva
  double gXAbsLo = -1, gXAbsHi = 1e9; int gRunSel = -1; TString gLabel = "6 GeV";
  const double kCcalData = 1.038e-3, kCcalMC = 1.0156e-3;
  double gLo2 = 0.3;       // límite inferior del ajuste de dos componentes, en unidades del máximo
  double langaufun2(double* x, double* par){ return langaufun(x, par) + langaufun(x, par + 4); }
  double gLo = 0.7, gHi = 2.5;   // rango del ajuste, en unidades del máximo del histograma
  LG FitLG(TH1D* h, int minEntries = 300){
    LG r;
    if(h->GetEntries() < minEntries)return r;
    const double mode = h->GetBinCenter(h->GetMaximumBin());
    const double lo = std::max(h->GetXaxis()->GetXmin(), gLo*mode), hi = std::min(h->GetXaxis()->GetXmax(), gHi*mode);
    TF1 f(Form("lg_%s", h->GetName()), langaufun, lo, hi, 4);
    f.SetParameters(0.06*mode, mode, h->Integral("width"), 0.08*mode);
    f.SetParLimits(0, 0.005*mode, 0.5*mode); f.SetParLimits(1, 0.5*mode, 1.5*mode); f.SetParLimits(3, 0.005*mode, 0.6*mode);
    f.SetNpx(1000);
    if(h->Fit(&f, "QRN0") != 0)return r;
    double par[4]; for(int i = 0; i < 4; i++)par[i] = f.GetParameter(i);
    double err[4]; for(int i = 0; i < 4; i++)err[i] = f.GetParError(i);
    r.chi2ndf = f.GetNDF() > 0 ? f.GetChisquare()/f.GetNDF() : 0;
    if(gTwoComp){
      // señal + bulto de la izquierda (protones que interaccionan y otras partículas: rr equivocado), otra Landau⊗Gauss con
      // la MPV por debajo del pico de la señal; rango más amplio por abajo para verlo
      const double lo2 = std::max(h->GetXaxis()->GetXmin(), gLo2*mode);
      TF1 f2(Form("lg2_%s", h->GetName()), langaufun2, lo2, hi, 8);
      f2.SetParameters(par[0], par[1], par[2], par[3], 0.1*mode, 0.6*mode, 0.15*par[2], 0.15*mode);
      f2.SetParLimits(0, 0.005*mode, 0.5*mode); f2.SetParLimits(1, 0.5*mode, 1.5*mode); f2.SetParLimits(3, 0.005*mode, 0.6*mode);
      f2.SetParLimits(4, 0.01*mode, 0.6*mode); f2.SetParLimits(5, 0.25*mode, 0.85*mode); f2.SetParLimits(6, 0, par[2]); f2.SetParLimits(7, 0.02*mode, 0.6*mode);
      f2.SetNpx(1000);
      if(h->Fit(&f2, "QRN0") != 0)return r;
      for(int i = 0; i < 4; i++){ par[i] = f2.GetParameter(i); err[i] = f2.GetParError(i); }
      r.chi2ndf = f2.GetNDF() > 0 ? f2.GetChisquare()/f2.GetNDF() : 0;
      r.fbkg = f2.GetParameter(6)/(f2.GetParameter(2) + f2.GetParameter(6));
    }
    r.ok = true;
    r.sL = par[0]; r.esL = err[0]; r.mpvL = par[1]; r.empvL = err[1]; r.sG = par[3]; r.esG = err[3];
    // pico y FWHM de la señal sola
    TF1 fs(Form("lgs_%s", h->GetName()), langaufun, 0.3*mode, 4*mode, 4); fs.SetParameters(par); fs.SetNpx(2000);
    r.peak = fs.GetMaximumX(0.3*mode, 4*mode);
    const double ymax = fs.Eval(r.peak);
    const double x1 = fs.GetX(0.5*ymax, 0.3*mode, r.peak), x2 = fs.GetX(0.5*ymax, r.peak, 4*mode);
    r.fwhm = x2 - x1;
    return r;
  }

  // rodajas de rr (cm): el primer cm fuera (el último hit no es fiable)
  const std::vector<double> kRR = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30};
  const int kNA = 3;                                    // tipos de ángulo
  const char* kAName[kNA] = {"thetaXZ", "thetaYZ", "alphaE"};
  const char* kATitle[kNA] = {"#theta_{XZ}", "#theta_{YZ}", "angle to E field"};
  const std::vector<double> kAB = {0, 15, 30, 45, 60, 90};   // intervalos de ángulo (grados)

  struct Key { int run, sub, evt, l10; bool operator<(const Key& o) const { return std::tie(run, sub, evt, l10) < std::tie(o.run, o.sub, o.evt, o.l10); } };
  struct Geo { float zs, zp, dir[3], hseg, ps[3], pp[3]; };

  TChain* MakeChain(const char* files, const char* tree){
    TChain* c = new TChain(tree); TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)c->Add(((TObjString*)fl->At(i))->GetString());
    delete fl; return c; }

  // candidatos del árbol xs indexados por evento y longitud (décimas de mm)
  std::multimap<Key, Geo> LoadXS(const char* file){
    std::multimap<Key, Geo> m;
    TChain* t = MakeChain(file, "ana");   // lista separada por comas
    const int N = 1000; Int_t run, sub, evt, nc; Float_t len[N], st[N][3], sp[N][3], hs[N];
    t->SetBranchStatus("*", 0);
    for(const char* b : {"run", "subrun", "evt", "ncand", "cand_length", "cand_start", "cand_stop", "cand_hseg_max"})t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt); t->SetBranchAddress("ncand", &nc);
    t->SetBranchAddress("cand_length", len); t->SetBranchAddress("cand_start", st); t->SetBranchAddress("cand_stop", sp); t->SetBranchAddress("cand_hseg_max", hs);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      for(int j = 0; j < std::min(nc, N); j++){
        Geo g; g.zs = st[j][2]; g.zp = sp[j][2]; g.hseg = hs[j]; for(int k = 0; k < 3; k++){ g.ps[k] = st[j][k]; g.pp[k] = sp[j][k]; }
        double d[3], n = 0; for(int k = 0; k < 3; k++){ d[k] = sp[j][k] - st[j][k]; n += d[k]*d[k]; }
        n = std::sqrt(n); if(n <= 0)continue;
        for(int k = 0; k < 3; k++)g.dir[k] = d[k]/n;
        m.insert({{run, sub, evt, (int)std::lround(len[j]*100)}, g});
      }
    }
    printf("%s: %zu candidatos\n", file, m.size());
    return m;
  }

  struct Sample {
    std::vector<TH1D*> h[kNA][5][32];   // [tipo de ángulo][intervalo][rodaja] -> histograma de dE/dx (vector de 1)
    TH1D* hHseg; TH1D* hAng[kNA];
    long nSel = 0, nMatch = 0, nStraight = 0, nTrueP = 0, nXRun = 0;
    struct Trk { int ib; int run = 0; float stop[3] = {0, 0, 0}, mid[3] = {0, 0, 0}; std::vector<std::pair<float,float>> h; };   // theta_XZ y (rr, dE/dx corregido) de cada hit
    std::vector<Trk> trk;
  };

  // Descomposición de la anchura relativa del dE/dx en una parte coherente por traza y otra por hit (9-dic): u = dE/dx /
  // mediana(rr) - 1 con la mediana de la propia muestra y del propio intervalo de theta_XZ (la escala y su dependencia con el
  // ángulo se cancelan: solo anchuras); |u| < 0,5. Coherente = covarianza entre las medias de las dos mitades de la traza (en rr:
  // primera y segunda mitad, que no comparten hits vecinos); por hit = varianza total - coherente.
  // Media de u por traza (rr 3-30 cm, medianas por intervalo de theta_XZ y rodaja de 0,5 cm de la propia muestra) frente a la
  // posición (x, y, z del punto medio y |x| de la parada) y el run: ¿de dónde viene la parte coherente?
  void TrackMeans(const Sample& s, std::vector<double>& um, std::vector<const Sample::Trk*>& tp){
    const double r0 = 3, r1 = 30; const int NB = int((r1 - r0)/0.5);
    std::vector<std::vector<float>> v(NB*5);
    for(const auto& t : s.trk)for(const auto& x : t.h)if(x.first >= r0 && x.first < r1)v[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))].push_back(x.second);
    std::vector<double> med(NB*5, -1);
    for(size_t i = 0; i < v.size(); i++)if(v[i].size() > 20){ std::sort(v[i].begin(), v[i].end()); med[i] = v[i][v[i].size()/2]; }
    for(const auto& t : s.trk){ double su = 0; int n = 0;
      for(const auto& x : t.h){ if(x.first < r0 || x.first >= r1)continue; const double m = med[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))];
        if(m <= 0)continue; const double y = x.second/m - 1; if(std::fabs(y) < 0.5){ su += y; n++; } }
      if(n >= 8){ um.push_back(su/n); tp.push_back(&t); } }
  }
  void PrintVsPos(const Sample& sd, const Sample& sm){
    std::vector<double> ud, umc; std::vector<const Sample::Trk*> td, tm;
    TrackMeans(sd, ud, td); TrackMeans(sm, umc, tm);
    auto rms = [](const std::vector<double>& u){ double a = 0, b = 0; for(double x : u){ a += x; b += x*x; } a /= u.size(); return std::sqrt(b/u.size() - a*a); };
    printf("\nMedia de u por traza (rr 3-30): RMS datos %.4f, MC %.4f (trazas %zu / %zu)\n", rms(ud), rms(umc), ud.size(), umc.size());
    const char* qn[7] = {"x medio (cm)", "|x| de la parada (cm)", "y medio (cm)", "z medio (cm)", "run", "theta_YZ (grados)", "theta_XZ (grados)"};
    for(int q = 0; q < 7; q++){
      std::vector<double> e;
      if(q == 0)e = {-360, -300, -240, -180, -120, -60, 0, 60, 120, 180, 240, 300, 360};
      else if(q == 1)e = {0, 40, 80, 120, 160, 200, 240, 280, 320, 360};
      else if(q == 2)e = {0, 100, 200, 300, 400, 500, 600};
      else if(q == 3)e = {0, 100, 200, 300, 400, 500, 600, 700};
      else if(q >= 5)e = {0, 10, 20, 30, 40, 50, 60, 70, 80, 90};
      else { std::vector<int> r; for(auto t : td)r.push_back(t->run); std::sort(r.begin(), r.end()); r.erase(std::unique(r.begin(), r.end()), r.end());
             for(int x : r)e.push_back(x - 0.5); if(!r.empty())e.push_back(r.back() + 0.5); }
      printf("  frente a %s:   intervalo | datos <u> +- err (n) | MC <u> +- err (n) | datos - MC\n", qn[q]);
      auto Ang = [](const Sample::Trk* t, int c){ const double d[3] = {t->stop[0] - t->mid[0], t->stop[1] - t->mid[1], t->stop[2] - t->mid[2]};
        return std::atan2(std::fabs(d[c]), std::fabs(d[2]))*TMath::RadToDeg(); };
      auto Val = [&](const Sample::Trk* t){ return q == 5 ? Ang(t, 1) : q == 6 ? Ang(t, 0) : q == 0 ? t->mid[0] : q == 1 ? std::fabs(t->stop[0]) : q == 2 ? t->mid[1] : q == 3 ? t->mid[2] : double(t->run); };
      for(size_t b = 0; b + 1 < e.size(); b++){
        double S[2] = {0, 0}, S2[2] = {0, 0}; long N[2] = {0, 0};
        for(int k = 0; k < 2; k++){ const auto& u = k ? umc : ud; const auto& tt = k ? tm : td;
          for(size_t i = 0; i < u.size(); i++){ const double x = Val(tt[i]); if(x >= e[b] && x < e[b+1]){ S[k] += u[i]; S2[k] += u[i]*u[i]; N[k]++; } } }
        if(N[0] < 20 && (q == 4 || N[1] < 20))continue;
        double m[2], er[2]; for(int k = 0; k < 2; k++){ m[k] = N[k] ? S[k]/N[k] : 0; er[k] = N[k] > 1 ? std::sqrt((S2[k]/N[k] - m[k]*m[k])/N[k]) : 0; }
        if(q == 4)printf("    %8.0f | %+.4f +- %.4f (%ld)\n", e[b] + 0.5, m[0], er[0], N[0]);
        else printf("    %6.0f-%-6.0f | %+.4f +- %.4f (%5ld) | %+.4f +- %.4f (%5ld) | %+.4f\n", e[b], e[b+1], m[0], er[0], N[0], m[1], er[1], N[1], m[0] - m[1]);
      }
    }
  }

  struct Decomp { double tot = 0, coh = 0, hit = 0; long nt = 0; };
  Decomp Decompose(const Sample& s, int ibLo, int ibHi, double r0, double r1){
    const int NB = std::max(1, int((r1 - r0)/0.5));
    std::vector<std::vector<float>> v(NB*5);
    for(const auto& t : s.trk){ if(t.ib < ibLo || t.ib > ibHi)continue;
      for(const auto& x : t.h)if(x.first >= r0 && x.first < r1)v[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))].push_back(x.second); }
    std::vector<double> med(NB*5, -1);
    for(size_t i = 0; i < v.size(); i++)if(v[i].size() > 20){ std::sort(v[i].begin(), v[i].end()); med[i] = v[i][v[i].size()/2]; }
    double su2 = 0, su = 0, sab = 0, sa = 0, sb = 0; long nh = 0, nt = 0;
    for(const auto& t : s.trk){ if(t.ib < ibLo || t.ib > ibHi)continue;
      std::vector<std::pair<float,double>> u;
      for(const auto& x : t.h){ if(x.first < r0 || x.first >= r1)continue; const double m = med[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))];
        if(m <= 0)continue; const double y = x.second/m - 1; if(std::fabs(y) < 0.5)u.push_back({x.first, y}); }
      if(u.size() < 8)continue;
      std::sort(u.begin(), u.end());
      const size_t H = u.size()/2; double a = 0, b = 0;
      for(size_t k = 0; k < u.size(); k++){ (k < H ? a : b) += u[k].second; su2 += u[k].second*u[k].second; su += u[k].second; nh++; }
      a /= H; b /= (u.size() - H); sab += a*b; sa += a; sb += b; nt++;
    }
    Decomp d; if(nt < 20)return d;
    const double vt = su2/nh - std::pow(su/nh, 2), c = sab/nt - (sa/nt)*(sb/nt);
    d.tot = std::sqrt(vt); d.coh = std::sqrt(std::max(0., c)); d.hit = std::sqrt(std::max(0., vt - c)); d.nt = nt; return d;
  }

  // 10-dic, figuras de la anchura (nota técnica): por grupo de theta_XZ (0-15, 15-30, 30-45, 45-90) y rr 3-30 cm, con la misma u
  // de Decompose (u = Q/mediana(rr, theta_XZ) - 1, |u| < 0,5): media de u por traza (parte coherente), u - media de su traza
  // (parte por hit) y media de la segunda mitad frente a la primera (TProfile: la pendiente mide la correlación).
  void WriteWidthHists(const Sample& s, const char* tag){
    const int lo[4] = {0, 1, 2, 3}, hi[4] = {0, 1, 2, 4}; const double r0 = 3, r1 = 30; const int NB = int((r1 - r0)/0.5);
    for(int a = 0; a < 4; a++){
      std::vector<std::vector<float>> v(NB*5);
      for(const auto& t : s.trk){ if(t.ib < lo[a] || t.ib > hi[a])continue;
        for(const auto& x : t.h)if(x.first >= r0 && x.first < r1)v[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))].push_back(x.second); }
      std::vector<double> med(NB*5, -1);
      for(size_t i = 0; i < v.size(); i++)if(v[i].size() > 20){ std::sort(v[i].begin(), v[i].end()); med[i] = v[i][v[i].size()/2]; }
      TH1D hm(Form("wu_trk_%s_%d", tag, a), ";mean of u over the track;tracks", 80, -0.4, 0.4);
      TH1D hh(Form("wu_hit_%s_%d", tag, a), ";u - mean of u of its track;hits", 100, -0.5, 0.5);
      TH2D h2(Form("wu_half_%s_%d", tag, a), ";mean of u, first half (rr low);mean of u, second half (rr high)", 40, -0.4, 0.4, 40, -0.4, 0.4);
      for(const auto& t : s.trk){ if(t.ib < lo[a] || t.ib > hi[a])continue;
        std::vector<std::pair<float,double>> u;
        for(const auto& x : t.h){ if(x.first < r0 || x.first >= r1)continue; const double m = med[t.ib*NB + std::min(NB - 1, int((x.first - r0)/0.5))];
          if(m <= 0)continue; const double y = x.second/m - 1; if(std::fabs(y) < 0.5)u.push_back({x.first, y}); }
        if(u.size() < 8)continue;
        std::sort(u.begin(), u.end());
        double mu = 0; for(auto& p : u)mu += p.second; mu /= u.size();
        const size_t H = u.size()/2; double A = 0, B = 0; for(size_t k = 0; k < u.size(); k++)(k < H ? A : B) += u[k].second; A /= H; B /= (u.size() - H);
        hm.Fill(mu); h2.Fill(A, B); for(auto& p : u)hh.Fill(p.second - mu);
      }
      hm.Write(); hh.Write(); h2.Write();
    }
  }

  double TagTruncMean(const std::vector<float>& de, const std::vector<float>& rr){
    std::vector<double> v;
    for(size_t k = 0; k < de.size(); k++)if(de[k] > 0 && de[k] <= 100 && rr[k] >= 10 && rr[k] < 30)v.push_back(de[k]);
    if(v.size() < 5)return -1;
    std::sort(v.begin(), v.end());
    const size_t i0 = size_t(0.1*v.size()), i1 = size_t(0.6*v.size());
    double s = 0; for(size_t i = i0; i < i1; i++)s += v[i];
    return i1 > i0 ? s/(i1 - i0) : -1;
  }

  // Corrección por hit del dE/dx del MC (prueba de cierre): dE/dx -> g_ib(dE/dx) x dE/dx, con g_ib = r de la MPV de la
  // Landau frente a la MPV del MC en el intervalo ib de theta_XZ (de una pasada anterior: rmpv_thetaXZ_<ib>), interpolada
  // linealmente y constante fuera del intervalo medido. Solo depende del dE/dx del hit y del ángulo de la traza.
  TGraph* gCorr[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  double CorrFactor(int ib, double de){
    if(ib < 0 || !gCorr[ib] || gCorr[ib]->GetN() < 2)return 1;
    const double x0 = gCorr[ib]->GetX()[0], x1 = gCorr[ib]->GetX()[gCorr[ib]->GetN() - 1];
    return gCorr[ib]->Eval(std::min(x1, std::max(x0, de)));
  }

  // Smearing gaussiano por hit del MC (después de la escala): sigma_extra(dE/dx corregido, theta_XZ), de una pasada con la
  // escala corregida (sext_thetaXZ_<ib>: sqrt(sigma_G,datos^2 - sigma_G,MC^2) frente a la MPV), interpolada y constante fuera.
  TGraph* gSmear[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  double gSmearScale = 1;   // variación del sistemático: sigma_extra x gSmearScale
  TRandom3 gRnd(12345);
  // Parametrización: sigma_extra = a_ib x dE/dx (resolución relativa), con a_ib ajustado a los puntos con dE/dx < 12 MeV/cm
  // y sigma_extra > 0 (a dE/dx más alto la anchura la domina el gradiente dentro de la rodaja de rr); si hay < 3 puntos,
  // la media de los demás intervalos.
  double gSmearA[5] = {-1, -1, -1, -1, -1};
  double gSmearCap = 1e9;   // sigma_extra constante por encima de este dE/dx (MeV/cm)
  void FitSmear(){
    double sum = 0; int n = 0;
    for(int ib = 0; ib < 5; ib++){
      if(!gSmear[ib])continue;
      double sxy = 0, sxx = 0; int np = 0;
      for(int i = 0; i < gSmear[ib]->GetN(); i++){ const double x = gSmear[ib]->GetX()[i], y = gSmear[ib]->GetY()[i];
        if(x >= (gVar >= 1 ? 21.7 : 12.) || y <= 0)continue; sxy += x*y; sxx += x*x; np++; }   // 12 MeV/cm ~ 21,7 x 10^4 e/cm
      if(np >= 3){ gSmearA[ib] = sxy/sxx; sum += gSmearA[ib]; n++; }
    }
    for(int ib = 0; ib < 5; ib++)if(gSmearA[ib] < 0 && n > 0)gSmearA[ib] = sum/n;
    printf("Smearing: sigma_extra = a x dE/dx, a ="); for(int ib = 0; ib < 5; ib++)printf(" %.4f", gSmearA[ib]); printf(" (x %.2f; constante por encima de %.1f MeV/cm)\n", gSmearScale, gSmearCap);
  }
  double SmearSigma(int ib, double de){
    if(ib < 0 || gSmearA[ib] < 0)return 0;
    return gSmearScale*gSmearA[ib]*std::min(de, gSmearCap);
  }

  // cadena de datos en carga (10^4 e/cm) -> dE/dx (MeV/cm): Box con ArgoNeuT y después RecombinationDataCorrection (0,92 / 0,195,
  // C_old/C_new 0,995), con E fijo 0,525 kV/cm (media de los hits de los protones; mismo código que dataMC_bdtcontrol.C)
  double FData(double q){
    const double kRho = 1.38877, kW = 23.6e-6, kE = 0.525, b = 0.212/(kRho*kE);
    const double d0 = (std::exp(b*kW*q*1e4) - 0.93)/b, u = 0.93 + 0.212*d0/(kRho*kE);
    if(u <= 0)return d0;
    return (0.995*std::exp(0.195/0.212*std::log(u)) - 0.92)*kRho*kE/0.195;
  }

  int Bin(const std::vector<double>& b, double x){ for(size_t i = 0; i + 1 < b.size(); i++)if(x >= b[i] && x < b[i + 1])return i; return -1; }

  void Fill(const char* dump, const char* xs, Sample& s, const char* tag, double tmCut, double hsegMax, bool trueP, bool applyCorr = false, double braggCut = -1){
    const std::multimap<Key, Geo> geo = LoadXS(xs);
    s.hHseg = new TH1D(Form("hseg_%s", tag), ";cand_hseg_max (deg);tracks", 60, 0, 60); s.hHseg->SetDirectory(nullptr);
    for(int a = 0; a < kNA; a++){ s.hAng[a] = new TH1D(Form("ang%d_%s", a, tag), Form(";%s (deg);tracks", kATitle[a]), 18, 0, 90); s.hAng[a]->SetDirectory(nullptr); }
    for(int a = 0; a < kNA; a++)for(int ib = 0; ib < 5; ib++)for(size_t ir = 0; ir + 1 < kRR.size(); ir++){
      TH1D* h = new TH1D(Form("h_%s_%d_%d_%zu", tag, a, ib, ir), gVar == 1 ? ";dQ/dx (10^{4} e/cm);hits" : ";dE/dx (MeV/cm);hits", 400, 0, 40); h->SetDirectory(nullptr);
      s.h[a][ib][ir].push_back(h); }
    TChain* t = MakeChain(dump, "trk");   // lista separada por comas
    Int_t run, sub, evt, ndau, ndauTrk, ndauShw, nMichOwn, arNMich[3], tpdg, tproc;
    Float_t dEndStop, length, facesStart, facesStop, zStart, zStop;
    std::vector<float> *dedx = nullptr, *rrStop = nullptr, *dqdx = nullptr;
    const double qScale = 1e-4/(TString(tag).BeginsWith("data") ? kCcalData : kCcalMC);   // ADC/cm -> 10^4 e/cm
    t->SetBranchAddress("run", &run); t->SetBranchAddress("subrun", &sub); t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("length", &length); t->SetBranchAddress("faces_start", &facesStart); t->SetBranchAddress("faces_stop", &facesStop);
    t->SetBranchAddress("zstart", &zStart); t->SetBranchAddress("zstop", &zStop); t->SetBranchAddress("dend_stop", &dEndStop);
    t->SetBranchAddress("ndau", &ndau); t->SetBranchAddress("ndau_trk", &ndauTrk); t->SetBranchAddress("ndau_shw", &ndauShw);
    t->SetBranchAddress("nmichel_own", &nMichOwn); t->SetBranchAddress("ar_nmichel", arNMich);
    t->SetBranchAddress("truepdg", &tpdg); t->SetBranchAddress("trueprocend", &tproc);
    t->SetBranchAddress("dedx", &dedx); t->SetBranchAddress("rr_stop", &rrStop);
    if(gVar >= 1)t->SetBranchAddress("dqdx", &dqdx);
    for(Long64_t i = 0; i < t->GetEntries(); i++){
      t->GetEntry(i);
      // selección de stopping_protons.C
      int nGood = 0; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] >= 0)nGood++;
      const double gap = std::min(std::fabs(zStop - 230.), std::fabs(zStop - 462.));
      if(nGood < 5 || facesStart <= 10 || facesStop <= 10 || gap <= 10)continue;
      if(ndau != 0 || ndauTrk != 0 || ndauShw != 0 || arNMich[1] != 0 || nMichOwn != 0)continue;
      if(TagTruncMean(*dedx, *rrStop) <= tmCut || (dEndStop >= 0 && dEndStop <= 10))continue;
      if(trueP && !(tpdg == 2212 && tproc != 8))continue;   // solo protones que paran (MC, comprobación)
      s.nSel++;
      // emparejar con el candidato del árbol xs
      const Geo* g = nullptr;
      auto rg = geo.equal_range({run, sub, evt, (int)std::lround(length*100)});
      for(auto it = rg.first; it != rg.second; ++it){
        const bool same = std::fabs(it->second.zs - zStart) < 0.1 && std::fabs(it->second.zp - zStop) < 0.1;
        const bool swapped = std::fabs(it->second.zs - zStop) < 0.1 && std::fabs(it->second.zp - zStart) < 0.1;
        if(same || swapped){ g = &it->second; break; }
      }
      bool swp = false;
      if(g){ swp = !(std::fabs(g->zs - zStart) < 0.1 && std::fabs(g->zp - zStop) < 0.1); }
      if(!g)continue;
      s.nMatch++; s.hHseg->Fill(g->hseg);
      if(g->hseg < 0 || g->hseg >= hsegMax)continue;
      s.nStraight++;
      const double dx = std::fabs(g->dir[0]), dy = std::fabs(g->dir[1]), dz = std::fabs(g->dir[2]);
      const double ang[kNA] = {std::atan2(dx, dz)*TMath::RadToDeg(), std::atan2(dy, dz)*TMath::RadToDeg(), std::acos(std::min(1., dx))*TMath::RadToDeg()};
      for(int a = 0; a < kNA; a++)s.hAng[a]->Fill(ang[a]);
      const int ibXZ = Bin(kAB, ang[0]);
      // etiqueta de pico de Bragg (mediana del dE/dx a rr < 2 cm > braggCut): solo para las rodajas con rr >= 3 cm, para que
      // la etiqueta no use los hits de la sonda; quita parte de los protones que interaccionan y de otras partículas
      bool passBragg = true;
      if(braggCut > 0){ std::vector<float> v; for(size_t k = 0; k < dedx->size(); k++)if((*dedx)[k] > 0 && (*rrStop)[k] < 2)v.push_back((*dedx)[k]);
        std::sort(v.begin(), v.end()); passBragg = v.size() >= 2 && v[v.size()/2] > braggCut; }
      Sample::Trk tk; tk.ib = ibXZ; tk.run = run;
      for(int k = 0; k < 3; k++){ tk.stop[k] = swp ? g->ps[k] : g->pp[k]; tk.mid[k] = 0.5*(g->ps[k] + g->pp[k]); }
      if(std::fabs(tk.stop[0]) < gXAbsLo || std::fabs(tk.stop[0]) >= gXAbsHi)continue;
      if(gRunSel > 0 && TString(tag).BeginsWith("data") && run != gRunSel)continue;
      s.nXRun++;
      for(size_t k = 0; k < dedx->size(); k++){
        const float rr = (*rrStop)[k];
        float de = gVar == 1 ? (*dqdx)[k]*qScale : (*dedx)[k];
        if(de <= 0 || (*dedx)[k] <= 0)continue;
        if(!passBragg && rr >= 3)continue;
        if(gVar == 2 && applyCorr){
          // 10-dic: var = 2, dE/dx con la corrección en CARGA: Q (10^4 e/cm) -> r_Q Q + smearing por hit -> dE/dx con la cadena de
          // datos (Box ArgoNeuT + RecombinationDataCorrection, E = 0,525 kV/cm como en dataMC_bdtcontrol.C)
          double q = (*dqdx)[k]*qScale; if(q <= 0)continue;
          q *= CorrFactor(ibXZ, q); q += gRnd.Gaus(0, SmearSigma(ibXZ, q));
          de = FData(q);
        } else {
          if(applyCorr)de *= CorrFactor(ibXZ, de);
          if(applyCorr)de += gRnd.Gaus(0, SmearSigma(ibXZ, de));
        }
        if(de > 40)continue;
        if(passBragg && ibXZ >= 0)tk.h.push_back({rr, de});
        const int ir = Bin(kRR, rr); if(ir < 0)continue;
        for(int a = 0; a < kNA; a++){ const int ib = Bin(kAB, ang[a]); if(ib >= 0)s.h[a][ib][ir][0]->Fill(de); }
      }
      if(passBragg && ibXZ >= 0)s.trk.push_back(tk);
    }
    printf("%s: trazas seleccionadas %ld, emparejadas %ld (%.1f %%), rectas (hseg_max < %.0f) %ld (%.1f %%), con |x| y run %ld\n", tag, s.nSel, s.nMatch,
           100.*s.nMatch/std::max(1L, s.nSel), hsegMax, s.nStraight, 100.*s.nStraight/std::max(1L, s.nMatch), s.nXRun);
  }
}

void stopping_protons_angle(const char* dumpData, const char* xsData, const char* dumpMC, const char* xsMC,
                            const char* figs = "figs_stopping_protons/angle", double tmCut = 3.0, double hsegMax = 10., bool mcTrueP = false,
                            const char* corrFile = "", double braggCut = -1, bool twoComp = false,
                            const char* smearFile = "", double smearScale = 1, double smearCap = 1e9, int var = 0,
                            double xAbsLo = -1, double xAbsHi = 1e9, int runSel = -1, const char* label = "6 GeV"){
  // corrFile: .root de una pasada anterior; se aplica al MC la corrección por hit con sus rmpv_thetaXZ_<ib> (cierre)
  using namespace spa;
  gVar = var; gXAbsLo = xAbsLo; gXAbsHi = xAbsHi; gRunSel = runSel; gLabel = label;
  printf("Corte |x| de la parada [%.0f, %.0f) cm; run %d (datos); etiqueta %s\n", xAbsLo, xAbsHi, runSel, label);
  gStyle->SetOptStat(0);
  if(corrFile[0]){
    TFile fc(corrFile);
    for(int ib = 0; ib < 5; ib++){ TGraph* g = (TGraph*)fc.Get(Form("rmpv_thetaXZ_%d", ib)); if(g){ g->Sort(); gCorr[ib] = (TGraph*)g->Clone(Form("corr%d", ib)); } }
    printf("Corrección por hit del MC desde %s\n", corrFile);
  }
  if(smearFile[0]){
    TFile fs(smearFile);
    for(int ib = 0; ib < 5; ib++){ TGraph* g = (TGraph*)fs.Get(Form("sext_thetaXZ_%d", ib)); if(g){ g->Sort(); gSmear[ib] = (TGraph*)g->Clone(Form("smear%d", ib)); } }
    gSmearScale = smearScale; gSmearCap = smearCap;
    printf("Smearing por hit del MC desde %s\n", smearFile);
    FitSmear();
  }
  Sample sd, sm;
  gTwoComp = twoComp;
  Fill(dumpData, xsData, sd, "data", tmCut, hsegMax, false, false, braggCut);
  Fill(dumpMC, xsMC, sm, "mc", tmCut, hsegMax, mcTrueP, corrFile[0] != 0, braggCut);
  printf("Etiqueta de Bragg: %s; ajuste de %s\n", braggCut > 0 ? Form("mediana rr < 2 cm > %.1f (rodajas rr >= 3)", braggCut) : "no", twoComp ? "dos componentes (señal + bulto)" : "una componente");

  {
    PrintVsPos(sd, sm);
    printf("\nDescomposición de la anchura relativa (u = dE/dx/mediana(rr, theta_XZ) - 1, |u| < 0,5): coherente por traza / por hit\n");
    printf("  theta_XZ  rr (cm)  | datos: total  coh   hit  | MC: total  coh   hit  | exceso (sqrt(d^2 - MC^2)): coh   hit  | trazas d / MC\n");
    const int lo[4] = {0, 1, 2, 3}, hi[4] = {0, 1, 2, 4}; const char* tn[4] = {"0-15", "15-30", "30-45", "45-90"};
    const double rr[3][2] = {{3, 10}, {10, 30}, {3, 30}};
    for(int a = 0; a < 4; a++)for(int r = 0; r < 3; r++){
      const Decomp d = Decompose(sd, lo[a], hi[a], rr[r][0], rr[r][1]), m = Decompose(sm, lo[a], hi[a], rr[r][0], rr[r][1]);
      auto Ex = [](double x, double y){ const double v = x*x - y*y; return v >= 0 ? std::sqrt(v) : -std::sqrt(-v); };
      printf("  %-8s %4.0f-%-4.0f | %.4f %.4f %.4f | %.4f %.4f %.4f | %+.4f %+.4f | %ld / %ld\n", tn[a], rr[r][0], rr[r][1],
             d.tot, d.coh, d.hit, m.tot, m.coh, m.hit, Ex(d.coh, m.coh), Ex(d.hit, m.hit), d.nt, m.nt);
    }
  }  const int col[5] = {kBlue + 1, kAzure + 7, kGreen + 2, kOrange + 7, kRed + 1};
  const int mk[5] = {20, 21, 22, 23, 33};
  const int NQ = 6;
  const char* qn[NQ] = {"rmpv", "rpeak", "rsl", "rsg", "rfwhm", "sext"};
  const char* qt[NQ] = {"Landau MPV data / MC", "peak of Landau#otimesGauss data / MC", "#sigma_{L} data / MC", "#sigma_{G} data / MC", "FWHM data / MC", "#sigma_{extra} (MeV/cm)"};
  const double qlo[NQ] = {0.70, 0.70, 0.4, 0.4, 0.6, 0}, qhi[NQ] = {1.10, 1.10, 1.8, 1.8, 1.8, 2};
  TFile fo(Form("%s.root", figs), "RECREATE");
  WriteWidthHists(sd, "data"); WriteWidthHists(sm, "mc");
  for(int a = 0; a < kNA; a++){
    printf("\n=== %s: Landau⊗Gauss por rodaja de rr (MPV = de la Landau; pico y FWHM = de la convolución); r = datos/MC\n", kAName[a]);
    TMultiGraph* mg[NQ]; for(int q = 0; q < NQ; q++)mg[q] = new TMultiGraph();
    TLegend* lg = new TLegend(0.13, 0.13, 0.45, 0.40); lg->SetBorderSize(0); lg->SetFillStyle(0);
    for(int ib = 0; ib + 1 < (int)kAB.size(); ib++){
      TGraphErrors* g[NQ];
      for(int q = 0; q < NQ; q++){ g[q] = new TGraphErrors(); g[q]->SetName(Form("%s_%s_%d", qn[q], kAName[a], ib));
        g[q]->SetMarkerStyle(mk[ib]); g[q]->SetMarkerColor(col[ib]); g[q]->SetLineColor(col[ib]); g[q]->SetMarkerSize(1.1); }
      printf("  %s en [%.0f, %.0f): trazas datos %.0f, MC %.0f\n", kATitle[a], kAB[ib], kAB[ib + 1],
             sd.hAng[a]->Integral(sd.hAng[a]->FindBin(kAB[ib] + 1e-3), sd.hAng[a]->FindBin(kAB[ib + 1] - 1e-3)),
             sm.hAng[a]->Integral(sm.hAng[a]->FindBin(kAB[ib] + 1e-3), sm.hAng[a]->FindBin(kAB[ib + 1] - 1e-3)));
      printf("    %9s %7s %7s | %6s %6s %6s | %6s %6s %6s | %6s %6s %6s | %6s | %5s %5s\n", "rr (cm)", "hits d", "hits MC",
             "MPV d", "MPV MC", "r", "sL d", "sL MC", "r", "sG d", "sG MC", "r", "pico r", "FWHM", "r", "chi2d", "chi2m"); if(twoComp)printf("    (fondo: fracción del bulto en datos / MC al final de cada línea)\n");
      for(size_t ir = 0; ir + 1 < kRR.size(); ir++){
        TH1D *hd = sd.h[a][ib][ir][0], *hm = sm.h[a][ib][ir][0];
        const LG fd = FitLG(hd), fm = FitLG(hm);
        if(!fd.ok || !fm.ok){ printf("    %4.1f-%4.1f %7.0f %7.0f   (sin ajuste)\n", kRR[ir], kRR[ir + 1], hd->GetEntries(), hm->GetEntries()); continue; }
        auto R = [](double x, double ex, double y, double ey){ const double r = x/y; return std::make_pair(r, r*std::sqrt(std::pow(ex/x, 2) + std::pow(ey/y, 2))); };
        const auto rm = R(fd.mpvL, fd.empvL, fm.mpvL, fm.empvL), rl = R(fd.sL, fd.esL, fm.sL, fm.esL), rg = R(fd.sG, fd.esG, fm.sG, fm.esG);
        const double rp = fd.peak/fm.peak, rf = fd.fwhm/fm.fwhm;
        printf("    %4.1f-%4.1f %7.0f %7.0f | %6.3f %6.3f %6.3f | %6.3f %6.3f %6.3f | %6.3f %6.3f %6.3f | %6.3f | %6.3f %6.3f | %5.1f %5.1f\n",
               kRR[ir], kRR[ir + 1], hd->GetEntries(), hm->GetEntries(), fd.mpvL, fm.mpvL, rm.first, fd.sL, fm.sL, rl.first,
               fd.sG, fm.sG, rg.first, rp, fm.fwhm, rf, fd.chi2ndf, fm.chi2ndf);
        if(twoComp)printf("        bulto %.3f / %.3f\n", fd.fbkg, fm.fbkg);
        const double sext = std::sqrt(std::max(0., fd.sG*fd.sG - fm.sG*fm.sG));
        const double v[NQ] = {rm.first, rp, rl.first, rg.first, rf, sext}, ev[NQ] = {rm.second, rm.second, rl.second, rg.second, 0., 0.};
        for(int q = 0; q < NQ; q++){ const int n = g[q]->GetN(); g[q]->SetPoint(n, fm.mpvL, v[q]); g[q]->SetPointError(n, fm.empvL, ev[q]); }
        hd->Write(); hm->Write();
      }
      if(g[0]->GetN() > 0){ for(int q = 0; q < NQ; q++)mg[q]->Add(g[q], "PL"); lg->AddEntry(g[0], Form("%s %.0f-%.0f#circ", kATitle[a], kAB[ib], kAB[ib + 1]), "pl"); }
      for(int q = 0; q < NQ; q++)g[q]->Write();
    }
    TCanvas cv("cv", "", 1500, 1000); cv.Divide(2, 2);
    const int show[4] = {0, 4, 2, 3};
    for(int p = 0; p < 4; p++){
      const int q = show[p];
      cv.cd(p + 1); gPad->SetGridy(); gPad->SetLeftMargin(0.12);
      mg[q]->SetTitle(Form(gVar == 1 ? ";Landau MPV of dQ/dx in MC (10^{4} e/cm);%s" : ";Landau MPV of dE/dx in MC (MeV/cm);%s", qt[q]));
      mg[q]->Draw("A"); mg[q]->SetMinimum(qlo[q]); mg[q]->SetMaximum(qhi[q]);
      TLine* l = new TLine(mg[q]->GetXaxis()->GetXmin(), 1, mg[q]->GetXaxis()->GetXmax(), 1); l->SetLineStyle(2); l->Draw();
      if(p == 0)lg->Draw();
      TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
      tt.DrawLatex(0.12, 0.93, Form("#bf{DUNE:ProtoDUNE-SP} %s, stopping p, straight (hseg < %.0f#circ)%s%s", gLabel.Data(), hsegMax,
                                    mcTrueP ? ", MC true p" : "", corrFile[0] ? ", MC corrected" : ""));
    }
    cv.SaveAs(Form("%s_%s.png", figs, kAName[a])); cv.SaveAs(Form("%s_%s.pdf", figs, kAName[a]));
  }
  // distribuciones de los ángulos y de la rectitud
  TCanvas c2("c2", "", 1600, 450); c2.Divide(4, 1);
  TH1D* hh[4][2] = {{sd.hHseg, sm.hHseg}, {sd.hAng[0], sm.hAng[0]}, {sd.hAng[1], sm.hAng[1]}, {sd.hAng[2], sm.hAng[2]}};
  for(int p = 0; p < 4; p++){
    c2.cd(p + 1);
    TH1D* m = (TH1D*)hh[p][1]->Clone(Form("mn%d", p)); m->Scale(hh[p][0]->Integral()/std::max(1., m->Integral()));
    m->SetLineColor(kRed + 1); m->SetLineWidth(2); m->Draw("hist"); m->SetMaximum(1.3*std::max(m->GetMaximum(), hh[p][0]->GetMaximum()));
    hh[p][0]->SetMarkerStyle(20); hh[p][0]->SetMarkerSize(0.7); hh[p][0]->Draw("E1 same");
  }
  c2.SaveAs(Form("%s_angles.png", figs));
  fo.Close();
}
