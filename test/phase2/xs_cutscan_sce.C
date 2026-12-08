// Reajuste de los cortes geométricos con SCE (8-dic-2026): barrido N-1 de los cortes de secondaryKaonProductionXSSelection
// que dependen de la geometría (dentro: caras, vértice; fuera: eje; los dos: ventana de p de rango) sobre el MC (v1_00-v1_05).
// Para cada corte, los candidatos que pasan todos los demás cortes de su cadena (recalculados con las variables del árbol
// "ana", como en el código) y, para cada umbral: señal B (signal muon con KOrigin 0-3), fondo, eficiencia y pureza, y la
// figura de mérito de siempre: error relativo del recuento en la ventana a la estadística de los datos,
// sqrt(k(S+B))/(kS) con k = 1,196 (datos / seis bloques de MC). Comprueba antes que la cadena recalculada da cand_level.
// Además, la forma del pico de B (p de rango de la señal tras toda la cadena salvo la ventana).
//
//   root -l -b -q 'test/phase2/xs_cutscan_sce.C+("mc/xs_v100to105d01h.root", 0)'   // bq = 1: solo beam_quality_sce
#include "TChain.h"
#include "TLeaf.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace xcs {
  const int N = 100;
  const double kData = 1.196;
  struct C { int pop, level, clear, sig, kor; float fstop, fstart, vtx, axis, chi2mu, dedx, chi2p, nmich, cnnmich, prange, zs, ze; };
  double GapDist(double z){ return z < -900 ? 1e9 : std::min(std::abs(z - 230.), std::abs(z - 462.)); }
  bool IsB(const C& c){ return c.sig == 1 && c.kor >= 0 && c.kor <= 3; }
  struct Par { double faces = 35, vtx = 15, axis = 80, chi2mu = 6, dedx = 3, chi2p = 80, gap = 5; int mich = 2; double wlo = 205, whi = 240; };
  // cortes de cada rama, en orden (índice = nivel que da al pasarlo; 1 = población)
  std::vector<std::pair<std::string, std::function<bool(const C&, const Par&)>>> Chain(int pop){
    auto chi2mu = [](const C& c, const Par& p){ return c.chi2mu >= 0 && c.chi2mu < p.chi2mu; };
    auto dedx   = [](const C& c, const Par& p){ return c.dedx > p.dedx; };
    auto gaps   = [](const C& c, const Par& p){ return GapDist(c.zs) >= p.gap && GapDist(c.ze) >= p.gap; };
    auto mich   = [](const C& c, const Par& p){ return c.nmich < 0 ? c.cnnmich > 0.02 : c.nmich >= p.mich; };
    auto win    = [](const C& c, const Par& p){ return c.prange >= p.wlo && c.prange <= p.whi; };
    if(pop == 0)return {
      {"faces",  [](const C& c, const Par& p){ return std::min(c.fstop, c.fstart) > p.faces; }},
      {"vertex", [](const C& c, const Par& p){ return c.vtx < 0 || c.vtx > p.vtx; }},
      {"chi2mu", chi2mu}, {"dedxstop", dedx}, {"gaps", gaps}, {"michel", mich}, {"window", win}};
    return {
      {"clearcosmic", [](const C& c, const Par&){ return !c.clear; }},
      {"axis",   [](const C& c, const Par& p){ return c.axis < p.axis; }},
      {"chi2mu", chi2mu}, {"dedxstop", dedx},
      {"chi2p",  [](const C& c, const Par& p){ return c.chi2p > p.chi2p; }},
      {"dedxstart", [](const C&, const Par&){ return true; }},
      {"gaps", gaps}, {"michel", mich}, {"window", win}};
  }
  int Level(const C& c, const Par& p){ auto ch = Chain(c.pop); int L = 1; for(auto& [n, f] : ch){ if(!f(c, p))break; L++; } return L; }
  bool PassAllBut(const C& c, const Par& p, const std::string& skip){
    for(auto& [n, f] : Chain(c.pop)){ if(n == skip)continue; if(!f(c, p))return false; } return true; }
}

int xs_cutscan_sce(const char* files, int bq = 0, double faces = 35, double wlo = 205, double whi = 240, double vtxc = 15, double axisc = 80){
  using namespace xcs;
  TChain* t = new TChain("ana");
  { TObjArray* fl = TString(files).Tokenize(","); for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  Int_t nc, bqs, pop[N], level[N], clear[N], sig[N], kor[N];
  Float_t fstop[N], fstart[N], vtx[N], axis[N], chi2mu[N], dedx[N], chi2p[N], nmich[N], cnnmich[N], prange[N], st[N][3], sp[N][3];
  Int_t nmichI[N];
  t->SetBranchStatus("*", 0);
  auto B = [&](const char* n, void* a){ t->SetBranchStatus(n, 1); t->SetBranchAddress(n, a); };
  B("ncand", &nc); B("beam_quality_sce", &bqs); B("cand_pop", pop); B("cand_level", level); B("cand_clearcosmic", clear);
  B("cand_truesignalmuon", sig); B("cand_truekorigin", kor); B("cand_faces_stop", fstop); B("cand_faces_start", fstart);
  B("cand_vtx_min", vtx); B("cand_axis_min", axis); B("cand_chi2mu", chi2mu); B("cand_dedx_stop", dedx); B("cand_chi2p", chi2p);
  B("cand_cnn_michel", cnnmich); B("cand_prange", prange); B("cand_start", st); B("cand_stop", sp);
  const bool michInt = std::string(t->GetLeaf("cand_ar_nmichel10")->GetTypeName()) == "Int_t";
  if(michInt)B("cand_ar_nmichel10", nmichI); else B("cand_ar_nmichel10", nmich);
  std::vector<C> cands;
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e);
    if(bq && bqs != 1)continue;
    for(int i = 0; i < std::min(nc, N); i++){
      if(pop[i] < 0 || pop[i] > 1)continue;
      C c{pop[i], level[i], clear[i], sig[i], kor[i], fstop[i], fstart[i], vtx[i], axis[i], chi2mu[i], dedx[i], chi2p[i],
          michInt ? (float)nmichI[i] : nmich[i], cnnmich[i], prange[i], st[i][2], sp[i][2]};
      cands.push_back(c);
    }
  }
  printf("Candidatos: %zu (%s)\n", cands.size(), bq ? "beam_quality_sce" : "sin cortes del haz");
  Par nom; nom.faces = faces; nom.wlo = wlo; nom.whi = whi; nom.vtx = vtxc; nom.axis = axisc;
  printf("Cortes: caras > %.0f, vértice > %.0f, eje < %.0f, ventana [%.0f, %.0f]\n", faces, vtxc, axisc, wlo, whi);
  // comprobación: la cadena recalculada reproduce cand_level (solo con los cortes nominales del código)
  long bad = 0; const Par code; for(auto& c : cands)if(Level(c, code) != c.level)bad++;
  printf("Cadena recalculada distinta de cand_level: %ld de %zu\n", bad, cands.size());

  auto Fom = [](double S, double Bk){ return S > 0 ? std::sqrt(kData*(S + Bk))/(kData*S) : 1e9; };
  auto Count = [&](int popSel, const Par& p, double& S, double& Bk){ S = Bk = 0;
    for(auto& c : cands){ if(c.pop != popSel)continue; if(!PassAllBut(c, p, ""))continue; (IsB(c) ? S : Bk) += 1; } };
  for(int popSel = 0; popSel < 2; popSel++){
    double S0, B0; Count(popSel, nom, S0, B0);
    printf("\n==== pop %d (%s la beam slice), nominal: S %.0f B %.0f pureza %.3f error relativo %.2f %%\n", popSel,
           popSel ? "fuera de" : "dentro de", S0, B0, S0/(S0+B0), 100*Fom(S0, B0));
    // forma del pico de B: p de rango de la señal tras toda la cadena salvo la ventana
    std::vector<double> pr; for(auto& c : cands)if(c.pop == popSel && IsB(c) && PassAllBut(c, nom, "window"))pr.push_back(c.prange);
    std::sort(pr.begin(), pr.end());
    auto Q = [&](double q){ return pr.empty() ? -1. : pr[std::min(pr.size()-1, (size_t)(q*pr.size()))]; };
    printf("  pico de B (señal sin ventana, n %zu): p10 %.1f p16 %.1f p25 %.1f p50 %.1f p75 %.1f p84 %.1f p90 %.1f MeV/c\n",
           pr.size(), Q(.10), Q(.16), Q(.25), Q(.5), Q(.75), Q(.84), Q(.9));
    struct Scan { std::string cut; std::vector<double> vals; std::function<void(Par&, double)> set; };
    std::vector<Scan> scans;
    if(popSel == 0){
      scans.push_back({"faces", {0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40}, [](Par& p, double v){ p.faces = v; }});
      scans.push_back({"vertex", {0, 5, 8, 10, 12, 15, 18, 20, 25, 30}, [](Par& p, double v){ p.vtx = v; }});
    } else {
      scans.push_back({"axis", {40, 50, 60, 70, 80, 90, 100, 110, 120, 150}, [](Par& p, double v){ p.axis = v; }});
    }
    scans.push_back({"window", {195, 200, 205, 210, 215, 220, 225}, [](Par& p, double v){ p.wlo = v; }});
    scans.push_back({"window", {235, 240, 245, 250, 255, 260}, [](Par& p, double v){ p.whi = v; }});
    for(auto& s : scans){
      const bool isLo = s.cut == "window" && s.vals[0] < 228, isHi = s.cut == "window" && !isLo;
      printf("  -- %s%s (N-1: S %s)\n", s.cut.c_str(), isLo ? Form(" límite inferior (superior %.0f)", nom.whi) : isHi ? Form(" límite superior (inferior %.0f)", nom.wlo) : "",
             "señal B, B fondo");
      // N-1: sin el corte, para la eficiencia del corte
      double Sn = 0, Bn = 0;
      if(s.cut != "window")for(auto& c : cands){ if(c.pop != popSel || !PassAllBut(c, nom, s.cut))continue; (IsB(c) ? Sn : Bn) += 1; }
      for(double v : s.vals){
        Par p = nom; s.set(p, v); double S, Bk; Count(popSel, p, S, Bk);
        printf("    %7.1f  S %6.0f  B %7.0f  pureza %.3f  %s  error %.2f %%\n", v, S, Bk, S/(S+Bk),
               s.cut != "window" ? Form("eff N-1 señal %.3f fondo %.3f", S/Sn, Bk/Bn) : Form("S/S_nom %.3f B/B_nom %.3f", S/S0, Bk/B0),
               100*Fom(S, Bk));
      }
    }
  }
  return 0;
}
