// Medida C (1-dic-2026, d01e): (I) clasificar la unión del extremo lejano de la K y (II) resolución de los ángulos locales
// con los hits (cand_hseg_*, segmentos de 3 cm).
//
// Parejas correctas como en measC_angle.C: mu = signal muon preseleccionado (chi2 de mu < 20, p de rango en [pMin, pMax]) y
// forced mother más cercana = su K madre true (traza, a < dMax cm, L > lMin cm).
//
// (I) Planteamiento del usuario (30-nov): toda K vale para la elástica; si en su extremo lejano hay un trozo unido a más de
// angJoin grados, se mira si es un quasi-elástico o el vértice de producción ("fiesta hadrónica"). Verdad: el último trozo de
// la K tiene una K+ por madre (cand_truekc_npieces > 1): su extremo lejano es el vértice quasi-elástico, sea cual sea el
// trozo que Pandora pega en él (la K madre, o el p o el pi del mismo vértice; cand_fmc_prevtrueismother, aparte). Distribuciones de las variables de la
// unión (chi2 de K y dE/dx del trozo anterior en la unión, su longitud, actividad en el extremo lejano: farn5, farn10,
// farhits10; distancia a la traza del haz y al vértice) por clase true, y cortes sencillos: eficiencia y pureza de QE.
//
// (II) cand_hseg_*: en los signal muons (sin dispersión hadrónica: solo múltiple) la fracción con max > 5, 10, 15, 20 grados
// es la cola de falsos codos; en las K de las parejas correctas, respuesta frente al mayor ángulo true del último trozo
// (cand_truek_angmax, trayectoria) y con la verdad por proceso de la cadena (nhe5, nqe5).
//
//   root -l -b -q 'test/phase2/measC_join.C+("xs_v100d01e.root,xs_v101d01e.root")'

#include <algorithm>
#include <cstdio>
#include <functional>
#include <map>
#include <vector>
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"

int measC_join(const char* files, double pMin = 205, double pMax = 240, double dMax = 5, double lMin = 5, double angJoin = 20, double prevMax = 3, const char* outTree = ""){
  TChain t("ana");
  TObjArray* fl = TString(files).Tokenize(","); for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
  if(!t.GetBranch("cand_hseg_max") || !t.GetBranch("cand_fmc_prevtrueismother")){ printf("ERROR: hace falta la d01e (cand_hseg_*, cand_fmc_prev*)\n"); return 1; }
  const int N = 1000;
  if(t.GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
  Int_t nc, lev[N], sig[N], fTrk[N], fTK[N], fPS[N], fPM[N], fPPDG[N], fN5[N], fN10[N], fH10[N], tntrj[N];
  Int_t hN[N], hN5[N], hN10[N], kN[N], kN5[N], kN10[N], nhe5[N], nqe5[N], nqe20[N], ncs5[N], npc[N];
  Float_t pr[N], chi2mu[N], fD[N], fL[N], fPD[N], fPA[N], fPL[N], fPK[N], fPE[N], fB[N], fV[N], tAng[N], tLen[N];
  Float_t hMax[N], hRR[N], hMed[N], kMax[N], kRR[N], kMed[N];
  // d01f (2-dic): variables de la unión sin haz y población
  Int_t pop[N], jh5[N], jh10[N], jh20[N], jem[N], pIsT[N], nhip[N], nshw[N];
  Float_t onb[N], jq5[N], jq10[N], jq20[N], fdx[N], ptm[N], pcnn[N], pff[N];
  const bool d01f = t.GetBranch("cand_fmc_jnhits5");
  // d01g (2-dic): multiplicidad con objetos completos y traza entrante
  const bool d01g = t.GetBranch("cand_fmc_farn5c");
  Int_t n5c[N], n10c[N], shc[N], tk5c[N]; Float_t inL[N], inT[N], inA[N], inF[N];
  for(int j = 0; j < N; j++){ n5c[j] = n10c[j] = shc[j] = tk5c[j] = -1; inL[j] = inT[j] = inA[j] = -1; inF[j] = -999; }
  for(int j = 0; j < N; j++){ jh5[j] = jh10[j] = jh20[j] = jem[j] = pIsT[j] = nhip[j] = nshw[j] = -1; onb[j] = -1; jq5[j] = jq10[j] = jq20[j] = fdx[j] = ptm[j] = pcnn[j] = pff[j] = -1; pop[j] = 0; }
  t.SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
  I("cand_fmc_dist", fD); I("cand_fmc_length", fL); I("cand_fmc_istrack", fTrk); I("cand_fmc_truek", fTK);
  I("cand_fmc_prevdist", fPD); I("cand_fmc_prevangle", fPA); I("cand_fmc_prevlength", fPL); I("cand_fmc_prevtruesame", fPS);
  I("cand_fmc_prevtrueismother", fPM); I("cand_fmc_prevtruepdg", fPPDG); I("cand_fmc_prevchi2k", fPK); I("cand_fmc_prevdedx", fPE);
  I("cand_fmc_farn5", fN5); I("cand_fmc_farn10", fN10); I("cand_fmc_farhits10", fH10); I("cand_fmc_farbeam", fB); I("cand_fmc_farvtx", fV);
  I("cand_truek_angmax", tAng); I("cand_truek_ntrj", tntrj); I("cand_truek_length", tLen);
  I("cand_hseg_n", hN); I("cand_hseg_n5", hN5); I("cand_hseg_n10", hN10); I("cand_hseg_max", hMax); I("cand_hseg_maxrr", hRR); I("cand_hseg_med", hMed);
  I("cand_fmc_hseg_n", kN); I("cand_fmc_hseg_n5", kN5); I("cand_fmc_hseg_n10", kN10); I("cand_fmc_hseg_max", kMax); I("cand_fmc_hseg_maxrr", kRR); I("cand_fmc_hseg_med", kMed);
  I("cand_pop", pop);
  if(d01g){ I("cand_fmc_farn5c", n5c); I("cand_fmc_farn10c", n10c); I("cand_fmc_farnshw10c", shc); I("cand_fmc_farntrk5c", tk5c);
    I("cand_fmc_inlength", inL); I("cand_fmc_intrmean", inT); I("cand_fmc_inangle", inA); I("cand_fmc_infaces", inF); }
  if(d01f){ I("cand_fmc_jnhits5", jh5); I("cand_fmc_jnhits10", jh10); I("cand_fmc_jnhits20", jh20); I("cand_fmc_jncharge5", jq5);
    I("cand_fmc_jncharge10", jq10); I("cand_fmc_jncharge20", jq20); I("cand_fmc_jnem10", jem); I("cand_fmc_fardedx", fdx);
    I("cand_fmc_prevtrmean", ptm); I("cand_fmc_prevcnnem", pcnn); I("cand_fmc_previstrack", pIsT); I("cand_fmc_prevfarfaces", pff);
    I("cand_fmc_farnhip5", nhip); I("cand_fmc_farnshw10", nshw); I("cand_fmc_faronbody", onb); }
  I("cand_truekc_nhe5", nhe5); I("cand_truekc_nqe5", nqe5); I("cand_truekc_nqe20", nqe20); I("cand_truekc_ncs5", ncs5); I("cand_truekc_npieces", npc);

  struct J { float pa, pl, pk, pe, b, v; int n5, n10, h10, qe, pdg, nqe20, mother;
             int n5c, n10c, shc, tk5c; float inL, inT, inA, inF;
             int pop, jh5, jh10, jh20, jem, pIsT, nhip, nshw; float onb, jq5, jq10, jq20, fdx, ptm, pcnn, pff; };
  std::vector<J> join;                 // (I) uniones con otra partícula a > angJoin
  struct M { float max, rr, med; int n, n5, n10; };
  std::vector<M> mu;                   // (II) signal muons con hseg
  struct K { float max, rr, med, tang, len, tlen; int n, n5, n10, he5, qe5, cs5; };
  std::vector<K> ka;                   // (II) K de las parejas correctas con hseg
  long nPairs = 0, nPrev = 0, nPrevSame = 0, nPrevOther = 0, nPrevOtherSmall = 0;
  for(Long64_t e = 0; e < t.GetEntries(); e++){
    t.GetEntry(e);
    for(int j = 0; j < nc; j++){
      if(sig[j] != 1 || lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || pr[j] < pMin || pr[j] > pMax)continue;
      if(hN[j] > 0)mu.push_back({hMax[j], hRR[j], hMed[j], hN[j], hN5[j], hN10[j]});
      if(fTK[j] != 1 || fTrk[j] != 1 || fD[j] < 0 || fD[j] > dMax || fL[j] < lMin || tntrj[j] < 2)continue;
      nPairs++;
      if(kN[j] > 0)ka.push_back({kMax[j], kRR[j], kMed[j], tAng[j], fL[j], tLen[j], kN[j], kN5[j], kN10[j], nhe5[j], nqe5[j], ncs5[j]});
      if(fPD[j] < 0 || fPD[j] >= prevMax)continue;
      nPrev++;
      if(fPS[j] == 1){ nPrevSame++; continue; }
      if(fPS[j] != 0)continue;
      nPrevOther++;
      if(fPA[j] <= angJoin){ nPrevOtherSmall++; continue; }
      join.push_back({fPA[j], fPL[j], fPK[j], fPE[j], fB[j], fV[j], fN5[j], fN10[j], fH10[j], npc[j] > 1 ? 1 : 0, fPPDG[j], nqe20[j], fPM[j] == 1 ? 1 : 0,
                      n5c[j], n10c[j], shc[j], tk5c[j], inL[j], inT[j], inA[j], inF[j],
                      pop[j], jh5[j], jh10[j], jh20[j], jem[j], pIsT[j], nhip[j], nshw[j], onb[j], jq5[j], jq10[j], jq20[j], fdx[j], ptm[j], pcnn[j], pff[j]});
    }
  }
  auto pct = [](double a, double b){ return b > 0 ? 100.*a/b : 0.; };
  auto quant = [](std::vector<float> r, double q){ if(r.empty())return -1.f; std::sort(r.begin(), r.end()); return r[std::min(r.size() - 1, size_t(q*r.size()))]; };

  printf("Parejas correctas (mu señal preseleccionado, p en [%.0f, %.0f]; fmc = K madre true, traza, a < %.0f cm, L > %.0f cm): %ld\n", pMin, pMax, dMax, lMin, nPairs);
  printf("  con trozo anterior a < %.0f cm: %ld (misma K true %ld; otra partícula %ld, de ellas a <= %.0f grados %ld)\n", prevMax, nPrev, nPrevSame, nPrevOther, angJoin, nPrevOtherSmall);

  // ---------------- (I) clasificación de la unión ----------------
  // árbol de las uniones (2-dic): para entrenar un clasificador QE / vértice (measC_joinbdt.C)
  if(outTree[0]){
    TFile fo(outTree, "RECREATE"); TTree to("join", "uniones > angJoin de las parejas correctas");
    J x; Long64_t ie = 0;
    to.Branch("qe", &x.qe); to.Branch("pop", &x.pop); to.Branch("prevangle", &x.pa); to.Branch("prevlength", &x.pl); to.Branch("farn5", &x.n5);
    to.Branch("farn10", &x.n10); to.Branch("farhits10", &x.h10); to.Branch("farbeam", &x.b); to.Branch("farvtx", &x.v);
    to.Branch("jnhits5", &x.jh5); to.Branch("jnhits10", &x.jh10); to.Branch("jnhits20", &x.jh20); to.Branch("jncharge5", &x.jq5);
    to.Branch("jncharge10", &x.jq10); to.Branch("jncharge20", &x.jq20); to.Branch("jnem10", &x.jem); to.Branch("fardedx", &x.fdx);
    to.Branch("prevtrmean", &x.ptm); to.Branch("prevcnnem", &x.pcnn); to.Branch("previstrack", &x.pIsT); to.Branch("prevfarfaces", &x.pff);
    to.Branch("farnhip5", &x.nhip); to.Branch("farnshw10", &x.nshw); to.Branch("faronbody", &x.onb);
    to.Branch("farn5c", &x.n5c); to.Branch("farn10c", &x.n10c); to.Branch("farnshw10c", &x.shc); to.Branch("farntrk5c", &x.tk5c);
    to.Branch("inlength", &x.inL); to.Branch("intrmean", &x.inT); to.Branch("inangle", &x.inA); to.Branch("infaces", &x.inF); to.Branch("idx", &ie);
    to.Branch("prevtruepdg", &x.pdg); to.Branch("prevismother", &x.mother); to.Branch("prevchi2k", &x.pk); to.Branch("prevdedx", &x.pe);   // 3-dic
    for(auto& y : join){ x = y; to.Fill(); ie++; }
    to.Write(); printf("árbol de uniones: %s (%zu)\n", outTree, join.size());
  }
  int nQE = 0; for(auto& x : join)nQE += x.qe;
  const int nVX = join.size() - nQE;
  printf("\n(I) Uniones con otra partícula a > %.0f grados: %zu. Extremo lejano = vértice quasi-elástico (npieces > 1): %d (%.1f %%); vértice de producción: %d (%.1f %%)\n",
         angJoin, join.size(), nQE, pct(nQE, join.size()), nVX, pct(nVX, join.size()));
  { int a = 0, b = 0, c = 0; for(auto& x : join){ if(x.qe){ if(x.mother)a++; if(x.nqe20 > 0)c++; } else if(x.mother)b++; }
    printf("    en los quasi-elásticos, trozo anterior = K madre: %d (el resto, otra partícula del vértice); con QE > 20 en la cadena: %d. Trozo anterior = K madre sin QE: %d\n", a, c, b); }
  { std::map<int, int> m; for(auto& x : join)if(!x.qe)m[x.pdg]++;
    std::vector<std::pair<int, int>> v(m.begin(), m.end()); std::sort(v.begin(), v.end(), [](auto& a, auto& b){ return a.second > b.second; });
    printf("    PDG true del trozo anterior en el vértice de producción:"); for(size_t i = 0; i < std::min<size_t>(8, v.size()); i++)printf(" %d (%d)", v[i].first, v[i].second); printf("\n"); }
  printf("\n    Variable               | QE: 16 %% / mediana / 84 %%       | vértice: 16 %% / mediana / 84 %%\n");
  // AUC (probabilidad de que un QE tenga un valor mayor que un vértice; 0,5 = no separa; lejos de 0,5 en cualquier sentido)
  auto auc = [](const std::vector<float>& q, const std::vector<float>& v){ if(q.empty() || v.empty())return -1.;
    double s = 0; for(float a : q)for(float b : v)s += a > b ? 1 : a == b ? 0.5 : 0; return s/(double(q.size())*v.size()); };
  auto row = [&](const char* name, std::function<float(const J&)> f, bool skipNeg){
    std::vector<float> q, v; for(auto& x : join){ const float y = f(x); if(skipNeg && y < 0)continue; (x.qe ? q : v).push_back(y); }
    printf("    %-22s | %7.2f %7.2f %7.2f (%4zu)    | %7.2f %7.2f %7.2f (%4zu) | AUC %.2f\n", name, quant(q, .16), quant(q, .5), quant(q, .84), q.size(), quant(v, .16), quant(v, .5), quant(v, .84), v.size(), auc(q, v));
  };
  row("prevangle (grados)", [](const J& x){ return x.pa; }, true);
  row("prevlength (cm)", [](const J& x){ return x.pl; }, true);
  row("prevchi2k", [](const J& x){ return x.pk; }, true);
  row("prevdedx (MeV/cm)", [](const J& x){ return x.pe; }, true);
  row("farn5", [](const J& x){ return float(x.n5); }, true);
  row("farn10", [](const J& x){ return float(x.n10); }, true);
  row("farhits10", [](const J& x){ return float(x.h10); }, true);
  row("farbeam (cm)", [](const J& x){ return x.b; }, true);
  row("farvtx (cm)", [](const J& x){ return x.v; }, true);
  if(d01f){
    printf("    -- d01f: unión sin haz --\n");
    row("jnhits5", [](const J& x){ return float(x.jh5); }, true);
    row("jnhits10", [](const J& x){ return float(x.jh10); }, true);
    row("jnhits20", [](const J& x){ return float(x.jh20); }, true);
    row("jncharge5", [](const J& x){ return x.jq5; }, true);
    row("jncharge10", [](const J& x){ return x.jq10; }, true);
    row("jncharge20", [](const J& x){ return x.jq20; }, true);
    row("jnem10", [](const J& x){ return float(x.jem); }, true);
    row("fardedx (MeV/cm)", [](const J& x){ return x.fdx; }, true);
    row("prevtrmean", [](const J& x){ return x.ptm; }, true);
    row("prevcnnem", [](const J& x){ return x.pcnn; }, true);
    row("previstrack", [](const J& x){ return float(x.pIsT); }, true);
    row("prevfarfaces (cm)", [](const J& x){ return x.pff; }, true);
    row("farnhip5", [](const J& x){ return float(x.nhip); }, true);
    row("farnshw10", [](const J& x){ return float(x.nshw); }, true);
    row("faronbody", [](const J& x){ return x.onb; }, true);
    if(d01g){ printf("    -- d01g: objetos completos y traza entrante --\n");
      row("farn5c", [](const J& x){ return float(x.n5c); }, true); row("farn10c", [](const J& x){ return float(x.n10c); }, true);
      row("farnshw10c", [](const J& x){ return float(x.shc); }, true); row("farntrk5c", [](const J& x){ return float(x.tk5c); }, true);
      row("inlength (cm)", [](const J& x){ return x.inL; }, true); row("intrmean (MeV/cm)", [](const J& x){ return x.inT; }, true);
      row("inangle (grados)", [](const J& x){ return x.inA; }, true); row("infaces (cm)", [](const J& x){ return x.inF; }, false); }
    for(int pp = 0; pp < 2; pp++){ int a = 0, b = 0; for(auto& x : join)if(x.pop == pp)(x.qe ? a : b)++;
      printf("    población %s: QE %d, vértice %d (QE %.1f %%)\n", pp ? "fuera" : "dentro", a, b, pct(a, a + b)); }
  }
  // cortes sencillos: QE = trozo anterior tipo K que acaba en la unión y poca actividad
  printf("\n    Cortes (QE si se cumplen todos)                           |  eff QE | pureza QE | vértices que pasan\n");
  auto cut = [&](const char* name, std::function<bool(const J&)> f){
    int a = 0, b = 0; for(auto& x : join)if(f(x))(x.qe ? a : b)++;
    printf("    %-58s | %5.1f %% |  %5.1f %%  | %d de %d\n", name, pct(a, nQE), pct(a, a + b), b, nVX);
  };
  cut("ninguno", [](const J&){ return true; });
  cut("farn5 <= 1", [](const J& x){ return x.n5 <= 1; });
  cut("prevchi2k in [0, 10)", [](const J& x){ return x.pk >= 0 && x.pk < 10; });
  cut("prevchi2k in [0, 20)", [](const J& x){ return x.pk >= 0 && x.pk < 20; });
  cut("prevdedx > 3", [](const J& x){ return x.pe > 3; });
  cut("farbeam > 10 o sin beam slice", [](const J& x){ return x.b < 0 || x.b > 10; });
  cut("farvtx > 10 o sin vértice", [](const J& x){ return x.v < 0 || x.v > 10; });
  // farn5 y farn10 cuentan también el trozo anterior: farn5 <= 1 = nada más que él
  cut("farn10 <= 1", [](const J& x){ return x.n10 <= 1; });
  cut("farhits10 < 100", [](const J& x){ return x.h10 < 100; });
  cut("prevlength > 10", [](const J& x){ return x.pl > 10; });
  cut("prevangle < 60", [](const J& x){ return x.pa < 60; });
  cut("prevangle < 90", [](const J& x){ return x.pa < 90; });
  cut("farn5 <= 1 && farvtx > 10", [](const J& x){ return x.n5 <= 1 && (x.v < 0 || x.v > 10); });
  cut("farn5 <= 1 && farbeam > 10", [](const J& x){ return x.n5 <= 1 && (x.b < 0 || x.b > 10); });
  cut("farn5 <= 1 && farvtx > 10 && prevangle < 90", [](const J& x){ return x.n5 <= 1 && (x.v < 0 || x.v > 10) && x.pa < 90; });
  cut("farn5 <= 1 && farvtx > 10 && prevlength > 10", [](const J& x){ return x.n5 <= 1 && (x.v < 0 || x.v > 10) && x.pl > 10; });
  cut("farn10 <= 1 && farvtx > 10 && prevangle < 90", [](const J& x){ return x.n10 <= 1 && (x.v < 0 || x.v > 10) && x.pa < 90; });

  // ---------------- (II) resolución de los ángulos locales con los hits ----------------
  printf("\n(II) Ángulos locales con los hits (segmentos de 3 cm, plano 2)\n");
  printf("    Signal muons con hseg: %zu. Pares por mu (mediana) %.0f; mediana de |ángulo| por mu: mediana %.2f grados\n",
         mu.size(), quant([&]{ std::vector<float> r; for(auto& x : mu)r.push_back(x.n); return r; }(), .5),
         quant([&]{ std::vector<float> r; for(auto& x : mu)if(x.med >= 0)r.push_back(x.med); return r; }(), .5));
  printf("    mu con max > umbral (falsos codos: solo dispersión múltiple):");
  for(double c : {5., 8., 10., 15., 20., 30.}){ int a = 0; for(auto& x : mu)if(x.max > c)a++; printf("  >%.0f %.1f %%", c, pct(a, mu.size())); }
  printf("\n    mu con max > 10: rango residual del par:");
  { const double rb[5] = {3, 6, 12, 24, 48}; int h[6] = {0}, tot = 0;
    for(auto& x : mu){ if(x.max <= 10)continue; tot++; int k = 0; while(k < 5 && x.rr >= rb[k])k++; h[k]++; }
    printf(" <3 %d | 3-6 %d | 6-12 %d | 12-24 %d | 24-48 %d | >48 %d (de %d)\n", h[0], h[1], h[2], h[3], h[4], h[5], tot); }
  printf("    mu, sin los 6 cm finales (maxrr > 6): no se puede quitar a posteriori el par; fracción de mu cuyo max está en rr <= 6: %.1f %%\n",
         pct(std::count_if(mu.begin(), mu.end(), [](const M& x){ return x.max > 10 && x.rr <= 6; }), std::count_if(mu.begin(), mu.end(), [](const M& x){ return x.max > 10; })));

  printf("\n    K de las parejas correctas con hseg: %zu\n", ka.size());
  printf("    hseg_max de la K por intervalo de angmax true del último trozo (K con L reco < 1,1 L true)\n");
  for(auto bin : std::vector<std::pair<double, double>>{{0, 3}, {3, 5}, {5, 8}, {8, 12}, {12, 20}, {20, 180}}){
    std::vector<float> r; for(auto& x : ka)if(x.tlen > 0 && x.len < 1.1*x.tlen && x.tang >= bin.first && x.tang < bin.second)r.push_back(x.max);
    if(r.empty()){ printf("      true %3.0f-%3.0f: 0\n", bin.first, bin.second); continue; }
    auto fr = [&](double c){ return pct(std::count_if(r.begin(), r.end(), [&](float y){ return y > c; }), r.size()); };
    printf("      true %3.0f-%3.0f: %4zu K, hseg_max mediana %5.1f (16 %% %5.1f, 84 %% %5.1f); > 5: %5.1f %%, > 8: %5.1f %%, > 10: %5.1f %%, > 15: %5.1f %%\n",
           bin.first, bin.second, r.size(), quant(r, .5), quant(r, .16), quant(r, .84), fr(5), fr(8), fr(10), fr(15));
  }
  printf("    Con la verdad por proceso de la cadena (toda la cadena, no solo el último trozo):\n");
  auto kcl = [&](const char* name, std::function<bool(const K&)> f){
    std::vector<float> r; for(auto& x : ka)if(f(x))r.push_back(x.max);
    auto fr = [&](double c){ return pct(std::count_if(r.begin(), r.end(), [&](float y){ return y > c; }), r.size()); };
    printf("      %-42s %4zu K: hseg_max mediana %5.1f; > 5: %5.1f %%, > 10: %5.1f %%, > 15: %5.1f %%\n", name, r.size(), quant(r, .5), fr(5), fr(10), fr(15));
  };
  kcl("sin hadElastic > 5, sin QE > 5, sin Coulomb > 5", [](const K& x){ return x.he5 == 0 && x.qe5 == 0 && x.cs5 == 0; });
  kcl("con hadElastic > 5", [](const K& x){ return x.he5 > 0; });
  kcl("con quasi-elástico > 5", [](const K& x){ return x.qe5 > 0; });
  kcl("con Coulomb simple > 5", [](const K& x){ return x.cs5 > 0; });
  return 0;
}
