// Medida C (30-nov-2026): ¿mide el ángulo reconstruido la dispersión de la K? En las parejas correctas (mu = signal muon
// y forced mother más cercana = su K madre true, traza), compara el codo reconstruido (angmax a lo largo de la traza, cuerdas
// de 3 cm; prevangle con el trozo anterior) con la truth de la trayectoria de la K madre (cand_truek_*: mayor ángulo entre
// pasos y pasos > 20 grados). Sin BDT (es un estudio de la reconstrucción de la K): todas las poblaciones, mu preseleccionado
// con p de rango en [pMin, pMax].
//   (1) Falsos codos: fracción de K sin dispersión true (> 20) con angmax reco > 20, por posición del codo (rango residual
//       y fracción de la longitud) y por longitud de la K; efecto de exigir el codo lejos de la parada y del inicio.
//   (2) Eficiencia: fracción de K con dispersión true > 20 en las que el reco ve > 20.
//   (3) Trozo anterior: prevangle según sea la misma K true o no.
//
//   root -l -b -q 'test/phase2/measC_angle.C+("xs_v100to105d01c.root,xs_v106to109d01c.root")'
#include "TChain.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

int measC_angle(const char* files, double pMin = 205, double pMax = 240, double dMax = 5, double lMin = 5){
  TChain t("ana");
  TObjArray* fl = TString(files).Tokenize(","); for(int i = 0; i < fl->GetEntries(); i++)t.Add(((TObjString*)fl->At(i))->GetString());
  const int N = 1000;
  if(t.GetMaximum("ncand") > N){ printf("ERROR: ncand > %d\n", N); return 1; }
  Int_t nc, pop[N], lev[N], sig[N], fTrk[N], fTK[N], fPS[N], tn20[N], tntrj[N];
  Float_t pr[N], chi2mu[N], fD[N], fL[N], fAng[N], fRR[N], fPD[N], fPA[N], fPL[N], tAng[N], tLen[N];
  t.SetBranchStatus("*", 0);
  auto I = [&](const char* b, void* a){ t.SetBranchStatus(b, 1); t.SetBranchAddress(b, a); };
  I("ncand", &nc); I("cand_pop", pop); I("cand_level", lev); I("cand_truesignalmuon", sig); I("cand_prange", pr); I("cand_chi2mu", chi2mu);
  I("cand_fmc_dist", fD); I("cand_fmc_length", fL); I("cand_fmc_istrack", fTrk); I("cand_fmc_truek", fTK);
  I("cand_fmc_angmax", fAng); I("cand_fmc_angmax_rr", fRR); I("cand_fmc_prevdist", fPD); I("cand_fmc_prevangle", fPA);
  I("cand_fmc_prevlength", fPL); I("cand_fmc_prevtruesame", fPS);
  I("cand_truek_angmax", tAng); I("cand_truek_n20", tn20); I("cand_truek_ntrj", tntrj); I("cand_truek_length", tLen);
  // cadena true (d01d): quasi-elásticos > 20 grados y trozos de la cadena; -1 si el fichero no la tiene
  const bool chain = t.GetBranch("cand_truekc_nqe20");
  Int_t kq20[N], knp[N], ke20[N];
  if(chain){ I("cand_truekc_nqe20", kq20); I("cand_truekc_npieces", knp); I("cand_truekc_nel20", ke20); }
  struct P { float ang, rr, len, pd, pa, pl, tang, tlen; int ps, tn20, q20, np, e20; };
  std::vector<P> v;
  for(Long64_t e = 0; e < t.GetEntries(); e++){
    t.GetEntry(e);
    for(int j = 0; j < nc; j++){
      if(sig[j] != 1 || fTK[j] != 1 || fTrk[j] != 1 || fD[j] < 0 || fD[j] > dMax || fL[j] < lMin)continue;
      if(lev[j] < 1 || chi2mu[j] < 0 || chi2mu[j] >= 20 || pr[j] < pMin || pr[j] > pMax || tntrj[j] < 2)continue;
      v.push_back({fAng[j], fRR[j], fL[j], fPD[j], fPA[j], fPL[j], tAng[j], tLen[j], fPS[j], tn20[j], chain ? kq20[j] : -1, chain ? knp[j] : -1, chain ? ke20[j] : -1});
    }
  }
  const double th = 20;
  int nS = 0, nN = 0; for(auto& p : v)(p.tn20 > 0 ? nS : nN)++;
  printf("Parejas correctas (fmc = K madre true, traza, a < %.0f cm, L > %.0f cm; mu preseleccionado, p en [%.0f, %.0f]): %zu\n", dMax, lMin, pMin, pMax, v.size());
  printf("  K con dispersión true > %.0f grados (trayectoria): %d (%.1f %%); sin ella: %d\n", th, nS, 100.*nS/std::max<size_t>(1, v.size()), nN);
  // (1) distribución del angmax reco en las K sin dispersión true
  printf("\n(1) angmax reco en las K SIN dispersión true > 20 (%d) y CON ella (%d): fracción por encima de\n", nN, nS);
  printf("   umbral |  sin  |  con\n");
  for(double c : {10., 15., 20., 25., 30., 40., 60.}){
    int a = 0, b = 0; for(auto& p : v){ if(p.ang > c)(p.tn20 > 0 ? b : a)++; }
    printf("   %5.0f  | %5.1f %% | %5.1f %%\n", c, 100.*a/std::max(1, nN), 100.*b/std::max(1, nS));
  }
  printf("\n   Dónde está el codo falso (K sin dispersión true, angmax > 20): rango residual del codo / longitud reco\n");
  { const double fr[6] = {0, 0.1, 0.25, 0.5, 0.75, 0.9}; int h[7] = {0}, tot = 0; int hr[6] = {0};
    const double rrb[5] = {2, 5, 10, 20, 40};
    for(auto& p : v){ if(p.tn20 > 0 || p.ang <= th || p.len <= 0)continue; tot++;
      const double f = p.rr/p.len; int k = 0; while(k < 6 && f >= fr[k])k++; h[k]++;
      int m = 0; while(m < 5 && p.rr >= rrb[m])m++; hr[m]++; }
    printf("   rr/L: <0 %d | 0-0.1 %d | 0.1-0.25 %d | 0.25-0.5 %d | 0.5-0.75 %d | 0.75-0.9 %d | >0.9 %d  (total %d)\n", h[0], h[1], h[2], h[3], h[4], h[5], h[6], tot);
    printf("   rr (cm): <2 %d | 2-5 %d | 5-10 %d | 10-20 %d | 20-40 %d | >40 %d\n", hr[0], hr[1], hr[2], hr[3], hr[4], hr[5]); }
  printf("\n   Codo solo en la zona [rrMin, L - startMin] (lejos de la parada y del inicio): falsos (sin true) / eficiencia (con true)\n");
  printf("   rrMin startMin |  falsos  | eficiencia | K con zona útil (L > rrMin + startMin)\n");
  for(double rrMin : {2., 5., 10.})for(double sMin : {0., 3., 5.}){
    int a = 0, b = 0, uN = 0, uS = 0;
    for(auto& p : v){ if(p.len <= rrMin + sMin)continue; (p.tn20 > 0 ? uS : uN)++;
      if(p.ang > th && p.rr > rrMin && p.rr < p.len - sMin)(p.tn20 > 0 ? b : a)++; }
    printf("   %5.0f %5.0f    | %5.1f %% |  %5.1f %%   | %d sin, %d con\n", rrMin, sMin, 100.*a/std::max(1, uN), 100.*b/std::max(1, uS), uN, uS);
  }
  printf("\n   Falsos (angmax > 20, sin true) por longitud reco de la K\n");
  { const double lb[6] = {5, 10, 20, 40, 80, 1e9};
    for(int k = 0; k < 5; k++){ int a = 0, n = 0, b = 0, s = 0;
      for(auto& p : v){ if(p.len < lb[k] || p.len >= lb[k + 1])continue; if(p.tn20 > 0){ s++; if(p.ang > th)b++; } else { n++; if(p.ang > th)a++; } }
      printf("   L %3.0f-%3.0f cm: falsos %5.1f %% de %4d | eficiencia %5.1f %% de %3d\n", lb[k], std::min(lb[k + 1], 999.), 100.*a/std::max(1, n), n, 100.*b/std::max(1, s), s); } }
  // (2) correlación reco - true en las que tienen dispersión true
  printf("\n(2) K con dispersión true > 20: angmax true frente a reco (medianas por intervalo de true)\n");
  for(auto bin : std::vector<std::pair<double, double>>{{20, 30}, {30, 45}, {45, 90}, {90, 180}}){
    std::vector<float> r; for(auto& p : v)if(p.tn20 > 0 && p.tang >= bin.first && p.tang < bin.second)r.push_back(p.ang);
    std::sort(r.begin(), r.end());
    if(r.empty()){ printf("   true %3.0f-%3.0f: 0\n", bin.first, bin.second); continue; }
    int over = std::count_if(r.begin(), r.end(), [&](float x){ return x > th; });
    printf("   true %3.0f-%3.0f: %4zu K, reco mediana %5.1f (16 %% %5.1f, 84 %% %5.1f), reco > 20 el %5.1f %%\n", bin.first, bin.second, r.size(),
           r[r.size()/2], r[r.size()*16/100], r[r.size()*84/100], 100.*over/r.size());
  }
  // (2b) respuesta del angmax reco al angmax true en todo el rango (dispersiones pequeñas incluidas), solo K sin trozo
  // anterior de otra partícula y sin fusionar (L reco < 1,1 L true)
  printf("\n(2b) angmax reco por intervalo de angmax true (K con L reco < 1,1 L true)\n");
  for(auto bin : std::vector<std::pair<double, double>>{{0, 3}, {3, 5}, {5, 8}, {8, 12}, {12, 20}, {20, 180}}){
    std::vector<float> r; for(auto& p : v)if(p.tlen > 0 && p.len < 1.1*p.tlen && p.tang >= bin.first && p.tang < bin.second)r.push_back(p.ang);
    std::sort(r.begin(), r.end());
    if(r.empty()){ printf("   true %3.0f-%3.0f: 0\n", bin.first, bin.second); continue; }
    auto fr = [&](double c){ return 100.*std::count_if(r.begin(), r.end(), [&](float x){ return x > c; })/r.size(); };
    printf("   true %3.0f-%3.0f: %4zu K, reco mediana %5.1f (16 %% %5.1f, 84 %% %5.1f); reco > 5: %5.1f %%, > 8: %5.1f %%, > 12: %5.1f %%\n",
           bin.first, bin.second, r.size(), r[r.size()/2], r[r.size()*16/100], r[r.size()*84/100], fr(5), fr(8), fr(12));
  }
  // (3) trozo anterior
  printf("\n(3) Trozo anterior (a < 3 cm del otro extremo de la K)\n");
  for(int same : {1, 0}){
    int n = 0, o = 0, oS = 0, nS2 = 0;
    for(auto& p : v){ if(p.pd < 0 || p.pd >= 3 || p.ps != same)continue; n++; if(p.pa > th)o++; if(p.tn20 > 0){ nS2++; if(p.pa > th)oS++; } }
    printf("   %s: %d K, prevangle > 20 el %.1f %% (con dispersión true: %d, de ellas > 20 el %.1f %%)\n", same ? "misma K true" : "otra partícula", n, 100.*o/std::max(1, n), nS2, 100.*oS/std::max(1, nS2));
  }
  // con la cadena: ¿cuántas uniones con un trozo anterior de otra partícula son quasi-elásticos (señal de C)?
  if(chain){
    int n = 0, nq = 0, nqo = 0, nb = 0, nbo = 0;
    for(auto& p : v){ if(p.pd < 0 || p.pd >= 3 || p.ps != 0)continue; n++; const bool qe = p.q20 > 0 || p.np > 1;
      if(qe){ nq++; if(p.pa > th)nqo++; } else { nb++; if(p.pa > th)nbo++; } }
    printf("   Uniones con otra partícula (cadena true): %d; K con quasi-elástico o > 1 trozo: %d (prevangle > 20 el %.1f %%); resto (vértice de producción): %d (> 20 el %.1f %%)\n",
           n, nq, 100.*nqo/std::max(1, nq), nb, 100.*nbo/std::max(1, nb));
    int tq = 0, te = 0; for(auto& p : v){ if(p.q20 > 0)tq++; if(p.e20 > 0)te++; }
    printf("   K de las parejas con quasi-elástico > 20 grados: %d (%.1f %%), con elástica > 20 (cadena): %d (%.1f %%)\n", tq, 100.*tq/std::max<size_t>(1, v.size()), te, 100.*te/std::max<size_t>(1, v.size()));
  }
  // longitud reco / true: ¿cubre la traza toda la K (el trozo anterior está en su inicio: vértice de producción o
  // quasi-elástico) o la K está fusionada con otra cosa (codos falsos en trazas largas)?
  auto med = [](std::vector<float> r){ if(r.empty())return -1.f; std::sort(r.begin(), r.end()); return r[r.size()/2]; };
  { std::vector<float> a, b, c, d;
    for(auto& p : v){ if(p.tlen <= 0)continue; const float q = p.len/p.tlen;
      if(p.pd >= 0 && p.pd < 3 && p.ps == 0)a.push_back(q); else b.push_back(q);
      if(p.tn20 == 0 && p.ang > th)c.push_back(q); else d.push_back(q); }
    printf("\n   L reco / L true (mediana): con trozo anterior de otra partícula %.2f (%zu), resto %.2f (%zu); codo falso dentro %.2f (%zu), resto %.2f (%zu)\n",
           med(a), a.size(), med(b), b.size(), med(c), c.size(), med(d), d.size()); }
  return 0;
}
