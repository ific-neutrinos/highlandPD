// Medida C (1-dic-2026): resta explícita del fondo de las uniones. En vez de esconder el fondo en la corrección c de
// measC_mock.C, se ajusta el número de uniones quasi-elásticas de los pseudo-datos con plantillas del MC.
//
// Muestra: parejas de measC_mock.C (árbol "pairs", argumento pairOut) con una unión a más de thMin grados (trozo de otra
// partícula a < 3 cm del extremo lejano de la K, prevangle > thMin). Clases (verdad del MC): QE = pareja correcta y el
// último trozo de la K tiene una K+ por madre (npieces > 1; su extremo lejano es el vértice quasi-elástico); VTX = pareja
// correcta sin ella (vértice de producción, o Pandora partiendo la misma K); WRONG = pareja incorrecta.
// Variables: distancia del extremo lejano al vértice del haz (farvtx; intervalos, con "sin vértice" aparte) x farn5 (1 o
// >= 2). Plantillas del MC (papel 0), ajuste de los pseudo-datos (papel 1) con TFractionFitter (estadística de las
// plantillas incluida).
// Sección eficaz: sigma = N_QE / (n_Ar L_reco) x k, con k = sigma_true(MC) / [N_QE true reco (MC) / (n_Ar L_reco(MC))]:
// ya solo una corrección de eficiencia y de longitud (el fondo sale del ajuste). sigma_true: de measC_mock (argumentos).
//
//   root -l -b -q 'test/phase2/measC_junctionfit.C+("measC_pairs_d01e.root", 129.1, 130.2)'
// mergeBkg = 1: vértice e incorrectas en una sola plantilla; angSplit = 1: además prevangle < 90 o >= 90 grados.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TObjArray.h"
#include "TFractionFitter.h"
#include <cmath>
#include <cstdio>

int measC_junctionfit(const char* file, double sTrueMC, double sTruePD, double thMin = 20, int mergeBkg = 0, int angSplit = 0){
  const double nAr = 1.396*6.02214e23/39.95;
  TFile f(file); TTree* t = (TTree*)f.Get("pairs");
  if(!t){ printf("ERROR: sin árbol pairs en %s\n", file); return 1; }
  Int_t role, ok, np, n5, fps; Float_t pa, pd, len, vtx;
  t->SetBranchAddress("role", &role); t->SetBranchAddress("ok", &ok); t->SetBranchAddress("np", &np); t->SetBranchAddress("farn5", &n5);
  t->SetBranchAddress("prevtruesame", &fps); t->SetBranchAddress("prevangle", &pa); t->SetBranchAddress("prevdist", &pd);
  t->SetBranchAddress("len", &len); t->SetBranchAddress("farvtx", &vtx);
  const int kNV = 6; const double vb[kNV] = {0, 5, 15, 40, 100, 1e9};   // intervalo 0: sin vértice; 1-5: farvtx
  // angSplit: además prevangle < 90 o >= 90 grados (el doble de intervalos)
  auto bin = [&](){ int b = 0; if(vtx >= 0){ b = 1; while(b < kNV - 1 && vtx >= vb[b])b++; } return b + (n5 >= 2 ? kNV : 0) + (angSplit && pa >= 90 ? 2*kNV : 0); };
  const int nb = 2*kNV*(angSplit ? 2 : 1);
  TH1D* h[3]; const char* hn[3] = {"QE", "VTX", "WRONG"};
  for(int k = 0; k < 3; k++){ h[k] = new TH1D(hn[k], hn[k], nb, 0, nb); h[k]->Sumw2(); }
  TH1D hpd("PD", "PD", nb, 0, nb);
  double L[2] = {0, 0}; long nTrue[2][3] = {{0}};
  for(Long64_t e = 0; e < t->GetEntries(); e++){
    t->GetEntry(e); if(role < 0 || role > 1)continue;
    L[role] += len;
    if(!(pd >= 0 && pd < 3 && pa > thMin))continue;
    const int c = !ok ? 2 : (np > 1 && fps != 1 ? 0 : 1);
    nTrue[role][c]++;
    if(role == 0)h[c]->Fill(bin() + 0.5); else hpd.Fill(bin() + 0.5);
  }
  printf("Ajuste de las uniones > %.0f grados (%s)\n", thMin, file);
  for(int r = 0; r < 2; r++)printf("  %s: uniones %ld (QE %ld, vértice %ld, incorrectas %ld); suma de L de las parejas %.0f cm\n", r ? "PD" : "MC",
                                   nTrue[r][0] + nTrue[r][1] + nTrue[r][2], nTrue[r][0], nTrue[r][1], nTrue[r][2], L[r]);
  printf("  plantillas (intervalos: sin vértice, farvtx 0-5, 5-15, 15-40, 40-100, > 100 cm; con farn5 = 1 y >= 2)\n");
  for(int k = 0; k < 3; k++){ printf("    %-5s", hn[k]); for(int b = 1; b <= nb; b++)printf(" %4.0f", h[k]->GetBinContent(b)); printf("\n"); }
  printf("    PD   "); for(int b = 1; b <= nb; b++)printf(" %4.0f", hpd.GetBinContent(b)); printf("\n");
  // mergeBkg: vértice e incorrectas en una sola plantilla de fondo (tienen casi la misma forma)
  if(mergeBkg)h[1]->Add(h[2]);
  const int nt = mergeBkg ? 2 : 3;
  TObjArray mc(nt); for(int k = 0; k < nt; k++)mc.Add(h[k]);
  TFractionFitter fit(&hpd, &mc, "Q");
  for(int k = 0; k < nt; k++)fit.Constrain(k, 0., 1.);
  const int st = fit.Fit();
  if(st != 0){ printf("  el ajuste no converge (estado %d)\n", st); return 1; }
  double fr[3] = {0}, efr[3] = {0}; for(int k = 0; k < nt; k++)fit.GetResult(k, fr[k], efr[k]);
  const double NPD = hpd.Integral();
  printf("  ajuste%s%s (chi2/ndf %.1f/%d): QE %.1f +- %.1f (verdad %ld), %s %.1f +- %.1f (%ld)", mergeBkg ? ", fondo único" : "", angSplit ? ", con el ángulo" : "",
         fit.GetChisquare(), fit.GetNDF(), fr[0]*NPD, efr[0]*NPD, nTrue[1][0], mergeBkg ? "fondo" : "vértice", fr[1]*NPD, efr[1]*NPD, nTrue[1][1] + (mergeBkg ? nTrue[1][2] : 0));
  if(!mergeBkg)printf(", incorrectas %.1f +- %.1f (%ld)", fr[2]*NPD, efr[2]*NPD, nTrue[1][2]);
  printf("\n");
  // sección eficaz
  const double sRecoQEmc = nTrue[0][0]/(nAr*L[0])*1e27, k = sTrueMC/sRecoQEmc;
  const double nQE = fr[0]*NPD, eQE = efr[0]*NPD;
  const double sM = nQE/(nAr*L[1])*1e27*k;
  const double eM = sM*std::sqrt(std::pow(eQE/nQE, 2) + 1./nTrue[0][0]);   // ajuste + estadística del MC en k
  printf("  k = sigma_true / sigma(QE reco) en el MC = %.1f / %.1f = %.2f (solo eficiencia y longitud)\n", sTrueMC, sRecoQEmc, k);
  printf("  sigma medida (PD) = %.1f +- %.1f mb (%.0f %%); verdad %.1f; cierre %+.1f %% (%+.2f sigma)\n", sM, eM, 100*eM/sM, sTruePD,
         100*(sM/sTruePD - 1), (sM - sTruePD)/eM);
  printf("  con el número verdadero de QE del PD: %.1f mb (cierre %+.1f %%): lo que queda es la diferencia de eficiencia entre muestras\n",
         nTrue[1][0]/(nAr*L[1])*1e27*k, 100*(nTrue[1][0]/(nAr*L[1])*1e27*k/sTruePD - 1));
  return 0;
}
