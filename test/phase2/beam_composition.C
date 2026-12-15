// beam_composition.C (15-dic-2026): composición del haz por especie, datos frente a MC, para el denominador de B
// (N_haz = clase pi reconstruida con calidad). Lee los árboles xs (secondaryKaonProductionXS).
// (1) Especie por etapa (todos, beam slice, slice + calidad con SCE): datos por la instrumentación (beam_species: 0 e/mu/pi,
//     1 K, 2 p, 3 ambigua, -1 sin información: runs sin Cherenkov); MC por la verdad (beam_truespecies; el MC no emula los
//     Cherenkov: beam_species = 2 siempre). Fracciones sobre los eventos con especie conocida (sin -1).
// (2) Dentro de e/mu/pi con slice + calidad: subclases reconstruidas como measB_data.C (e: CNN EM del primario > emCut;
//     mu: final empalmado, beam_reach z o si no seltrk_endpos z, > zMu; pi: el resto). MC: matriz de migración
//     M[reco][true] (true por |beam_truepdg|: e, mu, pi, otra). Datos: composición true estimada f = M^-1 r (con las
//     columnas de M normalizadas, P(reco | true)), y pureza de pi en la clase pi: datos estimada frente a MC.
//     Efecto en Y_reco = N_K/N_haz (solo los pi producen K): datos/MC se mueve como pureza_datos/pureza_MC.
// (3) Por run (datos): fracción de cada especie de la BI y de la subclase pi dentro de e/mu/pi, para ver cambios de la
//     configuración del trigger o del Cherenkov.
//   root -l -b -q 'beam_composition.C+("mc/xs_v100to109d01l.root", "data/xs_data_6GeV_d01k.root", "6 GeV")'
#include "TFile.h"
#include "TTree.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include <cstdio>
#include <cmath>
#include <map>
#include <cstdlib>
#include <array>
#include <algorithm>
#include "TString.h"

// datOut (15-dic): tabla de BeamCompositionWeight (pdSystematics/data/beamComp_d01.dat; se AÑADE al fichero): por especie
//   true (|PDG| 11, 13, 211, 321, 2212) y p_nom +- 0,5: peso = fracción en datos / fracción en MC tras slice + calidad, con
//   e/mu/pi repartido por la composición true estimada (M^-1 r); a 3 GeV K y p con el cociente de K + p (la BI no los
//   separa). Error relativo: mu relErrMu (diferencia entre la inversión y el final en z, ~7 %), e relErrE, K y p relErrKP;
//   pi, el de mu propagado (la suma de e/mu/pi está fijada por la BI), más el estadístico.
int beam_composition(const char* mc, const char* data, const char* tag = "", double emCut = 0.8, double zMu = 550, int perRun = 1,
                     const char* datOut = "", double relErrMu = 0.07, double relErrE = 0.10, double relErrKP = 0.10){
  // n[side][etapa][especie+1]: especie -1..3
  double n[2][3][5] = {{{0}}};
  // dentro de e/mu/pi con slice + calidad: rc[side][reco 0 e, 1 mu, 2 pi]; M[reco][true 0 e, 1 mu, 2 pi, 3 otra] (MC)
  double rc[2][3] = {{0}}, M[3][4] = {{0}};
  std::map<int, std::array<double, 8>> runs;   // datos: [n con especie, e/mu/pi, K, p, ambigua, e/mu/pi con slice+calidad, de ellos pi reco, sin info]
  for(int side = 0; side < 2; side++){
    TFile f(side ? data : mc); TTree* t = (TTree*)f.Get("ana"); if(!t){ printf("sin árbol en %s\n", f.GetName()); return 1; }
    Int_t run, sp, hs, q, tpdg = 0; Float_t end[4], cnn[3], reach[3] = {-999, -999, -999};
    const bool hasReach = t->GetBranch("beam_reach");
    t->SetBranchStatus("*", 0);
    auto I = [&](const char* b, void* a){ t->SetBranchStatus(b, 1); t->SetBranchAddress(b, a); };
    I("run", &run); I("hasslice", &hs); I("beam_quality_sce", &q); I(side ? "beam_species" : "beam_truespecies", &sp);
    I("seltrk_endpos", end); I("seltrk_CNNscore", cnn); if(hasReach)I("beam_reach", reach);
    if(side == 0)I("beam_truepdg", &tpdg);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e);
      const int s = sp < -1 || sp > 3 ? 0 : sp + 1;
      n[side][0][s]++; if(hs)n[side][1][s]++; if(hs && q == 1)n[side][2][s]++;
      std::array<double, 8>* R = nullptr;
      if(side == 1 && perRun){ R = &runs[run]; if(sp >= 0){ (*R)[0]++; if(sp <= 3)(*R)[1 + sp]++; } else (*R)[7]++; }
      if(sp != 0 || !hs || q != 1)continue;
      const float z1 = reach[2] > -900 ? reach[2] : end[2];
      const int rk = cnn[1] > emCut ? 0 : z1 > zMu ? 1 : 2;
      rc[side][rk]++;
      if(R){ (*R)[5]++; if(rk == 2)(*R)[6]++; }
      if(side == 0){ const int a = std::abs(tpdg); const int tk = a == 11 ? 0 : a == 13 ? 1 : a == 211 ? 2 : 3; M[rk][tk]++; }
    }
  }
  printf("==== Composición del haz %s (MC %s, datos %s; e: CNN EM > %.2f, mu: final > %.0f cm)\n", tag, mc, data, emCut, zMu);
  const char* st[3] = {"todos", "beam slice", "slice + calidad SCE"};
  const char* spn[5] = {"sin info", "e/mu/pi", "K", "p", "ambigua K/p"};
  printf("(1) Especie (datos: BI; MC: verdad). Fracción sobre los eventos con especie conocida\n");
  for(int k = 0; k < 3; k++){
    double tot[2] = {0, 0}; for(int side = 0; side < 2; side++)for(int s = 1; s < 5; s++)tot[side] += n[side][k][s];
    printf("  %-20s datos %8.0f (sin info %.0f) | MC %8.0f\n", st[k], tot[1], n[1][k][0], tot[0]);
    for(int s = 1; s < 5; s++){
      const double fd = n[1][k][s]/tot[1], fm = n[0][k][s]/tot[0];
      if(n[1][k][s] == 0 && n[0][k][s] == 0)continue;
      printf("     %-12s datos %.4f +- %.4f | MC %.4f +- %.4f | datos/MC %.3f\n", spn[s], fd, std::sqrt(fd*(1 - fd)/tot[1]), fm,
             std::sqrt(fm*(1 - fm)/tot[0]), fm > 0 ? fd/fm : 0.);
    }
    if(n[1][k][4] > 0){   // 3 GeV: la BI no separa K de p; comparar K + p
      const double fd = (n[1][k][2] + n[1][k][3] + n[1][k][4])/tot[1], fm = (n[0][k][2] + n[0][k][3] + n[0][k][4])/tot[0];
      printf("     %-12s datos %.4f | MC %.4f | datos/MC %.3f\n", "K + p", fd, fm, fd/fm);
    }
  }
  printf("(2) Dentro de e/mu/pi (slice + calidad): subclases reconstruidas\n");
  const double td = rc[1][0] + rc[1][1] + rc[1][2], tm = rc[0][0] + rc[0][1] + rc[0][2];
  const char* rn[3] = {"e (CNN EM)", "mu (largo)", "pi (resto)"};
  for(int r = 0; r < 3; r++){ const double fd = rc[1][r]/td, fm = rc[0][r]/tm;
    printf("     %-12s datos %.4f +- %.4f (%.0f) | MC %.4f +- %.4f (%.0f) | datos/MC %.3f\n", rn[r], fd, std::sqrt(fd*(1 - fd)/td), rc[1][r],
           fm, std::sqrt(fm*(1 - fm)/tm), rc[0][r], fd/fm); }
  printf("   MC, composición true de cada subclase reco (e / mu / pi / otra):\n");
  for(int r = 0; r < 3; r++){ const double s = M[r][0] + M[r][1] + M[r][2] + M[r][3];
    printf("     %-12s %.4f / %.4f / %.4f / %.4f\n", rn[r], M[r][0]/s, M[r][1]/s, M[r][2]/s, M[r][3]/s); }
  double tt[4] = {0}; for(int k = 0; k < 4; k++)for(int r = 0; r < 3; r++)tt[k] += M[r][k];
  printf("   MC, composición true de e/mu/pi: e %.4f, mu %.4f, pi %.4f, otra %.4f\n", tt[0]/tm, tt[1]/tm, tt[2]/tm, tt[3]/tm);
  // Composición true de los datos: P(reco | true) del MC (3x3 con e, mu, pi; "otra" aparte, se supone igual que en el MC)
  TMatrixD P(3, 3); for(int r = 0; r < 3; r++)for(int k = 0; k < 3; k++)P(r, k) = tt[k] > 0 ? M[r][k]/tt[k] : 0;
  const double fOther = tt[3]/tm;
  TVectorD rd(3); for(int r = 0; r < 3; r++)rd(r) = rc[1][r]/td - fOther*(M[r][3]/std::max(1., tt[3]));
  TMatrixD Pi(P); double det = 0; Pi.Invert(&det);
  TVectorD fd = Pi*rd;
  printf("   Datos, composición true estimada (M^-1 r, det %.3f): e %.4f, mu %.4f, pi %.4f (MC %.4f, %.4f, %.4f); pi datos/MC %.3f\n",
         det, fd(0), fd(1), fd(2), tt[0]/tm, tt[1]/tm, tt[2]/tm, fd(2)/(tt[2]/tm));
  // Pureza de pi en la clase pi: MC directa; datos con las fracciones true estimadas y P(pi reco | true) del MC
  const double purMC = M[2][2]/(M[2][0] + M[2][1] + M[2][2] + M[2][3]);
  const double inPiD = fd(0)*P(2, 0) + fd(1)*P(2, 1) + fd(2)*P(2, 2) + fOther*(M[2][3]/std::max(1., tt[3]));
  const double purD = fd(2)*P(2, 2)/inPiD;
  printf("   Pureza de pi en la clase pi: MC %.4f, datos (estimada) %.4f -> efecto en Y_reco datos/MC: x %.3f\n", purMC, purD, purD/purMC);
  if(datOut[0]){
    const int k = 2;   // slice + calidad
    double tot[2] = {0, 0}; for(int side = 0; side < 2; side++)for(int s2 = 1; s2 < 5; s2++)tot[side] += n[side][k][s2];
    const double Gd = n[1][k][1]/tot[1], Gm = n[0][k][1]/tot[0];
    double pn = 0; { TFile f(data); TTree* t = (TTree*)f.Get("ana"); Float_t v; t->SetBranchAddress("beam_nominal_mom", &v); t->GetEntry(0); pn = v; }
    const double fmc[3] = {tt[0]/tm, tt[1]/tm, tt[2]/tm};
    double w[5], ew[5]; const int pdg[5] = {11, 13, 211, 321, 2212};
    for(int i = 0; i < 3; i++)w[i] = (Gd*fd(i))/(Gm*fmc[i]);
    ew[0] = w[0]*relErrE; ew[1] = w[1]*relErrMu;
    ew[2] = (Gd*fd(1)*relErrMu)/(Gm*fmc[2]);   // pi: lo que se lleva mu
    const bool amb = n[1][k][4] > 0;
    for(int i = 3; i < 5; i++){
      const double fdk = amb ? (n[1][k][2] + n[1][k][3] + n[1][k][4])/tot[1] : n[1][k][i - 1]/tot[1];
      const double fmk = amb ? (n[0][k][2] + n[0][k][3] + n[0][k][4])/tot[0] : n[0][k][i - 1]/tot[0];
      w[i] = fmk > 0 ? fdk/fmk : 1; ew[i] = w[i]*relErrKP;
    }
    FILE* fo = fopen(datOut, "a");
    printf("  tabla de BeamCompositionWeight (p_nom %.0f) -> %s:\n", pn, datOut);
    for(int i = 0; i < 5; i++){
      fprintf(fo, "%d\t%d\t%.1f\t%.1f\t%.4f\t%.4f\n", pdg[i] - 1, pdg[i] + 1, pn - 0.5, pn + 0.5, w[i], ew[i]);
      printf("     |PDG| %4d: peso %.4f +- %.4f\n", pdg[i], w[i], ew[i]);
    }
    fclose(fo);
  }
  if(perRun){
    printf("(3) Por run (datos): eventos con especie, fracción e/mu/pi, K, p, ambigua (BI); clase pi / e-mu-pi (slice + calidad)\n");
    for(auto& [r, a] : runs){
      if(a[0] + a[7] < 200)continue;
      if(a[0] == 0){ printf("     run %5d: %7.0f eventos SIN información de especie\n", r, a[7]); continue; }
      printf("     run %5d: %7.0f | %.3f %.3f %.3f %.3f | pi reco %.3f (%.0f)%s\n", r, a[0], a[1]/a[0], a[2]/a[0], a[3]/a[0], a[4]/a[0],
             a[5] > 0 ? a[6]/a[5] : 0., a[5], a[7] > 0 ? Form("  [sin info %.0f]", a[7]) : "");
    }
  }
  return 0;
}
