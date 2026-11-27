// Medida C (27-nov-2026): ¿cuántas parejas K -> mu permite la reconstrucción? Solo truth (árbol truth de
// secondaryKaonProductionXS, con la truth de C de highlandPD 675d80c: xs_*d01b y posteriores), un registro por signal
// muon:
//   (1) ¿está reconstruida la K madre? (algún PFParticle cuya partícula true es la K; el mejor con completitud y pureza
//       > 0,5; traza o cascada; longitud true y reconstruida), por capa (C contiene a B, B a A);
//   (2) techo de las parejas: el mu es un candidato (p de rango 100-600 MeV/c en alguna población) y la K es una traza
//       buena (completitud y pureza > 0,5), con la longitud reconstruida de la K por encima de L.
// Proyección a los datos de 6 GeV: los datos son ~6 bloques de 73.070 disparos (438.420), 1,196 veces los seis bloques
// v1_00-v1_05 (366.460): datos = MC x kData.
// (Hasta el 27-nov esta macro tenía una parte (2) con la etiqueta reconstruida de la K leída con TTreeFormula, que daba
// valores erróneos, y proyectaba con 1/1,196: sustituida por measC_compare.C.)
//
//   root -l -b -q 'test/phase2/measC_pairs.C+("xs_v100to105d01b.root")'
#include "TFile.h"
#include "TTree.h"
#include <algorithm>
#include <cstdio>
#include <vector>

int measC_pairs(const char* xs, double kData = 438420./366460.){
  TFile fx(xs);
  TTree* tr = (TTree*)fx.Get("truth");
  auto n = [&](const TString& s){ return (double)tr->GetEntries(s); };
  const char* layer[3] = {"C", "B", "A"};
  const char* lsel[3] = {"truemu_korigin>=0", "truemu_korigin>=0 && truemu_korigin<=3", "truemu_korigin>=0 && truemu_korigin<=1"};
  printf("(1) Truth: signal muons por capa (C contiene a B, B a A) y su K madre reconstruida\n");
  printf("  %-2s %7s | K con algún PFParticle | mejor eff y pur > 0,5 | y es traza | longitud true de la K (mediana) | reco/true (mediana, traza buena)\n", "", "mu");
  for(int l = 0; l < 3; l++){
    const TString s = lsel[l];
    const double nt = n(s), n1 = n(s + " && truek_nreco>0"), n2 = n(s + " && truek_besteff>0.5 && truek_bestpur>0.5"),
                 n3 = n(s + " && truek_besteff>0.5 && truek_bestpur>0.5 && truek_bestistrack==1");
    tr->Draw("truek_length", s + " && truek_length>=0", "goff"); std::vector<double> v(tr->GetV1(), tr->GetV1() + tr->GetSelectedRows()); std::sort(v.begin(), v.end());
    tr->Draw("truek_bestlength/truek_length", s + " && truek_besteff>0.5 && truek_bestpur>0.5 && truek_bestistrack==1 && truek_length>0", "goff");
    std::vector<double> r(tr->GetV1(), tr->GetV1() + tr->GetSelectedRows()); std::sort(r.begin(), r.end());
    printf("  %-2s %7.0f | %5.1f %% | %5.1f %% | %5.1f %% | %5.1f cm | %.2f\n", layer[l], nt, 100*n1/nt, 100*n2/nt, 100*n3/nt, v.empty() ? -1. : v[v.size()/2], r.empty() ? -1. : r[r.size()/2]);
  }
  const TString C = lsel[0], mu = " && (truemu_level_full[0]>=1 || truemu_level_full[1]>=1)",
                kg = " && truek_besteff>0.5 && truek_bestpur>0.5 && truek_bestistrack==1";
  const double nC = n(C);
  printf("\n(2) Techo de las parejas (capa C, %.0f signal muons; datos de 6 GeV = MC x %.3f)\n", nC, kData);
  printf("  mu candidato (p de rango 100-600 MeV/c en alguna población): %.0f (%.1f %%)\n", n(C + mu), 100*n(C + mu)/nC);
  printf("  K traza buena (completitud y pureza > 0,5):                %.0f (%.1f %%)\n", n(C + kg), 100*n(C + kg)/nC);
  printf("  los dos:                                                   %.0f (%.1f %%), datos %.0f\n", n(C + kg + mu), 100*n(C + kg + mu)/nC, kData*n(C + kg + mu));
  printf("  con la longitud reconstruida de la K > L (MC, datos)   [longitud true de la K > L, sin exigir reconstrucción]\n");
  for(int L : {5, 10, 15, 20, 30, 40}){
    const double m = n(C + kg + mu + Form(" && truek_bestlength>%d", L)), tt = n(C + Form(" && truek_length>%d", L));
    printf("     L = %2d cm: %6.0f (%5.0f)   [%6.0f, %4.1f %%]\n", L, m, kData*m, tt, 100*tt/nC);
  }
  for(int l = 1; l < 3; l++)printf("  capa %s: los dos, con la K > 10 cm: %.0f de %.0f (datos %.0f)\n", layer[l], n(TString(lsel[l]) + kg + mu + " && truek_bestlength>10"), n(lsel[l]),
                                   kData*n(TString(lsel[l]) + kg + mu + " && truek_bestlength>10"));
  return 0;
}
