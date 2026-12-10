#include <algorithm>
#include <vector>
#include "TFile.h"
#include "TTree.h"
double Med(std::vector<double> v){ if(v.size()<5) return -1; std::sort(v.begin(),v.end()); return v[v.size()/2]; }
// 10-dic-2026: carga de los hits a < 10 cm de la parada (dump_around_hits.C), datos frente a MC, por categoría (0 no asociados, 1 calo de
// otra partícula, 2 sin calo de otra partícula, 3 propios sin calo, 4 propios con calo = referencia) y theta_XZ < o >= 30 grados;
// q = Integral*qcal/C_cal (10^4 e). Para decidir cómo corrige dEdxMCCorrection los hits sin calorimetría (opción ii: solo smearing).
//   root -l -b -q 'test/phase2/around_cmp.C+("mc/around_mc_v100.root", "data/around_data_6GeV.root")'
void around_cmp(const char* fmc, const char* fdata){
  const char* cn[5]={"no asociados","calo otra part.","sin calo otra part.","propios sin calo","propios calo (ref.)"};
  const char* sel[2]={"todos los candidatos","trmean_body > 3 (protones)"};
  for(int s=0;s<2;s++){ printf("== %s\n", sel[s]);
    for(int k=0;k<5;k++){
      std::vector<double> v[2][2]; long n[2]={0,0};
      for(int side=0;side<2;side++){
        TFile f(side ? fdata : fmc); TTree* t=(TTree*)f.Get("hits");
        Int_t cat; Float_t in,qc,tm,th,cm; t->SetBranchAddress("cat",&cat); t->SetBranchAddress("integral",&in); t->SetBranchAddress("qcal",&qc);
        t->SetBranchAddress("trmean_body",&tm); t->SetBranchAddress("thxz",&th); t->SetBranchAddress("cnn_michel",&cm);
        const double cc = side?1.038e-3:1.0156e-3;
        for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(cat!=k) continue; if(s==1 && tm<=3) continue;
          const double q = in*qc/cc*1e-4; v[side][th<30?0:1].push_back(q); n[side]++; }
      }
      printf("  %-22s MC %6ld datos %5ld | mediana q (10^4 e) th<30: MC %.2f datos %.2f d/MC %.3f | th>=30: MC %.2f datos %.2f d/MC %.3f\n", cn[k], n[0], n[1],
        Med(v[0][0]), Med(v[1][0]), Med(v[1][0])/Med(v[0][0]), Med(v[0][1]), Med(v[1][1]), Med(v[1][1])/Med(v[0][1]));
    } }
}
