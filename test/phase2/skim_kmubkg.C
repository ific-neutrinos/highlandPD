// Medida B (3-dic-2026): el fondo de mu de K (signal muons cuya K no es señal de B) en truth, para ver qué se puede
// comprobar en datos ANTES de buscarlo en reco. Truth skim; signal muons con el mu reconstruido en la beam slice.
//
// Clases (como measB_mock.C): señal (KOrigin 0-3, el haz que dispara acaba en z > 0), cascada antes del TPC (KOrigin
// 0-3, el haz acaba en z <= 0) y pileup (KOrigin 6).
//  - Pileup: dt del mu respecto al haz que dispara; desplazamiento esperado en x (v_deriva * dt, hacia el cátodo si
//    dt > 0); si con él algún extremo del mu cae al otro lado del cátodo o fuera del volumen de deriva, o la carga llega
//    fuera de la ventana de lectura; y el desplazamiento medido (x reco del PFParticle de la slice - x true).
//  - Cascada antes del TPC: z del final del haz; si la K está reconstruida, en la slice, si es el primario de la slice;
//    qué es el primario; cuántas partículas cargadas en tiempo (|dt| < 10 ns) entran por la cara frontal (z < 0 -> z > 0)
//    y cuántas de ellas están en la slice (lo mismo para la señal, como referencia).
//
//   root -l -b -q 'test/phase2/skim_kmubkg.C+("truth_skim_v100d01.root")'
#include "skim_common.h"
#include <algorithm>
#include <map>
#include <string>

namespace kmb {
  const double vd = 0.156e-3;          // cm/ns (1,56 mm/us)
  const double tMin = -250e3, tMax = 2750e3;   // ventana de lectura respecto al trigger (ns): 6000 ticks, trigger en 500
  bool Charged(int pdg){ const int a = std::abs(pdg); return a == 2212 || a == 211 || a == 13 || a == 321 || a == 11 || a > 1000000000; }
  const char* Name(int pdg){ static std::map<int, std::string> m = {{211, "pi+"}, {-211, "pi-"}, {2212, "p"}, {321, "K+"}, {-13, "mu+"},
      {13, "mu-"}, {11, "e-"}, {-11, "e+"}, {22, "gamma"}, {2112, "n"}, {130, "K0L"}};
    auto it = m.find(pdg); return it == m.end() ? "otro" : it->second.c_str(); }
  double Q(std::vector<double> v, double q){ if(v.empty())return -999; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(q*v.size()))]; }
  // x aparente con t0 = trigger: la carga de x (TPC x<0 deriva a -360, x>0 a +360) llega dt más tarde
  double XReco(double x, double dt){ return x < 0 ? x + vd*dt : x - vd*dt; }
}

int skim_kmubkg(const char* input){
  using namespace kmb;
  skim::SkimReader r(input);
  std::vector<int>* s_trueID = nullptr; std::vector<float> *s_x = nullptr, *s_xe = nullptr;
  for(const char* b : {"s_trueID", "s_x", "s_xe"})r.chain.SetBranchStatus(b, 1);
  r.chain.SetBranchAddress("s_trueID", &s_trueID); r.chain.SetBranchAddress("s_x", &s_x); r.chain.SetBranchAddress("s_xe", &s_xe);
  const char* cn[3] = {"señal", "cascada antes del TPC", "pileup"};
  long nAll[3] = {0}, nSl[3] = {0};
  // pileup
  std::vector<double> dts, shiftPred, shiftMeas; long nCross = 0, nOut = 0, nWin = 0, nAny = 0, nRecoX = 0, nSmall = 0;
  std::map<std::string, long> dtBins;
  // cascada antes del TPC y señal
  struct U { long n = 0, kReco = 0, kSlice = 0, kPrim = 0, primBeam = 0, entr2 = 0, entrSl2 = 0; std::map<std::string, long> prim; std::vector<double> zEnd, nEntr; };
  U u[2];
  for(Long64_t e = 0; r.Next(e); e++){
    const auto& ev = r.ev; const int ib = ev.beamIdx;
    if(ib < 0)continue;
    const double tb = (*ev.t_t)[ib];
    for(size_t i = 0; i < ev.t_id->size(); i++){
      if((*ev.t_sigMu)[i] != 1)continue;
      const int ko = (*ev.t_kOrigin)[i];
      int cl = -1;
      if(ko >= 0 && ko <= 3)cl = (*ev.t_ze)[ib] > 0 ? 0 : 1; else if(ko == 6)cl = 2;
      if(cl < 0)continue;
      nAll[cl]++;
      if((*ev.t_recoInSlice)[i] != 1)continue;
      nSl[cl]++;
      if(cl == 2){
        const double dt = (*ev.t_t)[i] - tb; dts.push_back(dt/1e3);
        const double adt = std::fabs(dt);
        dtBins[adt < 10 ? "|dt| < 10 ns" : adt < 1e3 ? "10 ns - 1 us" : adt < 10e3 ? "1-10 us" : adt < 100e3 ? "10-100 us" : adt < 1e6 ? "0,1-1 ms" : "> 1 ms"]++;
        const double x0 = (*ev.t_x)[i], x1 = (*ev.t_xe)[i];
        const double r0 = XReco(x0, dt), r1 = XReco(x1, dt);
        shiftPred.push_back(std::fabs(r0 - x0));
        if(std::fabs(vd*dt) < 5)nSmall++;
        const bool cross = (x0 < 0) != (r0 < 0) || (x1 < 0) != (r1 < 0);
        const bool out = std::fabs(r0) > 360 || std::fabs(r1) > 360;
        // llegada de la carga al APA respecto al trigger
        const double ta0 = dt + (360 - std::fabs(x0))/vd, ta1 = dt + (360 - std::fabs(x1))/vd;
        const bool win = ta0 < tMin || ta0 > tMax || ta1 < tMin || ta1 > tMax;
        nCross += cross; nOut += out; nWin += win; nAny += (cross || out || win);
        for(size_t s = 0; s < s_trueID->size(); s++)if((*s_trueID)[s] == (*ev.t_id)[i]){
          nRecoX++; shiftMeas.push_back(std::min(std::fabs((*s_x)[s] - x0) + std::fabs((*s_xe)[s] - x1), std::fabs((*s_x)[s] - x1) + std::fabs((*s_xe)[s] - x0))/2); break; }
      } else {
        U& uu = u[cl]; uu.n++;
        uu.zEnd.push_back((*ev.t_ze)[ib]);
        const int iK = r.Parent(i);
        if(iK >= 0){ uu.kReco += (*ev.t_recoN)[iK] > 0; uu.kSlice += (*ev.t_recoInSlice)[iK] == 1;
          if(!s_trueID->empty() && (*s_trueID)[0] == (*ev.t_id)[iK])uu.kPrim++; }
        if(!s_trueID->empty()){ const int ip = r.Index((*s_trueID)[0]);
          if(ip == ib)uu.primBeam++;
          uu.prim[ip < 0 ? "sin truth guardada" : ip == ib ? "el haz" : Name((*ev.t_pdg)[ip])]++; }
        // cargadas en tiempo que entran por la cara frontal
        int ne = 0, nes = 0;
        for(size_t j = 0; j < ev.t_id->size(); j++){
          if(!Charged((*ev.t_pdg)[j]) || std::fabs((*ev.t_t)[j] - tb) > 10)continue;
          if((*ev.t_z)[j] < 0 && (*ev.t_ze)[j] > 0 && std::fabs((*ev.t_xe)[j]) < 360 && (*ev.t_p)[j] > 0.05){ ne++; nes += (*ev.t_recoInSlice)[j] == 1; }
        }
        uu.nEntr.push_back(ne); uu.entr2 += ne >= 2; uu.entrSl2 += nes >= 2;
      }
    }
  }
  printf("Signal muons por clase (todos / mu reconstruido en la beam slice):\n");
  for(int c = 0; c < 3; c++)printf("  %-24s %6ld / %5ld\n", cn[c], nAll[c], nSl[c]);

  const long np = nSl[2];
  printf("\n== PILEUP con el mu en la beam slice: %ld ==\n  dt del mu respecto al haz que dispara:", np);
  for(auto& b : dtBins)printf("  %s %ld (%.0f %%)", b.first.c_str(), b.second, 100.*b.second/std::max(1L, np));
  printf("\n  dt (us): 10 %% %.1f, mediana %.1f, 90 %% %.1f\n", Q(dts, .1), Q(dts, .5), Q(dts, .9));
  printf("  desplazamiento esperado en x |v dt| (cm): 10 %% %.1f, mediana %.1f, 90 %% %.1f; < 5 cm: %ld (%.0f %%)\n",
         Q(shiftPred, .1), Q(shiftPred, .5), Q(shiftPred, .9), nSmall, 100.*nSmall/std::max(1L, np));
  printf("  con el desplazamiento, algún extremo del mu: cruza el cátodo %ld (%.0f %%), fuera de |x| < 360 %ld (%.0f %%), carga fuera de la ventana %ld (%.0f %%); alguno de los tres %ld (%.0f %%)\n",
         nCross, 100.*nCross/std::max(1L, np), nOut, 100.*nOut/std::max(1L, np), nWin, 100.*nWin/std::max(1L, np), nAny, 100.*nAny/std::max(1L, np));
  printf("  desplazamiento medido (x reco - x true del PFParticle de la slice, media de los extremos; %ld): 10 %% %.1f, mediana %.1f, 90 %% %.1f cm\n",
         nRecoX, Q(shiftMeas, .1), Q(shiftMeas, .5), Q(shiftMeas, .9));

  for(int c = 0; c < 2; c++){
    U& uu = u[c]; const double n = std::max(1L, uu.n);
    printf("\n== %s, mu en la beam slice: %ld ==\n", cn[c], uu.n);
    printf("  z del final del haz que dispara (cm): 10 %% %.0f, mediana %.0f, 90 %% %.0f\n", Q(uu.zEnd, .1), Q(uu.zEnd, .5), Q(uu.zEnd, .9));
    printf("  K reconstruida %.0f %%, K en la slice %.0f %%, K = primario de la slice %.0f %%; primario = el haz %.0f %%\n",
           100.*uu.kReco/n, 100.*uu.kSlice/n, 100.*uu.kPrim/n, 100.*uu.primBeam/n);
    printf("  primario de la slice:"); for(auto& p : uu.prim)printf("  %s %ld (%.0f %%)", p.first.c_str(), p.second, 100.*p.second/n); printf("\n");
    printf("  cargadas en tiempo que entran por la cara frontal (p > 50 MeV/c): mediana %.0f, 90 %% %.0f; >= 2: %.0f %%; >= 2 en la slice: %.0f %%\n",
           Q(uu.nEntr, .5), Q(uu.nEntr, .9), 100.*uu.entr2/n, 100.*uu.entrSl2/n);
  }
  return 0;
}
