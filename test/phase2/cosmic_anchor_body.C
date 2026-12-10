// 10-dic-2026: comprobación del ancla de la MIP con el dE/dx truncado del cuerpo (cand_trmean_body) de los cósmicos con T0
// que paran (selección de cosmic_anchor_t0.C: pop 1, clearcosmic, chi2_mu [0,20), level >= 1, savemode 2, caras > 10, x < 0).
//   root -l -b -q 'test/phase2/cosmic_anchor_body.C+("mc/xs_v100to105d01i.root", "data/xs_data_6GeV_d01i.root")'
#include "TChain.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
double Med(std::vector<double> v){ if(v.size()<10) return -1; std::sort(v.begin(),v.end()); return v[v.size()/2]; }
double MedErr(std::vector<double> v){ if(v.size()<10)return 0; std::sort(v.begin(),v.end()); double s=0.5*(v[(size_t)(0.84*v.size())]-v[(size_t)(0.16*v.size())]); return 1.2533*s/std::sqrt((double)v.size()); }
void cosmic_anchor_body(const char* fmc, const char* fd){
  const double kAB[6]={0,15,30,45,60,90};
  std::vector<double> v[2][5]; long ntot[2]={0,0};
  for(int side=0;side<2;side++){
    TChain t("ana"); t.Add(side?fd:fmc);
    const int N=1000; Int_t nc,pop[N],lev[N],sv[N],cc[N]; Float_t chi2[N],fs[N],fa[N],stt[N][3],stp[N][3],tb[N],t0[N];
    t.SetBranchStatus("*",0);
    auto I=[&](const char*b,void*a){t.SetBranchStatus(b,1);t.SetBranchAddress(b,a);};
    I("ncand",&nc);I("cand_pop",pop);I("cand_level",lev);I("cand_savemode",sv);I("cand_clearcosmic",cc);I("cand_chi2mu",chi2);
    I("cand_faces_stop",fs);I("cand_faces_start",fa);I("cand_start",stt);I("cand_stop",stp);I("cand_trmean_body",tb);I("cand_t0",t0);
    for(Long64_t e=0;e<t.GetEntries();e++){ t.GetEntry(e);
      for(int j=0;j<std::min(nc,N);j++){
        if(pop[j]!=1||cc[j]!=1||lev[j]<1||sv[j]!=2||chi2[j]<0||chi2[j]>=20||std::min(fs[j],fa[j])<=10)continue;
        if(stp[j][0]>=0||t0[j]<=-900||tb[j]<=0)continue;
        double th=std::atan2(std::fabs(stp[j][0]-stt[j][0]),std::fabs(stp[j][2]-stt[j][2]))*180/M_PI;
        int ib=4; for(int k=0;k<5;k++) if(th>=kAB[k]&&th<kAB[k+1]){ib=k;break;}
        v[side][ib].push_back(tb[j]); ntot[side]++; } } }
  printf("trmean_body (MeV/cm), cósmicos con T0 que paran, x<0: n MC/datos | med MC | med datos | d/MC\n");
  double sw=0,swx=0;
  for(int ib=0;ib<5;ib++){ double m=Med(v[0][ib]),d=Med(v[1][ib]),em=MedErr(v[0][ib]),ed=MedErr(v[1][ib]); double r=d/m, er=r*std::hypot(em/m,ed/d);
    printf(" %2.0f-%2.0f | %6zu %6zu | %.3f | %.3f | %.3f +- %.3f\n",kAB[ib],kAB[ib+1],v[0][ib].size(),v[1][ib].size(),m,d,r,er); sw+=1/(er*er); swx+=r/(er*er);}
  printf("media ponderada %.4f +- %.4f\n", swx/sw, 1/std::sqrt(sw));
}
