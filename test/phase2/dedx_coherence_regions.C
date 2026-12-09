// Parte coherente por traza del dE/dx de protones que paran: covarianzas en rr 3-6, 15-30 y entre las dos (escala frente a desplazamiento del extremo), 9-dic.
// root -l -b -q "test/phase2/dedx_coherence_regions.C+(\"data/prot_data_6GeV.root\",3,30)"
#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TH1D.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
static double TMb(const std::vector<float>& de, const std::vector<float>& rr){ std::vector<double> v; for(size_t k=0;k<de.size();k++) if(de[k]>0&&de[k]<=100&&rr[k]>=10&&rr[k]<30) v.push_back(de[k]); if(v.size()<5) return -1; std::sort(v.begin(),v.end()); size_t i0=size_t(0.1*v.size()), i1=size_t(0.6*v.size()); double s=0; for(size_t i=i0;i<i1;i++) s+=v[i]; return i1>i0? s/(i1-i0):-1; }
void dedx_coherence_regions(const char* f, double r0=3, double r1=30){
  TFile F(f); TTree* t=(TTree*)F.Get("trk");
  Int_t ndau,ndauTrk,ndauShw,nMichOwn,arNMich[3]; Float_t dEndStop,facesStart,facesStop,zStop; std::vector<float> *dedx=0,*rrS=0;
  t->SetBranchAddress("faces_start",&facesStart); t->SetBranchAddress("faces_stop",&facesStop); t->SetBranchAddress("zstop",&zStop); t->SetBranchAddress("dend_stop",&dEndStop);
  t->SetBranchAddress("ndau",&ndau); t->SetBranchAddress("ndau_trk",&ndauTrk); t->SetBranchAddress("ndau_shw",&ndauShw); t->SetBranchAddress("nmichel_own",&nMichOwn); t->SetBranchAddress("ar_nmichel",arNMich);
  t->SetBranchAddress("dedx",&dedx); t->SetBranchAddress("rr_stop",&rrS);
  auto Sel=[&](){ int n=0; for(size_t k=0;k<dedx->size();k++) if((*dedx)[k]>0&&(*rrS)[k]>=0) n++;
    double gap=std::min(std::fabs(zStop-230.),std::fabs(zStop-462.));
    if(n<5||facesStart<=10||facesStop<=10||gap<=10) return false; if(ndau||ndauTrk||ndauShw||arNMich[1]||nMichOwn) return false;
    if(TMb(*dedx,*rrS)<=3.0||(dEndStop>=0&&dEndStop<=10)) return false;
    std::vector<float> v; for(size_t k=0;k<dedx->size();k++) if((*dedx)[k]>0&&(*rrS)[k]<2) v.push_back((*dedx)[k]); std::sort(v.begin(),v.end());
    return v.size()>=2 && v[v.size()/2]>6; };
  // 1) mediana del dE/dx frente a rr en la propia muestra (la escala se cancela: solo se miden anchuras)
  const int NB=54; TH2D h2("h2","",NB,r0,r1,400,0,40);
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!Sel()) continue; for(size_t k=0;k<dedx->size();k++) if((*dedx)[k]>0) h2.Fill((*rrS)[k],(*dedx)[k]); }
  std::vector<double> med(NB+2,0); for(int b=1;b<=NB;b++){ TH1D* p=h2.ProjectionY("p",b,b); double q=0.5,m=0; if(p->GetEntries()>20) p->GetQuantiles(1,&m,&q); med[b]=m; delete p; }
  // 2) medias por traza en rr 3-6 (a) y 15-30 (b), mitades alternas en cada región
  double S[6]={0}; long nt=0;  // a, b, aa, bb, ab ; plus a1a2 for self-covariance
  double Sa1a2=0,Sa1=0,Sa2=0,Sb1b2=0,Sb1=0,Sb2=0;
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!Sel()) continue;
    double a[2]={0},b[2]={0}; int na[2]={0},nb[2]={0};
    for(size_t k=0;k<dedx->size();k++){ float r=(*rrS)[k]; if((*dedx)[k]<=0) continue; int bb=h2.GetXaxis()->FindBin(r); if(r<r0||r>=r1||med[bb]<=0) continue; double x=(*dedx)[k]/med[bb]-1; if(std::fabs(x)>=0.5) continue;
      if(r>=3&&r<6){ a[k%2]+=x; na[k%2]++; } else if(r>=15&&r<30){ b[k%2]+=x; nb[k%2]++; } }
    if(na[0]<2||na[1]<2||nb[0]<3||nb[1]<3) continue;
    for(int j=0;j<2;j++){ a[j]/=na[j]; b[j]/=nb[j]; }
    const double A=0.5*(a[0]+a[1]), B=0.5*(b[0]+b[1]);
    S[0]+=A; S[1]+=B; S[4]+=A*B; Sa1a2+=a[0]*a[1]; Sa1+=a[0]; Sa2+=a[1]; Sb1b2+=b[0]*b[1]; Sb1+=b[0]; Sb2+=b[1]; nt++; }
  const double cab=S[4]/nt-(S[0]/nt)*(S[1]/nt), caa=Sa1a2/nt-(Sa1/nt)*(Sa2/nt), cbb=Sb1b2/nt-(Sb1/nt)*(Sb2/nt);
  printf("%s: trazas %ld | coherente en rr 3-6: %.5f, en rr 15-30: %.5f, entre las dos: %.5f (varianzas)\n", f, nt, caa, cbb, cab);
}
