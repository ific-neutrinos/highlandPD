// Resumen del árbol "seg" de segment_angles_minitrees: |ángulo reco| por especie y por golpe true (tmax3d), resolución frente al true proyectado.
//   root -l -b -q 'test/phase2/segment_angles_summary.C("segang.root")'
void segment_angles_summary(const char* f){
  TFile fi(f); TTree* t=(TTree*)fi.Get("seg");
  for(double ds : {2.,3.,4.,6.}){
    printf("== dseg %.0f cm\n", ds);
    auto q=[&](const char* sel){ int n=t->Draw("reco",Form("dseg==%g && %s",ds,sel),"goff"); if(n<5){printf("   %-45s n=%d\n",sel,n);return;}
      std::vector<double> a(t->GetV1(),t->GetV1()+n); for(auto&x:a)x=fabs(x); std::sort(a.begin(),a.end());
      double rms=0; int n2=t->Draw("reco",Form("dseg==%g && %s",ds,sel),"goff"); for(int i=0;i<n2;i++)rms+=t->GetV1()[i]*t->GetV1()[i]; rms=sqrt(rms/n2);
      printf("   %-45s n=%4d |reco| med %5.1f  68%% %5.1f  95%% %5.1f  rms %5.1f  >10: %4.1f%%\n",sel,n,a[n/2],a[n*68/100],a[n*95/100],rms,100.*std::count_if(a.begin(),a.end(),[](double x){return x>10;})/n); };
    q("pdg==-13");
    q("pdg==321 && tmax3d>=0 && tmax3d<5");
    q("pdg==321 && tmax3d>=5 && tmax3d<10");
    q("pdg==321 && tmax3d>=10");
    q("pdg==321 && tmax3d>=0 && tmax3d<5 && ke>100");
    q("pdg==321 && tmax3d>=0 && tmax3d<5 && ke<100");
    int n=t->Draw("reco-truth",Form("dseg==%g && pdg==321 && truth>-900 && tmax3d<5",ds),"goff");
    if(n>5){ std::vector<double> a(t->GetV1(),t->GetV1()+n); for(auto&x:a)x=fabs(x); std::sort(a.begin(),a.end()); printf("   resolución |reco - true proy.| (tmax3d<5): med %.1f, 68%% %.1f\n",a[n/2],a[n*68/100]); }
    n=t->Draw("truth",Form("dseg==%g && pdg==321 && truth>-900 && tmax3d<5",ds),"goff");
    if(n>5){ std::vector<double> a(t->GetV1(),t->GetV1()+n); for(auto&x:a)x=fabs(x); std::sort(a.begin(),a.end()); printf("   |true proy.| (tmax3d<5): med %.1f, 68%% %.1f\n",a[n/2],a[n*68/100]); }
    n=t->Draw("reco:truth",Form("dseg==%g && pdg==321 && truth>-900 && tmax3d>=10",ds),"goff");
    for(int i=0;i<n;i++)printf("     golpe: true %6.1f reco %6.1f\n",t->GetV2()[i],t->GetV1()[i]);
  }
}
