// Muestra de control INDEPENDIENTE para la fracción de mu de K sin la K reconstruida en su inicio (k_n == 0), 15-dic-2026.
// Motivo: a 3 GeV la pendiente de datos/MC con el umbral del BDT apunta a más K perdidas en datos, pero estimarlo en la propia
// muestra de la medida (haz de pi) no vale (usuario: no se corrige el MC con la muestra en la que se mide). Aquí: haz de K a
// 3 GeV (datos: especie ambigua K/p de los Cherenkov + ventana del TOF 95-97,5 ns; MC: especie true), sin el BDT ni
// variables de la K, con los cortes del lado del mu al 80 % de measB_kbeam_clean.C (cnn_michel > 0,03, dedx_stop > 3,35,
// ar_charge10 < 2990,6). Ventana de p de rango 220-245 y bandas 150-190 / 260-400. Fondo de la ventana en datos: forma y
// fracción k_n == 0 de la ventana de protones del TOF (98,5-101,5 ns), casi sin mu de K.
//   cd claude/files/minitrees; root -l -b -q measB_kbeam_kn.C
void measB_kbeam_kn(){
 TString b="hasslice&&beam_quality_sce==1", pc="cand_pop==0&&cand_level>=1&&cand_chi2mu>=0&&cand_chi2mu<20&&cand_cnn_michel>0.03&&cand_dedx_stop>3.35&&cand_ar_charge10<2990.6";
 TString win="cand_prange>220&&cand_prange<245", sb="((cand_prange>=150&&cand_prange<190)||(cand_prange>=260&&cand_prange<400))";
 auto cnt=[&](TTree* t,TString c){ t->Draw("cand_prange>>hc",c,"goff"); return ((TH1*)gDirectory->Get("hc"))->GetEntries(); };
 TFile g("data/xs_data_3GeV_d01k.root"); TTree* d=(TTree*)g.Get("ana");
 const char* W[3]={"beam_tof>95&&beam_tof<97.5","beam_tof>98.5&&beam_tof<101.5","beam_species==0"}; const char* WN[3]={"ventana K del TOF","ventana p del TOF","e/mu/pi"};
 for(int w=0;w<3;w++){ TString c=b+"&&"+(w<2?"beam_species==3&&":"")+W[w]+"&&"+pc;
  double nb=d->GetEntries(b+"&&"+(w<2?"beam_species==3&&":"")+W[w]);
  double nw=cnt(d,c+"&&"+win), nw0=cnt(d,c+"&&"+win+"&&cand_k_n==0"), ns=cnt(d,c+"&&"+sb), ns0=cnt(d,c+"&&"+sb+"&&cand_k_n==0");
  printf("datos 3 GeV, %-18s: haces %7.0f | ventana %5.0f (k_n=0 %.3f +- %.3f) | bandas %5.0f (k_n=0 %.3f) | ventana/bandas por 10 MeV %.2f\n",WN[w],nb,nw,nw0/nw,sqrt(nw0/nw*(1-nw0/nw)/nw),ns,ns0/ns,(nw/2.5)/(ns/18.)); }
 TFile f("mc/xs_3GeV_v100to102_d01l.root"); TTree* m=(TTree*)f.Get("ana");
 for(int s=0;s<3;s++){ TString c=b+Form("&&beam_truespecies==%d&&",s)+pc; double nb=m->GetEntries(b+Form("&&beam_truespecies==%d",s));
  double nw=cnt(m,c+"&&"+win), sig=cnt(m,c+"&&"+win+"&&cand_truesignalmuon==1"), sig0=cnt(m,c+"&&"+win+"&&cand_truesignalmuon==1&&cand_k_n==0"), bk0=cnt(m,c+"&&"+win+"&&cand_truesignalmuon!=1&&cand_k_n==0");
  printf("MC 3 GeV, especie true %d: haces %7.0f | ventana %5.0f, pureza mu de K %.2f; k_n=0 señal %.3f fondo %.3f | por haz: mu de K %.5f\n",s,nb,nw,sig/nw,sig0/sig,bk0/(nw-sig),sig/nb); }
}
