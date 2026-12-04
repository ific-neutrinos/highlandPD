// Datos/MC (4-dic-2026): prueba de la carga calibrada para las variables de carga del BDT (as_mean5, ar_charge10).
// Las sumas de Integral (ADC x tick, sin calibrar) salen 10-18 % más bajas en datos (dataMC_bdtinputs.C). Se multiplican por
// el factor local de calibración del extremo (cand_qcal_*: dQdx·pitch/Integral; cand_ecal_*: dEdx·pitch/Integral, mediana de
// los hits propios a < 5 cm; muCandUtils::EndCalFactor) y se compara datos/MC: medias y formas, en las dos muestras de
// control de dataMC_bdtinputs.C (bandas laterales de la beam slice y mu cósmicos que paran), sin cortes del haz.
//
//   root -l -b -q 'test/phase2/dataMC_qcal.C("mc/xs_qcal_test_mc.root", "data/xs_qcal_test_data.root", "figs_dataMC/qcal")'

void dataMC_qcal(const char* mcFile, const char* dataFile, const char* out = "figs_dataMC/qcal"){
  gStyle->SetOptStat(0);
  TFile fm(mcFile), fd(dataFile);
  TTree* t[2] = {(TTree*)fm.Get("ana"), (TTree*)fd.Get("ana")};
  const char* side[2] = {"MC", "datos"};
  const std::string pre = "cand_level>=1 && cand_chi2mu>=0 && cand_chi2mu<20 && TMath::Min(cand_faces_stop,cand_faces_start)>10 && cand_savemode==2";
  const std::string smp[2] = {pre + " && cand_pop==0 && hasslice && ((cand_prange>=150 && cand_prange<190) || (cand_prange>=260 && cand_prange<400))",
                              pre + " && cand_pop==1 && cand_clearcosmic==1 && cand_stop[][0]<0"};   // x < 0: sin el pileup del haz del MC (4-dic)
  const char* smpName[2] = {"bandas laterales", "cósmicos que paran"};
  struct V { std::string name, expr, cut; int nb; double lo, hi; };
  const std::vector<V> vars = {
    {"qcal_stop",      "cand_qcal_stop",  "cand_qcal_stop>0", 50, 0.5, 2.0},
    {"ecal_stop",      "cand_ecal_stop",  "cand_ecal_stop>0", 50, 0, 0.12},
    {"qcal_start",     "cand_qcal_start", "cand_qcal_start>0", 50, 0.5, 2.0},
    {"ecal_start",     "cand_ecal_start", "cand_ecal_start>0", 50, 0, 0.12},
    {"ar_charge10",    "cand_ar_charge10", "cand_qcal_stop>0 && cand_ecal_stop>0 && cand_ar_charge10>=0", 40, 0, 20000},
    {"ar_charge10_q",  "cand_ar_charge10*cand_qcal_stop", "cand_qcal_stop>0 && cand_ecal_stop>0 && cand_ar_charge10>=0", 40, 0, 20000},
    {"ar_charge10_e",  "cand_ar_charge10*cand_ecal_stop", "cand_qcal_stop>0 && cand_ecal_stop>0 && cand_ar_charge10>=0", 40, 0, 800},
    {"as_mean5",       "cand_as_charge5/cand_as_n5", "cand_qcal_start>0 && cand_ecal_start>0 && cand_as_n5>0", 40, 0, 400},
    {"as_mean5_q",     "cand_as_charge5/cand_as_n5*cand_qcal_start", "cand_qcal_start>0 && cand_ecal_start>0 && cand_as_n5>0", 40, 0, 400},
    {"as_mean5_e",     "cand_as_charge5/cand_as_n5*cand_ecal_start", "cand_qcal_start>0 && cand_ecal_start>0 && cand_as_n5>0", 40, 0, 16},
  };
  printf("Carga calibrada datos/MC. MC %s (%lld eventos), datos %s (%lld eventos)\n", mcFile, t[0]->GetEntries(), dataFile, t[1]->GetEntries());
  TCanvas c("c", "", 2000, 1000);
  for(int s = 0; s < 2; s++){
    printf("\n%s\n   %-14s %10s %10s %8s %8s   (fracción sin factor: MC / datos)\n", smpName[s], "variable", "media MC", "datos", "d/MC", "N datos");
    for(int k : {0, 1}){ const char* fv = k ? "cand_qcal_start" : "cand_qcal_stop";
      double f[2]; for(int i = 0; i < 2; i++){ const double n = t[i]->Draw("cand_pop", smp[s].c_str(), "goff");
        f[i] = n > 0 ? t[i]->Draw("cand_pop", (smp[s] + " && " + fv + "<0").c_str(), "goff")/n : 0; }
      printf("   sin %-16s %.3f / %.3f\n", fv, f[0], f[1]); }
    c.Clear(); c.Divide(5, 2);
    for(size_t v = 0; v < vars.size(); v++){
      TH1D* h[2]; double mean[2], n[2];
      for(int i = 0; i < 2; i++){
        h[i] = new TH1D(Form("h_%d_%zu_%d", s, v, i), Form("%s;%s;normalised", smpName[s], vars[v].name.c_str()), vars[v].nb, vars[v].lo, vars[v].hi);
        t[i]->Draw(Form("%s>>h_%d_%zu_%d", vars[v].expr.c_str(), s, v, i), (smp[s] + " && " + vars[v].cut).c_str(), "goff");
        // media sin recortar al rango del histograma
        t[i]->Draw(vars[v].expr.c_str(), (smp[s] + " && " + vars[v].cut).c_str(), "goff");
        n[i] = t[i]->GetSelectedRows(); double sum = 0; for(Long64_t j = 0; j < n[i]; j++)sum += t[i]->GetV1()[j]; mean[i] = n[i] ? sum/n[i] : 0;
        if(h[i]->Integral() > 0)h[i]->Scale(1./h[i]->Integral());
      }
      printf("   %-14s %10.4g %10.4g %8.3f %8.0f\n", vars[v].name.c_str(), mean[0], mean[1], mean[0] ? mean[1]/mean[0] : 0., n[1]);
      c.cd(v + 1);
      h[0]->SetLineColor(kAzure + 2); h[0]->SetLineWidth(2); h[1]->SetMarkerStyle(20); h[1]->SetMarkerSize(0.6); h[1]->SetLineColor(kBlack);
      h[0]->SetMaximum(1.3*std::max(h[0]->GetMaximum(), h[1]->GetMaximum())); h[0]->Draw("hist"); h[1]->Draw("E same");
      if(v == 0){ TLegend* l = new TLegend(0.55, 0.75, 0.88, 0.88); l->SetBorderSize(0); l->AddEntry(h[1], "data", "lep"); l->AddEntry(h[0], "MC", "l"); l->Draw(); }
    }
    c.SaveAs(Form("%s_%s.png", out, s == 0 ? "sb" : "cos"));
  }
}
