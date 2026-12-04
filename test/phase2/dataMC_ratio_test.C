// Datos/MC (4-dic-2026): prueba de figura con panel de cociente. Arriba, como dataMC_selection.C (datos en puntos, MC
// apilado por categoría con la señal abajo, normalizado al área de los datos); abajo, datos/MC (mode 0) o la diferencia
// normalizada (datos - MC)/sigma (mode 1), con los errores estadísticos de las dos muestras.
// Sin cortes del haz (sección de la selección); un solo corte de la cadena manual: chi2_mu dentro de la beam slice
// tras faces y vertex (cand_level >= 3), como sel_in_chi2mu. A ciegas: no se toca la ventana de p de rango.
//
//   root -l -b -q 'test/phase2/dataMC_ratio_test.C("data/xs_data_6GeV_d01g.root", "mc/xs_v100d01_d01g.root,...", "figs_dataMC")'

namespace dmr {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  // histograma con el desbordamiento en el primer y último bin (como UNDER OVER de DrawingTools)
  TH1D* H(TChain* t, const char* name, const std::string& var, const std::string& cut, int nb, double lo, double hi){
    TH1D* h = new TH1D(name, "", nb, lo, hi); h->Sumw2();
    t->Draw((var + ">>" + name).c_str(), cut.c_str(), "goff");
    h->SetBinContent(1, h->GetBinContent(0) + h->GetBinContent(1));
    h->SetBinError(1, std::hypot(h->GetBinError(0), h->GetBinError(1)));
    h->SetBinContent(nb, h->GetBinContent(nb) + h->GetBinContent(nb + 1));
    h->SetBinError(nb, std::hypot(h->GetBinError(nb), h->GetBinError(nb + 1)));
    h->SetBinContent(0, 0); h->SetBinContent(nb + 1, 0);
    return h;
  }
}

int dataMC_ratio_test(const char* dataFiles, const char* mcFiles, const char* outdir = "figs_dataMC", int mode = 0,
                      const char* categ = "candmu"){
  using namespace dmr;
  TChain* d = new TChain("ana"); Add(d, dataFiles);
  TChain* m = new TChain("ana"); Add(m, mcFiles);
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendSize(0.18, -999);
  draw.SetLegendEntryHeight(0.04);
  gStyle->SetOptStat(0);
  const std::string cat(categ);
  if(cat == "candmu"){ draw.SetCategorySignal(cat, 3); draw.SetCategorySignal(cat, 2); draw.SetCategorySignal(cat, 1); }

  const std::string var = "cand_chi2mu", title = "#chi^{2}_{#mu}/ndf";
  const int nb = 40; const double lo = 0, hi = 40, cutHi = 6;
  const std::string sel = "cand_pop==0 && cand_level>=3 && cand_chi2mu>=0";   // sin cortes del haz; chi2 = -1 sin hits buenos, fuera

  TCanvas* cv = new TCanvas("cv_ratio", "", 900, 800);
  TPad* p1 = new TPad("p1", "", 0, 0.30, 1, 1);    p1->SetBottomMargin(0.02); p1->Draw();
  TPad* p2 = new TPad("p2", "", 0, 0,    1, 0.30); p2->SetTopMargin(0.03); p2->SetBottomMargin(0.35); p2->Draw();

  // panel de arriba: la figura de siempre
  p1->cd(); p1->SetLogy();
  draw.SetTitleX(""); draw.SetLegendPos("r"); draw.SetMinY(0.5); draw.SetLogY(true);
  draw.Draw(d, m, var, nb, lo, hi, categ, sel, "", "AREA UNDER OVER IGNOREEMPTY");
  draw.DrawCutLineVertical(cutHi, true, "l");
  TLatex tt; tt.SetNDC(); tt.SetTextSize(0.045);
  tt.DrawLatex(0.15, 0.94, "#bf{DUNE:ProtoDUNE-SP} 6 GeV, in the beam slice, no beam cuts");
  p1->RedrawAxis(); p1->Update();

  // panel de abajo: con histogramas propios (mismo corte y binning), MC normalizado al área de los datos
  TH1D* hd = H(d, "hd_r", var, sel, nb, lo, hi);
  TH1D* hm = H(m, "hm_r", var, sel, nb, lo, hi);
  const double sc = hd->Integral() / hm->Integral();
  hm->Scale(sc);
  TH1D* hr = (TH1D*)hd->Clone("hr");
  for(int i = 1; i <= nb; i++){
    const double D = hd->GetBinContent(i), M = hm->GetBinContent(i), eD = hd->GetBinError(i), eM = hm->GetBinError(i);
    if(D <= 0 || M <= 0){ hr->SetBinContent(i, mode == 0 ? -1 : -99); hr->SetBinError(i, 0); continue; }
    if(mode == 0){ hr->SetBinContent(i, D/M); hr->SetBinError(i, D/M*std::hypot(eD/D, eM/M)); }
    else         { hr->SetBinContent(i, (D - M)/std::hypot(eD, eM)); hr->SetBinError(i, 1); }
  }
  p2->cd(); p2->SetGridy();
  hr->SetMarkerStyle(20); hr->SetMarkerSize(0.8); hr->SetLineColor(kBlack);
  hr->GetXaxis()->SetTitle(title.c_str());
  hr->GetYaxis()->SetTitle(mode == 0 ? "Data/MC" : "(Data#minusMC)/#sigma");
  if(mode == 0){ hr->SetMinimum(0.6); hr->SetMaximum(1.4); } else { hr->SetMinimum(-5); hr->SetMaximum(5); }
  for(TAxis* a : {hr->GetXaxis(), hr->GetYaxis()}){ a->SetLabelSize(0.11); a->SetTitleSize(0.12); }
  hr->GetYaxis()->SetTitleOffset(0.45); hr->GetYaxis()->SetNdivisions(505); hr->GetXaxis()->SetTitleOffset(1.1);
  hr->SetStats(0); hr->Draw("E1 X0");
  TLine l; l.SetLineStyle(2); l.DrawLine(lo, mode == 0 ? 1 : 0, hi, mode == 0 ? 1 : 0);
  l.SetLineColor(kRed); l.DrawLine(cutHi, hr->GetMinimum(), cutHi, hr->GetMaximum());

  // chi2 de la comparación de formas (estadístico), para tener un número
  double chi2 = 0; int ndf = 0;
  for(int i = 1; i <= nb; i++){ const double D = hd->GetBinContent(i), M = hm->GetBinContent(i);
    const double e2 = std::pow(hd->GetBinError(i), 2) + std::pow(hm->GetBinError(i), 2);
    if(e2 > 0 && (D > 0 || M > 0)){ chi2 += (D - M)*(D - M)/e2; ndf++; } }
  printf("Datos %.0f, MC %.0f (escala %.4f); chi2/ndf de la forma = %.1f/%d\n", hd->Integral(), hm->Integral()/sc, sc, chi2, ndf - 1);

  const TString out = Form("%s/ratio_test_in_chi2mu_%s.pdf", outdir, mode == 0 ? "ratio" : "pull");
  cv->Print(out); cv->Print(TString(out).ReplaceAll(".pdf", ".png"));
  return 0;
}
