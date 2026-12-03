// Datos/MC (3-dic-2026), paso 2: momento del haz de la instrumentación (beam_mom; en el MC, el emulado), con y sin cortes:
// todos los eventos con momento, con beam slice, con slice y calidad (beam_quality_sce). Datos (puntos) frente a MC apilado
// por la partícula del haz (beamparticle), MC normalizado al área de los datos. Por especie (spc: instrumentación en datos,
// verdad en MC) si species >= 0. Imprime media, RMS y el núcleo (ajuste gaussiano) de cada selección, y el núcleo por run.
//
//   root -l -b -q 'test/phase2/dataMC_beammom.C("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...", "figs")'

bool waitplots = true;

namespace dmm {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  // núcleo: gaussiana en +-1,5 RMS alrededor del máximo, iterada dos veces
  void Core(TChain* t, const std::string& cut, double& mu, double& sg){
    t->Draw("beam_mom>>hcore(400,3,9)", cut.c_str(), "goff");
    TH1* h = (TH1*)gDirectory->Get("hcore");
    mu = h->GetBinCenter(h->GetMaximumBin()); sg = 0.3;
    for(int it = 0; it < 3; it++){ TF1 f("fcore", "gaus", mu - 1.5*sg, mu + 1.5*sg); h->Fit(&f, "QRN0"); mu = f.GetParameter(1); sg = std::abs(f.GetParameter(2)); }
    delete h;
  }
}

int dataMC_beammom(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = -2){
  using namespace dmm;
  TChain* d = new TChain("ana"); Add(d, dataFiles); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   m->SetAlias("spc", "beam_truespecies");
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendSize(0.16, -999);
  draw.SetLegendEntryHeight(0.032);
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_bm", "", 900, 650);
  cv->cd();

  std::string base = "beam_mom>0";
  if(species >= 0)base += Form(" && spc==%d", species);
  const std::string tag = species < 0 ? "" : Form("_sp%d", species);
  const char* spName = species < 0 ? "" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p";

  struct S { std::string name, cut, title; };
  std::vector<S> sels = {
    {"all", base, "all events"},
    {"slice", base + " && hasslice==1", "beam slice"},
    {"slq", base + " && hasslice==1 && beam_quality_sce==1", "beam slice + quality"},
  };
  for(bool logy : {false, true})for(auto& s : sels){
    draw.SetTitleX("BI momentum [GeV/c]");
    draw.SetLegendPos("r");
    if(logy){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
    draw.Draw(d, m, "beam_mom", 80, 4, 8, "beamparticle", s.cut, "", "AREA UNDER OVER IGNOREEMPTY");
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
    tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, %s%s", s.title.c_str(), spName));
    gPad->RedrawAxis(); gPad->Update();
    if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
    const TString pdf = Form("%s/bm_%s%s%s.pdf", outdir, s.name.c_str(), tag.c_str(), logy ? "_log" : "");
    cv->Print(pdf);
    cv->Print(TString(pdf).ReplaceAll(".pdf", ".png"));
  }
  printf("Momento de la BI (GeV/c): media, RMS en [4,8], núcleo gaussiano (mu, sigma)\n");
  for(auto& s : sels)for(TChain* t : {d, m}){
    const std::string c = s.cut + " && beam_mom>4 && beam_mom<8";
    t->Draw("beam_mom>>hm(400,4,8)", c.c_str(), "goff"); TH1* h = (TH1*)gDirectory->Get("hm");
    double mu, sg; Core(t, s.cut, mu, sg);
    printf("  %-30s %-5s N %8.0f | media %.4f RMS %.4f | núcleo %.4f %.4f\n", s.title.c_str(), t == d ? "datos" : "MC", h->GetEntries(), h->GetMean(), h->GetRMS(), mu, sg);
    delete h;
  }
  // núcleo por run en datos
  printf("Datos por run (%s): núcleo gaussiano y media en [4,8]\n", sels[0].title.c_str());
  d->Draw("run>>hrun(40,5740.5,5780.5)", base.c_str(), "goff");
  TH1* hr = (TH1*)gDirectory->Get("hrun");
  for(int i = 1; i <= hr->GetNbinsX(); i++){
    if(hr->GetBinContent(i) == 0)continue;
    const int r = (int)hr->GetBinCenter(i);
    const std::string c = base + Form(" && run==%d", r);
    double mu, sg; Core(d, c, mu, sg);
    d->Draw("beam_mom>>hmr(400,4,8)", (c + " && beam_mom>4 && beam_mom<8").c_str(), "goff"); TH1* h = (TH1*)gDirectory->Get("hmr");
    printf("  run %d: N %7.0f | núcleo %.4f %.4f | media %.4f\n", r, hr->GetBinContent(i), mu, sg, h->GetMean());
    delete h;
  }
  return 0;
}
