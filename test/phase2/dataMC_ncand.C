// Datos/MC (3-dic-2026), paso 4: número de candidatos a mu por evento, dentro (cand_pop 0) y fuera (cand_pop 1) de la beam
// slice, y antes de la preselección geométrica del módulo (nmucand_presel). Eventos con slice, calidad y 5 < p_BI < 7 GeV/c.
// Datos (puntos) frente a MC apilado por categ (beamparticle), MC normalizado al área de los datos. Por especie si
// species >= 0. Además, por población, cuántos candidatos pasan cada nivel de la cadena de cortes (cand_level >= k).
//
//   root -l -b -q 'test/phase2/dataMC_ncand.C("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...", "figs", 0)'

bool waitplots = true;

namespace dmc2 {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
}

int dataMC_ncand(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = -2, const char* categ = "beamparticle"){
  using namespace dmc2;
  TChain* d = new TChain("ana"); Add(d, dataFiles); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   m->SetAlias("spc", "beam_truespecies");
  for(TChain* t : {d, m}){ t->SetAlias("nin", "Sum$(cand_pop==0)"); t->SetAlias("nout", "Sum$(cand_pop==1)"); }
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendSize(0.16, -999);
  draw.SetLegendEntryHeight(0.032);
  draw.SetLegendPos("r");
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_nc", "", 900, 650);
  cv->cd();

  std::string cut = "hasslice==1 && beam_quality_sce==1 && beam_mom>5 && beam_mom<7";
  if(species >= 0)cut += Form(" && spc==%d", species);
  const std::string tag = species < 0 ? "" : Form("_sp%d", species);
  const char* spName = species < 0 ? "" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p";

  struct V { std::string name, var, title; int nb; double x0, x1; bool logy; };
  std::vector<V> vs = {
    {"nin", "nin", "candidates in the beam slice", 40, -0.5, 39.5, false},
    {"nin_log", "nin", "candidates in the beam slice", 60, -0.5, 59.5, true},
    {"nout", "nout", "candidates out of the beam slice", 50, -0.5, 99.5, false},
    {"nout_log", "nout", "candidates out of the beam slice", 50, -0.5, 99.5, true},
    {"presel", "nmucand_presel", "candidates before the module preselection", 60, -0.5, 239.5, false},
  };
  for(auto& v : vs){
    draw.SetTitleX(v.title);
    if(v.logy){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
    draw.Draw(d, m, v.var, v.nb, v.x0, v.x1, categ, cut, "", "AREA UNDER OVER IGNOREEMPTY");
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
    tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, slice + quality%s", spName));
    gPad->RedrawAxis(); gPad->Update();
    if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
    const TString pdf = Form("%s/nc_%s%s_%s.pdf", outdir, v.name.c_str(), tag.c_str(), categ);
    cv->Print(pdf);
    cv->Print(TString(pdf).ReplaceAll(".pdf", ".png"));
  }
  // medias por evento y por nivel de la cadena de cortes
  printf("%s\n", cut.c_str());
  printf("Candidatos por evento (media): presel | dentro | fuera | dentro con cand_level >= 1..6 | fuera con cand_level >= 1..6\n");
  for(TChain* t : {d, m}){
    const double n = t->GetEntries(cut.c_str());
    auto Mean = [&](const std::string& v){ t->Draw((v + ">>hmean(1000,0,1000)").c_str(), cut.c_str(), "goff"); TH1* h = (TH1*)gDirectory->Get("hmean"); const double x = h->GetMean(); delete h; return x; };
    printf("  %-5s (%.0f ev): %6.2f | %6.3f | %6.2f |", t == d ? "datos" : "MC", n, Mean("nmucand_presel"), Mean("nin"), Mean("nout"));
    for(int k = 1; k <= 6; k++)printf(" %6.3f", Mean(Form("Sum$(cand_pop==0&&cand_level>=%d)", k)));
    printf(" |");
    for(int k = 1; k <= 6; k++)printf(" %6.3f", Mean(Form("Sum$(cand_pop==1&&cand_level>=%d)", k)));
    printf("\n");
  }
  return 0;
}
