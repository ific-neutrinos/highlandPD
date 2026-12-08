// Datos/MC (3-dic-2026), paso 5: la selección manual corte a corte (secondaryKaonProductionXSSelection), como
// technote_selection.C pero datos frente a MC: para cada población (0 en la beam slice, 1 fuera) y cada corte de su cadena,
// la variable del corte para los candidatos que han pasado todos los anteriores (cand_level >= índice - 1). Datos (puntos)
// frente a MC apilado por la categoría true (candmu, señal abajo), MC normalizado al área de los datos.
// Eventos: por defecto SIN cortes del haz (4-dic, decisión del usuario: la sección de la selección es "todos los mu de K
// posibles"; el haz y sus cortes entran en A, B y C). Con beamCuts = true (figuras con sufijo _bq): calidad del haz,
// 5 < p_BI < 7 GeV/c y la especie (spc: instrumentación en datos, verdad en MC; 0 e/mu/pi, -2 todas).
// A CIEGAS: la ventana de p de rango (último corte, el pico de B) no se dibuja.
//
//   root -l -b -q 'test/phase2/dataMC_selection.C("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...", "figs")'

bool waitplots = true;
bool logplots  = true;

namespace dms {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  struct SelCut { int index; std::string name, var, title; int nbins; double xmin, xmax, lo, hi; std::string pass; };
}

int dataMC_selection(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = 0,
                     const char* categ = "candmu", const char* only = "", int onlyPop = -1, bool beamCuts = false,
                     bool recut = false, double facesMin = 35., double vtxMin = 15., double axisMax = 80.){
  // recut = true (8-dic, SCE): la cadena se recalcula con las expresiones "pass" de cada corte (umbrales de los argumentos)
  // en vez de cand_level (que lleva los umbrales con los que se corrió el análisis)
  using namespace dms;
  TChain* d = new TChain("ana"); Add(d, dataFiles); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   m->SetAlias("spc", "beam_truespecies");
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendSize(0.18, -999);
  draw.SetLegendEntryHeight(0.032);
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_sel", "", 900, 650);
  cv->cd();
  // la señal abajo del todo (como technote_selection.C): de la capa más externa a la más interna
  const std::string cat(categ);
  if(cat == "candmu"){ draw.SetCategorySignal(cat, 3); draw.SetCategorySignal(cat, 2); draw.SetCategorySignal(cat, 1); }
  else if(cat.rfind("candsig", 0) == 0){ draw.SetCategorySignal(cat, 2); draw.SetCategorySignal(cat, 1); }

  std::string evcut = "1";
  if(beamCuts){ evcut = "beam_quality_sce==1 && beam_mom>5 && beam_mom<7"; if(species >= 0)evcut += Form(" && spc==%d", species); }
  const char* spName = !beamCuts ? ", no beam cuts" : species < 0 ? ", beam cuts" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p";
  const std::string suf = std::string(beamCuts ? "_bq" : "") + (recut ? Form("_f%.0f", facesMin) : "");

  const std::string gap = "TMath::Min(TMath::Min(abs(cand_stop[][2]-230),abs(cand_stop[][2]-462)),"
                          "TMath::Min(abs(cand_start[][2]-230),abs(cand_start[][2]-462)))";
  const std::string kMich = "((cand_ar_nmichel10<0&&cand_cnn_michel>0.02)||cand_ar_nmichel10>=2)";
  // cadenas de secondaryKaonProductionXSSelection::DefineSteps (corte 1 = población; la ventana, el último, no se dibuja)
  std::vector<SelCut> in_ = {
    {2, "faces",    "TMath::Min(cand_faces_stop,cand_faces_start)", "Distance of the ends to the faces (cm)", 40, 0, 200, facesMin, -999,
                    Form("TMath::Min(cand_faces_stop,cand_faces_start)>%g", facesMin)},
    {3, "vertex",   "cand_vtx_min", "Distance of the ends to the beam vertex (cm)", 42, -5, 100, vtxMin, -999,
                    Form("(cand_vtx_min<0||cand_vtx_min>%g)", vtxMin)},
    {4, "chi2mu",   "cand_chi2mu", "#chi^{2}_{#mu}/ndf", 40, 0, 40, -999, 6, "(cand_chi2mu>=0&&cand_chi2mu<6)"},
    {5, "dedxstop", "cand_dedx_stop", "dE/dx in the last 5 cm (MeV/cm)", 40, 0, 10, 3, -999, "cand_dedx_stop>3"},
    {6, "gaps",     gap, "Distance of the ends to the APA gaps in z (cm)", 40, 0, 100, 5, -999, gap + ">=5"},
    {7, "michel",   "cand_ar_nmichel10", "Michel hits within 10 cm of the stop", 20, 0, 20, 2, -999, kMich},
  };
  std::vector<SelCut> out_ = {
    {2, "clearcosmic", "cand_clearcosmic", "Pandora IsClearCosmic", 2, 0, 2, -999, 0.5, "cand_clearcosmic==0"},
    {3, "axis",     "cand_axis_min", "Distance of the closest end to the beam axis (cm)", 30, 0, 150, -999, axisMax,
                    Form("cand_axis_min<%g", axisMax)},
    {4, "chi2mu",   "cand_chi2mu", "#chi^{2}_{#mu}/ndf", 40, 0, 40, -999, 6, "(cand_chi2mu>=0&&cand_chi2mu<6)"},
    {5, "dedxstop", "cand_dedx_stop", "dE/dx in the last 5 cm (MeV/cm)", 40, 0, 10, 3, -999, "cand_dedx_stop>3"},
    {6, "chi2p",    "cand_chi2p", "#chi^{2}_{p}/ndf", 40, 0, 400, 80, -999, "cand_chi2p>80"},
    {8, "gaps",     gap, "Distance of the ends to the APA gaps in z (cm)", 40, 0, 100, 5, -999, gap + ">=5"},
    {9, "michel",   "cand_ar_nmichel10", "Michel hits within 10 cm of the stop", 20, 0, 20, 2, -999, kMich},
  };

  const std::string sel1(only);
  printf("Eventos: %s\nCandidatos que pasan cada corte (datos / MC normalizado al número de eventos de los datos / cociente):\n", evcut.c_str());
  const double nevD = d->GetEntries(evcut.c_str()), nevM = m->GetEntries(evcut.c_str());
  for(int pop = 0; pop < 2; pop++){
    if(onlyPop >= 0 && pop != onlyPop)continue;
    std::string prev = "1";   // recut: los cortes anteriores de la cadena
    for(const auto& c : (pop == 0 ? in_ : out_)){
      const std::string prevHere = prev; prev += " && " + c.pass;
      if(!sel1.empty() && c.name != sel1)continue;
      const std::string sel = recut ? evcut + Form(" && cand_pop==%d && ", pop) + prevHere
                                    : evcut + Form(" && cand_pop==%d && cand_level>=%d", pop, c.index - 1);
      draw.SetTitleX(c.title);
      draw.SetLegendPos("r");
      // chi2/ndf = -1 sin hits buenos (muCandUtils::Chi2Trimmed): no pasan el corte (>= 0) y no se dibujan (si no, con
      // UNDER caen en el primer bin); se cuentan aparte
      const bool isChi2 = c.var.find("chi2") != std::string::npos;
      const std::string drawSel = isChi2 ? sel + " && " + c.var + ">=0" : sel;
      if(isChi2){ const double nD = d->Draw(c.var.c_str(), sel.c_str(), "goff"), nM = m->Draw(c.var.c_str(), sel.c_str(), "goff");
        const double uD = d->Draw(c.var.c_str(), (sel + " && " + c.var + "<0").c_str(), "goff");
        const double uM = m->Draw(c.var.c_str(), (sel + " && " + c.var + "<0").c_str(), "goff");
        printf("  pop %d %-12s con %s < 0 (sin hits buenos): datos %.4f, MC %.4f\n", pop, c.name.c_str(), c.var.c_str(), uD/nD, uM/nM); }
      // 8-dic: cada figura en escala logarítmica (nombre de siempre) y lineal (sufijo _lin); logplots = false: solo lineal
      for(int lg = logplots ? 1 : 0; lg >= 0; lg--){
        if(lg){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
        draw.Draw(d, m, c.var, c.nbins, c.xmin, c.xmax, categ, drawSel, "", "AREA UNDER OVER IGNOREEMPTY");
        if(c.lo > -998 && c.hi > -998)draw.DrawCutLinesVertical(c.lo, c.hi, true);
        else if(c.lo > -998)draw.DrawCutLineVertical(c.lo, true, "r");
        else if(c.hi > -998)draw.DrawCutLineVertical(c.hi, true, "l");
        TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
        tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, %s the beam slice%s", pop == 0 ? "in" : "out of", spName));
        gPad->RedrawAxis(); gPad->Update();
        if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
        const TString pdf = Form("%s/sel_%s_%s_%s%s%s.pdf", outdir, pop == 0 ? "in" : "out", c.name.c_str(), categ, suf.c_str(), lg ? "" : "_lin");
        cv->Print(pdf);
        cv->Print(TString(pdf).ReplaceAll(".pdf", ".png"));
      }
      // candidatos antes y después del corte, por evento
      const std::string after = recut ? evcut + Form(" && cand_pop==%d && ", pop) + prev
                                      : evcut + Form(" && cand_pop==%d && cand_level>=%d", pop, c.index);
      auto N = [](TChain* t, const std::string& s){ t->Draw("ncand>>hn(1,-1e9,1e9)", s.c_str(), "goff"); TH1* h = (TH1*)gDirectory->Get("hn"); const double x = h->GetEntries(); delete h; return x; };
      // GetEntries con variables de candidato cuenta eventos: se cuentan candidatos con Draw de una variable de candidato
      auto NC = [](TChain* t, const std::string& s){ return (double)t->Draw("cand_pop", s.c_str(), "goff"); };
      (void)N;
      const double bD = NC(d, sel), aD = NC(d, after), bM = NC(m, sel)*nevD/nevM, aM = NC(m, after)*nevD/nevM;
      printf("  pop %d %-12s antes %9.0f / %9.0f (%.3f) | después %9.0f / %9.0f (%.3f) | eficiencia del corte %.3f / %.3f\n",
             pop, c.name.c_str(), bD, bM, bD/bM, aD, aM, aD/aM, aD/bD, aM/bM);
    }
  }
  return 0;
}
