// Figuras del capítulo de selección de la nota técnica: para cada población (0 en la beam slice, 1 fuera) y cada
// corte de su cadena (secondaryKaonProductionXSSelection), la variable del corte para los candidatos que han pasado
// todos los cortes anteriores (cand_level >= índice del corte - 1), apilada por la categoría true, con la línea del
// corte. Sobre el microtree "ana" del análisis secondaryKaonProductionXS, con las DrawingTools de highland.
//
//   root -l 'test/phase2/technote_selection.C("xs_v100.root", "<technote>/4_selection/figs")'
//   root -l 'test/phase2/technote_selection.C("xs_v100.root", "figs", "candmu", "chi2mu", 0)'   // solo un corte
//
// only: nombre de un corte (el "name" de las tablas de abajo: faces, vertex, chi2mu, dedxstop, gaps, prange, michel,
// clearcosmic, axis, chi2p, dedxstart) para dibujar solo ese; vacío, todos. pop: 0 solo dentro de la beam slice, 1
// solo fuera, -1 las dos. Con un solo corte se dibujan dos figuras más: la variable solo para trazas y solo para
// showers (cand_isshower), porque algunas variables (chi2, dE/dx) no existen en los showers y valen -1.
//
// Con waitplots = true (abajo) se para en cada figura: mirarla y hacer doble clic en el canvas (o pulsar una tecla con
// el canvas activo) para pasar a la siguiente. Para generarlas todas sin parar, waitplots = false o root -b.
//
// categ: candmu por defecto (signal muons en capas excluyentes: A, B que no es A, C que no es B; microtrees desde
// el commit de las capas), o candsigC/B/A (señal de una sola medida). En microtrees anteriores candmu es la
// clasificación antigua por origen. Imprime las purezas al final de cada cadena.

bool waitplots = true;
bool logplots  = true;   // eje y logarítmico en todas las figuras (si no, el de cada corte: SelCut::logy)

struct SelCut {
  int index;              // posición del corte en la cadena de su población (1 = el corte de población)
  std::string name;       // para el nombre del fichero
  std::string var;        // expresión del microtree
  std::string title;      // eje x
  int nbins; double xmin, xmax;
  double lo, hi;          // corte: se queda [lo, hi]; -999 = sin límite
  bool logy;
};

static void DrawCut(DrawingTools& draw, TTree* mc, const std::string& categ, int pop, const SelCut& c, const std::string& outdir,
                    const std::string& extra = "", const std::string& tag = ""){
  const std::string popTag = pop == 0 ? "in" : "out";
  const std::string sel = Form("cand_pop==%d && cand_level>=%d", pop, c.index - 1) + (extra.empty() ? "" : " && " + extra);
  draw.SetTitleX(c.title);
  const bool logy = logplots || c.logy;
  // el orden importa: SetLogY(true) no hace nada si el mínimo es <= 0, y SetMinY(0) no hace nada en escala log
  if(logy){ draw.SetMinY(0.5); draw.SetLogY(true); }
  else    { draw.SetLogY(false); draw.SetMinY(0); }
  draw.Draw(mc, c.var, c.nbins, c.xmin, c.xmax, categ, sel, "", "UNDER OVER");
  if(c.lo > -998 && c.hi > -998)draw.DrawCutLinesVertical(c.lo, c.hi, true);
  else if(c.lo > -998)draw.DrawCutLineVertical(c.lo, true, "r");
  else if(c.hi > -998)draw.DrawCutLineVertical(c.hi, true, "l");
  TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
  tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} simulation, %s the beam slice%s", pop == 0 ? "in" : "out of", tag.empty() ? "" : (", " + tag).c_str()));
  gPad->RedrawAxis(); gPad->Update();
  if(waitplots && !gROOT->IsBatch()){ gPad->Update(); gPad->WaitPrimitive(); }
  // el nombre no lleva el índice del corte (cambia con el orden de la cadena): la nota técnica los incluye por nombre
  const TString pdf = Form("%s/sel_%s_%s%s.pdf", outdir.c_str(), popTag.c_str(), c.name.c_str(), tag.empty() ? "" : ("_" + tag).c_str());
  gPad->GetCanvas()->Print(pdf);
  // el PDF de ROOT sale en una página vertical con la figura en una esquina: se recorta (pdfcrop, de TeX Live)
  gSystem->Exec(Form("pdfcrop --margins 2 %s %s > /dev/null 2>&1", pdf.Data(), pdf.Data()));
}

int technote_selection(const char* in, const char* outdir, const char* categ = "candmu", const char* only = "", int onlyPop = -1){
  TFile* f = TFile::Open(in);
  if(!f || f->IsZombie()){ std::cerr << "No se puede abrir " << in << std::endl; return -1; }
  TTree* mc = (TTree*)f->Get("ana");
  gSystem->mkdir(outdir, true);

  DrawingTools draw(in);
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendPos("r");
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_sel", "", 900, 650);
  cv->cd();

  // la señal abajo del todo en el stack: SetCategorySignal pasa el código al final de la lista de tipos (se dibuja
  // abajo). Se llama de la capa más externa a la más interna, para que quede A abajo, encima B (no A) y encima
  // C (no B); en candsigX, la señal abajo y encima los mu de K de otro origen
  const std::string cat(categ);
  if(cat == "candmu"){ draw.SetCategorySignal(cat, 3); draw.SetCategorySignal(cat, 2); draw.SetCategorySignal(cat, 1); }
  else if(cat.rfind("candsig", 0) == 0){ draw.SetCategorySignal(cat, 2); draw.SetCategorySignal(cat, 1); }

  // distancia mínima de los dos extremos a los huecos entre APAs (z = 230 y 462 cm), como muCandCuts::GapDist
  const std::string gap = "TMath::Min(TMath::Min(abs(cand_stop[][2]-230),abs(cand_stop[][2]-462)),"
                          "TMath::Min(abs(cand_start[][2]-230),abs(cand_start[][2]-462)))";

  // cadenas de secondaryKaonProductionXSSelection::DefineSteps (el corte 1 es la población: no se dibuja)
  std::vector<SelCut> in_ = {
    {2, "faces",    "TMath::Min(cand_faces_stop,cand_faces_start)", "Distance of the ends to the faces (cm)", 40, 0, 200, 35, -999, false},
    {3, "vertex",   "cand_vtx_min", "Distance of the ends to the beam vertex (cm)", 42, -5, 100, 15, -999, false},
    {4, "chi2mu",   "cand_chi2mu", "#chi^{2}_{#mu}/ndf", 40, 0, 40, -999, 6, false},
    {5, "dedxstop", "cand_dedx_stop", "dE/dx in the last 5 cm (MeV/cm)", 40, 0, 10, 3, -999, false},
    {6, "gaps",     gap, "Distance of the ends to the APA gaps in z (cm)", 40, 0, 100, 5, -999, false},
    {7, "michel",   "cand_ar_nmichel10", "Michel hits within 10 cm of the stop", 20, 0, 20, 2, -999, false},
    {8, "prange",   "cand_prange", "Momentum from range, #mu hypothesis (MeV/c)", 60, 100, 400, 205, 240, false},
  };
  std::vector<SelCut> out_ = {
    {2, "clearcosmic", "cand_clearcosmic", "Pandora IsClearCosmic", 2, 0, 2, -999, 0.5, false},
    {3, "axis",     "cand_axis_min", "Distance of the closest end to the beam axis (cm)", 30, 0, 150, -999, 80, false},
    {4, "chi2mu",   "cand_chi2mu", "#chi^{2}_{#mu}/ndf", 40, 0, 40, -999, 6, false},
    {5, "dedxstop", "cand_dedx_stop", "dE/dx in the last 5 cm (MeV/cm)", 40, 0, 10, 3, -999, false},
    {6, "chi2p",    "cand_chi2p", "#chi^{2}_{p}/ndf", 40, 0, 400, 80, -999, false},
    {7, "dedxstart","cand_dedx_start", "dE/dx in the first 5 cm (MeV/cm)", 40, 0, 6, -999, -999, false},   // corte quitado el 27-nov
    {8, "gaps",     gap, "Distance of the ends to the APA gaps in z (cm)", 40, 0, 100, 5, -999, false},
    {9, "michel",   "cand_ar_nmichel10", "Michel hits within 10 cm of the stop", 20, 0, 20, 2, -999, false},
    {10, "prange",  "cand_prange", "Momentum from range, #mu hypothesis (MeV/c)", 60, 100, 400, 205, 240, false},
  };

  // Orden de la cadena: desde el 24-nov la ventana de p de rango es el último corte (el microtree tiene sel_fitlevel);
  // en los microtrees anteriores iba antes del Michel: se intercambian los índices de esos dos
  if(!mc->GetBranch("sel_fitlevel")){
    for(auto* v : {&in_, &out_}){ auto& c = *v; std::swap(c[c.size()-1].index, c[c.size()-2].index); }
    std::cout << "Microtree anterior al 24-nov: ventana antes del Michel" << std::endl;
  }
  const std::string sel1(only);
  for(int pop = 0; pop < 2; pop++){
    if(onlyPop >= 0 && pop != onlyPop)continue;
    for(const auto& c : (pop == 0 ? in_ : out_)){
      if(!sel1.empty() && c.name != sel1)continue;
      DrawCut(draw, mc, categ, pop, c, outdir);
      if(!sel1.empty()){   // un solo corte: también trazas y showers por separado
        DrawCut(draw, mc, categ, pop, c, outdir, "!cand_isshower", "tracks");
        DrawCut(draw, mc, categ, pop, c, outdir, "cand_isshower", "showers");
      }
    }
  }
  if(!sel1.empty())return 0;

  std::cout << std::endl << "== Purezas al final de la cadena (" << categ << ") ==" << std::endl;
  draw.PrintPurities(mc, categ, Form("cand_pop==0 && cand_level>=%zu", in_.size() + 1));
  draw.PrintPurities(mc, categ, Form("cand_pop==1 && cand_level>=%zu", out_.size() + 1));
  // la muestra del ajuste de B (todos los cortes menos la ventana)
  std::cout << "== Purezas de la muestra del ajuste (sin la ventana) ==" << std::endl;
  draw.PrintPurities(mc, categ, Form("cand_pop==0 && cand_level>=%zu", in_.size()));
  draw.PrintPurities(mc, categ, Form("cand_pop==1 && cand_level>=%zu", out_.size()));
  return 0;
}
