// Datos/MC (3-dic-2026): variables de la calidad del haz (beam_quality_sce) en los eventos con beam slice.
// La calidad compara el inicio del primario de la slice (corregido por SCE, beam_start_sce) con medias y sigmas propias
// de datos y de MC (la simulación no reproduce bien la posición y el ángulo de entrada: cada muestra se normaliza
// respecto a sí misma), y el coseno entre la dirección del primario y la de la instrumentación (beam_cos_bi). Corte:
// |x-mx|/sx < 3, |y-my|/sy < 3, |z-mz|/sz < 3 y cos > 0,95 (pdUtils.parameters.dat, 6 GeV).
// Figuras: x, y, z en cm (cada muestra con su escala) y normalizados (x-m)/s con los parámetros de cada muestra, y el coseno.
// Datos (puntos) frente a MC apilado por la partícula del haz (beamparticle), MC normalizado al área de los datos.
//
//   root -l 'test/phase2/dataMC_beamquality.C("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...", "figs")'
// species: -2 todas; 0 e/mu/pi, 1 K, 2 p (datos: instrumentación; MC: verdad).

bool waitplots = true;

namespace dmq {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
  // parámetros de pdUtils.parameters.dat a 6 GeV: {mx, my, mz, sx, sy, sz}
  const double pd[6] = {-28.6, 424.6, 0.96, 4.83, 4.88, 1.19};
  const double pm[6] = {-30.1, 423.0, 0.0, 4.06, 3.92, 0.20};
  void Aliases(TChain* t, const double* p){
    for(int i = 0; i < 3; i++)t->SetAlias(Form("n%c", "xyz"[i]), Form("(beam_start_sce[%d]-(%g))/%g", i, p[i], p[i + 3]));
  }
}

int dataMC_beamquality(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = -2){
  using namespace dmq;
  TChain* d = new TChain("ana"); Add(d, dataFiles); Aliases(d, pd); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   Aliases(m, pm); m->SetAlias("spc", "beam_truespecies");
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendPos("r");
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_bq", "", 900, 650);
  cv->cd();

  // la especie con un alias (spc: instrumentación en datos, verdad en MC), para usar el mismo corte en las dos muestras
  std::string cut = "hasslice==1";
  if(species >= 0)cut += Form(" && spc==%d", species);
  const std::string cutD = cut, cutM = cut;
  const std::string tag = species < 0 ? "" : Form("_sp%d", species);

  struct V { std::string name, var, title; int nb; double x0, x1; double lo, hi; bool logy; };
  std::vector<V> vs = {
    {"nx", "nx", "(x_{start} - #mu_{x})/#sigma_{x}", 80, -10, 10, -3, 3, true},
    {"ny", "ny", "(y_{start} - #mu_{y})/#sigma_{y}", 80, -10, 10, -3, 3, true},
    {"nz", "nz", "(z_{start} - #mu_{z})/#sigma_{z}", 80, -10, 10, -3, 3, true},
    {"cos", "beam_cos_bi", "cos(primary, BI)", 100, 0.8, 1.0, 0.95, -999, true},
    {"x", "beam_start_sce[0]", "x_{start} (SCE corrected) [cm]", 80, -60, 0, -999, -999, false},
    {"y", "beam_start_sce[1]", "y_{start} (SCE corrected) [cm]", 80, 395, 455, -999, -999, false},
    {"z", "beam_start_sce[2]", "z_{start} (SCE corrected) [cm]", 80, -5, 15, -999, -999, true},
  };
  for(auto& v : vs){
    draw.SetTitleX(v.title);
    if(v.logy){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
    // datos = tree1 (puntos), MC = tree2 (apilado por categoría), MC normalizado al área de los datos
    draw.Draw(d, m, v.var, v.nb, v.x0, v.x1, "beamparticle", cut, "", "AREA UNDER OVER");
    if(v.lo > -998 && v.hi > -998)draw.DrawCutLinesVertical(v.lo, v.hi, true);
    else if(v.lo > -998)draw.DrawCutLineVertical(v.lo, true, "r");
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
    tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, beam slice%s", species < 0 ? "" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p"));
    gPad->RedrawAxis(); gPad->Update();
    if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
    const TString pdf = Form("%s/bq_%s%s.pdf", outdir, v.name.c_str(), tag.c_str());
    cv->Print(pdf);
    cv->Print(TString(pdf).ReplaceAll(".pdf", ".png"));
  }
  // fracciones que pasan cada parte del corte (dentro de la slice)
  auto F = [](TChain* t, const std::string& c, const std::string& x){ return (double)t->GetEntries((c + " && " + x).c_str())/t->GetEntries(c.c_str()); };
  printf("Fracción de eventos con slice que pasa (datos / MC / cociente):\n");
  for(std::string x : {"abs(nx)<3", "abs(ny)<3", "abs(nz)<3", "beam_cos_bi>0.95", "abs(nx)<3&&abs(ny)<3&&abs(nz)<3&&beam_cos_bi>0.95", "beam_quality_sce==1"}){
    const double a = F(d, cutD, x), b = F(m, cutM, x);
    printf("  %-55s %.3f  %.3f  %.3f\n", x.c_str(), a, b, a/b);
  }
  return 0;
}
