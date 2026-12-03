// Datos/MC (3-dic-2026): variables de la calidad del haz (beam_quality_sce) en los eventos con beam slice.
// La calidad compara el inicio del primario de la slice (corregido por SCE, beam_start_sce) con medias y sigmas propias
// de datos y de MC (la simulación no reproduce bien la posición y el ángulo de entrada: cada muestra se normaliza
// respecto a sí misma), y el coseno entre la dirección del primario y la de la instrumentación (beam_cos_bi). Corte:
// |x-mx|/sx < 3, |y-my|/sy < 3, |z-mz|/sz < 3 y cos > 0,95 (pdUtils.parameters.dat, 6 GeV).
// Figuras: x, y, z en cm (cada muestra con su escala) y normalizados (x-m)/s con los parámetros de cada muestra, y el coseno.
// Datos (puntos) frente a MC apilado por categ (por defecto beamorigin: el primario de la slice es el haz que disparó,
// otra cosa del haz (hijos de interacciones antes del TPC, pileup del haz) o un cósmico; o beamparticle), MC normalizado
// al área de los datos.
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

int dataMC_beamquality(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = -2, const char* only = "", const char* categ = "beamorigin"){
  using namespace dmq;
  TChain* d = new TChain("ana"); Add(d, dataFiles); Aliases(d, pd); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   Aliases(m, pm); m->SetAlias("spc", "beam_truespecies");
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendPos("r");
  draw.SetLegendSize(0.16, -999);   // leyenda estrecha: que no tape la figura
  draw.SetLegendEntryHeight(0.032);
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_bq", "", 900, 650);
  cv->cd();

  // la especie con un alias (spc: instrumentación en datos, verdad en MC), para usar el mismo corte en las dos muestras
  std::string cut = "hasslice==1";
  if(species >= 0)cut += Form(" && spc==%d", species);
  const std::string cutD = cut, cutM = cut;
  const std::string tag = species < 0 ? "" : Form("_sp%d", species);

  // ángulo primario-instrumentación en grados; "pos": con la posición buena (|n| < 3 en x, y, z), para ver el ángulo solo
  const std::string pos = "abs(nx)<3 && abs(ny)<3 && abs(nz)<3";
  d->SetAlias("ang", "acos(beam_cos_bi)*57.2958"); m->SetAlias("ang", "acos(beam_cos_bi)*57.2958");
  const double angCut = std::acos(0.95)*57.2958;   // 18,19 grados
  // ángulo normalizado a cada muestra: desplazamiento medio (mediana) de la dirección del primario respecto a la de la
  // instrumentación, por componente, en los eventos con la posición buena y diferencia pequeña (núcleo); se resta y se
  // recalcula el ángulo. Con la dirección del primario sin SCE (seltrk_dir = DirectionStart): el desplazamiento medio absorbe
  // también la corrección media de SCE. Además, las componentes normalizadas (d_i - m_i)/s_i con la sigma del núcleo.
  double off[2][3], sig[2][3];
  for(int s = 0; s < 2; s++){
    TChain* t = s == 0 ? d : m;
    for(int i = 0; i < 3; i++){
      const std::string core = cut + " && " + pos + Form(" && seltrk_dir[%d]>-2 && beam_enddir[%d]>-2 && abs(seltrk_dir[%d]-beam_enddir[%d])<0.25", i, i, i, i);
      t->Draw(Form("seltrk_dir[%d]-beam_enddir[%d]>>hoff(1000,-0.25,0.25)", i, i), core.c_str(), "goff");
      TH1* h = (TH1*)gDirectory->Get("hoff");
      double q[3] = {.16, .5, .84}, x[3]; h->GetQuantiles(3, x, q);
      off[s][i] = x[1]; sig[s][i] = (x[2] - x[0])/2; delete h;
    }
    const char* u[3] = {"ux", "uy", "uz"};
    for(int i = 0; i < 3; i++){
      t->SetAlias(u[i], Form("(seltrk_dir[%d]-(%g))", i, off[s][i]));
      t->SetAlias(Form("nd%c", "xyz"[i]), Form("(seltrk_dir[%d]-beam_enddir[%d]-(%g))/%g", i, i, off[s][i], sig[s][i]));
    }
    t->SetAlias("cosn", "(ux*beam_enddir[0]+uy*beam_enddir[1]+uz*beam_enddir[2])/sqrt(ux*ux+uy*uy+uz*uz)");
    t->SetAlias("angn", "acos(TMath::Min(1.,cosn))*57.2958");
    printf("%s: desplazamiento (mediana) de seltrk_dir - BI: %.4f %.4f %.4f; sigma del núcleo %.4f %.4f %.4f\n", s == 0 ? "datos" : "MC",
           off[s][0], off[s][1], off[s][2], sig[s][0], sig[s][1], sig[s][2]);
  }
  const std::string okdir = "seltrk_dir[0]>-2 && beam_enddir[0]>-2";

  struct V { std::string name, var, title; int nb; double x0, x1; double lo, hi; bool logy; std::string extra = ""; std::string leg = "r"; };
  std::vector<V> vs = {
    {"nx", "nx", "(x_{start} - #mu_{x})/#sigma_{x}", 80, -10, 10, -3, 3, true},
    {"ny", "ny", "(y_{start} - #mu_{y})/#sigma_{y}", 80, -10, 10, -3, 3, true},
    {"nz", "nz", "(z_{start} - #mu_{z})/#sigma_{z}", 80, -10, 10, -3, 3, true},
    {"cos", "beam_cos_bi", "cos(primary, BI)", 100, 0.8, 1.0, 0.95, -999, true, "", "l"},
    {"x", "beam_start_sce[0]", "x_{start} (SCE corrected) [cm]", 80, -60, 0, -999, -999, false},
    {"y", "beam_start_sce[1]", "y_{start} (SCE corrected) [cm]", 80, 395, 455, -999, -999, false},
    {"z", "beam_start_sce[2]", "z_{start} (SCE corrected) [cm]", 80, -5, 15, -999, -999, true},
    {"ang_pos", "ang", "angle(primary, BI) [deg], good start position", 80, 0, 20, -999, angCut, false, pos},
    {"ang_pos_log", "ang", "angle(primary, BI) [deg], good start position", 90, 0, 180, -999, angCut, true, pos},
    {"ang_log", "ang", "angle(primary, BI) [deg]", 90, 0, 180, -999, angCut, true},
    {"angn_pos", "angn", "angle(primary - offset, BI) [deg], good start position", 80, 0, 20, -999, angCut, false, pos + " && " + okdir},
    {"angn_pos_log", "angn", "angle(primary - offset, BI) [deg], good start position", 90, 0, 180, -999, angCut, true, pos + " && " + okdir},
    {"ndx_pos", "ndx", "(d_{x} - #mu)/#sigma, good start position", 80, -10, 10, -3, 3, true, pos + " && " + okdir},
    {"ndy_pos", "ndy", "(d_{y} - #mu)/#sigma, good start position", 80, -10, 10, -3, 3, true, pos + " && " + okdir},
  };
  for(auto& v : vs){
    if(std::string(only) != "" && v.name.rfind(only, 0) != 0)continue;
    const std::string cutV = v.extra.empty() ? cut : cut + " && " + v.extra;
    draw.SetTitleX(v.title);
    draw.SetLegendPos(v.leg);
    if(v.logy){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
    // datos = tree1 (puntos), MC = tree2 (apilado por categoría), MC normalizado al área de los datos
    draw.Draw(d, m, v.var, v.nb, v.x0, v.x1, categ, cutV, "", "AREA UNDER OVER IGNOREEMPTY");
    if(v.lo > -998 && v.hi > -998)draw.DrawCutLinesVertical(v.lo, v.hi, true);
    else if(v.lo > -998)draw.DrawCutLineVertical(v.lo, true, "r");
    else if(v.hi > -998)draw.DrawCutLineVertical(v.hi, true, "l");
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
    tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, beam slice%s%s", v.extra.empty() ? "" : ", good position", species < 0 ? "" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p"));
    gPad->RedrawAxis(); gPad->Update();
    if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
    const TString pdf = Form("%s/bq_%s%s_%s.pdf", outdir, v.name.c_str(), tag.c_str(), categ);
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
  // ángulo con la posición buena: cuantiles y fracción que pasa cada corte en grados
  printf("Con la posición buena: ángulo primario-BI (grados)\n");
  for(std::string av : {"ang", "angn"})for(TChain* t : {d, m}){
    t->Draw((av + ">>hang(3600,0,180)").c_str(), (cut + " && " + pos + " && " + okdir).c_str(), "goff");
    TH1* h = (TH1*)gDirectory->Get("hang");
    double q[6] = {.25, .5, .68, .9, .95, .99}, x[6]; h->GetQuantiles(6, x, q);
    printf("  %-4s %-5s cuantiles 25/50/68/90/95/99 %%: %.2f %.2f %.2f %.2f %.2f %.1f | pasa < 5/10/18,2/30 grados:", av.c_str(), t == d ? "datos" : "MC",
           x[0], x[1], x[2], x[3], x[4], x[5]);
    for(double a : {5., 10., angCut, 30.})printf(" %.3f", h->Integral(1, h->FindBin(a - 1e-6))/h->Integral(0, h->GetNbinsX() + 1));
    printf("\n");
    delete h;
  }
  return 0;
}
