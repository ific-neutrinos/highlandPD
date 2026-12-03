// Datos/MC (3-dic-2026), paso 3: variables del primario de la beam slice y de la instrumentación, con slice, calidad y
// 5 < p_BI < 7 GeV/c (fase del MC). Datos (puntos) frente a MC apilado por categ (beamparticle por defecto), MC normalizado al
// área de los datos. Por especie (spc: instrumentación en datos, verdad en MC) si species >= 0.
//  1. Dónde acaba el primario (z final y longitud; solo tracks): distribución de puntos de interacción.
//  2. dE/dx truncado del primario (calibración) y dE/dx máximo a lo largo de la traza.
//  3. Trazas rotas y codos (trozos empalmados, codo máximo).
//  4. Multiplicidad de la BI (trazas reconstruidas): control del pileup del haz.
// Ojo: seltrk_endpos y seltrk_length no llevan corrección de SCE (pendiente para la siguiente pasada).
//
//   root -l -b -q 'test/phase2/dataMC_beamvars.C("data/xs_data_6GeV_part0_d01g.root,...", "mc/xs_v100d01_d01g.root,...", "figs", 0)'

bool waitplots = true;

namespace dmv {
  void Add(TChain* t, const char* files){ TObjArray* fl = TString(files).Tokenize(",");
    for(int i = 0; i < fl->GetEntries(); i++)t->Add(((TObjString*)fl->At(i))->GetString()); }
}

int dataMC_beamvars(const char* dataFiles, const char* mcFiles, const char* outdir = "figs", int species = -2, const char* only = "",
                    const char* categ = "beamparticle"){
  using namespace dmv;
  TChain* d = new TChain("ana"); Add(d, dataFiles); d->SetAlias("spc", "beam_species");
  TChain* m = new TChain("ana"); Add(m, mcFiles);   m->SetAlias("spc", "beam_truespecies");
  gSystem->mkdir(outdir, true);
  DrawingTools draw(m->GetFile()->GetName());
  draw.ChangeToProtoDUNEStyle();
  draw.SetStackFillStyle(1001);
  draw.SetLegendSize(0.16, -999);
  draw.SetLegendEntryHeight(0.032);
  gStyle->SetOptStat(0);
  TCanvas* cv = new TCanvas("cv_bv", "", 900, 650);
  cv->cd();

  std::string cut = "hasslice==1 && beam_quality_sce==1 && beam_mom>5 && beam_mom<7";
  if(species >= 0)cut += Form(" && spc==%d", species);
  const std::string trk = "seltrk_endpos[0]>-900";
  const std::string tag = species < 0 ? "" : Form("_sp%d", species);
  const char* spName = species < 0 ? "" : species == 0 ? ", BI e/#mu/#pi" : species == 1 ? ", BI K" : ", BI p";

  struct V { std::string name, var, title; int nb; double x0, x1; bool logy; std::string extra; std::string leg; };
  std::vector<V> vs = {
    {"endz", "seltrk_endpos[2]", "primary end z (no SCE) [cm]", 70, 0, 700, false, trk, "r"},
    {"endz_log", "seltrk_endpos[2]", "primary end z (no SCE) [cm]", 70, 0, 700, true, trk, "r"},
    {"length", "seltrk_length", "primary length [cm]", 70, 0, 700, true, trk, "r"},
    {"reachz", "beam_reach[2]", "primary + collinear pieces end z (no SCE) [cm]", 70, 0, 700, true, trk, "r"},
    {"dedx", "seltrk_truncated_dedx", "primary truncated dE/dx [MeV/cm]", 80, 0, 8, true, trk, "r"},
    {"dedx_lin", "seltrk_truncated_dedx", "primary truncated dE/dx [MeV/cm]", 60, 1, 4, false, trk, "r"},
    {"peakmax", "beam_peakmax", "primary maximum dE/dx [MeV/cm]", 60, 0, 60, true, trk, "r"},
    {"reachn", "beam_reach_n", "collinear pieces joined to the primary", 6, -0.5, 5.5, true, trk, "r"},
    {"kinkmax", "beam_kinkmax", "primary maximum kink [deg]", 60, 0, 60, true, trk, "r"},
    {"bintracks", "beam_ntracks", "BI tracks", 8, -0.5, 7.5, true, "", "r"},
  };
  for(auto& v : vs){
    if(std::string(only) != "" && v.name.rfind(only, 0) != 0)continue;
    const std::string cutV = v.extra.empty() ? cut : cut + " && " + v.extra;
    draw.SetTitleX(v.title);
    draw.SetLegendPos(v.leg);
    if(v.logy){ draw.SetMinY(0.5); draw.SetLogY(true); } else { draw.SetLogY(false); draw.SetMinY(0); }
    draw.Draw(d, m, v.var, v.nb, v.x0, v.x1, categ, cutV, "", "AREA UNDER OVER IGNOREEMPTY");
    TLatex tt; tt.SetNDC(); tt.SetTextSize(0.04);
    tt.DrawLatex(0.15, 0.94, Form("#bf{DUNE:ProtoDUNE-SP} 6 GeV, slice + quality%s", spName));
    gPad->RedrawAxis(); gPad->Update();
    if(waitplots && !gROOT->IsBatch())gPad->WaitPrimitive();
    const TString pdf = Form("%s/bv_%s%s_%s.pdf", outdir, v.name.c_str(), tag.c_str(), categ);
    cv->Print(pdf);
    cv->Print(TString(pdf).ReplaceAll(".pdf", ".png"));
  }
  // números: medianas y fracciones
  printf("%s\n", cut.c_str());
  auto Med = [](TChain* t, const std::string& var, const std::string& c, double q){
    Long64_t n = t->Draw(var.c_str(), (c + " && " + var + ">-900").c_str(), "goff");
    std::vector<double> x(t->GetV1(), t->GetV1() + n); std::sort(x.begin(), x.end()); return n ? x[std::min<Long64_t>(n - 1, n*q)] : -999.; };
  for(TChain* t : {d, m}){
    const std::string c = cut + " && " + trk; const double n = t->GetEntries(c.c_str()), na = t->GetEntries(cut.c_str());
    printf("%-5s: shower %.3f | z final 16/50/84 %% %.1f %.1f %.1f | z final < 220: %.3f, > 600: %.3f | dE/dx trunc 16/50/84 %% %.3f %.3f %.3f | trozos > 0: %.3f | codo > 10 grados: %.3f | BI trazas > 1: %.4f\n",
           t == d ? "datos" : "MC", 1 - n/na, Med(t, "seltrk_endpos[2]", c, .16), Med(t, "seltrk_endpos[2]", c, .5), Med(t, "seltrk_endpos[2]", c, .84),
           t->GetEntries((c + " && seltrk_endpos[2]<220").c_str())/n, t->GetEntries((c + " && seltrk_endpos[2]>600").c_str())/n,
           Med(t, "seltrk_truncated_dedx", c, .16), Med(t, "seltrk_truncated_dedx", c, .5), Med(t, "seltrk_truncated_dedx", c, .84),
           t->GetEntries((c + " && beam_reach_n>0").c_str())/n, t->GetEntries((c + " && beam_kinkmax>10").c_str())/n,
           t->GetEntries((cut + " && beam_ntracks>1").c_str())/na);
  }
  return 0;
}
