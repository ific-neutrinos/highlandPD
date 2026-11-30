// Medida C (30-nov-2026): ángulos locales por segmentos con los hits crudos del plano de colección, para K+ que se paran
// (y sus mu de control). Estudio de la viabilidad de un ajuste de verosimilitud de la sección eficaz elástica con todas
// las desviaciones de las trazas. Detalles en segment_angles_minitrees_impl.C.
//
// Uso, con el entorno de highland y highlandPD cargado:
//   root -l -b -q 'test/phase2/segment_angles_minitrees.C("dir/minitree_*.root")'
int segment_angles_minitrees(const char* input, Long64_t maxEntries = -1, const char* outFile = "segment_angles.root"){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0){ std::cerr << "No se puede cargar libhighlandPD" << std::endl; return -1; }
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/segment_angles_minitrees_impl.C+", dir.Data()));
  return gROOT->ProcessLine(Form("segment_angles_minitrees_impl(\"%s\",%lld,\"%s\")", input, maxEntries, outFile));
}
